#!/usr/bin/env python3
"""
Convert a BAM/SAM file to SO (sequence observation) format.

Iterates over aligned reads, skipping unmapped, secondary, and supplementary
alignments, and summarises per-position coverage, SNPs, and indels for every
reference sequence.  Reference sequences with no aligned reads are emitted as
empty entries so the output is complete across the whole genome.

Usage
-----
    REVEAL bam2so --infile reads.bam --fasta genome.fa --outfile output.so
    REVEAL bam2so --infile reads.bam --fasta genome.fa --mc-snp 10 --mf-snp 0.05
    REVEAL bam2so --infile reads.bam --fasta library.fa --gc-correct --outfile output.so

Authors
-------
    Robert Kofler
    Sarah Saadain
"""

import argparse
import logging
from collections import defaultdict
from pathlib import Path

import pysam

from cli import add_common_args, setup_logging
from modules import GCModel, SeqBuilder, Writer, fragment_span, load_fasta, usable_read

log = logging.getLogger(__name__)


def main():
    parser = argparse.ArgumentParser(
        description="Convert a BAM/SAM file to SO (sequence observation) format.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument(
        "--infile",
        required=True,
        type=Path,
        metavar="FILE",
        help="Input BAM or SAM file path.",
    )
    parser.add_argument(
        "--fasta",
        required=True,
        type=Path,
        metavar="FILE",
        help="The FASTA file to which reads were mapped.",
    )
    parser.add_argument(
        "--mapqth",
        type=int,
        default=5,
        metavar="N",
        help="Mapping quality threshold; reads below this are treated as ambiguous (default: 5).",
    )
    parser.add_argument(
        "--mc-snp",
        type=int,
        dest="mcsnp",
        default=5,
        metavar="N",
        help="Minimum count of SNPs (default: 5).",
    )
    parser.add_argument(
        "--mf-snp",
        type=float,
        dest="mfsnp",
        default=0.1,
        metavar="F",
        help="Minimum frequency of SNPs (default: 0.1).",
    )
    parser.add_argument(
        "--mc-indel",
        type=int,
        dest="mcindel",
        default=3,
        metavar="N",
        help="Minimum count of indels (default: 3).",
    )
    parser.add_argument(
        "--mf-indel",
        type=float,
        dest="mfindel",
        default=0.01,
        metavar="F",
        help="Minimum frequency of indels (default: 0.01).",
    )
    parser.add_argument(
        "--gc-correct",
        action="store_true",
        dest="gccorrect",
        help="Weight each read by the inverse of its sample's GC bias, learnt from the reads on the "
        "single-copy genes (see GCModel). Coverage becomes fractional; SNP and indel counts stay unweighted.",
    )
    parser.add_argument(
        "--scg-end",
        type=str,
        default="_scg",
        metavar="STR",
        dest="scgend",
        help="Suffix that identifies single-copy-gene entries, for --gc-correct (default: _scg).",
    )
    parser.add_argument(
        "--gc-max-weight",
        type=float,
        default=5.0,
        metavar="W",
        dest="gcmaxweight",
        help="Upper limit of a read's GC weight (default: 5).",
    )
    parser.add_argument(
        "--gc-model",
        type=Path,
        metavar="FILE",
        default=None,
        dest="gcmodel",
        help="TSV of the fitted GC model (default: <outfile>.gcmodel.tsv; not written when output goes to stdout).",
    )
    parser.add_argument(
        "--gc-model-in",
        type=Path,
        metavar="FILE",
        default=None,
        dest="gcmodelin",
        help="Apply this GC model (TSV from REVEAL gcmodel or an earlier --gc-correct run) instead of "
        "fitting one on the SCG reads. It must come from the same sample. Implies --gc-correct.",
    )
    parser.add_argument(
        "--outfile",
        "-o",
        type=Path,
        metavar="FILE",
        default=None,
        help="Output file in SO format; if omitted, output is written to stdout.",
    )
    add_common_args(parser)

    args = parser.parse_args()

    # no output file: data goes to stdout, so log only errors
    setup_logging(args, to_stdout=args.outfile is None)

    if not args.infile.is_file():
        parser.error(f"File not found: {args.infile}")
    if not args.fasta.is_file():
        parser.error(f"File not found: {args.fasta}")

    # upper-case: a soft-masked reference would otherwise make every read base look like a SNP
    reference_dict = {k: v.upper() for k, v in load_fasta(str(args.fasta)).items()}
    # an empty record would give a .so entry with no coverage values, which no reader accepts
    empty = [k for k, v in reference_dict.items() if not v]
    if empty:
        log.warning("Skipping empty FASTA record(s): %s", ", ".join(empty))
        for k in empty:
            del reference_dict[k]

    builder = None
    seen_sequences = set()

    mode = "rb" if str(args.infile).lower().endswith(".bam") else "r"
    log.info("Processing file: %s with mode: %s", args.infile, mode)

    model = None
    if args.gcmodelin and args.gcmodel:
        log.warning(
            "--gc-model is ignored when --gc-model-in is given (no model is fitted)"
        )
    if args.gcmodel and not (args.gccorrect or args.gcmodelin):
        log.warning("--gc-model has no effect without --gc-correct")
    if args.gcmodelin:
        if not args.gcmodelin.is_file():
            parser.error(f"File not found: {args.gcmodelin}")
        try:
            model = GCModel.from_tsv(
                args.gcmodelin.read_text(), max_weight=args.gcmaxweight
            )
        except (ValueError, IndexError) as e:
            parser.error(f"{args.gcmodelin}: {e}")
        log.info("GC model read from %s", args.gcmodelin)
        if model.skipped:
            log.warning(
                "GC model in %s has no supported bins; reads are not GC-corrected",
                args.gcmodelin,
            )
            model = None
    elif args.gccorrect:
        scg_names = [n for n in reference_dict if n.endswith(args.scgend)]
        if not scg_names:
            parser.error(f"--gc-correct: no reference sequence ends with {args.scgend}")
        scg_pre = {n: GCModel.prefix(reference_dict[n]) for n in scg_names}
        with pysam.AlignmentFile(str(args.infile), mode) as fh:
            frags = []
            for read in fh:
                if (
                    usable_read(read)
                    and read.reference_name in scg_pre
                    and read.mapping_quality >= args.mapqth
                ):
                    st, en, count = fragment_span(read)
                    if count:
                        frags.append((read.reference_name, st, en))
        try:
            model = GCModel(max_weight=args.gcmaxweight).fit(scg_pre, frags)
        except Exception as e:
            log.error(str(e))
            raise SystemExit(1)
        (log.warning if model.skipped else log.info)(model.summary())
        gc_out = args.gcmodel or (
            Path(f"{args.outfile}.gcmodel.tsv") if args.outfile else None
        )
        if gc_out:
            gc_out.write_text(model.to_tsv())
        if model.skipped:
            model = None  # too few SCG reads: run uncorrected

    with Writer(str(args.outfile) if args.outfile else None) as writer:
        gcreads = defaultdict(
            lambda: [0, 0.0, 0]
        )  # seqname -> reads, summed weight, reads outside SCG GC support
        pre_name, pre = (
            None,
            None,
        )  # prefix of the current reference only; reads come sorted by reference
        with pysam.AlignmentFile(str(args.infile), mode) as samfile:
            for read in samfile:
                if not usable_read(read):
                    continue

                ref_name = read.reference_name
                pos = read.reference_start  # 0-based
                mapq = read.mapping_quality if read.mapping_quality is not None else 0
                cigar = read.cigarstring
                read_sequence = (
                    read.query_sequence.upper()
                    if read.query_sequence is not None
                    else ""
                )

                if ref_name not in reference_dict:
                    parser.error(
                        f"read maps to {ref_name}, which is not in {args.fasta}"
                    )
                if builder is None:
                    builder = SeqBuilder(
                        reference_dict[ref_name], ref_name, args.mapqth
                    )

                if ref_name != builder.seqname:
                    seq_entry = builder.toSeqEntry(
                        mcsnp=args.mcsnp,
                        mfsnp=args.mfsnp,
                        mcindel=args.mcindel,
                        mfindel=args.mfindel,
                    )
                    writer.write(str(seq_entry))
                    seen_sequences.add(builder.seqname)
                    if ref_name in seen_sequences:
                        parser.error(
                            f"{args.infile} is not sorted by reference ({ref_name} appears in several blocks); sort it first"
                        )
                    builder = SeqBuilder(
                        reference_dict[ref_name], ref_name, args.mapqth
                    )

                weight = 1.0
                if model is not None:
                    if ref_name != pre_name:
                        pre_name, pre = (
                            ref_name,
                            GCModel.prefix(reference_dict[ref_name]),
                        )
                    st, en, _ = fragment_span(read)
                    gcv = GCModel.span_gc(pre, st, en)
                    weight = model.weight(gcv)
                    r = gcreads[ref_name]
                    r[0] += 1
                    r[1] += weight
                    r[2] += 0 if model.in_support(gcv) else 1
                builder.add_read(pos, cigar, mapq, read_sequence, weight)

        if builder is not None:
            seq_entry = builder.toSeqEntry(
                args.mcsnp, args.mfsnp, args.mcindel, args.mfindel
            )
            writer.write(str(seq_entry))
            seen_sequences.add(seq_entry.seqname)

        for ref_name, ref_sequence in reference_dict.items():
            if ref_name not in seen_sequences:
                empty_builder = SeqBuilder(ref_sequence, ref_name, args.mapqth)
                empty_entry = empty_builder.toSeqEntry(
                    args.mcsnp, args.mfsnp, args.mcindel, args.mfindel
                )
                writer.write(str(empty_entry))

        # per sequence: how much of its coverage rests on GC where the SCGs give no support
        if model is not None and args.outfile:
            rows = ["seqid\treads\tmean_weight\tfrac_outside_scg_gc"]
            for name in reference_dict:
                n, w, out = gcreads.get(name, (0, 0.0, 0))
                rows.append(
                    f"{name}\t{n}\t{w / n if n else 1.0:.4f}\t{out / n if n else 0.0:.4f}"
                )
            Path(f"{args.outfile}.gcreads.tsv").write_text("\n".join(rows) + "\n")


if __name__ == "__main__":
    main()
