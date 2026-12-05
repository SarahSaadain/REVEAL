#!/usr/bin/env python3
"""
Fit a sample's GC model from reads mapped to a genome, for bam2so --gc-model-in.

bam2so --gc-correct learns the GC bias from the reads on the single-copy genes. BUSCO SCGs are
GC-rich, so AT-rich features (e.g. AMY genes) can fall outside the GC range they support. This
command learns the same curve (GCModel, same fragment GC definition) from genome regions given as
BED, which can cover a wider GC range. Use unique, single-copy regions: leave out repeats (BED, or
--mask-lower on a soft-masked genome), N stretches and sex chromosomes. Each region is used as its
own sequence; fragments must lie fully inside a region. Keep the BED to a few tens of Mb: the fit
scans every region once per fragment length.

Usage
-----
    REVEAL gcmodel --infile sample.bam --fasta genome.fa --bed regions.bed --outfile sample.gcmodel.tsv
    REVEAL bam2so --infile lib.bam --fasta library.fa --gc-model-in sample.gcmodel.tsv --outfile lib.so

Authors
-------
    Robert Kofler
    Sarah Saadain
"""

import argparse
import logging
from pathlib import Path

import pysam

from modules import GCModel, fragment_span, usable_read
from version import __version__

log = logging.getLogger(__name__)
_LOWER_TO_N = str.maketrans("acgtn", "NNNNN")


def region_fragments(aln, contig, start, end, mapqth):
    """Fragments (region-relative start, end) of the reads lying fully inside [start, end)."""
    out = []
    for read in aln.fetch(contig, start, end):
        # same read filter as bam2so, so both curves count the same fragments
        if not usable_read(read) or read.mapping_quality < mapqth:
            continue
        st, en, count = fragment_span(read)
        if count and st >= start and en <= end:
            out.append((st - start, en - start))
    return out


def main():
    logging.basicConfig(
        level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s"
    )
    parser = argparse.ArgumentParser(
        description="Fit a sample's GC model from genome reads, for bam2so --gc-model-in.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument(
        "--infile",
        required=True,
        type=Path,
        metavar="FILE",
        help="Indexed BAM or CRAM of the sample's reads on the genome.",
    )
    parser.add_argument(
        "--fasta",
        required=True,
        type=Path,
        metavar="FILE",
        help="Indexed genome FASTA the reads were mapped to.",
    )
    parser.add_argument(
        "--bed",
        required=True,
        type=Path,
        metavar="FILE",
        help="Regions to learn from (chrom, start, end; 0-based).",
    )
    parser.add_argument(
        "--mapqth",
        type=int,
        default=5,
        metavar="N",
        help="Minimum mapping quality of reads used (default: 5, as bam2so).",
    )
    parser.add_argument(
        "--mask-lower",
        action="store_true",
        dest="masklower",
        help="Treat soft-masked (lower-case) bases as N, so repeats are left out.",
    )
    parser.add_argument(
        "--min-fragments",
        type=int,
        default=5000,
        metavar="N",
        dest="minfrag",
        help="Skip the model (all weights 1) below this many fragments (default: 5000).",
    )
    parser.add_argument(
        "--outfile",
        "-o",
        required=True,
        type=Path,
        metavar="FILE",
        help="GC model TSV.",
    )
    parser.add_argument(
        "--version", action="version", version=f"%(prog)s {__version__}"
    )
    args = parser.parse_args()

    for f in (args.infile, args.fasta, args.bed):
        if not f.is_file():
            parser.error(f"File not found: {f}")

    fa = pysam.FastaFile(str(args.fasta))
    aln = pysam.AlignmentFile(
        str(args.infile),
        "rc" if str(args.infile).lower().endswith(".cram") else "rb",
        reference_filename=str(args.fasta),
    )
    prefixes, frags = {}, []
    for line in args.bed.read_text().splitlines():
        if not line.strip() or line.startswith(("#", "track", "browser")):
            continue
        try:
            contig, start, end = line.split()[:3]
            start, end = int(start), int(end)
        except ValueError:
            parser.error(f"bad BED line: {line!r}")
        if contig not in fa.references or contig not in aln.references:
            parser.error(f"BED contig {contig} is not in both the FASTA and the BAM")
        name = f"{contig}:{start}-{end}"
        if name in prefixes:  # duplicate line: would count its fragments twice
            continue
        seq = fa.fetch(contig, start, end)
        if args.masklower:
            seq = seq.translate(_LOWER_TO_N)
        prefixes[name] = GCModel.prefix(seq)
        frags += [
            (name, s, e)
            for s, e in region_fragments(aln, contig, start, end, args.mapqth)
        ]
    log.info("%d regions, %d fragments", len(prefixes), len(frags))

    try:
        model = GCModel(min_fragments=args.minfrag).fit(prefixes, frags)
    except Exception as e:
        log.error(str(e))
        raise SystemExit(1)
    (log.warning if model.skipped else log.info)(model.summary())
    args.outfile.write_text(model.to_tsv())


if __name__ == "__main__":
    main()
