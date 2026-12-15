#!/usr/bin/env python3
"""
Compute per-position indel statistics from a single .so file.

Output is a TSV with one row per indel event, intended as input for
compare_indelstats.py. For SNP statistics see so2snpstats.py.

Usage
-----
    REVEAL indelstats --so sample1.so --sample-id Dmel1933_SL07
    REVEAL indelstats --so sample1.so --sample-id Dmel1933_SL07 --outfile out.indelstats.tsv

Output columns
--------------
  seqid             sequence name
  pos               1-based start position of the indel
  sampleid          value of --sample-id
  type              ins | del
  cov               coverage at the position immediately before the indel
  indel_length      length of the insertion or deletion in bp
  indel_count       number of supporting reads
  indel_freq        supporting reads / read depth before the indel (from bam2so)

Authors
-------
    Robert Kofler
    Sarah Saadain
"""

import argparse
import csv
import logging
from pathlib import Path

from cli import add_common_args, setup_logging
from modules import SeqEntryReader, Writer

log = logging.getLogger(__name__)

_COLS = [
    "seqid",
    "pos",
    "sampleid",
    "type",
    "cov",
    "indel_length",
    "indel_count",
    "indel_freq",
]


def _indel_records(se, sample_id: str) -> list[dict]:
    """Extract one record per indel event from a SeqEntry."""
    records = []
    cov = se.cov
    for indel in se.indellist:
        p = indel.pos  # 0-based
        # coverage is taken one position before the indel, matching toSeqEntry convention
        cov_p = cov[p - 1] if p > 0 and (p - 1) < len(cov) else 0.0
        # bam2so's count / unweighted depth; cov is GC-weighted after --gc-correct
        if indel.freq is not None:
            freq = round(indel.freq, 4)
        else:  # .so from before 1.2.0
            freq = round(indel.count / cov_p, 4) if cov_p > 0 else 0.0

        records.append(
            {
                "seqid": se.seqname,
                "pos": p + 1,
                "sampleid": sample_id,
                "type": indel.type,
                "cov": round(cov_p, 3),
                "indel_length": indel.length,
                "indel_count": round(indel.count, 3),
                "indel_freq": freq,
            }
        )
    return records


def compute_indelstats(filepath: Path, sample_id: str, outfile: Path) -> int:
    """Stream per-position INDEL stats to outfile, one scaffold at a time (memory: one scaffold).
    Written to <outfile>.tmp and renamed at the end, so a failed run leaves no partial table."""
    n_written = 0
    with Writer(str(outfile)) as w:
        out = csv.DictWriter(
            w.file_handle, fieldnames=_COLS, delimiter="\t", lineterminator="\n"
        )
        out.writeheader()
        for se in SeqEntryReader(str(filepath), need_ambcov=False):
            records = _indel_records(se, sample_id)
            out.writerows(records)
            n_written += len(records)
    return n_written


def main():
    parser = argparse.ArgumentParser(
        description="Compute per-position indel stats from a single .so file.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument(
        "--so", required=True, type=Path, metavar="FILE", help="Input .so file."
    )
    parser.add_argument(
        "--sample-id",
        required=True,
        dest="sample_id",
        metavar="ID",
        help="Sample identifier written into the output (e.g. Dmel1933_SL07).",
    )
    parser.add_argument(
        "--outfile",
        "-o",
        type=Path,
        default=None,
        metavar="FILE",
        help="Output TSV (default: <sample_id>.indelstats.tsv).",
    )

    add_common_args(parser)
    args = parser.parse_args()
    setup_logging(args, to_stdout=False)

    if not args.so.is_file():
        parser.error(f"File not found: {args.so}")

    outfile = args.outfile or Path(f"{args.sample_id}.indelstats.tsv")

    log.info("Parsing %s (sample_id=%s)", args.so.name, args.sample_id)
    n = compute_indelstats(args.so, args.sample_id, outfile)
    log.info("Indels → %s  (%d events)", outfile, n)


if __name__ == "__main__":
    main()
