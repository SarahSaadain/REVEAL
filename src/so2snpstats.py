#!/usr/bin/env python3
"""
Compute per-position SNP statistics from a single .so file.

Output is a TSV with one row per SNP position, intended as input for
compare_snpstats.py. For indel statistics see so2indelstats.py.

Usage
-----
    REVEAL snpstats --so sample1.so --sample-id Dmel1933_SL07
    REVEAL snpstats --so sample1.so --sample-id Dmel1933_SL07 --outfile out.snpstats.tsv

Output columns
--------------
  seqid             sequence name
  pos               1-based position in the reference
  sampleid          value of --sample-id
  cov               coverage at this position
  refc              reference base
  A  T  C  G        absolute read counts for each base
  A_freq .. G_freq  count / (A+T+C+G) for each base
  major_alt         non-reference base with the highest count
  major_alt_freq    major_alt count / (A+T+C+G)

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
    "cov",
    "refc",
    "A",
    "T",
    "C",
    "G",
    "A_freq",
    "T_freq",
    "C_freq",
    "G_freq",
    "major_alt",
    "major_alt_freq",
]


def _snp_records(se, sample_id: str) -> list[dict]:
    """Extract one record per SNP position from a SeqEntry."""
    records = []
    cov = se.cov
    for snp in se.snplist:
        p = snp.pos  # 0-based
        c = cov[p] if p < len(cov) else 0.0
        # frequencies over the base counts, not cov: with --gc-correct cov is weighted, counts are not
        d = snp.ac + snp.tc + snp.cc + snp.gc

        a_freq = round(snp.ac / d, 4) if d > 0 else 0.0
        t_freq = round(snp.tc / d, 4) if d > 0 else 0.0
        c_freq = round(snp.cc / d, 4) if d > 0 else 0.0
        g_freq = round(snp.gc / d, 4) if d > 0 else 0.0

        alts = {
            b: cnt
            for b, cnt in (("A", snp.ac), ("T", snp.tc), ("C", snp.cc), ("G", snp.gc))
            if b != snp.refc and cnt > 0
        }
        major_alt = max(alts, key=alts.get) if alts else ""
        major_alt_freq = round(alts[major_alt] / d, 4) if (major_alt and d > 0) else 0.0

        records.append(
            {
                "seqid": se.seqname,
                "pos": p + 1,
                "sampleid": sample_id,
                "cov": round(c, 3),
                "refc": snp.refc,
                "A": round(snp.ac, 3),
                "T": round(snp.tc, 3),
                "C": round(snp.cc, 3),
                "G": round(snp.gc, 3),
                "A_freq": a_freq,
                "T_freq": t_freq,
                "C_freq": c_freq,
                "G_freq": g_freq,
                "major_alt": major_alt,
                "major_alt_freq": major_alt_freq,
            }
        )
    return records


def compute_snpstats(filepath: Path, sample_id: str, outfile: Path) -> int:
    """Stream per-position SNP stats to outfile, one scaffold at a time (memory: one scaffold).
    Written to <outfile>.tmp and renamed at the end, so a failed run leaves no partial table."""
    n_written = 0
    with Writer(str(outfile)) as w:
        out = csv.DictWriter(
            w.file_handle, fieldnames=_COLS, delimiter="\t", lineterminator="\n"
        )
        out.writeheader()
        for se in SeqEntryReader(str(filepath), need_ambcov=False):
            records = _snp_records(se, sample_id)
            out.writerows(records)
            n_written += len(records)
    return n_written


def main():
    parser = argparse.ArgumentParser(
        description="Compute per-position SNP stats from a single .so file.",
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
        help="Output TSV (default: <sample_id>.snpstats.tsv).",
    )

    add_common_args(parser)
    args = parser.parse_args()
    setup_logging(args, to_stdout=False)

    if not args.so.is_file():
        parser.error(f"File not found: {args.so}")

    outfile = args.outfile or Path(f"{args.sample_id}.snpstats.tsv")

    log.info("Parsing %s (sample_id=%s)", args.so.name, args.sample_id)
    n = compute_snpstats(args.so, args.sample_id, outfile)
    log.info("SNPs → %s  (%d positions)", outfile, n)


if __name__ == "__main__":
    main()
