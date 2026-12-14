#!/usr/bin/env python3
"""
Compute per-sequence coverage and SNP statistics from a single .so file.

Output is a TSV with one row per sequence, intended as input for compare_covstats.py.

Usage
-----
    REVEAL covstats --so sample1.so --sample-id Dmel1933_SL07 --outfile Dmel1933_SL07.covstats.tsv

Output columns
--------------
  seqid        sequence name
  sampleid     value of --sample-id

  Coverage
  seq_len      number of positions in the sequence
  median_cov   median of 250 bp window mean coverages (--window); copy-number proxy when SCG-normalised
  mean_cov     mean coverage; sensitive to spikes, compare against median_cov
  cn_lo, cn_hi 95 % bootstrap interval of median_cov (--bootstrap; NaN below 3 windows)
  scg_depth, depth_class, scg_cv  raw SCG depth of the sample, its class and the CV of the per-SCG depths (only with --norm-report)
  mad_cov      median absolute deviation of coverage (robust spread)
  cv_cov       MAD / median; scale-independent variation (NaN if median=0)
  max_cov      peak coverage
  breadth_cov  fraction of positions with coverage >= 0.1 (1 = fully covered)

  SNPs
  n_snps       total alt-allele observations across all positions
  snp_density  n_snps per 100 bp (length-normalised)
  median_alt   median alt-allele count across SNP positions

Authors
-------
    Robert Kofler
    Sarah Saadain
"""

import argparse
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from cli import add_common_args, setup_logging
from modules import SeqEntryReader, Writer, window_means, window_median

log = logging.getLogger(__name__)


def compute_stats(
    filepath: Path,
    sample_id: str,
    window: int = 0,
    bootstrap: int = 0,
    scg_suffix: str = "_scg",
    seed: int = 1,
) -> pd.DataFrame:
    """
    Stream through the .so file and compute per-sequence statistics in one pass.
    Never materialises per-position rows — memory is O(number of sequences).

    Coverage metrics
    ----------------
    seq_len     : number of positions in the sequence
    median_cov  : median over windows of `window` bp of the mean coverage per window
                  (window=0: plain median of all positions); used as copy number proxy
                  when data is SCG-normalised (1 = single copy, 2 = duplicated, etc.)
    mean_cov    : mean coverage across all positions; pulled up by coverage spikes,
                  so mean_cov >> median_cov signals a few very deep regions
    mad_cov     : median absolute deviation of coverage; robust spread measure
    cv_cov      : MAD / median; scale-independent coverage variation
    max_cov     : peak coverage (useful for spotting sharp spikes)
    breadth_cov : fraction of positions with coverage >= 0.1; 1 = fully covered,
                  values well below 1 indicate absent or partially deleted sequence

    SNP metrics
    -----------
    n_snps      : total number of alt allele observations across all positions
    snp_density : n_snps per 100 bp (length-normalised)
    median_alt  : median alt allele count across SNP positions
    """
    records = []
    wmeans = []  # window means per sequence, for the bootstrap interval

    for se in SeqEntryReader(str(filepath)):
        vals = np.asarray(se.cov, dtype=np.float32)
        seq_len = len(vals)
        wmeans.append(window_means(vals, window) if bootstrap > 0 else None)

        median_cov = window_median(vals, window)
        mean_cov = float(np.mean(vals))
        mad_cov = float(np.median(np.abs(vals - median_cov)))
        cv_cov = mad_cov / median_cov if median_cov > 0 else np.nan
        max_cov = float(np.max(vals))
        breadth_cov = float(np.mean(vals >= 0.1))

        alt_counts = [
            count
            for snp in se.snplist
            for base, count in (
                ("A", snp.ac),
                ("T", snp.tc),
                ("C", snp.cc),
                ("G", snp.gc),
            )
            if base != snp.refc and count > 0
        ]
        n_snps = len(alt_counts)
        snp_density = (n_snps / seq_len * 100) if seq_len > 0 else 0.0
        median_alt = float(np.median(alt_counts)) if alt_counts else 0.0

        records.append(
            {
                "seqid": se.seqname,
                "sampleid": sample_id,
                "seq_len": seq_len,
                "median_cov": round(median_cov, 3),
                "mean_cov": round(mean_cov, 3),
                "mad_cov": round(mad_cov, 3),
                "cv_cov": round(cv_cov, 3),
                "max_cov": round(max_cov, 3),
                "breadth_cov": round(breadth_cov, 3),
                "n_snps": n_snps,
                "snp_density": round(snp_density, 3),
                "median_alt": round(median_alt, 3),
            }
        )

    if not records:
        return pd.DataFrame()
    df = pd.DataFrame(records)
    if bootstrap > 0:
        df["cn_lo"], df["cn_hi"] = bootstrap_ci(df, wmeans, bootstrap, scg_suffix, seed)
    return df


def bootstrap_ci(
    df: pd.DataFrame, wmeans: list, nboot: int, scg_suffix: str, seed: int
):
    """
    95 % interval of each copy number (median_cov) by bootstrap.
    Each round resamples the feature's windows (median of window means) and the SCGs
    (median of their window medians, relative to its full-data value), and takes the ratio.
    So the interval grows with low depth, few windows (short features), patchy coverage
    and disagreeing SCGs. NaN for features with fewer than 3 windows.
    Systematic biases (short reads, diverged copies, cross-mapping) are not covered.
    """
    rng = np.random.default_rng(seed)
    is_scg = df["seqid"].str.endswith(scg_suffix).to_numpy()
    scg_meds = np.array(
        [np.median(w) for w, s in zip(wmeans, is_scg) if s and w is not None]
    )
    if len(scg_meds) >= 3 and np.median(scg_meds) > 0:
        pick = rng.integers(0, len(scg_meds), (nboot, len(scg_meds)))
        rel_factor = np.median(scg_meds[pick], axis=1) / np.median(scg_meds)
    else:
        rel_factor = np.ones(nboot)  # too few SCGs to resample: factor treated as exact
    lo, hi = [], []
    for w in wmeans:
        if w is None or len(w) < 3:
            lo.append(np.nan)
            hi.append(np.nan)
            continue
        pick = rng.integers(0, len(w), (nboot, len(w)))
        cn = np.median(w[pick], axis=1) / np.where(rel_factor > 0, rel_factor, np.nan)
        q = np.nanquantile(cn, [0.025, 0.975])
        lo.append(round(float(q[0]), 3))
        hi.append(round(float(q[1]), 3))
    return lo, hi


def main():
    parser = argparse.ArgumentParser(
        description="Compute per-sequence stats from a single .so file.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument(
        "--so",
        required=True,
        type=Path,
        metavar="FILE",
        help="Input .so file.",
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
        metavar="FILE",
        default=None,
        help="Output TSV file (default: <sample_id>.covstats.tsv).",
    )
    parser.add_argument(
        "--window",
        type=int,
        default=250,
        metavar="N",
        help="Window size in bp for median_cov: median of the mean coverages of N bp windows. "
        "0 uses the plain median of per-position coverage (old behaviour). (default: 250)",
    )

    parser.add_argument(
        "--bootstrap",
        type=int,
        default=200,
        metavar="N",
        help="Bootstrap rounds for the 95 %% copy-number interval cn_lo/cn_hi; 0 = off (default: 200). "
        "Needs --window > 0.",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=1,
        metavar="N",
        help="Random seed for the bootstrap (default: 1).",
    )
    parser.add_argument(
        "--scg-end",
        type=str,
        default="_scg",
        metavar="STR",
        dest="scgend",
        help="Suffix that identifies single-copy-gene entries (default: _scg).",
    )
    parser.add_argument(
        "--norm-report",
        type=Path,
        metavar="FILE",
        default=None,
        dest="norm_report",
        help="Report from REVEAL normalize; adds the sample's raw SCG depth and depth class to every row.",
    )

    add_common_args(parser)
    args = parser.parse_args()
    setup_logging(args, to_stdout=False)

    if not args.so.is_file():
        parser.error(f"File not found: {args.so}")

    outfile = args.outfile if args.outfile else Path(f"{args.sample_id}.covstats.tsv")

    log.info("Parsing %s (sample_id=%s)", args.so.name, args.sample_id)
    stats = compute_stats(
        args.so,
        args.sample_id,
        args.window,
        args.bootstrap if args.window > 0 else 0,
        args.scgend,
        args.seed,
    )

    if stats.empty:
        log.error("No coverage data found in %s. Exiting.", args.so)
        sys.exit(1)

    if args.norm_report:
        rep = pd.read_csv(args.norm_report, sep="\t")
        stats["scg_depth"] = rep.loc[0, "scg_depth"]
        stats["depth_class"] = rep.loc[0, "depth_class"]
        if "scg_cv" in rep.columns:  # reports from before 1.2.0 have none
            stats["scg_cv"] = rep.loc[0, "scg_cv"]

    with Writer(str(outfile)) as w:  # .tmp, renamed on success
        stats.to_csv(w.file_handle, sep="\t", index=False)
    log.info("Stats written to %s  (%d sequences)", outfile, len(stats))


if __name__ == "__main__":
    main()
