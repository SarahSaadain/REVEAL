#!/usr/bin/env python3
"""
Compare per-sequence stats across samples and flag sequences of interest.

Input is two or more .covstats.tsv files produced by so2covstats.py.
Output has one row per sequence with per-sample columns side by side,
cross-sample metrics, and flags.

Copy number flags (median_cov used as SCG-normalised copy number proxy)
-----------------------------------------------------------------------
CN_FC        log2(max/min) of median_cov across samples exceeds --cn-fc threshold.
             Catches relative shifts at low copy number (e.g. 1 -> 5, log2FC = 2.32).
CN_ABS       max - min of median_cov across samples exceeds --cn-abs threshold.
             Catches large absolute shifts at high copy number (e.g. 50 -> 70).
CN_GAINLOSS  median_cov is 0 in at least one sample and >= --cn-gainloss in another.
             Gain or loss of a whole sequence: CN_FC cannot see this because
             log2FC is undefined when the minimum is 0.

A sequence is flagged if ANY flag applies. Multiple flags are pipe-separated.

Usage
-----
    REVEAL covcompare --stats s1.covstats.tsv s2.covstats.tsv --cn-fc 1.0 --cn-abs 10

    REVEAL covcompare --stats *.covstats.tsv --cn-fc 1.0 --cn-abs 10 --outfile results.tsv

    # only show flagged sequences in terminal and output
    REVEAL covcompare --stats *.covstats.tsv --cn-fc 1.0 --cn-abs 10 --flagged-only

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
from modules import Writer

log = logging.getLogger(__name__)

# Per-sample columns to carry into the wide output
# These are written as {metric}__{sampleid} in the final table
PER_SAMPLE_COLS = [
    "median_cov",
    "mean_cov",
    "mad_cov",
    "cv_cov",
    "max_cov",
    "breadth_cov",
    "n_snps",
    "snp_density",
    "median_alt",
]


# ── loading ───────────────────────────────────────────────────────────────────


def load_stats(
    files: list[Path], keys: tuple = ("seqid",), allow_empty: bool = False
) -> pd.DataFrame:
    """
    Load and concatenate per-sample stats TSVs (covstats, snpstats or indelstats).
    Exits when a file is missing, has no rows (unless allow_empty), shares a sampleid
    with an earlier file, or repeats a (keys..., sampleid) row.
    """
    frames, seen = [], set()
    for fp in files:
        if not fp.is_file():
            log.error("File not found: %s", fp)
            sys.exit(1)
        log.info("Loading %s", fp.name)
        df = pd.read_csv(fp, sep="\t")
        if df.empty and not allow_empty:
            log.error("File has no data rows: %s", fp)
            sys.exit(1)
        # two files with one sample id would be merged into one sample without a trace
        ids = set(df["sampleid"].astype(str))
        if ids & seen:
            log.error(
                "Sample id(s) %s appear in more than one file (%s); give each sample its own --sample-id",
                ", ".join(sorted(ids & seen)),
                fp,
            )
            sys.exit(1)
        seen |= ids
        frames.append(df)

    combined = pd.concat(frames, ignore_index=True)

    subset = [*keys, "sampleid"]
    dupes = combined.duplicated(subset=subset)
    if dupes.any():
        log.error(
            "Duplicate (%s) rows found:\n%s",
            ", ".join(subset),
            combined[dupes][subset].to_string(index=False),
        )
        sys.exit(1)

    return combined


# ── wide format ───────────────────────────────────────────────────────────────


def pivot_to_wide(long_df: pd.DataFrame) -> tuple[pd.DataFrame, list[str]]:
    """
    Pivot long-format stats (one row per seqid x sampleid) to wide format
    (one row per seqid).

    Column naming: {metric}__{sampleid}

    Cross-sample columns added for copy number (median_cov):
      cn_min      : lowest median_cov across samples
      cn_max      : highest median_cov across samples
      cn_abs      : cn_max - cn_min  (absolute copy number range)
      cn_log2fc   : log2(cn_max / cn_min)  (relative shift; NaN if cn_min == 0)
    """
    if long_df.empty:
        return pd.DataFrame(), []

    samples = sorted(long_df["sampleid"].unique())

    # pivot all per-sample metrics at once
    # tolerate stats files written by an older version that lack some columns
    value_cols = [c for c in PER_SAMPLE_COLS if c in long_df.columns]
    wide = long_df.pivot(index="seqid", columns="sampleid", values=value_cols)
    wide.columns = [f"{metric}__{sample}" for metric, sample in wide.columns]
    wide = wide.reset_index()

    # seq_len is identical across samples for the same sequence
    seq_len_df = long_df.groupby("seqid")["seq_len"].max().reset_index()
    wide = wide.merge(seq_len_df, on="seqid", how="left")

    # --- cross-sample copy number metrics ---
    cn_cols = [
        f"median_cov__{s}" for s in samples if f"median_cov__{s}" in wide.columns
    ]

    # coerce: a non-numeric token in any input file makes the pivoted block
    # object dtype, and object division by 0 raises instead of giving inf
    cn = wide[cn_cols].apply(pd.to_numeric, errors="coerce")

    wide["cn_min"] = cn.min(axis=1)
    wide["cn_max"] = cn.max(axis=1)
    wide["cn_abs"] = (wide["cn_max"] - wide["cn_min"]).round(3)

    # log2FC is undefined when cn_min is 0; mask the denominator so those rows
    # become NaN instead of dividing by zero
    wide["cn_log2fc"] = np.log2(
        wide["cn_max"] / wide["cn_min"].where(wide["cn_min"] > 0)
    ).round(3)

    return wide, samples


# ── flagging ──────────────────────────────────────────────────────────────────


def add_flags(
    wide_df: pd.DataFrame,
    cn_fc_threshold: float,
    cn_abs_threshold: float,
    cn_gainloss_threshold: float,
) -> pd.DataFrame:
    """
    Add 'flag' (pipe-separated reasons) and 'flagged' (bool) columns.

    CN_FC   cn_log2fc >= cn_fc_threshold
            Catches relative copy number shifts (sensitive at low copy number).
            Example: 1 -> 5  gives log2FC 2.32; threshold of 1.0 means a 2x change.

    CN_ABS  cn_abs >= cn_abs_threshold
            Catches large absolute shifts (sensitive at high copy number).
            Example: 50 -> 70 gives cn_abs 20; set threshold accordingly.

    CN_GAINLOSS
            cn_min == 0 and cn_max >= cn_gainloss_threshold
            Gain or loss of a whole sequence. CN_FC is blind here (log2FC is
            NaN when cn_min is 0) and CN_ABS misses it whenever cn_max is
            below its threshold.
    """
    df = wide_df.copy()

    flags = pd.DataFrame(index=df.index)
    flags["CN_FC"] = df["cn_log2fc"].notna() & (df["cn_log2fc"] >= cn_fc_threshold)
    flags["CN_ABS"] = df["cn_abs"] >= cn_abs_threshold
    flags["CN_GAINLOSS"] = (df["cn_min"] == 0) & (df["cn_max"] >= cn_gainloss_threshold)

    df["flag"] = flags.apply(
        lambda row: "|".join(k for k, v in row.items() if v), axis=1
    )
    df["flagged"] = df["flag"].str.len() > 0
    return df


# ── column ordering ───────────────────────────────────────────────────────────


def reorder_columns(df: pd.DataFrame, samples: list[str]) -> pd.DataFrame:
    """
    Readable column order:
      seqid | seq_len | flag | flagged
      cross-sample CN metrics
      per-metric blocks: all samples for median_cov, then mad_cov, ...
    """
    head = ["seqid", "seq_len", "flag", "flagged"]
    cn_summary = ["cn_min", "cn_max", "cn_abs", "cn_log2fc"]
    per_sample = [
        f"{metric}__{s}"
        for metric in PER_SAMPLE_COLS
        for s in samples
        if f"{metric}__{s}" in df.columns
    ]
    ordered = head + cn_summary + per_sample
    rest = [c for c in df.columns if c not in ordered]
    return df[ordered + rest]


# ── main ──────────────────────────────────────────────────────────────────────


def main():
    parser = argparse.ArgumentParser(
        description="Compare per-sequence stats across samples and flag sequences of interest.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )

    parser.add_argument(
        "--stats",
        nargs="+",
        required=True,
        type=Path,
        metavar="FILE",
        help="Two or more .covstats.tsv files produced by so2covstats.py.",
    )
    parser.add_argument(
        "--outfile",
        "-o",
        type=Path,
        metavar="FILE",
        default=None,
        help="Output TSV file (default: comparison.tsv).",
    )
    parser.add_argument(
        "--flagged-only",
        action="store_true",
        help="Only output sequences that have at least one flag.",
    )

    thresh = parser.add_argument_group("flagging thresholds")
    thresh.add_argument(
        "--cn-fc",
        type=float,
        default=2,
        metavar="FLOAT",
        help=(
            "log2 fold-change threshold for CN_FC flag. "
            "1.0 = 2x change, 2.32 = 5x change. "
            "Example: --cn-fc 1.0"
        ),
    )
    thresh.add_argument(
        "--cn-abs",
        type=float,
        default=10,
        metavar="FLOAT",
        help=(
            "Absolute copy number difference threshold for CN_ABS flag. "
            "Example: --cn-abs 10  flags sequences where max-min median_cov >= 10."
        ),
    )
    thresh.add_argument(
        "--cn-gainloss",
        type=float,
        default=1,
        metavar="FLOAT",
        help=(
            "Gain/loss threshold for CN_GAINLOSS flag: median_cov is 0 in at "
            "least one sample and >= this value in another. "
            "Example: --cn-gainloss 2  flags 0 -> 2 but not 0 -> 1."
        ),
    )

    add_common_args(parser)
    args = parser.parse_args()
    setup_logging(args, to_stdout=False)

    if len(args.stats) < 2:
        parser.error("--stats requires at least two files to compare.")

    outfile = args.outfile if args.outfile else Path("comparison.tsv")

    # --- load and process ---
    long_df = load_stats(args.stats)
    wide, samples = pivot_to_wide(long_df)
    wide = add_flags(wide, args.cn_fc, args.cn_abs, args.cn_gainloss)
    wide = reorder_columns(wide, samples)

    # sort: flagged sequences first, then by cn_abs descending within each group
    wide = wide.sort_values(
        ["flagged", "cn_abs"], ascending=[False, False]
    ).reset_index(drop=True)

    if args.flagged_only:
        n_before = len(wide)
        wide = wide[wide["flagged"]]
        log.info("--flagged-only: %d / %d sequences retained", len(wide), n_before)

    with Writer(str(outfile)) as w:  # .tmp, renamed on success
        wide.to_csv(w.file_handle, sep="\t", index=False)
    log.info("Comparison written to %s  (%d sequences)", outfile, len(wide))

    # terminal preview: key columns only
    preview_cols = ["seqid", "flag", "cn_min", "cn_max", "cn_abs", "cn_log2fc"]
    # add one median_cov column per sample so copy number is visible per sample
    preview_cols += [
        f"median_cov__{s}" for s in samples if f"median_cov__{s}" in wide.columns
    ]
    preview_cols = [c for c in preview_cols if c in wide.columns]

    pd.set_option("display.max_columns", None)
    pd.set_option("display.width", 200)
    pd.set_option("display.max_colwidth", 50)
    print(
        f"\nTop sequences (flagged first, then by cn_abs; full details in {outfile}):"
    )
    print(wide[preview_cols].head(10).to_string(index=False))

    # flag summary
    print(f"\nFlagged: {wide['flagged'].sum()} / {len(wide)} sequences")
    all_flags = wide["flag"].str.split("|").explode()
    all_flags = all_flags[all_flags.str.len() > 0]
    if not all_flags.empty:
        print("Reason counts:")
        print(all_flags.value_counts().to_string())


if __name__ == "__main__":
    main()
