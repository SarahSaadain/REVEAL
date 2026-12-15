"""Plots for the two local thinning tests of REVEAL copy numbers.
1. all reads thinned (runs/):      estimate vs full-data value
2. only SCG reads thinned (scgruns/): estimate vs full-data value / fraction
Usage: plot_thinning.py <acc_demo dir> <out dir>"""

import glob
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, INK2, GRID, SURF = "#0b0b0b", "#52514e", "#e4e3df", "#fcfcfb"
BINS = [0, 0.5, 1, 3, 1e4]
BIN_LABELS = ["<0.5x", "0.5-1x", "1-3x", ">=3x"]
plt.rcParams.update(
    {
        "font.size": 10,
        "axes.edgecolor": INK2,
        "axes.labelcolor": INK,
        "xtick.color": INK2,
        "ytick.color": INK2,
        "axes.facecolor": SURF,
        "figure.facecolor": SURF,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)


def load(pattern):
    d = pd.concat(
        pd.read_csv(f, sep="\t").assign(file=Path(f).name) for f in glob.glob(pattern)
    )
    d["sample"] = d.sampleid.str.rsplit("_f", n=1).str[0]
    d["frac"] = d.sampleid.str.rsplit("_f", n=1).str[1].astype(float)
    d["set"] = np.where(d["sample"].str.startswith("Clup"), "dog AMY2B", "Tni TEs")
    return d[~d.seqid.str.endswith("_scg")]


def compare(d, expected_div_frac):
    full = d[d.frac == 1][["sample", "seqid", "median_cov"]].rename(
        columns={"median_cov": "full"}
    )
    t = d[d.frac < 1].merge(full, on=["sample", "seqid"])
    t = t[t.full >= 0.5].copy()
    t["expected"] = t.full / t.frac if expected_div_frac else t.full
    t["shift"] = 100 * (t.median_cov / t.expected - 1)
    t["ratio"] = t.median_cov / t.expected
    t["inside"] = np.nan
    if "cn_lo" in t:
        has = t.cn_lo.notna()
        t.loc[has, "inside"] = ((t.cn_lo <= t.expected) & (t.expected <= t.cn_hi))[
            has
        ].astype(float)
    return t


def style(ax, ylabel):
    ax.set_xscale("log")
    ax.grid(True, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    ax.set_xlabel("SCG depth of the thinned sample (x, log scale)")
    ax.set_ylabel(ylabel)
    for x in (0.5, 1, 3):
        ax.axvline(x, color=INK2, linewidth=0.6, linestyle=":")


def shift_panel(ax, t, series, title):
    for (name, sel), colour in zip(series, (BLUE, ORANGE, AQUA)):
        g = (
            t[sel(t)]
            .groupby(["sample", "frac"])
            .agg(depth=("scg_depth", "first"), ratio=("ratio", "median"))
        )
        ax.scatter(
            g.depth,
            g["ratio"],
            s=28,
            color=colour,
            edgecolor=SURF,
            linewidth=1.5,
            label=name,
            zorder=3,
        )
    ax.axhline(1, color=INK, linewidth=1)
    style(ax, "estimate / expected (median per sample, log scale)")
    ax.set_yscale("log", base=2)
    ticks = [2**k for k in range(-2, 6) if 2**k <= max(1.5, ax.get_ylim()[1])]
    ax.set_yticks(ticks, [f"{v:g}" for v in ticks])
    ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.set_title(title, loc="left", color=INK, fontsize=11)
    ax.legend(frameon=False, loc="upper right")


def coverage_panel(ax, t, title):
    t = t[t.inside.notna()].copy()
    t["bin"] = pd.cut(t.scg_depth, BINS, labels=BIN_LABELS)
    g = t.groupby("bin", observed=False).inside.agg(["mean", "size"])
    x = np.arange(len(g))
    ax.bar(x, 100 * g["mean"], width=0.6, color=BLUE, zorder=3)
    for xi, (m, n) in zip(x, g.itertuples(index=False)):
        if n:
            ax.text(
                xi,
                100 * m - 3,
                f"{100 * m:.0f} %",
                ha="center",
                va="top",
                fontsize=9,
                color="white",
                weight="bold",
            )
            ax.text(
                xi, 3, f"n={n}", ha="center", va="bottom", fontsize=8, color="white"
            )
    ax.axhline(95, color=INK, linewidth=1, linestyle="--")
    ax.text(-0.45, 96, "target 95 %", ha="left", va="bottom", fontsize=8, color=INK)
    ax.set_xticks(x, g.index.astype(str))
    ax.set_ylim(0, 112)
    ax.set_xlabel("SCG depth of the thinned sample")
    ax.set_ylabel("interval contains expected value (%)")
    ax.grid(True, axis="y", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    ax.set_title(title, loc="left", color=INK, fontsize=11)


def main(base, out):
    base, out = Path(base), Path(out)
    # test 1: all reads thinned, window median only
    t1 = compare(load(str(base / "runs/*.covstats.tsv")), expected_div_frac=False)
    fig, axs = plt.subplots(
        1, 2, figsize=(12, 4.6), gridspec_kw={"width_ratios": [1.4, 1]}
    )
    shift_panel(
        axs[0],
        t1,
        [
            ("insect TE library (8 samples)", lambda d: d.set == "Tni TEs"),
            ("dog AMY2B (5 samples)", lambda d: d.set == "dog AMY2B"),
        ],
        "All reads thinned: estimate vs full data (window median)",
    )
    coverage_panel(axs[1], t1, "95 % interval contains the full-data value")
    fig.tight_layout()
    fig.savefig(out / "thinning_all_reads.png", dpi=200)

    # test 2: only SCG reads thinned, old median vs window median
    d2 = load(str(base / "scgruns/*.covstats.tsv"))
    d2["window"] = np.where(d2.file.str.contains(".w0."), "old median", "window median")
    t2 = pd.concat(compare(g, expected_div_frac=True) for _, g in d2.groupby("window"))
    fig, axs = plt.subplots(
        1, 2, figsize=(12, 4.6), gridspec_kw={"width_ratios": [1.4, 1]}
    )
    shift_panel(
        axs[0],
        t2,
        [
            ("window median (250 bp)", lambda d: d.window == "window median"),
            ("old plain median", lambda d: d.window == "old median"),
        ],
        "Only SCG reads thinned: estimate vs full data / fraction",
    )
    coverage_panel(
        axs[1],
        t2[t2.window == "window median"],
        "95 % interval contains expected value (window median)",
    )
    refused = []
    for w, label in (("w0", "old median"), ("w250", "window median")):
        logs = glob.glob(str(base / f"scgruns/*_f*.{w}.log"))
        n_ref = sum(1 for f in logs if "Insufficient coverage" in open(f).read())
        refused.append(f"{label}: {n_ref}/{len(logs)}")
    axs[0].text(
        0.01,
        0.02,
        "refused by the guard: " + ", ".join(refused),
        transform=axs[0].transAxes,
        fontsize=8,
        color=INK2,
    )
    fig.tight_layout()
    fig.savefig(out / "thinning_scg_only.png", dpi=200)

    # numbers for the text
    for name, t, key in (("all reads", t1, "set"), ("SCG only", t2, "window")):
        t = t.assign(bin=pd.cut(t.scg_depth, BINS, labels=BIN_LABELS))
        print(f"== {name}")
        print(
            t.groupby([key, "bin"], observed=True)
            .agg(
                n_sets=("sampleid", "nunique"),
                median_shift=("shift", "median"),
                q10=("shift", lambda s: s.quantile(0.1)),
                q90=("shift", lambda s: s.quantile(0.9)),
                inside=("inside", "mean"),
            )
            .round(1)
            .to_string()
        )


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
