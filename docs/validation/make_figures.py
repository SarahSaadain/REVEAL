#!/usr/bin/env python3
"""Figures and summary numbers for docs/validation.md.

Reads the small tables in docs/validation/data/ and writes PNGs to docs/img/validation/.
Prints the summary numbers quoted in the document.

Usage:
  python docs/validation/make_figures.py
  python docs/validation/make_figures.py --refresh <results_dir>
      copy and cut the tables from a validation run first. <results_dir> holds
      results/ (Dmel), results_dog/ (dog) and results_hsap/ (human), see docs/validation.md.
"""

import glob
import os
import shutil
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = f"{HERE}/data"
IMG = os.path.join(HERE, "..", "img", "validation")

# colours: categorical slots 1-3 of a colour-blind checked palette; text and axes in neutral ink
OLD, NEW, THIRD = "#eb6834", "#2a78d6", "#1baf7a"
INK, INK2, MUTED, GRID = "#0b0b0b", "#52514e", "#898781", "#e1e0d9"
SURFACE = "#fcfcfb"
plt.rcParams.update(
    {
        "figure.facecolor": SURFACE,
        "axes.facecolor": SURFACE,
        "savefig.facecolor": SURFACE,
        "axes.edgecolor": "#c3c2b7",
        "axes.labelcolor": INK2,
        "xtick.color": INK2,
        "ytick.color": INK2,
        "text.color": INK,
        "axes.grid": True,
        "grid.color": GRID,
        "grid.linewidth": 0.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "font.size": 9,
        "axes.titlesize": 10,
        "legend.frameon": False,
        "lines.linewidth": 2,
    }
)
BINS = ["<1x", "1-3x", ">=3x"]


def plain(ax, ticks=None):
    """Log axes with plain tick labels (1, 10, 100 instead of 10^0)."""
    from matplotlib.ticker import FuncFormatter, NullFormatter

    for axis, scale in [(ax.xaxis, ax.get_xscale()), (ax.yaxis, ax.get_yscale())]:
        if scale == "log":
            if ticks:
                axis.set_ticks(ticks)
            axis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
            axis.set_minor_formatter(NullFormatter())


def lr(a, b):
    return np.log2(
        (a + 0.5) / (b + 0.5)
    )  # pseudocount of 0.5 copies keeps absent features finite


def pct(log2):
    return (2**log2 - 1) * 100


def depth_bin(d):
    return pd.cut(d, [0, 1, 3, 1e4], right=False, labels=BINS)


def refresh(src):
    """Copy the summary tables and cut the per-feature tables down to the full-data rows."""
    os.makedirs(DATA, exist_ok=True)
    for a, b in [
        ("results/lowdepth_schemes.tsv", "lowdepth_schemes.tsv"),
        ("results/sim_vs_truth_cutoffs.tsv", "dmel_sim_vs_truth_cutoffs.tsv"),
        ("results/sim_vs_truth.tsv", "dmel_sim_vs_truth.tsv"),
        ("results_dog/sim_vs_truth.tsv", "dog_sim_vs_truth.tsv"),
        ("results/chopped_vs_modern.tsv", "dmel_chopped_vs_modern.tsv"),
        ("results_dog/chopped_vs_modern.tsv", "dog_chopped_vs_modern.tsv"),
        ("results/scg_spread.tsv", "dmel_scg_spread.tsv"),
        ("results_dog/scg_spread.tsv", "dog_scg_spread.tsv"),
        ("results_dog/sim_vs_truth_per_te.tsv", "dog_sim_vs_truth_per_feature.tsv"),
        ("results_hsap/hsap_estimates.tsv", "hsap_estimates.tsv"),
        ("results_hsap/normtest2_hsap.tsv", "hsap_window_stats.tsv"),
    ]:
        shutil.copy(f"{src}/{a}", f"{DATA}/{b}")
    p = pd.read_csv(f"{src}/results/sim_vs_truth_per_te.tsv", sep="\t")
    cols = [
        "grp",
        "src",
        "family",
        "median_cov",
        "true_median",
        "true_median_div20",
        "true_median_div10",
        "true_median_div5",
    ]
    p[p.frac == 1][cols].to_csv(
        f"{DATA}/dmel_sim_vs_truth_per_te_f1.tsv", sep="\t", index=False
    )
    n = pd.read_csv(f"{src}/results/normtest2.tsv", sep="\t")
    n[n.src.str.match(r"Clup0[2-5]$")][
        ["grp", "src", "frac", "seqid", "scg", "median", "wmed250"]
    ].to_csv(f"{DATA}/dog_real_window_stats.tsv", sep="\t", index=False)
    rows = []
    for org, rdir in [("Dmel", "results"), ("dog", "results_dog")]:
        for grp in ["real_modern", "real_modern_chopped"]:
            for f in glob.glob(f"{src}/{rdir}/covstats/{grp}/*/f1.norm.tsv"):
                d = pd.read_csv(f, sep="\t", usecols=["seqid", "median_cov"])
                rows.append(d.assign(org=org, grp=grp, src=f.split("/")[-2]))
    pd.concat(rows)[["org", "grp", "src", "seqid", "median_cov"]].to_csv(
        f"{DATA}/chopped_vs_modern_per_feature_f1.tsv", sep="\t", index=False
    )


def read(name):
    return pd.read_csv(f"{DATA}/{name}", sep="\t")


def human():
    """Human AMY1A copy number per individual: old median (REVEAL output) and 250 bp window median."""
    n = read("hsap_window_stats.tsv")
    fac = n[n.scg == 1].groupby("ind")[["median", "wmed250"]].mean()
    depth = n[n.scg == 1].groupby("ind")["median"].mean().rename("depth")
    t = n[n.scg == 0].join(fac, on="ind", rsuffix="_f").join(depth, on="ind")
    t["wmed250"] = t.wmed250 / t.wmed250_f
    t["gene"] = t.seqid.str.split("_").str[0]
    e = read("hsap_estimates.tsv").rename(columns={"estimate": "current"})
    t = t.merge(
        e[["ind", "sample", "grp", "frac", "gene", "current", "truth"]],
        on=["ind", "gene"],
        validate="1:1",
    )
    return t[t.gene == "AMY1A"][
        ["ind", "sample", "grp", "frac", "depth", "truth", "current", "wmed250"]
    ]


def human_vs_full(h):
    full = h[h.frac == 1].set_index(["sample", "grp"])[["current", "wmed250"]]
    x = h[h.frac < 1].join(full, on=["sample", "grp"], rsuffix="_full")
    rows = []
    for m in ["current", "wmed250"]:
        rows.append(
            pd.DataFrame(
                {
                    "org": "human",
                    "grp": x.grp,
                    "src": x["sample"],
                    "frac": x.frac,
                    "depth": x.depth,
                    "scheme": m,
                    "med_pct": (x[m] / x[m + "_full"] - 1) * 100,
                }
            )
        )
    return pd.concat(rows)


def fig_depth(o, hv):
    """(a) shift vs the full data of the same reads, against SCG depth: old median vs window median."""
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.9), sharey=True)
    titles = {
        "Dmel": "D. melanogaster, 133 TEs\n(median over TEs per dataset)",
        "dog": "Dog AMY2B",
        "human": "Human AMY1A\n(one point per individual)",
    }
    top = 150
    for ax, org in zip(axes, ["Dmel", "dog", "human"]):
        p = hv if org == "human" else o[(o.org == org) & (o.test == "vs_full")]
        ax.axhspan(-20, 20, color=GRID, alpha=0.5, lw=0)
        ax.axhline(0, color="#c3c2b7", lw=1)
        for v in (1, 3):
            ax.axvline(v, color=MUTED, ls=":", lw=1)
        for m, c, lab, mk in [
            ("current", OLD, "plain median (old)", "o"),
            ("wmed250", NEW, "250 bp window median", "s"),
        ]:
            q = p[p.scheme == m]
            y = q.med_pct.clip(upper=top)
            ax.scatter(
                q.depth,
                y,
                s=30,
                color=c,
                marker=mk,
                edgecolor=SURFACE,
                linewidth=1,
                label=lab,
                zorder=3,
            )
            cut = q[q.med_pct > top]
            for _, r in cut.iterrows():
                ax.annotate(
                    f"{r.med_pct:+.0f} %",
                    (r.depth, top),
                    xytext=(6, -3),
                    textcoords="offset points",
                    fontsize=7.5,
                    color=INK2,
                )
        ax.set_xscale("log")
        plain(ax)
        ax.set_title(titles[org], loc="left")
        ax.set_xlabel("SCG depth (x, before normalisation)")
    axes[0].set_ylabel("copy-number shift vs full data (%)")
    axes[0].set_ylim(-110, top + 12)
    axes[0].legend(loc="upper right")
    fig.text(
        0.01,
        0.005,
        "Shaded band: within 20 %. Dotted lines: 1x and 3x. Values above +150 % are drawn at "
        "+150 % and labelled.",
        fontsize=7.5,
        color=MUTED,
    )
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(f"{IMG}/depth_shift.png", dpi=150)


def fig_truth(per_te, cut, h):
    """(b) simulated reads vs the copy number in the source assembly."""
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.9))
    ax = axes[0]
    x = per_te[per_te.true_median_div10 >= 1]
    lim = [0.7, x[["median_cov", "true_median_div10"]].max().max() * 1.5]
    ax.plot(lim, lim, color=MUTED, lw=1, ls="--")
    for g, c, lab, mk in [
        ("sim_modern", NEW, "modern length", "o"),
        ("sim_historic", OLD, "historic length + damage", "^"),
    ]:
        q = x[x.grp == g]
        ax.scatter(
            q.true_median_div10,
            q.median_cov,
            s=14,
            color=c,
            marker=mk,
            alpha=0.7,
            lw=0,
            label=lab,
        )
    ax.set(
        xscale="log",
        yscale="log",
        xlim=lim,
        ylim=lim,
        xlabel="assembly copy number (copies <= 10 % diverged)",
        ylabel="REVEAL estimate (copies)",
    )
    plain(ax)
    ax.set_title("D. melanogaster TEs, simulated reads, 20x", loc="left")
    ax.legend(loc="upper left")

    ax = axes[1]
    order = [
        ("true_median_div5", "<= 5 %"),
        ("true_median_div10", "<= 10 %"),
        ("true_median_div20", "<= 20 %"),
        ("true_median", "all"),
    ]
    c1 = cut[cut.frac == 1].set_index(["grp", "truth"])
    xs = np.arange(len(order))
    for g, c, lab, mk in [
        ("sim_modern", NEW, "modern length", "o"),
        ("sim_historic", OLD, "historic length + damage", "^"),
    ]:
        y = [pct(c1.loc[(g, k), "median_log2"]) for k, _ in order]
        ax.plot(xs, y, color=c, marker=mk, ms=7, label=lab)
    ax.axhline(0, color="#c3c2b7", lw=1)
    ax.set_xticks(xs, [lab for _, lab in order])
    ax.set(
        xlabel="divergence cut-off for counting assembly copies",
        ylabel="median shift vs truth (%)",
    )
    ax.set_title("D. melanogaster: effect of the truth cut-off", loc="left")
    ax.legend(loc="lower left")

    ax = axes[2]
    f1 = h[(h.frac == 1) & (h.grp != "anc")]
    lim = [0.5, 9]
    ax.plot(lim, lim, color=MUTED, lw=1, ls="--")
    for g, c, mk, fill, lab in [
        ("smo", NEW, "o", True, "simulated, modern length"),
        ("shi", NEW, "^", False, "simulated, ancient length + damage"),
        ("mod", OLD, "o", True, "real 1000 Genomes reads"),
        ("chp", OLD, "^", False, "real reads, chopped + damaged"),
    ]:
        q = f1[f1.grp == g]
        ax.scatter(
            q.truth,
            q.current,
            s=36,
            marker=mk,
            color=c if fill else SURFACE,
            edgecolor=c,
            lw=1.4,
            label=lab,
            zorder=3,
        )
    ax.set(
        xscale="log",
        yscale="log",
        xlim=lim,
        ylim=lim,
        xlabel="AMY1 copies per haplotype in the assembly",
        ylabel="REVEAL estimate (copies)",
    )
    plain(ax, [0.5, 1, 2, 3, 4, 6, 8])
    ax.set_title("Human AMY1A, full data", loc="left")
    ax.legend(loc="upper left", fontsize=7.5)
    fig.tight_layout()
    fig.savefig(f"{IMG}/sim_vs_truth.png", dpi=150)


def fig_chopped(cm, h):
    """(c) the same modern reads, chopped and damaged, vs the reads as they are."""
    fig, axes = plt.subplots(
        1, 2, figsize=(10, 3.9), gridspec_kw={"width_ratios": [1, 1.1]}
    )
    ax = axes[0]
    w = cm.pivot_table(
        index=["org", "src", "seqid"], columns="grp", values="median_cov"
    ).reset_index()
    d = w[(w.org == "Dmel") & ~w.seqid.str.endswith("_scg") & (w.real_modern >= 1)]
    lim = [0.7, d[["real_modern", "real_modern_chopped"]].max().max() * 1.5]
    ax.plot(lim, lim, color=MUTED, lw=1, ls="--")
    ax.scatter(d.real_modern, d.real_modern_chopped, s=14, color=NEW, alpha=0.7, lw=0)
    ax.set(
        xscale="log",
        yscale="log",
        xlim=lim,
        ylim=lim,
        xlabel="modern reads (copies)",
        ylabel="same reads, chopped + damaged (copies)",
    )
    plain(ax)
    ax.set_title("D. melanogaster TEs, 3 modern samples, full data", loc="left")

    ax = axes[1]
    rows = []
    for (org, src), g in w[
        ~w.seqid.str.endswith("_scg") & (w.real_modern >= 1)
    ].groupby(["org", "src"]):
        rows.append(
            (org, src, pct(np.median(lr(g.real_modern_chopped, g.real_modern))))
        )
    hf = (
        h[h.frac == 1]
        .pivot_table(index="sample", columns="grp", values="current")
        .dropna(subset=["chp"])
    )
    for s, r in hf.iterrows():
        rows.append(("human", s, (r.chp / r["mod"] - 1) * 100))
    r = pd.DataFrame(rows, columns=["org", "src", "shift"])
    names = {
        "Dmel": "D. melanogaster\n(median over TEs)",
        "dog": "Dog AMY2B",
        "human": "Human AMY1A",
    }
    for i, org in enumerate(["Dmel", "dog", "human"]):
        q = r[r.org == org]
        ax.scatter(
            q["shift"],
            np.full(len(q), i) + np.linspace(-0.12, 0.12, len(q)),
            s=40,
            color=NEW,
            edgecolor=SURFACE,
            lw=1,
            zorder=3,
        )
    ax.axvline(0, color="#c3c2b7", lw=1)
    ax.set_yticks(range(3), [names[o] for o in ["Dmel", "dog", "human"]])
    ax.set_ylim(2.6, -0.6)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("chopped + damaged vs modern reads (%)")
    ax.set_title("Shift per sample, full data", loc="left")
    fig.tight_layout()
    fig.savefig(f"{IMG}/chopped_vs_modern.png", dpi=150)
    return r


def fig_windows(o):
    """Window-size sweep: worst shift vs full data per depth bin, and median shift vs truth at >= 3x."""
    w = o[o.scheme.str.startswith("wmed")].assign(
        size=lambda v: v.scheme.str[4:].astype(int)
    )
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.7))
    for org, ls in [("Dmel", "-"), ("dog", "--")]:
        for b, c in zip(BINS, [OLD, NEW, THIRD]):
            p = w[(w.test == "vs_full") & (w.org == org) & (w.bin == b)]
            s = p.groupby("size").med_pct.apply(lambda v: v.abs().max())
            axes[0].plot(
                s.index, s.values, ls, color=c, marker="o", ms=4, label=f"{org}, {b}"
            )
        p = w[(w.test == "vs_truth") & (w.org == org) & (w.bin == ">=3x")]
        s = p.groupby("size").med_pct.median()
        axes[1].plot(s.index, s.values, ls, color=INK2, marker="o", ms=4, label=org)
    for a in axes:
        a.set_xscale("log")
        plain(a, [50, 100, 250, 500, 1000])
        a.axvline(250, color=MUTED, ls=":", lw=1)
        a.set_xlabel("window size (bp)")
    axes[0].set_ylabel("worst median shift vs full data (|%|)")
    axes[0].set_title("Subsample vs full data, by SCG depth", loc="left")
    axes[0].legend(ncol=2, fontsize=7.5)
    axes[1].set_ylabel("median shift vs truth (%)")
    axes[1].set_title("Simulated reads vs truth, SCG depth >= 3x", loc="left")
    axes[1].legend()
    fig.tight_layout()
    fig.savefig(f"{IMG}/window_size.png", dpi=150)


def summary(o, hv, h, cut, ch):
    pd.set_option("display.width", 200)
    pd.set_option("display.max_rows", 200)
    n = read("dog_real_window_stats.tsv")
    k = ["grp", "src", "frac"]
    f = n[n.scg == 1].groupby(k)[["median", "wmed250"]].mean()
    t = n[n.scg == 0].join(f, on=k, rsuffix="_f")
    t = t.assign(
        depth=t.median_f,
        old=(t["median"] / t.median_f).where(t.median_f > 0),
        window=t.wmed250 / t.wmed250_f,
    )
    print(
        "== dog AMY2B, real reads: old median vs 250 bp window median (nan = refused, SCG factor 0) =="
    )
    print(t[k + ["depth", "old", "window"]].round(2).to_string(index=False))
    print()
    a = pd.concat([o[o.test == "vs_full"], hv.assign(test="vs_full")])
    a = a[a.scheme.isin(["current", "wmed250"])]
    a["bin"] = depth_bin(a.depth)
    print("== shift vs full data (%): min, max, n datasets ==")
    print(
        a.groupby(["org", "bin", "scheme"], observed=True)
        .med_pct.agg(["min", "max", "size"])
        .round(1)
        .to_string()
    )
    print("\n== Dmel: lowest share of TEs within 20 % of full data ==")
    print(
        a[a.org == "Dmel"]
        .groupby(["bin", "scheme"], observed=True)
        .w20.min()
        .round(3)
        .to_string()
    )
    t = o[(o.test == "vs_truth") & o.scheme.isin(["current", "wmed250"])].copy()
    t["bin"] = depth_bin(t.depth)
    print(
        "\n== simulated vs truth, SCG depth >= 3x: median of dataset median shifts (%) =="
    )
    print(
        t[t.bin == ">=3x"]
        .groupby(["org", "grp", "scheme"])
        .med_pct.median()
        .unstack()
        .round(1)
        .to_string()
    )
    print("\n== Dmel truth cut-offs, full data ==")
    print(
        cut[cut.frac == 1]
        .assign(shift=lambda v: pct(v.median_log2).round(1))[
            [
                "grp",
                "truth",
                "n_te",
                "median_log2",
                "shift",
                "within_20pct",
                "within_2fold",
                "spearman",
            ]
        ]
        .to_string(index=False)
    )
    print("\n== human AMY1A, full data: estimate / truth ==")
    f1 = h[h.frac == 1].assign(ratio=lambda v: (v.current / v.truth).round(2))
    print(f1.pivot_table(index="sample", columns="grp", values="ratio").to_string())
    print(f1.groupby("grp").ratio.median().to_string())
    print("\n== chopped + damaged vs modern, full data (%) ==")
    print(ch.round(1).to_string(index=False))


def main():
    if sys.argv[1:2] == ["--refresh"]:
        refresh(sys.argv[2])
    os.makedirs(IMG, exist_ok=True)
    o = read("lowdepth_schemes.tsv")
    o["bin"] = depth_bin(o.depth)
    h = human()
    hv = human_vs_full(h)
    cut = read("dmel_sim_vs_truth_cutoffs.tsv")
    fig_depth(o, hv)
    fig_truth(read("dmel_sim_vs_truth_per_te_f1.tsv"), cut, h)
    ch = fig_chopped(read("chopped_vs_modern_per_feature_f1.tsv"), h)
    fig_windows(o)
    summary(o, hv, h, cut, ch)


if __name__ == "__main__":
    assert lr(1.5, 1.5) == 0 and pct(1) == 100
    main()
