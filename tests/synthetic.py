"""Synthetic data set with a known truth, for validating a REVEAL install.

Writes a reference (20 single-copy genes and TEs of known copy number), a sorted
and indexed BAM of error-free 100 bp reads, and truth.tsv. Reads are placed at
their true positions, so no aligner is needed.

Usage: python tests/synthetic.py OUTDIR [--depth 20] [--seed 1]
"""

import argparse
from pathlib import Path

import numpy as np
import pysam

READ_LEN = 100
SCG_LEN = 1500
N_SCG = 20
TE_LEN = 2000
# TE name -> true copy number (relative to the single-copy genes)
TES = {"te_cn0": 0, "te_cn1": 1, "te_cn5": 5, "te_cn20": 20, "te_cn100": 100}
SNP_TE, SNP_POS, SNP_FREQ = (
    "te_cn20",
    1000,
    0.5,
)  # 0-based; half the reads carry a substitution (snpstats reports 1-based)


def make_data(outdir, depth=20, seed=1):
    """Write ref.fa, sample.bam(.bai) and truth.tsv into outdir; return the paths."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)
    seqs = {f"scg{i}_scg": SCG_LEN for i in range(N_SCG)} | dict.fromkeys(TES, TE_LEN)
    copies = dict.fromkeys((s for s in seqs if s.endswith("_scg")), 1) | TES
    ref = {k: "".join(rng.choice(list("ACGT"), n)) for k, n in seqs.items()}
    fa = outdir / "ref.fa"
    fa.write_text("".join(f">{k}\n{v}\n" for k, v in ref.items()))
    pysam.faidx(str(fa))

    hdr = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": k, "LN": n} for k, n in seqs.items()],
    }
    unsorted = outdir / "unsorted.bam"
    with pysam.AlignmentFile(str(unsorted), "wb", header=hdr) as out:
        for name, seq in ref.items():
            n_reads = rng.poisson(depth * copies[name] * len(seq) / READ_LEN)
            for i, st in enumerate(rng.integers(0, len(seq) - READ_LEN + 1, n_reads)):
                read = seq[st : st + READ_LEN]
                p = SNP_POS - st
                if name == SNP_TE and 0 <= p < READ_LEN and rng.random() < SNP_FREQ:
                    alt = next(b for b in "ACGT" if b != read[p])
                    read = read[:p] + alt + read[p + 1 :]
                a = pysam.AlignedSegment(out.header)
                a.query_name, a.reference_name, a.reference_start = (
                    f"{name}_{i}",
                    name,
                    int(st),
                )
                a.query_sequence, a.cigarstring, a.mapping_quality = (
                    read,
                    f"{READ_LEN}M",
                    60,
                )
                a.query_qualities = pysam.qualitystring_to_array("I" * READ_LEN)
                out.write(a)
    bam = outdir / "sample.bam"
    pysam.sort("-o", str(bam), str(unsorted))
    pysam.index(str(bam))
    unsorted.unlink()
    truth = outdir / "truth.tsv"
    truth.write_text(
        "seqid\tcopy_number\n" + "".join(f"{k}\t{v}\n" for k, v in TES.items())
    )
    return fa, bam, truth


if __name__ == "__main__":
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("outdir")
    ap.add_argument(
        "--depth", type=float, default=20, help="single-copy gene depth (default: 20)"
    )
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    print(*make_data(a.outdir, a.depth, a.seed), sep="\n")
