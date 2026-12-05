import subprocess
import sys
from pathlib import Path

import pytest

SRC_DIR = Path(__file__).resolve().parent.parent / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))


@pytest.fixture(scope="session")
def synth(tmp_path_factory):
    """Run the full pipeline once on the synthetic data set; return {name: path}."""
    pytest.importorskip("pysam")
    from synthetic import make_data

    d = tmp_path_factory.mktemp("synth")
    fa, bam, truth = make_data(d)
    p = {
        n: d / n
        for n in (
            "raw.so",
            "norm.so",
            "norm.report.tsv",
            "est.tsv",
            "cov.tsv",
            "snp.tsv",
            "indel.tsv",
        )
    }
    steps = [
        ["bam2so", "--infile", bam, "--fasta", fa, "--outfile", p["raw.so"]],
        [
            "normalize",
            "--so",
            p["raw.so"],
            "--outfile",
            p["norm.so"],
            "--report",
            p["norm.report.tsv"],
        ],
        ["estimate", "--so", p["norm.so"], "--outfile", p["est.tsv"]],
        [
            "covstats",
            "--so",
            p["norm.so"],
            "--sample-id",
            "s",
            "--norm-report",
            p["norm.report.tsv"],
            "--outfile",
            p["cov.tsv"],
        ],
        [
            "snpstats",
            "--so",
            p["norm.so"],
            "--sample-id",
            "s",
            "--outfile",
            p["snp.tsv"],
        ],
        [
            "indelstats",
            "--so",
            p["norm.so"],
            "--sample-id",
            "s",
            "--outfile",
            p["indel.tsv"],
        ],
    ]
    for s in steps:
        subprocess.run(
            [sys.executable, str(SRC_DIR / "reveal.py"), *map(str, s)],
            check=True,
            capture_output=True,
        )
    p["scg_spread.tsv"] = d / "norm.scg_spread.tsv"
    p["truth"] = truth
    return p
