"""Golden-output regression: the synthetic pipeline must reproduce the stored files.

If a change is meant to alter the output, review the diff and refresh with
    UPDATE_GOLDEN=1 pytest tests/test_golden.py
then commit tests/golden/. A failure also appears if numpy changes its random stream.
"""

import os
import shutil
from pathlib import Path

import pytest

GOLDEN = Path(__file__).parent / "golden"
FILES = [
    "norm.report.tsv",
    "scg_spread.tsv",
    "est.tsv",
    "cov.tsv",
    "snp.tsv",
    "indel.tsv",
]


def cells(path):
    return [line.split("\t") for line in path.read_text().splitlines()]


@pytest.mark.parametrize("name", FILES)
def test_output_matches_golden(synth, name):
    got, want = synth[name], GOLDEN / name
    if os.environ.get("UPDATE_GOLDEN"):
        GOLDEN.mkdir(exist_ok=True)
        shutil.copy(got, want)
    assert want.exists(), f"no golden file {want}; run with UPDATE_GOLDEN=1"
    g, w = cells(got), cells(want)
    assert len(g) == len(w), f"{name}: {len(g)} rows, expected {len(w)}"
    for i, (gr, wr) in enumerate(zip(g, w)):
        assert len(gr) == len(wr), f"{name} row {i}: column count"
        for gc, wc in zip(gr, wr):
            try:
                assert float(gc) == pytest.approx(float(wc), rel=1e-6, abs=1e-9), (
                    name,
                    i,
                    gr,
                    wr,
                )
            except ValueError:
                assert gc == wc, (name, i, gr, wr)
