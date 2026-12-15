"""End-to-end check on synthetic reads with known copy numbers (see synthetic.py)."""

import pytest
from synthetic import SNP_POS, SNP_TE, TES


def test_pipeline_recovers_known_copy_number(synth):
    mean = {
        r.split("\t")[0]: float(r.split("\t")[2])
        for r in synth["est.tsv"].read_text().splitlines()
    }
    for te, cn in TES.items():
        assert mean[te] == pytest.approx(cn, rel=0.1, abs=0.3), (te, mean[te])


def test_pipeline_finds_the_planted_snp_only(synth):
    rows = [r.split("\t") for r in synth["snp.tsv"].read_text().splitlines()]
    hits = [r for r in rows[1:] if r[0] == SNP_TE]
    assert len(rows) == 2 and len(hits) == 1
    assert int(hits[0][rows[0].index("pos")]) == SNP_POS + 1  # snpstats is 1-based
