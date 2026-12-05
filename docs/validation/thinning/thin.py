"""Thin a .so file to a fraction of its reads.
Reads are rebuilt from coverage steps (starts at rises, ends at drops, paired in order),
so the rebuilt reads give back the exact coverage; a random fraction is kept.
Usage: thin.py in.so out.so fraction seed [scg]"""

import sys

import numpy as np

sys.path.insert(
    0, str(__import__("pathlib").Path(__file__).resolve().parents[3] / "src")
)
from modules import SeqEntry, SeqEntryReader


def thin(cov, frac, rng):
    c = np.rint(np.asarray(cov)).astype(np.int64)
    d = np.diff(np.concatenate([[0], c, [0]]))  # d[x] = c[x] - c[x-1]
    pos = np.arange(len(d))
    starts = np.repeat(pos, np.clip(d, 0, None))  # read covers [start, end)
    ends = np.repeat(pos, np.clip(-d, 0, None))
    assert len(starts) == len(ends) and np.all(ends > starts)
    keep = rng.random(len(starts)) < frac
    out = np.zeros(len(c) + 1, dtype=np.int64)
    np.add.at(out, starts[keep], 1)
    np.add.at(out, ends[keep], -1)
    return np.cumsum(out)[:-1].astype(float)


def selftest():
    rng = np.random.default_rng(0)
    c = np.array([0, 1, 3, 3, 2, 2, 0, 1])
    assert np.array_equal(thin(c, 1.0, rng), c)


if __name__ == "__main__":
    selftest()
    src, dst, frac, seed = (
        sys.argv[1],
        sys.argv[2],
        float(sys.argv[3]),
        int(sys.argv[4]),
    )
    scg_only = len(sys.argv) > 5 and sys.argv[5] == "scg"  # thin only *_scg entries
    rng = np.random.default_rng(seed)
    with open(dst, "w") as fh:
        for se in SeqEntryReader(src):
            if scg_only and not se.seqname.endswith("_scg"):
                fh.write(str(SeqEntry(se.seqname, se.cov, se.ambcov, [], [])) + "\n")
                continue
            fh.write(
                str(
                    SeqEntry(
                        se.seqname,
                        thin(se.cov, frac, rng),
                        thin(se.ambcov, frac, rng),
                        [],
                        [],
                    )
                )
                + "\n"
            )
