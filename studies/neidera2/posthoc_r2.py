"""neidera2 POST HOC (after the registered round-2 statistics were computed).

usage: python posthoc_r2.py RUNS_DIR PROTO_ERAS.npz TAU_EXPOSURES.csv
Arm (ii)'s registered statistic is dominated by order m117, whose projected
segment velocities (segment_continuum 2) are off by up to ~1.8e6 m/s with sigma
~3 m/s while the block velocity is sane (an engine defect, reported to core).
Here: arm (ii) with m117 dropped, and for comparison arm (i) with m117 dropped.
No verdicts.
"""
import sys

import numpy as np

import score_r2 as R2

S = R2.S


def drop(d, m):
    k = d["order_m"] != m
    return {**{x: d[x][k] for x in ("key", "order_m", "segment", "v", "v_sigma", "good")}, "fname": d["fname"]}


def main(runs, erasp, expo):
    import csv
    E = np.load(erasp)
    era_of = {str(f).replace(".fits", ""): str(e) for f, e in zip(E["fname"], E["era"], strict=True)}
    with open(expo) as fh:
        night_of = {r["file_"].replace(".fits", ""): r["night"] for r in csv.DictReader(fh)}
    D = {r: drop(R2.sub_blocks(f"{runs}/{r}"), 117) for r in ("A2", "B2")}
    D.update({r: drop(S.engine_segments(f"{runs}/{r}"), 117) for r in ("Ac", "Bc")})
    R = {r: S.analyse(d, era_of, night_of) for r, d in D.items()}
    n_old = np.unique(R["A2"]["nights"][R["A2"]["eras"] != "20260130"])
    for a, b in (("A2", "B2"), ("Ac", "Bc")):
        S.paired(R[a], R[b], n_old, f"POST HOC, m117 dropped, {b} - {a}, 23 nights", False, np.random.default_rng(0))


if __name__ == "__main__":
    main(*sys.argv[1:])
