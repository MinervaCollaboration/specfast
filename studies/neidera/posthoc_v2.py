"""neidera V2 POST HOC (after the registered result): why the engine's segment-level
night-to-night excess (~1.0 m/s) exceeds its own exposure velocities' (~0.7).

usage: python posthoc_v2.py RUN_A_DIR RUN_B_DIR PROTO_ERAS.npz TAU_EXPOSURES.csv
(1) vseg covariance: correlation of segment velocities within a block.
(2) the registered statistic on block (whole-order) velocities, one offset per
    (order, era), and on the engine's own exposure velocities (per-season only).
No verdicts.
"""
import csv
import sys

import numpy as np
from astropy.table import Table

import score_v2 as S


def blocks(d):
    t = Table.read(f"{d}/blocks.fits")
    t = t[t["channel"] == "SCI"]
    files = sorted(set(t["file"]))
    fi = {f: i for i, f in enumerate(files)}
    sd = np.asarray(t["v_err"], float)
    good = np.asarray(t["converged"], bool) & np.isfinite(sd) & (sd > 0)
    return t, dict(fname=np.array(files), key=np.array([fi[f] for f in t["file"]]),
                   order_m=173 - np.asarray(t["order"], int), segment=np.zeros(len(t), int),
                   v=np.asarray(t["v"], float), v_sigma=np.where(good, sd, 1e9), good=good)


def main(da, db, erasp, expo):
    E = np.load(erasp)
    era_of = {str(f).replace(".fits", ""): str(e) for f, e in zip(E["fname"], E["era"], strict=True)}
    with open(expo) as fh:
        night_of = {r["file_"].replace(".fits", ""): r["night"] for r in csv.DictReader(fh)}
    tA, A = blocks(da)
    _, B = blocks(db)
    cs = []
    for r in tA:
        c = np.asarray(r["vseg_cov"], float).reshape(S.NSEG, S.NSEG)
        d = np.sqrt(np.diag(c))
        ok = d > 0.01
        if ok.sum() > 2:
            cc = c[np.ix_(ok, ok)] / np.outer(d[ok], d[ok])
            cs.append(cc[np.triu_indices(ok.sum(), 1)])
    cs = np.concatenate(cs)
    print(f"(1) within-block segment correlations (run A): median {np.median(cs):+.3f}, "
          f"5-95% [{np.percentile(cs, 5):+.3f}, {np.percentile(cs, 95):+.3f}]")
    rng = np.random.default_rng(0)
    RA, RB = S.analyse(A, era_of, night_of), S.analyse(B, era_of, night_of)
    n_old = np.unique(RA["nights"][RA["eras"] != "20260130"])
    S.paired(RA, RB, n_old, "(2a) block velocities, offsets per (order, era), 23 nights", False, rng)
    for lab, d in (("A", da), ("B", db)):
        t = Table.read(f"{d}/exposures.fits")
        t = t[t["channel"] == "SCI"]
        f = [str(x) for x in t["file"]]
        v, e = np.asarray(t["v"], float), np.asarray(t["v_err"], float)
        n = np.array([night_of[x] for x in f])
        keep = np.array([era_of[x] != "20260130" for x in f])
        un, nm, ne, wr, wf = S.night_stats(v[keep], e[keep], n[keep])
        print(f"(2b) engine exposures.fits run {lab}, 23 nights: excess {S.excess_of(nm, ne):.3f} m/s "
              f"(rms nightly {np.std(nm):.3f}); within-night rms {np.std(wr):.3f}, formal "
              f"{np.sqrt(np.mean(wf ** 2)):.3f}")


if __name__ == "__main__":
    main(*sys.argv[1:])
