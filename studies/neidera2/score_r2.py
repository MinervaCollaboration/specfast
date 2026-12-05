"""neidera2 (README): round-2 scoring. Written and committed before any
round-2 statistic was computed.

usage: python score_r2.py RUNS_DIR PROTO_ERAS.npz TAU_EXPOSURES.csv
RUNS_DIR holds A2, B2 (split 9, sub-block velocities) and Ac, Bc (segments 9,
segment_continuum 2, vseg). Statistics as neidera V2 (../neidera/score_v2.py):
one offset per (order, piece, era), night-to-night excess with per-season
offsets removed, paired bootstrap over nights (2,000, seed 0).
Primary: B2 - A2 on the 23 nights of the 20201216 + 20240902 eras.
"""
import csv
import os
import sys

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "neidera"))

import numpy as np  # noqa: E402
from astropy.table import Table  # noqa: E402

import score_v2 as S  # noqa: E402

ROUND1_A_SEG, ROUND1_A_ORDER, REMEDY = 1.017, 0.583, 0.70


def sub_blocks(d):
    """Sub-block velocities (v, v_err) of a split run; the piece is the sub-block index."""
    t = Table.read(os.path.join(d, "blocks.fits"))
    t = t[t["channel"] == "SCI"]
    files = sorted(set(t["file"]))
    fi = {f: i for i, f in enumerate(files)}
    v = np.asarray(t["v"], float)
    sd = np.asarray(t["v_err"], float)
    good = np.asarray(t["converged"], bool) & np.isfinite(v) & np.isfinite(sd) & (sd > 0.01)
    return dict(fname=np.array(files), key=np.array([fi[f] for f in t["file"]]),
                order_m=173 - np.asarray(t["order"], int), segment=np.asarray(t["sub"], int),
                v=np.where(good, v, 0.0), v_sigma=np.where(good, sd, 1e9), good=good)


def verdict(lo, hi):
    return "Improves" if hi < 0 else "no measurable change at exposure level"


def engine_exposures(d, era_of, night_of, nights_keep):
    t = Table.read(os.path.join(d, "exposures.fits"))
    t = t[t["channel"] == "SCI"]
    f = [str(x) for x in t["file"]]
    v, e = np.asarray(t["v"], float), np.asarray(t["v_err"], float)
    n = np.array([night_of[x] for x in f])
    keep = np.isin(n, nights_keep)
    un, nm, ne, wr, wf = S.night_stats(v[keep], e[keep], n[keep])
    return S.excess_of(nm, ne), np.std(wr), np.sqrt(np.mean(wf**2)), len(un)


def main(runs, erasp, expo):
    E = np.load(erasp)
    era_of = {str(f).replace(".fits", ""): str(e) for f, e in zip(E["fname"], E["era"], strict=True)}
    with open(expo) as fh:
        night_of = {r["file_"].replace(".fits", ""): r["night"] for r in csv.DictReader(fh)}
    D = {r: sub_blocks(os.path.join(runs, r)) for r in ("A2", "B2")}
    D.update({r: S.engine_segments(os.path.join(runs, r)) for r in ("Ac", "Bc")})
    for r, d in D.items():
        print(f"{r}: {len(d['fname'])} frames, {len(d['v'])} pieces, good {d['good'].mean():.3f}")
    assert all(np.array_equal(D["A2"]["fname"], D[r]["fname"]) for r in D), "frame sets differ"
    R = {r: S.analyse(d, era_of, night_of) for r, d in D.items()}
    alln = np.unique(R["A2"]["nights"])
    n_old = np.unique(R["A2"]["nights"][R["A2"]["eras"] != "20260130"])
    n_24 = np.unique(R["A2"]["nights"][R["A2"]["eras"] == "20240902"])
    out = {}
    for arm, (a, b), lab in ((1, ("A2", "B2"), "PRIMARY (arm i) B2 - A2"),
                             (2, ("Ac", "Bc"), "SECONDARY (arm ii) Bc - Ac")):
        rng = np.random.default_rng(0)
        d, lo, hi, xa, xb = S.paired(R[a], R[b], n_old, f"{lab}, 23 nights", False, rng)
        print(f"  -> {verdict(lo, hi)}")
        out[arm] = dict(n23=(d, lo, hi, xa, xb))
        out[arm]["n25"] = S.paired(R[a], R[b], alln, f"  {a}/{b} all 25 nights (no verdict)", False, rng)
        out[arm]["n24"] = S.paired(R[a], R[b], n_24, f"  {a}/{b} 20240902 era only (no verdict)", False, rng)
    xa2 = out[1]["n23"][3]
    print(f"\nREMEDY CHECK: A2 excess {xa2:.3f} m/s vs round-1 run A segment level {ROUND1_A_SEG} and "
          f"order level {ROUND1_A_ORDER} -> "
          + ("split removes the projection scatter" if xa2 <= REMEDY
             else f"split does not remove the projection scatter (> {REMEDY})"))
    print("\nengine exposures.fits (no verdicts; per-season offsets only):")
    for r in ("A2", "B2", "Ac", "Bc"):
        for lab, nk in (("23", n_old), ("25", alln)):
            x, wr, wf, nn = engine_exposures(os.path.join(runs, r), era_of, night_of, nk)
            print(f"  {r} {lab} nights ({nn}): excess {x:.3f} m/s; within-night rms {wr:.3f} (formal {wf:.3f})")
    print("\nper order: X within-night / night-to-night (sigma^2), A -> B")
    for a, b in (("A2", "B2"), ("Ac", "Bc")):
        xa, xb = S.per_order_x(R[a]), S.per_order_x(R[b])
        print(f" {a} -> {b}")
        for m in sorted(xa, reverse=True):
            tag = " green" if m in S.GREEN else ""
            print(f"  m{m}{tag}: {xa[m][0]:+.2f} / {xa[m][1]:+.3f} -> {xb[m][0]:+.2f} / {xb[m][1]:+.3f}")
    return out


if __name__ == "__main__":
    main(*sys.argv[1:])
