"""neidera3 (README): round-3 scoring. Written and committed before the runs started.

usage: python score_r3.py RUNS_DIR PROTO_ERAS.npz TAU_EXPOSURES.csv
Runs Ad3/Bd3 (segments 9) and Ac3/Bc3 (segments 9, segment_continuum 2) on the
fixed projection. A segment is missing if vseg_flag != 0, vseg or its variance
is not finite, sigma <= 0.01 m/s, or its block did not converge.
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

NSEG, REMEDY = 9, 0.70
REF = "round 1 run A 1.017 (segment) / 0.583 (order); round 2 A2 0.527 (sub-block)"


def segments(d):
    t = Table.read(os.path.join(d, "blocks.fits"))
    t = t[t["channel"] == "SCI"]
    files = sorted(set(t["file"]))
    fi = {f: i for i, f in enumerate(files)}
    vs = np.array([np.asarray(x, float) for x in t["vseg"]])
    var = np.array([np.diag(np.asarray(x, float).reshape(NSEG, NSEG)) for x in t["vseg_cov"]])
    flag = np.array([np.asarray(x, int) for x in t["vseg_flag"]])
    with np.errstate(invalid="ignore"):
        sd = np.sqrt(var)
        good = ((flag == 0) & np.isfinite(vs) & np.isfinite(var) & (sd > 0.01)
                & np.asarray(t["converged"], bool)[:, None])
    n = len(t)
    om = 173 - np.asarray(t["order"], int)
    dv = np.abs(vs - np.asarray(t["v"], float)[:, None])
    return dict(fname=np.array(files), key=np.repeat([fi[f] for f in t["file"]], NSEG),
                order_m=np.repeat(om, NSEG), segment=np.tile(np.arange(NSEG), n),
                v=np.where(good, vs, 0.0).ravel(), v_sigma=np.where(good, sd, 1e9).ravel(),
                good=good.ravel()), dict(flag=flag, om=om, z=(dv / sd)[good])


def main(runs, erasp, expo):
    E = np.load(erasp)
    era_of = {str(f).replace(".fits", ""): str(e) for f, e in zip(E["fname"], E["era"], strict=True)}
    with open(expo) as fh:
        night_of = {r["file_"].replace(".fits", ""): r["night"] for r in csv.DictReader(fh)}
    D, C = {}, {}
    for r in ("Ad3", "Bd3", "Ac3", "Bc3"):
        D[r], C[r] = segments(os.path.join(runs, r))
        c = C[r]
        fr = {f: np.mean(c["flag"] == f) for f in (-1, 0, 1, 2)}
        print(f"{r}: good {D[r]['good'].mean():.3f}; vseg_flag fractions " +
              ", ".join(f"{k}: {v:.3f}" for k, v in fr.items()) +
              f"; |vseg - v|/sd good 50/99/max {np.percentile(c['z'], 50):.2f} / "
              f"{np.percentile(c['z'], 99):.2f} / {c['z'].max():.2f}")
        bad = {int(m): np.mean(c["flag"][c["om"] == m] != 0) for m in np.unique(c["om"])}
        print("   flagged fraction by order: " + ", ".join(f"m{m} {x:.2f}" for m, x in sorted(bad.items(), reverse=True)))
    assert all(np.array_equal(D["Ad3"]["fname"], D[r]["fname"]) for r in D), "frame sets differ"
    R = {r: S.analyse(d, era_of, night_of) for r, d in D.items()}
    alln = np.unique(R["Ad3"]["nights"])
    n_old = np.unique(R["Ad3"]["nights"][R["Ad3"]["eras"] != "20260130"])
    n_24 = np.unique(R["Ad3"]["nights"][R["Ad3"]["eras"] == "20240902"])
    out = {}
    for tag, (a, b) in (("PRIMARY Bc3 - Ac3", ("Ac3", "Bc3")), ("SECONDARY Bd3 - Ad3", ("Ad3", "Bd3"))):
        rng = np.random.default_rng(0)
        res = S.paired(R[a], R[b], n_old, f"{tag}, 23 nights", False, rng)
        print("  -> " + ("Improves" if res[2] < 0 else "no measurable change at exposure level"))
        out[a] = res
        S.paired(R[a], R[b], alln, f"  {a}/{b} all 25 nights (no verdict)", False, rng)
        S.paired(R[a], R[b], n_24, f"  {a}/{b} 20240902 era only (no verdict)", False, rng)
    for a, lab in (("Ac3", "the segment-continuum projection"), ("Ad3", "the fixed default projection")):
        x = out[a][3]
        print(f"REMEDY CHECK {a}: excess {x:.3f} m/s ({REF}) -> "
              + (f"{lab} removes the projection scatter" if x <= REMEDY
                 else f"{lab} does not remove the projection scatter (> {REMEDY})"))
    print("\nengine exposures.fits (no verdicts; per-season offsets only), 23 nights:")
    for r in D:
        t = Table.read(os.path.join(runs, r, "exposures.fits"))
        t = t[t["channel"] == "SCI"]
        f = [str(x) for x in t["file"]]
        n = np.array([night_of[x] for x in f])
        k = np.isin(n, n_old)
        un, nm, ne, wr, wf = S.night_stats(np.asarray(t["v"], float)[k], np.asarray(t["v_err"], float)[k], n[k])
        print(f"  {r}: excess {S.excess_of(nm, ne):.3f}; within-night rms {np.std(wr):.3f} "
              f"(formal {np.sqrt(np.mean(wf**2)):.3f})")
    print("\nper order: X within-night / night-to-night (sigma^2), A -> B")
    for a, b in (("Ac3", "Bc3"), ("Ad3", "Bd3")):
        xa, xb = S.per_order_x(R[a]), S.per_order_x(R[b])
        print(f" {a} -> {b}")
        for m in sorted(xa, reverse=True):
            tag = " green" if m in S.GREEN else ""
            print(f"  m{m}{tag}: {xa[m][0]:+.2f} / {xa[m][1]:+.3f} -> {xb[m][0]:+.2f} / {xb[m][1]:+.3f}")


if __name__ == "__main__":
    main(*sys.argv[1:])
