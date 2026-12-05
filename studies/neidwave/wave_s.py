"""neidwave arm S: segment-day offsets before/after the static era wavelength map.

usage: python wave_s.py BASE_G1.npz BASE_G2.npz -- STATIC_S1.npz STATIC_S2.npz
"""
import os
import sys

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

import numpy as np  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from wave_m import GREEN, target, zscores  # noqa: E402


def xsplit(files):
    """Per order: X within-day and day-to-day (neidframe's exploratory split)."""
    out = {}
    for f in files:
        d = np.load(f)
        key, om, sg = d["key"], d["order_m"], d["segment"]
        sid = om * 100 + sg
        z = zscores(key, sid, d["v"], d["v_sigma"]) / d["v_sigma"]
        day = np.array([x[:10] for x in d["date_obs"]])[key]
        for m in d["orders"]:
            k = om == m
            grp = np.char.add(sid[k].astype(str), day[k])
            gu, gi = np.unique(grp, return_inverse=True)
            n = np.bincount(gi)
            mu = np.bincount(gi, z[k]) / n
            wi = np.sum((z[k] - mu[gi]) ** 2) / np.sum(n - 1) - 1
            bt = np.mean(mu**2) - (1 + wi) / np.mean(n)
            out[int(m)] = (float(np.mean(z[k] ** 2) - 1), float(wi), float(bt))
    return out


def main(base, stat):
    O0, _ = target(base)
    O1, _ = target(stat)
    segs = sorted(set(O0) & set(O1))
    days = np.array(sorted(next(iter(O0.values())).keys()))

    def ratio(sel, dd):
        a = np.array([O0[k][u] for u in dd for k in sel if u in O0[k] and u in O1[k]])
        b = np.array([O1[k][u] for u in dd for k in sel if u in O0[k] and u in O1[k]])
        return np.var(b) / np.var(a), np.std(a), np.std(b)

    rng = np.random.default_rng(0)
    for name, sel in (("green", [k for k in segs if k[0] in GREEN]),
                      ("control", [k for k in segs if k[0] not in GREEN])):
        r0, sa, sb = ratio(sel, days)
        bs = np.array([ratio(sel, rng.choice(days, len(days)))[0] for _ in range(2000)])
        lo, hi = np.percentile(bs, [2.5, 97.5])
        print(f"arm S {name} ({len(sel)} segments): sd(O) {sa:.2f} -> {sb:.2f} m/s, "
              f"var ratio {r0:.3f} [{lo:.3f}, {hi:.3f}]")
        if name == "green":
            print("arm S verdict: " + ("A static map removes the offsets" if (r0 <= 0.5 and hi < 1)
                                       else "not removed (rule not met)"))
    x0, x1 = xsplit(base), xsplit(stat)
    print("\nper order: X total / within-day / day-to-day   base -> static")
    for m in sorted(x0, reverse=True):
        a, b = x0[m], x1[m]
        print(f"  m{m}: {a[0]:+.2f} / {a[1]:+.2f} / {a[2]:+.3f}  ->  {b[0]:+.2f} / {b[1]:+.2f} / {b[2]:+.3f}")


if __name__ == "__main__":
    i = sys.argv.index("--")
    main(sys.argv[1:i], sys.argv[i + 1:])
