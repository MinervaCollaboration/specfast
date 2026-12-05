"""NEID solar floor: split-half test on existing specfast block velocities.

Usage: python floor.py RESULTS_DIR RUN [RUN ...]   (e.g. e2021_inf e2024_inf)
Reads RUN_segments.npz and RUN_exposures.csv; prints the pre-registered
statistics (README.md).
"""
import sys

import numpy as np
import pandas as pd
from astropy.time import Time


def halves(d, which):
    m, s = d["order_m"], d["segment"]
    if which == "S":
        return (s % 2) == 0
    orders = np.unique(m)
    rank = {o: i for i, o in enumerate(orders)}
    return np.array([rank[o] % 2 == 0 for o in m])


def combine(key, v, w, nexp, sel):
    W = np.bincount(key[sel], w[sel], nexp)
    V = np.bincount(key[sel], (v * w)[sel], nexp) / W
    return V, 1 / np.sqrt(W)


def noon_runs(t, night):
    out = {}
    for u in np.unique(night):
        m = np.where(night == u)[0]
        m = m[np.argsort(t[m])]
        runs, cur = [], [m[0]]
        for i in range(1, len(m)):
            if (t[m[i]] - t[m[i - 1]]) * 86400 < 200:
                cur.append(m[i])
            else:
                runs.append(cur)
                cur = [m[i]]
        runs.append(cur)
        out[u] = np.array(max(runs, key=len))
    return out


def detrend(t, y, idx):
    p = np.polyfit(t[idx] - t[idx].mean(), y[idx], 1)
    return y[idx] - np.polyval(p, t[idx] - t[idx].mean())


def binned_rms(r, n):
    k = len(r) // n
    return np.std(r[: k * n].reshape(k, n).mean(1), ddof=1) if k >= 3 else np.nan


def run(rdir, name):
    d = np.load(f"{rdir}/{name}_segments.npz")
    e = pd.read_csv(f"{rdir}/{name}_exposures.csv")
    key, v, sig, good = d["key"], d["v"], d["v_sigma"], d["good"]
    nexp = len(e)
    w = np.where(good, 1 / sig**2, 0.0)
    # per-(segment) zero point over the era (run = one era)
    seg = d["order_m"] * 1000 + d["segment"]
    for s in np.unique(seg):
        m = seg == s
        v[m] -= np.sum(v[m] * w[m]) / np.sum(w[m])
    allsel = good
    Vf, Sf = combine(key, v, w, nexp, allsel)
    t = Time(list(e["date_obs"])).jd
    night = e["night"].values
    drp = e["ccf_rv_mod_neid_mps"].values
    runs = noon_runs(t, night)
    print(f"=== {name}: {nexp} exposures, median formal {np.median(Sf):.3f} m/s")
    cad = np.concatenate([np.diff(np.sort(t[i])) * 86400 for i in runs.values()])
    print(f"    noon-block cadence median {np.median(cad):.0f} s (N=4 bin spans {4 * np.median(cad) / 60:.1f} min)")
    for which in ("S", "O"):
        h = halves(d, which)
        VA, SA = combine(key, v, w, nexp, good & h)
        VB, SB = combine(key, v, w, nexp, good & ~h)
        print(f"-- split {which}: formal A {np.median(SA):.3f} B {np.median(SB):.3f}")
        print("  day         n   rho_lin  rho_mean  common  rms_full  rms_drp  r(A,B)  sf-drp")
        rows = []
        for u, idx in runs.items():
            rA, rB = detrend(t, VA, idx), detrend(t, VB, idx)
            rf, rd = detrend(t, Vf, idx), detrend(t, drp, idx)
            fd = np.median(np.sqrt(SA[idx] ** 2 + SB[idx] ** 2))
            rho = np.std(rA - rB, ddof=1) / fd
            alld = np.where(night == u)[0]
            dm = (VA[alld] - VB[alld]) - (VA[alld] - VB[alld]).mean()
            rho_m = np.std(dm, ddof=1) / np.median(np.sqrt(SA[alld] ** 2 + SB[alld] ** 2))
            c = np.cov(rA, rB)[0, 1]
            com = np.sign(c) * np.sqrt(abs(c))
            rows.append((rho, rho_m, com))
            print(f"  {u}  {len(idx):2d}   {rho:5.2f}    {rho_m:5.2f}   {com:6.3f}  {np.std(rf, ddof=1):6.3f}  "
                  f"{np.std(rd, ddof=1):6.3f}   {np.corrcoef(rA, rB)[0, 1]:+.2f}  {np.std(rf - rd, ddof=1):.3f}")
        r = np.array(rows)
        print(f"  mean rho (noon, about trend) {r[:, 0].mean():.2f}; all-day about mean {r[:, 1].mean():.2f}; "
              f"rms common {np.sqrt(np.mean(r[:, 2] ** 2)):.3f}")
        # binning curve on the noon block, pooled over days
        print("  binning (noon block about trend; rms of N-exposure bins, pooled in quadrature over days):")
        print("    N   specfast   DRP     A-B/2    white(A-B/2)")
        base = None
        for n in (1, 2, 4, 8):
            q = {"f": [], "d": [], "h": []}
            for u, idx in runs.items():
                q["f"].append(binned_rms(detrend(t, Vf, idx), n))
                q["d"].append(binned_rms(detrend(t, drp, idx), n))
                q["h"].append(binned_rms((detrend(t, VA, idx) - detrend(t, VB, idx)) / 2, n))
            vals = {k: np.sqrt(np.nanmean(np.square(x))) for k, x in q.items()}
            if base is None:
                base = vals["h"]
            print(f"   {n:2d}   {vals['f']:.3f}    {vals['d']:.3f}   {vals['h']:.3f}    {base / np.sqrt(n):.3f}")
        # slope of half-difference binning
        ns = np.array([1, 2, 4, 8])
        hs = []
        for n in ns:
            hs.append(np.sqrt(np.nanmean([binned_rms((detrend(t, VA, idx) - detrend(t, VB, idx)) / 2, n) ** 2
                                          for idx in runs.values()])))
        hs = np.array(hs)
        ok = np.isfinite(hs)
        print(f"  half-difference binning slope over N={ns[ok].tolist()}: "
              f"{np.polyfit(np.log(ns[ok]), np.log(hs[ok]), 1)[0]:+.2f} (white -0.50)")


if __name__ == "__main__":
    for nm in sys.argv[2:]:
        run(sys.argv[1], nm)
