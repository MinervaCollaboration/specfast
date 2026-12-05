"""Weak tellurics vs per-segment block excess on held-out solar days (README.md).

usage: python tell.py RESULTS_DIR CACHE_DIR
RESULTS_DIR holds e2021_inf_segments.npz, e2024_inf_segments.npz (solar runs);
CACHE_DIR holds solar_YYYYMMDD.npz (NEID L1/L2 order caches, incl. telluric model).
"""
import os
import sys

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

import numpy as np  # noqa: E402
from scipy.signal import argrelextrema  # noqa: E402
from scipy.stats import rankdata, spearmanr  # noqa: E402

ERAS = {"e2021_inf": ["20210403", "20210502", "20210529"],
        "e2024_inf": ["20240422", "20240517", "20240603"]}
TEST = {"2021-05-02", "2021-05-29", "2024-04-22", "2024-05-17", "2024-06-03"}


def zscores(d):
    """z = (v - exposure v - segment offset)/sigma, offsets and exposure v
    solved jointly (weighted, alternating)."""
    key, v, s, good = d["key"], d["v"], d["v_sigma"], d["good"]
    seg = d["order_m"] * 100 + d["segment"]
    w = np.where(good, 1 / s**2, 0.0)
    ku, ki = np.unique(key, return_inverse=True)
    su, si = np.unique(seg, return_inverse=True)
    off = np.zeros(len(su))
    for _ in range(20):
        ve = np.bincount(ki, w * (v - off[si]), len(ku)) / np.bincount(ki, w, len(ku))
        off = np.bincount(si, w * (v - ve[ki]), len(su)) / np.bincount(si, w, len(su))
        off -= np.sum(off * np.bincount(si, w, len(su))) / np.sum(w)
    return (v - ve[ki] - off[si]) / s, good


def main(rdir, cdir):
    rows = []  # per block: seg (m, s), day, z, airmass, W_exposure
    segW = {}  # (m, s) -> list of per-exposure W on test days
    segmax = {}  # (m, s) -> max (1-T) over unmasked pixels on test days
    segprof = {}  # (m, s) -> list of (1-T) profiles over unmasked pixels
    seglam = {}
    for run, days in ERAS.items():
        d = np.load(f"{rdir}/{run}_segments.npz")
        z, good = zscores(d)
        dates = d["date_obs"]
        caches = [np.load(f"{cdir}/solar_{x}.npz") for x in days]
        cdate = np.concatenate([c["date_obs"] for c in caches])
        tell = np.concatenate([c["tell"] for c in caches])  # (nexp, norder, npix)
        zen = np.concatenate([c["zen"] for c in caches])
        om = list(caches[0]["orders_m"])
        pos = {x: i for i, x in enumerate(cdate)}
        run_rows = np.array([pos[x] for x in dates])  # cache row per run exposure
        test_exp = np.array([x[:10] in TEST for x in dates])
        for m_, s_, p0, p1, lam, _ in d["seg_meta"]:
            m_, s_, p0, p1 = int(m_), int(s_), int(p0), int(p1)
            j = om.index(m_)
            T_run = tell[run_rows, j]  # the run's frames
            mask = np.any(T_run < 0.99, axis=0)[p0:p1]
            dep = 1 - T_run[:, p0:p1][:, ~mask]  # (nexp_run, nunmasked)
            Wexp = dep.sum(1)
            seglam[(m_, s_)] = lam
            segW.setdefault((m_, s_), []).extend(Wexp[test_exp].tolist())
            segmax[(m_, s_)] = max(segmax.get((m_, s_), 0.0),
                                   float(dep[test_exp].max()) if dep.size else 0.0)
            segprof.setdefault((m_, s_), []).append(dep[test_exp].mean(0))
            sel = np.where((d["order_m"] == m_) & (d["segment"] == s_) & good)[0]
            for i in sel:
                e = d["key"][i]
                if not test_exp[e]:
                    continue
                rows.append((m_, s_, dates[e][:10], z[i], 1 / np.cos(np.radians(zen[run_rows[e]])),
                             Wexp[e]))
    segs = sorted(segW)
    m_arr = np.array([r[0] for r in rows])
    s_arr = np.array([r[1] for r in rows])
    day = np.array([r[2] for r in rows])
    z = np.array([r[3] for r in rows])
    am = np.array([r[4] for r in rows])
    X = np.array([np.mean(z[(m_arr == m) & (s_arr == s)] ** 2) - 1 for m, s in segs])
    W = np.array([np.mean(segW[k]) for k in segs])
    lam = np.array([seglam[k] for k in segs])
    nl = []
    for k in segs:
        n = 0
        for prof in segprof[k]:
            if prof.size < 3:
                continue
            mx = argrelextrema(prof, np.greater)[0]
            n += int(np.sum((prof[mx] > 0.001) & (prof[mx] < 0.01)))
        nl.append(n / len(segprof[k]))
    NL = np.array(nl)
    print(f"blocks {len(z)}, segments {len(segs)}, test days {sorted(set(day))}")
    print(f"overall X (mean z^2 - 1) {np.mean(z ** 2) - 1:.3f}")

    rng = np.random.default_rng(0)

    def perm_p(a, b, n=10000):
        r0 = spearmanr(a, b)[0]
        rr = np.array([spearmanr(a, rng.permutation(b))[0] for _ in range(n)])
        return r0, float((np.sum(rr >= r0) + 1) / (n + 1))

    r, p = perm_p(X, W)
    print(f"PRIMARY rho(X, W) = {r:+.3f}, one-sided permutation p = {p:.4f} -> "
          f"{'PASS' if p < 0.01 else 'FAIL'}")
    # S1 partial on wavelength
    rx, rw, rl = rankdata(X), rankdata(W), rankdata(lam)
    A = np.vstack([np.ones_like(rl), rl]).T
    ex = rx - A @ np.linalg.lstsq(A, rx, rcond=None)[0]
    ew = rw - A @ np.linalg.lstsq(A, rw, rcond=None)[0]
    r1 = np.corrcoef(ex, ew)[0, 1]
    rr = np.array([np.corrcoef(ex, rng.permutation(ew))[0, 1] for _ in range(10000)])
    p1 = (np.sum(rr >= r1) + 1) / 10001
    print(f"S1 partial rho(X, W | lambda) = {r1:+.3f}, p = {p1:.4f} -> {'PASS' if p1 < 0.05 else 'FAIL'}")
    print(f"   (for reference rho(X, lambda) = {spearmanr(X, lam)[0]:+.3f}, rho(W, lambda) = "
          f"{spearmanr(W, lam)[0]:+.3f})")
    # S2 airmass slopes by W tercile
    q1, q2 = np.quantile(W, [1 / 3, 2 / 3])
    terc = {k: (0 if w <= q1 else (2 if w > q2 else 1)) for k, w in zip(segs, W, strict=True)}
    tb = np.array([terc[(m, s)] for m, s in zip(m_arr, s_arr, strict=True)])
    grp = np.array([f"{m}_{s}_{dd}" for m, s, dd in zip(m_arr, s_arr, day, strict=True)])
    y = z ** 2 - 1
    gu, gi = np.unique(grp, return_inverse=True)
    yd = y - (np.bincount(gi, y) / np.bincount(gi))[gi]
    ad = am - (np.bincount(gi, am) / np.bincount(gi))[gi]
    expid = np.array([f"{dd}_{a:.6f}" for dd, a in zip(day, am, strict=True)])
    eu, ei = np.unique(expid, return_inverse=True)
    for t, name in ((2, "top"), (0, "bottom")):
        m = tb == t
        slope = np.sum(yd[m] * ad[m]) / np.sum(ad[m] ** 2)
        bs = []
        for _ in range(2000):
            pick = rng.integers(0, len(eu), len(eu))
            cnt = np.bincount(pick, minlength=len(eu))
            wgt = cnt[ei[m]]
            bs.append(np.sum(wgt * yd[m] * ad[m]) / np.sum(wgt * ad[m] ** 2))
        bs = np.array(bs)
        se = bs.std(ddof=1)
        pp = float(np.mean(bs <= 0))
        print(f"S2 {name} tercile: slope dX/d(airmass) = {slope:+.3f} +- {se:.3f} "
              f"(one-sided bootstrap p {pp:.4f}), n blocks {m.sum()}")
    # S3 vanish
    free = np.array([segmax[k] < 0.001 for k in segs])
    topX = X[np.array([terc[k] == 2 for k in segs])].mean()
    if free.sum() < 5:
        print(f"S3 untestable: {free.sum()} telluric-free segments")
    else:
        xf = X[free]
        bs = [rng.choice(xf, len(xf)).mean() for _ in range(2000)]
        print(f"S3 telluric-free segments {free.sum()}: mean X {xf.mean():.3f} "
              f"[{np.percentile(bs, 2.5):.3f}, {np.percentile(bs, 97.5):.3f}]; top-W tercile mean X "
              f"{topX:.3f} -> {'PASS' if (xf.mean() < 0.10 and xf.mean() < 0.5 * topX) else 'FAIL'}")
    # S4 variant
    r4, p4 = perm_p(X, NL)
    print(f"S4 rho(X, N_lines) = {r4:+.3f}, p = {p4:.4f}")
    np.savez("tell_out.npz", segs=np.array(segs), X=X, W=W, lam=lam, NL=NL, free=free)
    print("\nper segment (lambda nm, W px, N_lines, X):")
    for k, l_, w_, n_, x_ in sorted(zip(segs, lam, W, NL, X, strict=True), key=lambda t: t[1]):
        print(f"  m{k[0]} s{k[1]}  {l_ / 10:6.1f}  {w_:7.3f}  {n_:5.1f}  {x_:+.3f}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
