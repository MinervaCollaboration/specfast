"""neidframe analysis (README.md): frame coherence of pixel residuals + S0-S2.

usage: python analyze.py G1.npz [G2.npz ...]
"""
import os
import sys

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

import numpy as np  # noqa: E402
from scipy.stats import rankdata  # noqa: E402

from specfast.conventions import C_MPS, measured_redshift  # noqa: E402

SAME, SEP = 0.25, 1.0


def zscores(key, segid, v, s):
    w = 1 / s**2
    ku, ki = np.unique(key, return_inverse=True)
    su, si = np.unique(segid, return_inverse=True)
    off = np.zeros(len(su))
    for _ in range(30):
        ve = np.bincount(ki, w * (v - off[si]), len(ku)) / np.bincount(ki, w, len(ku))
        off = np.bincount(si, w * (v - ve[ki]), len(su)) / np.bincount(si, w, len(su))
        off -= np.sum(off * np.bincount(si, w, len(su))) / np.sum(w)
    return (v - ve[ki] - off[si]) / s


def shifted(u, w, delta):
    """u(x + delta), w(x + delta) by linear interpolation; nan/0 outside."""
    n = len(u)
    x = np.arange(n) + delta
    i0 = np.floor(x).astype(int)
    t = x - i0
    ok = (i0 >= 0) & (i0 + 1 < n)
    out_u = np.full(n, np.nan)
    out_w = np.zeros(n)
    a, b = i0[ok], i0[ok] + 1
    good = ok.copy()
    good[ok] = (w[a] > 0) & (w[b] > 0)
    a, b, tt = i0[good], i0[good] + 1, t[good]
    out_u[good] = (1 - tt) * u[a] + tt * u[b]
    out_w[good] = 1 / ((1 - tt) / w[a] + tt / w[b])
    return out_u, out_w


def wcov(u1, w1, u2, w2):
    g = (w1 > 0) & (w2 > 0) & np.isfinite(u1) & np.isfinite(u2)
    if g.sum() < 50:
        return np.nan
    ww = np.sqrt(w1[g] * w2[g])
    a = u1[g] - np.sum(ww * u1[g]) / ww.sum()
    b = u2[g] - np.sum(ww * u2[g]) / ww.sum()
    return float(np.sum(ww * a * b) / ww.sum())


def main(files):
    recs = []  # (seg label, day_i, day_j, |Delta|, C_det, C_star)
    seg_rows = []  # per block: segid, key/day, z
    segX, segSN, segOrder, segC = {}, {}, {}, {}
    eps_rows = []
    lag_pairs = []  # (day, z_t, z_t+1) consecutive frames, per segment
    for f in files:
        d = np.load(f)
        key, om, sg, p0 = d["key"], d["order_m"], d["segment"], d["p0"]
        U, W, Z, SN = d["U"], d["W"], d["Z"], d["SN"]
        dates = d["date_obs"]
        day = np.array([x[:10] for x in dates])
        orders = list(d["orders"])
        zb_all, lnscale, expv, wave0 = d["zb"], d["lnscale"], d["exp_v"], d["wave0"]
        segid = om * 100 + sg
        seg_len = {(int(a), int(b)): int(c) - int(p) for a, b, p, c, _, _ in d["seg_meta"]}
        z = zscores(key, segid, d["v"], d["v_sigma"])
        tord = np.argsort(dates)
        for sid in np.unique(segid):
            idx = np.where(segid == sid)[0]
            m, s = int(sid // 100), int(sid % 100)
            j = orders.index(m)
            e = key[idx]
            pp0 = int(p0[idx[0]])
            npx = seg_len[(m, s)]
            ln = np.log(wave0[j, pp0:pp0 + npx])
            dl = float(np.nanmedian(np.diff(ln)))
            zm = measured_redshift(expv[e], zb_all[e, 173 - m])
            delta = (np.log1p(zm) - lnscale[e, j]) / dl  # stellar position shift [px]
            u = np.nan_to_num(U[idx, :npx].astype(np.float64))
            w = W[idx, :npx].astype(np.float64)
            # remove each frame's weighted mean
            u = u - (np.sum(u * w, 1) / np.maximum(w.sum(1), 1e-30))[:, None]
            u[w <= 0] = 0.0
            ne = len(idx)
            dd = day[e]
            for a_ in range(ne):
                for b_ in range(a_ + 1, ne):
                    if dd[a_] == dd[b_]:
                        continue
                    D = delta[b_] - delta[a_]
                    ad = abs(D)
                    if ad <= SAME:
                        c = wcov(u[a_], w[a_], u[b_], w[b_])
                        recs.append((sid, dd[a_], dd[b_], ad, c, c))
                    elif ad >= SEP:
                        cd = wcov(u[a_], w[a_], u[b_], w[b_])
                        us, ws = shifted(u[b_], w[b_], D)
                        cs = wcov(u[a_], w[a_], us, ws)
                        recs.append((sid, dd[a_], dd[b_], ad, cd, cs))
            zz = z[idx]
            segX[sid] = float(np.mean(zz**2) - 1)
            segSN[sid] = float(np.nanmedian(SN[idx]))
            segOrder[sid] = m
            # S2 lag-1 within day, in time order
            order_t = idx[np.argsort(dates[key[idx]])]
            for dname in np.unique(day[key[order_t]]):
                sel = order_t[day[key[order_t]] == dname]
                zs = z[sel] - z[sel].mean()
                for t in range(len(zs) - 1):
                    lag_pairs.append((dname, zs[t], zs[t + 1]))
        # S1 pixel eps per order
        for m in orders:
            bm = om == m
            zz = Z[bm].ravel()
            ss = SN[bm].ravel()
            g = np.isfinite(zz) & np.isfinite(ss)
            A = np.vstack([np.ones(g.sum()), ss[g] ** 2]).T
            coef = np.linalg.lstsq(A, zz[g] ** 2, rcond=None)[0]
            eps_rows.append((m, coef[0], coef[1], float(np.median(ss[g]))))
        del tord

    sid = np.array([r[0] for r in recs])
    di = np.array([r[1] for r in recs])
    dj = np.array([r[2] for r in recs])
    ad = np.array([r[3] for r in recs])
    cdet = np.array([r[4] for r in recs])
    cst = np.array([r[5] for r in recs])
    ok = np.isfinite(cdet) & np.isfinite(cst)
    sid, di, dj, ad, cdet, cst = sid[ok], di[ok], dj[ok], ad[ok], cdet[ok], cst[ok]
    same = ad <= SAME
    sep = ad >= SEP
    days = np.unique(np.concatenate([di, dj]))
    print(f"pairs: same {same.sum()}, separated {sep.sum()}; days {len(days)}; segments {len(segX)}")

    def fracs(wday):
        wp = wday[di] * wday[dj]
        cs_ = np.sum(wp[same] * cdet[same]) / np.sum(wp[same])
        fd = np.sum(wp[sep] * cdet[sep]) / np.sum(wp[sep]) / cs_
        fs = np.sum(wp[sep] * cst[sep]) / np.sum(wp[sep]) / cs_
        return cs_, fd, fs

    dindex = {x: i for i, x in enumerate(days)}
    di_i = np.array([dindex[x] for x in di])
    dj_i = np.array([dindex[x] for x in dj])
    di, dj = di_i, dj_i
    cs0, fd0, fs0 = fracs(np.ones(len(days)))
    rng = np.random.default_rng(0)
    bs = []
    for _ in range(1000):
        cnt = np.bincount(rng.integers(0, len(days), len(days)), minlength=len(days)).astype(float)
        bs.append(fracs(cnt))
    bs = np.array(bs)
    p_same = float(np.mean(bs[:, 0] <= 0))
    diff = bs[:, 1] - bs[:, 2]
    lo, hi = np.nanpercentile(diff, [2.5, 97.5])
    print(f"C_same {cs0:.3e} (fractional^2; sqrt {np.sqrt(max(cs0, 0)):.2e}), one-sided p(<=0) {p_same:.4f}")
    print(f"f_det {fd0:.3f} [{np.nanpercentile(bs[:, 1], 2.5):.3f}, {np.nanpercentile(bs[:, 1], 97.5):.3f}]  "
          f"f_star {fs0:.3f} [{np.nanpercentile(bs[:, 2], 2.5):.3f}, {np.nanpercentile(bs[:, 2], 97.5):.3f}]  "
          f"f_det - f_star {fd0 - fs0:+.3f} [{lo:+.3f}, {hi:+.3f}]")
    if p_same >= 0.01:
        verdict = "NEITHER (no reproducible structure)"
    elif fd0 >= 0.5 and fd0 - fs0 >= 0.3 and lo > 0:
        verdict = "DETECTOR"
    elif fs0 >= 0.5 and fs0 - fd0 >= 0.3 and hi < 0:
        verdict = "STELLAR"
    else:
        verdict = "MIXED / UNRESOLVED"
    print(f"PRIMARY verdict: {verdict}")
    if p_same >= 0.01:
        v2 = "NEITHER (no reproducible structure)"
    elif fd0 >= 0.5 and fd0 - fs0 >= 0.15 and lo > 0:
        v2 = "DETECTOR"
    elif fs0 >= 0.5 and fs0 - fd0 >= 0.15 and hi < 0:
        v2 = "STELLAR"
    else:
        v2 = "MIXED / UNRESOLVED"
    print(f"validated-rule verdict (margin 0.15, amendment 3): {v2}")
    # per-order breakdown (descriptive)
    print("per order: m  C_same  f_det  f_star  (n same, n sep)")
    for m in sorted(set(segOrder.values()), reverse=True):
        mm = np.array([segOrder[x] == m for x in sid])
        cs_ = cdet[mm & same].mean()
        print(f"  {m}  {cs_:.2e}  {cdet[mm & sep].mean() / cs_:+.2f}  {cst[mm & sep].mean() / cs_:+.2f}  "
              f"({(mm & same).sum()}, {(mm & sep).sum()})")
    # S0
    segs = sorted(segX)
    X = np.array([segX[s] for s in segs])
    Cseg = np.array([cdet[(sid == s) & same].mean() if np.any((sid == s) & same) else np.nan for s in segs])
    g = np.isfinite(Cseg)
    r0 = np.corrcoef(rankdata(X[g]), rankdata(Cseg[g]))[0, 1]
    pr = [np.corrcoef(rankdata(X[g]), rng.permutation(rankdata(Cseg[g])))[0, 1] for _ in range(10000)]
    p0 = (np.sum(np.array(pr) >= r0) + 1) / 10001
    print(f"S0 rho(X, C_same per segment) {r0:+.3f}, p {p0:.4f}; overall X {np.mean(X):.3f}")
    # S1 within-order ranks
    SNs = np.array([segSN[s] for s in segs])
    Os = np.array([segOrder[s] for s in segs])

    def within_rank(v):
        out = np.empty(len(v))
        for m in np.unique(Os):
            k = Os == m
            out[k] = (rankdata(v[k]) - 0.5) / k.sum() - 0.5
        return out

    rx, rs = within_rank(X), within_rank(SNs)
    r1 = np.corrcoef(rx, rs)[0, 1]
    perm = []
    for _ in range(10000):
        rp = rs.copy()
        for m in np.unique(Os):
            k = np.where(Os == m)[0]
            rp[k] = rng.permutation(rp[k])
        perm.append(np.corrcoef(rx, rp)[0, 1])
    p1 = (np.sum(np.array(perm) >= r1) + 1) / 10001
    print(f"S1 within-order rho(X, S/N) {r1:+.3f}, p {p1:.4f}")
    print("S1 pixel: m  intercept  eps^2 slope  eps  median S/N")
    for m, c0, c1, msn in sorted(eps_rows, reverse=True):
        print(f"  {m}  {c0:.3f}  {c1:.2e}  {np.sqrt(max(c1, 0)):.1e}  {msn:.0f}")
    # S2 lag-1
    ld = np.array([x[0] for x in lag_pairs])
    a = np.array([x[1] for x in lag_pairs])
    b = np.array([x[2] for x in lag_pairs])
    rl = np.sum(a * b) / np.sqrt(np.sum(a * a) * np.sum(b * b))
    ud = np.unique(ld)
    bl = []
    for _ in range(2000):
        pick = rng.choice(ud, len(ud))
        k = np.concatenate([np.where(ld == x)[0] for x in pick])
        bl.append(np.sum(a[k] * b[k]) / np.sqrt(np.sum(a[k] ** 2) * np.sum(b[k] ** 2)))
    bl = np.array(bl)
    print(f"S2 lag-1 autocorrelation of block z {rl:+.3f} [{np.percentile(bl, 2.5):+.3f}, "
          f"{np.percentile(bl, 97.5):+.3f}], one-sided p {np.mean(bl <= 0):.4f}, n pairs {len(a)}")
    np.savez("frame_out.npz", segs=np.array(segs), X=X, Cseg=Cseg, SN=SNs, order=Os)


if __name__ == "__main__":
    main(sys.argv[1:])
