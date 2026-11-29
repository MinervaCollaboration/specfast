"""Telluric imprint carried by an observed stellar template (e.g. a deconvolved DSST).

    python tellmf_tmplfit.py --template T.npz --ref R.npz --basis basis.npz --out out.json
        [--broaden-kms 0.896] [--ref-broaden-kms 0.896 | --ref-broaden-kms fit]
        [--lam-range 5010 6300] [--chunk 4] [--u-range 60] [--nboot 500] [--block 50]

The template was observed through the atmosphere, so it carries telluric lines at
its own epoch's position, water and airmass. In the template's own wavelength
frame (study `studies/tellmf`, addendum 2):

    ln D = q_c(lambda) + ln S(lambda e^{-v_s/c})
           - k_w tau_w(lambda e^{-u/c}) - k_d tau_d(lambda e^{-u/c})

- D: the template (``T.npz``: ``lam``, ``flux``), convolved with a Gaussian of
  ``--broaden-kms`` (to the telluric basis's resolution);
- S: a telluric-free reference of the same star (``R.npz``: ``lam``, ``flux``),
  convolved with ``--ref-broaden-kms`` (``fit``: chosen by minimum chi^2 on a grid);
- q_c: a quadratic per ``--chunk`` A chunk;
- tau_w, tau_d: the slant-form basis of ``tellmf_basis.py`` (per mm of
  line-of-sight water, per airmass), observed frame.

v_s is fixed by cross-correlation (high-passed ln flux). u is scanned in 0.25 km/s
steps over +-``--u-range`` around v_s; at each u, (q_c, k_w, k_d) is linear least
squares, with 4-sigma clipping at the best u, then a rescan. Bootstrap: resamples
of ``--block`` A blocks (k_w, k_d at the best u, and u from a +-5 km/s rescan).

Output: v_s, u, dv_K = u - v_s (the template's telluric lines in the star's rest
frame, relative to S's frame), k_w (slant mm, basis units), k_d (airmass), CIs,
the chi^2 scan, and per-region amplitudes. For a template whose star frame is
placed by a known velocity, BERV_K = vsys + u - v_s.
"""

from __future__ import annotations

import argparse
import json

import numpy as np
from scipy.ndimage import gaussian_filter1d, uniform_filter1d

C_KMS = 299792.458
STEP_KMS = 0.3


def gauss(y, sigma_kms):
    if sigma_kms <= 0:
        return y
    return gaussian_filter1d(y, sigma_kms / STEP_KMS, mode="nearest")


def stitch_basis(b, key):
    """one increasing (lam, tau) series from the basis orders (mean where orders overlap)."""
    lam = np.concatenate([g[g > 0] for g in b["grid"]])
    val = np.concatenate([v[g > 0] for g, v in zip(b["grid"], b[key], strict=True)])
    o = np.argsort(lam)
    lam, val = lam[o], val[o]
    grid = np.arange(np.log(lam[0]), np.log(lam[-1]), STEP_KMS / C_KMS)
    lnl = np.log(lam)
    idx = np.clip(np.searchsorted(grid, lnl), 0, grid.size - 1)
    s = np.bincount(idx, val, minlength=grid.size)
    n = np.bincount(idx, minlength=grid.size)
    ok = n > 0
    out = np.interp(grid, grid[ok], s[ok] / n[ok])
    return grid, np.clip(out, 0, None)


class Projector:
    """residualise vectors against a quadratic per chunk (orthonormal per-chunk basis)."""

    def __init__(self, lnl, chunk_id, w):
        self.cid = chunk_id
        self.nc = chunk_id.max() + 1
        lo = np.bincount(chunk_id, lnl, self.nc) / np.maximum(
            np.bincount(chunk_id, None, self.nc), 1
        )
        x = (lnl - lo[chunk_id]) * 1e4
        B = np.vstack([np.ones_like(x), x, x * x])  # (3, n)
        self.w = w
        G = np.zeros((self.nc, 3, 3))
        for i in range(3):
            for j in range(i, 3):
                G[:, i, j] = G[:, j, i] = np.bincount(chunk_id, w * B[i] * B[j], self.nc)
        G += np.eye(3)[None] * 1e-12
        self.Gi = np.linalg.pinv(G)
        self.B = B

    def resid(self, y):
        c = np.vstack([np.bincount(self.cid, self.w * self.B[i] * y, self.nc) for i in range(3)]).T
        coef = np.einsum("cij,cj->ci", self.Gi, c)
        return y - np.einsum("in,ni->n", self.B, coef[self.cid])


def fit_k(r, cols, w):
    """weighted least squares r = sum_j k_j cols[j]; returns k, chi^2."""
    Xc = np.vstack(cols)
    A = (Xc * w) @ Xc.T
    b = (Xc * w) @ r
    k = np.linalg.solve(A + np.eye(len(cols)) * 1e-12, b)
    chi2 = np.sum(w * (r - k @ Xc) ** 2)
    return k, chi2


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    p.add_argument("--template", required=True)
    p.add_argument("--ref", required=True)
    p.add_argument("--basis", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--broaden-kms", type=float, default=0.896)
    p.add_argument("--ref-broaden-kms", default="0.896")
    p.add_argument("--lam-range", type=float, nargs=2, default=(5010.0, 6300.0))
    p.add_argument("--chunk", type=float, default=4.0)
    p.add_argument("--u-range", type=float, default=60.0)
    p.add_argument(
        "--fix-u", type=float, default=None, help="telluric shift u (km/s) fixed, no scan"
    )
    p.add_argument("--nboot", type=int, default=500)
    p.add_argument("--block", type=float, default=50.0)
    p.add_argument("--seed", type=int, default=5)
    p.add_argument(
        "--ref-tellurics",
        action="store_true",
        help="the reference is itself an observed template: also fit its tellurics "
        "(k_ref_w, k_ref_d), at shift u + v_s in the template's frame (same observed-frame u)",
    )
    a = p.parse_args(argv)

    T = np.load(a.template)
    R = np.load(a.ref)
    B = np.load(a.basis)
    lo, hi = a.lam_range
    lnl = np.arange(np.log(lo), np.log(hi), STEP_KMS / C_KMS)
    lam = np.exp(lnl)
    D = np.interp(lnl, np.log(T["lam"]), T["flux"], left=np.nan, right=np.nan)
    D = gauss(np.nan_to_num(D, nan=1.0), a.broaden_kms)
    # reference on a wider grid (it is shifted)
    lnr = np.arange(np.log(R["lam"].min()), np.log(R["lam"].max()), STEP_KMS / C_KMS)
    S0 = np.interp(lnr, np.log(R["lam"]), R["flux"])

    def hp(y):
        ly = np.log(np.clip(y, 1e-3, None))
        return ly - uniform_filter1d(ly, 301, mode="nearest")

    # v_s by cross-correlation of high-passed ln flux
    def xcorr(S, vlo, vhi, dv):
        hd = hp(D)
        vs = np.arange(vlo, vhi + dv / 2, dv)
        cc = []
        for v in vs:
            s = np.interp(lnl - np.log1p(v / C_KMS), lnr, S, left=np.nan, right=np.nan)
            m = np.isfinite(s)
            hs = hp(np.where(m, s, 1.0))
            cc.append(np.corrcoef(hd[m], hs[m])[0, 1])
        cc = np.array(cc)
        i = int(np.argmax(cc))
        if 0 < i < len(vs) - 1:
            den = cc[i - 1] - 2 * cc[i] + cc[i + 1]
            vbest = vs[i] + 0.5 * dv * (cc[i - 1] - cc[i + 1]) / den if den != 0 else vs[i]
        else:
            vbest = vs[i]
        return float(vbest), float(cc.max())

    rb = a.ref_broaden_kms
    sig_grid = (
        [float(rb)] if rb != "fit" else [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0]
    )
    v_s, ccmax = xcorr(gauss(S0, sig_grid[len(sig_grid) // 2]), -150, 150, 1.0)
    v_s, ccmax = xcorr(gauss(S0, sig_grid[len(sig_grid) // 2]), v_s - 2, v_s + 2, 0.05)
    cid = np.floor((lam - lo) / a.chunk).astype(int)
    best = None
    for sg in sig_grid:
        S = np.interp(lnl - np.log1p(v_s / C_KMS), lnr, gauss(S0, sg))
        ok = (D > 0.05) & (S > 0.05)
        # r = ln S - ln D = k_w tau_w + k_d tau_d + chunk quadratic (absorption -> k > 0)
        r = np.where(ok, np.log(np.clip(S, 1e-3, None)) - np.log(np.clip(D, 1e-3, None)), 0.0)
        P = Projector(lnl, cid, ok.astype(float))
        rr = P.resid(r)
        c2 = float(np.sum(ok * rr**2))
        if best is None or c2 < best[0]:
            best = (c2, sg, r, ok)
    _, sig_ref, r, ok = best

    gb, tw0 = stitch_basis(B, "tau_w_slant")
    _, td0 = stitch_basis(B, "tau_d_slant")

    def taus(u):
        x = lnl - np.log1p(u / C_KMS)
        cols = [
            np.interp(x, gb, tw0, left=0.0, right=0.0),
            np.interp(x, gb, td0, left=0.0, right=0.0),
        ]
        if a.ref_tellurics:  # the reference's own lines enter ln S - ln D with a minus sign
            x2 = x - np.log1p(v_s / C_KMS)
            cols += [
                -np.interp(x2, gb, tw0, left=0.0, right=0.0),
                -np.interp(x2, gb, td0, left=0.0, right=0.0),
            ]
        return cols

    w = ok.astype(float)

    def scan(us, w):
        P = Projector(lnl, cid, w)
        rr = P.resid(r)
        out = []
        for u in us:
            k, c2 = fit_k(rr, [P.resid(t) for t in taus(u)], w)
            out.append((c2, u, k))
        return out, P, rr

    us = (
        np.array([a.fix_u])
        if a.fix_u is not None
        else np.arange(v_s - a.u_range, v_s + a.u_range + 0.01, 0.25)
    )
    for _ in range(3):  # scan, clip at the best u, rescan
        sc, P, rr = scan(us, w)
        c2, ub, kb = min(sc, key=lambda q: q[0])
        res = rr - kb @ np.vstack([P.resid(t) for t in taus(ub)])
        s = np.sqrt(np.sum(w * res**2) / w.sum())
        w = (ok & (np.abs(res) < 4 * s)).astype(float)
    sc, P, rr = scan(us, w)
    c2, ub, kb = min(sc, key=lambda q: q[0])
    cols = taus(ub)
    tw = cols[0]
    colr = [P.resid(t) for t in cols]
    twr = colr[0]
    res = rr - kb @ np.vstack(colr)
    sig = float(np.sqrt(np.sum(w * res**2) / w.sum()))
    c2_0 = float(np.sum(w * rr**2))
    # formal errors (white, per pixel sig; pixels correlated over ~resolution -> also bootstrap)
    Xc = np.vstack(colr)
    cov = np.linalg.pinv((Xc * w) @ Xc.T) * sig**2
    # bootstrap over blocks
    rng = np.random.default_rng(a.seed)
    bid = np.floor((lam - lo) / a.block).astype(int)
    nb = bid.max() + 1
    members = [np.where(bid == i)[0] for i in range(nb)]
    kb_boot, ub_boot = [], []
    unar = np.arange(ub - 5, ub + 5.01, 0.25) if a.fix_u is None else np.array([ub])
    tw_n = {u: [P.resid(t) for t in taus(u)] for u in unar}
    for _ in range(a.nboot):
        pick = rng.integers(0, nb, nb)
        cnt = np.bincount(np.concatenate([members[i] for i in pick]), minlength=lam.size)
        ww = w * cnt
        best_b = None
        for u in unar:
            k, cc2 = fit_k(rr, tw_n[u], ww)
            if best_b is None or cc2 < best_b[0]:
                best_b = (cc2, u, k)
        ub_boot.append(best_b[1])
        tt = tw_n[unar[np.argmin(np.abs(unar - ub))]]
        kb_boot.append(fit_k(rr, tt, ww)[0])
    kb_boot = np.array(kb_boot)
    ub_boot = np.array(ub_boot)
    # per-region water amplitude (water only, d fixed at kb[1])
    regions = {
        "5010-5850": (5010, 5850),
        "5850-6000": (5850, 6000),
        "6000-6260": (6000, 6260),
        "6260-6300": (6260, 6300),
    }
    reg = {}
    for nm, (l1, l2) in regions.items():
        m = w * ((lam >= l1) & (lam < l2))
        den = np.sum(m * twr * twr)
        reg[nm] = (
            dict(
                k_w=float(np.sum(m * twr * (rr - kb[1:] @ Xc[1:])) / den),
                sum_tau_w=float(np.sum(m * tw)),
            )
            if den > 0
            else None
        )
    out = dict(
        v_s=v_s,
        xcorr_peak=ccmax,
        ref_broaden_kms=sig_ref,
        broaden_kms=a.broaden_kms,
        u=float(ub),
        dv_K=float(ub - v_s),
        k_w=float(kb[0]),
        k_d=float(kb[1]),
        k_w_formal=float(np.sqrt(cov[0, 0])),
        k_d_formal=float(np.sqrt(cov[1, 1])),
        k_w_ci=[
            float(np.percentile(kb_boot[:, 0], 2.5)),
            float(np.percentile(kb_boot[:, 0], 97.5)),
        ],
        k_d_ci=[
            float(np.percentile(kb_boot[:, 1], 2.5)),
            float(np.percentile(kb_boot[:, 1], 97.5)),
        ],
        k_ref_w=float(kb[2]) if a.ref_tellurics else None,
        k_ref_d=float(kb[3]) if a.ref_tellurics else None,
        k_ref_w_ci=[float(np.percentile(kb_boot[:, 2], q)) for q in (2.5, 97.5)]
        if a.ref_tellurics
        else None,
        u_ci=[float(np.percentile(ub_boot, 2.5)), float(np.percentile(ub_boot, 97.5))],
        resid_rms=sig,
        chi2_best=float(c2),
        chi2_k0=c2_0,
        n_pix=int(w.sum()),
        regions=reg,
        scan_u=[float(q[1]) for q in sc],
        scan_chi2=[float(q[0]) for q in sc],
        scan_kw=[float(q[2][0]) for q in sc],
        scan_kd=[float(q[2][1]) for q in sc],
    )
    json.dump(out, open(a.out, "w"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if not k.startswith("scan")}, indent=1))


if __name__ == "__main__":
    main()
