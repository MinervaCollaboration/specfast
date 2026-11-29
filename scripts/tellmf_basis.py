"""Water and dry telluric optical-depth spectra from NEID's per-frame telluric models.

    python tellmf_basis.py --out basis.npz CACHE1.npz [CACHE2.npz ...]
        [--lam-range 4950 6350] [--max-airmass 3]

Input: line-atlas caches (``neid_lbl_cache.py``), one per day, each holding for
every frame the DRP telluric model ``tell`` (uint16, absorption depth 1 - T, x 65535) on
the observed-frame pixel grid ``wref * (1 + wscale)``, with the DRP's water
column ``pwv`` (mm) and ``airmass``.

Model, per pixel of a common observed-frame grid (the first cache's ``wref``):

    tau_j = -ln T_j = X_j * (W_j * tau_w + tau_d)            ("zenith" form)

fitted by least squares over all frames (normal equations accumulated
pixel by pixel), with tau_w the optical depth per mm of zenith water at
airmass 1 and tau_d the water-independent optical depth at airmass 1. The
alternative reading of the DRP column as slant water,

    tau_j = W_j * tau_w' + X_j * tau_d'                      ("slant" form)

is fitted too; the summed squared residuals of both forms are reported, and
both bases are saved. Pixels with T < 1e-3 in any used frame are flagged
(saturated cores; ``sat``).
"""

from __future__ import annotations

import argparse
import json

import numpy as np


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    p.add_argument("caches", nargs="+")
    p.add_argument("--out", required=True)
    p.add_argument("--lam-range", type=float, nargs=2, default=(4950.0, 6350.0))
    p.add_argument("--max-airmass", type=float, default=3.0)
    p.add_argument("--pwv-range", type=float, nargs=2, default=(0.3, 39.0))
    a = p.parse_args(argv)

    c0 = np.load(a.caches[0])
    wref0 = c0["wref"]
    med = np.array([np.median(w[w > 0]) if np.any(w > 0) else 0.0 for w in wref0])
    oi = np.where((med > a.lam_range[0]) & (med < a.lam_range[1]))[0]
    grid = wref0[oi]
    orders_m = c0["orders_m"][oi]
    no, npx = grid.shape
    # normal equations for both forms: regressors (XW, X) and (W, X)
    S = {
        k: np.zeros((no, npx))
        for k in ("aa", "ab", "bb", "ay", "by", "yy", "ss", "st", "tt", "sy", "ty")
    }
    nfr = np.zeros((no, npx))
    sat = np.zeros((no, npx), bool)
    used = []
    for f in a.caches:
        c = np.load(f)
        tell = c["tell"]  # load once (npz members decompress per access)
        if tell.shape[0] == 0:
            continue
        wref, wsc, am, pw, fn = c["wref"], c["wscale"], c["airmass"], c["pwv"], c["fname"]
        om = list(c["orders_m"])
        for j in range(tell.shape[0]):
            X, W = float(am[j]), float(pw[j])
            if not (np.isfinite(X) and np.isfinite(W)) or X > a.max_airmass or X < 1.0:
                continue
            if not (a.pwv_range[0] < W < a.pwv_range[1]):
                continue
            used.append((str(fn[j]), W, X))
            for k, m in enumerate(orders_m):
                if m not in om:
                    continue
                q = om.index(m)
                lam = wref[q] * (1 + wsc[j])
                ok = lam > 0
                if ok.sum() < 100:
                    continue
                T = 1.0 - tell[j, q][ok] / 65535.0
                Ti = np.interp(grid[k], lam[ok], T, left=np.nan, right=np.nan)
                g = np.isfinite(Ti) & (grid[k] > 0)
                sat[k] |= g & (Ti < 1e-3)
                y = np.where(g, -np.log(np.clip(Ti, 1e-3, 1.0)), 0.0)
                gg = g.astype(float)
                xa, xb = X * W, X  # zenith form
                S["aa"][k] += gg * xa * xa
                S["ab"][k] += gg * xa * xb
                S["bb"][k] += gg * xb * xb
                S["ay"][k] += xa * y
                S["by"][k] += xb * y
                S["yy"][k] += y * y
                xs, xt = W, X  # slant form
                S["ss"][k] += gg * xs * xs
                S["st"][k] += gg * xs * xt
                S["tt"][k] += gg * xt * xt
                S["sy"][k] += xs * y
                S["ty"][k] += xt * y
                nfr[k] += gg

    def solve(p11, p12, p22, q1, q2):
        det = p11 * p22 - p12**2
        with np.errstate(divide="ignore", invalid="ignore"):
            b1 = np.where(det > 0, (p22 * q1 - p12 * q2) / det, 0.0)
            b2 = np.where(det > 0, (p11 * q2 - p12 * q1) / det, 0.0)
        rss = S["yy"] - 2 * (b1 * q1 + b2 * q2) + b1**2 * p11 + 2 * b1 * b2 * p12 + b2**2 * p22
        return b1, b2, rss

    tw, td, rss_z = solve(S["aa"], S["ab"], S["bb"], S["ay"], S["by"])
    tws, tds, rss_s = solve(S["ss"], S["st"], S["tt"], S["sy"], S["ty"])
    good = (nfr >= 10) & ~sat
    summ = dict(
        n_frames=len(used),
        n_caches=len(a.caches),
        pwv_pct_5_50_95=np.percentile([u[1] for u in used], [5, 50, 95]).tolist(),
        airmass_pct_5_50_95=np.percentile([u[2] for u in used], [5, 50, 95]).tolist(),
        rss_zenith=float(rss_z[good].sum()),
        rss_slant=float(rss_s[good].sum()),
        tss=float(S["yy"][good].sum()),
        frac_sat=float(sat.mean()),
        max_tau_w=float(np.nanmax(np.where(good, tw, np.nan))),
        median_tau_d=float(np.nanmedian(np.where(good, td, np.nan))),
    )
    np.savez_compressed(
        a.out,
        grid=grid,
        orders_m=orders_m,
        tau_w=tw,
        tau_d=td,
        tau_w_slant=tws,
        tau_d_slant=tds,
        rss_zenith=rss_z,
        rss_slant=rss_s,
        nfr=nfr,
        sat=sat,
        summary=json.dumps(summ),
    )
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    main()
