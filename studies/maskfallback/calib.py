"""maskfallback calibration (PREREG.md, method B): star.prior_sigma for the window runs.

usage: python calib.py RUN_DIR
The median over orders of the per-order rms of (flux - prior) on the template's
own node grid, over nodes with |flux - prior| > 1e-12, from RUN_DIR/templates.npz
(the recipe of the sigma Dra transfer's 0.0185; prior_sigma's own units).
"""
import sys

import numpy as np


def main(run):
    t = np.load(f"{run}/templates.npz", allow_pickle=True)
    orders = sorted({int(k.split("_")[0][1:]) for k in t.files if k.endswith("_flux")})
    rms, frac = [], []
    for o in orders:
        d = np.asarray(t[f"o{o}_flux"], float) - np.asarray(t[f"o{o}_prior"], float)
        m = np.isfinite(d) & (np.abs(d) > 1e-12)
        rms.append(np.sqrt(np.mean(d[m] ** 2)))
        frac.append(m.mean())
        print(f"order {o:3d}: rms(flux - prior) {rms[-1]:.5f} over {m.sum()} nodes ({100 * frac[-1]:.0f}%)")
    print(f"{len(orders)} orders; range {min(rms):.5f}-{max(rms):.5f}; covered nodes {100 * np.mean(frac):.0f}%")
    print(f"PRIOR_SIGMA (median over orders) = {np.median(rms):.4f}")


if __name__ == "__main__":
    main(sys.argv[1])
