"""neidera V1 diagnostic: each frame's delivered map minus its era map (run B).

usage: python v1_frames.py WAVELENGTH_ERA_MAP.npz PROC_DIR
Per night: rms over pixels and over 1024-px segment medians of c x (ln
lambda_delivered - ln M_era), uniform part removed; and the engine map minus a
direct per-pixel median of the era's frames (drift removed).
"""
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits

C = 299792458.0


def main(mp, procdir):
    z = np.load(mp, allow_pickle=True)
    orders = list(z["orders"])
    frames, fe = list(z["frame"]), list(z["frame_era"])
    for ei, era in enumerate(z["eras"]):
        fs = [f for f, e in zip(frames, fe, strict=True) if e == era]
        L = np.array([np.log(fits.getdata(Path(procdir) / f"{f}.proc.fits", 2)[0][orders]) for f in fs])
        M = z["lnlam"][ei, 0]
        u = np.median(L - L[0], axis=(1, 2))
        D = np.median(L - u[:, None, None], axis=0)
        dd = C * (M - D)
        dd -= np.median(dd)
        print(f"{era}: {len(fs)} frames; engine map - direct median: max |{np.abs(dd).max():.3f}| m/s")
        nights = {}
        for k, f in enumerate(fs):
            d = C * (L[k] - M)
            d -= np.median(d)
            seg = np.array([[np.median(d[o, 1024 * s:1024 * (s + 1)]) for s in range(9)]
                            for o in range(len(orders))])
            nights.setdefault(f[7:15], []).append((np.std(d), np.std(seg), np.median(np.abs(seg))))
        for n, v in nights.items():
            v = np.array(v)
            print(f"  {n}: {len(v)} frames, pixel sd {v[:, 0].mean():6.1f}, segment sd {v[:, 1].mean():6.2f}, "
                  f"median |segment| {v[:, 2].mean():6.2f} m/s (spread within night {np.ptp(v[:, 1]):.2f})")


if __name__ == "__main__":
    main(*sys.argv[1:])
