"""maskfallback injection (README note 5): resample proc SCI flux in ln lambda, identically for every method.

usage: python inject.py SRC_PROC_DIR DEST_PROC_DIR FRAMES.txt K_MPS

v_inj(t) = K sin(2 pi (t - T0) / P), P = 7.3 d, T0 = BJD_TDB 2460000.0, t = header SSBJD100 (BJD_TDB of the
DRP's flux-weighted midpoint). Per order of channel 0 (SCI): cubic spline of flux against ln lambda through
the good pixels, evaluated on 10 sub-pixels per native pixel at ln lambda - ln(1 + v_inj / c); each pixel
takes the mean of its sub-pixels. Variance, wavelength and mask are copied unchanged. K = 0 is the null.
"""
import os
import sys

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
from astropy.io import fits  # noqa: E402
from scipy.interpolate import CubicSpline  # noqa: E402

C_MPS = 299792458.0
P_D, T0, NSUB = 7.3, 2460000.0, 10


def v_inj(bjd, k_mps):
    return k_mps * np.sin(2 * np.pi * (bjd - T0) / P_D)


def resample_order(wave, flux, good, v):
    out = flux.copy()
    ok = good & np.isfinite(flux) & (wave > 0)
    if ok.sum() < 10:
        return out
    x = np.log(wave[ok])
    cs = CubicSpline(x, flux[ok])
    pix = np.flatnonzero(wave > 0)
    lw = np.log(wave[pix])
    # sub-pixel positions: pixel edges at midpoints of neighbouring ln lambda
    edges = np.empty(lw.size + 1)
    edges[1:-1] = 0.5 * (lw[1:] + lw[:-1])
    edges[0] = lw[0] - 0.5 * (lw[1] - lw[0])
    edges[-1] = lw[-1] + 0.5 * (lw[-1] - lw[-2])
    frac = (np.arange(NSUB) + 0.5) / NSUB
    sub = edges[:-1, None] + (edges[1:] - edges[:-1])[:, None] * frac[None, :]
    sub = sub - np.log1p(v / C_MPS)
    inside = (sub >= x[0]) & (sub <= x[-1])
    val = np.where(inside, cs(np.clip(sub, x[0], x[-1])), np.nan)
    newf = np.nanmean(val, axis=1)
    sel = ok[pix] & np.all(inside, axis=1)
    out[pix[sel]] = newf[sel]
    return out


def main(src, dest, frames, k_mps):
    k_mps = float(k_mps)
    src, dest = Path(src), Path(dest)
    dest.mkdir(parents=True, exist_ok=True)
    for n in Path(frames).read_text().split():
        n = n.replace(".fits", "")
        s, d = src / f"{n}.proc.fits", dest / f"{n}.proc.fits"
        if d.exists():
            continue
        with fits.open(s, memmap=False) as hl:
            h = hl[0].header
            v = float(v_inj(float(h["SSBJD100"]), k_mps))
            flux = np.array(hl[0].data, np.float64)
            wave = np.asarray(hl[2].data, np.float64)
            good = np.asarray(hl[3].data) == 1
            for o in range(flux.shape[1]):
                flux[0, o] = resample_order(wave[0, o], flux[0, o], good[0, o], v)
            hl[0].data = flux.astype(np.float32)
            hl[0].header["X2INJK"] = (k_mps, "maskfallback injected K [m/s]")
            hl[0].header["X2INJV"] = (v, "maskfallback injected v this frame [m/s]")
            hl.writeto(d)
        print(n, f"{v:+.4f}", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
