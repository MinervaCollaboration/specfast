"""NRES science frames from pixels: own extraction of the BANZAI-NRES ``e92-2d`` image.

The ``e92-2d`` product is BANZAI-NRES's processed 2-D science frame (overscan,
bias, dark and gain applied; electrons). BANZAI-NRES extracts its ``e92-1d``
spectra from this image with the master lamp flat's optimal weights, and its
``BackgroundSubtractor`` stage is switched off, so the interorder (scattered)
light stays in the 1-D flux as an additive pedestal. This module provides
the pieces for an independent extraction:

- :func:`trace_centres`: per-trace, per-column centroid of a flat's
  ``PROFILE`` within its ``TRACES`` labels.
- :func:`interorder_background`: smooth 2-D background from pixels farther
  than ``mask_half_width`` from every fibre centre (lit traces and the
  mirrored position of an unlit fibre), interpolated across the traces.
- :func:`horne_extract`: optimal extraction (Horne 1986) of one trace with
  a model variance, a background image and cosmic-ray rejection.
- :func:`mirrored_centre`: centre of the unlit science fibre, which sits on
  the other side of the ThAr fibre at the same separation.
- :func:`leakage_coefficient`: regression of the unlit fibre's high-passed
  spectrum on the ThAr fibre's (cross-talk from the simultaneous reference).

Everything works on plain arrays; reading files is left to the caller.
"""

from __future__ import annotations

import numpy as np
from scipy.ndimage import median_filter, uniform_filter1d

__all__ = [
    "horne_extract",
    "interorder_background",
    "leakage_coefficient",
    "mirrored_centre",
    "trace_centres",
]


def trace_centres(traces: np.ndarray, profile: np.ndarray) -> np.ndarray:
    """Profile-weighted row centroid of every trace label per column.

    Returns an array ``(max_label + 1, ncol)``; row ``i`` is trace label ``i``
    (NaN where the trace has no pixels in a column; row 0 is unused).
    """
    traces = np.asarray(traces)
    ny, nx = traces.shape
    sel = traces > 0
    ys, xs = np.nonzero(sel)
    tid = traces[sel].astype(np.int64)
    p = np.asarray(profile, float)[sel]
    n = int(tid.max()) + 1 if tid.size else 1
    key = tid * nx + xs
    s = np.bincount(key, p, minlength=n * nx).reshape(n, nx)
    sy = np.bincount(key, p * ys, minlength=n * nx).reshape(n, nx)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(s > 0, sy / np.where(s > 0, s, 1.0), np.nan)


def mirrored_centre(c_thar: np.ndarray, c_sci: np.ndarray) -> np.ndarray:
    """Centre of the unlit science fibre: the science trace reflected about the ThAr trace."""
    return 2.0 * np.asarray(c_thar, float) - np.asarray(c_sci, float)


def interorder_background(
    image: np.ndarray,
    centres: list[np.ndarray],
    mask_half_width: float = 7.0,
    xbin: int = 32,
    ysmooth: int = 9,
) -> np.ndarray:
    """Smooth background model of a 2-D echelle frame.

    Pixels within ``mask_half_width`` rows of any centre in ``centres`` (one
    array of per-column rows per fibre trace) are excluded. In each block of
    ``xbin`` columns the row-wise median of the remaining pixels is smoothed
    along rows (median then boxcar of ``ysmooth``) and interpolated across
    the masked rows; blocks are then interpolated linearly in column.
    """
    img = np.asarray(image, float)
    ny, nx = img.shape
    yy = np.arange(ny)
    mask = np.zeros((ny, nx), bool)
    for c in centres:
        c = np.asarray(c, float)
        good = np.isfinite(c)
        lo = np.clip(np.floor(np.where(good, c, -1e4) - mask_half_width).astype(int), 0, ny)
        hi = np.clip(np.ceil(np.where(good, c, -1e4) + mask_half_width).astype(int) + 1, 0, ny)
        for x in np.nonzero(good)[0]:
            mask[lo[x] : hi[x], x] = True
    mask |= ~np.isfinite(img)
    nb = max(1, nx // xbin)
    B = np.full((ny, nb), np.nan)
    for b in range(nb):
        sl = slice(b * xbin, nx if b == nb - 1 else (b + 1) * xbin)
        blk = np.where(mask[:, sl], np.nan, img[:, sl])
        good_rows = np.isfinite(blk).any(axis=1)
        if good_rows.sum() < 3:
            continue
        col = np.full(ny, np.nan)
        col[good_rows] = np.nanmedian(blk[good_rows], axis=1)
        g = np.isfinite(col)
        vs = median_filter(col[g], size=ysmooth, mode="nearest")
        vs = uniform_filter1d(vs, size=ysmooth, mode="nearest")
        B[:, b] = np.interp(yy, yy[g], vs)
    ok = np.isfinite(B[0])
    if not ok.any():
        return np.zeros_like(img)
    xc = np.array([(b * xbin + min(nx, (b + 1) * xbin) - 1) / 2.0 for b in range(nb)])
    out = np.empty((ny, nx))
    xx = np.arange(nx)
    for y in range(ny):
        out[y] = np.interp(xx, xc[ok], B[y, ok])
    return out


def horne_extract(
    data: np.ndarray,
    profile: np.ndarray,
    background: np.ndarray | None = None,
    read_var: float = 7.3**2,
    npass: int = 3,
    clip: float = 5.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Optimal extraction across axis 0 of ``(nrow, ncol)`` cut-outs.

    ``profile`` need not be normalised: it is normalised per column over
    all its positive pixels, before any are masked, so a NaN or rejected
    pixel costs information (a larger variance), never flux. NaN data
    pixels are ignored. The variance model is ``max(f P, 0) + max(B, 0) +
    read_var``. Each pass rejects the worst pixel per column if it deviates
    by more than ``clip`` sigma; the flux and variance returned are solved
    on exactly the pixels in the returned mask.
    Returns flux, variance (inf where nothing was usable) and the boolean
    mask of pixels used.
    """
    D = np.asarray(data, float)
    P = np.clip(np.nan_to_num(np.asarray(profile, float)), 0, None)
    B = np.zeros_like(D) if background is None else np.asarray(background, float)
    s = P.sum(0)
    Pn = np.where(s > 0, P / np.where(s > 0, s, 1.0), 0.0)
    Dm = np.nan_to_num(D - B)
    use = (Pn > 0) & np.isfinite(D - B)
    cols = np.arange(D.shape[1])

    def solve(f):
        V = np.maximum(f[None, :] * Pn, 0) + np.maximum(B, 0) + read_var
        den = (use * Pn**2 / V).sum(0)
        num = (use * Pn * Dm / V).sum(0)
        f = np.where(den > 0, num / np.where(den > 0, den, 1.0), 0.0)
        return f, den, V

    # start: the profile-weighted sum over usable pixels, scaled for the
    # profile fraction they cover
    cover = (use * Pn).sum(0)
    f = np.where(cover > 0, (Dm * use).sum(0) / np.where(cover > 0, cover, 1.0), 0.0)
    for _ in range(max(1, npass)):
        f, den, V = solve(f)
        r = np.where(use, (Dm - f[None, :] * Pn) / np.sqrt(V), -np.inf)
        j = np.argmax(r, axis=0)
        bad = r[j, cols] > clip
        if not bad.any():
            break
        use[j[bad], cols[bad]] = False
    # re-solve on the final mask (twice: the variance depends on f)
    f, den, V = solve(f)
    f, den, V = solve(f)
    var = np.where(den > 0, 1.0 / np.where(den > 0, den, 1.0), np.inf)
    return f, var, use


def leakage_coefficient(
    unlit: np.ndarray, thar: np.ndarray, unlit_var: np.ndarray, width: int = 51
) -> tuple[float, float]:
    """Cross-talk k with unlit ~= k * ThAr on small scales.

    Both spectra (any shape; flattened) are high-passed by a running median
    of ``width`` pixels along the last axis; weighted least squares with
    weights ``1/unlit_var``. Returns (k, error), the error scaled by
    sqrt(reduced chi^2) when that exceeds 1.
    """

    def hp(x):
        x = np.atleast_2d(np.asarray(x, float))
        return x - median_filter(np.nan_to_num(x), size=(1, width), mode="nearest")

    X, Y = hp(thar).ravel(), hp(unlit).ravel()
    V = np.atleast_2d(np.asarray(unlit_var, float)).ravel()
    g = np.isfinite(X) & np.isfinite(Y) & np.isfinite(V) & (V > 0)
    if g.sum() < 3:
        return float("nan"), float("nan")
    w = 1.0 / V[g]
    sxx = np.sum(w * X[g] ** 2)
    if sxx <= 0:
        return float("nan"), float("nan")
    k = np.sum(w * X[g] * Y[g]) / sxx
    chi = np.sum(w * (Y[g] - k * X[g]) ** 2) / max(g.sum() - 1, 1)
    return float(k), float(np.sqrt(max(chi, 1.0) / sxx))
