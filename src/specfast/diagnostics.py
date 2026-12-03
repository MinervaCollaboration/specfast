"""Attribution diagnostics for night-to-night RV residuals built from many velocity blocks.

These work on per-block velocities (one per exposure, order and segment), as produced by the
template solver, and on visit residuals (one per star-night). They answer "where on the detector
does the residual live?" without assuming a cause:

* :func:`split_half` -- covariance of the residuals measured from two disjoint halves of the
  blocks. The covariance is the variance of the part common to both halves; the half-difference
  is the part that differs.
* :func:`block_response` -- regression coefficient of each block's velocity on the exposure's
  residual: 1 where a block moves with the RV, > 1 where it over-responds.
* :func:`pattern_velocity` -- per exposure, separate an achromatic velocity ``v`` from a
  component with a fixed block shape ``beta``: ``y_b = v + a (beta_b - 1)``.
"""

from __future__ import annotations

import numpy as np


def split_half(a: np.ndarray, b: np.ndarray) -> dict[str, float]:
    """Common and differing parts of two zero-mean residual series measured from disjoint data.

    ``a`` and ``b`` are residuals of the same visits from two halves of the blocks. Independent
    noise in the halves does not bias ``cov``, so ``sigma_common = sign(cov) sqrt(|cov|)`` is the
    rms of the part the halves share; ``rms_halfdiff`` is the rms of ``(a - b) / 2``.
    """
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    ok = np.isfinite(a) & np.isfinite(b)
    if ok.sum() < 3:
        raise ValueError("need at least 3 finite pairs")
    a, b = a[ok], b[ok]
    cov = float(np.mean(a * b))
    ra, rb = float(np.sqrt(np.mean(a**2))), float(np.sqrt(np.mean(b**2)))
    return {
        "n": int(ok.sum()),
        "rms_a": ra,
        "rms_b": rb,
        "cov": cov,
        "sigma_common": float(np.sign(cov) * np.sqrt(abs(cov))),
        "corr": cov / (ra * rb) if ra > 0 and rb > 0 else float("nan"),
        "rms_halfdiff": float(np.sqrt(np.mean(((a - b) / 2) ** 2))),
        "slope_a_on_b": float(np.sum(a * b) / np.sum(b * b)) if np.sum(b * b) > 0 else float("nan"),
    }


def block_response(block: np.ndarray, y: np.ndarray, r: np.ndarray, sigma: np.ndarray) -> dict:
    """Weighted slope (through zero) of block velocities ``y`` on exposure residuals ``r``.

    ``block`` labels each row (exposure x block); ``y`` should be centred per (star, block) and
    ``r`` is the residual of the row's exposure. Weights ``1/sigma^2``. Returns {label: beta}.
    """
    block = np.asarray(block)
    y, r, w = (np.asarray(x, float) for x in (y, r, 1.0 / np.asarray(sigma, float) ** 2))
    ok = np.isfinite(y) & np.isfinite(r) & np.isfinite(w)
    out = {}
    for k in np.unique(block[ok]):
        m = ok & (block == k)
        den = np.sum(w[m] * r[m] ** 2)
        out[k] = float(np.sum(w[m] * y[m] * r[m]) / den) if den > 0 else float("nan")
    return out


def pattern_velocity(
    y: np.ndarray, sigma: np.ndarray, beta: np.ndarray, clip: float = 4.0, passes: int = 3
) -> tuple[float, float]:
    """Fit ``y_b = v + a (beta_b - 1)`` for one exposure (weights ``1/sigma^2``, sigma clipping).

    ``v`` is the part of the exposure velocity that is the same in every block; ``a`` the
    amplitude of the fixed-shape component. If ``beta`` is constant the fit is degenerate and a
    ValueError is raised.
    """
    y, s, bb = (np.asarray(x, float) for x in (y, sigma, beta))
    ok = np.isfinite(y) & np.isfinite(s) & (s > 0) & np.isfinite(bb)
    if np.ptp(bb[ok]) == 0:
        raise ValueError("beta is constant: v and a are degenerate")
    A = np.c_[np.ones(ok.sum()), bb[ok] - 1.0]
    yy, ss = y[ok], s[ok]
    keep = np.ones(ok.sum(), bool)
    c = np.zeros(2)
    for _ in range(passes):
        w = 1.0 / ss[keep] ** 2
        c = np.linalg.solve((A[keep] * w[:, None]).T @ A[keep], (A[keep] * w[:, None]).T @ yy[keep])
        z = (yy - A @ c) / ss
        mad = 1.4826 * np.median(np.abs(z[keep]))
        keep = np.abs(z) < clip * max(mad, 1.0)
    return float(c[0]), float(c[1])
