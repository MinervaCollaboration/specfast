"""Binary-mask cross-correlation (CCF) velocities.

A classic weighted-mask CCF (Baranne et al. 1996; Pepe et al. 2002), kept
apart from the forward-model engine on purpose. Its roles are a baseline
to compare against, a per-night disagreement flag, and a fallback for
non-iodine instruments when the engine cannot learn a template. It never
feeds the engine.

Method, per echelle order:

- **Mask.** Rest vacuum wavelengths of stellar lines, each weighted by its
  depth. The default mask is the clean lines of
  ``data/neid_solar_line_atlas.csv``. Its wavelengths are line positions
  in the observed solar spectrum, so the CCF's absolute zero point is the
  Sun's, convective blueshift included. Only velocity differences are
  meaningful.
- **CCF.** At each trial redshift velocity ``v`` every mask line becomes a
  box ``hole_kms`` wide (default: the order's median pixel width) centred
  on ``lambda_l (1 + v / c)``. The CCF is the depth-weighted sum of the
  flux in the boxes, with partial pixels counted by their overlap fraction
  (flux taken as uniform across a pixel in ln lambda). Its variance is
  propagated from the pixel variances. A line is used only if its box
  stays on good pixels of the order over the whole velocity grid, so the
  CCF has the same lines at every ``v``. For a time series, pass the same
  ``line_range_kms`` (covering every frame's grid: the star's velocity
  plus the barycentric range) for all frames. The line set then does not
  change with the barycentric velocity. If it did, the zero point would
  jump by about 1 m/s as lines cross the order edges.
- **Peak.** A Gaussian with a linear baseline, fitted by weighted least
  squares. The baseline absorbs the blaze. The error on the centre is
  propagated linearly from the pixel variances through the CCF (a sparse
  matrix of mask weights times overlap fractions) and the fit's gain.
  Neighbouring CCF points share pixels, so the fit's own covariance would
  understate it. Tests check this error against the scatter under photon
  noise.
- **Combination, one frame** (:func:`measure`). An inverse-variance
  weighted mean of the per-order velocities (the per-order weights).
  Orders whose fit fails a gate are dropped and flagged. The reduced
  chi-square of the orders about the mean is reported, not folded into
  the error.
- **Combination, a time series** (:func:`combine_series`, for any use
  that compares frames). Orders sit at fixed zero points about 100 m/s
  apart (mask wavelengths against this star and spectrograph). Any order
  that is present in some frames and missing or clipped in others moves
  those frames' means by several m/s. So the series combination fits
  per-order zero points over the series, then takes inverse-variance
  means of the corrected order velocities. It uses one order set
  (orders usable in at least ``min_fraction`` of the frames), and clips
  only on residuals after the zero points. The NEID tau Ceti check found
  this (DESIGN, "Mask CCF"). A per-frame clip on raw velocities dropped
  two offset orders in some frames and not others: 8.6 m/s rms against
  the DRP, against 1.3 m/s with a fixed order set.

The velocity is **topocentric**: a redshift velocity ``c z_meas`` against
the mask, in the frame of the wavelengths given. :func:`barycentric_z`
gives the barycentric correction ``z_B`` (barycorrpy's convention, see
:mod:`specfast.conventions`) from its own implementation. It shares no
code with the engine's ``provisional_z_bary``, which uses astropy's
``radial_velocity_correction``. Both draw on astropy's ephemeris and Earth
rotation, so the independence is in the formula and the code, not the
inputs.

Gas-cell instruments: lines inside ``Instrument.gas_cell_band_nm`` are
dropped (:func:`excluded_bands_nm`). On KiwiSpec and HIRES that removes
nearly every order. The fallback role is for non-iodine instruments only.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from specfast.conventions import C_KMS, C_MPS, barycentric_velocity

__all__ = [
    "CCFResult",
    "LineMask",
    "OrderCCF",
    "SeriesResult",
    "barycentric_z",
    "ccf_order",
    "combine_series",
    "excluded_bands_nm",
    "fit_peak",
    "load_mask",
    "measure",
    "topocentric_guess_kms",
]

#: The NEID solar line atlas in a source checkout (not packaged).
DEFAULT_MASK = Path(__file__).resolve().parents[3] / "data" / "neid_solar_line_atlas.csv"


# ---------------------------------------------------------------- the mask
@dataclass(frozen=True)
class LineMask:
    """Mask lines: rest vacuum wavelengths [A], sorted, and their weights."""

    wave_A: np.ndarray
    weight: np.ndarray
    source: str = ""

    def __post_init__(self) -> None:
        w = np.asarray(self.wave_A, dtype=float)
        if w.ndim != 1 or w.shape != np.shape(self.weight):
            raise ValueError("mask wave_A and weight must be 1-D and the same length")
        if w.size and np.any(np.diff(w) <= 0):
            raise ValueError("mask wavelengths must be strictly increasing")

    def without(self, bands_nm) -> LineMask:
        """The mask without lines inside any [min, max] band (nm)."""
        keep = np.ones(self.wave_A.size, dtype=bool)
        for lo, hi in bands_nm:
            keep &= ~((self.wave_A >= 10.0 * lo) & (self.wave_A <= 10.0 * hi))
        return LineMask(self.wave_A[keep], self.weight[keep], self.source)


def load_mask(
    path: str | Path | None = None,
    *,
    clean_only: bool = True,
    min_depth: float = 0.0,
    merge_kms: float = 0.5,
) -> LineMask:
    """Depth-weighted mask from a line atlas CSV (default: the NEID solar atlas).

    The atlas lists a line once per NEID order it falls in, so a line in
    the overlap of two orders appears twice. Lines closer than ``merge_kms``
    are merged into one, with the mean wavelength and mean depth.
    ``clean_only`` keeps the atlas's ``clean`` lines (unblended enough, and
    free of tellurics on every solar frame).
    """
    p = Path(path) if path is not None else DEFAULT_MASK
    d = np.genfromtxt(p, delimiter=",", names=True)
    keep = np.isfinite(d["wave_vac_A"]) & np.isfinite(d["depth"]) & (d["depth"] >= min_depth)
    if clean_only:
        keep &= d["clean"] == 1
    w, dep = d["wave_vac_A"][keep], d["depth"][keep]
    o = np.argsort(w)
    w, dep = w[o], dep[o]
    if w.size == 0:
        return LineMask(w, dep, str(p.name))
    # group neighbours closer than merge_kms (in velocity)
    new = np.concatenate([[True], np.diff(np.log(w)) * C_KMS > merge_kms])
    gid = np.cumsum(new) - 1
    n = np.bincount(gid)
    wm = np.bincount(gid, weights=w) / n
    dm = np.bincount(gid, weights=dep) / n
    return LineMask(wm, dm, str(p.name))


def excluded_bands_nm(instrument) -> tuple[tuple[float, float], ...]:
    """Wavelength bands [nm] the CCF must not use on ``instrument``: the
    gas cell's absorption band, if the instrument has a cell."""
    if getattr(instrument, "gas_cell", None) == "iodine":
        band = getattr(instrument, "gas_cell_band_nm", None)
        if band is None:
            raise ValueError(
                f"{instrument.name}: iodine cell without gas_cell_band_nm; "
                "the CCF cannot tell which lines the cell contaminates"
            )
        return ((float(band[0]), float(band[1])),)
    return ()


# ----------------------------------------------------------------- the CCF
def _edges(lnw: np.ndarray) -> np.ndarray:
    """Pixel edges in ln lambda from pixel centres (midpoints, ends mirrored)."""
    mid = 0.5 * (lnw[1:] + lnw[:-1])
    return np.concatenate([[2 * lnw[0] - mid[0]], mid, [2 * lnw[-1] - mid[-1]]])


def _design(edges, a, b, wt):
    """Sparse matrix taking pixel fluxes to the CCF: row ``i`` sums, over
    lines ``l``, ``wt[l]`` times each pixel's overlap fraction with the box
    [a[i, l], b[i, l]] (ln lambda, all inside the order)."""
    from scipy.sparse import csr_matrix

    width = np.diff(edges)
    n = width.size
    ka = np.clip(np.searchsorted(edges, a, side="right") - 1, 0, n - 1)
    kb = np.clip(np.searchsorted(edges, b, side="right") - 1, 0, n - 1)
    rows, cols, vals = [], [], []
    ri = np.broadcast_to(np.arange(a.shape[0])[:, None], a.shape)
    w = np.broadcast_to(wt[None, :], a.shape)
    for j in range(int((kb - ka).max()) + 1):
        k = np.minimum(ka + j, n - 1)
        frac = (np.minimum(b, edges[k + 1]) - np.maximum(a, edges[k])) / width[k]
        use = (ka + j <= kb) & (frac > 0)
        rows.append(ri[use])
        cols.append(k[use])
        vals.append(w[use] * frac[use])
    return csr_matrix(
        (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
        shape=(a.shape[0], n),
    )


@dataclass
class OrderCCF:
    """One order's CCF and its fitted peak."""

    order: int
    v_grid_kms: np.ndarray
    ccf: np.ndarray
    ccf_var: np.ndarray
    n_lines: int
    pixel_kms: float
    #: Pixel fluxes -> CCF (sparse), and the pixel variances used.
    design: object = field(default=None, repr=False)
    pixel_var: np.ndarray | None = field(default=None, repr=False)
    v_mps: float = np.nan
    sigma_mps: float = np.nan
    fwhm_kms: float = np.nan
    contrast: float = np.nan
    #: Empty if the order is usable, else why not.
    flag: str = ""


def ccf_order(
    wave_A,
    flux,
    var,
    mask: LineMask,
    v_grid_kms,
    *,
    good=None,
    hole_kms: float | None = None,
    line_range_kms: tuple[float, float] | None = None,
    order: int = -1,
) -> OrderCCF:
    """The mask CCF of one order on ``v_grid_kms`` (redshift velocities).

    ``wave_A`` are the vacuum wavelengths of the pixel centres in the
    observed frame (monotonic; either direction). ``good`` marks usable
    pixels (default: finite flux and positive finite variance). Lines
    are kept if their box stays on good pixels over the grid and over
    ``line_range_kms`` (km/s), if given.
    """
    wave = np.asarray(wave_A, dtype=float)
    f = np.asarray(flux, dtype=float)
    v = np.asarray(var, dtype=float)
    vg = np.asarray(v_grid_kms, dtype=float)
    if wave[-1] < wave[0]:
        wave, f, v = wave[::-1], f[::-1], v[::-1]
        good = None if good is None else np.asarray(good)[::-1]
    ok = np.isfinite(f) & np.isfinite(v) & (v > 0) & (wave > 0)
    if good is not None:
        ok &= np.asarray(good, dtype=bool)
    out = OrderCCF(order, vg, np.full(vg.size, np.nan), np.full(vg.size, np.nan), 0, np.nan)
    if ok.sum() < 10:
        out.flag = "too few good pixels"
        return out
    lnw = np.log(wave)
    edges = _edges(lnw)
    pix = np.median(np.diff(edges)) * C_KMS
    out.pixel_kms = float(pix)
    hole = (hole_kms if hole_kms is not None else pix) / C_KMS
    lnl = np.log(mask.wave_A)
    ln1z = np.log1p(vg / C_KMS)
    span = np.log1p(np.concatenate([vg, line_range_kms or ()]) / C_KMS)
    lo = lnl + span.min() - 0.5 * hole
    hi = lnl + span.max() + 0.5 * hole
    # lines whose box stays on the order and on good pixels over the grid
    on = (lo > edges[0]) & (hi < edges[-1])
    bad = np.concatenate([[0], np.cumsum(~ok)])
    i0 = np.clip(np.searchsorted(edges, lo, side="right") - 1, 0, f.size - 1)
    i1 = np.clip(np.searchsorted(edges, hi, side="right") - 1, 0, f.size - 1)
    on &= (bad[i1 + 1] - bad[i0]) == 0
    if not on.any():
        out.flag = "no mask lines"
        return out
    lnl, wt = lnl[on], mask.weight[on]
    f = np.where(ok, f, 0.0)
    v = np.where(ok, v, 0.0)
    c = lnl[None, :] + ln1z[:, None]
    a = _design(edges, c - 0.5 * hole, c + 0.5 * hole, wt)
    out.ccf = a @ f
    out.ccf_var = a.multiply(a) @ v
    out.design, out.pixel_var = a, v
    out.n_lines = int(on.sum())
    return out


# ---------------------------------------------------------------- the peak
def fit_peak(v_kms, ccf, ccf_var):
    """Gaussian with a linear baseline fitted to a CCF.

    Returns ``(centre_kms, gain, fwhm_kms, contrast, flag)``. ``gain`` is
    d(centre)/d(ccf) at the solution [km/s per CCF unit], for propagating
    correlated CCF errors; the least-squares error alone treats the CCF
    points as independent.
    """
    from scipy.optimize import least_squares

    x = np.asarray(v_kms, dtype=float)
    y = np.asarray(ccf, dtype=float)
    s = np.sqrt(np.asarray(ccf_var, dtype=float))
    if not (np.all(np.isfinite(y)) and np.all(s > 0)):
        return np.nan, np.nan, np.nan, np.nan, "non-finite CCF"
    xm = 0.5 * (x[0] + x[-1])
    n = max(2, x.size // 10)
    xe = np.concatenate([x[:n], x[-n:]])
    ye = np.concatenate([y[:n], y[-n:]])
    b1, b0 = np.polyfit(xe - xm, ye, 1)
    base = b0 + b1 * (x - xm)
    dip = base - y
    k = int(np.argmax(dip))
    amp = dip[k]
    if not amp > 0:
        return np.nan, np.nan, np.nan, np.nan, "no dip"
    half = dip > 0.5 * amp
    width = max(np.ptp(x[half]) if half.sum() > 1 else 3 * np.median(np.diff(x)), 1e-3)
    p0 = [x[k], width / 2.3548, amp, b0, b1]

    def resid(p):
        mu, sig, a, c0, c1 = p
        return (c0 + c1 * (x - xm) - a * np.exp(-0.5 * ((x - mu) / sig) ** 2) - y) / s

    try:
        r = least_squares(resid, p0, x_scale="jac", method="lm")
    except (ValueError, np.linalg.LinAlgError):
        return np.nan, np.nan, np.nan, np.nan, "fit failed"
    mu, sig, a, c0, _ = r.x
    sig = abs(sig)
    try:
        cov = np.linalg.inv(r.jac.T @ r.jac)
    except np.linalg.LinAlgError:
        return np.nan, None, np.nan, np.nan, "singular fit"
    gain = -(cov @ r.jac.T)[0] / s
    if not r.success or not np.all(np.isfinite(gain)):
        return np.nan, np.nan, np.nan, np.nan, "fit failed"
    if a <= 0 or c0 <= 0:
        return np.nan, np.nan, np.nan, np.nan, "no dip"
    if not (x[0] + 2 * sig < mu < x[-1] - 2 * sig):
        return np.nan, np.nan, np.nan, np.nan, "peak off the grid"
    return float(mu), gain, float(2.3548200450309493 * sig), float(a / c0), ""


# ---------------------------------------------------------------- one frame
@dataclass
class CCFResult:
    """Topocentric mask-CCF velocity of one spectrum."""

    #: Redshift velocity c z_meas against the mask [m/s]; NaN if no order.
    v_mps: float
    #: Formal error [m/s] of the inverse-variance mean.
    sigma_mps: float
    #: Reduced chi-square of the used orders about the mean (NaN if < 2).
    chi2_red: float
    n_orders: int
    orders: list[OrderCCF] = field(default_factory=list)

    def barycentric_mps(self, z_bary: float) -> float:
        """Barycentric redshift velocity c[(1 + z_meas)(1 + z_B) - 1] [m/s]."""
        return float(barycentric_velocity(self.v_mps / C_MPS, z_bary))


def measure(
    wave_A,
    flux,
    var,
    *,
    v_center_kms: float,
    mask: LineMask | None = None,
    orders=None,
    good=None,
    exclude_nm=(),
    half_width_kms: float = 20.0,
    step_kms: float = 0.25,
    hole_kms: float | None = None,
    line_range_kms: tuple[float, float] | None = None,
    min_lines: int = 10,
    clip: float | None = None,
) -> CCFResult:
    """Mask-CCF velocity of one spectrum: arrays of shape (n_orders, n_pix).

    ``v_center_kms`` is the expected topocentric redshift velocity, for
    example :func:`topocentric_guess_kms`. ``exclude_nm`` lists bands
    [nm] to leave out (:func:`excluded_bands_nm`). ``orders`` labels the
    rows (default 0..n-1). ``line_range_kms``: fix the line set over this
    range of topocentric velocities (km/s); use the same range for every
    frame of a time series (see the module notes). ``clip``: drop orders
    more than ``clip`` robust sigma from the median order velocity (off by
    default). Order zero points differ by ~100 m/s, so this clip is only
    for a lone frame: for a time series, combine with
    :func:`combine_series`.
    """
    wave = np.atleast_2d(np.asarray(wave_A, dtype=float))
    fl = np.atleast_2d(np.asarray(flux, dtype=float))
    va = np.atleast_2d(np.asarray(var, dtype=float))
    if not (wave.shape == fl.shape == va.shape):
        raise ValueError("wave, flux and var must have the same shape")
    gd = None if good is None else np.atleast_2d(np.asarray(good, dtype=bool))
    m = (mask if mask is not None else load_mask()).without(exclude_nm)
    labels = list(range(wave.shape[0])) if orders is None else [int(o) for o in orders]
    # grid on whole multiples of the step, so frames share grid points
    v0 = step_kms * np.round(v_center_kms / step_kms)
    vg = v0 + step_kms * np.arange(
        -np.floor(half_width_kms / step_kms), np.floor(half_width_kms / step_kms) + 1
    )
    res = []
    for i, o in enumerate(labels):
        oc = ccf_order(
            wave[i],
            fl[i],
            va[i],
            m,
            vg,
            good=None if gd is None else gd[i],
            hole_kms=hole_kms,
            line_range_kms=line_range_kms,
            order=o,
        )
        if not oc.flag and oc.n_lines < min_lines:
            oc.flag = f"{oc.n_lines} lines < {min_lines}"
        if not oc.flag:
            mu, gain, fwhm, con, why = fit_peak(vg, oc.ccf, oc.ccf_var)
            oc.flag = why
            if not why:
                g = oc.design.T @ gain
                oc.v_mps = mu * 1e3
                oc.sigma_mps = float(np.sqrt(np.sum(g**2 * oc.pixel_var))) * 1e3
                oc.fwhm_kms, oc.contrast = fwhm, con
        res.append(oc)
    use = [o for o in res if not o.flag]
    if use and clip:
        vv = np.array([o.v_mps for o in use])
        ss = np.array([o.sigma_mps for o in use])
        med = np.median(vv)
        mad = 1.4826 * np.median(np.abs(vv - med)) if vv.size > 2 else 0.0
        far = np.abs(vv - med) > clip * np.maximum(ss, mad)
        for o, f in zip(use, far, strict=True):
            if f:
                o.flag = f"clipped ({clip:g} sigma)"
        use = [o for o in use if not o.flag]
    if not use:
        return CCFResult(np.nan, np.nan, np.nan, 0, res)
    vv = np.array([o.v_mps for o in use])
    w = 1.0 / np.array([o.sigma_mps for o in use]) ** 2
    mean = float(np.sum(w * vv) / np.sum(w))
    chi2 = float(np.sum(w * (vv - mean) ** 2) / (vv.size - 1)) if vv.size > 1 else np.nan
    return CCFResult(mean, float(np.sum(w) ** -0.5), chi2, len(use), res)


@dataclass
class SeriesResult:
    """Mask-CCF velocities of a time series with per-order zero points."""

    #: Per frame: topocentric redshift velocity [m/s] (NaN if no order).
    v_mps: np.ndarray
    sigma_mps: np.ndarray
    #: Per frame: reduced chi-square of the order residuals (NaN if < 2).
    chi2_red: np.ndarray
    n_orders: np.ndarray
    #: Orders of the fixed order set, and their zero points [m/s] (the
    #: weighted mean zero point is 0, so ``v_mps`` keeps the mask's scale).
    orders: np.ndarray
    zero_points_mps: np.ndarray
    #: (frame, order) entries removed by the residual clip.
    clipped: np.ndarray


def combine_series(
    results, *, min_fraction: float = 0.5, clip: float | None = 5.0, n_iter: int = 20
) -> SeriesResult:
    """Combine the per-order velocities of many frames (:class:`CCFResult`
    from :func:`measure`, all with the same mask and ``line_range_kms``).

    The order set is fixed for the series: orders with a usable fit in at
    least ``min_fraction`` of the frames. Each order gets a zero point
    (alternating least squares: frame means of the zero-point-corrected
    orders, then each order's weighted mean residual; gauge: weighted mean
    zero point 0). Then one clip of entries whose residual exceeds ``clip``
    times the larger of their error and the order's robust residual
    scatter, and a refit. Frame errors are formal: the zero points'
    own uncertainty is shared by all frames and is ignored.
    """
    labels = sorted({o.order for r in results for o in r.orders})
    col = {o: j for j, o in enumerate(labels)}
    nf, no = len(results), len(labels)
    v = np.full((nf, no), np.nan)
    s = np.full((nf, no), np.nan)
    for i, r in enumerate(results):
        for o in r.orders:
            # a usable fit; a per-frame clip from measure() is ignored here
            if (not o.flag or o.flag.startswith("clipped")) and np.isfinite(o.v_mps):
                if np.isfinite(o.sigma_mps) and o.sigma_mps > 0:
                    v[i, col[o.order]], s[i, col[o.order]] = o.v_mps, o.sigma_mps
    keep = np.isfinite(v).sum(0) >= max(1, min_fraction * nf)
    v, s, labels = v[:, keep], s[:, keep], np.asarray(labels)[keep]
    clipped = np.zeros(v.shape, dtype=bool)

    def solve(use):
        w = np.where(use, 1.0 / np.where(use, s, 1.0) ** 2, 0.0)
        vv = np.where(use, v, 0.0)
        zp = np.zeros(v.shape[1])
        frame = np.full(v.shape[0], np.nan)
        for _ in range(n_iter):
            sw = w.sum(1)
            frame = np.where(sw > 0, (w * (vv - zp)).sum(1) / np.where(sw > 0, sw, 1), np.nan)
            r = np.where(use, vv - zp - np.nan_to_num(frame)[:, None], 0.0)
            wo = w.sum(0)
            dz = np.where(wo > 0, (w * r).sum(0) / np.where(wo > 0, wo, 1), 0.0)
            zp = zp + dz
            zp -= np.sum(wo * zp) / max(np.sum(wo), 1e-300)
            if np.max(np.abs(dz)) < 1e-6:
                break
        sw = w.sum(1)
        frame = np.where(sw > 0, (w * (vv - zp)).sum(1) / np.where(sw > 0, sw, 1), np.nan)
        return w, zp, frame

    use = np.isfinite(v)
    w, zp, frame = solve(use)
    if clip and v.size:
        r = np.where(use, v - zp - frame[:, None], np.nan)
        scat = 1.4826 * np.nanmedian(np.abs(r - np.nanmedian(r, 0)), 0)
        far = use & (np.abs(r) > clip * np.maximum(s, scat[None, :]))
        if far.any():
            clipped = far
            use = use & ~far
            w, zp, frame = solve(use)
    sw = w.sum(1)
    n = use.sum(1)
    r = np.where(use, v - zp - frame[:, None], 0.0)
    chi2 = np.where(n > 1, (w * r**2).sum(1) / np.maximum(n - 1, 1), np.nan)
    sig = np.where(sw > 0, 1.0 / np.sqrt(np.where(sw > 0, sw, 1)), np.nan)
    return SeriesResult(frame, sig, chi2, n, labels, zp, clipped)


# ------------------------------------------------- barycentric correction
_GM_SUN = 1.32712440041e20  # m^3 s^-2 (TDB-compatible, IAU 2015)
_GM_EARTH = 3.986004415e14  # m^3 s^-2
_AU_M = 149_597_870_700.0
_PC_AU = 648_000.0 / np.pi
_MAS = np.pi / 180.0 / 3.6e6
_JYEAR_D = 365.25


class _fields:
    """Attribute access to an object's or a mapping's fields."""

    def __init__(self, o):
        self._o = o

    def __getattr__(self, k):
        o = self.__dict__["_o"]
        if isinstance(o, dict):
            if k in o:
                return o[k]
            if k in _STAR_DEFAULTS:
                return _STAR_DEFAULTS[k]
            raise AttributeError(k)
        return getattr(o, k)


_STAR_DEFAULTS = dict(
    pmra_masyr=0.0, pmdec_masyr=0.0, parallax_mas=0.0, rv_kms=0.0, epoch_jyear=2000.0
)


def barycentric_z(time, star, site) -> np.ndarray:
    """Barycentric correction ``z_B`` (barycorrpy's convention:
    ``1 + z_true = (1 + z_meas)(1 + z_B)``) for a target at rest far away.

    ``time``: astropy ``Time`` (any scale), or MJD floats in UTC, at the
    flux-weighted mid-exposure. ``star``: ``ra_deg``, ``dec_deg``,
    ``pmra_masyr``, ``pmdec_masyr``, ``parallax_mas``, ``rv_kms`` and
    ``epoch_jyear`` (as :class:`specfast.doppler.runconfig.StarConfig`;
    an object or a dict, where missing motions default to 0 and the
    epoch to 2000.0). ``site``: ``latitude_deg``, ``longitude_deg``,
    ``height_m`` (an object or a dict).

    For an observer with barycentric velocity ``beta c`` at potential
    ``phi`` (Sun and Earth), seeing the star along unit vector ``n``:

        1 + z_B = (1 + beta . n) / sqrt(1 - beta^2 + 2 phi / c^2)

    The numerator is the first-order Doppler shift of the observer moving
    through the wave. The denominator is ``dtau / dt``, the observer's
    proper time against barycentric coordinate time (time dilation and
    gravitational blueshift). ``n`` points from the observer to the star's
    position at ``time`` (space motion, parallax). The observer's velocity
    is Earth's barycentric velocity plus the site's geocentric velocity,
    added Galilean (error < 0.05 m/s).
    """
    import astropy.units as u
    from astropy.coordinates import EarthLocation, get_body_barycentric, get_body_barycentric_posvel
    from astropy.time import Time

    star, site = _fields(star), _fields(site)

    t = time if isinstance(time, Time) else Time(np.atleast_1d(time), format="mjd", scale="utc")
    t = t if t.shape else t.reshape(1)
    loc = EarthLocation.from_geodetic(
        site.longitude_deg * u.deg, site.latitude_deg * u.deg, site.height_m * u.m
    )
    e_pos, e_vel = get_body_barycentric_posvel("earth", t)
    s_pos = get_body_barycentric("sun", t)
    g_pos, g_vel = loc.get_gcrs_posvel(t)
    r_obs = (e_pos.xyz + g_pos.xyz).to_value(u.m).T  # (n, 3), BCRS
    v_obs = (e_vel.xyz + g_vel.xyz).to_value(u.m / u.s).T
    r_sun = s_pos.xyz.to_value(u.m).T
    r_geo = g_pos.xyz.to_value(u.m).T

    # star: catalogue position moved linearly in space to the time
    a, d = np.radians(star.ra_deg), np.radians(star.dec_deg)
    u0 = np.array([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)])
    pa = np.array([-np.sin(a), np.cos(a), 0.0])  # east
    pd = np.array([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)])  # north
    dt_yr = (t.tdb.jd - Time(star.epoch_jyear, format="jyear", scale="tdb").jd) / _JYEAR_D
    mu = (star.pmra_masyr * pa + star.pmdec_masyr * pd) * _MAS  # rad / yr
    if star.parallax_mas > 0:
        dist = _PC_AU / (star.parallax_mas * 1e-3) * _AU_M  # m
        vr = star.rv_kms * 1e3 * 365.25 * 86400.0  # m / yr
        r_star = dist * (u0 + dt_yr[:, None] * mu) + dt_yr[:, None] * vr * u0
        los = r_star - r_obs
    else:
        los = u0 + dt_yr[:, None] * mu
    n = los / np.linalg.norm(los, axis=1, keepdims=True)

    beta = v_obs / C_MPS
    phi = -_GM_SUN / np.linalg.norm(r_obs - r_sun, axis=1) - _GM_EARTH / np.linalg.norm(
        r_geo, axis=1
    )
    dtau_dt = np.sqrt(1.0 - np.sum(beta**2, axis=1) + 2.0 * phi / C_MPS**2)
    return (1.0 + np.sum(beta * n, axis=1)) / dtau_dt - 1.0


def topocentric_guess_kms(rv_kms: float, z_bary) -> np.ndarray:
    """Expected topocentric redshift velocity [km/s] of a star with
    barycentric velocity ``rv_kms`` under correction ``z_bary``."""
    return C_KMS * ((1.0 + rv_kms / C_KMS) / (1.0 + np.asarray(z_bary)) - 1.0)
