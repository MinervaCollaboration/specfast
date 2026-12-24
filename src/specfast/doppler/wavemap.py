"""Static per-era wavelength map plus a per-frame drift
(``model.wavelength.base: era_map``; DESIGN.md, "Static era map").

Why: a pipeline that re-derives its wavelength solution every day injects
the day-to-day changes of that solution into the velocities. On NEID the
delivered per-day solutions carry local (segment-scale) changes that pass
into segment velocities at ~0.8 of their size; replacing them by one
static map per calibration era times a per-frame uniform drift removed
most of the 462-525 nm day-to-day and night-to-night excess (FINDINGS
2026-12-03, branches neidwave and neidtau2).

Model, per (era, channel, order), in ln lambda at detector column p::

    ln lambda_e(p) = M_era(p) + delta_e(p, o)
    delta_e(p, o) = sum_k d_{e,k} B_k(x(p), y(o))

- ``M_era``: the static era map;
- ``B_k``: products of Legendre polynomials ``P_i(x) P_j(y)`` with
  ``i + j <= drift_order``; ``x`` is the column scaled to [-1, 1], ``y`` the
  position of the order in the run's order list scaled to [-1, 1]. With
  ``drift_order`` 0 the drift is one number per (frame, channel), a
  velocity-like shift ``d_0 = v / c`` (to first order).

**Era map** (``source: science``): for each era and channel, a robust median
over the era's frames of the delivered ln lambda after removing each
frame's drift, iterated (drift against the current map, then the map
again). Gauge: the median over the era's frames of every drift coefficient
is zero, so the map carries the era's typical zero point.

**Drift estimator** (``drift_source: delivered``, the only one implemented):
the frame's delivered map minus the era map, fitted with the drift basis
(the median for ``drift_order`` 0, else least squares with iterative
clipping at ``clip_sigma`` robust sigma). This keeps the delivered map's
large-scale drift (which on NEID comes from the simultaneous reference) and
drops its local, day-to-day structure. Measuring the drift directly from the
simultaneous-reference spectrum is not implemented: the products the engine
reads carry no reference spectrum, and on short exposures that light is
too faint to measure local structure anyway (FINDINGS 2026-12-03).

**Nights per era** (``min_nights``): an era map built from the frames of
fewer distinct nights (local noon to noon at the site; UTC MJD days without
a site) than ``min_nights`` is effectively one night's solution, not a
static map; it is kept, with a WARNING. The era map changes velocities only
where the pipeline re-derived the wavelength solution per night; where the
delivered maps already are one master times a drift, the option (and the
era map) is a no-op.

**Calibration frames** (``source: calibration``): the era map fitted from
bright etalon/comb frames instead of the science frames' delivered maps.
:func:`fit_era_map_from_calibrations` is the interface; it has no
implementation yet. An era-map file built elsewhere in the format below
can be given as ``era_map.file`` meanwhile.

**File** (``wavelength_era_map.npz`` in the run's output; the cache, with
provenance; reusable as ``era_map.file``): ``format``, ``eras`` (str),
``channels`` (str), ``orders`` (int), ``drift_order``, ``lnlam`` (era,
channel, order, column; NaN where there is no wavelength), ``nframes``
(frames per era map), ``provenance`` (JSON: source, era definition, drift
estimator, every input frame with its era and a hash of its delivered
wavelengths, and ``n_nights``: the distinct nights per era map), and this
run's drifts: ``frame``, ``frame_era``, ``drift``
(frame, channel, term), ``drift_mps`` (the uniform term in m/s) and
``wiggle_mps`` (robust rms of the delivered map about era map + drift).
"""

from __future__ import annotations

import dataclasses
import datetime
import hashlib
import json
import warnings
from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from specfast.conventions import C_MPS

__all__ = [
    "CalibrationFrame",
    "EraMaps",
    "build_era_map",
    "drift_basis",
    "drift_terms",
    "fit_drift",
    "fit_era_map_from_calibrations",
    "frame_era",
    "identity_mismatch",
    "legacy_identity",
    "night_of",
    "prepare",
    "wavelength_identity",
]

FORMAT = 1


# ------------------------------------------------------------------ basis
def drift_terms(drift_order: int) -> list[tuple[int, int]]:
    """(pixel degree i, order degree j) of the drift terms, i + j <= order;
    the uniform term (0, 0) first."""
    return [(i, t - i) for t in range(drift_order + 1) for i in range(t, -1, -1)]


def _scaled(n: int) -> np.ndarray:
    return np.zeros(1) if n == 1 else np.linspace(-1.0, 1.0, n)


def drift_basis(npix: int, norder: int, drift_order: int, order_index=None) -> np.ndarray:
    """Drift basis ``B[o, p, k]`` (orders ``order_index`` of ``norder``, all
    columns)."""
    x = _scaled(npix)
    y = _scaled(norder)
    oi = np.arange(norder) if order_index is None else np.atleast_1d(order_index)
    leg = np.polynomial.legendre.legval
    out = np.empty((len(oi), npix, len(drift_terms(drift_order))))
    for k, (i, j) in enumerate(drift_terms(drift_order)):
        px = leg(x, np.eye(i + 1)[i])
        for r, o in enumerate(oi):
            out[r, :, k] = px * leg(y[o], np.eye(j + 1)[j])
    return out


def fit_drift(resid: np.ndarray, basis: np.ndarray, clip_sigma: float = 5.0) -> np.ndarray:
    """Drift coefficients of one (frame, channel) from ``resid`` (order,
    column) = delivered minus era map in ln lambda (NaN = no data): the
    median for a uniform drift, else least squares with iterative clipping.
    NaN coefficients when there is no data."""
    nt = basis.shape[-1]
    ok = np.isfinite(resid)
    if ok.sum() < nt:
        return np.full(nt, np.nan)
    r = resid[ok]
    if nt == 1:
        return np.array([float(np.median(r))])
    X = basis[ok]
    keep = np.ones(r.size, bool)
    c = np.zeros(nt)
    for _ in range(10):
        c, *_ = np.linalg.lstsq(X[keep], r[keep], rcond=None)
        e = r - X @ c
        s = 1.4826 * float(np.median(np.abs(e[keep])))
        if s == 0:
            break
        new = np.abs(e) < clip_sigma * s
        if np.array_equal(new, keep) or new.sum() < nt:
            break
        keep = new
    return c


def _nanmedian(a, axis=0):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanmedian(a, axis=axis)


def build_era_map(
    d: np.ndarray,
    drift_order: int = 0,
    iterations: int = 4,
    clip_sigma: float = 5.0,
    basis: np.ndarray | None = None,
):
    """Static map and per-frame drifts of one (era, channel).

    ``d`` (frame, order, column): delivered ln lambda (or ln lambda minus a
    common reference; NaN = no wavelength). Returns ``(M, C)``: the map
    (order, column) and the drift coefficients (frame, term), with the
    median over frames of every coefficient zero."""
    d = np.asarray(d)
    n = d.shape[0]
    B = drift_basis(d.shape[2], d.shape[1], drift_order) if basis is None else basis
    M = _nanmedian(d).astype(np.float64)
    C = np.zeros((n, B.shape[-1]))
    for it in range(iterations + 1):
        for e in range(n):
            C[e] = fit_drift(d[e] - M, B, clip_sigma)
        g = _nanmedian(C)
        g = np.where(np.isfinite(g), g, 0.0)
        C -= g
        M = M + B @ g
        if it == iterations:
            break
        flat = np.empty_like(d)
        for e in range(n):
            flat[e] = d[e] - (B @ np.nan_to_num(C[e])).astype(d.dtype)
        M = _nanmedian(flat).astype(np.float64)
    return M, C


# -------------------------------------------------------------------- eras
def night_of(mjd: float, site=None) -> int:
    """Night label of an observation: the MJD of the local (mean solar)
    noon that starts it at the site's longitude; the UTC MJD day without a
    site."""
    if site is None or site.longitude_deg is None:
        return int(np.floor(mjd))
    return int(np.floor(mjd + site.longitude_deg / 360.0 - 0.5))


def frame_era(header, date: datetime.date, ec) -> str | None:
    """Era label of a frame (``EraMapConfig``): ``KEY=value`` of the header
    keyword and/or the date interval of ``breaks``; ``all`` with neither.
    None when the keyword is missing."""
    parts = []
    if ec.keyword:
        v = header.get(ec.keyword)
        if v is None or not str(v).strip():
            return None
        parts.append(f"{ec.keyword}={str(v).strip()}")
    if ec.breaks:
        starts = [b for b in ec.breaks if b <= date]
        parts.append(f"from {starts[-1].isoformat()}" if starts else "before first break")
    return " | ".join(parts) or "all"


# ------------------------------------------------------------------- maps
@dataclass
class EraMaps:
    """Era maps and this run's per-frame drifts."""

    eras: tuple[str, ...]
    channels: tuple[str, ...]
    orders: tuple[int, ...]
    drift_order: int
    #: (era, channel, order, column) ln lambda; NaN = none.
    lnlam: np.ndarray
    nframes: np.ndarray
    provenance: dict = field(default_factory=dict)
    frames: tuple[str, ...] = ()
    frame_era: tuple[str, ...] = ()
    #: (frame, channel, term); NaN = no drift (no delivered map).
    drift: np.ndarray = field(default_factory=lambda: np.zeros((0, 0, 0)))
    wiggle_mps: np.ndarray = field(default_factory=lambda: np.zeros((0, 0)))

    def __post_init__(self):
        self._fidx = {f: i for i, f in enumerate(self.frames)}
        self._basis: dict = {}

    def static_sha256(self) -> str:
        """sha256 of the static era maps: what per-block wavelength
        coefficients perturb. Excludes this run's frame drifts and the
        provenance (timestamps), so a rebuilt but identical map matches."""
        h = hashlib.sha256()
        h.update(
            json.dumps(
                [list(self.eras), list(self.channels), [int(o) for o in self.orders],
                 int(self.drift_order), list(self.lnlam.shape)]
            ).encode()
        )  # fmt: skip
        h.update(np.ascontiguousarray(self.lnlam, dtype=np.float64).tobytes())
        return h.hexdigest()

    @property
    def npix(self) -> int:
        return int(self.lnlam.shape[-1])

    def basis(self, oi: int) -> np.ndarray:
        if oi not in self._basis:
            self._basis[oi] = drift_basis(self.npix, len(self.orders), self.drift_order, oi)[0]
        return self._basis[oi]

    def wavelength(self, frame: str, channel: str, order: int) -> np.ndarray | None:
        """lambda(p) [A] of one trace: era map times the frame's drift; None
        when the frame, era, channel or order has no map or no drift, or the
        map has a gap in the trace."""
        i = self._fidx.get(frame)
        if i is None or channel not in self.channels or order not in self.orders:
            return None
        ie = self.eras.index(self.frame_era[i]) if self.frame_era[i] in self.eras else None
        if ie is None:
            return None
        ci, oi = self.channels.index(channel), self.orders.index(order)
        c = self.drift[i, ci]
        if not np.all(np.isfinite(c)):
            return None
        ln = self.lnlam[ie, ci, oi] + self.basis(oi) @ c
        if not np.all(np.isfinite(ln)):
            return None
        return np.exp(ln)

    def save(self, path) -> Path:
        path = Path(path)
        tmp = path.with_name(path.name + ".tmp.npz")
        np.savez(
            tmp,
            format=np.array(FORMAT),
            eras=np.array(self.eras, dtype=str),
            channels=np.array(self.channels, dtype=str),
            orders=np.array(self.orders, dtype=int),
            drift_order=np.array(self.drift_order),
            lnlam=self.lnlam,
            nframes=np.asarray(self.nframes, int),
            provenance=np.array(json.dumps(self.provenance, sort_keys=True, default=str)),
            frame=np.array(self.frames, dtype=str),
            frame_era=np.array(self.frame_era, dtype=str),
            drift=self.drift,
            drift_mps=C_MPS * self.drift[..., 0] if self.drift.size else self.drift,
            wiggle_mps=self.wiggle_mps,
        )
        tmp.replace(path)
        return path

    @classmethod
    def load(cls, path) -> EraMaps:
        z = np.load(path, allow_pickle=False)
        if int(z["format"]) != FORMAT:
            raise ValueError(f"{path}: era-map format {int(z['format'])}, this code reads {FORMAT}")
        return cls(
            eras=tuple(str(x) for x in z["eras"]),
            channels=tuple(str(x) for x in z["channels"]),
            orders=tuple(int(x) for x in z["orders"]),
            drift_order=int(z["drift_order"]),
            lnlam=np.asarray(z["lnlam"], float),
            nframes=np.asarray(z["nframes"], int),
            provenance=json.loads(str(z["provenance"])),
            frames=tuple(str(x) for x in z["frame"]),
            frame_era=tuple(str(x) for x in z["frame_era"]),
            drift=np.asarray(z["drift"], float),
            wiggle_mps=np.asarray(z["wiggle_mps"], float),
        )


def _file_sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ------------------------------------------------------ calibration frames
@dataclass(frozen=True)
class CalibrationFrame:
    """A bright wavelength-calibration exposure (etalon, laser comb) for
    the era map."""

    path: str
    era: str
    date: datetime.date


def fit_era_map_from_calibrations(
    frames: Sequence[CalibrationFrame],
    instrument,
    channels: Sequence[str],
    orders: Sequence[int],
) -> np.ndarray:
    """The era map of one era fitted from its bright calibration frames:
    ln lambda (channel, order, column), NaN where it is not constrained.

    The point of this path: the simultaneous reference light in short
    science frames is too faint to measure local (segment-scale) structure
    of the wavelength solution (on NEID ~12-15 m/s per segment per night;
    FINDINGS 2026-12-03), while dedicated etalon/comb frames measure it to
    well below 1 m/s. An implementation fits line positions in every frame
    (with the line wavelengths from the comb equation or a self-calibrated
    etalon), removes each frame's drift with :func:`fit_drift`, and combines
    them as :func:`build_era_map` does.

    Not implemented: there is no reader for calibration frames yet. Until
    there is, build the era map elsewhere in the format of
    :class:`EraMaps` and give it as ``era_map.file``."""
    raise NotImplementedError(
        "era_map.source: calibration has no implementation yet (no calibration-frame "
        "line fitter); give a prebuilt map as model.wavelength.era_map.file"
    )


def _calibration_frames(ec, instrument) -> list[CalibrationFrame]:
    from astropy.io import fits

    from specfast.converters.kiwispec_proc import header_value

    out = []
    for line in Path(ec.calibration_frames).read_text().splitlines():
        p = line.strip()
        if not p or p.startswith("#"):
            continue
        h = fits.getheader(p)
        dobs = str(header_value(h, instrument.header.date_obs or ("DATE-OBS",), "")).strip()
        date = datetime.date.fromisoformat(dobs[:10])
        era = frame_era(h, date, ec)
        if era is not None:
            out.append(CalibrationFrame(path=p, era=era, date=date))
    return out


# --------------------------------------------------------------- engine
def _delivered(fr, instrument, channels, orders):
    """Header and delivered ln lambda (channel, order, column) of a frame,
    NaN where the product has no wavelength; None when it has none at all."""
    from astropy.io import fits

    from specfast.converters.kiwispec_proc import read_proc

    header = fits.getheader(fr.path)
    a = read_proc(fr.path, instrument, fr.diag).arms[0]
    if a.wavelength is None:
        return header, None
    w = a.wavelength[[a.channels.index(c) for c in channels]][
        :, [a.orders.index(o) for o in orders]
    ]
    with np.errstate(divide="ignore", invalid="ignore"):
        ln = np.where(w > 0, np.log(np.where(w > 0, w, 1.0)), np.nan)
    return header, ln


def _wiggle(resid, B, c) -> float:
    """Robust rms [m/s] of a delivered map about era map + drift."""
    if not np.all(np.isfinite(c)):
        return np.nan
    r = resid - B @ c
    r = r[np.isfinite(r)]
    if not r.size:
        return np.nan
    return C_MPS * 1.4826 * float(np.median(np.abs(r - np.median(r))))


def prepare(cfg, instrument, frames, orders, log: list, out) -> EraMaps:
    """Era maps and the drifts of the run's frames (``base: era_map``);
    writes ``wavelength_era_map.npz`` to ``out``. Frames that get no map
    (missing era keyword, no delivered wavelengths, too few frames in the
    era, era absent from a given map file) are logged and then fail their
    wavelength start (``no_wavelength_start``) in the engine."""
    ec = cfg.model.wavelength.era_map
    channels = tuple(cfg.model.channels or instrument.arms[0].channels)
    orders = tuple(int(o) for o in orders)
    fixed: EraMaps | None = None
    source = "science"
    if ec.file:
        fixed = EraMaps.load(ec.file)
        source = f"file {Path(ec.file).name} sha256 {_file_sha256(ec.file)}"
        miss = [c for c in channels if c not in fixed.channels]
        miss += [o for o in orders if o not in fixed.orders]
        if miss:
            raise ValueError(f"era_map.file: no map for channels/orders {miss}")
    elif ec.source == "calibration":
        cal = _calibration_frames(ec, instrument)
        eras = sorted({c.era for c in cal})
        maps = [
            fit_era_map_from_calibrations(
                [c for c in cal if c.era == e], instrument, channels, orders
            )
            for e in eras
        ]
        fixed = EraMaps(
            eras=tuple(eras),
            channels=channels,
            orders=orders,
            drift_order=ec.drift_order,
            lnlam=np.array(maps),
            nframes=np.array([sum(c.era == e for c in cal) for e in eras]),
        )
        source = "calibration"
    if fixed is not None:
        # restricted to the run's channels and orders (the drift basis is
        # scaled over the run's order list)
        ci = [fixed.channels.index(c) for c in channels]
        oi = [fixed.orders.index(o) for o in orders]
        fixed = dataclasses.replace(
            fixed,
            channels=channels,
            orders=orders,
            lnlam=fixed.lnlam[:, ci][:, :, oi],
            drift_order=ec.drift_order,
        )
    nch = len(channels)
    eras_of, refs, stacks, names, hashes, nights = {}, {}, {}, {}, {}, {}
    site = getattr(instrument, "site", None)
    fdrift = {}  # frame -> (coefficients (channel, term), wiggle (channel,))
    for fr in frames:
        try:
            header, ln = _delivered(fr, instrument, channels, orders)
        except Exception as exc:  # noqa: BLE001 (logged, never silent)
            log.append((fr.name, "", "", "era_map_read_error", repr(exc)))
            continue
        era = frame_era(header, fr.date, ec)
        if era is None:
            log.append((fr.name, "", "", "era_map_no_era_key", str(ec.keyword)))
            continue
        if ln is None:
            log.append((fr.name, "", "", "era_map_no_delivered_wavelength", ""))
            continue
        eras_of[fr.name] = era
        hashes[fr.name] = hashlib.sha256(np.ascontiguousarray(ln).tobytes()).hexdigest()[:16]
        if fixed is not None:
            if era not in fixed.eras:
                log.append((fr.name, "", "", "era_map_era_not_in_file", era))
                continue
            M = fixed.lnlam[fixed.eras.index(era)]
            B = drift_basis(ln.shape[-1], len(orders), ec.drift_order)
            C = np.array([fit_drift(ln[c] - M[c], B, ec.clip_sigma) for c in range(nch)])
            fdrift[fr.name] = (C, np.array([_wiggle(ln[c] - M[c], B, C[c]) for c in range(nch)]))
            continue
        # science frames: stack ln lambda minus a per-era reference in
        # float32 (exact to << 1 cm/s); a reference pixel is set by the
        # first frame that has it, and every earlier frame lacks it
        ref = refs.get(era)
        if ref is None:
            ref = refs[era] = ln.copy()
        else:
            fill = ~np.isfinite(ref) & np.isfinite(ln)
            ref[fill] = ln[fill]
        stacks.setdefault(era, []).append((ln - ref).astype(np.float32))
        names.setdefault(era, []).append(fr.name)
        nights.setdefault(era, set()).add(night_of(fr.mjd_mid, site))

    used, n_nights = {}, {}
    if fixed is None:
        eras, lnmaps, nfr = [], [], []
        for era in sorted(stacks):
            n = len(stacks[era])
            if n < ec.min_frames:
                for f in names[era]:
                    log.append((f, "", "", "era_map_too_few_frames", f"{era}: {n}"))
                continue
            d = np.stack(stacks[era])
            stacks[era] = None
            B = drift_basis(d.shape[-1], d.shape[2], ec.drift_order)
            emap = np.empty(refs[era].shape)
            C = np.empty((n, nch, B.shape[-1]))
            W = np.empty((n, nch))
            for c in range(nch):
                M, C[:, c] = build_era_map(d[:, c], ec.drift_order, ec.iterations, ec.clip_sigma, B)
                emap[c] = refs[era][c] + M
                W[:, c] = [_wiggle(d[e, c] - M, B, C[e, c]) for e in range(n)]
            for e, f in enumerate(names[era]):
                fdrift[f] = (C[e], W[e])
            eras.append(era)
            lnmaps.append(emap)
            nfr.append(n)
            used[era] = names[era]
            n_nights[era] = nn = len(nights[era])
            if nn < ec.min_nights:
                log.append(
                    (
                        "",
                        "",
                        "",
                        "era_map_few_nights",
                        f"WARNING era {era}: frames from {nn} night(s) < min_nights "
                        f"{ec.min_nights}: the map is effectively one night's solution, "
                        "not a static map",
                    )
                )
        npix = lnmaps[0].shape[-1] if lnmaps else 0
        maps = EraMaps(
            eras=tuple(eras),
            channels=channels,
            orders=orders,
            drift_order=ec.drift_order,
            lnlam=np.array(lnmaps) if lnmaps else np.zeros((0, nch, len(orders), npix)),
            nframes=np.array(nfr, int),
        )
    else:
        maps = fixed
    fnames = [f.name for f in frames if f.name in fdrift]
    maps.frames = tuple(fnames)
    maps.frame_era = tuple(eras_of[f] for f in fnames)
    nterm = len(drift_terms(ec.drift_order))
    maps.drift = np.array([fdrift[f][0] for f in fnames]).reshape(len(fnames), nch, nterm)
    maps.wiggle_mps = np.array([fdrift[f][1] for f in fnames]).reshape(len(fnames), nch)
    maps.__post_init__()
    maps.provenance = dict(
        format=FORMAT,
        built=datetime.datetime.now(datetime.UTC).isoformat(timespec="seconds"),
        source=source,
        era_definition=dataclasses.asdict(ec),
        drift_estimator="delivered map minus era map (robust fit of the drift basis)",
        map_frames={e: [[f, hashes[f]] for f in fs] for e, fs in used.items()},
        run_frames=[[f, eras_of[f], hashes[f]] for f in fnames],
        n_nights=n_nights if fixed is None else (fixed.provenance or {}).get("n_nights"),
        previous=fixed.provenance if fixed is not None else None,
    )
    maps.save(Path(out) / "wavelength_era_map.npz")
    return maps


# -------------------------------------------------- warm-start identity
#: Identity keys across which ``warm_start_wavelength: keep`` may reuse the
#: coefficients (their meaning is unchanged); any other mismatch (base,
#: distortion, which shifts the pixel coordinate they are evaluated at,
#: pipeline_table, static_table, era_map) resets them even under keep.
KEEP_SAFE_KEYS = frozenset({"degree"})


def wavelength_identity(cfg, era_maps: EraMaps | None = None) -> dict:
    """What the per-block wavelength coefficients of a saved state mean: the
    base curve they perturb and their number. A warm start across a change
    of any of these must not reuse them. With ``era_maps`` (the run's maps),
    the era map is identified by its content (:meth:`EraMaps.static_sha256`),
    not only its file name: every run writes ``wavelength_era_map.npz``."""
    w = cfg.model.wavelength
    ident = dict(base=w.base, degree=int(w.degree))
    if w.base != "era_map":
        ident["distortion"] = bool(w.distortion)
        ident["static_table"] = bool(w.static_table)
    else:
        e = w.era_map
        ident["era_map"] = dict(
            keyword=e.keyword,
            breaks=[b.isoformat() for b in e.breaks],
            drift_order=int(e.drift_order),
            source=e.source,
            file=Path(e.file).name if e.file else None,
        )
        if era_maps is not None:
            ident["era_map"]["map_sha256"] = era_maps.static_sha256()
    if w.base == "pipeline":
        ident["pipeline_table"] = bool(w.pipeline_table)
    return ident


def legacy_identity(workers_state: dict) -> dict | None:
    """Identity of a state saved before identities were stored, inferred from
    its coefficients: a ``pipeline`` polynomial starts at the wavelength
    itself (thousands of Angstrom), an ``optics`` perturbation near zero."""
    for st in workers_state.values():
        for p in st.get("params", []):
            c = np.asarray(p.get("wavelength", {}).get("coeffs", []), float)
            if c.size:
                base = "pipeline" if abs(float(c[0])) > 100.0 else "optics"
                return dict(base=base, degree=int(c.size - 1))
    return None


def identity_mismatch(saved: dict | None, current: dict) -> list[str]:
    """Keys of ``saved`` that differ from ``current``; none when nothing was
    saved or inferred (a state without wavelength coefficients)."""
    if saved is None:
        return []
    se, ce = saved.get("era_map"), current.get("era_map")
    if isinstance(se, dict) and isinstance(ce, dict):
        if "map_sha256" in se and "map_sha256" in ce:
            # content decides; the file name does not (every run's is the same)
            se, ce = dict(se), dict(ce)
            se.pop("file", None)
            ce.pop("file", None)
        else:
            # a state saved before map hashes: compare as then (by name)
            se, ce = dict(se), dict(ce)
            se.pop("map_sha256", None)
            ce.pop("map_sha256", None)
        saved, current = {**saved, "era_map": se}, {**current, "era_map": ce}
    if saved.get("base") == "pipeline" and "pipeline_table" not in saved:
        # saved before the tabulated base existed: a fitted polynomial
        saved = {**saved, "pipeline_table": False}
    return sorted(k for k in saved if saved.get(k) != current.get(k))
