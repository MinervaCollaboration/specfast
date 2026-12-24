"""The Doppler engine for real extracted spectra (``specfast-doppler``).

One fit block per (exposure, channel, order), with the forward model
assembled from the run configuration (:mod:`specfast.doppler.runconfig`):

- wavelength: optics curve + D(p) + per-block polynomial
  (:class:`~specfast.doppler.library.OpticsWavelength`), or a polynomial
  started from the product's stored wavelengths, or a static per-era map
  built from the stored wavelengths times a per-frame drift, plus the
  per-block polynomial (:mod:`~specfast.doppler.wavemap`);
- LSF: the per-era Gauss-Hermite map varying along the order plus the
  per-(exposure, channel) illumination kernel under a hierarchical
  (channel, era) prior (:class:`~specfast.doppler.library.GaussHermiteLSF`),
  or a frozen Gaussian;
- iodine: atlas plus an optional learned observed-frame correction;
- tellurics: per-exposure water column times the cleaned atlas, or a mask;
- star: the tabulated template (``fixed``) or the template module in
  ``modify`` / ``infer`` mode with per-(template, order) zero points;
- detector frame: optional serial CTI and detector map.

Solver: alternating sweeps, each

1. every block fitted with its own parameters free (velocity, wavelength,
   iodine strength, continuum; :func:`~specfast.doppler.fastfit.
   fit_block_fast`), shared parameters held;
2. shared parameters (water per exposure; illumination kernel per exposure
   and channel) take one Gauss-Newton step on the Schur-reduced normal
   equations summed over their blocks (block parameters profiled out),
   with the hierarchical prior updated from the population;
3. block velocities combined into one per (exposure, channel) plus
   per-order offsets (template zero points), with an optional smooth
   per-order function of the barycentric velocity;
4. template (and learned observatory corrections) solved with the block
   velocities set to the combined ones (``modify`` / ``infer``); with a
   ``fixed`` template only the learned corrections, at each block's fit.

The combined (exposure, channel) errors are inflated by the Birge ratio of
their blocks' velocity scatter, and inconsistent channels
(:func:`channel_gate`) are kept out of the template step and the
convergence metric.

Work is split by order across worker processes that keep their blocks in
memory; the master exchanges only velocities, shared parameters and
reduced normal equations. Convergence is logged per sweep.

Outputs (``output`` directory): ``blocks.fits`` (one row per block: raw
redshift ``cz``, velocity and errors, segment velocities with covariance,
shape-term projection with covariance, nuisances, corrections),
``exposures.fits`` (per exposure and channel), ``templates.npz``,
``era_steps.tsv`` (star-differential era steps, :func:`specfast.combine.
era_steps`), with ``error_model`` set ``exposures_errmodel.fits`` and
``blocks_errmodel.fits`` (:mod:`specfast.errmodel`),
``groups.tsv`` (with ``iodine.correction_groups`` / ``star.template_groups``:
what each group learns from),
``separability.tsv`` (per order and learned template: can the barycentric
spread separate it from the observatory frame; a degenerate template is
also a WARNING in ``progress.log``), ``convergence.json``, ``log.tsv`` (every
skipped frame or trace and why),
``state.pkl`` (warm start), ``provenance.json``.
"""

from __future__ import annotations

import bisect
import dataclasses
import datetime
import hashlib
import json
import multiprocessing as mp
import pickle
import time
import traceback
import warnings
import zlib
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from specfast.config import TemplateConfig
from specfast.conventions import C_KMS, C_MPS, measured_redshift
from specfast.converters.kiwispec_proc import gas_cell_state, read_proc
from specfast.doppler import calib as CB
from specfast.doppler import wavemap as WM
from specfast.doppler.components import ExposureContext
from specfast.doppler.fastfit import fit_block_fast, project_block, schur_terms
from specfast.doppler.grid import LnGrid, convolve
from specfast.doppler.library import (
    DetectorMap,
    GaussHermiteLSF,
    GaussianLSF,
    GriddedTemplate,
    IodineCell,
    ObservedCorrection,
    OpticsWavelength,
    PolynomialContinuum,
    SerialCTI,
    StarBlend,
    StarTemplate,
    Telluric,
)
from specfast.doppler.model import ForwardModel
from specfast.doppler.runconfig import DopplerRunConfig, TargetConfig
from specfast.doppler.shapediag import DIAG_TERMS, project_shape, shape_table
from specfast.doppler.template import (
    Block,
    TemplateSolver,
    check_separability,
    combine_velocities,
    pooled_observatory_step,
    pooled_template_step,
    prior_on_grid,
    scatter_inflated,
    template_grid,
    velocity_scatter,
)
from specfast.instrument import Instrument, Site, load_instrument
from specfast.products import Mask
from specfast.provenance import Provenance, sha256_file

__all__ = [
    "ExposureVelocities",
    "FrameInfo",
    "block_table_from_fits",
    "exposure_velocities",
    "list_frames",
    "provisional_z_bary",
    "recompute_exposure_velocities",
    "run",
]

#: Normalization of the polynomial basis of the optics curves (KiwiSpec
#: optical-model tables: (p - 1023.5) / 1024); overridden by the file.
LOCAL_FREE = (("star", "v"), ("wavelength", "coeffs"), ("iodine", "k"), ("continuum", "coeffs"))


# ------------------------------------------------------------------ frames
@dataclass
class FrameInfo:
    name: str
    path: str
    diag: str | None
    date: datetime.date
    mjd_start: float
    exptime: float
    mjd_mid: float
    z_bary: float = 0.0
    airmass: tuple = (1.0, 1.0, 1.0, 1.0)
    #: Index of the frame's target (``targets_of(cfg)``).
    target: int = 0
    #: Observatory of the frame: from the header's geodetic keywords when
    #: the instrument names them, else the instrument-wide site.
    site: Site | None = None
    #: Channels whose header pointing is another target's (not fitted).
    skip_channels: tuple = ()
    #: The gas-cell state is assumed (``header.gas_cell_state_assumed``),
    #: not measured: the frame's iodine strength is checked (:func:`iodine_check`).
    gas_assumed: bool = False
    #: Where ``mjd_mid`` comes from: ``flux_weighted`` (the header's
    #: flux-weighted midpoint) or ``geometric`` (shutter open + exptime / 2).
    t_source: str = "geometric"


def frame_site(h, instrument: Instrument) -> Site | None:
    """The observatory of a frame with header ``h``: the header's geodetic
    position (``header.site_latitude`` / ``site_longitude`` /
    ``site_height``, all three needed) when present, else the
    instrument-wide ``site`` (None if neither gives a position)."""
    from specfast.converters.kiwispec_proc import header_value

    hk = instrument.header
    if hk.site_latitude and hk.site_longitude and hk.site_height:
        try:
            lat = float(header_value(h, hk.site_latitude))
            lon = float(header_value(h, hk.site_longitude))
            hgt = float(header_value(h, hk.site_height))
        except (TypeError, ValueError):
            lat = lon = hgt = np.nan
        if np.isfinite([lat, lon, hgt]).all():
            name = header_value(h, hk.site_name) if hk.site_name else None
            return Site(
                name=str(name).strip() if name is not None else f"{lat:.4f},{lon:.4f}",
                latitude_deg=lat,
                longitude_deg=lon,
                height_m=hgt,
            )
    s = instrument.site
    if s is None or s.latitude_deg is None or s.longitude_deg is None:
        return None
    return s


def site_longitude(site: Site | None) -> float:
    """East longitude [deg] for local-night numbering (0 if unknown)."""
    return float(site.longitude_deg or 0.0) if site is not None else 0.0


def targets_of(cfg: DopplerRunConfig) -> list[TargetConfig]:
    """The run's targets: ``cfg.targets``, or the single star of a one-star
    run built from ``star``, ``inputs`` and ``calibrations.template``."""
    if cfg.targets:
        return list(cfg.targets)
    return [
        TargetConfig(
            star=cfg.star,
            name_contains=cfg.inputs.name_contains,
            template=cfg.calibrations.template,
            mode=cfg.model.star.mode,
            frame_list=cfg.inputs.frame_list,
        )
    ]


def learned_correction(cfg: DopplerRunConfig) -> bool:
    """Whether the run learns (or applies) the iodine correction:
    ``model.iodine.learned_correction``, or by default whether any target's
    template is learned (every target ``fixed``: off)."""
    lc = cfg.model.iodine.learned_correction
    if lc is None:
        return any(t.mode != "fixed" for t in targets_of(cfg))
    return bool(lc)


#: Group label of every exposure when a term is not learned per group.
ALL = "all"


def grouped(cfg: DopplerRunConfig) -> bool:
    """Whether any learned term is learned per group of exposures."""
    m = cfg.model
    return m.iodine.correction_groups != "none" or m.star.template_groups != "none"


def exposure_group(cfg, ins, lsf_map, spec, date, mjd, channel) -> str:
    """Group label of an (exposure, channel) under a grouping ``spec``
    (``model.iodine.correction_groups`` / ``model.star.template_groups``):
    ``all`` (no grouping), the ``era_steps.tsv`` era label (``era``), the
    LSF map's era (``lsf_era``: ``lsf<index>``), or, for a list of start
    dates, ``start`` before the first and the group's start date after."""
    if isinstance(spec, tuple):
        i = bisect.bisect_right(list(spec), date)
        return "start" if i == 0 else spec[i - 1].isoformat()
    if spec == "none":
        return ALL
    if spec == "era":
        return era_label(ins, cfg, date, channel)
    if spec == "lsf_era":
        if lsf_map is None:
            raise ValueError("lsf_era groups need calibrations.lsf_map")
        return f"lsf{lsf_map.era(mjd)}"
    raise ValueError(f"unknown grouping {spec!r}")


def _frame_names(cfg: DopplerRunConfig, log: list, target: TargetConfig):
    inp = cfg.inputs
    contains = target.name_contains
    out: list = []
    near: list = []
    if inp.manifest is not None:
        m = inp.manifest
        seen = {}
        for line in Path(m.path).read_text().splitlines():
            f = line.split("\t")
            if len(f) <= max(m.name_column, m.status_column, m.path_column):
                continue
            name = f[m.name_column].strip()
            if contains and contains not in name:
                if _near_match(contains, name):
                    near.append(name)
                continue
            seen[name] = (f[m.status_column].strip(), f[m.path_column].strip())
        for name, (status, rel) in seen.items():
            if status != m.ok_status:
                log.append((name, "", "", "manifest_status", status))
                continue
            p = Path(m.root) / rel
            if not p.exists():
                log.append((name, "", "", "missing_file", str(rel)))
                continue
            out.append((name, str(p)))
    else:
        for p in sorted(Path(inp.directory).rglob("*" + inp.suffix)):
            name = p.name[: -len(inp.suffix)]
            if contains and contains not in name:
                if _near_match(contains, name):
                    near.append(name)
                continue
            out.append((name, str(p)))
    if near and not target.frame_list:
        warnings.warn(
            f"target {target.star.name!r}: name_contains={contains!r} misses {len(near)} "
            f"frame(s) that match it without '_', '-' and case (e.g. {sorted(near)[:3]}); "
            "widen the filter or use a frame_list",
            stacklevel=2,
        )
        log.append(("", "", "", "name_near_miss", f"{target.star.name}: {len(near)}"))
    if target.frame_list:
        keep = {ln.strip() for ln in Path(target.frame_list).read_text().splitlines() if ln.strip()}
        out = [x for x in out if CB.stem(x[0]) in keep]
    return sorted(out, key=lambda x: x[0])


def _near_match(contains: str, name: str) -> bool:
    """``contains`` is in ``name`` once '_', '-' and case are ignored (frame
    names that differ between eras, e.g. "HD_217014" for "HD217014")."""

    def norm(x: str) -> str:
        return x.replace("_", "").replace("-", "").lower()

    return norm(contains) in norm(name)


def _airmass_value(h, key):
    try:
        v = float(h[key])
    except (KeyError, TypeError, ValueError):
        return None
    return v if np.isfinite(v) and v >= 1.0 else None


def flux_midpoint_s(h, hk, mjd_open: float, exptime: float) -> float | None:
    """The frame's flux-weighted midpoint [s after shutter open], or None.

    ``hk.midpoint_offset_s`` (seconds after open) is read first, then
    ``hk.midpoint_jd_utc`` (an absolute JD, UTC); a value outside
    [0, exptime] or not a number is ignored (DESIGN.md, "Mid-exposure
    timing")."""
    from specfast.converters.kiwispec_proc import header_value

    top = max(exptime, 0.0)
    if hk.midpoint_offset_s:
        try:
            m = float(header_value(h, hk.midpoint_offset_s))
            if 0.0 <= m <= top:
                return m
        except (TypeError, ValueError):
            pass
    if hk.midpoint_jd_utc:
        try:
            jd = float(header_value(h, hk.midpoint_jd_utc))
            m = ((jd - 2400000.5) - mjd_open) * 86400.0
            if np.isfinite(m) and 0.0 <= m <= top:
                return m
        except (TypeError, ValueError):
            pass
    return None


def _frame_airmass(h, chan_names) -> tuple[tuple, list]:
    """Per-channel airmass ``AIRMASS<t>`` (t = channel index + 1), falling back
    to the frame's ``AIRMASS`` (single-telescope instruments: every channel sees
    the same sky). A channel with neither gets 1.0 and is returned in the
    second element so the caller can log it. Always four values (the
    ``FrameInfo.airmass`` layout)."""
    generic = _airmass_value(h, "AIRMASS")
    am, missing = [], []
    for t in range(1, 5):
        v = _airmass_value(h, f"AIRMASS{t}")
        if v is None:
            v = generic
        if v is None:
            v = 1.0
            if t <= len(chan_names):
                missing.append(str(chan_names[t - 1]))
        am.append(v)
    return tuple(am), missing


def _header_pointings(h, hk, chan_names) -> list:
    """(ra, dec) [deg] of the header pointing per channel (keywords with
    ``{t}`` per telescope, t = 1..; others the same for every channel);
    None where absent or unreadable."""
    from specfast.converters.kiwispec_proc import header_value, parse_angle

    out = []
    for t in range(1, len(chan_names) + 1):
        r = parse_angle(header_value(h, [k.format(t=t) for k in hk.target_ra]), hours=True)
        d = parse_angle(header_value(h, [k.format(t=t) for k in hk.target_dec]), hours=False)
        out.append((r, d) if r is not None and d is not None else None)
    return out


def _norm_name(x: str) -> str:
    return "".join(c for c in str(x).lower() if c not in " _-")


def _object_target(h, chan_names, targets, eligible):
    """The eligible target the header's object name (``OBJECT{t}``,
    ``OBJECT``, ``TARGNAME``) names, ignoring case, spaces, '_' and '-'
    ("HD_10700" is "HD 10700"; a bare catalogue number "10700" names a star
    whose name ends in it), if exactly one; else None."""
    names = set()
    for k in [f"OBJECT{t}" for t in range(1, len(chan_names) + 1)] + ["OBJECT", "TARGNAME"]:
        v = h.get(k)
        if v is not None and str(v).strip():
            names.add(_norm_name(v))
    hits = set()
    for i in eligible:
        sn = _norm_name(targets[i].star.name)
        for n in names:
            if n == sn or (n.isdigit() and sn.endswith(n) and not sn[-len(n) - 1].isdigit()):
                hits.add(i)
    return hits.pop() if len(hits) == 1 else None


def _separation_arcsec(star, ra, dec, jyear) -> float:
    """Angular distance [arcsec] of (ra, dec) [deg] from the star: the smaller
    of its catalogue position and that position moved by proper motion to
    ``jyear`` (headers carry either)."""
    dt = jyear - star.epoch_jyear
    cd = np.cos(np.radians(star.dec_deg))
    best = np.inf
    for k in (0.0, dt):
        d0 = star.dec_deg + star.pmdec_masyr * k / 3.6e6
        r0 = star.ra_deg + star.pmra_masyr * k / 3.6e6 / max(cd, 1e-6)
        a1, a2, b1, b2 = map(np.radians, (r0, ra, d0, dec))
        hav = np.sin((b2 - b1) / 2) ** 2 + np.cos(b1) * np.cos(b2) * np.sin((a2 - a1) / 2) ** 2
        best = min(best, float(np.degrees(2 * np.arcsin(np.sqrt(min(hav, 1.0)))) * 3600.0))
    return best


def _match_target(h, hk, chan_names, targets, eligible, jyear, radius, name, log):
    """Target of a frame from its header pointing: per channel, the nearest
    eligible target within ``radius`` arcsec; the frame goes to the target
    most channels point at, and channels pointing at another target are
    skipped. Without header coordinates, the one eligible target (by name)
    if there is exactly one. Returns (target index or None, skip channels)."""
    pts = _header_pointings(h, hk, chan_names) if hk.target_ra and hk.target_dec else []
    by_object = _object_target(h, chan_names, targets, eligible)
    if not any(p is not None for p in pts):
        ti = by_object if by_object is not None else (eligible[0] if len(eligible) == 1 else None)
        why = targets[ti].star.name if ti is not None else f"{len(eligible)} eligible targets"
        log.append((name, "", "", "no_coordinates", why))
        return ti, ()
    per_chan: list = []
    nearest = np.inf
    for p in pts:
        if p is None:
            per_chan.append(None)
            continue
        seps = [(_separation_arcsec(targets[i].star, p[0], p[1], jyear), i) for i in eligible]
        sep, i = min(seps)
        nearest = min(nearest, sep)
        close = [j for s, j in seps if s <= radius]
        if len(close) > 1:
            log.append((name, "", "", "ambiguous_target", f"{len(close)} within {radius:g} arcsec"))
        per_chan.append(i if sep <= radius else -1)
    hits = [i for i in per_chan if i is not None and i >= 0]
    if not hits:
        log.append((name, "", "", "no_target", f"nearest {nearest:.0f} arcsec"))
        if by_object is not None:
            # named for a target but pointed elsewhere: a header typo or the
            # wrong star; left out, and reported per target
            log.append((name, "", "", "pointing_offset", targets[by_object].star.name))
        return None, ()
    ti = max(set(hits), key=hits.count)
    skip = tuple(chan_names[c] for c, i in enumerate(per_chan) if i is not None and i != ti)
    if skip:
        log.append((name, ",".join(skip), "", "other_target", ""))
    return ti, skip


def provisional_z_bary(mjd_utc: np.ndarray, star, site) -> np.ndarray:
    """Provisional barycentric correction (code convention: ``z_bary`` with
    ``1 + z_meas = (1 + v / c) / (1 + z_bary)``) from catalogue astrometry,
    for placing exposures in the star frame only."""
    import astropy.units as u
    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.time import Time

    loc = EarthLocation.from_geodetic(
        site.longitude_deg * u.deg, site.latitude_deg * u.deg, site.height_m * u.m
    )
    t = Time(np.atleast_1d(mjd_utc), format="mjd", scale="utc")
    dist = (1000.0 / star.parallax_mas) * u.pc if star.parallax_mas > 0 else 1e5 * u.pc
    c = SkyCoord(
        ra=star.ra_deg * u.deg,
        dec=star.dec_deg * u.deg,
        pm_ra_cosdec=star.pmra_masyr * u.mas / u.yr,
        pm_dec=star.pmdec_masyr * u.mas / u.yr,
        distance=dist,
        radial_velocity=star.rv_kms * u.km / u.s,
        obstime=Time(star.epoch_jyear, format="jyear", scale="tdb"),
    )
    c2 = c.apply_space_motion(new_obstime=t)
    pos = SkyCoord(ra=c2.ra, dec=c2.dec)
    vcorr = pos.radial_velocity_correction(kind="barycentric", obstime=t, location=loc)
    vc = np.asarray(vcorr.to(u.m / u.s).value, dtype=np.float64)
    # astropy: v_bary = v_meas + v_corr (to first order; exactly
    # 1 + v_bary / c = (1 + z_meas)(1 + v_corr / c)), so z_bary = v_corr / c
    return vc / C_MPS


def list_frames(cfg: DopplerRunConfig, instrument: Instrument, log: list) -> list[FrameInfo]:
    """Frames of the run: manifest / directory, name filter, dates,
    instrument-wide exclusions, gas cell in; with the provisional
    barycentric correction at the geometric mid-exposure."""
    from astropy.io import fits
    from astropy.time import Time

    from specfast.converters.kiwispec_proc import header_value

    targets = targets_of(cfg)
    by_coords = cfg.inputs.match == "coordinates"
    names, owner, seen = [], [], set()
    eligible: dict = {}
    for ti, tg in enumerate(targets):
        found = _frame_names(cfg, log, tg)
        if not found:
            # a name filter that matches nothing is otherwise silent (frame
            # names change between eras: e.g. "HD_nnn" for "HDnnn")
            why = f"name_contains={tg.name_contains!r}" if tg.name_contains else "no filter"
            if tg.frame_list:
                why += f", frame_list={tg.frame_list}"
            warnings.warn(f"target {tg.star.name!r}: no frames match ({why})", stacklevel=2)
            log.append(("", "", "", "no_frames", tg.star.name))
        for name, path in found:
            if by_coords:
                # the header pointing decides among the eligible targets
                if name not in eligible:
                    eligible[name] = []
                    names.append((name, path))
                    owner.append(None)
                eligible[name].append(ti)
                continue
            if name in seen:
                log.append((name, "", "", "second_target", tg.star.name))
                continue
            seen.add(name)
            names.append((name, path))
            owner.append(ti)
    inp = cfg.inputs
    chan_names = tuple(instrument.arms[0].channels)
    frames = []
    d0 = datetime.date.fromisoformat(inp.first_date) if inp.first_date else None
    d1 = datetime.date.fromisoformat(inp.last_date) if inp.last_date else None
    hk = instrument.header
    for (name, path), ti in zip(names, owner, strict=True):
        try:
            h = fits.getheader(path)
        except Exception as exc:  # noqa: BLE001 (logged, never silent)
            log.append((name, "", "", "unreadable", repr(exc)))
            continue
        dobs = str(header_value(h, hk.date_obs or ("DATE-OBS",), "")).strip()
        try:
            t0 = Time(dobs, format="isot", scale="utc")
        except ValueError:
            log.append((name, "", "", "bad_date", dobs))
            continue
        date = datetime.date.fromisoformat(dobs[:10])
        if (d0 and date < d0) or (d1 and date > d1):
            continue
        if instrument.is_excluded(date):
            log.append((name, "", "", "excluded_window", str(date)))
            continue
        gas, gas_assumed = gas_cell_state(h, hk)
        if hk.gas_cell_in_value and str(gas).strip().lower() != hk.gas_cell_in_value.lower():
            log.append((name, "", "", "gas_cell_out", str(gas)))
            continue
        if gas_assumed:
            log.append((name, "", "", "gas_cell_assumed", str(gas)))
        skip: tuple = ()
        if by_coords:
            ti, skip = _match_target(
                h,
                hk,
                chan_names,
                targets,
                eligible[name],
                float(t0.jyear),
                inp.match_radius_arcsec,
                name,
                log,
            )
            if ti is None:
                continue
        try:
            exptime = float(header_value(h, hk.exptime or ("EXPTIME",), 0.0))
        except (TypeError, ValueError):
            exptime = 0.0
        mid, t_source = 0.5 * exptime, "geometric"
        if inp.midpoint == "flux_weighted":
            fw = flux_midpoint_s(h, hk, float(t0.mjd), exptime)
            if fw is not None:
                mid = fw
                # a converter that fell back to exptime / 2 (e.g. HIRES
                # without an exposure-meter midpoint) wrote the geometric one
                if abs(fw - 0.5 * exptime) > 1e-6:
                    t_source = "flux_weighted"
        am, no_am = _frame_airmass(h, chan_names)
        if no_am:
            log.append((name, "", "", "no_airmass", f"{','.join(no_am)}: airmass 1.0 assumed"))
        site = frame_site(h, instrument)
        if site is None:
            log.append((name, "", "", "no_site", "no header position and no instrument site"))
            continue
        diag = None
        if inp.diag_suffix:
            dp = path[: -len(inp.suffix)] + inp.diag_suffix if path.endswith(inp.suffix) else None
            diag = dp if dp and Path(dp).exists() else None
        frames.append(
            FrameInfo(
                name=CB.stem(name),
                path=path,
                diag=diag,
                date=date,
                mjd_start=float(t0.mjd),
                exptime=exptime,
                mjd_mid=float(t0.mjd) + mid / 86400.0,
                airmass=am,
                target=ti,
                site=site,
                skip_channels=skip,
                gas_assumed=gas_assumed,
                t_source=t_source,
            )
        )
    if by_coords and not frames:
        why = Counter(r[3] for r in log)
        raise ValueError(
            "inputs.match: coordinates: no frame points within "
            f"{inp.match_radius_arcsec:g} arcsec of any target ("
            + ", ".join(f"{k} {v}" for k, v in sorted(why.items()))
            + "); header coordinates of date rather than J2000, or the wrong "
            "header keywords? (inputs.match: name matches by name alone)"
        )
    if by_coords:
        off: dict = {}
        for r in log:
            if r[3] == "pointing_offset":
                off[r[4]] = off.get(r[4], 0) + 1
        for star, n in sorted(off.items()):
            warnings.warn(
                f"target {star!r}: {n} frame(s) named for it point more than "
                f"{inp.match_radius_arcsec:g} arcsec away (left out; log 'pointing_offset')",
                stacklevel=2,
            )
        got = {f.target for f in frames}
        for ti, tg in enumerate(targets):
            if ti not in got:
                warnings.warn(
                    f"target {tg.star.name!r}: no frames point within "
                    f"{inp.match_radius_arcsec:g} arcsec of it",
                    stacklevel=2,
                )
                log.append(("", "", "", "no_frames", tg.star.name))
    if inp.limit:
        # at most ``limit`` frames per target
        keep, n = [], {}
        for f in frames:
            n[f.target] = n.get(f.target, 0) + 1
            if n[f.target] <= inp.limit:
                keep.append(f)
        frames = keep
    for ti, tg in enumerate(targets):
        bysite: dict = {}
        for f in frames:
            if f.target == ti:
                bysite.setdefault(f.site, []).append(f)
        for site, fs in bysite.items():
            zb = provisional_z_bary(np.array([f.mjd_mid for f in fs]), tg.star, site)
            for f, z in zip(fs, zb, strict=True):
                f.z_bary = float(z)
    n_geo = sum(f.t_source == "geometric" for f in frames)
    if inp.midpoint == "flux_weighted" and n_geo:
        log.append(
            (
                "",
                "",
                "",
                "midpoint_geometric",
                f"{n_geo} of {len(frames)} frames have no flux-weighted midpoint "
                "in the header: shutter open + exptime / 2",
            )
        )
    return frames


# ------------------------------------------------------------ calibrations
@dataclass
class Calibrations:
    iodine: CB.Atlas | None
    telluric: CB.Atlas | None
    template: tuple
    lsf_map: CB.LsfMap | None
    lsf_sigma: CB.LsfSigma | None
    lsf_basis: CB.LsfBasis | None
    optics: CB.OpticsCurves | None
    distortion: CB.Distortion | None
    static: CB.StaticPositions | None = None
    #: Per target: (ln lambda, flux) of its template, or None (featureless).
    templates: tuple = ()
    #: Per target: (ln lambda, flux) of its companion's template, or None.
    companions: tuple = ()

    @staticmethod
    def _template(path):
        tz = np.load(path)
        w = np.asarray(tz["wave_vac"], float)
        o = np.argsort(w)
        return np.log(w[o]), np.asarray(tz["flux"], float)[o]

    @classmethod
    def load(cls, cfg: DopplerRunConfig) -> Calibrations:
        c = cfg.calibrations
        temps = tuple(cls._template(t.template) if t.template else None for t in targets_of(cfg))
        comps = tuple(
            cls._template(t.companion.template) if t.companion else None for t in targets_of(cfg)
        )
        return cls(
            templates=temps,
            companions=comps,
            iodine=CB.load_atlas(c.iodine_atlas) if c.iodine_atlas else None,
            telluric=CB.load_atlas(c.telluric_atlas) if c.telluric_atlas else None,
            template=temps[0] if temps[0] is not None else cls._template(c.template),
            lsf_map=CB.LsfMap(c.lsf_map) if c.lsf_map else None,
            lsf_sigma=CB.LsfSigma(c.lsf_sigma) if c.lsf_sigma else None,
            lsf_basis=CB.LsfBasis(c.lsf_basis) if c.lsf_basis else None,
            optics=CB.OpticsCurves(c.optics) if c.optics else None,
            distortion=CB.Distortion(c.distortion) if c.distortion else None,
            static=CB.StaticPositions(c.wavelength_static) if c.wavelength_static else None,
        )


def _cut(lnlam, values, lo, hi, fill):
    i0 = max(int(np.searchsorted(lnlam, lo)) - 2, 0)
    i1 = min(int(np.searchsorted(lnlam, hi)) + 2, lnlam.size)
    if i1 - i0 < 4:
        return np.array([lo, hi]), np.array([fill, fill])
    return lnlam[i0:i1], values[i0:i1]


# ------------------------------------------------------------------ worker
class OrderWorker:
    """Owns the blocks of some orders (one process)."""

    def __init__(self, cfg, instrument, frames, orders, log, wave_era=None):
        self.cfg = cfg
        #: Era maps and drifts (``wavelength.base: era_map``).
        self.wave_era = wave_era
        self.ins = instrument
        self.arm = instrument.arms[0]
        self.channels = tuple(cfg.model.channels or self.arm.channels)
        self.frames = frames
        self.orders = list(orders)
        self.log = log
        self.cal = Calibrations.load(cfg)
        self.blocks: dict = {}  # order -> list of Block
        self.meta: dict = {}  # order -> list of dict (frame, channel, ...)
        self.params: dict = {}  # order -> list of params (fixed mode)
        # (order, target, template group, correction group) -> TemplateSolver
        # (the groups are ``all`` unless learned per group)
        self.solvers: dict = {}
        self.sol_index: dict = {}  # same keys -> indices into blocks[order]
        self.ntargets = len(targets_of(cfg))
        self.order_static: dict = {}
        #: (order, target) -> the template group whose template the other
        #: groups' templates are gauged to (``infer`` with template groups).
        self.tref: dict = {}
        #: Simulated fluxes replacing the data (``inputs.simulated_flux``).
        self.simulated = np.load(cfg.inputs.simulated_flux) if cfg.inputs.simulated_flux else None

    def group(self, o, t):
        """Zero-point group of (order, target): the order for one star."""
        return o if self.ntargets == 1 else 100 * o + t

    def _exposure_group(self, fr, ch, spec) -> str:
        return exposure_group(self.cfg, self.ins, self.cal.lsf_map, spec, fr.date, fr.mjd_mid, ch)

    def _reference_template_groups(self) -> dict:
        """Per target, the template group with the most (exposure, channel)
        pairs (ties: the earliest): the gauge reference of ``infer``
        templates learned per group. The same in every worker."""
        spec = self.cfg.model.star.template_groups
        count: dict = {}
        first: dict = {}
        for fr in sorted(self.frames, key=lambda f: f.mjd_mid):
            for ch in self.channels:
                if self.ins.is_excluded(fr.date, ch) or _extra_excluded(self.cfg, fr.date, ch):
                    continue
                g = self._exposure_group(fr, ch, spec)
                count.setdefault(fr.target, {}).setdefault(g, 0)
                count[fr.target][g] += 1
                first.setdefault((fr.target, g), fr.mjd_mid)
        return {t: max(c, key=lambda g, t=t: (c[g], -first[(t, g)])) for t, c in count.items()}

    def _stat_key(self, key):
        """Key of a solver's entry in the per-sweep template statistics."""
        o, t, tg, cg = key
        g = self.group(o, t)
        return g if (tg, cg) == (ALL, ALL) else f"{g}/{tg}/{cg}"

    def _state_solver_key(self, key):
        """Key of a solver in the saved state: the target, plus the groups
        when learned per group."""
        _, t, tg, cg = key
        return t if (tg, cg) == (ALL, ALL) else (t, tg, cg)

    # ---------------------------------------------------------------- build
    def _initial_wavelength(self, fr, ch, order, wave_row, npix):
        """(base coeffs, base centre, base scale, D, start lambda(p), base
        table)."""
        m = self.cfg.model.wavelength
        if m.base == "era_map":
            lam = self.wave_era.wavelength(fr.name, ch, order) if self.wave_era else None
            return None if lam is None else (None, 0.0, 1.0, None, lam, lam)
        D = self.cal.distortion.get(fr.mjd_mid) if (m.distortion and self.cal.distortion) else None
        if m.static_table:
            if self.cal.static is None:
                raise ValueError("wavelength.static_table needs calibrations.wavelength_static")
            S = self.cal.static.get(fr.mjd_mid, ch, order)
            if S is None:
                self.log.append((fr.name, ch, order, "no_static_table_row", "S = 0"))
            else:
                D = S.copy() if D is None else D + S
        cols = np.arange(npix, dtype=float)
        pd = cols if D is None else cols + np.interp(cols, np.arange(D.size), D)
        if m.base == "optics":
            if self.cal.optics is None:
                raise ValueError("wavelength.base = optics needs calibrations.optics")
            row = self.cal.optics.get(fr.mjd_mid, ch, order)
            if row is None:
                return None
            coeffs, xc, xs = row
            lam = np.polynomial.polynomial.polyval((pd - xc) / xs, coeffs)
            return coeffs, xc, xs, D, lam, None
        if wave_row is None or not np.all(wave_row > 0):
            return None
        lam = np.asarray(wave_row, float)
        if m.pipeline_table:
            # the stored solution already holds the instrument's own
            # distortion (as an era map does): no D on top of it
            return None, 0.0, 1.0, None, lam, lam
        return None, 0.0, 1.0, D, lam, None

    def build(self):
        cfg = self.cfg
        mcfg = cfg.model
        npix = self.arm.detector.npix_dispersion or 2048
        buff = mcfg.buffer_angstrom
        rows = {o: [] for o in self.orders}
        for fr in self.frames:
            try:
                spec = read_proc(fr.path, self.ins, fr.diag)
            except Exception as exc:  # noqa: BLE001
                self.log.append((fr.name, "", "", "read_error", repr(exc)))
                continue
            a = spec.arms[0]
            for o in self.orders:
                io = a.orders.index(o)
                for ch in self.channels:
                    cidx = a.channels.index(ch)
                    if self.ins.is_excluded(fr.date, ch) or _extra_excluded(cfg, fr.date, ch):
                        self.log.append((fr.name, ch, o, "channel_excluded", ""))
                        continue
                    if ch in fr.skip_channels:
                        continue  # pointed at another target (logged once)
                    mask = a.mask[cidx, io]
                    if np.any(mask & Mask.DARK_TRACE):
                        self.log.append((fr.name, ch, o, "dark_trace", ""))
                        continue
                    # copies, never views: a view of one trace keeps the
                    # whole frame (every channel and order) alive until the
                    # build ends, in every worker (DESIGN, 'Memory')
                    wave_row = a.wavelength[cidx, io].copy() if a.wavelength is not None else None
                    init = self._initial_wavelength(fr, ch, o, wave_row, npix)
                    if init is None:
                        self.log.append((fr.name, ch, o, "no_wavelength_start", ""))
                        continue
                    flux = a.flux[cidx, io].copy()
                    var = a.variance[cidx, io]
                    ok = (mask & (Mask.BAD_PIXEL | Mask.SATURATED | Mask.NO_DATA)) == 0
                    sig = np.where(ok & np.isfinite(var) & (var > 0), np.sqrt(var), np.inf)
                    if np.sum(np.isfinite(sig)) < 200 or np.nanmedian(flux[ok]) <= 0:
                        self.log.append((fr.name, ch, o, "no_signal", ""))
                        continue
                    rows[o].append(
                        dict(
                            fr=fr, ch=ch, ci=self.channels.index(ch), flux=flux, sig=sig, init=init
                        )
                    )
            del spec, a  # one frame in memory at a time
        self.tref_global = (
            self._reference_template_groups()
            if self.cfg.model.star.template_groups != "none"
            else {}
        )
        for o in self.orders:
            self._build_order(o, rows[o], npix, buff)

    def _build_order(self, o, rows, npix, buff):
        cfg = self.cfg
        mcfg = cfg.model
        if not rows:
            self.blocks[o], self.meta[o], self.params[o] = [], [], []
            return
        lam_lo = min(r["init"][4][0] for r in rows)
        lam_hi = max(r["init"][4][-1] for r in rows)
        pix_kms = float(
            np.median(
                [C_KMS * np.median(np.diff(r["init"][4])) / r["init"][4][npix // 2] for r in rows]
            )
        )
        search_kms = mcfg.wavelength.search_px * pix_kms
        grid = LnGrid.covering(lam_lo, lam_hi, mcfg.grid_step_kms, margin_kms=search_kms + 60.0)
        if mcfg.grid_phase:
            # grid-phase check: the same grid shifted by a fraction of a step
            grid = dataclasses.replace(grid, ln_start=grid.ln_start + mcfg.grid_phase * grid.step)
        lo, hi = grid.lnlam[0], grid.lnlam[-1]
        # star factor per target; observed-frame factors shared by the order
        targets = targets_of(cfg)
        stars, tgrids, priors = [], [], []
        for ti, tg in enumerate(targets):
            vmax = abs(tg.star.rv_kms) + 40.0
            if tg.mode == "fixed":
                tl, tf = self.cal.templates[ti]
                tln, tfl = _cut(tl, tf, lo - (vmax + 20) / C_KMS, hi + (vmax + 20) / C_KMS, 1.0)
                if tg.companion is None:
                    stars.append(StarTemplate(lnlam=tln, flux=tfl, name="star"))
                else:
                    vmax2 = abs(tg.companion.rv_kms) + tg.companion.v_range_kms
                    cl, cf = self.cal.companions[ti]
                    cln, cfl = _cut(
                        cl, cf, lo - (vmax2 + 20) / C_KMS, hi + (vmax2 + 20) / C_KMS, 1.0
                    )
                    stars.append(StarBlend(lnlam=tln, flux=tfl, lnlam2=cln, flux2=cfl, name="star"))
                tgrids.append(None)
                priors.append(None)
                continue
            tgrid = template_grid(np.exp(lo), np.exp(hi), pix_kms, mcfg.star.oversample, vmax, 20.0)
            stars.append(GriddedTemplate(grid=tgrid, name="star"))
            tgrids.append(tgrid)
            if tg.mode == "modify":
                tl, tf = self.cal.templates[ti]
                priors.append(prior_on_grid(tl, tf, tgrid))
            else:
                priors.append(np.ones(tgrid.n))
        factors = []
        if self.cal.iodine is not None:
            iln, itr = _cut(self.cal.iodine.lnlam, self.cal.iodine.transmission, lo, hi, 1.0)
            corr = None
            if learned_correction(cfg):
                corr = LnGrid.covering(np.exp(lo), np.exp(hi), mcfg.iodine.node_kms, 0.0)
            factors.append(
                IodineCell.from_transmission(
                    iln,
                    itr,
                    name="iodine",
                    correction=corr,
                    scaling=mcfg.iodine.scaling,
                    interp=mcfg.iodine.interp,
                    supersample=mcfg.iodine.supersample,
                )
            )
        if mcfg.observed.enabled:
            factors.append(
                ObservedCorrection(
                    correction=LnGrid.covering(np.exp(lo), np.exp(hi), mcfg.observed.node_kms, 0.0),
                    name="observed",
                )
            )
        tel_mask_fn = None
        if self.cal.telluric is not None and mcfg.telluric.model != "none":
            tln_, ttr = _cut(self.cal.telluric.lnlam, self.cal.telluric.transmission, lo, hi, 1.0)
            if mcfg.telluric.model == "modelled":
                clean = np.where(ttr > mcfg.telluric.clean_threshold, 1.0, ttr)
                tau_w = -np.log(np.clip(clean, 1e-4, None))
                tau_d = np.zeros_like(tau_w)
                if self.cal.telluric.transmission_dry is not None:
                    _, tdry = _cut(
                        self.cal.telluric.lnlam, self.cal.telluric.transmission_dry, lo, hi, 1.0
                    )
                    tau_d = -np.log(
                        np.clip(
                            np.where(tdry > mcfg.telluric.clean_threshold, 1.0, tdry), 1e-4, None
                        )
                    )
                factors.append(
                    Telluric(lnlam=tln_, tau_dry=tau_d, tau_water=tau_w, name="telluric")
                )
            else:
                thr = mcfg.telluric.mask_threshold

                def tel_mask_fn(lam, tln_=tln_, ttr=ttr, thr=thr):
                    return np.interp(np.log(lam), tln_, ttr) < thr

        cti = None
        if mcfg.cti.enabled:
            cti = SerialCTI(
                amplifier_column=mcfg.cti.amplifier_column,
                transfer_offset=mcfg.cti.transfer_offset,
                name="cti",
            )
        down = float(mcfg.telluric.downweight.get(o, mcfg.telluric.downweight.get(str(o), 1.0)))
        iod = factors[0] if factors and factors[0].name == "iodine" else None
        # fitted window of each trace, and its sub-blocks (model.blocks)
        wins = []
        for r in rows:
            lam = r["init"][4]
            win = np.where((lam >= lam[0] + buff) & (lam <= lam[-1] - buff))[0]
            wins.append(None if win.size < 200 else (int(win[0]), int(win[-1])))
        # the trace window of a warm state saved without spans, under its
        # own buffer (solver.warm_start_buffer_angstrom)
        wbuff = self.cfg.solver.warm_start_buffer_angstrom
        warm_wins = []
        for r in rows:
            if wbuff is None:
                warm_wins.append(None)
                continue
            lam = r["init"][4]
            win = np.where((lam >= lam[0] + wbuff) & (lam <= lam[-1] - wbuff))[0]
            warm_wins.append(None if win.size < 2 else (int(win[0]), int(win[-1])))
        nsub = self._nsub([b - a + 1 for a, b in (w for w in wins if w)])
        sub_grids = None
        if nsub > 1:
            sub_grids = []
            for k in range(nsub):
                lo_k, hi_k = np.inf, -np.inf
                for r, wn in zip(rows, wins, strict=True):
                    if wn is None:
                        continue
                    e = _sub_edges(*wn, nsub)
                    lam = r["init"][4]
                    lo_k, hi_k = min(lo_k, lam[e[k]]), max(hi_k, lam[e[k + 1] - 1])
                sub_grids.append(_sub_grid(grid, lo_k, hi_k, 60.0))
        blocks, meta, params = [], [], []
        for r, wn, wwn in zip(rows, wins, warm_wins, strict=True):
            fr, ch = r["fr"], r["ch"]
            coeffs, bxc, bxs, D, lam, table = r["init"]
            if wn is None:
                continue
            p0, p1 = wn
            pixels = np.arange(p0, p1 + 1, dtype=float)
            half = 0.5 * (p1 - p0)
            xc = p0 + half
            wave = OpticsWavelength(
                degree=mcfg.wavelength.degree,
                x_center=xc,
                x_scale=half,
                base=coeffs if coeffs is not None else None,
                base_center=bxc,
                base_scale=bxs,
                distortion=D,
                base_table=table,
            )
            # perturbation start reproducing the start lambda (pipeline:
            # the full polynomial; optics and era map: zero)
            if coeffs is None and table is None:
                t = wave.scaled(pixels)
                a0 = np.polynomial.polynomial.polyfit(t, lam[p0 : p1 + 1], mcfg.wavelength.degree)
                miss = np.polynomial.polynomial.polyval(t, a0) - lam[p0 : p1 + 1]
                miss_px = float(np.max(np.abs(miss / np.gradient(lam[p0 : p1 + 1]))))
                if miss_px > 0.05:
                    self.log.append(
                        (fr.name, ch, o, "wavelength_start_misfit", f"{miss_px:.3g} px")
                    )
            else:
                a0 = np.zeros(mcfg.wavelength.degree + 1)
            pixel_mps = C_MPS * float(np.median(np.diff(lam[p0 : p1 + 1]) / lam[p0:p1]))
            # the LSF map spans the whole window, whatever the sub-blocks
            lsf, lsfp = self._lsf(fr, ch, o, grid, p0, p1, pixel_mps)
            if lsf is None:
                self.log.append((fr.name, ch, o, "no_lsf_calibration", ""))
                continue
            edges = _sub_edges(p0, p1, nsub)
            for k in range(nsub):
                q0, q1 = int(edges[k]), int(edges[k + 1] - 1)
                b, p, mt = self._make_block(
                    r, o, k, nsub, q0, q1, xc, half, wave, a0, lsf, lsfp,
                    grid if sub_grids is None else sub_grids[k],
                    stars, factors, iod, cti, down, targets, tel_mask_fn,
                )  # fmt: skip
                if b is None:
                    continue
                if wwn is not None:
                    mt["warm_window"] = wwn
                blocks.append(b)
                meta.append(mt)
                params.append(p)
        self.blocks[o], self.meta[o] = blocks, meta
        self.params[o] = [
            {c: {k: np.array(v, float) for k, v in d.items()} for c, d in p.items()} for p in params
        ]
        learned_iod = iod is not None and iod.correction is not None
        observed = mcfg.observed
        learned = learned_iod or observed.enabled
        for ti, tg in enumerate(targets):
            # one solver per (template group, correction group) cell: a
            # single cell (all, all) unless terms are learned per group
            cells: dict = {}
            for i, m in enumerate(meta):
                if m["target"] == ti:
                    cells.setdefault((m["tgroup"], m["cgroup"]), []).append(i)
            fixed = tg.mode == "fixed"
            # a fixed template needs a solver only for the learned correction
            if not cells or (fixed and not learned):
                continue
            tc = TemplateConfig(
                mode="modify" if tg.mode in ("flat", "fixed") else tg.mode,
                oversample=mcfg.star.oversample,
                prior_sigma=mcfg.star.prior_sigma,
                smooth_sigma=mcfg.star.smooth_sigma,
                fit_zero_points=mcfg.star.fit_zero_points,
                learn_observatory=(learned_iod and mcfg.iodine.learn) or observed.enabled,
                observatory_prior_sigma=mcfg.iodine.prior_sigma,
                observatory_smooth_sigma=mcfg.iodine.smooth_sigma,
                observatory_gauge=mcfg.iodine.gauge,
                observatory_gauge_kms=mcfg.iodine.gauge_kms,
                observatory_terms=(
                    (
                        "observed",
                        observed.prior_sigma,
                        observed.smooth_sigma,
                        observed.gauge,
                        observed.gauge_kms,
                    ),
                ),
            )
            for (tgl, cgl), idx in cells.items():
                sol = TemplateSolver(
                    [blocks[i] for i in idx],
                    {o: priors[ti]},
                    tc,
                    star="star",
                    cache_operators=False,
                    fixed_star=fixed,
                )
                if mcfg.iodine.correction_file and learned_iod:
                    self._load_correction(o, sol, iod.correction, cgl)
                self.solvers[(o, ti, tgl, cgl)] = sol
                self.sol_index[(o, ti, tgl, cgl)] = idx
                for j, i in enumerate(idx):
                    self.params[o][i] = sol.params[j]
            tgls = [c[0] for c in cells]
            if len(set(tgls)) > 1:
                ref = self.tref_global.get(ti)
                self.tref[(o, ti)] = ref if ref in tgls else max(set(tgls), key=tgls.count)

    def _nsub(self, lengths):
        """Sub-blocks per trace (``model.blocks``)."""
        bc = self.cfg.model.blocks
        if bc.max_pixels is None:
            return int(bc.split)
        if not lengths:
            return 1
        return max(1, int(np.ceil(float(np.median(lengths)) / bc.max_pixels)))

    def _make_block(
        self, r, o, k, nsub, q0, q1, xc, half, wave, a0, lsf, lsfp, grid,
        stars, factors, iod, cti, down, targets, tel_mask_fn,
    ):  # fmt: skip
        """Block ``k`` of ``nsub`` of a trace: pixels q0..q1 of the window
        (centre ``xc``, half-width ``half``), the trace's wavelength
        solution and LSF; its own continuum. Returns (block, params, meta),
        or Nones when the sub-block has too few unmasked pixels."""
        mcfg = self.cfg.model
        fr, ch = r["fr"], r["ch"]
        lam = r["init"][4]
        pixels = np.arange(q0, q1 + 1, dtype=float)
        sxc, shalf = (xc, half) if nsub == 1 else (0.5 * (q0 + q1), max(0.5 * (q1 - q0), 0.5))
        if nsub > 1 and mcfg.blocks.local_wavelength:
            # the sub-block's own perturbation, centred and scaled on it (in
            # the trace's coordinate a low-degree perturbation over a short
            # block is nearly degenerate), started at the same wavelengths
            sub = dataclasses.replace(wave, x_center=sxc, x_scale=shalf)
            c0 = ExposureContext(z_bary=0.0, airmass=1.0)
            target = wave.evaluate({"coeffs": np.asarray(a0, float)}, pixels, c0) - sub.base_curve(
                sub.distorted(pixels)
            )
            a0 = np.polynomial.polynomial.polyfit(sub.scaled(pixels), target, sub.degree)
            wave = sub
        cont = PolynomialContinuum(
            degree=mcfg.continuum_degree, x_center=sxc, x_scale=shalf, name="continuum"
        )
        det, detp = None, None
        if mcfg.detector_map:
            det = DetectorMap(npix=pixels.size, name="detector")
            detp = self._detector_map(ch, o, q0, q1)
        model = ForwardModel(
            wavelength=wave,
            continuum=cont,
            lsf=lsf,
            factors=(stars[fr.target], *factors),
            grid=grid,
            pixels=pixels,
            cti=cti,
            detector=det,
            sampling=mcfg.sampling,
        )
        data = r["flux"][q0 : q1 + 1].astype(float)
        if self.simulated is not None:
            sk = _sim_key(fr.name, ch, o, q0)
            if sk not in self.simulated.files:
                self.log.append((fr.name, ch, o, "no_simulated_flux", f"pixels {q0}-{q1}"))
                return None, None, None
            data = np.asarray(self.simulated[sk], float)
            if data.size != q1 - q0 + 1:
                # written for another block geometry (e.g. a whole trace,
                # refit split): same first pixel, another range
                self.log.append(
                    (
                        fr.name, ch, o, "simulated_flux_length",
                        f"pixels {q0}-{q1}: {q1 - q0 + 1} px, simulated {data.size}",
                    )
                )  # fmt: skip
                return None, None, None
        sig = r["sig"][q0 : q1 + 1].astype(float) * down
        lw = lam[q0 : q1 + 1]
        for lo_a, hi_a in targets[fr.target].mask_angstrom:
            sig = np.where((lw >= lo_a) & (lw <= hi_a), np.inf, sig)
        if tel_mask_fn is not None:
            sig = np.where(tel_mask_fn(lw), np.inf, sig)
        bands = mcfg.exclude_nm
        if bands:
            n0 = int(np.sum(np.isfinite(sig)))
            inband = np.zeros(lw.size, bool)
            for lo_n, hi_n in bands:
                inband |= (lw >= 10.0 * lo_n) & (lw <= 10.0 * hi_n)
            sig = np.where(inband, np.inf, sig)
            ngood = int(np.sum(np.isfinite(sig)))
            if ngood < n0 and ngood < max(50, 0.1 * sig.size):
                self.log.append(
                    (fr.name, ch, o, "excluded_band", f"sub {k}: {ngood} of {sig.size} px left")
                )
                return None, None, None
        ngood = int(np.sum(np.isfinite(sig)))
        if nsub > 1 and ngood < max(50, 0.1 * sig.size):
            self.log.append((fr.name, ch, o, "sub_block_masked", f"sub {k}: {ngood} px"))
            return None, None, None
        p = {
            "wavelength": {"coeffs": np.array(a0, float)},
            "continuum": {
                "coeffs": np.r_[
                    np.nanpercentile(data[np.isfinite(sig)], 90),
                    np.zeros(mcfg.continuum_degree),
                ]
            },
            "lsf": {kk: np.array(v, float) for kk, v in lsfp.items()},
            "star": {"v": np.array([targets[fr.target].star.rv_kms * 1e3])},
        }
        comp = targets[fr.target].companion
        if comp is not None:
            p["star"]["v2"] = np.array([comp.rv_kms * 1e3])
            p["star"]["f"] = np.array([comp.fraction])
        if iod is not None:
            p["iodine"] = {"k": np.array([1.0])}
            if iod.correction is not None:
                p["iodine"]["dtau"] = np.zeros(iod.correction.n)
        for f in factors:
            if f.name == "observed":
                p["observed"] = {"dtau": np.zeros(f.correction.n)}
        if any(f.name == "telluric" for f in factors):
            p["telluric"] = {"water": np.array([1.0])}
        if cti is not None:
            cp = SerialCTI.kiwispec_default()
            if mcfg.cti.trap is not None:
                cp["trap"] = np.array(mcfg.cti.trap, float)
            if mcfg.cti.signal_scale is not None:
                cp["signal_scale"] = np.array([mcfg.cti.signal_scale])
            p["cti"] = cp
        if det is not None:
            p["detector"] = detp
        ctx = ExposureContext(
            z_bary=fr.z_bary, airmass=float(fr.airmass[self.ins.arms[0].channels.index(ch)])
        )
        b = Block(
            key=(fr.name, ch), order=o, model=model, data=data, sigma=sig, ctx=ctx, start=p,
            channel=ch,
        )  # fmt: skip
        mt = dict(
            frame=fr.name,
            ch=ch,
            order=o,
            sub=k,
            nsub=nsub,
            mjd=fr.mjd_mid,
            z_bary=fr.z_bary,
            p0=q0,
            p1=q1,
            trace_xc=xc,
            trace_half=half,
            era_lsf=(self.cal.lsf_map.era(fr.mjd_mid) if self.cal.lsf_map else 0),
            target=fr.target,
            group=self.group(o, fr.target),
            flat=targets[fr.target].mode == "flat",
            tgroup=(
                self._exposure_group(fr, ch, mcfg.star.template_groups)
                if targets[fr.target].mode in ("modify", "infer")
                else ALL
            ),
            cgroup=(
                self._exposure_group(fr, ch, mcfg.iodine.correction_groups)
                if iod is not None and iod.correction is not None
                else ALL
            ),
        )
        return b, p, mt

    def _saved_window(self, o, i, sto, j):
        """(centre, half-width) of the fitted window a saved trace's
        wavelength coefficients are expressed in: from its saved span, else
        (states saved before spans) from ``solver.warm_start_buffer_
        angstrom``, else this run's window (counted in
        ``self.legacy_window``: right only if the buffer is unchanged)."""
        m = self.meta[o][i]
        spans = sto.get("spans")
        if spans is not None:
            q0, q1 = (float(v) for v in spans[j][:2])
        elif "warm_window" in m:
            q0, q1 = (float(v) for v in m["warm_window"])
        else:
            self.legacy_window = getattr(self, "legacy_window", 0) + 1
            return m["trace_xc"], m["trace_half"]
        half = 0.5 * (q1 - q0)
        return q0 + half, half

    def _reexpress(self, o, i, coeffs, xc, half):
        """Set block i's wavelength coefficients to a saved trace's fitted
        wavelengths (``coeffs`` in the coordinate of the window centred at
        ``xc``, half-width ``half``) at its pixels, in its own coordinate."""
        b, p = self.blocks[o][i], self.params[o][i]
        w = b.model.wavelength
        parent = dataclasses.replace(w, degree=coeffs.size - 1, x_center=xc, x_scale=half)
        c0 = ExposureContext(z_bary=0.0, airmass=1.0)
        pix = b.model.pixels
        target = parent.evaluate({"coeffs": coeffs}, pix, c0) - w.base_curve(w.distorted(pix))
        p["wavelength"]["coeffs"] = np.polynomial.polynomial.polyfit(
            w.scaled(pix), target, w.degree
        )

    def _chunk_from_trace(self, o, i, sto, idx):
        """Start a sub-block with its own wavelength perturbation
        (``blocks.local_wavelength``) from a saved whole-trace state: the
        trace's fitted wavelengths at the sub-block's pixels, re-expressed
        in the sub-block's coordinate (the trace's coefficients evaluated in
        the window they were fitted in: :meth:`_saved_window`). The block
        stays cold (searched and fitted in two stages, now from that
        start)."""
        m, b = self.meta[o][i], self.blocks[o][i]
        if m.get("nsub", 1) == 1 or not self.cfg.model.blocks.local_wavelength:
            return
        j = idx.get(b.key)
        if j is None:
            return
        coeffs = sto["params"][j].get("wavelength", {}).get("coeffs")
        if coeffs is None:
            return
        self._reexpress(o, i, np.asarray(coeffs, float), *self._saved_window(o, i, sto, j))

    def residuals(self):
        """Each block's fractional residual at its warm-state parameters,
        (data - model) / model in pixel order, NaN where masked:
        {key: (p0, residual)} (written beside ``simulated.npz``)."""
        out = {}
        for o in self.orders:
            for b, p, m in zip(self.blocks[o], self.params[o], self.meta[o], strict=True):
                model = np.asarray(b.model.evaluate(p, b.ctx), float)
                with np.errstate(divide="ignore", invalid="ignore"):
                    r = np.where(np.isfinite(b.sigma), b.data / model - 1.0, np.nan)
                out[_sim_key(m["frame"], m["ch"], o, m["p0"])] = r.astype(np.float32)
        return out

    def block_data(self):
        """Each block's data as fitted: {key: flux} (``data.npz``; read back
        with ``inputs.simulated_flux``, e.g. after a correction)."""
        return {
            _sim_key(m["frame"], m["ch"], o, m["p0"]): np.asarray(b.data, float)
            for o in self.orders
            for b, m in zip(self.blocks[o], self.meta[o], strict=True)
        }

    def simulate(self, seed=1, noise=True):
        """Each block's model at one constant star velocity per (target,
        order), the median of its blocks', plus Gaussian noise of the data's
        errors (masked pixels noiseless): {key: flux} (``solver.simulate``)."""
        out = {}
        for o in self.orders:
            vs: dict = {}
            for p, m in zip(self.params[o], self.meta[o], strict=True):
                v = float(p["star"]["v"][0])
                if np.isfinite(v) and not m.get("flat", False):
                    vs.setdefault(m["target"], []).append(v)
            v0 = {t: float(np.median(x)) for t, x in vs.items()}
            for b, p, m in zip(self.blocks[o], self.params[o], self.meta[o], strict=True):
                q = {c: dict(d) for c, d in p.items()}
                if m["target"] in v0:
                    q["star"]["v"] = np.array([v0[m["target"]]])
                flux = np.asarray(b.model.evaluate(q, b.ctx), float)
                key = _sim_key(m["frame"], m["ch"], o, m["p0"])
                if noise:
                    rng = np.random.default_rng([seed, zlib.crc32(key.encode())])
                    s = np.where(np.isfinite(b.sigma), b.sigma, 0.0)
                    flux = flux + rng.normal(0.0, 1.0, flux.size) * s
                out[key] = flux
        return out

    def _state_key(self, o, i):
        """The key of block i of order o in a saved state: (frame, channel),
        plus the sub-block index when traces are split."""
        m = self.meta[o][i]
        b = self.blocks[o][i]
        return b.key if m.get("nsub", 1) == 1 else (*b.key, m["sub"])

    def _state_span(self, o, i):
        """What block i of order o's saved parameters belong to: its pixel
        range (first, last) and whether its wavelength coefficients are in
        the sub-block's own coordinate (``blocks.local_wavelength``). A
        state key names another pixel range when ``split`` or
        ``max_pixels`` changed."""
        m = self.meta[o][i]
        local = m.get("nsub", 1) > 1 and bool(self.cfg.model.blocks.local_wavelength)
        return (int(m["p0"]), int(m["p1"]), local)

    def _load_correction(self, o, sol, grid, cgroup=ALL):
        """Start the learned iodine correction of order ``o`` (of correction
        group ``cgroup``) from an earlier run's ``templates.npz``
        (interpolated in ln wavelength onto this grid; zero outside the
        source range). A file learned per group gives each group the
        correction of the group with the same label; a group the file does
        not have takes the file's ungrouped correction, if any."""
        path = self.cfg.model.iodine.correction_file
        with np.load(path) as z:
            labels = (
                [str(x) for x in z["correction_group_labels"]]
                if ("correction_group_labels" in z.files)
                else []
            )
            infix = f"_c{labels.index(cgroup)}" if cgroup in labels else ""
            if cgroup != ALL and not infix:
                self.log.append(
                    ("", "", o, "correction_group_not_in_file", f"{cgroup}: ungrouped correction")
                )
            # one-star runs key by order, multi-star runs by 100 * order + target
            # (the correction is shared, so any target of the order will do)
            cands = [o] + [100 * o + t for t in range(100)]
            g = next((c for c in cands if f"o{c}{infix}_obsgrid_iodine.dtau" in z.files), o)
            kv, kg = f"o{g}{infix}_obs_iodine.dtau", f"o{g}{infix}_obsgrid_iodine.dtau"
            if kv not in z.files or kg not in z.files:
                why = "start at zero" if cgroup == ALL else f"{cgroup}: start at zero"
                self.log.append(("", "", o, "no_learned_correction", why))
                return
            v = np.asarray(z[kv], float)
            g0, gs, gn = z[kg]
        src = g0 + gs * np.arange(int(gn))
        sol.learned[o][("iodine", "dtau")] = np.interp(grid.lnlam, src, v, left=0.0, right=0.0)
        sol._sync()

    def _detector_map(self, ch, o, p0, p1):
        """The detector-frame map of a trace sliced to the block (a
        calibration product, ``calibrations.detector_map``); without one, a
        perfect detector (logged: no measured map exists yet)."""
        npx = p1 - p0 + 1
        path = self.cfg.calibrations.detector_map
        if path:
            if not hasattr(self, "_dmap"):
                z = np.load(path)
                self._dmap = {
                    (str(c), int(oo)): (np.asarray(dx, float), np.asarray(r, float))
                    for c, oo, dx, r in zip(
                        z["channel"], z["order"], z["dx"], z["response"], strict=True
                    )
                }
            row = self._dmap.get((ch, o))
            if row is not None:
                return {"dx": row[0][p0 : p1 + 2].copy(), "response": row[1][p0 : p1 + 1].copy()}
        self.log.append(("", ch, o, "detector_map_identity", "no measured map"))
        return DetectorMap.identity(npx)

    def _lsf(self, fr, ch, o, grid, p0, p1, pixel_mps=0.0):
        """LSF component and parameters of a block. ``lsf.point_sampled_
        calibration``: the calibration widths were measured with a model that
        point-samples the broadened spectrum at pixel centres; specfast
        averages over each pixel, which adds the pixel box (variance w^2 / 12,
        w the pixel width), so that variance is removed from the calibrated
        width."""
        m = self.cfg.model.lsf
        box = pixel_mps**2 / 12.0 if m.point_sampled_calibration else 0.0
        if m.model == "gaussian":
            s = self.cal.lsf_sigma.get(ch, o) if self.cal.lsf_sigma else None
            if s is None:
                return None, None
            s = float(np.sqrt(max(s * s - box, (0.5 * s) ** 2)))
            return GaussianLSF.for_grid(grid, 1.5 * s, nsigma=m.nsigma, name="lsf"), {
                "sigma": np.array([s])
            }
        row = self.cal.lsf_map.get(fr.mjd_mid, ch, o) if self.cal.lsf_map else None
        if row is None:
            return None, None
        basis, bstep = None, None
        illum = m.illumination
        if illum == "basis":
            if self.cal.lsf_basis is None:
                raise ValueError("lsf.illumination = basis needs calibrations.lsf_basis")
            basis, bstep = self.cal.lsf_basis.for_order(o), self.cal.lsf_basis.step_mps
        lsf = GaussHermiteLSF.for_grid(
            grid,
            1.4 * row[0],
            nsigma=m.nsigma,
            pixel_lo=float(p0),
            pixel_hi=float(p1),
            nnode=m.nnode,
            illumination=illum,
            basis=basis,
            basis_step_mps=bstep,
            hermite_orders=tuple(m.hermite_orders),
            illum_trend=m.illumination_trend,
            illum_along=m.illumination_along_order,
            illum_along_degree=m.illumination_along_degree,
            illum_centroid_free=m.illumination_centroid_free,
            gauss_offsets=tuple(m.gauss_offsets),
            gauss_width=m.gauss_width,
            slit_fraction=m.slit_fraction,
            x_lambda=float(
                (0.5 * (grid.lnlam[0] + grid.lnlam[-1]) - np.log(m.illumination_ref_angstrom)) / 0.1
            ),
            name="lsf",
        )
        row = row.copy()
        row[0] = float(np.sqrt(max(row[0] ** 2 - box, (0.5 * row[0]) ** 2)))
        p = {"map": row}
        if lsf.n_illum:
            p["illum"] = _illum_init(m, lsf.n_illum)
        return lsf, p

    # --------------------------------------------------------------- search
    def search(self, shifts=None, half_range=None, step=1.0, only_cold=False):
        """Coarse pixel shift per block (grid search, continuum profiled):
        around 0 over +-``half_range`` px, or around the given per-(frame,
        channel) shifts. Returns {(frame, ch): [(order, shift, dchi2)]}."""
        out = {}
        if not self.cfg.model.wavelength.fit_perturbation:
            return out  # wavelength held: nothing to search
        hr = self.cfg.model.wavelength.search_px if half_range is None else half_range
        for o in self.orders:
            for b, p in zip(self.blocks[o], self.params[o], strict=True):
                if only_cold and id(b) not in getattr(self, "cold", set()):
                    continue
                c0 = 0.0 if shifts is None else shifts.get(b.key, 0.0)
                s, gain = _shift_search(b, p, np.arange(c0 - hr, c0 + hr + 1e-9, step))
                if shifts is not None:
                    s, gain = _shift_search(b, p, np.arange(s - 1.0, s + 1.0 + 1e-9, 0.05))
                    _apply_shift(b, p, s)
                out.setdefault(b.key, []).append((o, float(s), float(gain)))
        if shifts is not None:
            for sol in self.solvers.values():
                sol._sync()
        return out

    # ------------------------------------------------------------------ fit
    def _shared_free(self, b):
        sh = []
        if "telluric" in [f.name for f in b.model.factors]:
            # only blocks that see water lines constrain the column
            tel = b.model.factor("telluric")
            lo, hi = b.model.grid.lnlam[0], b.model.grid.lnlam[-1]
            sel = (tel.lnlam >= lo) & (tel.lnlam <= hi)
            if np.any(sel) and float(np.max(tel.tau_water[sel])) > 1e-3:
                sh.append(("telluric", "water"))
        if isinstance(b.model.lsf, GaussHermiteLSF) and b.model.lsf.n_illum:
            sh.append(("lsf", "illum"))
        return sh

    def _companion_free(self, o, i, flat):
        """The companion's block-fit parameters: ``v2`` unless static, ``f``
        when fitted (none for a one-star target or a featureless block)."""
        comp = targets_of(self.cfg)[self.meta[o][i]["target"]].companion
        if comp is None or flat:
            return []
        free = [] if comp.static else [("star", "v2")]
        return free + ([("star", "f")] if comp.fit_fraction else [])

    def _companion_in_range(self, o, i, v2):
        """Whether the companion velocity ``v2`` [m/s] is inside its
        ``v_range_kms`` of ``rv_kms`` (the part its template is cut to)."""
        comp = targets_of(self.cfg)[self.meta[o][i]["target"]].companion
        return bool(np.isfinite(v2) and abs(v2 / 1e3 - comp.rv_kms) < comp.v_range_kms)

    @staticmethod
    def _companion_row(p, sol, free):
        """The companion's block results ({v2, sv2, f, sf}), None without one."""
        if "v2" not in p.get("star", {}):
            return None
        out = {}
        for name, key in (("v2", "v2"), ("f", "f")):
            if ("star", name) in free:
                val, sig = sol.value_sigma("star", name)
            else:
                val, sig = float(p["star"][name][0]), 0.0
            out[key], out["s" + key] = float(val), float(sig)
        return out

    def _local_free(self, p, flat=False):
        free = [lf for lf in LOCAL_FREE if lf[0] in p]
        if self.cfg.model.lsf.fit_map and flat and "lsf" in p:
            for name in ("map", "sigma"):
                if name in p["lsf"]:
                    free.append(("lsf", name))
        if not self.cfg.model.wavelength.fit_perturbation:
            free = [f for f in free if f != ("wavelength", "coeffs")]
        return free

    def seed_templates(self):
        """Cold start of ``infer`` targets: one template step before the
        first velocity fit. A flat start template carries no velocity
        information (fitting against it returns the start velocity with a
        zero error), so the data are first stacked at the provisional
        velocities the blocks start from (catalogue velocity; barycentric
        correction in the context). The step needs only each block's
        continuum level, fitted here from the start parameters with the
        velocity and everything else held. Templates loaded from a warm
        state are left alone. Returns the number of templates seeded."""
        targets = targets_of(self.cfg)
        warm = getattr(self, "warm_templates", set())
        n = 0
        steps: dict = {}
        for key, sol in self.solvers.items():
            o, t = key[:2]
            if targets[t].mode != "infer" or key in warm:
                continue
            for i in self.sol_index[key]:
                b, p = self.blocks[o][i], self.params[o][i]
                try:
                    s1 = fit_block_fast(
                        b.model,
                        b.data,
                        b.sigma,
                        b.ctx,
                        p,
                        [("continuum", "coeffs")],
                        max_iter=self.cfg.solver.max_iter_block,
                    )
                    p["continuum"] = s1.params["continuum"]
                except Exception as exc:  # noqa: BLE001
                    self.log.append((b.key[0], b.key[1], o, "seed_fit_error", repr(exc)))
            sol._sync()
            steps.setdefault(key[:3], []).append(sol)
        for (o, _, _), sols in steps.items():
            # one template per (order, target, template group)
            if len(sols) == 1:
                sols[0].template_step()
            else:
                pooled_template_step(sols, o)
            n += 1
        return n

    def fit(self, shared, cold=False, want_schur=True):
        water = shared.get("water", {})
        illum = shared.get("illum", {})
        illum_o = shared.get("illum_order", {})
        per_order = bool(self.cfg.model.lsf.illumination_per_order)
        rows, schur = [], {}
        for o in self.orders:
            for i, (b, p) in enumerate(zip(self.blocks[o], self.params[o], strict=True)):
                fname, ch = b.key
                if "telluric" in p and fname in water:
                    p["telluric"]["water"] = np.array([water[fname]])
                if "illum" in p.get("lsf", {}) and b.key in illum:
                    il = np.array(illum[b.key], float)
                    dl = illum_o.get((fname, ch, o))
                    p["lsf"]["illum"] = il if dl is None else il + dl
                flat = self.meta[o][i].get("flat", False)
                free = self._local_free(p, flat) + self._companion_free(o, i, flat)
                if flat:
                    free = [f for f in free if f != ("star", "v")]
                try:
                    if cold or id(b) in getattr(self, "cold", set()):
                        s1 = fit_block_fast(
                            b.model,
                            b.data,
                            b.sigma,
                            b.ctx,
                            p,
                            [f for f in free if f not in (("star", "v"), ("star", "v2"))],
                            max_iter=self.cfg.solver.max_iter_block,
                        )
                        p.update(s1.params)
                    sol = fit_block_fast(
                        b.model,
                        b.data,
                        b.sigma,
                        b.ctx,
                        p,
                        free,
                        max_iter=self.cfg.solver.max_iter_block,
                    )
                except Exception as exc:  # noqa: BLE001
                    self.log.append((fname, ch, o, "fit_error", repr(exc)))
                    rows.append((o, i, np.nan, np.inf, np.nan, 0, False, 0, np.nan, np.nan))
                    continue
                for c, d in sol.params.items():
                    p[c] = d
                v, sv = (np.nan, np.inf) if flat else sol.value_sigma("star", "v")
                extra = self._companion_row(p, sol, free)
                self.meta[o][i]["chi2r"] = float(sol.chi2 / max(sol.ndata, 1))
                m = sol.flux
                good = sol.rw != 0
                with np.errstate(divide="ignore", invalid="ignore"):
                    frac = float(np.sqrt(np.mean(((b.data - m) / m)[good] ** 2)))
                k = float(p["iodine"]["k"][0]) if "iodine" in p else np.nan
                cv = sol.converged and (flat or _velocity_informative(v, sv))
                if extra is not None and not self._companion_in_range(o, i, extra["v2"]):
                    cv = False
                    self.log.append((fname, ch, o, "companion_v_range", f"v2 {extra['v2']:.0f}"))
                row = (o, i, v, sv, sol.chi2, sol.ndata, cv, sol.niter, frac, k)
                rows.append(row if extra is None else (*row, extra))
                if want_schur:
                    for name, sh in (("water", ("telluric", "water")), ("illum", ("lsf", "illum"))):
                        if sh not in self._shared_free(b):
                            continue
                        try:
                            H, g, _, _ = schur_terms(b.model, p, b.ctx, b.data, b.sigma, free, [sh])
                        except Exception as exc:  # noqa: BLE001
                            self.log.append((fname, ch, o, f"schur_{name}_error", repr(exc)))
                            continue
                        gk = fname if name == "water" else b.key
                        acc = schur.setdefault(name, {}).setdefault(gk, [0.0, 0.0])
                        acc[0] = acc[0] + H
                        acc[1] = acc[1] + g
                        if name == "illum" and per_order:
                            acc = schur.setdefault("illum_o", {}).setdefault(
                                (fname, ch, o), [0.0, 0.0]
                            )
                            acc[0] = acc[0] + H
                            acc[1] = acc[1] + g
        for sol in self.solvers.values():
            sol._sync()
        self.cold = set()
        return rows, schur

    def keys(self):
        return {
            o: [
                (
                    b.key,
                    m["z_bary"],
                    m["group"],
                    m.get("flat", False),
                    m.get("sub", 0),
                    m.get("tgroup", ALL),
                    m.get("cgroup", ALL),
                )
                for b, m in zip(self.blocks[o], self.meta[o], strict=True)
            ]
            for o in self.orders
        }

    # ------------------------------------------------------------- template
    def template(self, block_v, zp_increment, omega=1.0, exclude=()):
        """Template (and learned observatory) step per order and target, with
        the block velocities and zero-point increments (per group) from the
        master. ``omega`` > 1 over-relaxes the template update (successive
        over-relaxation of the alternation: old + omega * (new - old)). The
        learned observed-frame corrections of an order are solved once from
        all its targets' normal equations."""
        stats = {}
        ex = set(map(tuple, exclude))
        targets = targets_of(self.cfg)
        steps: dict = {}  # (order, target, template group) -> solver keys
        for key, sol in self.solvers.items():
            o, t = key[:2]
            idx = self.sol_index[key]
            sol.excluded = {id(self.blocks[o][i]) for i in idx if (o, i) in ex}
            for j, i in enumerate(idx):
                b = self.blocks[o][i]
                if id(b) in sol.excluded:
                    continue
                e = b.model.ln_edges(sol.params[j], b.ctx)
                if not (np.all(np.isfinite(e)) and np.all(np.diff(e) > 0)):
                    # a wavelength solution gone astray (folded or NaN)
                    sol.excluded.add(id(b))
                    self.log.append((b.key[0], b.key[1], o, "bad_wavelength", "template step"))
            g = self.group(o, t)
            if sol.fixed_star:
                # tabulated template: no template step and no zero points; the
                # correction step linearizes at each block's own fit
                stats[self._stat_key(key)] = dict(dflux_rms=0.0, dobs_rms=0.0, zero_point=0.0)
                continue
            for j, i in enumerate(idx):
                v = block_v.get((o, i))
                if v is not None and np.isfinite(v):
                    sol.params[j]["star"]["v"] = np.array([v])
            # the group templates of a target share its zero points
            if g in zp_increment:
                sol.zero_point[o] += zp_increment[g][0]
                sol.zero_point_sigma[o] = zp_increment[g][1]
            sol._sync()
            steps.setdefault(key[:3], []).append(key)
        # the gauge reference group first (infer templates learned per group)
        order = sorted(steps, key=lambda k: k[2] != self.tref.get(k[:2]))
        for skey in order:
            o, t, tgl = skey
            keys = steps[skey]
            sols = [self.solvers[k] for k in keys]
            old = sols[0].flux[o].copy()
            if targets[t].mode not in ("flat", "fixed"):
                ref = self.tref.get((o, t))
                if targets[t].mode == "infer" and ref is not None and tgl != ref:
                    # tie this group's template to the reference group's: no
                    # shift between them (the group zero-point gauge)
                    rk = next(k for k in self.solvers if k[:3] == (o, t, ref))
                    for sol in sols:
                        sol.gauge_reference[o] = self.solvers[rk].flux[o].copy()
                if len(sols) == 1:
                    sols[0].template_step()
                else:
                    pooled_template_step(sols, o)
                if omega != 1.0:
                    for sol in sols:
                        sol.flux[o] = old + omega * (sol.flux[o] - old)
                        sol._sync()
            for k, sol in zip(keys, sols, strict=True):
                stats[self._stat_key(k)] = dict(
                    dflux_rms=float(np.sqrt(np.mean((sol.flux[o] - old) ** 2))),
                    dobs_rms=0.0,
                    zero_point=float(sol.zero_point[o]),
                )
        mi = self.cfg.model.iodine
        for o in self.orders:
            # one correction per (order, correction group), shared by every
            # target and template group of it
            cgs: dict = {}
            for key in self.solvers:
                if key[0] == o:
                    cgs.setdefault(key[3], []).append(key)
            for keys in cgs.values():
                sols = [self.solvers[k] for k in keys]
                if not sols[0].config.learn_observatory or not any(sols[0].learned[o]):
                    continue
                w = []
                for key, sol in zip(keys, sols, strict=True):
                    t = key[1]
                    c2 = [
                        self.meta[o][i].get("chi2r", np.nan)
                        for i in self.sol_index[key]
                        if id(self.blocks[o][i]) not in sol.excluded
                    ]
                    c2 = np.asarray(c2, float)
                    c2 = c2[np.isfinite(c2) & (c2 > 0)]
                    if mi.target_weighting == "chi2r" and targets[t].mode != "flat" and c2.size:
                        w.append(1.0 / float(np.median(c2)))
                    else:
                        w.append(1.0)
                res = pooled_observatory_step(sols, o, w)
                for key, sh, wt in zip(keys, res["share"], w, strict=True):
                    sk = self._stat_key(key)
                    stats[sk]["dobs_rms"] = res["rms_step"]
                    stats[sk]["obs_share"] = sh
                    stats[sk]["obs_weight"] = wt
        return stats

    # ------------------------------------------------------------ project
    def project(
        self,
        nseg,
        projection,
        segment_continuum=None,
        min_good=0.1,
        max_vif=1e4,
        shape_diag=False,
        shape_max_vif=1e4,
        shape_terms=None,
    ):
        rows = []
        for o in self.orders:
            for i, (b, p, m) in enumerate(
                zip(self.blocks[o], self.params[o], self.meta[o], strict=True)
            ):
                flat = m.get("flat", False)
                free = self._local_free(p, flat) + self._companion_free(o, i, flat)
                out = dict(order=o, index=i)
                lam = b.model.wavelength.evaluate(p["wavelength"], b.model.pixels[[0, -1]], b.ctx)
                out["l1"], out["l2"] = float(lam[0]), float(lam[1])
                try:
                    sol = fit_block_fast(b.model, b.data, b.sigma, b.ctx, p, free, max_iter=3)
                    out["cov_local"] = sol.cov
                    out["labels"] = sol.labels
                    if projection:
                        out["proj"] = project_block(
                            b.model,
                            p,
                            b.ctx,
                            b.data,
                            b.sigma,
                            free,
                            nseg=nseg,
                            segment_continuum=segment_continuum,
                            min_good_fraction=min_good,
                            max_vif=max_vif,
                        )
                except Exception as exc:  # noqa: BLE001
                    self.log.append((m["frame"], m["ch"], o, "project_error", repr(exc)))
                if shape_diag:
                    try:
                        out["shape_diag"] = project_shape(
                            b.model,
                            p,
                            b.ctx,
                            b.data,
                            b.sigma,
                            free,
                            terms=shape_terms or DIAG_TERMS,
                            max_vif=shape_max_vif,
                        )
                    except Exception as exc:  # noqa: BLE001
                        self.log.append((m["frame"], m["ch"], o, "shape_diag_error", repr(exc)))
                out["params"] = {
                    c: {
                        k: np.asarray(v).tolist()
                        for k, v in d.items()
                        if k not in ("flux", "dtau", "dtau_dry", "dtau_water")
                    }
                    for c, d in p.items()
                }
                rows.append(out)
        return rows

    def templates(self):
        """Learned templates and corrections, keyed by zero-point group (and,
        when learned per group, (zero-point group, template group,
        correction group))."""
        out = {}
        for key, sol in self.solvers.items():
            o, t, tgl, cgl = key
            okey = self.group(o, t) if (tgl, cgl) == (ALL, ALL) else (self.group(o, t), tgl, cgl)
            obs = dict(
                observatory={f"{a}.{b}": v for (a, b), v in sol.learned[o].items()},
                observatory_grid={
                    f"{a}.{b}": self._learned_grid(sol, o, (a, b)) for (a, b) in sol.learned[o]
                },
            )
            if sol.fixed_star:
                # only the learned observed-frame correction (no template)
                out[okey] = obs
                continue
            out[okey] = dict(
                grid=(sol.grids[o].ln_start, sol.grids[o].step, sol.grids[o].n),
                flux=sol.flux[o],
                sigma=sol.flux_sigma[o],
                prior=sol.prior[o],
                zero_point=sol.zero_point[o],
                zero_point_sigma=sol.zero_point_sigma[o],
                **obs,
            )
        return out

    def separability(self):
        """The template-separability check (:meth:`TemplateSolver.
        separability_report`) of every learned template solver: one row per
        (order, target, template group, correction group) with the
        barycentric spread, the separability at the LSF resolution and the
        widest separable scale."""
        rows = []
        targets = targets_of(self.cfg)
        for (o, t, tgl, cgl), sol in self.solvers.items():
            # featureless targets have no template to absorb anything
            if sol.fixed_star or targets[t].mode == "flat":
                continue
            # per solver: with template/correction groups, each solver's own
            # exposures are what separate its template from its correction
            r = sol.separability_report(warn=False)
            rows.append(
                dict(
                    order=o,
                    target=t,
                    template_group=str(tgl),
                    correction_group=str(cgl),
                    berv_std_kms=r.berv_std_kms,
                    berv_range_kms=r.berv_range_kms,
                    resolution_kms=r.resolution_kms,
                    separability=r.separability,
                    separable_scale_kms=r.separable_scale_kms,
                    berv_range_px=r.berv_range_px,
                    degenerate=bool(r.degenerate),
                    detector_degenerate=bool(r.detector_degenerate),
                    observatory_degenerate=bool(r.observatory_degenerate),
                )
            )
        return rows

    @staticmethod
    def _learned_grid(sol, o, term):
        for b, p in zip(sol.blocks, sol.params, strict=True):
            if b.order == o:
                f = b.model.factor(term[0])
                for name, grid, _ in f.learned_terms(p[f.name], b.ctx):
                    if name == term[1]:
                        return np.array([grid.ln_start, grid.step, grid.n], float)
        return np.zeros(3)

    def group_report(self):
        """Per order, what each group of a per-group learned term has to
        learn from: rows (order, kind, target, group, exposures, nights,
        BERV std and range [km/s], separability at the template resolution,
        widest separable scale [km/s], flat-target exposures). ``kind``
        ``template``: one target's template of a template group, separated
        from the observed-frame terms by that group's barycentric spread;
        ``correction``: the correction of a correction group, per target
        with a velocity (featureless targets constrain it directly)."""
        targets = targets_of(self.cfg)
        lon_of = {f.name: site_longitude(f.site) for f in self.frames}
        rows = []
        for o in self.orders:
            sels: dict = {}
            for key in self.solvers:
                if key[0] != o:
                    continue
                _, t, tgl, cgl = key
                if tgl != ALL:
                    sels.setdefault(("template", t, tgl), []).append(key)
                if cgl != ALL:
                    sels.setdefault(("correction", t, cgl), []).append(key)
            for (kind, t, label), keys in sels.items():
                sol = self.solvers[keys[0]]
                zb, night = {}, {}
                for k in keys:
                    for i in self.sol_index[k]:
                        m = self.meta[o][i]
                        zb.setdefault(m["frame"], m["z_bary"])
                        night.setdefault(
                            m["frame"],
                            int(np.floor(m["mjd"] + lon_of.get(m["frame"], 0.0) / 360.0 - 0.5)),
                        )
                flat = targets[t].mode == "flat"
                row = dict(
                    order=o,
                    kind=kind,
                    target=targets[t].star.name,
                    group=label,
                    exposures=len(zb),
                    nights=len(set(night.values())),
                    flat=flat,
                )
                if not flat:
                    res = sol.config.resolution_kms or 2.3548 * sol.lsf_sigma_kms()
                    rep = check_separability(
                        np.array(list(zb.values())),
                        res,
                        sol.pixel_kms(),
                        threshold=sol.config.min_separability,
                        warn=False,
                    )
                    row.update(
                        berv_std_kms=rep.berv_std_kms,
                        berv_range_kms=rep.berv_range_kms,
                        resolution_kms=rep.resolution_kms,
                        separability=rep.separability,
                        separable_scale_kms=rep.separable_scale_kms,
                        degenerate=rep.degenerate,
                    )
                rows.append(row)
        return rows

    def state(self):
        st = {}
        for o in self.orders:
            st[o] = dict(
                keys=[self._state_key(o, i) for i in range(len(self.blocks[o]))],
                spans=[self._state_span(o, i) for i in range(len(self.blocks[o]))],
                params=[
                    {
                        c: {k: np.asarray(v) for k, v in d.items() if k != "flux"}
                        for c, d in p.items()
                    }
                    for p in self.params[o]
                ],
            )
            st[o]["solvers"] = {
                self._state_solver_key(key): dict(
                    flux=sol.flux[o],
                    zp=sol.zero_point[o],
                    learned={k: v for k, v in sol.learned[o].items()},
                )
                for key, sol in self.solvers.items()
                if key[0] == o
            }
        return st

    def _legacy_trace(self, o, i, sto, j):
        """A whole-trace block warm-started from a state saved before spans:
        its coefficients are re-expressed from the saved run's window when
        ``solver.warm_start_buffer_angstrom`` gives one that differs from
        this run's; without it they are taken as they are (counted)."""
        m = self.meta[o][i]
        if m.get("nsub", 1) != 1:
            return
        coeffs = sto["params"][j].get("wavelength", {}).get("coeffs")
        if coeffs is None:
            return
        xc, half = self._saved_window(o, i, sto, j)
        if (xc, half) != (m["trace_xc"], m["trace_half"]):
            self._reexpress(o, i, np.asarray(coeffs, float), xc, half)

    def warm_legacy_window(self):
        """Blocks started from a saved trace whose window the state does not
        record and no ``solver.warm_start_buffer_angstrom`` gives (set by
        ``load_state``): this run's window was assumed."""
        return int(getattr(self, "legacy_window", 0))

    def warm_span_mismatch(self):
        """Blocks whose saved state had another pixel range or wavelength
        coordinate (set by ``load_state``)."""
        return int(getattr(self, "span_mismatch", 0))

    def illum_sizes(self):
        """Numbers of illumination coefficients of this worker's blocks
        (0: an LSF without an illumination kernel)."""
        return sorted(
            {
                int(getattr(b.model.lsf, "n_illum", 0) or 0)
                for o in self.orders
                for b in self.blocks[o]
            }
        )

    def load_state(self, st, drop_wavelength=False):
        """Warm start from a saved state; blocks without a saved state stay
        cold (``self.cold``) and get the wavelength search and the two-stage
        fit. ``drop_wavelength``: the state's wavelength coefficients belong
        to another wavelength model; every block keeps its start
        wavelength and is cold. With ``iodine.correction_file`` set, the
        state's learned iodine correction is ignored: the file's (set in the
        build) wins. Returns the number of cold blocks."""
        self.cold = set()
        self.warm_templates = set()
        self.span_mismatch = 0
        self.legacy_window = 0
        for o in self.orders:
            idx = {k: i for i, k in enumerate(st[o]["keys"])} if o in st else {}
            spans = st[o].get("spans") if o in st else None
            for i, (b, p) in enumerate(zip(self.blocks[o], self.params[o], strict=True)):
                j = idx.get(self._state_key(o, i))
                if j is not None and spans is not None:
                    if tuple(spans[j]) != self._state_span(o, i):
                        # same key, another pixel range or coordinate:
                        # its parameters do not apply (cold, searched)
                        self.span_mismatch += 1
                        j = None
                if j is None or drop_wavelength:
                    self.cold.add(id(b))
                if j is None:
                    if not drop_wavelength:
                        self._chunk_from_trace(o, i, st[o], idx)
                    continue
                for c, d in st[o]["params"][j].items():
                    if c == "wavelength" and drop_wavelength:
                        continue
                    if c in p:
                        for k, v in d.items():
                            if k in p[c] and np.shape(p[c][k]) == np.shape(v):
                                p[c][k] = np.array(v, float)
                if spans is None and not drop_wavelength:
                    self._legacy_trace(o, i, st[o], j)
            if o not in st:
                continue
            saved = st[o].get("solvers")
            if saved is None and "flux" in st[o]:  # one-star state of earlier versions
                saved = {
                    0: dict(flux=st[o]["flux"], zp=st[o]["zp"], learned=st[o].get("learned", {}))
                }
            saved = saved or {}
            for key, sol in self.solvers.items():
                if key[0] != o:
                    continue
                # a group's own saved state, else the target's ungrouped one
                # (a run learned per group warm-started from a global run)
                d = saved.get(self._state_solver_key(key), saved.get(key[1]))
                if d is None:
                    continue
                if sol.flux[o].shape == d["flux"].shape:
                    sol.flux[o] = np.array(d["flux"])
                    sol.zero_point[o] = float(d["zp"])
                    self.warm_templates.add(key)
                for k, v in d.get("learned", {}).items():
                    if k == ("iodine", "dtau") and self.cfg.model.iodine.correction_file:
                        # an explicit correction file wins over the warm
                        # state's learned correction (set in the build)
                        self.log.append(("", "", o, "warm_correction_ignored", "correction_file"))
                        continue
                    if k in sol.learned[o] and sol.learned[o][k].shape == v.shape:
                        sol.learned[o][k] = np.array(v)
                sol._sync()
        return len(self.cold)


def _sub_edges(p0, p1, nsub):
    """Pixel edges of ``nsub`` equal sub-blocks of the window p0..p1
    (sub-block k is edges[k] .. edges[k + 1] - 1; the same split as the
    projection's segments)."""
    return p0 + np.linspace(0, p1 - p0 + 1, nsub + 1).astype(int)


def _sub_grid(grid: LnGrid, lam_lo: float, lam_hi: float, margin_kms: float) -> LnGrid:
    """The slice of ``grid`` covering [lam_lo, lam_hi] plus a margin (same
    step and phase)."""
    m = margin_kms / C_KMS
    i0 = max(0, int(np.floor((np.log(lam_lo) - m - grid.ln_start) / grid.step)))
    i1 = min(grid.n - 1, int(np.ceil((np.log(lam_hi) + m - grid.ln_start) / grid.step)))
    return LnGrid(ln_start=grid.ln_start + i0 * grid.step, step=grid.step, n=i1 - i0 + 1)


def _extra_excluded(cfg, date, ch):
    for w in cfg.extra_excluded:
        a = datetime.date.fromisoformat(str(w["start"]))
        b = datetime.date.fromisoformat(str(w["end"]))
        if a <= date <= b and (not w.get("channels") or ch in w["channels"]):
            return True
    return False


def _shift_search(b: Block, p, shifts):
    """Best pixel shift of the block's wavelength solution on a grid of
    shifts (continuum profiled by linear least squares)."""
    m = b.model
    fine = m.fine_spectrum(p, b.ctx)
    ks, _ = m.node_kernels(p, b.ctx)
    bb = convolve(fine, ks[len(ks) // 2])
    w = np.where(np.isfinite(b.sigma), 1.0 / b.sigma, 0.0)
    good = w > 0
    t = (m.pixels - m.continuum.x_center) / m.continuum.x_scale
    basis = np.stack([t**j for j in range(m.continuum.degree + 1)], axis=1)
    edges = m.sample_positions(p)
    best, bchi, chis = 0.0, np.inf, []
    lo, hi = m.grid.lnlam[1], m.grid.lnlam[-2]
    for s in shifts:
        le = np.log(m.wavelength.evaluate(p["wavelength"], edges + s, b.ctx))
        if le[0] < lo or le[-1] > hi:
            chis.append(np.inf)
            continue
        u = m.bin(bb, le)
        X = basis * u[:, None]
        coef, *_ = np.linalg.lstsq(X[good] * w[good, None], b.data[good] * w[good], rcond=None)
        r = (b.data - X @ coef) * w
        c = float(r[good] @ r[good])
        chis.append(c)
        if c < bchi:
            best, bchi = float(s), c
    chis = np.array(chis)
    fin = chis[np.isfinite(chis)]
    gain = float(np.median(fin) - bchi) if fin.size else 0.0
    return best, gain


def _apply_shift(b: Block, p, s):
    """Move the block's wavelength perturbation so lambda(p) -> lambda(p + s)
    (and reset the continuum level)."""
    m = b.model
    w = m.wavelength
    lam_s = w.evaluate(p["wavelength"], m.pixels + s, b.ctx)
    t = w.scaled(m.pixels)
    target = lam_s - w.base_curve(w.distorted(m.pixels))
    p["wavelength"]["coeffs"] = np.polynomial.polynomial.polyfit(t, target, w.degree)


# --------------------------------------------------------------- processes
def _worker_main(conn, cfg, ins, frames, orders, wave_era=None):
    log: list = []
    try:
        w = OrderWorker(cfg, ins, frames, orders, log, wave_era)
        w.build()
        skips = Counter(row[3] for row in log)
        conn.send(("ok", (sum(len(v) for v in w.blocks.values()), skips)))
    except Exception:  # noqa: BLE001
        conn.send(("error", traceback.format_exc()))
        return
    while True:
        cmd, payload = conn.recv()
        if cmd == "stop":
            conn.send(("ok", log))
            return
        try:
            fn = getattr(w, cmd)
            res = fn(**payload)
            conn.send(("ok", res))
        except Exception:  # noqa: BLE001
            conn.send(("error", traceback.format_exc()))


class _Pool:
    def __init__(self, cfg, ins, frames, order_sets, wave_era=None):
        ctx = mp.get_context("fork")
        self.procs, self.conns = [], []
        for orders in order_sets:
            a, b = ctx.Pipe()
            pr = ctx.Process(
                target=_worker_main, args=(b, cfg, ins, frames, orders, wave_era), daemon=True
            )
            pr.start()
            # only the child may hold the child's end: then a worker that dies
            # (killed, out of memory) reads as EOF here instead of a hang
            b.close()
            self.procs.append(pr)
            self.conns.append(a)
        self.nblocks = 0
        #: Build-time log reasons over all workers (traces or blocks not built).
        self.build_log: Counter = Counter()
        for i in range(len(self.conns)):
            st, res = self._recv(i)
            if st != "ok":
                self.close()
                raise RuntimeError(f"worker failed to build:\n{res}")
            self.nblocks += res[0]
            self.build_log.update(res[1])

    def _recv(self, i):
        """One reply from worker ``i``; a dead worker becomes an error reply."""
        try:
            return self.conns[i].recv()
        except (EOFError, OSError) as e:
            self.procs[i].join(timeout=5)
            return (
                "error",
                f"worker {i} died (exit code {self.procs[i].exitcode}; "
                f"{type(e).__name__}): killed, e.g. out of memory?",
            )

    def call(self, cmd, **payload):
        sent = []
        for i, c in enumerate(self.conns):
            try:
                c.send((cmd, payload))
                sent.append(i)
            except OSError:
                pass
        # read every worker's reply before raising, so no stale reply is left
        # in a pipe for close() (or a later call) to misread
        replies = {i: self._recv(i) for i in sent}
        errors = [f"worker {i}: {res}" for i, (st, res) in replies.items() if st != "ok"] + [
            f"worker {i}: pipe closed" for i in range(len(self.conns)) if i not in replies
        ]
        if errors:
            raise RuntimeError(f"worker {cmd} failed:\n" + "\n".join(errors))
        return [replies[i][1] for i in range(len(self.conns))]

    def close(self):
        """Stop the workers and return their logs. Never raises: it runs in
        ``finally`` blocks, where an error would mask the original one."""
        logs = []
        for i, c in enumerate(self.conns):
            try:
                c.send(("stop", {}))
                st, res = self._recv(i)
                if st == "ok" and isinstance(res, list):
                    logs.extend(res)
            except Exception:  # noqa: BLE001
                pass
        for p in self.procs:
            p.join(timeout=30)
            if p.is_alive():
                p.terminate()
        return logs


# ---------------------------------------------------------- shared steps
def _illum_init(lsf_cfg, n: int) -> np.ndarray:
    """Starting illumination coefficients (``illumination_init``, else zero)."""
    if lsf_cfg.illumination_init is None:
        return np.zeros(n)
    return np.resize(np.array(lsf_cfg.illumination_init, float), n)


def _shared_update(cfg, shared, schur, frames_era, hyper):
    """One Gauss-Newton step of each shared parameter group with its prior;
    updates the hierarchical illumination prior. Returns change summary."""
    out = {}
    if "water" in schur:
        dmax = 0.0
        nclip = 0
        for fname, (H, g) in schur["water"].items():
            H = np.atleast_2d(H)
            if H[0, 0] <= 0:
                continue
            # weak prior N(1, water_prior_sigma) in atlas units
            w0 = shared["water"].get(fname, 1.0)
            pw = 1.0 / cfg.model.telluric.water_prior_sigma**2
            d = float((np.atleast_1d(g)[0] - pw * (w0 - 1.0)) / (H[0, 0] + pw))
            lim = max(0.5, w0)  # at most a doubling per sweep
            d = float(np.clip(d, -lim, lim))
            shared["water"][fname] = max(shared["water"].get(fname, 1.0) + d, 0.0)
            dmax = max(dmax, abs(d))
            nclip += int(abs(d) >= lim)
        out["water_max_step"] = dmax
        out["water_clipped"] = nclip
    if "illum" in schur:
        lsf = cfg.model.lsf
        steps = []
        by_frame: dict = {}
        for k in schur.get("illum_o", {}) if lsf.illumination_per_order else ():
            by_frame.setdefault(k[:2], []).append(k)
        order_hyper = hyper.setdefault("_order", {})
        for key, (H, g) in schur["illum"].items():
            H = np.atleast_2d(H)
            n = H.shape[0]
            phi = np.asarray(shared["illum"].get(key, _illum_init(lsf, n)), float)
            grp = (key[1], frames_era.get(key[0], 0))
            mu, tau = hyper.get(
                grp, (_illum_init(lsf, n), np.resize(np.array(lsf.tau_init, float), n))
            )
            P = (
                np.diag(1.0 / np.maximum(tau, lsf.tau_floor) ** 2)
                if lsf.hierarchical
                else np.zeros((n, n))
            )
            free = np.ones(n, bool)
            free[[i for i in lsf.illumination_hold if i < n]] = False
            lim = lsf.illumination_max_step
            if lim is None:
                lim = 3.0 if lsf.illumination == "basis" else 0.05
            okeys = [
                k
                for k in by_frame.get(key, [])
                if np.atleast_2d(schur["illum_o"][k][0]).shape[0] == n
            ]
            if okeys:
                d, var = _illum_joint_step(
                    shared,
                    schur["illum_o"],
                    key,
                    okeys,
                    H,
                    g,
                    phi,
                    mu,
                    P,
                    free,
                    n,
                    lsf,
                    order_hyper,
                    lim,
                )
                if d is None:
                    continue
            else:
                d = np.zeros(n)
                try:
                    A = (H + P)[np.ix_(free, free)]
                    d[free] = np.linalg.solve(A, (np.atleast_1d(g) - P @ (phi - mu))[free])
                except np.linalg.LinAlgError:
                    continue
                d = np.clip(d, -lim, lim)
                try:
                    var = np.diag(np.linalg.inv(H + P))
                except np.linalg.LinAlgError:
                    var = None
            shared["illum"][key] = phi + d
            if var is not None:
                shared.setdefault("illum_var", {})[key] = var
            steps.append(np.max(np.abs(d)))
        out["illum_max_step"] = float(max(steps)) if steps else 0.0
        if not lsf.exposure_common:
            # per-channel kernels only: remove each exposure's channel mean
            byexp: dict = {}
            for key in shared["illum"]:
                byexp.setdefault(key[0], []).append(key)
            for keys in byexp.values():
                m = np.mean([shared["illum"][k] for k in keys], axis=0)
                for k in keys:
                    shared["illum"][k] = shared["illum"][k] - m
        if lsf.hierarchical:
            if by_frame:
                out["illum_order_hyper"] = _illum_order_em(shared, order_hyper, lsf)
            groups = {}
            for key, phi in shared["illum"].items():
                grp = (key[1], frames_era.get(key[0], 0))
                groups.setdefault(grp, []).append((phi, shared.get("illum_var", {}).get(key)))
            for grp, items in groups.items():
                P_ = np.array([x[0] for x in items])
                V_ = np.array([x[1] if x[1] is not None else np.zeros(P_.shape[1]) for x in items])
                if len(items) < 3:
                    continue
                # EM update of the hierarchical normal prior: mean and
                # variance of the posterior means plus their posterior
                # variances (never collapses below what the data support)
                mu = P_.mean(axis=0)
                var = np.maximum(((P_ - mu) ** 2 + V_).mean(axis=0), lsf.tau_floor**2)
                hyper[grp] = (mu, np.sqrt(var))
            out["illum_hyper"] = {
                f"{g[0]}/era{g[1]}": [np.round(h[0], 4).tolist(), np.round(h[1], 4).tolist()]
                for g, h in hyper.items()
                if g != "_order"
            }
    return out


def _illum_joint_step(shared, schur_o, key, okeys, H, g, phi, mu, P, free, n, lsf, oh, lim):
    """Joint Gauss-Newton step of an exposure's illumination kernel and its
    per-order offsets (``lsf.illumination_per_order``). The offset of order
    o has the prior N(nu_o, tau_o^2) (``oh``: learned per-order means and
    per-coefficient widths). Returns (step of the kernel, its marginal
    variance); the offsets are updated in ``shared["illum_order"]``."""
    S = np.array(sorted(i for i in lsf.illumination_per_order if i < n and free[i]), int)
    fi = np.flatnonzero(free)
    nf, m, no = fi.size, S.size, len(okeys)
    store = shared.setdefault("illum_order", {})
    tau = np.resize(np.asarray(oh.get("tau", [lsf.tau_order_init]), float), n)
    Q = np.diag(1.0 / np.maximum(tau[S], lsf.tau_floor) ** 2)
    N = nf + m * no
    A = np.zeros((N, N))
    b = np.zeros(N)
    A[:nf, :nf] = (H + P)[np.ix_(fi, fi)]
    b[:nf] = (np.atleast_1d(g) - P @ (phi - mu))[fi]
    for j, k in enumerate(okeys):
        Ho, go = np.atleast_2d(schur_o[k][0]), np.atleast_1d(schur_o[k][1])
        sl = slice(nf + j * m, nf + (j + 1) * m)
        dl = store.get(k, np.zeros(n))
        nu = oh.get("nu", {}).get(k[1:], np.zeros(n))
        A[:nf, sl] = Ho[np.ix_(fi, S)]
        A[sl, :nf] = Ho[np.ix_(S, fi)]
        A[sl, sl] = Ho[np.ix_(S, S)] + Q
        b[sl] = go[S] - Q @ (dl[S] - nu[S])
    try:
        x = np.linalg.solve(A, b)
        Ainv_diag = np.diag(np.linalg.inv(A))
    except np.linalg.LinAlgError:
        return None, None
    x = np.clip(x, -lim, lim)
    d = np.zeros(n)
    d[fi] = x[:nf]
    var = np.zeros(n)
    var[fi] = Ainv_diag[:nf]
    ovar = shared.setdefault("illum_order_var", {})
    for j, k in enumerate(okeys):
        sl = slice(nf + j * m, nf + (j + 1) * m)
        dl = np.array(store.get(k, np.zeros(n)), float)
        dl[S] += x[sl]
        store[k] = dl
        v = np.zeros(n)
        v[S] = Ainv_diag[sl]
        ovar[k] = v
    return d, var


def _illum_order_em(shared, oh, lsf):
    """EM update of the per-order offset prior: per (channel, order) mean
    over the exposures (centred over the orders of each channel) and one
    width per coefficient over all offsets."""
    store = shared.get("illum_order", {})
    if len(store) < 3:
        return None
    var = shared.get("illum_order_var", {})
    by_co: dict = {}
    for k in store:
        by_co.setdefault(k[1:], []).append(k)
    nu = {co: np.mean([store[k] for k in ks], axis=0) for co, ks in by_co.items()}
    by_ch: dict = {}
    for co in nu:
        by_ch.setdefault(co[0], []).append(co)
    for cos in by_ch.values():
        c = np.mean([nu[co] for co in cos], axis=0)
        for co in cos:
            nu[co] = nu[co] - c
    r2 = [(store[k] - nu[k[1:]]) ** 2 + var.get(k, np.zeros_like(store[k])) for k in store]
    tau = np.sqrt(np.maximum(np.mean(r2, axis=0), lsf.tau_floor**2))
    oh["nu"], oh["tau"] = nu, tau
    return np.round(tau, 4).tolist()


def _legendre(x, deg):
    return np.stack(
        [np.polynomial.legendre.legval(x, np.eye(deg + 1)[k]) for k in range(1, deg + 1)], axis=1
    )


def _group_offsets(off, per_chunk: bool) -> dict:
    """Zero-point increments per zero-point group from the fitted offsets:
    the offsets themselves, or with per-chunk keys (``group * 1000 + sub``)
    their inverse-variance mean over a group's chunks (the template's zero
    point is per group; the chunk-to-chunk part stays with the chunks)."""
    if not per_chunk:
        return {int(o): (d, s) for o, (d, s) in off.items()}
    acc: dict = {}
    for z, (d, s) in off.items():
        a = acc.setdefault(int(z) // 1000, [0.0, 0.0])
        a[0] += d / s**2
        a[1] += 1.0 / s**2
    return {g: (a[0] / a[1], float(1.0 / np.sqrt(a[1]))) for g, a in acc.items()}


def _chunk_outliers(off, tol: float) -> set:
    """Chunk zero-point keys (``group * 1000 + sub``) whose offset is more
    than ``tol`` from the median offset of its group's chunks. The median
    is not pulled by the outlier (an inverse-variance mean including it
    was: with two chunks both or neither went). Groups of fewer than three
    chunks are never cut: two that disagree cannot say which is off."""
    by: dict = {}
    for z, (d, _) in off.items():
        by.setdefault(int(z) // 1000, []).append((z, d))
    bad = set()
    for rows in by.values():
        if len(rows) < 3:
            continue
        med = float(np.median([d for _, d in rows]))
        bad |= {z for z, d in rows if abs(d - med) > tol}
    return bad


def _berv_pattern(cfg, bl, vel, off):
    """Per-order smooth function of BERV on block residuals (per-(channel,
    order) constants profiled), with its mean over orders at each exposure
    removed. Returns f per block row index (m/s) and coefficients."""
    bp = cfg.model.berv_pattern
    f = np.zeros(len(bl["v"]))
    coefs = {}
    ok = np.isfinite(bl["v"]) & np.isfinite(bl["sv"]) & (bl["sv"] > 0)
    vk = np.array([vel[k][0] if k in vel else np.nan for k in bl["key"]])
    dlt = np.array([off.get(z, (0.0, 0.0))[0] for z in bl.get("zkey", bl["order"])])
    r = bl["v"] - vk - dlt
    x = np.clip(bl["berv_kms"] / bp.scale_kms, -1.5, 1.5)
    for o in np.unique(bl["order"]):
        s = ok & (bl["order"] == o) & np.isfinite(r)
        if s.sum() < 20:
            continue
        chs = sorted(set(bl["ch"][s]))
        X = np.concatenate(
            [
                np.stack([(bl["ch"][s] == c).astype(float) for c in chs], 1),
                _legendre(x[s], bp.degree),
            ],
            axis=1,
        )
        w = 1.0 / bl["sv"][s] ** 2
        A = X.T @ (X * w[:, None])
        c = np.linalg.solve(A + 1e-9 * np.eye(A.shape[0]), X.T @ (w * r[s]))
        cb = c[len(chs) :]
        coefs[int(o)] = cb.tolist()
        so = bl["order"] == o
        f[so] = _legendre(x[so], bp.degree) @ cb
    # remove the per-exposure weighted mean over orders (belongs to v_key)
    w = np.where(ok, 1.0 / np.where(ok, bl["sv"], 1.0) ** 2, 0.0)
    keys = {k: i for i, k in enumerate(dict.fromkeys(bl["key"]))}
    ki = np.array([keys[k] for k in bl["key"]])
    num = np.bincount(ki, w * f, len(keys))
    den = np.bincount(ki, w, len(keys))
    f = f - (num / np.where(den > 0, den, 1.0))[ki]
    return f, coefs


#: Velocity error [m/s] below which an (exposure, channel) velocity counts as
#: well measured for the sweep-to-sweep convergence statistics.
DV_ERROR_MPS = 20.0
#: Fewer well-measured velocities than this (or than all candidates): the
#: statistics use the better-measured half instead (faint stars).
DV_MIN_N = 10


def _velocity_informative(v: float, sv: float) -> bool:
    """A block fit carries velocity information: ``v`` finite and below c,
    its error positive, finite and below c. The fitter reports a fit
    "converged" when no step lowers chi2, which also happens when the
    velocity has run off the template grid (the model is then flat in v and
    the error zero or enormous); such a block is not converged."""
    return bool(np.isfinite(v) and abs(v) < C_MPS and np.isfinite(sv) and 0.0 < sv < C_MPS)


def _sweep_change(prev: dict, vel: dict, gated, prev_gated) -> dict:
    """Velocity change between two sweeps, over the well-measured
    (exposure, channel) velocities: error (inflated by the block scatter)
    under ``DV_ERROR_MPS``, gated in neither sweep, the median change
    removed. When fewer than ``DV_MIN_N`` qualify (a faint star with no
    channel that good), the threshold becomes the median error of the
    candidates, so the better half is used; ``dv_threshold_mps`` records it.
    No candidates: only ``n_dv = 0``; without ``dv_p95`` the sweep does not
    count as converged."""
    cand = [
        k
        for k in set(prev) & set(vel)
        if k not in gated
        and k not in prev_gated
        and np.isfinite(vel[k][0])
        and np.isfinite(vel[k][1])
        and np.isfinite(prev[k][0])
    ]
    thr = DV_ERROR_MPS
    common = sorted(k for k in cand if vel[k][1] < thr)
    if len(common) < min(DV_MIN_N, len(cand)):
        thr = float(np.median([vel[k][1] for k in cand]))
        common = sorted(k for k in cand if vel[k][1] <= thr)
    out = {"n_dv": len(common), "dv_threshold_mps": thr}
    if not common:
        return out
    dv = np.array([vel[k][0] - prev[k][0] for k in common])
    dv = dv - np.median(dv)
    out.update(
        dv_max=float(np.max(np.abs(dv))),
        dv_p95=float(np.percentile(np.abs(dv), 95)),
        dv_med=float(np.median(np.abs(dv))),
        dv_rms=float(np.sqrt(np.mean(dv**2))),
    )
    return out


def _usable(key, vel, gated) -> bool:
    return key in vel and key not in gated


def iodine_check(bl, ok, assumed, kmin) -> dict:
    """Channels of frames whose gas-cell state is assumed, not measured
    (``assumed``: frame names; header ``gas_cell_state_assumed``), whose own
    spectrum contradicts "cell in": the median fitted iodine strength ``k``
    over the channel's usable blocks (``ok``) is below ``kmin`` (about 1 with
    the cell in, 0 with it out), or no block fitted one. {key: reason}; empty
    when nothing is assumed or ``kmin`` <= 0."""
    if not assumed or kmin <= 0:
        return {}
    ks: dict = {}
    for j in np.where(ok)[0]:
        key = bl["key"][j]
        if key[0] in assumed:
            ks.setdefault(key, []).append(bl["k"][j])
    bad = {}
    for key, v in ks.items():
        v = np.asarray(v, float)
        v = v[np.isfinite(v)]
        if v.size == 0:
            bad[key] = "iodine check: no fitted iodine strength (cell state assumed)"
            continue
        m = float(np.median(v))
        if m < kmin:
            bad[key] = f"iodine k {m:.3g} < {kmin:g} (cell state assumed in)"
    return bad


def channel_gate(vel, solver, nblocks=None) -> dict:
    """(exposure, channel) velocities kept out of the convergence metric and
    the template step, as {key: reason}. ``vel``: {(frame, channel): (v,
    error)} with the errors inflated by the block scatter
    (:func:`~specfast.doppler.template.scatter_inflated`).

    - ``error``: the error is more than ``solver.channel_max_err_factor``
      times the median error (a starved trace whose blocks scatter);
    - ``channel_differential``: the velocity minus the median of its
      exposure's channels deviates from that channel's median difference
      over all exposures by more than ``solver.channel_max_dev_sigma`` times
      (robust spread of those differences, 1.4826 MAD) combined in
      quadrature with its own error. Needs an exposure with two channels or
      more and a channel seen in three exposures or more; with two channels
      an inconsistent pair gates both;
    - ``blocks``: the velocity rests on fewer than
      ``solver.channel_min_block_frac`` times the median number of usable
      blocks of that channel's velocities (``nblocks``: {key: count}; not
      applied without it). A velocity from one or two blocks has no
      block scatter to inflate its error, and a shared failure (all
      channels of an exposure equally wrong) escapes the differential test.
    """
    gated: dict = {}
    if not vel:
        return gated
    fb = solver.channel_min_block_frac
    if fb > 0 and nblocks:
        bych: dict = {}
        for k in vel:
            bych.setdefault(k[1], []).append(nblocks.get(k, 0))
        for k in vel:
            nmin = fb * float(np.median(bych[k[1]]))
            n = nblocks.get(k, 0)
            if n < nmin:
                gated[k] = f"blocks {n} < {fb:g} x median {nmin / fb:.3g}"
    fe = solver.channel_max_err_factor
    if fe > 0:
        med = float(np.median([s for _, s in vel.values()]))
        for k, (_, s) in vel.items():
            if not np.isfinite(s) or s > fe * med:
                gated[k] = f"error {s:.3g} > {fe:g} x median {med:.3g} m/s"
    fd = solver.channel_max_dev_sigma
    if fd > 0:
        byexp: dict = {}
        for (f, ch), (v, _) in vel.items():
            if np.isfinite(v):
                byexp.setdefault(f, {})[ch] = v
        diff: dict = {}
        for f, chs in byexp.items():
            if len(chs) >= 2:
                m = float(np.median(list(chs.values())))
                for ch, v in chs.items():
                    diff.setdefault(ch, []).append(((f, ch), v - m))
        for items in diff.values():
            if len(items) < 3:
                continue
            x = np.array([d for _, d in items])
            c = float(np.median(x))
            spread = 1.4826 * float(np.median(np.abs(x - c)))
            for k, d in items:
                tol = fd * float(np.hypot(spread, vel[k][1]))
                if abs(d - c) > tol and k not in gated:
                    gated[k] = (
                        f"channel differential {d - c:+.3g} m/s beyond {tol:.3g} ({fd:g} sigma)"
                    )
    return gated


@dataclass
class ExposureVelocities:
    """The (exposure, channel) velocities of one set of block fits, as the
    engine combines and gates them (:func:`exposure_velocities`)."""

    #: {(frame, channel): (v, error)}, errors inflated by the block scatter
    #: (the ``v`` / ``v_err`` of ``exposures.fits``).
    vel: dict
    #: The same before inflation (``v_err_formal``).
    formal: dict
    #: {(frame, channel): (number of blocks, chi2_r of their velocities)}.
    scatter: dict
    #: Zero-point offsets {zero-point key: (offset, error)} [m/s].
    offsets: dict
    #: Gated (exposure, channel) velocities {key: reason}, iodine check
    #: included; and the iodine check's alone.
    gated: dict
    iodine_gated: dict
    #: Blocks used (after every block cut).
    ok: np.ndarray
    #: Chunk zero-point keys dropped as outliers (``local_wavelength``).
    dropped_chunks: set
    #: BERV pattern per block [m/s] and its coefficients (None: off).
    berv_pattern: np.ndarray | None = None
    berv_coefficients: dict | None = None


def exposure_velocities(bl: dict, cfg: DopplerRunConfig, assumed_gas=()) -> ExposureVelocities:
    """Combine and gate block velocities into (exposure, channel) velocities,
    exactly as each sweep of :func:`run` does: the block cuts (finite,
    0 < error < 1e3 m/s, converged, ``frac_rms`` <= ``template_max_frac_rms``,
    within ``template_max_dev_mps`` of its zero-point group's median),
    the combination with per-group zero points (chunk outliers dropped and
    the BERV pattern removed when configured), the scatter inflation of
    the errors, :func:`channel_gate` and :func:`iodine_check`.

    ``bl``: a block table (``_block_table``, or :func:`block_table_from_fits`
    for a saved ``blocks.fits``); its ``zkey`` (and with the BERV pattern
    ``v_berv_corr``) column is set here. ``assumed_gas``: frame names whose
    gas-cell state is assumed (``exposures.fits`` ``gas_cell_assumed``).
    Raises RuntimeError when no block passes."""
    sv_ = cfg.solver
    ok = np.isfinite(bl["v"]) & np.isfinite(bl["sv"]) & (bl["sv"] > 0) & (bl["sv"] < 1e3)
    ok &= bl["conv"] & (bl["frac"] <= sv_.template_max_frac_rms)
    if not ok.any():
        raise RuntimeError(_gate_failure(bl, sv_.template_max_frac_rms))
    # zero-point keys: per order, or per chunk when each chunk has
    # its own wavelength solution (its own velocity zero point)
    sub_zp = cfg.model.blocks.local_wavelength
    bl["zkey"] = bl["group"] * 1000 + bl["sub"] if sub_zp else bl["group"]
    # outlying blocks (failed fits, wrong minima): more than the
    # tolerance from their zero-point group's median velocity
    for o in np.unique(bl["zkey"]):
        so = ok & (bl["zkey"] == o)
        if so.any():
            med = np.median(bl["v"][so])
            ok &= ~((bl["zkey"] == o) & (np.abs(bl["v"] - med) > sv_.template_max_dev_mps))
    if not ok.any():
        raise RuntimeError(_gate_failure(bl, sv_.template_max_frac_rms))

    def comb(v):
        return combine_velocities(
            v[ok],
            bl["sv"][ok],
            [bl["key"][i] for i in np.where(ok)[0]],
            bl["zkey"][ok],
            fit_offsets=True,
        )

    vel, off = comb(bl["v"])
    bad: set = set()
    if sub_zp:
        # chunks whose zero point is far from their group's (a chunk
        # wavelength solution gone astray): out, and combine again
        bad = _chunk_outliers(off, sv_.template_max_dev_mps)
        if bad:
            ok &= ~np.isin(bl["zkey"], list(bad))
            if not ok.any():
                raise RuntimeError(_gate_failure(bl, sv_.template_max_frac_rms))
            vel, off = comb(bl["v"])
    f_berv, bcoef = None, None
    if cfg.model.berv_pattern.enabled:
        f_berv, bcoef = _berv_pattern(cfg, bl, vel, off)
        bl["v_berv_corr"] = bl["v"] - f_berv
        vel, off = comb(bl["v_berv_corr"])
    # errors that reflect the block-to-block scatter, and the channel
    # consistency gate (convergence metric and template step)
    vb = bl["v_berv_corr"] if f_berv is not None else bl["v"]
    scat = velocity_scatter(
        vb[ok],
        bl["sv"][ok],
        [bl["key"][i] for i in np.where(ok)[0]],
        bl["zkey"][ok],
        vel,
        off,
    )
    vel_formal = vel
    vel = scatter_inflated(vel, scat)
    nb_key = Counter(bl["key"][i] for i in np.where(ok)[0])
    gated = channel_gate(vel, sv_, nb_key)
    i2_bad = iodine_check(bl, ok, set(assumed_gas), sv_.assumed_gas_cell_min_k)
    for k, why in i2_bad.items():
        gated.setdefault(k, why)
    return ExposureVelocities(
        vel=vel,
        formal=vel_formal,
        scatter=scat,
        offsets=off,
        gated=gated,
        iodine_gated=i2_bad,
        ok=ok,
        dropped_chunks=bad,
        berv_pattern=f_berv,
        berv_coefficients=bcoef,
    )


def block_table_from_fits(blocks, cfg: DopplerRunConfig) -> dict:
    """The block table :func:`exposure_velocities` needs, rebuilt from a
    run's ``blocks.fits`` (a path or an astropy Table) and its run
    configuration (for the zero-point groups: the order, or ``100 * order
    + target index`` in a multi-star run). Row order is kept."""
    from astropy.table import Table

    t = blocks if isinstance(blocks, Table) else Table.read(blocks, mask_invalid=False)
    tnames = [tg.star.name for tg in targets_of(cfg)]
    order = np.asarray(t["order"], int)
    tidx = np.array([tnames.index(str(x)) for x in t["target"]], int)
    group = order if len(tnames) == 1 else 100 * order + tidx
    files = [str(x) for x in t["file"]]
    chans = [str(x) for x in t["channel"]]
    return dict(
        order=order,
        group=np.asarray(group, int),
        sub=np.asarray(t["sub"], int),
        v=np.asarray(t["v"], np.float64),
        sv=np.asarray(t["v_err"], np.float64),
        conv=np.asarray(t["converged"], bool),
        frac=np.asarray(t["frac_rms"], np.float64),
        k=np.asarray(t["iodine_k"], np.float64),
        key=list(zip(files, chans, strict=True)),
        ch=np.array(chans, object),
        berv_kms=-np.asarray(t["z_bary_prov"], np.float64) * C_KMS,
        chi2=np.asarray(t["chi2"], np.float64),
        ndata=np.asarray(t["ndata"], int),
    )


def recompute_exposure_velocities(out_dir, cfg: DopplerRunConfig) -> ExposureVelocities:
    """:func:`exposure_velocities` from a finished run's output directory
    (``blocks.fits``; the assumed gas-cell frames from ``exposures.fits``)
    and its run configuration, e.g. with other gate settings
    (``dataclasses.replace(cfg, solver=...)``). With the run's own
    configuration it reproduces ``exposures.fits`` (``v``, ``v_err``,
    ``v_err_formal``, ``nblocks``, ``chi2r_blocks``, ``gated``)."""
    from astropy.table import Table

    out_dir = Path(out_dir)
    bl = block_table_from_fits(out_dir / "blocks.fits", cfg)
    assumed: set = set()
    ex = out_dir / "exposures.fits"
    if ex.exists():
        et = Table.read(ex, mask_invalid=False)
        if "gas_cell_assumed" in et.colnames:
            assumed = {str(f) for f, a in zip(et["file"], et["gas_cell_assumed"], strict=True) if a}
    return exposure_velocities(bl, cfg, assumed)


# -------------------------------------------------------------------- run
def run(cfg: DopplerRunConfig, config_path: str | None = None) -> Path:
    """Fit the run described by ``cfg``; outputs go to ``cfg.output``.

    ``log.tsv`` (why frames, traces and blocks were skipped) is written even
    when the run fails, with the error as its last row: those reasons are most
    needed then."""
    log: list = []
    try:
        return _run(cfg, config_path, log)
    except BaseException as e:
        log.append(("", "", "", "run_failed", f"{type(e).__name__}: {e}"))
        try:
            out = Path(cfg.output)
            out.mkdir(parents=True, exist_ok=True)
            _write_log(out, log)
        except Exception:  # noqa: BLE001 - never mask the run's own error
            pass
        raise


def _write_log(out: Path, log: list) -> None:
    with open(out / "log.tsv", "w") as fh:
        fh.write("frame\tchannel\torder\treason\tdetail\n")
        for row in log:
            fh.write("\t".join(str(x).replace("\t", " ").replace("\n", " | ") for x in row) + "\n")


def _run(cfg: DopplerRunConfig, config_path: str | None, log: list) -> Path:
    t_start = time.time()
    out = Path(cfg.output)
    out.mkdir(parents=True, exist_ok=True)
    ins = load_instrument(cfg.instrument)
    frames = list_frames(cfg, ins, log)
    if not frames:
        raise RuntimeError("no frames to fit")
    orders = list(cfg.model.orders or ins.arms[0].rv_orders)
    nproc = max(1, min(cfg.solver.processes, len(orders)))
    sets = [orders[i::nproc] for i in range(nproc)]
    conv = dict(sweeps=[], started=datetime.datetime.now(datetime.UTC).isoformat())
    _progress(out, f"{len(frames)} frames, orders {orders}, {nproc} processes")
    assumed_gas = {f.name for f in frames if f.gas_assumed}
    if assumed_gas:
        kmin = cfg.solver.assumed_gas_cell_min_k
        _progress(
            out,
            f"WARNING {len(assumed_gas)} frame(s) with an assumed, not measured, gas-cell "
            + (
                f"state: a channel whose median iodine k is below {kmin:g} is gated"
                if kmin > 0
                else "state, unchecked (solver.assumed_gas_cell_min_k = 0)"
            ),
        )
    wave_era, warm, drop_wave = None, None, False
    if cfg.model.wavelength.base == "era_map":
        wave_era = WM.prepare(cfg, ins, frames, orders, log, out)
        _progress(out, _era_map_summary(wave_era))
        for row in log:
            if row[3] == "era_map_few_nights":
                _progress(out, row[4])
    warm_sha = None
    if cfg.solver.warm_start:
        # hashed as read: a warm start from this run's own state.pkl is
        # overwritten as the run saves its state
        warm_sha = sha256_file(cfg.solver.warm_start)
        with open(cfg.solver.warm_start, "rb") as fh:
            warm = pickle.load(fh)
        drop_wave = _check_warm_wavelength(cfg, warm, out, log, wave_era)
    pool = _Pool(cfg, ins, frames, sets, wave_era)
    _progress(
        out,
        f"built {pool.nblocks} blocks ({time.time() - t_start:.0f} s)"
        + _build_log_summary(pool.build_log),
    )
    if pool.nblocks == 0:
        log.extend(pool.close())
        raise RuntimeError("built 0 blocks" + _build_log_summary(pool.build_log))
    cal = Calibrations.load(cfg)
    frames_era = {f.name: (cal.lsf_map.era(f.mjd_mid) if cal.lsf_map else 0) for f in frames}
    if grouped(cfg):
        for msg in _group_alignment(cfg, ins, cal, frames):
            _progress(out, msg)
        if cfg.model.star.template_groups != "none" and any(
            t.mode == "infer" for t in targets_of(cfg)
        ):
            _progress(
                out,
                "WARNING star.template_groups with infer targets: a free template learned "
                "from one group's barycentric range trades with the observed-frame terms "
                "(tens of m/s between groups on synthetic data with no LSF change; DESIGN, "
                "'Per-era learned terms'); prefer modify mode",
            )
        _write_group_report(cfg, out, [r for rr in pool.call("group_report") for r in rr])
    zb = {f.name: f.z_bary for f in frames}
    shared = {"water": {f.name: 1.0 for f in frames}, "illum": {}}
    hyper: dict = {}
    try:
        if warm is None:
            # coarse wavelength search: per block, then per-(frame, channel)
            # median, then a local search around it
            res = pool.call("search")
            per = {}
            for r in res:
                for k, lst in r.items():
                    per.setdefault(k, []).extend(lst)
            med = {
                k: float(np.median([s for _, s, g in lst if g > 0] or [s for _, s, _ in lst]))
                for k, lst in per.items()
            }
            pool.call("search", shifts=med, half_range=3.0, step=0.25)
            msh = np.median(np.abs(list(med.values()))) if med else 0.0
            _progress(
                out,
                f"wavelength search done ({time.time() - t_start:.0f} s); "
                f"median |shift| {msh:.2f} px",
            )
        else:
            ncold = sum(pool.call("load_state", st=warm["workers"], drop_wavelength=drop_wave))
            nspan = sum(pool.call("warm_span_mismatch"))
            if nspan:
                msg = (
                    f"warm start: {nspan} blocks' saved state covers another pixel range "
                    "or wavelength coordinate (blocks.split / max_pixels / "
                    "local_wavelength changed); they start cold"
                )
                _progress(out, "WARNING " + msg)
                log.append(("", "", "", "warm_start_span_reset", msg))
            nleg = sum(pool.call("warm_legacy_window"))
            if nleg:
                msg = (
                    f"warm start: {nleg} blocks start from a state saved without trace "
                    f"windows; its fitted windows are assumed to be this run's "
                    f"(model.buffer_angstrom {cfg.model.buffer_angstrom:g}). If the saved "
                    "run used another buffer, set solver.warm_start_buffer_angstrom"
                )
                _progress(out, "WARNING " + msg)
                log.append(("", "", "", "warm_start_legacy_window", msg))
            if cfg.model.iodine.correction_file and learned_correction(cfg):
                _progress(
                    out,
                    "warm start: the learned iodine correction comes from "
                    "iodine.correction_file, not from the warm state",
                )
            shared = warm["shared"]
            for f in frames:
                shared.setdefault("water", {}).setdefault(f.name, 1.0)
            hyper = warm.get("hyper", {})
            _check_warm_illumination(
                cfg, shared, hyper, set().union(*pool.call("illum_sizes")), out, log
            )
            if ncold:
                res = pool.call("search", only_cold=True)
                per = {}
                for r in res:
                    for k, lst in r.items():
                        per.setdefault(k, []).extend(lst)
                med = {
                    k: float(np.median([s for _, s, g in lst if g > 0] or [s for _, s, _ in lst]))
                    for k, lst in per.items()
                }
                pool.call("search", shifts=med, half_range=3.0, step=0.25, only_cold=True)
            _progress(out, f"warm start: {ncold} blocks without saved state (searched, cold fit)")
        if cfg.solver.simulate:
            sims: dict = {}
            for s in pool.call(
                "simulate", seed=cfg.solver.simulate_seed, noise=cfg.solver.simulate_noise
            ):
                sims.update(s)
            np.savez_compressed(out / "simulated.npz", **sims)
            res: dict = {}
            for r in pool.call("residuals"):
                res.update(r)
            np.savez_compressed(out / "residuals.npz", **res)
            dat: dict = {}
            for r in pool.call("block_data"):
                dat.update(r)
            np.savez_compressed(out / "data.npz", **dat)
            _progress(
                out,
                f"simulated {len(sims)} blocks: simulated.npz, and the warm state's "
                "fractional residuals: residuals.npz (no sweeps)",
            )
            return out
        _check_separability(cfg, out, [r for rs in pool.call("separability") for r in rs])
        if cfg.model.iodine.correction_file and not learned_correction(cfg):
            _progress(
                out,
                "WARNING iodine.correction_file is ignored: no learned iodine correction "
                "(every target is fixed or iodine.learned_correction is false); set "
                "iodine.learned_correction: true to apply it",
            )
        if any(t.mode == "infer" for t in targets_of(cfg)):
            # infer from a flat start: template first, then velocities
            nseed = sum(pool.call("seed_templates"))
            if nseed:
                _progress(out, f"cold start: {nseed} infer template(s) stacked at start velocities")
            bc = cfg.model.blocks
            if nseed and (bc.split > 1 or bc.max_pixels is not None):
                _progress(
                    out,
                    "WARNING infer from a cold start with sub-order blocks: the template and "
                    "the sub-block continua converge very slowly (DESIGN, 'Sub-order blocks'); "
                    "warm-start from a converged run with whole-order blocks",
                )
        prev, prev_gated, prev_use = None, {}, None
        templ = (
            any(t.mode != "fixed" for t in targets_of(cfg))
            or (learned_correction(cfg) and cfg.calibrations.iodine_atlas is not None)
            or cfg.model.observed.enabled
        )
        f_berv = None
        for sweep in range(1, cfg.solver.sweeps + 1):
            t0 = time.time()
            res = pool.call("fit", shared=shared, cold=(sweep == 1 and warm is None))
            rows = [r for rr, _ in res for r in rr]
            schur: dict = {}
            for _, s in res:
                for name, d in s.items():
                    for k, (H, g) in d.items():
                        acc = schur.setdefault(name, {}).setdefault(k, [0.0, 0.0])
                        acc[0] = acc[0] + H
                        acc[1] = acc[1] + g
            keys = {}
            for kk in pool.call("keys"):
                keys.update(kk)
            bl = _block_table(rows, keys, zb)
            ev = exposure_velocities(bl, cfg, assumed_gas)
            ok, vel, off, bad = ev.ok, ev.vel, ev.offsets, ev.dropped_chunks
            f_berv, scat, vel_formal = ev.berv_pattern, ev.scatter, ev.formal
            gated, i2_bad = ev.gated, ev.iodine_gated
            sub_zp = cfg.model.blocks.local_wavelength
            rec = dict(
                sweep=sweep,
                seconds=time.time() - t0,
                nblocks=int(len(bl["v"])),
                nfit=int(ok.sum()),
                chi2=float(np.nansum(bl["chi2"])),
                ndata=int(np.nansum(bl["ndata"])),
                converged_blocks=float(np.mean(bl["conv"])),
                order_offsets_rms=float(np.std([d for d, _ in off.values()])),
                chunks_dropped=len(bad),
            )
            # blocks the template / correction step uses this sweep. Their
            # chi2 and the changes of the set are logged because the total
            # chi2 (all blocks, velocities free per block) is not the
            # objective the alternation descends: the template step fits the
            # used blocks at the combined velocities, under priors whose
            # hyperparameters (illumination) are updated each sweep
            use = ok & np.array([_usable(k, vel, gated) for k in bl["key"]], bool)
            rec["blocks_in_template"] = int(use.sum())
            rec["chi2_template_blocks"] = float(np.nansum(bl["chi2"][use]))
            if prev_use is not None and prev_use.shape == use.shape:
                rec["template_set_changes"] = int(np.sum(prev_use != use))
            prev_use = use
            rec["channels_gated"] = len(gated)
            if assumed_gas:
                rec["iodine_check_gated"] = len(i2_bad)
            if gated:
                rec["gated"] = {f"{k[0]}/{k[1]}": why for k, why in sorted(gated.items())[:20]}
            if prev is not None:
                rec.update(_sweep_change(prev, vel, gated, prev_gated))
                if "dv_rms" in rec and conv["sweeps"] and "dv_rms" in conv["sweeps"][-1]:
                    rec["dv_ratio"] = rec["dv_rms"] / max(conv["sweeps"][-1]["dv_rms"], 1e-12)
            upd = _shared_update(cfg, shared, schur, frames_era, hyper)
            rec.update({k: v for k, v in upd.items() if k != "illum_hyper"})
            rec["illum_hyper"] = upd.get("illum_hyper")
            conv["sweeps"].append(rec)
            summary = {
                k: (round(v, 4) if isinstance(v, float) else v)
                for k, v in rec.items()
                if k not in ("illum_hyper", "gated")
            }
            _progress(out, f"sweep {sweep}: {json.dumps(summary)}")
            with open(out / "convergence.json", "w") as fh:
                json.dump(conv, fh, indent=1, default=float)
            converged = prev is not None and rec.get("dv_p95", np.inf) < cfg.solver.tol_mps
            prev, prev_gated = vel, gated
            _save_state(out, pool, shared, hyper, WM.wavelength_identity(cfg, wave_era))
            if sweep == cfg.solver.sweeps or converged:
                break
            if templ:
                block_v, zpinc = {}, {}
                for j in range(len(bl["v"])):
                    k = bl["key"][j]
                    if k in vel and k not in gated:
                        fb = 0.0 if f_berv is None else f_berv[j]
                        block_v[(int(bl["order"][j]), int(bl["index"][j]))] = vel[k][0] + fb
                if cfg.model.star.fit_zero_points:
                    zpinc = _group_offsets(off, sub_zp)
                # featureless targets have no velocity: they stay in the
                # observed-frame step while their fits converge and fit well
                flat_ok = bl["flat"] & bl["conv"] & (bl["frac"] <= cfg.solver.template_max_frac_rms)
                excl = [
                    (int(bl["order"][j]), int(bl["index"][j]))
                    for j in range(len(bl["v"]))
                    if not (flat_ok[j] or (ok[j] and _usable(bl["key"][j], vel, gated)))
                ]
                st = pool.call(
                    "template",
                    block_v=block_v,
                    zp_increment=zpinc,
                    omega=cfg.solver.relaxation,
                    exclude=excl,
                )
                rec["template"] = {
                    (int(o) if isinstance(o, int | np.integer) else o): v
                    for s in st
                    for o, v in s.items()
                }
        # final projection and outputs
        _progress(out, "projection")
        proj = [
            r
            for rr in pool.call(
                "project",
                nseg=cfg.outputs.segments,
                projection=cfg.outputs.projection,
                segment_continuum=cfg.outputs.segment_continuum,
                min_good=cfg.outputs.segment_min_good,
                max_vif=cfg.outputs.segment_max_vif,
                shape_diag=cfg.outputs.shape_diagnostic,
                shape_max_vif=cfg.outputs.shape_max_vif,
                shape_terms=cfg.outputs.shape_terms,
            )
            for r in rr
        ]
        temps = {}
        for t in pool.call("templates"):
            temps.update(t)
        _write_outputs(
            cfg,
            ins,
            out,
            frames,
            bl,
            proj,
            vel,
            off,
            shared,
            temps,
            f_berv,
            config_path,
            chan=dict(formal=vel_formal, scatter=scat, gated=gated),
            warm_sha=warm_sha,
        )
        if cfg.error_model is not None:
            _progress(out, _apply_error_model(cfg, ins, out, frames))
    finally:
        log.extend(pool.close())
    _write_log(out, log)
    conv["finished"] = datetime.datetime.now(datetime.UTC).isoformat()
    conv["seconds"] = time.time() - t_start
    with open(out / "convergence.json", "w") as fh:
        json.dump(conv, fh, indent=1, default=float)
    _progress(out, f"done ({time.time() - t_start:.0f} s)")
    return out


def _sim_key(frame, channel, order, p0) -> str:
    """Key of a block in ``simulated.npz``."""
    return f"{frame}|{channel}|{order}|{int(p0)}"


def _group_alignment(cfg, ins, cal, frames) -> list[str]:
    """Warnings for group boundaries that are not era boundaries of the
    combination (instrument eras, the instrument's and
    ``extra_channel_breaks``' per-channel breaks): there a group's own
    velocity zero point is not absorbed by the per-era offsets."""
    starts = {e.start for e in ins.eras} | {b.date for b in ins.channel_breaks}
    starts |= {datetime.date.fromisoformat(str(b["date"])) for b in cfg.extra_channel_breaks}
    m = cfg.model
    msgs = []
    lo = min(f.mjd_mid for f in frames)
    hi = max(f.mjd_mid for f in frames)
    for name, spec in (
        ("iodine.correction_groups", m.iodine.correction_groups),
        ("star.template_groups", m.star.template_groups),
    ):
        dates = []
        if isinstance(spec, tuple):
            dates = list(spec)
        elif spec == "lsf_era" and cal.lsf_map is not None:
            mjd0 = datetime.date(1858, 11, 17)
            dates = [
                mjd0 + datetime.timedelta(days=int(np.floor(x)))
                for x in cal.lsf_map.starts
                if lo < x <= hi
            ]
        for d in dates:
            if not any(abs((d - s).days) <= 1 for s in starts):
                msgs.append(
                    f"WARNING {name}: group start {d} is not an era start or channel break: "
                    "the group's velocity zero point is not absorbed by an era offset"
                )
    return msgs


def _write_group_report(cfg, out, rows):
    """``groups.tsv``: per learned term and group (and target), the
    exposures, nights and barycentric coverage it learns from, over the
    orders (exposures and nights: the most in any order; separability: the
    median); groups too small or too degenerate get a WARNING there and in
    ``progress.log``."""
    agg: dict = {}
    for r in rows:
        agg.setdefault((r["kind"], r["target"], r["group"]), []).append(r)
    lines = [
        "kind\ttarget\tgroup\texposures\tnights\tberv_std_kms\tberv_range_kms\t"
        "separability\tseparable_scale_kms\tnote"
    ]
    corr: dict = {}
    for (kind, target, group), rs in agg.items():
        best = max(rs, key=lambda r: r["exposures"])
        sep = [r["separability"] for r in rs if "separability" in r]
        sepm = float(np.median(sep)) if sep else np.nan
        degenerate = bool(np.median([r["degenerate"] for r in rs if "degenerate" in r] or [0]))
        note = "featureless" if best["flat"] else ("degenerate" if degenerate else "ok")
        if kind == "template":
            nmin = cfg.model.star.group_min_exposures
            if best["exposures"] < nmin or degenerate:
                why = ", ".join(
                    w
                    for w, bad in (
                        (f"{best['exposures']} exposures", best["exposures"] < nmin),
                        ("degenerate", degenerate),
                    )
                    if bad
                )
                _progress(
                    out,
                    f"WARNING template group {group} of {target}: {why} (separability "
                    f"{sepm:.2f}, BERV range {best.get('berv_range_kms', np.nan):.1f} km/s): the "
                    "group template cannot be separated from the observed-frame terms",
                )
                note = "WARNING " + why
        else:
            c = corr.setdefault(group, dict(n=0, ok=False))
            c["n"] += best["exposures"]
            c["ok"] |= bool(best["flat"]) or not degenerate
        lines.append(
            f"{kind}\t{target}\t{group}\t{best['exposures']}\t{best['nights']}\t"
            f"{best.get('berv_std_kms', np.nan):.3f}\t{best.get('berv_range_kms', np.nan):.3f}\t"
            f"{sepm:.3f}\t{best.get('separable_scale_kms', np.nan):.3g}\t{note}"
        )
    for group, c in corr.items():
        nmin = cfg.model.iodine.group_min_exposures
        if c["n"] < nmin or not c["ok"]:
            why = ", ".join(
                w
                for w, bad in (
                    (f"{c['n']} exposures", c["n"] < nmin),
                    ("no target separates it", not c["ok"]),
                )
                if bad
            )
            _progress(
                out,
                f"WARNING correction group {group}: {why}: the group correction cannot be "
                "separated from the templates",
            )
            lines.append(f"correction\t*\t{group}\t{c['n']}\t\t\t\t\t\tWARNING {why}")
    (out / "groups.tsv").write_text("\n".join(lines) + "\n")


def _build_log_summary(counts) -> str:
    """``; build log: reason n, ...`` (most frequent first), or ``""``."""
    if not counts:
        return ""
    return "; build log: " + ", ".join(f"{k} {n}" for k, n in counts.most_common())


def _gate_failure(bl, max_frac) -> str:
    """Why no block passed the fit gates: counts per reason (a block can
    fail several)."""
    v, sv = bl["v"], bl["sv"]
    with np.errstate(invalid="ignore"):
        reasons = [
            ("non-finite v", ~np.isfinite(v)),
            ("sv <= 0", np.isfinite(sv) & ~(sv > 0)),
            ("sv non-finite or >= 1e3", ~np.isfinite(sv) | (sv >= 1e3)),
            ("failed (unconverged) fits", ~np.asarray(bl["conv"], bool)),
            (f"frac_rms > {max_frac}", ~(bl["frac"] <= max_frac)),
        ]
    parts = [f"{name}: {int(np.sum(m))}" for name, m in reasons if np.any(m)]
    return (
        f"no block passed the fit gates ({len(v)} blocks; "
        + (", ".join(parts) or "outlying velocities")
        + "): nothing to combine"
    )


def _era_map_summary(m) -> str:
    """One progress line on the era maps and drifts."""
    parts = [f"era maps: {len(m.eras)} era(s)"]
    for i, e in enumerate(m.eras):
        sel = [j for j, fe in enumerate(m.frame_era) if fe == e]
        d = C_MPS * m.drift[sel, :, 0] if sel else np.zeros(0)
        w = m.wiggle_mps[sel] if sel else np.zeros(0)
        parts.append(
            f"[{e}: {int(m.nframes[i])} map frames, {len(sel)} run frames, uniform drift "
            f"rms {np.sqrt(np.nanmean(d**2)) if d.size else np.nan:.2f} m/s, delivered-map "
            f"wiggle median {np.nanmedian(w) if w.size else np.nan:.2f} m/s]"
        )
    return " ".join(parts)


def _check_warm_wavelength(cfg, warm, out, log, era_maps=None) -> bool:
    """Is the warm state's wavelength model this run's? Returns True when
    its per-block wavelength coefficients must be dropped (logged), raises
    under ``solver.warm_start_wavelength: error``. States saved before the
    identity was stored get one inferred from their coefficients."""
    current = WM.wavelength_identity(cfg, era_maps)
    saved = warm.get("wavelength_model")
    how = "saved"
    if saved is None:
        saved, how = WM.legacy_identity(warm.get("workers", {})), "inferred (older state)"
    diff = WM.identity_mismatch(saved, current)
    if not diff:
        return False
    msg = (
        f"warm start: the state's wavelength model ({how}: "
        + ", ".join(f"{k}={saved.get(k)!r}" for k in diff)
        + ") is not this run's ("
        + ", ".join(f"{k}={current.get(k)!r}" for k in diff)
        + ")"
    )
    mode = cfg.solver.warm_start_wavelength
    if mode == "error":
        raise ValueError(msg + "; set solver.warm_start_wavelength: reset to drop them")
    unsafe = [k for k in diff if k not in WM.KEEP_SAFE_KEYS]
    if mode == "keep" and not unsafe:
        _progress(out, "WARNING " + msg + "; coefficients kept (warm_start_wavelength: keep)")
        return False
    if mode == "keep":
        # the coefficients perturb another base curve: applied here they are
        # meaningless (e.g. an absolute polynomial on top of the stored table)
        msg += f"; keep is unsafe across {', '.join(unsafe)}"
    _progress(out, "WARNING " + msg + "; per-block wavelength coefficients dropped")
    log.append(("", "", "", "warm_start_wavelength_reset", msg))
    return True


def _check_warm_illumination(cfg, shared, hyper, sizes, out, log) -> int:
    """Drop the warm state's illumination terms that do not fit this run:
    kernels, their variances and hierarchical priors whose length is not one
    of this run's block sizes (``sizes``; e.g. ``illumination_trend`` or
    ``illumination_along_order`` toggled), and the per-order offsets when
    ``illumination_per_order`` is now off (nothing would update them) or of
    another length. Dropped terms restart from ``illumination_init``.
    Returns the number dropped (logged)."""
    ok = {int(n) for n in sizes if n}
    per_order = bool(cfg.model.lsf.illumination_per_order)
    counts: dict = {}

    def prune(d, name, keep):
        if not d:
            return
        for k in [k for k, v in d.items() if not keep(k, v)]:
            del d[k]
            counts[name] = counts.get(name, 0) + 1

    def sized(_k, v):
        return np.size(v) in ok

    prune(shared.get("illum"), "illum", sized)
    prune(shared.get("illum_var"), "illum_var", sized)
    prune(hyper, "hyper", lambda k, v: k == "_order" or np.size(v[0]) in ok)
    if per_order:
        prune(shared.get("illum_order"), "illum_order", sized)
        prune(shared.get("illum_order_var"), "illum_order_var", sized)
    else:
        for name in ("illum_order", "illum_order_var"):
            n = len(shared.pop(name, None) or {})
            if n:
                counts[name] = n
        if hyper.pop("_order", None):
            counts["hyper_order"] = 1
    n = sum(counts.values())
    if n:
        msg = (
            "warm start: illumination terms that do not fit this run's kernel "
            f"({'/'.join(str(x) for x in sorted(ok)) or 'none'} coefficients"
            + ("" if per_order else ", no per-order offsets")
            + ") dropped: "
            + ", ".join(f"{k} {v}" for k, v in sorted(counts.items()))
            + "; they restart from illumination_init"
        )
        _progress(out, "WARNING " + msg)
        log.append(("", "", "", "warm_start_illum_reset", msg))
    return n


def run_config_hash(cfg) -> str:
    """sha256 of the run configuration's canonical JSON (dates as ISO). An
    unset ``error_model``, an empty ``model.exclude_nm`` and the default
    ``inputs.midpoint`` are left out, so configurations written before they
    existed keep their hash (the engine commit records that the default
    midpoint became flux-weighted)."""
    d = dataclasses.asdict(cfg)
    if d.get("error_model", 0) is None:
        del d["error_model"]
    if not d["model"].get("exclude_nm", 1):
        del d["model"]["exclude_nm"]
    if d["inputs"].get("midpoint") == "flux_weighted":
        del d["inputs"]["midpoint"]
    text = json.dumps(d, sort_keys=True, separators=(",", ":"), default=str)
    return hashlib.sha256(text.encode()).hexdigest()


def _progress(out: Path, msg: str):
    line = f"{datetime.datetime.now().isoformat(timespec='seconds')} {msg}"
    print(line, flush=True)
    with open(out / "progress.log", "a") as fh:
        fh.write(line + "\n")


def _save_state(out, pool, shared, hyper, wavelength_model=None):
    st = {}
    for s in pool.call("state"):
        st.update(s)
    tmp = out / "state.pkl.tmp"
    with open(tmp, "wb") as fh:
        pickle.dump(
            dict(workers=st, shared=shared, hyper=hyper, wavelength_model=wavelength_model), fh
        )
    tmp.replace(out / "state.pkl")


def _block_table(rows, keys, zb):
    n = len(rows)
    bl = dict(
        order=np.zeros(n, int),
        group=np.zeros(n, int),
        flat=np.zeros(n, bool),
        index=np.zeros(n, int),
        v=np.full(n, np.nan),
        sv=np.full(n, np.nan),
        chi2=np.full(n, np.nan),
        ndata=np.zeros(n, int),
        conv=np.zeros(n, bool),
        niter=np.zeros(n, int),
        frac=np.full(n, np.nan),
        k=np.full(n, np.nan),
        key=[None] * n,
        ch=np.empty(n, object),
        berv_kms=np.zeros(n),
        sub=np.zeros(n, int),
        tgroup=np.full(n, ALL, object),
        cgroup=np.full(n, ALL, object),
    )
    comp = any(len(r) > 10 for r in rows)
    if comp:
        for name in ("v2", "sv2", "f", "sf"):
            bl[name] = np.full(n, np.nan)
    for j, row in enumerate(rows):
        o, i, v, sv, chi2, nd, cv, nit, frac, k = row[:10]
        if len(row) > 10:
            for name, val in row[10].items():
                bl[name][j] = val
        bl["order"][j], bl["index"][j] = o, i
        bl["v"][j], bl["sv"][j], bl["chi2"][j] = v, sv, chi2
        bl["ndata"][j], bl["conv"][j], bl["niter"][j] = nd, cv, nit
        bl["frac"][j], bl["k"][j] = frac, k
        key, z, g, flat, sub, tgl, cgl = keys[o][i]
        bl["tgroup"][j], bl["cgroup"][j] = tgl, cgl
        bl["key"][j] = key
        bl["sub"][j] = sub
        bl["group"][j] = g
        bl["flat"][j] = flat
        bl["ch"][j] = key[1]
        bl["berv_kms"][j] = -z * C_KMS
    return bl


def _companion_exposures(bl, nsig=5.0):
    """Per (frame, channel): the companion's velocity, its error and the
    median light share from the converged blocks: an inverse-variance mean of
    the block ``v2`` after a ``nsig`` x MAD clip, its formal error times the
    Birge ratio of the block scatter. A static companion (``sv2`` 0) keeps
    its held value with error 0. The companion's fixed template carries no
    per-order zero points, so no order offsets are applied."""
    out = {}
    keys = [tuple(k) for k in bl["key"]]
    for key in sorted(set(keys)):
        sel = np.array([k == key for k in keys]) & bl["conv"] & np.isfinite(bl["v2"])
        if not sel.any():
            out[key] = (np.nan, np.nan, np.nan)
            continue
        v, s, f = bl["v2"][sel], bl["sv2"][sel], float(np.median(bl["f"][sel]))
        if np.all(s == 0):
            out[key] = (float(np.median(v)), 0.0, f)
            continue
        ok = np.isfinite(s) & (s > 0)
        v, s = v[ok], s[ok]
        if v.size == 0:
            out[key] = (np.nan, np.nan, f)
            continue
        med = np.median(v)
        mad = 1.4826 * np.median(np.abs(v - med))
        if mad > 0:
            keep = np.abs(v - med) <= nsig * mad
            v, s = v[keep], s[keep]
        w = 1.0 / s**2
        m = float(np.sum(w * v) / np.sum(w))
        err = float(np.sqrt(1.0 / np.sum(w)))
        if v.size > 1:
            err *= float(np.sqrt(max(1.0, np.sum(w * (v - m) ** 2) / (v.size - 1))))
        out[key] = (m, err, f)
    return out


def _write_outputs(
    cfg,
    ins,
    out,
    frames,
    bl,
    proj,
    vel,
    off,
    shared,
    temps,
    f_berv,
    config_path,
    chan=None,
    warm_sha=None,
):
    from astropy.table import Table

    from specfast.doppler.runconfig import CorrectionConfig  # noqa: F401

    fr = {f.name: f for f in frames}
    tnames = [t.star.name for t in targets_of(cfg)]
    chans = tuple(ins.arms[0].channels)
    corrs = {c.name: CB.Corrections(c.path, c.column, chans) for c in cfg.calibrations.corrections}
    pj = {(r["order"], r["index"]): r for r in proj}
    nseg = cfg.outputs.segments
    rows = []
    srec = []
    for j in range(len(bl["v"])):
        o, i = int(bl["order"][j]), int(bl["index"][j])
        fname, ch = bl["key"][j]
        f = fr[fname]
        v = bl["v"][j]
        r = dict(
            file=fname,
            target=tnames[f.target],
            channel=ch,
            tel=chans.index(ch),
            order=o,
            sub=int(bl["sub"][j]),
            mjd_mid_utc=f.mjd_mid,
            t_source=f.t_source,
            exptime=f.exptime,
            z_bary_prov=f.z_bary,
            v=v,
            v_err=bl["sv"][j],
            cz=float(C_MPS * measured_redshift(v, f.z_bary)) if np.isfinite(v) else np.nan,
            chi2=bl["chi2"][j],
            ndata=int(bl["ndata"][j]),
            frac_rms=bl["frac"][j],
            iodine_k=bl["k"][j],
            converged=bool(bl["conv"][j]),
            niter=int(bl["niter"][j]),
            berv_pattern=float(f_berv[j]) if f_berv is not None else 0.0,
            water=float(shared["water"].get(fname, np.nan)),
            template_group=str(bl["tgroup"][j]),
            correction_group=str(bl["cgroup"][j]),
        )
        if "v2" in bl:
            r["v2"], r["v2_err"] = bl["v2"][j], bl["sv2"][j]
            r["f"], r["f_err"] = bl["f"][j], bl["sf"][j]
        il = shared["illum"].get((fname, ch))
        dl = shared.get("illum_order", {}).get((fname, ch, o))
        if il is not None and dl is not None:
            il = np.asarray(il, float) + dl
        r["illum"] = np.asarray(il if il is not None else [], float)
        for name, c in corrs.items():
            r[f"corr_{name}"] = c.get(fname, chans.index(ch))
        p = pj.get((o, i), {})
        prm = p.get("params", {})
        r["wave_coeffs"] = np.asarray(prm.get("wavelength", {}).get("coeffs", []), float)
        # the LSF as fitted (lsf.fit_map, featureless targets); empty (NaN)
        # where it was held at the calibration
        lp = prm.get("lsf", {}) if cfg.model.lsf.fit_map and bool(bl["flat"][j]) else {}
        r["lsf_params"] = np.asarray(lp.get("map", lp.get("sigma", [])), float)
        r["l1"], r["l2"] = p.get("l1", np.nan), p.get("l2", np.nan)
        pr = p.get("proj")
        if pr is not None:
            r["vseg"] = np.asarray(pr["vseg"], float)
            r["vseg_cov"] = np.asarray(pr["vseg_cov"], float).ravel()
            r["vseg_flag"] = np.asarray(pr["seg_flag"], np.int16)
            r["shape"] = np.array([pr["shape"].get(n, np.nan) for n in SHAPE_ORDER])
            idx = [
                pr["shape_names"].index(n) if n in pr["shape_names"] else -1 for n in SHAPE_ORDER
            ]
            cov = np.full((len(SHAPE_ORDER), len(SHAPE_ORDER)), np.nan)
            sc = pr["shape_cov"]
            for a, ia in enumerate(idx):
                for b, ib in enumerate(idx):
                    if ia >= 0 and ib >= 0:
                        cov[a, b] = sc[ia, ib]
            r["shape_cov"] = cov.ravel()
        else:
            r["vseg"] = np.full(nseg, np.nan)
            r["vseg_cov"] = np.full(nseg * nseg, np.nan)
            r["vseg_flag"] = np.full(nseg, -1, np.int16)
            r["shape"] = np.full(len(SHAPE_ORDER), np.nan)
            r["shape_cov"] = np.full(len(SHAPE_ORDER) ** 2, np.nan)
        lab = p.get("labels")
        if lab is not None:
            r["cov_local"] = np.asarray(p["cov_local"], float).ravel()
        rows.append(r)
        if cfg.outputs.shape_diagnostic:
            ve = vel.get((fname, ch), (np.nan, np.nan))
            srec.append(
                dict(
                    file=fname,
                    channel=ch,
                    target=r["target"],
                    mjd_mid_utc=f.mjd_mid,
                    v=ve[0],
                    v_err=ve[1],
                    proj=p.get("shape_diag"),
                )
            )
    # uniform vector lengths
    for col in ("illum", "wave_coeffs", "lsf_params", "cov_local"):
        n = max((len(r.get(col, [])) for r in rows), default=0)
        for r in rows:
            a = np.asarray(r.get(col, []), float)
            r[col] = np.r_[a, np.full(n - a.size, np.nan)]
    t = Table(rows=rows)
    t.meta["SHAPES"] = ",".join(SHAPE_ORDER)
    t.meta["NSEG"] = nseg
    t.meta["VSEGFLAG"] = "0 ok, 1 too few unmasked px, 2 degenerate, -1 no projection"
    t.meta["NSUB"] = int(bl["sub"].max()) + 1 if len(bl["sub"]) else 1
    t.meta["VUNIT"] = "m/s"
    t.meta["CZ"] = "c * z_meas, raw measured redshift (no barycentric correction)"
    t.meta["VDEF"] = "barycentric velocity with the provisional z_bary (audit only)"
    t.write(out / "blocks.fits", overwrite=True)
    if cfg.outputs.shape_diagnostic:
        terms = cfg.outputs.shape_terms or DIAG_TERMS
        shape_table(srec, terms).write(out / "shape.fits", overwrite=True)
    egroups = {}
    for j in range(len(bl["v"])):
        egroups.setdefault(tuple(bl["key"][j]), (str(bl["tgroup"][j]), str(bl["cgroup"][j])))
    erows = []
    vel2 = _companion_exposures(bl) if "v2" in bl else None
    for (fname, ch), (v, s) in sorted(vel.items()):
        f = fr[fname]
        e = dict(
            file=fname,
            channel=ch,
            tel=chans.index(ch),
            mjd_mid_utc=f.mjd_mid,
            t_source=f.t_source,
            z_bary_prov=f.z_bary,
            site=f.site.name if f.site is not None else "",
            site_lat_deg=f.site.latitude_deg if f.site is not None else np.nan,
            site_lon_deg=f.site.longitude_deg if f.site is not None else np.nan,
            site_height_m=(f.site.height_m or 0.0) if f.site is not None else np.nan,
            v=v,
            v_err=s,
            cz=float(C_MPS * measured_redshift(v, f.z_bary)),
        )
        e["template_group"], e["correction_group"] = egroups.get((fname, ch), (ALL, ALL))
        if vel2 is not None:
            e["v2"], e["v2_err"], e["f"] = vel2.get((fname, ch), (np.nan, np.nan, np.nan))
        if chan is not None:
            # v_err: formal error times the Birge ratio of the block scatter
            e["v_err_formal"] = chan["formal"].get((fname, ch), (np.nan, np.nan))[1]
            n, c2 = chan["scatter"].get((fname, ch), (0, np.nan))
            e["nblocks"] = int(n)
            e["chi2r_blocks"] = float(c2)
            e["gated"] = (fname, ch) in chan["gated"]
        e["gas_cell_assumed"] = bool(f.gas_assumed)
        for name, c in corrs.items():
            e[f"corr_{name}"] = c.get(fname, chans.index(ch))
        erows.append(e)
    et = Table(rows=erows)
    et.meta["VERR"] = "formal error x sqrt(max(1, chi2r of the block velocities))"
    if vel2 is not None:
        et.meta["V2"] = "companion velocity: mean of converged blocks; v2_err 0 = held (static)"
        et.meta["F"] = "companion light share: median of converged blocks (no error)"
    et.write(out / "exposures.fits", overwrite=True)
    _write_era_steps(cfg, ins, out, fr, vel, tnames, (chan or {}).get("gated", {}))
    if temps:
        np.savez(out / "templates.npz", **_template_arrays(temps))
    inputs = {}
    c = cfg.calibrations
    for role in (
        "iodine_atlas",
        "telluric_atlas",
        "template",
        "lsf_map",
        "lsf_sigma",
        "lsf_basis",
        "optics",
        "distortion",
        "wavelength_static",
        "detector_map",
    ):
        if getattr(c, role):
            inputs[role] = getattr(c, role)
    for cc in c.corrections:
        inputs[f"correction_{cc.name}"] = cc.path
    for t in cfg.targets:
        if t.template:
            inputs[f"template_{t.star.name}"] = t.template
        if t.companion is not None:
            inputs[f"companion_template_{t.star.name}"] = t.companion.template
        if getattr(t, "frame_list", None):
            inputs[f"frame_list_{t.star.name}"] = t.frame_list
    if cfg.inputs.simulated_flux:
        inputs["simulated_flux"] = cfg.inputs.simulated_flux
    if cfg.inputs.frame_list:
        inputs["frame_list"] = cfg.inputs.frame_list
    if cfg.model.iodine.correction_file:
        inputs["iodine_correction"] = cfg.model.iodine.correction_file
    if cfg.error_model is not None:
        inputs["error_model"] = cfg.error_model.file
        if cfg.error_model.covariates_table:
            inputs["error_model_covariates"] = cfg.error_model.covariates_table
    if cfg.model.wavelength.base == "era_map" and cfg.model.wavelength.era_map.file:
        inputs["wavelength_era_map"] = cfg.model.wavelength.era_map.file
    prov = Provenance.create("doppler", config_sha256=run_config_hash(cfg), inputs=inputs)
    with open(out / "provenance.json", "w") as fh:
        json.dump(
            dict(
                provenance=json.loads(prov.to_json()),
                config=dataclasses.asdict(cfg),
                config_path=config_path,
                order_offsets={int(o): list(v) for o, v in off.items()},
                nframes=len(frames),
                # the input frames themselves (the config names only where
                # they are): file name -> sha256 of its bytes
                frames_sha256={Path(f.path).name: sha256_file(f.path) for f in frames},
                warm_start_sha256=warm_sha,
            ),
            fh,
            indent=1,
            default=str,
        )


def _template_arrays(temps) -> dict:
    """The ``templates.npz`` arrays: per zero-point group ``g``, the
    template ``o{g}_flux`` etc. and the learned corrections
    ``o{g}_obs_<term>`` with their grids ``o{g}_obsgrid_<term>``. Learned
    per group, the keys carry the group's index, ``o{g}_t{i}_...`` (template
    group ``template_group_labels[i]``) and ``o{g}_c{j}_obs...``
    (correction group ``correction_group_labels[j]``)."""
    tl = sorted({k[1] for k in temps if isinstance(k, tuple)} - {ALL})
    cl = sorted({k[2] for k in temps if isinstance(k, tuple)} - {ALL})
    arr = {}
    for key, d in temps.items():
        o, tg, cg = key if isinstance(key, tuple) else (key, ALL, ALL)
        ti = "" if tg == ALL else f"_t{tl.index(tg)}"
        ci = "" if cg == ALL else f"_c{cl.index(cg)}"
        if "grid" in d:  # learned template (a fixed one has only the correction)
            arr[f"o{o}{ti}_grid"] = np.array(d["grid"], float)
            arr[f"o{o}{ti}_flux"] = d["flux"]
            arr[f"o{o}{ti}_sigma"] = d["sigma"]
            arr[f"o{o}{ti}_prior"] = d["prior"]
            arr[f"o{o}{ti}_zero_point"] = np.array([d["zero_point"], d["zero_point_sigma"]])
        for k, v in d["observatory"].items():
            arr[f"o{o}{ci}_obs_{k}"] = v
        for k, v in d.get("observatory_grid", {}).items():
            arr[f"o{o}{ci}_obsgrid_{k}"] = v
    if tl:
        arr["template_group_labels"] = np.array(tl)
    if cl:
        arr["correction_group_labels"] = np.array(cl)
    return arr


def _apply_error_model(cfg, ins, out, frames) -> str:
    """Run configuration ``error_model``: exposure velocities re-combined
    with the fitted block variances (:func:`specfast.errmodel.apply_to_run`;
    ``ha`` from the targets' RA, ``era`` from :func:`era_label`)."""
    from specfast.errmodel import apply_to_run

    fdate = {f.name: f.date for f in frames}
    return apply_to_run(
        out,
        cfg.error_model.file,
        cfg.error_model.covariates_table,
        ra_deg={t.star.name: t.star.ra_deg for t in targets_of(cfg)},
        # hour angle needs one site; per-frame sites leave it to the table
        longitude_deg=(ins.site.longitude_deg or 0.0) if ins.site is not None else None,
        era_of=lambda f, ch: era_label(ins, cfg, fdate[f], ch),
    )


def era_label(ins: Instrument, cfg: DopplerRunConfig, date, channel) -> str:
    """Era of a (date, channel) for the combination: the instrument-wide era
    name and the number of per-channel breaks (the instrument's plus the run
    configuration's ``extra_channel_breaks``) on or before the date."""
    e = ins.era_of(date)
    nb = ins.channel_epoch(channel, date)
    for b in cfg.extra_channel_breaks:
        d = datetime.date.fromisoformat(str(b["date"]))
        if d <= date and (not b.get("channels") or channel in b["channels"]):
            nb += 1
    return f"{e.name if e is not None else '-'}/b{nb}"


def _check_separability(cfg, out, rows):
    """Write ``separability.tsv`` and warn in ``progress.log`` for every
    learned template whose barycentric spread cannot separate it from the
    observatory frame (iodine, tellurics, a learned correction) at the LSF
    resolution: such a template absorbs observed-frame structure and leaves a
    barycentric-locked velocity error (template.py, "Degeneracies")."""
    if not rows:
        return
    names = [t.star.name for t in targets_of(cfg)]
    cols = list(rows[0])
    lines = ["\t".join(["star", *cols])]
    for r in sorted(rows, key=lambda r: (r["target"], r["order"], r.get("template_group", ""))):
        vals = [names[r["target"]]] + [
            str(int(v)) if isinstance(v, bool) else (f"{v:.5g}" if isinstance(v, float) else str(v))
            for v in r.values()
        ]
        lines.append("\t".join(vals))
    (out / "separability.tsv").write_text("\n".join(lines) + "\n")
    io = cfg.model.iodine
    if io.correction_file and learned_correction(cfg) and not io.learn:
        remedy = (
            "the iodine correction is already fixed from iodine.correction_file; "
            "keep the template near its prior (a small star.prior_sigma, or mode: fixed)."
        )
    else:
        remedy = (
            "take the iodine correction from a star with a wide spread "
            "(iodine.correction_file: its templates.npz, with iodine.learned_correction: "
            "true and iodine.learn: false) and keep the template near its prior (a small "
            "star.prior_sigma, or mode: fixed)."
        )
    for t, name in enumerate(names):
        rs = [r for r in rows if r["target"] == t]
        bad = [r for r in rs if r["degenerate"]]
        if not bad:
            continue
        r0 = min(rs, key=lambda r: r["separability"])
        _progress(
            out,
            f"WARNING template degenerate for {name} in {len(bad)}/{len(rs)} orders/groups: "
            f"barycentric spread {r0['berv_std_kms']:.3g} km/s (range "
            f"{r0['berv_range_kms']:.3g}) separates the template from observed-frame structure "
            f"only below {r0['separable_scale_kms']:.3g} km/s, not at the LSF resolution "
            f"{r0['resolution_kms']:.3g} km/s (separability {r0['separability']:.3f}). "
            f"Expect a barycentric-locked velocity error; {remedy}",
        )


def _write_era_steps(cfg, ins, out, fr, vel, tnames, gated):
    """``era_steps.tsv``: the star-differential era-step table
    (:func:`specfast.combine.era_steps`) of the (exposure, channel)
    velocities per channel and era, nights averaged; gated channels are
    left out of the means but counted (``n_gated`` per star and era). Flagged
    pairs and per-star gate counts are also reported in ``progress.log``."""
    from specfast.combine import era_steps, format_era_steps

    keys = [k for k in sorted(vel) if k[0] in fr]
    if not keys:
        return
    f = [fr[k[0]] for k in keys]
    star = [tnames[x.target] for x in f]
    isg = [k in gated for k in keys]
    srows, prows = era_steps(
        star=star,
        era=[era_label(ins, cfg, x.date, k[1]) for x, k in zip(f, keys, strict=True)],
        rv=[vel[k][0] for k in keys],
        sigma=[vel[k][1] for k in keys],
        group=[k[1] for k in keys],
        # noon-to-noon local nights
        night=np.floor(
            np.array([x.mjd_mid + site_longitude(x.site) / 360.0 for x in f]) - 0.5
        ).astype(int),
        gated=isg,
    )
    (out / "era_steps.tsv").write_text(format_era_steps(srows, prows))
    ng = {}
    for s_, g_ in zip(star, isg, strict=True):
        a = ng.setdefault(s_, [0, 0])
        a[0] += 1
        a[1] += int(g_)
    if any(a[1] for a in ng.values()):
        _progress(
            out,
            "era steps: gated (exposure, channel) per star: "
            + ", ".join(f"{s_} {a[1]}/{a[0]}" for s_, a in sorted(ng.items())),
        )
    for r in prows:
        if r["flag"]:
            _progress(
                out,
                f"era step: {r['group']} {r['era']} vs {r['ref_era']}: {r['star_a']} - "
                f"{r['star_b']} = {r['diff']:+.2f} +- {r['err']:.2f} m/s ({r['z']:+.1f} sigma)",
            )


SHAPE_ORDER = ("lsf_width", "lsf_h3", "star_broad", "star_skew", "star_depth")
