"""Configuration of a Doppler run on extracted spectra (``specfast-doppler``).

One YAML file, validated strictly like :mod:`specfast.config` (unknown keys,
missing required keys and wrong types are errors; nothing comes from the
environment). Data locations are written out in the file, which belongs to
the user, not to this repository.

Calibration inputs are plain files in documented formats
(:mod:`specfast.doppler.calib`); every one is hashed into the provenance.
Every model component has a switch, so a run can be the full joint model
or any ablation of it.
"""

from __future__ import annotations

import datetime
from dataclasses import dataclass, field
from pathlib import Path
from typing import Literal

from specfast.config import ConfigError, build_dataclass, strict_yaml_load

RUN_SCHEMA_VERSION = 1

#: Grouping of exposures for per-group learned terms: a keyword or a list of
#: group start dates.
GroupSpec = Literal["none", "era", "lsf_era"] | tuple[datetime.date, ...]


@dataclass(frozen=True)
class ManifestConfig:
    """A tab-separated manifest of extracted frames (no header line)."""

    path: str
    #: Directory the manifest's relative product paths are under.
    root: str
    #: 0-based columns of the frame name, status and product path.
    name_column: int = 0
    status_column: int = 5
    path_column: int = 8
    ok_status: str = "ok"


@dataclass(frozen=True)
class InputsConfig:
    #: Product reader: ``proc`` (KiwiSpec legacy / extract2 ``.proc.fits``).
    reader: Literal["proc"] = "proc"
    manifest: ManifestConfig | None = None
    #: Alternatively, a directory searched for ``*<suffix>`` files.
    directory: str | None = None
    suffix: str = ".proc.fits"
    #: Diagnostics file next to each product (suffix replacing ``suffix``);
    #: None = none.
    diag_suffix: str | None = None
    #: Keep frames whose name contains this string (e.g. the target name).
    name_contains: str | None = None
    #: How frames are assigned to targets. ``coordinates``: by the pointing in
    #: the frame header (the instrument's ``header.target_ra`` /
    #: ``target_dec``), to the nearest target within ``match_radius_arcsec``
    #: of its catalogue position (at the catalogue epoch or moved by proper
    #: motion to the frame date); ``name_contains`` and ``frame_list`` only
    #: narrow which targets a frame may belong to. A frame without header
    #: coordinates goes to its one eligible target by name, if it has exactly
    #: one (logged ``no_coordinates``). ``name`` (default): by
    #: ``name_contains`` / ``frame_list`` alone, as before coordinate
    #: matching existed. Coordinates are not precessed: they must be J2000
    #: (ICRS) in the header, as the run fails when no frame matches.
    match: Literal["coordinates", "name"] = "name"
    match_radius_arcsec: float = 60.0
    #: Process at most this many frames (testing); None = all.
    limit: int | None = None
    #: Only frames whose UTC date is within [first_date, last_date].
    first_date: str | None = None
    last_date: str | None = None
    #: Explicit frame-name list file (one name per line) restricting the run.
    frame_list: str | None = None
    #: ``simulated.npz`` of a ``solver.simulate`` run: every block's data is
    #: replaced by its simulated flux (blocks it lacks are dropped, logged).
    #: Same frames, orders and block layout as the simulating run.
    simulated_flux: str | None = None
    #: Mid-exposure time of each frame (DESIGN.md, "Mid-exposure timing").
    #: ``flux_weighted`` (default): the instrument's flux-weighted midpoint
    #: (``header.midpoint_offset_s`` / ``header.midpoint_jd_utc``) where the
    #: frame records one within the exposure, else the geometric midpoint
    #: (counted in ``log.tsv``). ``geometric``: always shutter open +
    #: exptime / 2.
    midpoint: Literal["flux_weighted", "geometric"] = "flux_weighted"


@dataclass(frozen=True)
class StarConfig:
    """Catalogue astrometry: only for the provisional barycentric correction
    (placing exposures in the star frame) and the starting velocity. Never
    enters the released raw redshift."""

    name: str
    ra_deg: float
    dec_deg: float
    pmra_masyr: float = 0.0
    pmdec_masyr: float = 0.0
    parallax_mas: float = 0.0
    #: Systemic velocity [km/s] relative to the template (start value).
    rv_kms: float = 0.0
    #: Catalogue epoch of the position (Julian year).
    epoch_jyear: float = 2000.0


@dataclass(frozen=True)
class CompanionConfig:
    """A second star in the target's spectrum (multi-star mode, DESIGN
    "Several stars in one spectrum"). The star factor becomes
    ``(1 - f) S_A(v) + f S_B(v2)``: ``v`` stays the target's own velocity
    (the ``v`` / ``v_err`` columns), ``v2`` is the companion's."""

    #: The companion's tabulated rest-frame template (as ``calibrations.template``).
    template: str
    #: Its share ``f`` of the star light, 0 < f < 1 (per target, all orders).
    fraction: float
    #: Its start velocity [km/s] relative to its template.
    rv_kms: float = 0.0
    #: One velocity for every exposure (e.g. a distant companion): ``v2`` is
    #: held at ``rv_kms`` and not fitted.
    static: bool = False
    #: Fit ``f`` per block (else held at ``fraction``).
    fit_fraction: bool = False
    #: How far [km/s] ``v2`` may move from ``rv_kms``: the companion template
    #: is cut to cover this. A block whose ``v2`` reaches it is marked not
    #: converged (log ``companion_v_range``): beyond the cut the template is
    #: flat and the companion would only dilute star A.
    v_range_kms: float = 40.0


@dataclass(frozen=True)
class TargetConfig:
    """One star of a multi-star run: its astrometry, which frames are its
    own, and its template. Observed-frame terms (the learned iodine and
    telluric corrections, per-exposure water) are shared by all targets."""

    star: StarConfig
    #: Only frames whose name contains this string may belong to the target
    #: (None: any frame; with ``inputs.match: name`` it alone decides).
    name_contains: str | None = None
    #: Template file (as ``calibrations.template``); None: featureless.
    template: str | None = None
    #: ``modify``/``infer``: template module; ``fixed``: the tabulated
    #: template; ``flat``: a featureless star (no velocity; e.g. a rapidly
    #: rotating B star, which constrains the observed-frame terms directly).
    mode: Literal["modify", "infer", "fixed", "flat"] = "modify"
    #: Optional list of frame stems to use (one per line).
    frame_list: str | None = None
    #: Vacuum wavelength intervals [A] left out of the fit (e.g. the few
    #: stellar lines of a featureless target), as [[lo, hi], ...].
    mask_angstrom: tuple[tuple[float, ...], ...] = ()
    #: A second star blended into the spectrum (None: one star). Phase 1:
    #: ``fixed`` targets only.
    companion: CompanionConfig | None = None


@dataclass(frozen=True)
class CorrectionConfig:
    """A per-(frame, channel) velocity correction table (CSV with columns
    ``file``, ``tel`` (0-based channel index) or ``channel``, and the value
    column). Recorded only: the value is written as a ``corr_<name>``
    column of ``blocks.fits`` and ``exposures.fits`` and is never applied,
    not to ``v``, ``cz`` or the raw redshift; no output column holds a
    corrected velocity. Applying it is the caller's choice."""

    name: str
    path: str
    column: str


@dataclass(frozen=True)
class CalibrationsConfig:
    #: Stellar template (prior in modify mode).
    template: str
    iodine_atlas: str | None = None
    telluric_atlas: str | None = None
    #: Gauss-Hermite per-era map; Gaussian frozen-sigma table (fallback).
    lsf_map: str | None = None
    lsf_sigma: str | None = None
    lsf_basis: str | None = None
    optics: str | None = None
    distortion: str | None = None
    #: Static per-(era, channel, order) pixel-position table S(p) on top of
    #: D(p) (doppler.calib.StaticPositions).
    wavelength_static: str | None = None
    detector_map: str | None = None
    corrections: tuple[CorrectionConfig, ...] = ()


@dataclass(frozen=True)
class EraMapConfig:
    """The static per-era wavelength map and the per-frame drift of
    ``wavelength.base: era_map`` (:mod:`specfast.doppler.wavemap`).

    The era is the wavelength calibration the products were made against
    (the calibration master), never the pipeline version: two pipeline
    versions on one master share a map, and one pipeline version across a
    master change does not."""

    #: Era of a frame: the value of this primary-header keyword of the
    #: product (e.g. the name of the master wavelength file the delivered
    #: drift is measured against). None: by ``breaks`` alone.
    keyword: str | None = None
    #: Era starts (UTC dates YYYY-MM-DD of the observation), alone or
    #: combined with ``keyword``. Neither: one era for the whole run.
    breaks: tuple[datetime.date, ...] = ()
    #: Drift per (frame, channel) on top of the era map, in ln lambda:
    #: 0 = uniform (a velocity-like shift), k = Legendre polynomial of total
    #: degree k in (pixel, order index).
    drift_order: int = 0
    #: Drift estimator: ``delivered`` = the frame's delivered wavelength map
    #: minus the era map (robust fit). The only one so far.
    drift_source: Literal["delivered"] = "delivered"
    #: Where the era maps come from: ``science`` = this run's frames' own
    #: delivered maps (robust median after removing each frame's drift);
    #: ``calibration`` = fitted from bright calibration frames
    #: (``calibration_frames``; interface only, see
    #: :func:`specfast.doppler.wavemap.fit_era_map_from_calibrations`).
    source: Literal["science", "calibration"] = "science"
    #: Calibration frames (one product path per line) for ``source:
    #: calibration``.
    calibration_frames: str | None = None
    #: A prebuilt era-map file (the ``wavelength_era_map.npz`` a previous run
    #: wrote, or one fitted elsewhere); None: built in this run. The
    #: drifts are always estimated for this run's frames.
    file: str | None = None
    #: Eras with fewer frames than this get no map (their frames are
    #: skipped and logged).
    min_frames: int = 3
    #: Eras whose frames come from fewer distinct nights than this are
    #: logged with a WARNING (the map is then effectively one night's
    #: solution, not a static map); the run goes on.
    min_nights: int = 5
    iterations: int = 4
    #: Clipping of the drift fit [robust sigma].
    clip_sigma: float = 5.0


@dataclass(frozen=True)
class WavelengthModel:
    #: ``optics``: static optical-model curve + perturbation; ``pipeline``:
    #: polynomial started from the product's stored wavelengths;
    #: ``era_map``: static per-era map built from the delivered maps, times
    #: a per-frame drift (``era_map``), plus the perturbation.
    base: Literal["optics", "pipeline", "era_map"] = "optics"
    era_map: EraMapConfig = field(default_factory=EraMapConfig)
    #: Fit the per-block perturbation polynomial. False holds it at its
    #: start (zero for ``optics`` and ``era_map``) and skips the pixel-shift
    #: search: for an instrument without a gas cell, whose velocity and
    #: wavelength zero point are degenerate within a block.
    fit_perturbation: bool = True
    #: ``pipeline`` only. True: the product's stored wavelengths are the
    #: base, a tabulated curve (exact; the perturbation starts at zero).
    #: False: a polynomial of ``degree`` is fitted to them across the whole
    #: window, which misplaces pixels badly when the window is a full order
    #: (several px, even tens, on a 4k-px echelle order at degree 2) and
    #: gives a barycentric-dependent velocity error with a learned template.
    pipeline_table: bool = True
    #: ``optics``/``pipeline`` only (an era map holds the instrument's own).
    distortion: bool = True
    #: Apply the static position table S(p) (needs
    #: calibrations.wavelength_static).
    static_table: bool = False
    degree: int = 2
    #: Coarse pixel-shift search half-range [px] per (exposure, channel).
    search_px: float = 80.0


@dataclass(frozen=True)
class LsfModel:
    model: Literal["gaussian", "gauss_hermite"] = "gauss_hermite"
    nnode: int = 5
    illumination: Literal["none", "gh", "hermite", "gaussians", "slit", "basis"] = "none"
    #: Gauss-Hermite orders (first, last) of the ``hermite`` illumination.
    hermite_orders: tuple[int, int] = (2, 8)
    #: Linear wavelength trend of every illumination coefficient (doubles them).
    illumination_trend: bool = False
    #: Linear dependence of every illumination coefficient along the order.
    illumination_along_order: bool = False
    #: Polynomial degree of that dependence (2 adds ``u**2``: a change
    #: concentrated at the order ends).
    illumination_along_degree: int = 1
    #: ``hermite``: the illumination change keeps the line centroid (odd
    #: terms change the shape only; a centroid shift is left to the
    #: velocity and wavelength terms). The odd Hermite terms otherwise move
    #: the centroid (h3 = 0.02 shifts it by ~1.7% of the width).
    illumination_centroid_free: bool = False
    #: Centres and width [static sigma] of the ``gaussians`` illumination.
    gauss_offsets: tuple[float, ...] = (-2.5, -2.0, -1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5, 2.0, 2.5)
    gauss_width: float = 0.5
    #: Fraction of the static width that is the slit image (``slit``).
    slit_fraction: float = 0.7
    #: Reference wavelength of the trend [A] (x = ln(lambda/ref) / 0.1).
    illumination_ref_angstrom: float = 5500.0
    #: Largest change of an illumination coefficient per sweep (None: 3 for
    #: ``basis``, 0.05 otherwise).
    illumination_max_step: float | None = None
    #: Hierarchical (channel, era) prior on the illumination kernel.
    hierarchical: bool = True
    #: False: the illumination kernel is per channel relative to the others
    #: (its mean over the channels of each exposure held at zero), so no
    #: exposure-common LSF change is fitted.
    exposure_common: bool = True
    #: Initial prior widths (gh: [dw, dh3]; basis, hermite: per coefficient;
    #: repeated cyclically to the number of coefficients).
    tau_init: tuple[float, ...] = (2.0, 2.0, 2.0)
    tau_floor: float = 1e-3
    #: Starting value of every illumination coefficient and of its
    #: hierarchical mean (None: zero), repeated cyclically like
    #: ``tau_init``. With a tiny ``tau_init`` a coefficient is held near it.
    illumination_init: tuple[float, ...] | None = None
    #: Indices of illumination coefficients held at ``illumination_init``
    #: (not fitted), e.g. to test whether a term carries signal or noise.
    illumination_hold: tuple[int, ...] = ()
    #: Indices of illumination coefficients that may differ between orders:
    #: each (exposure, channel, order) gets an offset from the exposure's
    #: kernel, under a normal prior with a learned per-order mean (zero mean
    #: over the orders) and a learned width per coefficient (empty: off).
    illumination_per_order: tuple[int, ...] = ()
    #: Initial width of the per-order offsets.
    tau_order_init: float = 0.02
    #: The calibration (map or sigma table) was measured with a model that
    #: point-samples at pixel centres: remove the pixel-box variance.
    point_sampled_calibration: bool = False
    nsigma: float = 6.0
    #: Fit the LSF per block of the featureless (``flat``) targets, e.g.
    #: B-star iodine frames run alongside a star (the run needs one target
    #: with velocities): the static map row (``gauss_hermite``: s0, g, q, h3,
    #: h3g, h4) or the width (``gaussian``) joins the block's free
    #: parameters, and ``blocks.fits`` records it (``lsf_params``, NaN where held);
    #: :func:`specfast.doppler.calib.lsf_map_from_blocks` turns a run into a
    #: ``calibrations.lsf_map``.
    fit_map: bool = False


@dataclass(frozen=True)
class IodineModel:
    #: Learn an observed-frame optical-depth correction of the atlas. None
    #: (default): on when any target's template is learned (``modify``,
    #: ``infer``, ``flat``), off when every target is ``fixed``; ``true``
    #: with a fixed template learns (or, with ``learn: false``, applies
    #: ``correction_file``) the correction against the tabulated template.
    learned_correction: bool | None = None
    #: ``optical_depth`` (exp(-k tau)) or ``linear`` (1 + k (T - 1)).
    scaling: Literal["optical_depth", "linear"] = "optical_depth"
    #: Atlas interpolation onto the fine grid: linear in transmission (the
    #: default: tabulated FTS atlases behave like bin averages, and on
    #: KiwiSpec data it fits best and gives an iodine scale k of 1), linear in
    #: optical depth, or a cubic spline in optical depth (documented option;
    #: it sharpens the line cores of a bin-averaged atlas and fits much worse).
    interp: Literal["tau", "transmission", "cubic"] = "transmission"
    #: Sub-samples per fine-grid cell for the cell-averaged transmission
    #: (1 = point sampling; see ``IodineCell.supersample``).
    supersample: int = 1
    node_kms: float = 0.6
    prior_sigma: float = 0.01
    smooth_sigma: float = 0.01
    #: Fit the correction (False: keep it at its start, e.g. ``correction_file``).
    learn: bool = True
    #: ``templates.npz`` of an earlier run whose learned correction starts
    #: (or, with ``learn: false``, fixes) this one: an observed-frame property
    #: is best learned from a star with a large barycentric range. Applied
    #: only when the correction is on (``learned_correction``; with every
    #: target ``fixed`` set it to ``true``, else the file is ignored with a
    #: warning). The remedy for a star whose separability check warns:
    #: this file from a wide-spread star, ``learn: false`` and a template
    #: held near its prior.
    correction_file: str | None = None
    #: ``template``: constrain the correction to have no component along the
    #: template's mean observed-frame imprint or its derivative (see
    #: ``TemplateConfig.observatory_gauge``); ``none``: priors only.
    gauge: Literal["none", "template"] = "none"
    gauge_kms: float = 30.0
    #: Multi-star runs: weight of each target's normal equations in the
    #: shared correction: ``natural`` (photon weights) or ``chi2r`` (divided
    #: by the target's median reduced chi2 in the order, so template mismatch
    #: does not dominate; featureless targets keep natural weights).
    target_weighting: Literal["natural", "chi2r"] = "natural"
    #: Learn the correction separately per group of exposures (DESIGN,
    #: "Per-era learned terms"): ``none`` (one correction per order, shared
    #: by every exposure), ``era`` (the era labels of ``era_steps.tsv``: the
    #: instrument's eras plus its and ``extra_channel_breaks``' per-channel
    #: breaks), ``lsf_era`` (the eras of ``calibrations.lsf_map``), or a list
    #: of group start dates [YYYY-MM-DD, ...] (spectrograph-wide).
    correction_groups: GroupSpec = "none"
    #: Groups with fewer exposures than this are reported with a WARNING.
    group_min_exposures: int = 8


@dataclass(frozen=True)
class ObservedModel:
    #: Learn a static observed-frame factor exp(-dtau) per order, shared by
    #: every exposure and target (``ObservedCorrection``): the term that
    #: keeps observed-frame structure out of an inferred template on an
    #: instrument without an iodine cell. Off by default.
    enabled: bool = False
    node_kms: float = 1.0
    prior_sigma: float = 0.01
    smooth_sigma: float = 0.01
    #: ``template``: no component along the template's mean observed-frame
    #: imprint or its derivative (as ``model.iodine.gauge``); ``none``.
    gauge: Literal["none", "template"] = "template"
    gauge_kms: float = 30.0


@dataclass(frozen=True)
class TelluricModel:
    #: ``modelled``: per-exposure water column times the cleaned atlas;
    #: ``mask``: static mask where the atlas is below ``mask_threshold``;
    #: ``none``.
    model: Literal["modelled", "mask", "none"] = "modelled"
    mask_threshold: float = 0.98
    #: Atlas cleaned to 1 where it is above this (its noise floor).
    clean_threshold: float = 0.99
    #: Prior width of the per-exposure water column around 1 (atlas units).
    water_prior_sigma: float = 1.0
    #: Noise inflation per order index (e.g. water orders), {order: factor}.
    downweight: dict = field(default_factory=dict)


@dataclass(frozen=True)
class StarModel:
    #: ``fixed``: the tabulated template; ``modify``: regularized correction
    #: of it with per-order zero points; ``infer``: flat start.
    mode: Literal["fixed", "modify", "infer"] = "modify"
    oversample: float = 4.0
    prior_sigma: float | None = None
    smooth_sigma: float = 0.01
    fit_zero_points: bool = True
    #: Learn each ``modify`` / ``infer`` target's template separately per
    #: group of exposures; the choices of ``iodine.correction_groups``. The
    #: group templates of a target share its per-order zero points and are
    #: tied by a shift gauge (DESIGN, "Per-era learned terms").
    template_groups: GroupSpec = "none"
    #: Groups with fewer exposures than this are reported with a WARNING.
    group_min_exposures: int = 8


@dataclass(frozen=True)
class CtiModel:
    enabled: bool = False
    #: q_ref, s_ref [ADU], alpha, a1, l1, a2, l2 (None = KiwiSpec default).
    trap: tuple[float, ...] | None = None
    #: Peak-pixel ADU per extracted flux unit (None = default).
    signal_scale: float | None = None
    amplifier_column: float = 0.0
    transfer_offset: float = 51.0


@dataclass(frozen=True)
class BervPatternModel:
    """Smooth per-order function of the barycentric velocity, shared by all
    channels, as a velocity nuisance (Legendre degree 1..degree in
    BERV / scale)."""

    enabled: bool = False
    degree: int = 3
    scale_kms: float = 30.0


@dataclass(frozen=True)
class BlocksConfig:
    """How each (exposure, channel, order) trace is cut into fit blocks.

    One block per trace by default. ``split: N`` cuts the trace's fitted
    window into N equal pixel ranges (``max_pixels``: as many as needed for
    blocks of at most that many pixels), each a block of its own with its
    own continuum and other block-local parameters (velocity, iodine
    strength). The sub-blocks of a trace share the trace's wavelength
    solution (the same base curve, held perturbation), its LSF map (along
    the whole order) and the order's template and zero point; each has a
    fine grid of its own (a slice of the order's grid). Needs
    ``wavelength.fit_perturbation: false``: a perturbation fitted per
    sub-block would no longer be one wavelength solution per trace, unless
    ``local_wavelength``: each sub-block then fits its own low-degree
    perturbation (``wavelength.degree`` <= 2: a local offset and
    dispersion), as chunk-based iodine codes do."""

    split: int = 1
    max_pixels: int | None = None
    local_wavelength: bool = False


@dataclass(frozen=True)
class ModelConfig:
    grid_step_kms: float = 0.25
    #: Offset of the fine grid by this fraction of its step (grid-phase check).
    grid_phase: float = 0.0
    #: Pixel sampling of the model: ``average`` (physical) or ``point``.
    sampling: Literal["average", "point"] = "average"
    #: Order indices; None = the arm's rv_orders.
    orders: tuple[int, ...] | None = None
    channels: tuple[str, ...] | None = None
    #: Wavelength margin dropped at each order end [Angstrom].
    buffer_angstrom: float = 2.0
    #: Vacuum wavelength bands [nm] left out of every block's fit, as
    #: [[lo, hi], ...] (e.g. a telluric water band and the Na D lines,
    #: [[579.7, 595.8]]). A block left with fewer than max(50, 10%) of its
    #: pixels is dropped (log ``excluded_band``). Empty: nothing excluded.
    exclude_nm: tuple[tuple[float, ...], ...] = ()
    continuum_degree: int = 2
    wavelength: WavelengthModel = field(default_factory=WavelengthModel)
    lsf: LsfModel = field(default_factory=LsfModel)
    iodine: IodineModel = field(default_factory=IodineModel)
    telluric: TelluricModel = field(default_factory=TelluricModel)
    observed: ObservedModel = field(default_factory=ObservedModel)
    star: StarModel = field(default_factory=StarModel)
    cti: CtiModel = field(default_factory=CtiModel)
    detector_map: bool = False
    berv_pattern: BervPatternModel = field(default_factory=BervPatternModel)
    blocks: BlocksConfig = field(default_factory=BlocksConfig)


@dataclass(frozen=True)
class SolverConfig:
    sweeps: int = 10
    #: Stop when the largest change of an (exposure, channel) velocity
    #: between sweeps is below this [m/s].
    tol_mps: float = 0.05
    processes: int = 4
    #: A previous run's state file to start from (warm start).
    warm_start: str | None = None
    #: The warm state was made with another wavelength model (base, degree,
    #: era definition): ``reset`` drops its per-block wavelength
    #: coefficients (logged; those blocks get the cold search and fit),
    #: ``error`` refuses to start, ``keep`` loads them anyway when only the
    #: degree differs (a change of base curve, distortion, stored table,
    #: static table or era map still resets them, with a warning).
    warm_start_wavelength: Literal["reset", "error", "keep"] = "reset"
    #: ``model.buffer_angstrom`` of the run that wrote the warm state, for
    #: states saved before block spans were stored: a trace's wavelength
    #: coefficients are in the coordinate of its fitted window, which the
    #: buffer sets. None: this run's buffer. States with spans carry their
    #: windows and ignore it.
    warm_start_buffer_angstrom: float | None = None
    #: Write ``simulated.npz`` and stop: from the warm state, every block's
    #: model with the star at one constant velocity per (target, order) (the
    #: median of its blocks'), plus Gaussian noise of the data's errors
    #: (``simulate_noise``). A later run reads it with
    #: ``inputs.simulated_flux``: data with the instrument model of the warm
    #: state and no velocity signal, to test what the solver itself puts in.
    #: The warm state's fractional residuals per block go to ``residuals.npz``.
    simulate: bool = False
    simulate_noise: bool = True
    simulate_seed: int = 1
    max_iter_block: int = 30
    #: Blocks enter the template step only if converged, frac_rms below
    #: this, and their combined velocity within ``template_max_dev_mps`` of
    #: the median.
    template_max_frac_rms: float = 0.15
    template_max_dev_mps: float = 1000.0
    #: Over-relaxation factor of the template update (1 = plain alternation;
    #: ~1.2-1.4 speeds up a slowly converging alternation).
    relaxation: float = 1.0
    #: Consistency gate on the (exposure, channel) velocities before they
    #: enter the convergence metric and the template step (0 = off): keep out
    #: a channel whose scatter-inflated error (block chi2_r Birge ratio) is
    #: more than ``channel_max_err_factor`` times the median one, or whose
    #: difference from its exposure's other channels deviates from that
    #: channel's usual difference by more than ``channel_max_dev_sigma``
    #: (robust spread and its own error combined).
    channel_max_err_factor: float = 10.0
    channel_max_dev_sigma: float = 5.0
    #: Also keep out a channel whose velocity rests on fewer than this
    #: fraction of the median number of usable blocks of that channel's
    #: velocities (0 = off).
    channel_min_block_frac: float = 0.25
    #: Frames whose gas-cell state is assumed, not measured (instrument
    #: ``header.gas_cell_state_assumed``): gate a channel whose median fitted
    #: iodine strength k is below this (about 1 with the cell in, 0 with it
    #: out; 0 = no check).
    assumed_gas_cell_min_k: float = 0.5


@dataclass(frozen=True)
class OutputConfig:
    #: Segment velocities per block (equal pixel fractions).
    segments: int = 4
    projection: bool = True
    #: Per-segment continuum freedom in the projection: a polynomial of
    #: this degree in each segment's own pixel coordinate, as nuisances
    #: (None: the block's continuum only).
    segment_continuum: int | None = None
    #: Segments with fewer than this fraction of their pixels unmasked get
    #: NaN velocities and covariances.
    segment_min_good: float = 0.1
    #: Segments whose velocity column is (nearly) a combination of the
    #: other columns of the projection (variance inflation factor above
    #: this, or not identifiable) get NaN velocities and ``vseg_flag`` 2.
    segment_max_vif: float = 1e4
    #: Per-(exposure, channel) line-shape moments with covariance, written
    #: to ``shape.fits`` (DESIGN, "Line-shape diagnostic"); costs a second
    #: projection of every block.
    shape_diagnostic: bool = False
    #: Shape terms of that diagnostic with a variance inflation factor above
    #: this are not identifiable (NaN, flag 2).
    shape_max_vif: float = 1e4
    #: Terms of that diagnostic (None: all of
    #: ``specfast.doppler.shapediag.DIAG_TERMS``).
    shape_terms: tuple[str, ...] | None = None


@dataclass(frozen=True)
class ErrorModelRunConfig:
    """A fitted block error model (:mod:`specfast.errmodel`, ``specfast-errmodel
    fit``): after the fit the engine re-combines the block velocities with
    weights ``1 / var_b`` into ``exposures_errmodel.fits``."""

    #: The model file (JSON or NPZ).
    file: str
    #: Side table of covariate columns (CSV/FITS) joined to the blocks on
    #: file / target / channel / order / sub (e.g. cell, teff_bin, snr).
    covariates_table: str | None = None


@dataclass(frozen=True)
class DopplerRunConfig:
    schema_version: int
    instrument: str
    output: str
    star: StarConfig
    calibrations: CalibrationsConfig
    inputs: InputsConfig = field(default_factory=InputsConfig)
    model: ModelConfig = field(default_factory=ModelConfig)
    solver: SolverConfig = field(default_factory=SolverConfig)
    outputs: OutputConfig = field(default_factory=OutputConfig)
    #: Extra per-channel breaks (beyond the instrument's), for the
    #: combination: [{date: YYYY-MM-DD, channels: [..]}].
    extra_channel_breaks: tuple[dict, ...] = ()
    #: Extra per-channel exclusion windows: [{start, end, channels}].
    extra_excluded: tuple[dict, ...] = ()
    #: Multi-star run: the targets. Then ``star`` only names the run, and
    #: ``inputs.name_contains`` / ``inputs.frame_list``,
    #: ``calibrations.template`` and ``model.star.mode`` are taken per target.
    targets: tuple[TargetConfig, ...] = ()
    #: Re-weight the exposure velocities with a fitted block error model.
    error_model: ErrorModelRunConfig | None = None


def load_run_config(path: str | Path) -> DopplerRunConfig:
    data = strict_yaml_load(Path(path).read_text())
    return parse_run_config(data)


def parse_run_config(data: dict) -> DopplerRunConfig:
    if not isinstance(data, dict):
        raise ConfigError("run config: top level must be a mapping")
    cfg = build_dataclass(DopplerRunConfig, data)
    if cfg.schema_version != RUN_SCHEMA_VERSION:
        raise ConfigError(
            f"schema_version: this code reads {RUN_SCHEMA_VERSION}, got {cfg.schema_version}"
        )
    m = cfg.model
    if m.grid_step_kms <= 0:
        raise ConfigError("model.grid_step_kms must be > 0")
    for band in m.exclude_nm:
        if len(band) != 2 or not 0 < band[0] < band[1]:
            raise ConfigError(
                f"model.exclude_nm: each band is [lo, hi] with 0 < lo < hi, got {band}"
            )
    if m.lsf.model == "gaussian" and m.lsf.illumination != "none":
        raise ConfigError("model.lsf: a Gaussian LSF has no illumination kernel")
    if m.star.mode != "fixed" and m.berv_pattern.enabled and m.berv_pattern.degree < 1:
        raise ConfigError("model.berv_pattern.degree must be >= 1")
    if cfg.solver.simulate and not cfg.solver.warm_start:
        raise ConfigError("solver.simulate: needs solver.warm_start (the model to simulate)")
    if cfg.targets and m.berv_pattern.enabled:
        raise ConfigError("berv_pattern is per order for one star; not with targets")
    if cfg.targets and len({t.star.name for t in cfg.targets}) != len(cfg.targets):
        raise ConfigError("targets: star names must be unique")
    for t in cfg.targets:
        if t.mode in ("modify", "fixed") and not t.template:
            raise ConfigError(f"targets: {t.star.name}: mode {t.mode} needs a template")
        c = t.companion
        if c is not None:
            if t.mode != "fixed":
                raise ConfigError(f"targets: {t.star.name}: companion needs mode fixed")
            if not 0.0 < c.fraction < 1.0:
                raise ConfigError(f"targets: {t.star.name}: companion.fraction must be in (0, 1)")
            if c.v_range_kms <= 0:
                raise ConfigError(f"targets: {t.star.name}: companion.v_range_kms must be > 0")
    for name, spec, nmin in (
        ("model.iodine.correction_groups", m.iodine.correction_groups,
         m.iodine.group_min_exposures),
        ("model.star.template_groups", m.star.template_groups, m.star.group_min_exposures),
    ):  # fmt: skip
        if isinstance(spec, tuple):
            if not spec or list(spec) != sorted(set(spec)):
                raise ConfigError(f"{name}: a non-empty list of increasing dates")
        elif spec == "lsf_era" and not cfg.calibrations.lsf_map:
            raise ConfigError(f"{name}: lsf_era needs calibrations.lsf_map")
        if nmin < 1:
            raise ConfigError(f"{name.rsplit('.', 1)[0]}.group_min_exposures must be >= 1")
    modes = [t.mode for t in cfg.targets] if cfg.targets else [m.star.mode]
    if m.iodine.correction_groups != "none" and (
        m.iodine.learned_correction is False
        or (m.iodine.learned_correction is None and all(x == "fixed" for x in modes))
    ):
        raise ConfigError("model.iodine.correction_groups: needs a learned iodine correction")
    if m.observed.enabled:
        if m.observed.node_kms <= 0 or m.observed.prior_sigma <= 0 or m.observed.smooth_sigma <= 0:
            raise ConfigError("model.observed: node_kms, prior_sigma, smooth_sigma must be > 0")
        if not m.iodine.learn and m.iodine.learned_correction is not False:
            # one observatory step fits every learned term of an order
            raise ConfigError(
                "model.observed: learned with a fixed iodine correction (iodine.learn: "
                "false) is not supported; set iodine.learned_correction: false"
            )
    if m.star.template_groups != "none" and not any(x in ("modify", "infer") for x in modes):
        raise ConfigError("model.star.template_groups: no modify or infer target to group")
    b = m.blocks
    if b.split < 1:
        raise ConfigError("model.blocks.split must be >= 1")
    if b.max_pixels is not None and b.max_pixels < 50:
        raise ConfigError("model.blocks.max_pixels must be >= 50")
    if b.max_pixels is not None and b.split != 1:
        raise ConfigError("model.blocks: give split or max_pixels, not both")
    if b.local_wavelength and m.wavelength.degree > 2:
        raise ConfigError("model.blocks.local_wavelength needs wavelength.degree <= 2")
    if (
        (b.split > 1 or b.max_pixels is not None)
        and m.wavelength.fit_perturbation
        and not b.local_wavelength
    ):
        raise ConfigError(
            "model.blocks: sub-order blocks need wavelength.fit_perturbation: false "
            "(one wavelength solution per trace)"
        )
    o = cfg.outputs
    if o.segments < 1:
        raise ConfigError("outputs.segments must be >= 1")
    if o.segment_continuum is not None and o.segment_continuum < 0:
        raise ConfigError("outputs.segment_continuum must be >= 0 (or null)")
    if not o.segment_max_vif > 1.0:
        raise ConfigError("outputs.segment_max_vif must be > 1")
    if not 0.0 <= o.segment_min_good <= 1.0:
        raise ConfigError("outputs.segment_min_good must be in [0, 1]")
    if not o.shape_max_vif > 1.0:
        raise ConfigError("outputs.shape_max_vif must be > 1")
    if o.shape_terms is not None:
        from specfast.doppler.shapediag import DIAG_TERMS

        unknown = sorted(set(o.shape_terms) - set(DIAG_TERMS))
        if unknown or not o.shape_terms:
            raise ConfigError(f"outputs.shape_terms: unknown or empty {unknown}; know {DIAG_TERMS}")
    w = m.wavelength
    if w.base == "pipeline" and w.pipeline_table and w.static_table:
        raise ConfigError(
            "model.wavelength: static_table needs pipeline_table false (the stored "
            "pipeline wavelengths already hold the instrument's own positions)"
        )
    if w.base == "era_map":
        e = w.era_map
        if w.static_table:
            raise ConfigError("model.wavelength: static_table is not used with base era_map")
        if e.drift_order < 0 or e.drift_order > 4:
            raise ConfigError("model.wavelength.era_map.drift_order must be in 0..4")
        if e.min_frames < 1 or e.min_nights < 1 or e.iterations < 1 or e.clip_sigma <= 0:
            raise ConfigError(
                "model.wavelength.era_map: min_frames, min_nights, iterations >= 1 "
                "and clip_sigma > 0"
            )
        if list(e.breaks) != sorted(set(e.breaks)):
            raise ConfigError("model.wavelength.era_map.breaks: increasing dates")
        if e.source == "calibration" and not (e.calibration_frames or e.file):
            raise ConfigError(
                "model.wavelength.era_map: source calibration needs calibration_frames"
            )
    if cfg.inputs.manifest is None and cfg.inputs.directory is None:
        raise ConfigError("inputs: give a manifest or a directory")
    return cfg
