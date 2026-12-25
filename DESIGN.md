# specfast: architecture (draft 1, 2026-11-23)

Status: the skeleton is being built (2026-11-23). The test bed for experiments is the original pipeline code; this repository is the
replacement. Regression targets come from reproducing the test bed:
51 Peg K = 54.0 +/- 1.9 m/s (DSST); HD 122064 2.3 m/s per-exposure RMS
in the Wilson+19 window (3 telescopes).

## Goals

**Definition of done (JDE 2026-11-24).** The work ends with a plausible
explanation of the precision actually achieved, backed by simulations:
an error budget whose terms are each measured on the data or injected and
recovered in realistic simulations, adding up to the observed scatter,
and naming the limiting factor. That factor may be photon noise, an
irreducible noise term (stellar, atmospheric), or a time variation we
did not measure (illumination, temperature, an unlogged change). "Not at
the photon limit" is an acceptable ending only with the reason
identified; an unexplained residual is not. The photon limit remains the
aim for everything specfast itself controls.

1. Precise relative RVs from KiwiSpec iodine-in spectra, with honest
   error bars, across the whole 2015-2026 baseline (eras included).
2. Two stellar-template modes: an external template (DSST) and a
   template inferred from the star+iodine spectra alone (iShell style).
   A synthetic (Korg) template is the third mode and the bridge to
   stellar characterization.
3. Room to grow without rewrites:
   - wavelength solution and LSF predicted from the KiwiSpec optical
     design with fitted perturbations, shared across orders and fibres;
   - tellurics modelled, not only masked;
   - line-by-line velocities, so activity and spot confounders can be
     masked or modelled downstream;
   - a stellar-spectrum component in EXOZIPPy.
4. Out of scope: daytime-sky solar analysis (JDE). Any recheck of
   the test bed's daytime results is a one-off there, not a
   specfast feature.
5. Eventually G-CLEF, on Magellan and then GMT (JDE 2026-11-23). KiwiSpec
   is the first instrument, not the only one. We write both the
   extraction and the Doppler code for G-CLEF. Its differences:
   - no gas cell: simultaneous laser comb, etalon or ThAr, with the source
     chosen per fibre and per run (configuration, not instrument
     description); or early/late-night calibration for low precision. On
     GMT it rides two calibration fibres on the slit; on Magellan it is
     injected at the front end into the science/sky fibre pairs, so the
     sky fibre carries it (EPRV5 2023 poster);
   - two detectors split by a dichroic at ~540 nm; the 2021-12 optical
     design (the authority, JDE) covers 347-967 nm, not the ~1100 nm once
     quoted;
   - several observing modes, each its own fibre set: GMT PRV (seven
     pupil slices, one per mirror), NS-PRV, MR and HT; Magellan MR and HR
     (one science + one sky fibre), a 4-slice extreme-HR mode, and
     MagAO-X (one fibre, or a 16-spaxel IFU);
   - optical model: the G-CLEF Zemax/PyEchelle design
     (collaboration-private; never in this repo).

   So the instrument description (arms, detectors, orders, fibres and
   slices), the wavelength reference (iodine forward model, or drift from a
   simultaneous reference) and the LSF source (B stars, or calibration
   lines each exposure) must be pluggable, not built into the core.
6. No silent failures, no hidden global state, no environment variables
   that change the science; every product records its provenance.

## Two stages, one repository (JDE 2026-11-23)

specfast holds both the extraction and the Doppler code, as two stages
that meet only at a documented on-disk product:

    raw frames --[extract]--> ExtractedSpectrum --[doppler]--> velocities
                    ^                                  ^
                    +-------- Instrument description --+

- **Instrument description** (shared, data not code): arms (each with a
  detector and its order range), channels (a telescope fibre, a pupil
  slice, or a calibration fibre: comb, etalon, ThAr, sky), traces
  (channel x order), detector geometry, gain and read noise, and era
  breaks, and observing modes. KiwiSpec: one arm, four telescope
  channels, no modes. G-CLEF: two arms (blue/red, dichroic) and several
  modes. A mode names the channels that carry light, its fibre core,
  shape and field, its quoted resolving power and, per arm, its design
  resolving power, slit pitch and fibre-row offset along the dispersion.
  Channels are logical (S0 is the first science fibre of whichever mode
  is in use); a run selects the mode (`mode` in the run config, or the
  instrument's `default_mode`; Magellan has none, so a run must choose). Optical-model parameters are calibration products, not part
  of the public description when they derive from private design files.
  `specfast-zemax2instrument` (`specfast.optics`) derives the public facts
  (orders and their wavelength ranges per arm, detector format, resolving
  power, order spacing, slit pitch, and per mode its resolving power,
  pitch and row offset) from a Zemax design by ray tracing;
  everything else comes from an overrides file. The G-CLEF descriptions
  were made this way from the 2021-12 design.
- **Stage 1, extract**: raw frame plus calibration products (stacked bias,
  profiles, traces, scattered light, optional stacked flat) to an
  ExtractedSpectrum. Reference channels are extracted like any other.
- **ExtractedSpectrum** (the contract): per arm, arrays over
  (channel, order, pixel) of flux, variance and a bitmask; per-trace
  diagnostics (cross-dispersion width and centroid, profile chi2, halo);
  a normalized header (times, target, barycentric inputs, environment);
  optional wavelength per (channel, order, pixel) with its source;
  optionally, per trace, a sparse resolution matrix and flux covariance
  (spectro-perfectionism; see "Extraction modes"); and provenance. One multi-extension FITS file per exposure. Either stage
  can be replaced: the Doppler stage can run on another pipeline's
  extraction if it is converted to this product.
- **Stage 2, doppler**: forward model and fit (below), then combination.
  The wavelength reference is a component: an iodine cell inside the
  forward model (KiwiSpec), or a simultaneous reference whose drift is
  measured from the reference channels and applied to a calibration-lamp
  solution (G-CLEF). The LSF source is likewise pluggable: B-star frames
  (KiwiSpec) or calibration lines in the same exposure (G-CLEF).
- Package layout: `specfast.instrument`, `specfast.products`,
  `specfast.extract`, `specfast.doppler`, `specfast.combine`, plus shared
  `conventions`, `config` and `provenance` modules.

## The forward model

For one exposure e, fibre (telescope) f, order o, at detector pixel x:

    F(x) = C(x) * R(x) * Pixel_dx[ LSF(x) (x) ( S(lam * D_e) * I2(lam) * T_e(lam) ) ](x)

- `lam(x)`: the wavelength solution;
- `S`: stellar spectrum, Doppler factor `D_e = 1 / (1 + v_e/c)`
  (relativistic composition with the barycentric correction);
- `I2`: iodine cell transmission, with a strength scaling the optical
  depth, `I2 = exp(-k * tau_FTS)`;
- `T_e`: telluric transmission (observed frame);
- `(x)`: convolution with an LSF that can vary with x;
- `Pixel_dx[...]`: integration over the pixel, not point sampling, with
  pixel edges displaced by the detector map dx(p);
- `R`: detector response residual left after flat-fielding;
- `C`: continuum and blaze.

Four frames (JDE 2026-11-24). Each component lives in exactly one:

| Frame | Moves with | Components |
|---|---|---|
| Star (stellar rest) | RV + barycentric correction | stellar template, stellar-line masks |
| Observatory (observed wavelength) | nothing: fixed in wavelength | iodine, tellurics, sky emission |
| Spectrograph optics | the spectrum, when the optics change (MINERVA: the ~68 px remount shift) | wavelength solution, along-order distortion D(p), LSF, blaze |
| Detector (pixel) | nothing: fixed to the silicon | pixel-position map dx(p), response residual R(p), stitching, charge-transfer effects, bad pixels |

The frames separate only through relative motion. The star crosses the
pixels as the barycentric velocity changes over a year (KiwiSpec: about
0.7-1 km/s per pixel, so tens of pixels); the observatory frame does not.
A static detector-frame error therefore imitates a barycentric-velocity
dependent template error, and a template inferred while ignoring the
detector absorbs it. Iodine and tellurics share a frame and separate only
through priors and airmass/water scaling. Optics and detector separate
through optical changes (remounts, drifts) and, on a comb instrument,
through comb lines sampling every pixel phase.

Observatory-frame components are shared across targets (JDE 2026-11-25).
The iodine model (atlas plus any learned correction) and the telluric
species spectra are the same for every star. They are fitted once,
jointly, from every spectrum of every target, with only the
per-exposure scalings (water column, airmass) free per exposure. They
are not re-derived per star. Each target adds its own template and
barycentric track, so the shared terms are seen against many stellar
line patterns at many barycentric velocities. That breaks the
template/observatory degeneracy a single star leaves open (51 Peg's
BERV trend on a 9 km/s baseline; the tau Cet iodine-correction drift
that the template gauge projected out). Iodine-only B-star frames pin
the iodine terms with no stellar lines at all. A star with little
barycentric coverage then needs no gauge of its own: it inherits the
shared terms.

Optics parameters are not only per era (JDE 2026-11-24). Eras capture
discrete events (remounts, recabling, cleanings); between them the optics
follow the environment continuously: temperature (focus, flexure, grating
and glass), pressure (residual-gas index; matters during vacuum
outages), and the CCD and cell temperatures. So each optics-frame
parameter is era value + smooth function of per-exposure environment
covariates (bench/spectrograph temperatures, pressure, CCD temperature),
with the per-exposure free terms on top. Low-order wavelength drift is
absorbed by the per-exposure terms anyway; the environment model matters
for what they cannot absorb: LSF shape (thermal focus varies with field
position, unlike an illumination change) and the D(p) shape. Missing or
bad covariates (sensor dropouts, unregulated periods) must be flagged,
not filled.

The model is evaluated on a fine uniform grid in ln(lambda) (step about
0.05 km/s below 30 cm/s: a 0.25 km/s grid with the raw iodine scan
leaves 0.69 m/s; FINDINGS 2026-11-24, iodinfo). The iodine atlas is
interpolated linearly in transmission from its native samples, which
behave like bin averages (a cubic spline through them doubles chi2;
FINDINGS 2026-11-25, specfast joint model), and convergence is
tested by shifting the grid phase and changing the interpolation, not only
the step: at 0.25 km/s those choices move a trace by 3-5 m/s and an
exposure by ~1 m/s (FINDINGS 2026-11-25, cross-start). Requirement: < 0.1
m/s per exposure under both. The atlas is cell-averaged, never
point-sampled: its transmission is averaged over each grid cell from
several sub-samples. Point sampling at 0.25 km/s moves exposures by
2 m/s under a half-step phase shift, and still ~0.9 m/s per block at
0.0625. Grid 0.125 km/s with 4 sub-samples meets the requirement
(0.07 m/s; FINDINGS 2026-11-25, M1 follow-up). An external stellar
template coarser than the grid (DSST, 0.33 km/s) is cell-averaged the same
way: in the test bed, iodine and template both cell-averaged with cubic
pixel resampling reach 0.03 m/s at 0.25 km/s, while iodine alone leaves
0.33 (FINDINGS 2026-11-25, test-bed sampling). The model is then convolved,
then integrated onto pixels. Without a gas cell (G-CLEF) `I2 = 1`, and
`lam(x)` is the calibration solution shifted by the drift measured from
the simultaneous reference channels.

## Components

Each factor is a component behind one small interface. A component:

- declares its parameters, and for each one its **scope**: global,
  per era, per night, per exposure, per fibre, per order, per order
  segment, or a product of these (e.g. fibre x order);
- declares the **frame** it lives in: detector pixel, observed
  wavelength, barycentric or stellar rest frame;
- evaluates as a **pure function** of (parameter arrays, static data);
  it does no I/O and holds no mutable state;
- is written against plain array operations (no scipy interp1d inside
  the model), so the same code can later run under JAX or PyTensor for
  gradients. NumPy is the first backend.

| Component | First implementation | Later implementations |
|---|---|---|
| Wavelength | polynomial in pixel, per (exposure, fibre, order); degree configurable (default > 2) | optical model: grating equation plus a camera/distortion map derived from the Zemax design, with a few low-order perturbation terms shared by all orders and fibres, per exposure or night |
| LSF | (with a resolution matrix in the product: apply it, no free LSF) Gaussian, sigma per (fibre, order) frozen from the B-star calibration, constant in km/s (a static along-order width gradient was tested 2026-11-22 and gains nothing; see FINDINGS) | Gauss-Hermite or sum of Gaussians; shape from the optical model times a fitted perturbation. Required for 1 m/s and below: a per-exposure h3 shared smoothly across orders (an unfitted h3 change of 0.01 is 17 m/s; fitting it costs 8-14% in sigma); static shape pooled over exposures to ~0.002 (30 cm/s). Static per-era Gauss-Hermite maps from the B stars beat every per-exposure variant on the uncorrected baseline, but are neutral to worse in the full v5 chain (FINDINGS 2026-11-25, threeway); the default stays the frozen B-star sigma until a map passes the full chain. A per-exposure kernel fitted on star frames absorbs BERV/season template mismatch, so it runs only under a hierarchical per (telescope, era) prior, with enough traces, and is switched on where a feed problem is known |
| Iodine | NIST 2018-08 FTS scan (exact vacuum, native wavenumber grid; 4950-6450 A), optical-depth strength. Never I2_0.1 uncorrected (+/-300 m/s air-dispersion error) | per-era atlas, cell temperature term; optional learned observer-frame correction (halves chi2, no RV gain so far) |
| Telluric | static mask from the atlas at T < 0.98-0.99 (threshold barely matters); orders 18-20 (590 nm water band) masked harder or down-weighted; per-exposure spectral water column saved as a diagnostic | fitted H2O columns from a line-by-line model (TAPAS / molecfit style) with its own line shapes; an atlas raised to a power fails (atlas noise, and one column can't fit the water band) |
| Star | DSST template; inferred template | Korg synthetic spectrum from (Teff, logg, abundances, vsini, macroturbulence) |
| Continuum | blaze function times a spline or higher-order term able to follow 10-20 A structure (a quadratic leaves ~1% rms) | per-era learned shape |
| Detector | none: flat-fielded, bad pixels masked; stitching steps < 0.02 px measured on KiwiSpec (FINDINGS 2026-11-20) | pixel-position map dx(p) and response residual R(p) per detector, from comb/etalon lines or flats, as a calibration product with an optional fitted perturbation |
| Masks / weights | telluric, sky emission ([O I] 5577), bad pixels, template artefacts | stellar-line masks chosen by activity sensitivity |

Masks and weights compose as per-pixel layers, each defined in its own
frame (tellurics in the observed frame, stellar lines in the stellar rest
frame) and mapped to pixels for every exposure.

## Fitting

- **Problem assembly**: a configuration names the components, which
  parameters are free, and how they are shared across blocks. The
  engine builds one parameter vector and a block-sparse Jacobian.
- **Velocity granularity**: the wavelength solution and LSF are
  per order (or shared across orders later), but velocities are fitted
  per segment of an order, and per line if asked. The review found
  ~113 m/s of static structure between segments of one order that a
  single whole-order velocity cannot absorb; segments sharing one
  wavelength solution keep the whole-order stability.
- **Solver**: bounded nonlinear least squares, per order in parallel at
  first. When parameters are shared across orders (the optical model),
  the engine solves the shared block and the per-order blocks
  alternately, or jointly with the sparse Jacobian.
- **Outputs per exposure**: every segment velocity with its covariance,
  the fitted nuisance parameters, residuals and quality flags. Nothing
  is discarded at this stage; the combination stage decides.
- **Blaze**: the engine assumes blaze-flattened orders, or blocks short
  enough that the low-order continuum absorbs the blaze. NEID L1 keeps
  the blaze (a factor ~50 along an order), so converters divide by it.

## Templates

- **DSST**: load, validate, record provenance.
- **Inferred**: the template is a free spectrum on a fine grid, fitted
  jointly across many iodine-in exposures whose barycentric velocities
  differ, with regularization; iterate template and RVs. Exposures
  without iodine (where they exist) are a stronger prior. This is the
  mode for TOIs without a DSST template.
  Cold start (2026-12-04): the engine stacks the data at the start
  velocities (catalogue velocity plus barycentric correction) into a
  first template before the first velocity fit; a flat template carries
  no velocity information.
- **Synthetic (Korg)**: a precomputed grid or emulator for speed; Korg
  itself is Julia, called out of process, never inside the fit loop.
- **Template zero-points are a template property.** Each DSST carries
  per-order (and per-segment) wavelength zero-point errors of 40-100 m/s,
  common to all telescopes and shared within a Keck template run
  (FINDINGS 2026-11-24). Fit one offset per (template, order[, segment]),
  shared by all fibres, and store it with the template, not the
  instrument; per-(fibre, order) offsets then only carry 5-17 m/s.
  Inferred templates remove these errors at the source and are the
  preferred mode; on a comb-calibrated instrument (G-CLEF) they are the
  only way to avoid per-order template offsets.

### Several stars in one spectrum (multi-star mode; JDE 2026-12-08)

Many targets are blends: a spectroscopic binary, a wide companion inside
the slit or fibre, a hierarchical triple. A single template then fits the
light-weighted blend; a planet on one star is diluted and its host cannot
be named. Multi-star mode models the stars' light as a sum.

**Model.** The star factor of a target with components k = 1..K becomes

    S(lambda) = sum_k a_k(lambda) S_k(lambda (1 + z_bary) / (1 + v_k / c))

on the fine grid, before the observatory-frame factors and the LSF:

- ``S_k``: each component's rest-frame template, as now (``fixed``,
  ``modify`` or ``infer``). The model is linear in each ``S_k``, so the
  template solver stacks the components' nodes: block-diagonal priors,
  data terms coupled through the blend;
- ``v_k``: one velocity per component per exposure (per segment, as now).
  A component may be declared ``static``: one velocity for all exposures,
  e.g. a distant companion (TOI-1131 B);
- ``a_k(lambda)``: light fractions, ``sum_k a_k = 1`` (the continuum
  carries the total). Per (exposure, order), linear in wavelength across
  the order, with a prior around a per-target value. The light ratio of a
  pair resolved on the sky changes with seeing and guiding (slit or fibre
  losses differ); an unresolved pair's does not.

**Degeneracies** (the separability check, generalized):

1. Component vs observatory frame: each component's barycentric spread,
   as now (``separability.tsv``, one row per component).
2. Component vs component: two learned templates are separable only
   through the spread of their velocity difference ``v_j - v_k`` across
   exposures. Use the same metric with ``v_j - v_k`` in place of the
   barycentric velocity. A pair with a constant difference (a
   long-period binary, e.g. TOI-4633, P ~ 231 yr) cannot have both
   templates learned: any line can be given to either star. Such
   components take fixed or tightly regularized (``modify``) templates,
   e.g. synthetic spectra at their own Teff / log g / [Fe/H], or one
   learned blend split by a synthetic ratio.
3. Light fraction vs line depth: a fraction and its template's depth
   trade off. Fix the gauge with the fraction prior or with fixed-depth
   templates.

What survives a constant separation: per-exposure *changes* of ``v_A``
and ``v_B``, because the blend's profile moves differently when one star
moves. With known templates, two equal G dwarfs 4 km/s apart at R ~
48,000 and S/N 100 give sigma(v_A) ~ 4.3 m/s per exposure, against 2.5
m/s for the blend (photon noise only; correlation of v_A and v_B -0.33).
Below ~2 km/s it degrades quickly: 6.7 m/s at 2 km/s, 12.5 at 1 km/s.
Template mismatch is then a nearly constant bias on each component's
velocity, since the separation hardly changes. The error model must still
be checked with injections.

**Acceptance.**
- (a) K = 1 reproduces the single-star engine exactly.
- (b) Synthetic blends: a planet injected on A is recovered on A and not
  on B, for separations 2-20 km/s and light ratios 1-0.2, with honest
  errors.
- (c) TOI-1131 (HIRES): its AO companion B is recovered as static (-36.9
  km/s heliocentric, ~22% of A's line strength) while A follows its
  1360-d orbit.
- (d) TOI-4633: per-star velocities, compared with the blended ones.

**Outputs.**
- ``exposures.fits`` gains a ``component`` column (one row per exposure,
  channel and component).
- ``blocks.fits`` gets per-component ``v``, ``v_err`` and the light
  fractions.
- ``separability.tsv`` gets the component pairs.

**Phase 1 (implemented): two stars, fixed templates.** A ``fixed`` target
may name a ``companion`` (``template``, ``fraction``, ``rv_kms``,
``static``, ``fit_fraction``). Its star factor is the ``star``/``blend``
component, ``(1 - f) S_A(v) + f S_B(v2)``. ``f`` is one number for the
whole block, not yet linear in wavelength. It is held at ``fraction``
unless ``fit_fraction``. ``v2`` is fitted per block unless ``static``.
The companion template is cut to ``v_range_kms`` around ``rv_kms``. A
block whose ``v2`` reaches that limit is marked not converged and logged
(``companion_v_range``), since past the cut the template is flat.
Targets without a companion still use ``StarTemplate``, so (a) holds by
construction. ``v`` stays star A's velocity: the ``v`` / ``v_err`` columns
and the order-offset solution are unchanged. The companion adds the
``v2``, ``v2_err``, ``f`` and ``f_err`` columns to ``blocks.fits``. In
``exposures.fits`` it adds ``v2`` and ``v2_err``, an inverse-variance mean
of the converged blocks after a 5 x MAD clip, scaled by the Birge ratio,
with no per-order zero points. It also adds ``f``, the median over those
blocks. The per-segment projection marginalizes ``v2`` and ``f``. Learned
(``modify`` / ``infer``) components, K > 2 and the component-pair
separability check come later.

## Stellar signals (JDE 2026-11-24)

The remaining MINERVA term is a night-to-night excess common to all
telescopes; stellar jitter is a prime candidate and is first estimated
from the literature for these well-studied stars. Mitigation is designed
around what distinguishes the signals:
- a planet's Doppler shift is achromatic and identical for every line;
- spots and plage are chromatic and line-dependent (depth, formation
  height, magnetic sensitivity), and change line shapes as they cross the
  disc (Doppler-tomography-like distortions in the star frame);
- optics vary with wavelength but not in time (the per-era maps);
- the instrument's time variation lives in the instrument frame, the
  star's in the star frame (separated by the barycentric spread).
So the Doppler stage keeps line- or segment-level velocities with their
covariance, supports masks chosen by activity sensitivity (selected on
held-out data), fits an optional chromatic RV term, and carries a
star-frame line-shape term separate from the instrument LSF.

Standard outputs per exposure and trace, beyond v (FINDINGS 2026-11-24,
activity):
1. A joint residual projection on the model derivatives: v, wavelength,
   iodine strength and continuum; instrument-frame LSF terms (width, h3),
   acting on star x iodine; star-frame terms (template broadening, skew,
   line-depth scaling), acting on the template only. Coefficients and
   covariances are stored.
2. Star-frame residual accumulators on a fixed rest-frame grid, so
   line-by-line velocities and line-core indices can be formed for any
   line list without refitting.
3. Per-order and per-segment velocities with covariances; a chromatic term
   as a per-exposure slope in 1/lambda plus static per-(template, order)
   offsets.
4. Common-signal statistics from fibre (or half-exposure) splits as the
   standard test of any indicator; scoring always held out (alternate
   seasons), never on the nights used for tuning.
5. Instrument-common nightly modes (chromatic slope, per-order scatter, LSF
   width, line depth: 5-10x the expected stellar chromatic signal on
   MINERVA) are modelled as instrument terms shared across fibres, with
   priors, before any stellar attribution.
6. Validation on NEID solar data first, with SDO/HMI spot and plage
   coverage and the disc-integrated activity RV as ground truth: a method
   must recover the known solar activity RV in held-out time (report the
   recovered fraction and the false-correction rate on quiet intervals)
   before it is used on MINERVA.

## Line-shape diagnostic (2026-12-05)

Purpose: give instrument sessions, per (exposure, channel), the line-shape
moments with errors, so that per-visit RV residuals can be regressed on them
under locked pre-registrations. The motivating cases are an unexplained,
achromatic per-visit RV term suspected to come from per-exposure fibre
illumination or LSF changes (feed flexure times differential atmospheric
refraction, with a spectrograph that has no flexure of its own), and the
night-to-night, instrument-common shape modes (LSF width, skew, line depth)
seen on the test bed and on NEID (FINDINGS 2026-11-24, "frame-separated
shape terms"; 2026-11-25, static LSF vs per-exposure illumination kernel).
The diagnostic only measures. It changes no velocity.

**Method** (`specfast.doppler.shapediag`). Each block's residual, at the
engine's converged block solution, is projected jointly on the block
velocity, the block's local nuisances (wavelength, iodine strength,
continuum) and the shape terms. This is `fastfit.project_block` with one
segment, solved by its column-scaled SVD, never the normal equations. A
shape column that is not identifiable, or whose variance inflation factor
exceeds `shape_max_vif` (default 1e4) against all other columns, velocity
included, is dropped before the solve. It is then NaN with flag 2, and it
never costs the block its velocity. The per-block vectors `[dv, moments]`,
with their full covariance, are combined per (exposure, channel) by
generalized least squares. NaN components are skipped, and a component
that no block identifies stays NaN with flag 2.

Option: `outputs.shape_diagnostic: true`, with `outputs.shape_terms`
(default: all) and `outputs.shape_max_vif`. It writes `shape.fits`, one row
per (exposure, channel), and costs a second projection of every block.
`blocks.fits` is unchanged by the option. Read the file with
`Table.read(..., mask_invalid=False)` to keep NaN as NaN.

| Column | Meaning |
|---|---|
| file, channel, target, mjd_mid_utc | exposure identity |
| v, v_err | the engine's exposure velocity (as in exposures.fits) |
| nblocks | blocks with a projection |
| dv, dv_err | change of the velocity when the shape terms are fitted with it [m/s] |
| `<t>`, `<t>_err` | moment and its 1-sigma error, for each term `t` |
| `<t>_flag` | 0 ok; 1 the LSF model has no such freedom; 2 not identifiable (degenerate); 3 no blocks |
| `leak_<t>` | d v_engine / d t: velocity that a unit true change of `t` puts into the engine velocity |
| cov | flattened (1 + m)^2 covariance, in the order of meta COVORDER (`dv`, terms) |
| chi2, dof, chi2r | the block estimates about the exposure combination |

The terms and their units: `lsf_width` (fractional change of the LSF width,
all nodes), `lsf_h3`, `lsf_h4` (Gauss-Hermite coefficient changes),
`lsf_shift` (LSF centroid shift, m/s, redward positive), `star_broad`
(d(sigma^2/2) of the template, (km/s)^2), `star_skew` ((km/s)^3) and
`star_depth` (line-depth scaling). The LSF terms act on star times cell in
the instrument frame. The star terms act on the template only. The terms
are defined relative to the fitted model. With a per-exposure illumination
kernel on (`lsf.illumination: gh | basis`), the moments measure what the
kernel did not absorb. For the total per-exposure change, add the `illum`
column of blocks.fits, which uses a different parametrization (cumulants at
a reference width), or run with `illumination: none`.

**dv and leak.** The engine fits no shape terms. Under the linear model its
velocity is the joint estimate conditioned on zero shape change:
v_engine = v_joint - C_vs C_ss^-1 s_hat. Two things follow:
- its noise is uncorrelated with the moments' noise. It is therefore the
  right dependent variable for a regression on the moments, with
  `xy_cov = 0`;
- a true shape change s moves it by `leak . s`, with
  `leak = -C_vs C_ss^-1`. This is the slope the model itself predicts for a
  regression of RV residuals on a moment.

`dv` (about `-leak . s_hat`) is the correction that fitting the shape terms
would make. If you regress the joint velocity `v + dv` instead, pass
`xy_cov = cov(dv, moments)`. Per exposure, `leak` comes from the combined
covariance, so it holds for the inverse-variance combination of the
blocks. The engine's own combination, with order offsets and gates, agrees
only approximately.

**What is identifiable, and what is not.**
- *LSF width, h3 and h4*: identifiable, with or without a gas cell. They
  distort every line, and that distortion is not a shift. h3 is an odd
  moment, though, and moves the line centroid, so it is strongly correlated
  with the velocity. On star-only spectra with a fixed wavelength solution,
  fitting the terms raised the synthetic block velocity error from 0.7 to
  4 m/s. With a gas cell the rise was from 1.3 to 2.0 m/s.
- *LSF centroid shift*: an achromatic centroid shift moves every line,
  stellar and cell alike, by the same amount, so it is a shift of the
  wavelength solution.
  - With the per-block wavelength perturbation free, it is degenerate with
    the wavelength coefficients (flag 2).
  - With the wavelength fixed by a calibration and no gas cell, it is
    degenerate with the velocity (flag 2). Within an exposure, an
    achromatic centroid shift *is* an RV.
  - Only with a gas cell and a fixed wavelength solution is it identifiable.
    Then the cell lines move with it and not with the star (synthetic:
    about 1 m/s per block at S/N 1000).

  The consequence for a simultaneous-reference instrument: a shift of the
  science fibre's illumination that the reference fibre does not share
  cannot be seen in the science spectrum. Only a reference fibre or
  calibration that shares the illumination change, or a gas cell, can
  constrain it. The per-visit term can still be *correlated* with the even
  moments (width, h4) and with h3, which is what the regression tests.
- *Star-frame broadening and skew vs LSF width and h3*: when every line is
  stellar, broadening the template and widening the LSF change every line
  alike (the same for skew). Without a gas cell, `star_broad` and
  `star_skew` are not fitted (NaN, flag 2), and `lsf_width` and `lsf_h3`
  then measure the total line-width and skew change, whatever its frame.
  The barycentric spread separates the frames across exposures. A
  per-exposure diagnostic cannot use that. With a gas cell, both sets are
  measured.
- *Line depth*: changes equivalent widths, which width and skew changes do
  not. It is identifiable in both cases.
- *Gaussian LSF*: h3, h4 have no derivative (flag 1). Width and shift do.

**Accuracy (synthetic tests, `tests/test_shapediag.py`).** Setup: 4 blocks,
S/N 1000 per pixel, a Gauss-Hermite LSF varying along the order, a gas
cell, and a free wavelength perturbation. Per-exposure LSF width and h3
changes of up to 0.012 are recovered with pulls within 2.2 sigma. The
errors are about 4e-4 in width and 3e-4 in h3. Noise-free recovery is
within 3%.
- A 40 m/s velocity shift goes entirely into dv. It moves the moments by
  less than 1e-9 sigma.
- A width and h3 change of 0.01 each moves the engine velocity by
  +12.8 m/s, against +12.5 predicted by `leak`. The joint velocity stays
  within 0.25 m/s (0.12 sigma) of the truth. The residual is second order:
  the projection is linear about the engine's solution.

**Per-visit use.** These helpers are generic, with no instrument
constants:
- `group_visits(time, target, gap)` labels visits. A new visit starts when
  the target changes, in time order over all targets, or when the gap is
  exceeded.
- `visit_means(groups, x, cov)` gives generalized least-squares means with
  covariance, plus the within-visit chi2.
- `regress(y, y_err, X, X_cov, xy_cov, tau=...)` regresses y on the chosen
  moments. Its estimator is weighted least squares corrected for the
  moments' noise (normal matrix minus sum w X_cov), so the slope is not
  attenuated. The weights include the moments' noise through the slope, and
  an extra scatter `tau` that is either fixed (pre-registered) or set so
  that the reduced chi2 is 1.
  - Synthetic checks: an injected slope of 5 is recovered as 4.74 +- 0.22,
    against an attenuated plain-WLS slope. Under the null, z has mean -0.05,
    sd 0.98, and 4% of |z| > 2 (200 trials of 60 visits).

```python
from astropy.table import Table
from specfast.doppler.shapediag import group_visits, regress, table_vectors, visit_means

t = Table.read("shape.fits", mask_invalid=False)
t = t[t["channel"] == "A"]                       # or loop over channels
x, C = table_vectors(t, ["lsf_width", "lsf_h3"])  # (n, 2), (n, 2, 2)
lab = group_visits(t["mjd_mid_utc"], t["target"], gap=0.1)   # days
mom = visit_means(lab, x, cov=C)
rv = visit_means(lab, resid, err=resid_err)      # per-exposure RV residuals
fit = regress(rv["mean"], rv["err"], mom["mean"], X_cov=mom["cov"],
              names=["lsf_width", "lsf_h3"], tau="chi2")
fit["coef"], fit["err"], fit["z"], fit["tau"]
```

Check the per-exposure `chi2r` (much above 1: the shape change differs
between blocks, so it is chromatic or order-dependent rather than a common
mode) and the flags before using a column. Instrument data are run by the
instrument sessions under their pre-registrations, not here.

## Mask CCF: a baseline, a flag and a fallback (2026-12-16)

`specfast.doppler.maskccf` is a classic depth-weighted binary-mask CCF,
kept apart from the engine. It is not a second estimator inside the
forward model, and it never feeds the engine. Its uses:

1. **Fallback, pre-registered, non-iodine only.** For a star whose
   barycentric spread is too small for the engine to learn a template.
   It is adopted only if a locked test shows it beats the engine's
   degraded options. On KiwiSpec and HIRES the iodine band
   (`gas_cell_band_nm`) covers nearly every order, and the precise
   wavelength scale comes from the iodine model inside the engine, so the
   CCF has no fallback role there.
2. **Baseline:** what a standard CCF gives on the same frames.
3. **Per-night disagreement flag:** a night where the CCF and the engine
   disagree beyond their errors is worth a look.

Choices:

- **Mask:** clean lines of `data/neid_solar_line_atlas.csv`, weighted by
  depth, with order-overlap duplicates merged. Its wavelengths are
  observed solar positions, so the zero point is arbitrary: only
  differences mean anything.
- **CCF:** per order, boxes one pixel wide, with exact overlap fractions.
  The CCF is a sparse linear map of the pixel fluxes, so its errors are
  propagated exactly, through the Gaussian-plus-line fit's gain, to the
  centre. The CCF's own points are correlated, and the fit's covariance
  alone would understate the error (synthetic tests: by 14%).
- **The line set is fixed per time series** (`line_range_kms`).
  Otherwise lines crossing the order edges as the barycentric velocity
  changes move the zero point by about 1 m/s. The velocity grid sits on
  whole multiples of its step.
- **Orders:** for one frame, an inverse-variance mean. For a time series,
  `combine_series`: one order set for the series, per-order zero points
  fitted over the series, and a clip only on residuals after the zero
  points. The NEID tau Ceti regression arm against the DRP showed why. Order
  zero points differ by about 100 m/s, and a per-frame clip on raw
  velocities dropped two offset orders in some frames and not others:
  8.6 m/s rms against the DRP, against 1.3 m/s with a fixed order set.
  The reduced chi-square is reported, not folded into the error.
- **Output is topocentric** (`c z_meas`, as the engine's). `barycentric_z`
  is a separate implementation (`(1 + beta.n) / dtau/dt`, Sun and Earth
  potentials, parallax of the line of sight), cross-checked against the
  engine's astropy-based provisional correction: they agree to 2 mm/s for a
  distant star and within a few cm/s for tau Ceti, where the engine drops
  the parallax. Against NEID's DRP (barycorrpy) on 122 tau Ceti frames it
  differs by a constant +2.8 m/s, with 0.27 m/s rms (timing). The constant
  is not yet explained: a gravitational or time-scale convention is the
  first suspect (the Sun's potential at 1 AU is 2.96 m/s). It does not
  matter for differential use, but it must be settled before any absolute
  comparison. The engine's raw redshifts still take their barycentric
  correction downstream (EXOZIPPy). The CCF's correction is for
  comparisons inside specfast's studies.

## Combination

- Joint solve of the per-segment velocities: v = RV_e + O_(group, era),
  with error model sigma^2 = beta^2 sigma_i^2 + s^2 (beta < 1 allowed),
  offsets marginalized and their uncertainty propagated into the RV
  covariance. A known signal (an orbit) can be solved jointly.
- Era breaks are configuration, with defaults from the instrument log.
- Era zero-points shared by several stars are set by the star with most
  data, so a star-dependent step lands on the others. The engine writes
  the star-differential table (`era_steps.tsv`, `specfast.combine.
  era_steps`): per channel and era, each star's step relative to a
  reference era, and pairwise star differences with errors from the
  night-averaged scatter, flagged beyond 3 sigma.
- The engine's (exposure, channel) velocity error is the formal one times
  the Birge ratio sqrt(max(1, chi2_r)) of its block velocities, so a
  trace whose blocks disagree cannot pass as well measured; channels with
  an outlying error or channel differential are kept out of the template
  step and the convergence metric (`solver.channel_max_*`).
- One code path for those velocities: each sweep calls
  `engine.exposure_velocities` (block cuts, combination, scatter
  inflation, channel gate, iodine check), and
  `engine.recompute_exposure_velocities(out_dir, cfg)` runs it on a
  finished run's `blocks.fits`, reproducing `exposures.fits` exactly with
  the run's own configuration, or with other gate settings without
  refitting any spectrum.
- Line-by-line and activity indicators are computed here from stored
  segment or line velocities, without refitting spectra.
- **Gauge (2026-12-18).** With offsets per (group, era), one star cannot
  tell an era step from a change of all that era's offsets: each connected
  set of eras adds a degeneracy. The `gauge="rv"` choice in
  `specfast.combine.combine` (sum of RVs = 0) fixes only the overall
  constant and takes the pseudo-inverse's minimum-norm split of the rest,
  so where an era step lands is an artefact (a true 100 m/s step came
  back as 49 +- 0.07 m/s). The default, `gauge="era"` (since 2026-12-24),
  fixes the weighted mean offset to zero within each connected set (one per era when eras split the
  exposures, fewer when an exposure has measurements in two eras, as at a
  per-channel break), exactly one row per degeneracy, so the fit is the
  same and only the split changes: each era's level stays in its RVs,
  for `era_zero_points` or a multi-star fit. The alternative, offsets per
  group shared across eras plus explicit era steps, was not taken: for
  one star the era steps are just as degenerate with the RVs, so it needs
  the same extra constraint and in addition assumes the offsets do not
  change at a break, which is what an era break means they may do.
  Under either gauge the step between connected sets is not measured, and
  the result says so: `component` labels each exposure's set, the
  covariance between sets is NaN, and `combine` warns. The
  engine's own combination (`template.combine_velocities`: one offset per
  order shared by every era) is unchanged.

## Error model

`specfast.errmodel` (2026-12-05): ONE fitted model for the variance of
every block velocity, shared by the instrument studies (NEID, NRES,
KiwiSpec):

    var_b = a * sigma_formal,b^2 + s^2(z_b),    log s^2(z) = c . x(z)

- **Covariates** `z_b`, chosen by configuration: order (or order
  wavelength), instrument cell (site / telescope / fibre / era), stellar
  Teff bin, hour angle, S/N, or any column. Categorical covariates are
  one-hot (treatment-coded, first level the reference); continuous ones
  are low-order polynomials of a standardized value (`log` for S/N by
  default). The scale `a` is fitted or fixed at 1.
- **Joint by design.** Spectral type, hour angle and telescope are terms of
  one model fitted at once, never separate fits whose effects would alias.
- **Fitted on scatter without stellar signal.** Block velocities about a
  combined velocity per unit (`fit_on`: an exposure, a noon-to-noon night,
  a local day, or any unit column; per target), with per-(block, era)
  offsets: `v_b = mu_unit + O_group + e_b`, the linear model of
  `specfast.combine`. The unit velocities absorb the star (orbit, activity
  on timescales longer than the unit). The criterion is the REML
  likelihood used by `combine`: the unit velocities and offsets are
  profiled out, and `log det(D^T W D)` accounts for the degrees of freedom
  they remove. With n blocks per unit, plain maximum likelihood is low by
  about (n - 1) / n; REML is not (tested at 3 blocks per exposure). Large
  tables stay cheap: the unit block is diagonal, so every evaluation is a
  Schur complement onto the offsets (analytic gradient; covariance of the
  coefficients from the Hessian). Standardized residuals beyond 5 sigma are
  clipped iteratively.
- **Train / test.** `fit(table, covariates, mask)` fits on the rows of
  `mask` (e.g. the train half of a locked split, given by the caller) and
  `predict(table)` gives `var_b` for every row. `calibration(table, model,
  by, mask=test)` re-solves the within-unit scatter on the held-out rows and
  tabulates, per level, the mean squared standardized residual under the
  model (~1 if calibrated) and under the formal errors (the residual /
  formal variance ratio). Split by whole units (nights or exposures), so a
  test unit's combined velocity never uses training blocks.
- **Outputs.** The model (coefficients, covariance, encodings, fit
  statistics, provenance with the sha256 of the training data and of each
  input file) is saved as JSON or NPZ. `combine_exposures` re-combines
  block velocities with weights `1 / var_b` (offsets solved jointly; the
  marginal error of each exposure velocity, offsets estimated).
- **Configuration and use:**

  ```yaml
  error_model: {covariates: [order, cell, teff_bin, ha, snr], fit_on: within_night}
  ```

  `specfast-errmodel fit blocks.fits --config em.yaml --covariates
  extra.csv --train split.csv -o model.json`, then `specfast-errmodel apply
  blocks.fits --model model.json --covariates extra.csv -o
  exposures_errmodel.fits`. The side table `extra.csv` holds the
  covariates the engine does not write (cell, Teff bin, S/N, wavelength),
  joined on file / target / channel / order / sub. `ha` is derived from
  `mjd_mid_utc` when given an RA and longitude. In the engine, the run
  configuration's `error_model: {file, covariates_table}` writes
  `exposures_errmodel.fits` after the fit. The template step keeps the
  formal weights.
- **Validation cases** (run by the instrument studies under their locked
  pre-registrations, not in this repository's tests): the NEID per-order
  table (`studies/neidframe/per_order_table.csv`: per-order S/N, intercept
  and excess terms) and the NRES per-cell residual / formal ratios. NEID
  order m120's intercept is anomalous: it is not a training example in
  any document or test here.

## Data model and provenance

- **Exposure**: a normalized view of one reduced KiwiSpec frame. A
  header layer maps every era's keywords to one schema (target
  coordinates, which changed from TARGRA1 to TARGRAT1 in 2018; times;
  iodine state; fibre-to-telescope map; pressures and temperatures).
- **Calibration products** (iodine atlas, LSF map, instrument model,
  telluric model, masks) are versioned files with content hashes.
- Every output records the code version, the full configuration and the
  calibration hashes. Every failure is logged with the file, stage and
  exception; nothing is skipped silently.
- Configuration is an explicit YAML file per run.

## Testing

- Injection-recovery on synthetic spectra made by the forward model
  itself: known RVs, offsets, LSF and wavelength perturbations.
- Regression targets on real data: 51 Peg K, HD 122064 RMS in the
  Wilson window and on the full baseline.
- Unit tests for every component (normalization, Doppler sign,
  convolution width, pixel integration).

### Evaluation protocol (2026-11-25; FINDINGS "how much of the chain is tuned to noise")

A choice made by looking at RV residuals is a fitted parameter. Rules:

1. Compare versions only by paired differences on identical exposures,
   with night-block bootstrap CIs. Never compare two separate CIs.
2. One pre-registered primary metric: the ML nightly excess, plus the
   weighted rms, reported by era (2016, 2017, 2018-19, 2020+). Unweighted
   nightly rms is a secondary metric; a pure-noise search improves it by
   ~0.15 m/s.
3. Tune on a fixed random half of the tuning star's nights. Other stars
   (sigma Dra, HD 122064, 51 Peg) and the other half are evaluation-only.
4. Freeze knob choices before comparing extractions or models; refit only
   their fitted parameters.
5. Every data-driven knob must beat the null gain for its search size and
   survive cross-validation; every look at the residuals is counted.
6. A correction with a physical prediction (timing, CTI, count slope)
   enters only if the residuals regressed on it give a slope near 1, per
   star and era, on held-out data.

## EXOZIPPy

What it changes here: four cheap choices that would be expensive to
retrofit.

1. Components are pure functions over plain arrays, so the stellar,
   LSF and instrument pieces can be re-expressed as PyTensor graphs
   (EXOZIPPy samples with PyMC) without changing their meaning.
2. The Star component's synthetic mode takes physical parameters (Teff,
   logg, [X/H], vsini, RV) through the same interface EXOZIPPy would
   sample.
3. Conventions match EXOZIPPy: m/s, BJD_TDB, the barycentric sign, the
   relativistic velocity composition.
4. The instrument calibration (wavelength, LSF, iodine strength per
   exposure) is a saved product, so a consumer can evaluate the model
   for any exposure without rerunning the extraction.

5. The released velocity product is a raw redshift (next section), so
   the barycentric correction is part of EXOZIPPy's fit.

### Raw redshifts: the barycentric correction lives downstream (JDE 2026-11-24)

specfast releases the raw measured redshift `c * z_meas`, `z_meas =
lambda_obs / lambda_ref - 1`, with no barycentric correction applied, in
the standard EXOZIPPy reads (`data_format: raw_redshift`; EXOZIPPy
`docs/raw_redshift_data.md` and `components/rvinstrument/rvinstrument.md`).
EXOZIPPy then predicts the observed redshift from the FITTED star
(position, proper motion, parallax, systemic RV at a stated epoch,
refit jointly with Gaia epoch astrometry rather than frozen at catalogue
values), the orbits, the observer and the exposure: multiplicative cross
terms, perspective acceleration, the companion's light-travel time and
gravitational redshift, and the exposure average are all in the model.
This is how the ~1 mm/s barycentric target is met.

What that requires of specfast:

- The Doppler fit's velocity parameter is the TOTAL observed redshift of
  each exposure relative to the template (`1 + z_meas = (1 + z_B)(1 +
  z_star)`, never split). A provisional catalogue barycentric velocity is
  used only to place exposures in the star frame for template inference
  and for the separability diagnostics; it never enters `z_meas`.
  Report `c z`, not `c ln(1 + z)` (they differ by 1.5 m/s at 30 km/s).
- Per exposure (per telescope channel for KiwiSpec): `c z_meas` and its
  uncertainty (and the per-order/segment values with covariance); the
  flux-weighted midpoint with its time scale and frame (JD_UTC at the
  observatory); the observatory location; the exposure-meter record
  (side file, bins as short as the meter allows), else the exposure
  time; the template/zero-point definition (relative within the
  instrument unless the template is absolutely calibrated); every
  correction applied to `z_meas` (drift, charge transfer, telluric
  treatment, zero points) and confirmation that no barycentric term is.
- Chromatic exposure weighting is REQUIRED for cm/s work: release c z
  per order, with an exposure-meter record per channel. EXOZIPPy PR #616
  measured the error of white-light averaging (Las Campanas, order at
  380 / 900 nm): with an ADC, off the meridian (HA 3 h), -27 / +5 cm/s in
  30 min and -106 / +21 cm/s in 60 min; with drifting seeing up to -114 /
  +28 cm/s; without an ADC 1.5-4.4 m/s in the blue. An order's
  photon-weighted time moves by up to 46 s with an ADC (60-290 s without)
  against a barycentric slope of ~3.5 cm/s per s, and the sign changes
  with hour angle and sky, so nothing else absorbs it. Format (PR #616):
  per-order rows sharing the exposure's time tag, a `channel` column
  (order index or wavelength in nm) matched to a 5th field in the meter
  file, and `err_shared`, the exposure's common-mode error (drift,
  wavelength-solution common mode, time tag); rows within an exposure
  covary by err_shared^2.
- Optionally, for audit only: the provisional barycentric velocity and
  the star model it used, and a corrected velocity for quick looks.

### Mid-exposure timing (2026-12-24)

Each frame's `mjd_mid` places it in the star frame (the provisional
barycentric correction) and is released as `mjd_mid_utc`. Run option
`inputs.midpoint`:
- `flux_weighted` (default): the flux-weighted midpoint the instrument
  records, read through `header.midpoint_offset_s` (seconds after shutter
  open) or `header.midpoint_jd_utc` (JD, UTC); a value outside
  [0, EXPTIME] is ignored. A frame without one falls back to the geometric
  midpoint, and `log.tsv` counts the fallbacks (`midpoint_geometric`).
- `geometric`: shutter open + EXPTIME / 2 for every frame.

`exposures.fits` and `blocks.fits` record the source per exposure
(`t_source`). Per instrument:
- **HIRES**: KOA's exposure-meter midpoint `EXM0FWMP`, written by the
  converter as `X2MIDSEC` (EXPTIME / 2 when absent).
- **NEID**: `neid_proc` writes `X2MIDSEC` from the exposure meter's
  science-fibre record for the observing mode (L2 `EXPMETER`), else from the
  DRP's `SSBJD100` moved back to UTC through the light-travel time to the
  queue position. On tau Ceti's 132 HR frames the two agree to 0.03 s rms;
  the flux-weighted midpoint differs from the geometric one by a median
  +0.4 s and up to -28 / +30 s, which moves the provisional correction by up
  to 0.94 m/s (0.13 m/s rms). Products converted before this have no
  `X2MIDSEC` and stay geometric until reconverted.
- **KiwiSpec**: robofast frames (2026-11 on) carry `FLUXMID` (JD, UTC,
  weighted by the FAU or exposure-meter record named by `FLUXSRC`;
  `UNKNOWN` without one). Older frames have no midpoint keyword; their
  exposure-meter and FAU records (2016-20) are outside the headers.
- **NRES**: BANZAI-NRES records no flux-weighted time (its `TCORR` is the
  geometric midpoint): geometric.

One time per frame: the chromatic, per-order weighting above is not
modelled yet.

What stays in EXOZIPPy: the sampler integration, priors, ties to the
SED, isochrones and orbits, how a Korg grid is interpolated inside a
PyTensor graph, and which spectra to include.

What does not move to EXOZIPPy: precise RV extraction. It has
thousands of nuisance parameters per exposure and is a point-estimate
problem; EXOZIPPy keeps consuming RVs. The spectrum component would
fit stellar parameters to a coadded or inferred template, or a few
high-S/N exposures, with the instrument calibration held fixed.

## KiwiSpec optical model (first results, 2026-11-20)

Reconstructed from the instrument's optical design and the SPIE papers.
The design files, code and write-up are collaboration-private and stay
out of this repo.

- 7 physical constants per hardware era (camera focal length, one
  distortion term, detector rotation, fibre-line angle, echelle gamma
  and blaze-angle offsets, position) match iodine-anchored wavelength
  solutions to 0.04-0.05 px rms in both the 2016 and 2017+ setups.
- A static per-(fibre, order) residual of ~0.03 px (~30 m/s) remains,
  repeatable over months: a calibration table, not free parameters.
- Per exposure, x0 alone fits the wavelength solutions themselves, but
  not well enough for RVs (see below).
- Fibre-to-fibre offsets are predicted to 0.02-0.04 px.
- LSF: the design predicts the shape along an order (narrower in km/s,
  broader in pixels toward the red) but not the absolute width or its
  order/fibre dependence; those stay empirical (B stars). The measured
  along-order width gradient (+/-3-5% at the ends) is static and costs
  ~0.3 m/s rms of BC-dependent error if ignored, so it is optional; if an
  LSF term is added per exposure, it should be h3, not width or gradient.

Inside the RV fit (wavelength ladder on HD 122064 2016-2020 and 51 Peg,
2026-11-20), the rigid form (per-exposure x0 only) failed. The static
per-trace table is stable to only ~0.015 px (~15-22 m/s per order) over
years: RMS 12.8 vs 10.1 m/s, and errors underestimated by ~30%. Sharing x0
across fibres is worse still. What works: per-order offset plus slope on top
of the optical model (RMS 9.7, sqrt(chi2_r) 1.60), or a free quartic (9.4,
1.51), against 10.1 / 1.68 for the free quadratic. The optical model's clear
payoff is the starting guess. It rescues 23 Dec 2016 - Mar 2017 exposures
where the stored pipeline wavelengths send the quadratic fit to wrong
minima.

Wavelength component, production form:
  lambda(x; fibre, order, exposure) = optics(theta_era, x) + D_era(x)
      + a0(fibre, order, exposure) + a1(fibre, order, exposure) * x
      [+ a2 x^2; in practice a quadratic in x' = (x + D(x)) / x_med]

- No detector stitching was found. Steps at 512-px boundaries are below
  ~0.02 px, from a stack of 127 + 322 star, 106 B-star and 72 sky frames
  across two eras.
- The missing term instead is a smooth along-order distortion D(x),
  +/-0.1 px (~70-100 m/s), quasi-periodic at ~800 px.
- D(x) is identical across orders, fibres and datasets within an era
  (correlation 0.92-0.98). It moves with the spectrum, not the detector
  (best cross-era match at the ~68 px remount shift), so it is optical.
- D(x) is a per-era calibration product. A detector map stays possible
  if better data (a comb) ever demands it.
- A static per-era table S(tel, era, order, p) from B-star iodine frames
  goes on top of D: position = p + D(p) + S(p). It halves the remaining
  wavelength residual (0.036 -> 0.018 px per 32-px window), is ~90% common
  to all telescopes, fixed in wavelength across optical changes, and has
  no per-exposure variation beyond noise; per exposure a quadratic
  suffices (FINDINGS 2026-11-25, bstarwave). No CCD stitching steps above
  ~0.01 px.
- Fixing D(x) cuts the spectral chi2_r by 2-5% (4-5x the quartic's gain)
  and leaves the RVs unchanged; the quartic gains nothing once D is in
  and can hurt. So: quadratic per (exposure, fibre, order), no quartic
  (FINDINGS 2026-11-24, wavedist).

### Static era map (2026-12-04; FINDINGS 2026-12-03, NEID)

A pipeline that re-derives its wavelength solution every day passes the
day-to-day changes of that solution into the velocities. On NEID the
delivered per-day solutions carry local, segment-scale changes (sd 5.3
m/s per 1024-px segment at 475-525 nm beyond the day's uniform drift),
and segment velocities follow them at ~0.8 of their size, on the Sun and
on tau Ceti. A master change (DRIFTREF) moves them the same way. One
static map per calibration era times a per-frame uniform drift removed
most of the 462-525 nm day-to-day and night-to-night excess. So the
delivered per-frame solution is not taken as fixed truth:
`model.wavelength.base: era_map` (`specfast.doppler.wavemap`).

- **Model**, per (era, channel, order), in ln lambda:
  `ln lambda_e(p) = M_era(p) + delta_e(p, o)`. The drift `delta_e` is one
  number per (frame, channel) by default (`drift_order: 0`, a
  velocity-like shift), or a Legendre polynomial of total degree k in
  (pixel, order). The per-block perturbation polynomial goes on top. It is
  free under a gas cell, or held at zero with `fit_perturbation: false`
  (no gas cell: the velocity and the wavelength zero point are then
  degenerate within a block).
- **Era** = the calibration master, never the pipeline version. It comes
  from a header keyword (e.g. NEID's DRIFTREF), explicit date breaks, or
  both. Two pipeline versions on one master share a map. One version
  across a master change does not. The keyword is read from the primary
  header of the product the engine reads.
- **Era map** from the science frames' own delivered maps: a robust median
  over the era's frames after removing each frame's drift, iterated. The
  gauge puts the median over frames of each drift coefficient at zero.
  Eras with fewer than `min_frames` frames get no map; their frames are
  logged and skipped.
  Eras whose frames come from fewer than `min_nights` (default 5)
  distinct nights keep their map with a WARNING (progress.log, log.tsv):
  such a map is effectively one night's solution, not a static map; the
  map file's provenance records `n_nights` per era. The era map changes
  velocities only where the pipeline re-derived the wavelength solution
  per night; where the delivered maps already are master x drift, it is a
  no-op.
- **Drift** (implemented: `drift_source: delivered`): the delivered map
  minus the era map, robustly fitted (median for a uniform drift, clipped
  least squares otherwise). It keeps the delivered large-scale drift (on
  NEID, measured from the simultaneous reference) and drops the local
  structure. A drift measured directly from the simultaneous-reference
  spectrum is not implemented: the engine's products carry no reference
  spectrum.
- **Calibration frames.** The map should eventually come from bright
  etalon/comb frames (`source: calibration`). Simultaneous reference light
  in 60-110 s science frames measures a segment only to ~12-15 m/s per
  night, and is nearly dark in parts of the band. That leaves open whether
  any real local distortion remains (FINDINGS 2026-12-03, neidtau2).
  `fit_era_map_from_calibrations` is the interface and is a stub so far.
  Until it is implemented, a map built elsewhere in the same file format
  can be given as `era_map.file`.
- **Cache and provenance**: every run writes `wavelength_era_map.npz` with
  the maps, the era definition, each input frame with its era and a hash
  of its delivered wavelengths, and this run's per-frame drifts and
  delivered-map wiggle (robust rms about map + drift). The file can be
  passed back as `era_map.file`; drifts are always re-estimated for the
  run's frames.
- **Warm starts** store the wavelength-model identity (base, degree,
  distortion/static table, or the era definition) in `state.pkl`. A warm
  start under another wavelength model used to reuse incompatible
  per-block coefficients silently: every block diverged and the run ended
  with "no block passed the fit gates". It now drops them, with a
  warning in `progress.log` and a `log.tsv` row, and refits those blocks
  cold (`solver.warm_start_wavelength: reset`). `error` refuses to start
  and `keep` loads them anyway. States saved before this get an identity
  inferred from their coefficients: a pipeline polynomial starts at
  thousands of Angstrom, an optics perturbation near zero.

Configuration (NEID-like; the era map from the science frames):

```yaml
model:
  wavelength:
    base: era_map
    fit_perturbation: false     # no gas cell
    era_map:
      keyword: DRIFTREF         # the calibration master, not the DRP version
      breaks: []                # optional extra era starts (YYYY-MM-DD)
      drift_order: 0            # uniform per frame (velocity-like)
      drift_source: delivered
      source: science
      min_frames: 3
      min_nights: 5             # fewer distinct nights: WARNING
```

### Sub-order blocks and segment continua (2026-12-04)

Blocks are cut in the engine (`OrderWorker._build_order`): one per
(exposure, channel, order), over the order minus `buffer_angstrom` at each
end. Converters and instruments only deliver whole orders. The projection
(`fastfit.project_block`) splits a block into `outputs.segments` equal
pixel ranges. Each segment gets its own velocity column, but the
continuum and all other nuisances stay block-wide.

On a long order (NEID: 9216 px, one quadratic continuum) this leaves
continuum shape on the segment scale that changes from night to night.
The segment velocities absorb it: NEID tau Ceti V2 showed about 0.8 m/s
of segment-level scatter that the block velocities do not have. The
engine has two remedies:

- `model.blocks.split: N` (or `max_pixels: P`): each trace is cut into N
  equal sub-blocks, the same pixel ranges as N projection segments. Each
  sub-block has its own continuum, velocity and other block-local
  parameters, and its own fine grid, a slice of the order's grid (same
  step and phase, 60 km/s margin). The sub-blocks of a trace share its
  wavelength solution (base curve, perturbation held), its LSF map (whose
  nodes span the whole window) and the order's template and zero point.
  This needs `wavelength.fit_perturbation: false`. `blocks.fits` gets one
  row per sub-block (column `sub`, header `NSUB`). The exposure velocity
  combines all sub-blocks, and warm-start states key sub-blocks by
  (frame, channel, sub). CTI trails do not cross sub-block edges.
- `outputs.segment_continuum: d`: the projection adds a degree-d
  polynomial in each segment's own pixel coordinate (columns
  dF/dc0 * t_seg^k) to its nuisances. Nuisance columns spanned by
  others, such as the block continuum when d >= its degree, are dropped
  by a pivoted QR. The fit itself is unchanged, so the block and
  exposure velocities do not move. Segment errors grow.

Also, a segment with fewer than `outputs.segment_min_good` (default 0.1)
of its pixels unmasked now returns NaN velocity and NaN covariance rows
and columns. Before, it returned the block velocity with zero covariance.

The projection is solved by an SVD of the column-normalized design
(`fastfit._lstsq`), never by inverting the normal equations. The raw
columns differ in scale by many decades (velocity per m/s, continuum per
flux unit, shape terms). With partly masked segments the normal matrix
reached condition numbers of 1e16-1e32, and `inv` then returned segment
velocities hundreds of sigma off with tiny errors. NEID V2 with
`segment_continuum: 2` showed this: m117 had vseg up to 1.8e6 m/s with
sd 4 m/s while the block velocity was fine.

The per-segment continuum basis is Legendre on the segment's unmasked
pixels. It used to be a power basis on the whole segment, extrapolated
and nearly collinear where only a cluster of pixels survives.

A segment velocity with a component in the design's numerical null space
(singular values below 1e-10 of the largest), or with a variance
inflation factor above `outputs.segment_max_vif` (default 1e4), is set to
NaN and flagged. The projection is then solved again without that
segment. `blocks.fits` carries `vseg_flag` per segment: 0 ok, 1 too few
unmasked pixels, 2 degenerate, -1 no projection.

Randomized test, 300 synthetic blocks: blaze with a floor, blaze-floor
and telluric masks, one segment cut to a cluster just above the 10% gate,
velocity and continuum free. The table gives the largest |vseg - v| / sd,
how many blocks exceed 10 sigma, and the 99th percentile:

| | max | blocks > 10 sigma | p99 |
|---|---|---|---|
| before, segment_continuum: 2 | 990 | 9 | 83 |
| before, default projection | 730 | 4 | 17 |
| after, either | 3.4 | 0 | 2.8 |

The fix comes from the SVD solve, the null-space check and the basis;
the result is the same with the VIF gate off. 31 of 2700 segments are
flagged 2.

Synthetic test (`tests/test_segments.py`): 1200 px, 4 segments, 24
exposures, two channels, no gas cell, held wavelengths, the true template.
The continuum carries a per-exposure 2% sinusoid with a random phase.
The table gives the median reduced chi2 of the segment velocities about
the truth (excess scatter beyond errors in brackets) and the exposure
chi2r:

| wiggle period | default | split: 4 | segment_continuum: 2 |
|---|---|---|---|
| 3 segments | 2.24 (5.5 m/s); exp 1.72 | 0.82 (0); exp 1.02 | 0.90 (0); exp 1.72 |
| 1.5 segments | 3.91 (8.5 m/s); exp 1.60 | 1.31 (3.2); exp 1.09 | 1.21 (2.2); exp 1.60 |
| 1.5 segments, other seed | 5.39 (10.2); exp 2.10 | 2.26 (7.5); exp 1.55 | 2.37 (5.0); exp 2.10 |
| 0.75 segments | 3.07 (7.5); exp 1.41 | 8.19 (20.3); exp 7.00 | 7.75 (13.1); exp 1.41 |

At 1% amplitude with a 1.5-segment period: default 1.65, split 0.90,
segment_continuum 0.98. `segment_continuum: 1` removes less
(3.91 -> 3.04).

- On structure at or above the segment scale, both remedies remove the
  segment excess.
- Only sub-blocks also improve the exposure velocities, as the NEID
  prototype did (0.575 -> 0.466).
- Structure finer than a segment is made **worse** by both. A local
  quadratic that cannot follow it couples its residual into the
  velocity more strongly than a block-wide one does. So check the
  scale of the residual continuum structure before choosing N or d.

Infer mode: unlike the fixed and modify modes, a **cold** infer start
with sub-blocks converges very slowly. The template's shape on the
sub-block scale trades against the sub-block continua, which the
barycentric spread separates only weakly. Same world, no wiggle, exposure
velocity scatter about the truth:

- whole-order infer: 1.6 m/s after 6 sweeps;
- `split: 4`: 8.2 m/s after 6 sweeps and 4.7 after 30;
- `split: 4` with `relaxation: 1.4`: 4.0 after 30 sweeps;
- modify mode with `split: 4`: 1.6 m/s.

The engine warns about a cold infer start with sub-blocks. The working
recipe has two stages. First run infer with whole-order blocks. Then
warm-start the split run from its `state.pkl`: the template carries
over, and every sub-block starts cold because its state key differs.
Results with the 2% wiggle at a 1.5-segment period:

| run | segment chi2r | exposure chi2r |
|---|---|---|
| whole-order infer (8 sweeps) | 4.86 | 2.03 |
| whole-order infer + `segment_continuum: 2` | 1.20 | 2.03 |
| whole-order infer, then `split: 4` warm (4 sweeps) | 1.24 | 1.08 |

Without the wiggle, the warm split run gives 0.83 and 1.03.

Memory: one 9216-px order, Gaussian LSF, `processes: 1`, peak RSS of the
worker. With a fixed template, about 200 MB either way (the import
baseline). In infer mode (3 sweeps) the peak drops from 643 to 504 MB
(4 exposures x 2 channels) and from 611 to 468 MB (8 x 2) with
`split: 9`. That is about a third of the part above the baseline. The
peak does not grow with the number of exposures here: it is the
transient of one block's or one order's step, which sub-blocks shrink.
It is not a measurement of NEID's 2.4 GB per worker, which has a
Gauss-Hermite LSF with 5 nodes. Runtime rises by 10-50% (more blocks,
margins). (Since 2026-12-05 the template step's transient is much
smaller; see 'Memory' below.)

Configuration (NEID-like):

```yaml
model:
  wavelength: {base: era_map, fit_perturbation: false}
  blocks: {split: 9}            # 1024-px sub-blocks of a 9216-px order
  star: {mode: infer}
solver:
  warm_start: <whole-order infer run>/state.pkl   # stage 2 of 2
outputs:
  segments: 1                   # one segment per sub-block
  # or, the whole-order run alone: segments: 9, segment_continuum: 2
```

### Memory (2026-12-05)

Whole-order NEID runs (9216-px orders, 18 orders, infer, era map) peaked
at 20-22 GB with 122 frames and 6 workers. With 150 frames they passed
24 GB within minutes, so memory grew with the frame count. Two causes,
both in the workers:

- **Build: every frame stayed in memory.** Each worker reads every
  frame and keeps the traces of its own orders. The trace was a *view*
  of the frame's flux array, which pins the whole array (every channel
  and order: 3 x 122 x 9216 float64 = 27 MB for NEID) until the build
  ends. So each worker held all frames at once. The build now copies
  the trace and drops the frame after each read.
- **Template step: sparse sums of the normal matrix.** The step summed
  each block's `A^T W A` into N as sparse matrices. Every addition
  copies N, and the banded conversion goes through COO, so the peak was
  5-6 times N in CSR form: about 0.5-0.8 GB for one 9216-px order on the
  0.15 km/s node grid. It did not grow with frames, but every worker paid
  it. `BandedNormal` now accumulates N in upper banded storage, which is
  its final form. Each block's product is formed from dense chunks of 32
  consecutive pixels, because the rows of A are contiguous windows that
  move along the grid. The arithmetic is float64 throughout and only the
  summation order differs: templates agree to 1e-12 and velocities to
  2e-6 m/s on the synthetic run below. The step is also a little faster.
  `test_template_step_never_materializes_the_sparse_normal_matrix`
  checks that its peak stays below twice the size of N in CSR form.

Nothing else in a worker grows noticeably with frames. Under tracemalloc,
the blocks, parameters and solver state of 40 whole-order blocks took
23 MB. Per-block caches are already off (`cache_operators=False`), and
what goes back to the parent (fit rows, projections, state) is small.

**Measurement** (`scripts/doppler_memprofile.py`). NEID-shaped synthetic
products: 3 channels x 122 orders x 9216 px per file, 2 orders fitted per
worker, infer from cold, era map, Gaussian LSF, 2 sweeps. The peak is
summed over the process tree and must last at least two 0.25 s samples.
PSS counts pages shared after `fork` once; summed RSS counts them once
per process.

| frames | workers | before RSS / PSS [GB] | after RSS / PSS [GB] |
|---|---|---|---|
| 20 | 1 | 1.14 / 0.97 | 0.63 / 0.46 |
| 40 | 1 | 1.70 / 1.53 | 0.63 / 0.50 |
| 80 | 1 | 2.73 / 2.60 | 0.61 / 0.48 |
| 20 | 2 | 2.08 / 1.74 | 1.04 / 0.75 |
| 40 | 2 | 3.10 / 2.77 | 1.05 / 0.77 |
| 80 | 2 | 5.27 / 5.02 | 1.10 / 0.84 |

A Gauss-Hermite LSF with 5 nodes (40 frames, 1 worker) gives the same
picture: 1.64 / 1.51 GB before and 0.62 / 0.48 GB after. Runtime fell by
40-55%.

**Memory model** (PSS, least squares over the table):

    peak ~ base + workers x (a + b x frames x orders_per_worker x npix)

| | base | a (per worker) | frame term |
|---|---|---|---|
| before | 0.22 GB | 0.20 GB | 27.4 MB per frame per worker (the frame's flux array; independent of orders) |
| after | 0.17 GB | 0.28 GB | b ~ 36 B per pixel per block (~0.33 MB per 9216-px block) |

The fitted b is poorly constrained (the frame term is within ~0.1 GB of
the noise here). Tracemalloc's 0.5 MB per block is an upper bound. For
NEID at 150 frames and 18 orders:

| workers | orders/worker | before (model) | after (model) |
|---|---|---|---|
| 6 | 3 | 26 GB | 2.8 GB |
| 3 | 6 | 13 GB | 1.9 GB |

The "before" model reproduces the reported peaks: 21.5 GB predicted for
122 frames and 6 workers, against 20-22 GB observed. The "after" numbers
leave out the real data's extras (more channels or tellurics, if
configured) and the parent's era-map stack, which is about 0.7 MB per
frame for 18 orders in float32 and is transient.

## Stage 1: extraction

Cross-talk is not a driver: measured leakage is <= 1e-3, worth under
0.2 m/s. Requirements:

- Fit all traces in a column simultaneously, with an empirical profile
  per trace from fibre flats.
- Model the scattered light with a 2D or local background. The pedestal
  is 0.5-1.4% of the trace flux and 3x larger in the blue.
- Never zero out low-flux windows; report dark traces.
- No hard count floor anywhere downstream: faint traces enter with honest
  errors and the fit down-weights them (the legacy 150-count floor
  silently dropped 11 usable frames).
- Re-centre the traces per exposure.
- Output, per (exposure, fibre), the cross-dispersion width and
  centroid, and a residual map, as illumination diagnostics.

Pilot results (extract2, 2026-11-22) settle the recipe:
- profiles: empirical per trace, from fibre flats where they exist (only
  2016-01 and 2016-11), otherwise stacked bright frames; pick the source
  per era by held-out chi2;
- the 2D scattered-light model and per-trace re-centring are both
  essential for per-telescope stability;
- calibrations: a long-term stacked bias (or overscan only), not a
  nightly 3-frame master, which adds ~3.5 e- of pixel noise; **no darks**;
  **no nightly slit flats**;
  optionally a multi-night stacked pixel-to-pixel flat for bright and
  daytime frames;
- extraction alone gives < 1 m/s for bright stars; its value is faint
  frames, daytime frames and robustness (no crashes, no lost frames).

### Extraction modes (JDE 2026-11-24)

At 1 m/s the 1D recipe above suffices. At 10 cm/s the extracted
spectrum's line-spread function itself depends on the extraction
(weights, illumination, flux) wherever the 2D PSF does not separate into
a cross-dispersion profile times a spectrum: tilted or curved fibre
images, a PSF varying over the detector, G-CLEF's seven adjacent pupil
slices with overlapping wings. Three modes, sharing one calibration
product, a 2D PSF model per (channel, arm) measured from comb/etalon and
flat frames and interpolated with the optical model:

1. **1D profile fitting** (current; KiwiSpec): simultaneous fit of all
   traces in a column with empirical cross-dispersion profiles. The
   Doppler stage fits its own LSF.
2. **Spectro-perfectionism** (Bolton & Schlegel 2010): solve for the
   spectra of all traces jointly through the 2D PSF, then reconvolve to a
   well-conditioned resolution matrix R. The product carries R and the
   flux covariance per trace; the Doppler stage applies R instead of
   fitting an LSF.
3. **Full 2D forward model**: no extraction product for science; the
   Doppler stage evaluates its model through the 2D PSF onto the raw
   pixels (with the detector frame: dx(p), R(p), charge-transfer terms)
   and fits the image. Stage 1 then reduces to calibration (bias,
   scattered light, PSF, traces). Most exact, most expensive.

Which mode G-CLEF needs was decided by simulation (FINDINGS 2026-11-24,
G-CLEF extraction modes): noise-free frames ray-traced from the G-CLEF
optical design (collaboration-private) with star, comb and flats.

- **Mode 1 is the production mode**, with two requirements:
  - extraction weights fixed from a reference model, never recomputed
    per exposure, since per-frame weights make the LSF depend on flux;
  - comb light subtracted as a 2D model, scaled by the comb flux, before
    extracting the science slices (or an empty slot between comb and
    science fibres).

  With both, slice-flux changes and comb or star flux changes leave
  <~1 cm/s. Mode 1 is also the most robust to trace offsets across the
  dispersion.
- **Mode 2** only helps for comb leakage, and only with the resolution
  matrix computed per fibre. It is about 90x more sensitive than mode 1
  to cross-dispersion trace errors and costs ~1.5 core-hours per arm per
  exposure.
- **Mode 3 is not needed.** It is exact only with a perfect PSF and is
  the most sensitive to trace offsets.
- **The budget is dominated by illumination inside the fibre, which no
  extraction removes.** A 1% near-field gradient along the dispersion is
  ~6 m/s, so the near-field centroid must be stable to ~2e-5 of the core
  for 10 cm/s: a scrambling and pupil-stability requirement on the
  instrument, and on the comb fibre's own near field.

KiwiSpec's real data are the wrong test bed for this: its other error
terms (5-11 m/s nightly) hide the differences.

Frame selection (robofast headers, 2026-11-23): skip any frame with
`SIMULATE = T` or `IMAGETYP = test` (robofast marks dry-run frames this
way from 2026-11-22; their names also contain `.test`), and skip
non-FITS sidecars (robofast writes `<raw name>.json` next to each
spectrum). Earlier dry-run frames are unmarked, so the dated exclusion
window in `kiwispec.yaml` stays. robofast frames will also carry
per-telescope target coordinates, proper motion, epoch, parallax and RV
(`TARGRAn`, `PMRAn`, `TARGEPOn`, `PARLAXn`, `RVn`, ...) and `SPECPRES`;
"UNKNOWN" means absent. These header values (Gaia DR2-era catalogue
astrometry) are provisional: use them only for frame bookkeeping and for
an audit-only corrected velocity, never for the released redshift (see
"Raw redshifts: the barycentric correction lives downstream").

## Era breaks

Dated from the vacuum and thermometer logs and the frame headers
(instrument-log analysis, 2026-11-20). Default era starts: 2016-01-20,
2016-09-28, 2016-11-22, 2017-10-02 (Wilson+19), 2019-09-18, 2020-10-01,
2021-09-12, 2024-03-15, 2026-01-21; excluded windows 2017-04-25..10-01,
2019-10-01..10-21, 2020-09-05..09-30. Between 2021-09 and 2023-07 the
bench was not regulated: regress on bench temperature within the era.
Hardware history (site trips) is in HISTORY.md.
Per-telescope breaks (LSF width, offsets, throughput), not
spectrograph-wide, as tested on the data (telbreaks, 2026-11-23): only
2018-12-17 for T2 and T3 (the site trip: T3 recabled after a cable-wrap
failure, ZWO guide cameras replaced the SBIGs, FAUs refocused), each with an RV
offset; a static h3 offset there is plausible (T2 h3 +0.008) but untested.
The earlier guesses (T3 2018-07-01, 2018-12-22 for all four telescopes,
2019-09-18 per telescope) did not help or made things worse. Guiding
episodes are per-telescope exclusion windows, not eras: T2 2019-05-08..07-14
(excluding it improved sigma Dra).
The break list is configuration.

### Per-era learned terms (2026-12-05)

**Why.** The learned iodine correction (observed frame) and the learned
or modified stellar templates are, by default, learned from every
exposure: one correction per order, one template per (star, order). When
the LSF changes between eras (on the test bed the 2016a LSF is symmetric,
later eras have h3 ~ +0.006), these terms are dominated by the eras with
most data. Whatever part of those eras' LSF they absorb is carried into
an era where it does not belong, on top of that era's own LSF map, and
biases its velocities: by a different amount for each star when a star's
template is learned mostly in other eras. The test-bed symptom is a 2016a
star-differential era step that doubles in the joint model (FINDINGS
2026-12-05). Learning the terms per group of eras is the test.

**Configuration.**

    model:
      iodine:
        correction_groups: era     # none (default) | era | lsf_era | [YYYY-MM-DD, ...]
        group_min_exposures: 8
      star:
        template_groups: era       # same choices; modify / infer targets
        group_min_exposures: 8

- `none`: one term for every exposure (the behaviour before; outputs are
  bit-for-bit those of a run without the keys).
- `era`: the era label of `era_steps.tsv` (`specfast.doppler.engine.
  era_label`): the instrument's era plus the number of per-channel breaks
  (the instrument's and `extra_channel_breaks`) on or before the date, so
  a telescope with its own break gets its own group from then on.
- `lsf_era`: the eras of the LSF map file (`calibrations.lsf_map`),
  spectrograph-wide.
- a list of dates: groups starting on those dates, spectrograph-wide
  (`start` before the first).

The engine holds one template solver per (order, target, template group,
correction group). A template is solved from the summed normal equations
of all solvers of its (order, target, template group)
(`template.pooled_template_step`); a correction from those of all solvers
of its (order, correction group), every target included
(`pooled_observatory_step`, as for several stars). Fixed and featureless
targets have no template groups. Each block records its groups:
`template_group` and `correction_group` columns in `blocks.fits` and
`exposures.fits` (`all` when not grouped). `templates.npz` keys learned
per group carry the group index (`o{g}_t{i}_flux`, `o{g}_c{j}_obs_iodine.
dtau`, with `template_group_labels` and `correction_group_labels`); the
ungrouped keys are unchanged. `iodine.correction_file` transfers per
group: a group takes the file's correction of the same label, else the
file's ungrouped one. A warm state from an ungrouped run starts every
group from the ungrouped terms.

**Diagnostics.** `groups.tsv` lists per group (and target) the exposures,
nights, barycentric spread and the separability of `template.
check_separability` at the template resolution (median over orders). A
template group with fewer than `star.group_min_exposures` exposures, or
whose barycentric spread cannot separate the template from the
observed-frame terms, and a correction group with fewer than
`iodine.group_min_exposures` exposures, or with no target that separates
it (featureless targets constrain it directly), get a WARNING there and
in `progress.log`. Group boundaries that are not era starts or channel
breaks are warned about at the start of the run.

**Zero points.** Separate terms per group bring separate velocity zero
points; they are handled so that `era_steps.tsv` keeps its meaning:

- *Template groups* carry a star-specific zero point each, exactly
  degenerate with that star's mean velocity in the group, which is what
  the star-differential era step measures. They are tied by the template
  step's shift gauge. The group templates of a target share its per-order
  zero points (one offset per order and target, as without groups). In
  `modify` mode every group template is gauged to the common prior: its
  update may not move it relative to the prior, as measured with the
  group's own data. In `infer` mode the reference group (the template
  group with the most exposure-channel pairs of the target) is gauged to
  its previous template, as without groups, and every other group to the
  reference group's current template (`TemplateSolver.gauge_reference`).
  So a group template differs from the others in line shape, not by a
  pure shift, and cannot absorb a star's velocity change between eras.
  (The cold-start seeds of `infer` are each stacked at the start
  velocities.) **`infer` with template groups is not reliable yet**: a
  free template learned from one era's barycentric range (a few months:
  15-30 km/s on the synthetic test) trades with the observed-frame terms
  in directions the shift gauge does not hold, and on synthetic data with
  no LSF change at all it put a 20-30 m/s star-differential step between
  two eras (-28 +- 4 m/s, one star of two affected; using the reference
  group's template as a 0.05 prior did not help). The engine warns; use
  template groups with `modify` targets, whose common prior holds them.
- *Correction groups* carry a zero point common to every star: a
  shift-like component of a group's correction moves the wavelength scale
  of all blocks of the group alike. It is held by the correction's prior;
  what remains is a common per-era velocity offset, absorbed by the
  combination's per-era offsets when the groups follow the era breaks
  (hence the warning for groups that do not), and it cancels in the
  star-differential era steps. On the synthetic test it is < 2 m/s with
  `modify` targets and +22 to +25 m/s (both stars alike) with `infer`
  targets.

**Synthetic test** (`tests/test_eralearn.py`). One order, two
telescopes, two stars (line widths 2.5 and 5 km/s, different barycentric
curves), 14 exposures each over a year, 5 before and 9 after an era break.
The true LSF has h3 = 0 in the first era and h3 = +0.08 (exaggerated) in
the second; `modify` targets with the true spectra as priors.

- *Second era's skew calibrated* (map h3 = 0.08): global and per-era
  learning are both unbiased (first era: global -0.7 and +0.4 m/s, per
  era -1.6 to +2.8 m/s per star and telescope, errors 0.6-4.9),
  and per-era learning adds no star-differential step (-5.4 +- 3.4 and
  -3.0 +- 6.2 m/s per telescope).
- *Second era's skew missing from the calibration* (map h3 = 0): learned
  globally, the correction and templates carry the second era's skew into
  the first and bias both stars' first-era velocities by +10 to +18 m/s
  (3.4-11 sigma); learned per era they are -1.6 to +2.8 m/s, consistent
  with zero. Learning only the correction per era cleans one star (S) but
  leaves the other at +10 m/s; learning only the templates per era leaves
  S at +13 and T at +5, so either alone makes a star-differential step of
  about 10 m/s that the full global or full per-era runs do not have. The
  contamination here is nearly the same for both stars (the era offsets
  would absorb it), and the second era's own velocities stay biased by
  60-160 m/s, star-dependently, whatever is learned per group: an
  uncalibrated LSF change is not something learned templates or
  corrections can remove. So on the test bed, per-era learning can only
  remove the part of the 2016a step that the later eras' learned terms
  put there; whether that is the doubling is what the real-data run
  decides.

## Error budget toward 10 cm/s (G-CLEF)

G-CLEF's published PRV error budget (Podgorski et al. 2014, SPIE 9147,
91478W; concept-design stage) sets a single-measurement instrument
requirement of 40-50 cm/s with a goal of 20 cm/s; 10 cm/s is the
precision expected for a series of measurements on a quiet star. 10 cm/s
is therefore the total, and no single term may use it (JDE 2026-11-24).
Its top level (37 cm/s RSS): post-calibration residual 33 (calibration
source accuracy, 5 for a comb or etalon, 30 for ThAr, plus 10% of the
calibratable instrument errors: internal pressure 4, mechanical 10,
thermo-elastic 24, CCD block stitching 3), barycentric correction 2,
non-calibratable instrument errors 14 (stray light 5, detector 10,
micro-vibration 5, software fitting 6), external non-calibratable errors
10 (guiding 8, assuming scrambling gain 10^4; focus 3; ADC 5).

NEID's error budget (Halverson et al. 2016, SPIE 9908; arXiv:1607.05634)
is the more modern reference: 27 cm/s instrumental total. Its software
and analysis terms are large: reduction pipeline 10, calibration-process
software 10, micro-tellurics 10, sky-fibre subtraction 10 cm/s; also
barycentric 1.7, charge-transfer inefficiency 5, readout thermal change 5,
stitching 3, pixel inhomogeneity 1, calibration source 5.7 (photon noise
4.0, stability 4.0), near-field scrambling 3.5, far-field scrambling 5.0,
stray light 5.0, modal noise 2.5 + 2.5.

**These budgets are requirements, not specfast's goal (JDE 2026-11-24).
specfast aims to be photon-limited**: every error that specfast introduces
or is responsible for modelling (numerical and model-mismatch error,
calibration-process software, tellurics, sky, barycentric correction,
detector corrections, template) must be shown, by injection on realistic
simulated data, to be small compared with the photon noise of the data it
is applied to. Operational criterion:

- per exposure: specfast-attributable systematic error <= 0.2 sigma_photon
  (adds <= 2% to the variance);
- for errors correlated between exposures (static, BERV-, season- or
  era-dependent), which do not average: <= 0.2 sigma_photon / sqrt(N),
  with N the exposures in the season or data set being combined.

Instrument terms that specfast cannot remove (fibre illumination, thermal
and mechanical motion) are modelled down to the photon limit where the
data constrain them (per-exposure illumination kernel, environment
covariates, simultaneous calibration) and otherwise reported, with their
budget allocations, as the instrument's floor. The published allocations
(G-CLEF above, NEID) are the ceiling a result must never exceed, not the
target.

The ~0.5-1 m/s floor of the best iodine programmes is treated as a
limit of their modelling, not of iodine (JDE 2026-11-24): independent
chunk-by-chunk LSFs fitted per exposure, deconvolved templates, scalar
iodine atlases, no shared optical model; development largely stopped
once stabilised spectrographs overtook it. Our own findings fit that
view: each limit we have hit so far (air dispersion in the atlas,
+/-300 m/s; the along-order distortion D(p); 40-100 m/s template
zero-points) was a modelling error, not a photon limit. What is
intrinsic to iodine is information, not a floor: the band is limited
(~500-620 nm), the cell absorbs light, and star, iodine and LSF must be
separated by the data (barycentric spread, ensemble pooling, priors
from B-star frames and the optical model). How far the modelling can go
is measured, not assumed: an information-content study (simulated
KiwiSpec star + iodine frames fitted with the full model family; the
Cramer-Rao bound, plus each model component's error sensitivity) gives
the attainable precision and ranks the modelling terms. Result
(FINDINGS 2026-11-24, iodinfo): ~1.1 m/s per trace at S/N 200 for a
Sun-like star with the LSF shared across orders and a per-exposure h3;
the legacy chunk LSF costs 30-45% in sigma; the floor comes from h3 and
template-depth errors. 10 cm/s needs at least six terms held to ~5
cm/s each, several by external calibration. Each term below is assigned a frame, the specfast
component that carries it, and where it can be tested. Sizes are
MINERVA measurements where we have them; the rest are to be quantified
(G-CLEF optical model, public comb-calibrated data, injection tests)
before they are trusted.

| Term | Frame | specfast component | MINERVA (measured) | Test bed |
|---|---|---|---|---|
| Template wavelength zero-points (DSST) | star | per-(template, order) offsets; inferred template | 40-100 m/s per order, static, absorbed by offsets | MINERVA; injection |
| Template noise and line errors that move with barycentric velocity | star | inferred template with its own covariance | template-specific ~0.75 m/s in exposure RVs; a larger template-independent BERV pattern (4-7 m/s per order, mostly cancelling) of open cause | MINERVA; injection |
| Stellar activity, granulation, oscillations | star | line-by-line velocities, activity-sensitive line selection, exposure strategy | not separated yet | public solar data |
| Micro-tellurics (lines < 1% deep) | observatory | modelled telluric component, per-exposure water and airmass | masked at 0.98 (too crude for 10 cm/s) | injection; public comb data |
| Sky emission, moonlight | observatory | sky component from sky fibres | [O I] 5577 masked | G-CLEF sky fibres |
| Iodine model (atlas, cell temperature, LSF-velocity degeneracy) | observatory | iodine atlas + learned correction, LSF shared through the optical model and pooled over exposures | atlas choice 0-5 m/s on order pattern; simulation: per-feature depths 1% -> 0.25 m/s, atlas noise 0.3% -> 0.18 m/s, cell temperature negligible | MINERVA; iodinfo simulation done |
| Photon-weighted exposure timing | star/observatory | per-telescope flux record over the exposure (exposure meter, guider flux), released with the raw redshift; the flux-weighted average of v_bary, not v_bary at the midpoint | tau Cet 2.3 m/s nightly, 1.3 within-night (2016-20 guide gaps and acquisition), measured with no fitted parameter (FINDINGS 2026-11-24, timing) | exposure meter 2016-20; FAU photometry |
| Barycentric correction (target ~1 mm/s; allocations of 1.7-2 cm/s are ceilings only) | star/observatory | not in specfast: specfast releases raw `c z_meas`, and EXOZIPPy fits the correction with the star's astrometry refit jointly with Gaia epoch astrometry (see "Raw redshifts"). specfast's part: total-redshift fitting, flux-weighted UTC midpoints to ~0.1-0.2 s, the exposure-meter record (per order where chromatic) | flux-weighted midpoint per exposure (fluxmid) | EXOZIPPy (agrees with barycorrpy to 0.12 mm/s, PINT to 0.02 mm/s); exposure-meter data |
| Wavelength solution and drift | optics | comb/etalon per exposure, D(p), quadratic per trace | D(p) 0.1 px, residual 0.015 px | G-CLEF design; public comb data |
| Comb line centres (side modes) | instrument (calibration source) | comb component: exact frequencies f0 + n K f_rep, plus a side-mode centroid shift per wavelength region from the source's own characterization (FTS), optionally a fitted perturbation; a per-exposure line-intensity envelope | n/a | allocation 5 cm/s (calibration source accuracy). Astro-comb papers (Li et al. 2012, SPIE 8446 84468X; Phillips et al. 2012, 84468O) put the side-mode shift at 1-10 cm/s, varying with the broadened spectrum's profile |
| Calibration-vs-science differential drift | optics | per-fibre drift model | n/a (iodine is in the science light) | G-CLEF lab data; an unstabilised spectrograph showed up to 8-10 m/s between two fibres over a week (TRES with an astro-comb, Phillips et al. 2012) |
| LSF variation (2D, per fibre, in time) | optics | 2D PSF from comb lines; extraction mode 2 or 3 | static along-order gradient gains nothing at 1 m/s | G-CLEF design; comb data |
| Pixel-position and size irregularities, stitching | detector | detector map dx(p), R(p) | stitching < 0.02 px | comb data; injection |
| Charge-transfer and brighter-fatter effects (flux-dependent shifts) | detector | flux-dependent pixel-shift term (trap model from EPER) | KiwiSpec serial CTI ~4e-6 per transfer at 1k ADU; < 0.3 m/s at bright-star counts, +1.4 m/s at 300 ADU per column (FINDINGS 2026-11-24, cti) | lab and comb data at several fluxes |
| Fibre modal noise, scrambling, slicer illumination | optics | per-fibre/slice terms, error model; per-exposure illumination LSF kernel | per-telescope breaks after feed changes | simulation: 1% near-field gradient ~6 m/s along dispersion, ~0.3 m/s along slit (x4 in modes 2-3); far field 0.1-0.7 m/s. Needs centroid stability ~2e-5 of the core; G-CLEF lab data |
| Extraction-induced LSF changes (non-separable 2D PSF, slice overlap) | optics/detector | mode 1 with fixed weights (modes 2-3 not needed) | < 1 m/s for bright stars (1D mode); simulation: slice-flux tilts 5% <~1 cm/s; per-frame weights 4-14 cm/s | G-CLEF simulation done |
| Cross-contamination (calibration light in science traces) | detector/extraction | simultaneous trace fitting | leakage <= 1e-3, < 0.2 m/s (too large at 10 cm/s); simulation with PSF wings: 2-12 cm/s per 20% comb-flux change, m/s at 100x star/comb ratio, removed by 2D comb subtraction | G-CLEF simulation; comb data |

Consequences for the code: every term has a frame and a component; no
term is folded into another frame's nuisance parameters without a test
showing it is separable; the template's own uncertainty propagates into
the RVs. MINERVA exercises the star and observatory frames and the
combination stage, and, through the information-content study, how
far iodine itself can go; the optics and detector frames below 1 m/s
of a comb instrument need comb data, so a public comb- or etalon-calibrated dataset is the second test
bed.

## Open questions

- Calibrate the optical model from B-star frames (the first fit used
  daytime sky) and test structure above quadratic within an order.
- G-CLEF blue orders (m ~175-165): the slit is longer than the order
  spacing, so the end traces of adjacent orders blend. The plan of record
  was to discard those orders; specfast's goal (not a requirement) is to
  model the blend by fitting neighbouring orders' end traces jointly.
- G-CLEF: pupil-slice traces are closely packed; does the joint
  all-traces-in-a-column fit carry over, or is a slice-combined profile
  needed? Reference-channel bleed into science traces (comb lines are
  bright) must be measured, not assumed negligible as on KiwiSpec.
