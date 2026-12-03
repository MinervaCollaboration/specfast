# Weak lines: do many sub-threshold lines collectively bias the velocity?

Pre-registration, written 2026-11-28 before any of the statistics below were
computed. The per-line velocities themselves are being re-measured (same
frames, templates and quality cuts as the line atlas, FINDINGS 2026-11-28
"Stable-line atlas"); no group statistic, coadd microline series or
simulation output had been looked at when this file was committed.

Question (PI): lines that are individually too noisy, or too weak to be seen
in one frame at all, might shift together and so bias the measured velocity
in a time-variable way. Per-line statistics cannot tell independent per-line
noise from a coherent shift shared by many lines; group statistics can.

Addendum (PI, same day, before results): guide the study by theory, with
three more tests: (A) variable blending, (B) a temperature nuisance
parameter, (C) what (A) and (B) predict for tau Ceti at KiwiSpec's
resolution in the iodine band.

## Data

- NEID solar L2, the line atlas's 767 frames on 77 days (25 pre-fire, 52
  post-fire), five template eras, per-line zero points per era plus the
  2024-03-01 break, the atlas's frame and day cuts (`neid_lineatlas.quality`)
  and 6-sigma per-line clipping (`zero_and_clip`).
- Line list: the atlas reference template (2021) searched down to depth
  0.002 (60,219 windows). Windows are bounded by the template's maxima, so
  the 17,331 windows with depth >= 0.03 are exactly the atlas windows.
- Per frame and window: the one-parameter velocity and error (as the atlas),
  the fractional depth change delta and its error, and the joint
  (velocity, depth) velocity; per window the leakage kappa (m/s of velocity
  per unit depth change of the window, `lbl.line_velocities(depth=True)`).
- Clean lines: as the atlas (telluric model < 1% in every frame, measured in
  >= 90% of frames, FWHM >= 4 km/s, median per-frame error <= 100 m/s).
- Activity: SILSO daily sunspot number (CaHK-filled as in the atlas) and
  NEID's own CaIIHK index from the ACTIVITY extension.

## Test I: is the per-line excess instrumental? (added before results)

A look at the atlas CSV (coordinator, same day) found the relative excess
exvar / sigma^2 rising with wavelength (Spearman +0.66; median 0.09 at
3800-4500 A, 0.34-0.40 at 4500-5500, 0.74-0.93 at 6500-8000 on telluric-free
lines), with a step near 4500 A: more like calibration or a misestimated
photon error than stellar physics. Checks, on clean lines, run before the
stellar tests:

- I1 photon-error model: the within-day relative excess (frame residuals
  about the daily mean, the atlas's `exvar_within` / sigma^2) against
  wavelength. If it shows the same trend, the per-line errors are
  misestimated (blaze, read or flat noise); if within-day is ~0 and only
  day-to-day rises, the excess is a day-to-day effect.
- I2 order-coherent day-to-day offsets: Test 1 with "echelle order" as the
  property (bin = one order's lines, against all other clean lines). A
  wavelength-solution error is shared by the lines of an order (or a
  detector region) and does not average down with N; stellar shifts are
  shared by all orders. Metric: the coherent c per order (N test) and its
  trend with wavelength, and the share of the per-line excess variance it
  accounts for.
- I3 position on the detector: relative excess against the line's pixel
  column (order edge vs centre; 18 bins of 512 px), and per-order means
  against order number, to see whether the 4500 A step falls at an order,
  detector-amplifier or calibration-coverage boundary. NEID's daily
  wavelength solutions combine a laser frequency comb and ThAr, and the
  comb does not reach the bluest orders; whether the step sits at the
  comb's blue limit is checked from the order where it occurs (the cached
  data carry no per-order calibration-source map, so this is inferred, not
  read from headers).
- Decision: if order-coherent offsets carry most of the excess (I2 share
  > 0.5), the stellar tests (A, B, and the depth/microline groups) are run
  on de-trended residuals (each line's daily mean minus its order's robust
  daily offset relative to the all-line mean), as well as on the raw ones.

## Test 1: coherent groups

- Properties and bins (clean lines): depth [0.03, 0.06, 0.1, 0.2, 0.4, 0.6,
  1]; median per-frame error, quintiles; excitation potential [0, 1, 2, 3, 4,
  5, 10] eV; Lande g [-1, 0.75, 1, 1.25, 1.5, 4]; blend [0, 0.02, 0.05, 0.15,
  0.4, 1]; and telluric proximity (`tell_max` [0, 1e-4, 1e-3, 1e-2, 0.05, 1]
  on the resolved, well-measured lines without the telluric cut).
- For each bin: per frame the robust (5-sigma) weighted mean velocity of the
  bin's lines and of the complement (clean lines not in the bin; for the
  telluric property, all lines with tell_max < 1e-4 not in the bin); daily
  inverse-variance means; difference series bin - complement, centred per
  zero-point era.
- Metric 1a: ML excess of the difference series beyond its photon noise
  (`linestats.excess_ml`), 95% CIs from 2000 day-block and 2000 7-day-block
  bootstrap resamples.
- Metric 1b (the N test): within the bin, random line subsets of size
  N = n/32 ... n (20 subsets per size); the excess variance of the subset
  mean minus the complement is fitted as tau^2(N) = c^2 + s^2/N. c is the
  coherent differential amplitude (does not average down), s the
  independent per-line part. CI of c: 200 day-bootstrap resamples of the
  whole procedure.
- Metric 1c: Pearson r of the difference series with the sunspot number and
  with the common daily RV (all clean lines), day-bootstrap CIs.
- Metric 1d: the bin's share of the total photon weight times the
  difference series = its contribution to the all-line daily RV (rms).
- Null: line-to-bin assignment shuffled within the clean set (bin sizes
  kept), 200 shuffles; p = share of shuffles with 1a at least as large.
- Decision rule: a coherent weak-line term is detected if, for the depth
  < 0.1 bins, the lower 95% limit of c is > 0 and the shuffle p < 0.01/6
  (six properties). Its bias on the RV is metric 1d.

## Test 2: deep coadd and microlines

- Coadds: the per-era median templates (116-135 frames each) and the 2021
  reference template; per-pixel noise of a coadd estimated from the
  difference of two independent era coadds.
- Microlines: windows with depth 0.002-0.03 in the reference coadd, FWHM >=
  4 km/s, telluric model < 1% everywhere, measured in >= 90% of frames,
  that are also present in an independent coadd (depth in the 2024 or 2026
  era template between 0.5x and 2x the reference depth).
- Per-frame detectability: depth / per-frame depth error (from delta's
  error, delta = 1 is the full line) < 3 -> below per-frame detection.
- Metric 2a: daily robust mean velocity of the microlines (and of the
  sub-threshold subset) minus the clean atlas lines; ML excess with day and
  7-day block CIs; the N test of Test 1; correlation with activity and the
  common RV; its photon-weight share of an all-feature RV (metric 1d).
- Decision rule: microlines bias the velocity in a time-variable way if the
  lower 95% limit of the coherent c is > 0 and its weight-share contribution
  exceeds 0.1 m/s.

## Test A: variable blending

- A1: per clean line, the slope of its daily depth change delta against the
  sunspot number (m/s-free; per 100 SN) and the velocity slope (atlas
  `act_slope`). Prediction for the window-level leakage: kappa x depth
  slope. Metric: weighted regression slope and Spearman of measured on
  predicted velocity slopes, and the share of the excess per-line slope
  variance it explains; repeatability between day halves.
- Theory scale: the centroid of a blend with separation s, component weight
  w and fractional depth change d moves by ~ w d s; with the measured
  distribution of depth slopes and the template's blend structure, predict
  the per-line variance it adds and the sqrt(N)-averaged effect on the RV.
- A2: the joint (velocity, depth) velocities: change in relative excess
  (exvar / sigma^2) and in the daily RV rms (all clean lines, paired
  day-bootstrap CI; no selection, so no cross-fit needed).
- A3: Ca II H&K in NEID (if the cached orders cover them, else from the
  L2 files): per frame the K and H core centroids (+/- 0.6 A), core flux
  (1.09 A triangular, an S-like index), the K2V/K2R peak asymmetry, and a
  wing velocity (1-3 A from the core) as a control. Metric: within-era
  slope of core centroid against the core index (m/s per unit index), and
  whether the centroid change follows the emission-core shape (K2V/K2R) or
  the wings (a real shift).

## Test B: temperature nuisance parameter

- Model per day d and line k: v_kd = v_c(d) + a_k dT(d) [+ b_k B(d)], weighted,
  robust; a_k fixed from theory, dT(d) (and B(d)) latent per day; the
  corrected daily RV is v_c(d).
- a_k variants: (i) convective-blueshift curve against line depth (the
  "third signature"), measured from the template's line centres against
  VALD wavelengths (lines matched to the FLARES table), zero for the deepest
  lines; (ii) PHOENIX: the template times d ln F/d Teff of PHOENIX-ACES
  spectra at 5700/5800/5900 K, log g 4.5, [Fe/H] 0 (downloaded once),
  convolved to NEID's resolution, projected onto each line's dT/dv (the
  "dTemp" construction of the LBL literature); (iii) (ii) plus Lande g for
  the B term (matched lines only).
- Metric: daily RV rms (era-centred) with and without the nuisance term.
  Cross-fit: the variant is chosen on one day half, evaluated on the other,
  both ways, pooled; paired day-bootstrap CI of the difference. Also: r of
  dT(d) with the CaHK index and the sunspot number.
- Decision rule: the nuisance term helps if the pooled cross-fit difference
  has its upper 95% limit < 0.

## Test C and Test 3: tau Ceti and MINERVA (simulation)

- KiwiSpec: R ~ 80,000 (Gaussian LSF sigma 1.6 km/s, 1.3 km/s pixels),
  iodine band 5000-6200 A, 23 orders, S/N 150 per pixel per exposure; NEID:
  R 110,000, no iodine.
- C: with the theory a_k recomputed at KiwiSpec resolution and weighted
  by each line's velocity information in 5000-6200 A, the RV bias per unit
  dT and per unit convective-blueshift suppression; scaled to tau Ceti by
  the ratio of its activity variability to the Sun's (CaHK), and compared
  with the stellar budget (<= 0.6 m/s nightly) and the 1.5 m/s excess.
- Simulation (specfast forward model + `fit_block`; truth = a NEID coadd of
  the star; iodine cell; per-chunk velocity, wavelength, continuum and
  iodine strength fitted; chunk velocities combined):
  S1 template lacking weak lines (all lines below depth 0.01 / 0.02 / 0.03
  removed from the template, and a template at DSST-like S/N), over the
  tau Ceti BERV range: RV bias against BERV and its night-to-night rms for
  tau Ceti's real BERV sampling;
  S2 weak lines shifting coherently (convective-blueshift suppression with
  the depth dependence of (i), at the amplitude measured in Test 1, or its
  upper 95% limit if nothing is detected): RV response at KiwiSpec and NEID;
  S3 weak telluric lines fixed in the observer frame and unmodelled (NEID
  telluric model in 5000-6200 A, depth scaled with water vapour), against
  the BERV-moving star: RV rms.
- Output: m/s of night-to-night scatter predicted for MINERVA tau Ceti from
  each mechanism, against the 1.5 m/s excess.

## Outcome of Test I (added after the run; see FINDINGS 2026-11-28 "Weak lines")

- The ~4500 A step is an order boundary: the relative day-to-day excess is
  0.07-0.16 in every order bluer than m = 134 (<= 4575 A) and 0.35-0.9 in
  orders 133-121 (4607-5070 A); the within-day relative excess has no step
  there (0.11 vs 0.13) but rises smoothly to the red (0.07 at 4000 A, ~2 at
  7700 A). Two instrumental terms, then: within-day scatter above photon
  noise growing to the red, and a day-to-day term that starts at one order
  (calibration-like, not solar).
- Order-coherent daily offsets carry 5% of the photon-weighted per-line
  excess (quarter-order segments 18%), so the excess is mostly line-local;
  orders 121-133 do carry ~3.3 m/s order-coherent daily offsets. Decision
  (> 50%): not met; the stellar tests were run on raw and order-detrended
  residuals alike and agree.
