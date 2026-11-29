# Telluric matched filter: do unmodelled weak tellurics explain part of tau Ceti's MINERVA excess?

Pre-registration, written 2026-11-28 before the amplitude A or any regression
of residuals on a predicted telluric signature was computed. At the time of
writing, the following had been looked at: the coverage of the GPS water
series at the exposure times, and the correlations of the GPS series with
each other and with the spectral water column (needed to choose and
calibrate the water source; no RV residual was used). No telluric signature
had been simulated yet.

## Question

MINERVA's tau Ceti nightly residuals (frozen v5 chain on the x2-0.4
extraction; 352 exposures, 214 nights) carry an excess of 1.80 m/s. After a
stellar budget of <= 0.6 m/s and a shared nightly term of 0.84 m/s, about
1.5 m/s is unexplained. Masking tests (FINDINGS 2026-11-22 "Tellurics",
2026-11-27 "Structure of the excess") bound lines deeper than ~0.5% to
<= ~0.4 m/s, but cannot test shallower lines: they are never masked, and a
mask strict enough to reach them removes 42% of the pixels. The weak-line
simulation (FINDINGS 2026-11-28 "Weak lines and collective bias") predicts
0.2-0.4 m/s rms over BERV at 10.7 mm of water with a 1-2% mask. Water
splits so far used a noisy spectral column (dry vs wet nights 1.40 vs 2.09
m/s, +0.69 [-0.11, +1.49]).

Instead of another mask ladder, this test predicts, for every exposure, the
RV error that unmodelled tellurics should cause, and regresses the measured
residuals on that prediction with one free amplitude A (A = 1 if the model
is right, A = 0 if tellurics contribute nothing).

## Predicted signature (per exposure)

1. **Telluric basis.** From NEID's per-frame telluric models (NEID L2,
   ~1,500 solar frames on ~150 days, each with the DRP's water column and
   airmass), fit per pixel, on a common observed-frame wavelength grid,
   tau_j(lambda) = -ln T_j(lambda) = X_j (W_j tau_w(lambda) + tau_d(lambda)),
   with X the airmass and W the zenith water column (mm). tau_w is the
   optical depth per mm of zenith water at airmass 1 (water vapour), tau_d
   the water-independent ("dry") optical depth at airmass 1. Weighted least
   squares over frames, pixel by pixel. Script: `scripts/tellmf_basis.py`.
2. **Forward model.** specfast KiwiSpec model of each of the 23 production
   orders as one fitting unit, as production fits them: the order's real
   pixel wavelengths (2048 px, ~1.17 km/s per pixel) minus 2 A at each end,
   Gaussian LSF to R ~ 80,000 (fixed, as production's frozen B-star LSF),
   iodine cell (legacy 0.1 nm atlas), free velocity, quadratic wavelength,
   3-term continuum and iodine strength; photon weights from the real
   per-pixel S/N profile of a tau Ceti exposure. Stellar truth and fitting
   template: tau Ceti's NEID coadd (as in `weaklines_sim.py`; star at
   -16.6 km/s). The template is exact, so the only mismatch is the
   telluric absorption.
3. **Mask as production.** Pixels where the production telluric atlas has
   transmission < 0.98 on the order's extracted wavelength grid get zero
   weight (the static mask of the frozen chain).
4. **Per exposure and order:** the linearised velocity bias (checked against
   full non-linear fits on a few orders) for (a) unit water, tau_w at slant
   column 1 mm; (b) dry, tau_d at airmass 1; (c) the full absorption at the
   exposure, T = exp(-X (W tau_w + tau_d)), telluric lines fixed in the
   observer frame and the star moved by that exposure's BERV.
5. **Through the chain.** The per-order predictions (identical for every
   telescope in an exposure) are added to the production per-trace
   velocities and the frozen v5 chain (level 1 joint fit with its per-order
   offsets, era zero points jointly with sigma Dra) is rerun; the predicted
   signature p is the chain output minus the unperturbed chain output, per
   exposure. This applies production's order weighting, per-order offsets
   and zero points to the prediction exactly as to the data. Linearity is
   checked by repeating with the prediction scaled by 10.

## Water per exposure

Calibrated GPS PWV (SuomiNet, public) exists near the site but not at it:
KITT (Kitt Peak, 2.07 km altitude, ~70 km away), AZAM (Amado, 0.96 km,
19 km, foot of the mountain), P014 (1.10 km, 39 km). SuomiNet ends in
mid-2024. Coverage of the 352 exposures within +-30 min: KITT 179, AZAM 135,
P014 158, any of the three 251; none after 2022. The spectral water column
(telluric branch, per exposure, slant, atlas units) covers 332.

Primary water W (zenith, mm at the site), in this order of preference:
1. KITT, scaled to the site altitude (2.32 km) by exp(-0.25 km / 2 km) = 0.88;
2. else AZAM or P014 (mean of those available) times their median ratio to
   KITT on common exposures (0.53 for AZAM, 0.63 for P014), times 0.88;
3. else the spectral column divided by airmass, times its median ratio to
   the GPS composite of 1-2 on common exposures.
Match tolerance: GPS samples (30-min cadence) are interpolated between the
two bracketing samples when both are within 30 min of the exposure
mid-time, else the nearest sample within 30 min is used. Post-processed
SuomiNet values are preferred to near-real-time ones at the same epoch.

Secondary water sources (same signature model, A refitted): GPS only (the
251 GPS-matched exposures); spectral column only (332 exposures, calibrated
as in 3); no water information (every exposure at the median W, so only
BERV and airmass vary).

Because W multiplies the signature, noise in W biases A towards 0
(errors in variables), and an error in the overall water calibration
scales A. A is "1 if the model is right" only to the ~20-30% accuracy of
the calibration chain (altitude scaling, station ratios).

## Amendment 1 (2026-11-28, before A was computed)

Quality check of the water inputs, after the first simulation and before
any regression on residuals: KITT's series is unusable as the first choice.
In 2018 its median is 15 mm (5-9 mm in other years); it jumps between 5 and
75 mm within hours (2018-10-20..28); and on the exposures where both exist
it reads 2-10x above P014 (e.g. 20 vs 8 mm on 2018-11-30, 27 vs 6 mm on
2018-12-13), although at its higher altitude it should read ~0.6x P014.
Its correlation with the spectral column on common exposures is 0.42,
against 0.77 for AZAM and P014, which agree with each other at r = 0.985.
Through the pre-registered order of preference these KITT values reached
the prediction (slant columns up to 107 mm, predicted per-order errors up
to 160 m/s) and would dominate any fit.

Amended primary water (zenith, mm at the site):
1. mean of AZAM and P014, each scaled to the site altitude (2.32 km) with
   a 2 km water scale height (x0.506 for AZAM at 0.96 km, x0.543 for P014
   at 1.10 km; the measured KITT/AZAM and KITT/P014 ratios, 0.53 x 0.88 and
   0.63 x 0.88, give 0.47 and 0.55, consistent);
2. else the spectral column divided by airmass, times its median ratio to
   1 on common exposures;
3. else none (the exposure is left out of fits that need water).
KITT is not used. The pre-registered (KITT-first) water is still run and
reported, as "prereg". The secondary "GPS only" fit uses the exposures with
AZAM or P014 within 30 min. Everything else is unchanged.

## Statistics

- **Response:** nightly weighted means of the frozen v5 residuals (the
  allstars x2-0.4 series), and, secondarily, per-exposure residuals.
- **Primary fit:** x_n = c + A p_n + e_n, e_n ~ N(0, E_n^2 + s^2), with E_n
  the nightly formal error and s the excess, fitted by maximum likelihood
  (profile over s). The same model with p split into water and dry
  components, (A_w, A_d), as a secondary fit.
- **CIs:** 2000 bootstrap resamples of nights and 2000 of 7-day blocks
  (blocks of consecutive nights, as adopted for headline comparisons in
  FINDINGS 2026-11-27); percentile 95% intervals. The 7-day block CI is the
  headline.
- **Variance explained:** f = 1 - s^2(x - A p) / s^2(x) with s the ML excess
  (same estimator as the ledger's ml_excess); and the paired change in ML
  excess when p (A fixed at 1) and A p are subtracted.
- **Implied telluric contribution:** A x rms(p), where rms(p) is the
  weighted rms of the nightly signature; bootstrap CI. If the 7-day-block
  CI of A includes 0, the 95% upper limit is the 95th percentile of
  max(A, 0) x rms(p) over the 7-day-block bootstrap. Reported also as a
  fraction of the 1.5 m/s unexplained (in variance).
- **BERV structure:** nights binned by BERV (4 km/s bins over tau Ceti's
  range); weighted mean residual per bin (night-bootstrap CIs) against the
  mean predicted signature per bin; chi^2 of the binned residuals against
  0 and against the binned prediction; correlation across bins.
- **Exposure level:** y_i = c + A p_i + e_i with e_i ~ N(0, e_i^2 + s_x^2),
  night and 7-day-block bootstrap.

## Decision rules

- Tellurics detected if the 7-day-block 95% CI of A excludes 0 (primary
  water).
- The model is consistent with the data if that CI includes 1.
- The telluric contribution to the 1.5 m/s is "material" if its central
  value exceeds 0.5 m/s (>= ~10% of the unexplained variance); otherwise
  the 95% upper limit is quoted as the bound.

## Outputs

Generic code in this repository (`scripts/tellmf_basis.py`,
`scripts/tellmf_sim.py`); the production-chain injection, water matching
and regression in the test bed (branch tellmf). Ledger rows prefixed
`tm_`.

## Outcome (added after the run; see FINDINGS 2026-11-28 "Telluric matched filter")

Primary: A = 3.67 [2.37, 4.95] (7-day blocks), 207 nights; implied 0.92
[0.50, 1.29] m/s; 27% of the excess variance. Detected; the model as built
is ~3.7x too small; material by the rule above. Post-hoc checks (placebo
shifts, water vs BERV parts, BERV leverage, eras, order groups) are listed
in FINDINGS and are not part of this pre-registration.
