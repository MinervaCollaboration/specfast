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

## Addendum 2 (2026-11-28, specfast and test-bed branches tellmf2): template tellurics, water-line strength, replication, correction payoff

Written before any of the quantities below were computed: no template
telluric measurement, no new signature, no A on any new signature or series,
nothing simulated for sigma Dra or HD 122064. Looked at so far: the template
metadata (each DSST comes from 5 consecutive iodine-free HIRES exposures on
one night, with no date in the file; tau Cet and sigma Dra come from the same
run), exposure counts and GPS coverage for sigma Dra (399 exposures, 236
nights, 302 with GPS, 2016-2020) and HD 122064 (236, 131, 193; no spectral
water column), the fact that the neidtemplate study's chain series exist
(production fits with the DSST and with a telluric-divided NEID template,
each with point and cell-averaged sampling), and that a public line-by-line
telluric model (ESO SkyCalc, LBLRTM with HITRAN) and the HITRAN line API can
be reached. The response, statistics, CIs (7-day blocks headline) and
decision quantities are those of the main pre-registration unless stated.

### T1. The template's own tellurics

Production's template (Keck DSST) was observed through the atmosphere, so
it carries tellurics at its epoch's BERV, water and airmass. In the fit they
move with the star. To first order, the error per exposure and order is

  b_net = b[tau_obs, observed frame] - b[tau_K, star frame],

with tau_K = k_w tau_w + k_d tau_d placed at the template epoch's telluric
position, carried into the star's rest frame and shifted by each exposure's
BERV. The two cancel where the exposure's BERV is close to the template's
and the water amounts match.

- **Measurement, in the DSST's own wavelength frame (5010-6300 A):**
  ln D = q_c(lambda) + ln S(lambda e^{-v_s/c}) - k_w tau_w(lambda e^{-u/c}) - k_d tau_d(lambda e^{-u/c}).
  - q_c is a quadratic per 4 A chunk.
  - S is a telluric-free reference of the star. Both sides are convolved
    to NEID's resolution, the basis's own (DSST plus 0.896 km/s Gaussian,
    the width the neidtemplate study fitted).
  - tau_w and tau_d are the slant-form NEID basis.
  - v_s is fixed by cross-correlation. u is scanned in 0.25 km/s steps
    over +-60 km/s around v_s. At each u, (q_c, k_w, k_d) is linear least
    squares with 4-sigma clipping, and u is chosen by minimum chi^2.
  - CIs: 500 bootstrap resamples of 50 A blocks.
  - The template's telluric shift in the star's rest frame is
    dv_K = u - v_s. The template epoch's effective BERV is
    BERV_K = vsys + u - v_s.
- **Reference S:**
  - tau Cet: the neidtemplate study's NEID template, which has the
    tellurics divided out and is aligned to the DSST frame.
  - sigma Dra and HD 122064 have no NEID template, so S is a C3K model at
    the star's Teff, broadened by a Gaussian fitted to the DSST. This is
    accepted only if the same C3K procedure, applied to tau Cet, reproduces
    the NEID-referenced k_w within its 95% CI.
  - If it fails: for HD 122064, the joint fit of its two DSSTs (rj08 and
    rj122, different epochs) against each other. For sigma Dra, the C3K
    k_w scaled by tau Cet's NEID/C3K ratio, with u taken from the C3K
    scan.
- **Signature:** `tellmf_sim.py` gains a template-telluric term (`b_tmpl`;
  star-frame factor exp(-tau_K) on the rest-frame grid; linear bias as for
  b_full). p_net = chain(v + b_full - b_tmpl) - chain(v). Each template is
  one epoch (one night, five exposures). Template water uses the same NEID
  basis units as the exposures (slant mm, NEID-calibrated).
- **Fits (tau Cet, primary water, production series):**
  - **Primary T1:** A on p_net.
  - Secondary: the joint fit x = c + A_obs p_obs + A_K (-p_tmpl), where
    the model predicts A_obs = A_K; the BERV bins, in particular
    -16..-12 km/s (explained if its binned residual's 95% CI contains the
    binned A p_net).
- **Empirical check (neidtemplate series):** fit A on the NEID-template
  chain series (neid_pt, telluric-free template) with p_obs, against the
  DSST series (dsst_pt) with p_net. If the imprint is real and modelled
  right, the two agree. The same pair is fitted with the cell-averaged runs
  (neid_cs, dsst_cs). The p's from the production (dsst_pt) chain are used
  for all four series.
- **Reading:** A moving toward 1 means the template term accounts for
  that part of the amplitude.

### T2. Water-line strength

- **(a) Independent telluric model.** ESO SkyCalc transmission (Paranal
  profile, vacuum, airmass 1, PWV 0.5, 1, 2.5, 5 and 10 mm, R = 10^6
  sampling). The SkyCalc basis comes from a per-pixel linear fit of
  tau = W tau_w + tau_d over those PWV values, convolved to NEID's
  resolution (Gaussian, R = 110,000) and put on the NEID basis grid.
  - Comparison: per order, the integrated water optical depth, and
    separately the part in pixels with tau_w x 5 mm < 0.005 (lines weaker
    than 0.5% at 5 mm), NEID vs SkyCalc.
  - Then the signature is recomputed with the SkyCalc basis (b_full and
    b_tmpl, same water, template parameters remeasured with that basis)
    and A refitted.
  - Prediction under "NEID misses weak water lines": A_SkyCalc < A_NEID,
    in proportion to the missing response.
- **(b) Water scaling.** To first order the signature is linear in water:
  p(s) ~ s p_w + p_d.
  - A is refitted with the chain-processed p_w and p_d for site factors
    from scale heights H = 1.0, 1.5, 2.0 (primary), 3.0 km, and for no
    altitude scaling (factor 1, an upper bound on the site's water).
  - Altitude-near check: KITT (2.07 km) on exposures where it passes QC
    (within 0.3-3x the altitude-scaled AZAM/P014 composite). Its median
    ratio to that composite, times exp(-0.25 km / H), gives an empirical
    site factor and its A.
- **(c) Order weighting.** The chain injection already uses production's
  per-trace weights and offsets. To size this candidate, A is refitted on
  the photon-weighted combination of the per-order biases (no chain;
  weights 1/sigma_v^2 from the sim). The difference from the chain A is
  how much the weighting matters.

### T3. Replication: sigma Dra and HD 122064

Same pipeline, same metric:
- frozen v5 x2-0.4 nightly residuals and the allstars series;
- BERV and airmass from each star's coordinates;
- water as amendment 1: AZAM/P014 scaled with H = 2 km, else the spectral
  column calibrated to GPS (sigma Dra only), else the exposure is left out;
- orders.npz from the star's own highest-S/N exposure in the 2018 nights
  used for tau Cet's, with production's static mask;
- truth and template: the star's own DSST, shifted to the rest frame with
  production's V0 (there are no NEID coadds for these stars);
- template imprint from T1;
- chain: sigma Dra injected with tau Cet's traces in the joint era zero
  points; HD 122064 on its own, as allstars does.

Primary: A on p_net per star (7-day block CI). Secondary: A on p_obs. For
comparability tau Cet is also run with its own DSST as truth. Consistency
means the CI of each pairwise difference (independent bootstraps) contains
0. An inverse-variance combined A is quoted. sigma Dra's BERV range is only
about +-5 km/s, so its signature is driven by water and airmass, and its
template lines sit near the observed ones at every epoch.

### T4. Correction payoff

- **Cross-fitting (tau Cet; signature p_net if T1 changes A by more than
  its CI half-width, else p):**
  - Split the 7-day blocks at random into two halves. Fit A on one half
    (nightly ML fit), subtract A p from the other half's nights, and vice
    versa.
  - Report the ML excess of the full series before and after this
    held-out correction, averaged over 200 random splits.
  - CI: 1000 7-day block bootstrap resamples of the whole procedure (one
    random split per resample).
  - Also with p at A = 1 (no fit).
- **Production telluric model (model-based estimate, from the sim):** a
  scaled NEID telluric model in the fit instead of the mask. Reported:
  - the photon gain from unmasking (sigma_v with vs without the mask,
    orders combined);
  - the residual telluric error if the in-fit water is wrong by the
    spectral-vs-GPS scatter (unmasked unit-water response times that
    error, times the fitted A);
  - the payoff above as what correcting the signature at the data's
    amplitude buys.

Ledger rows prefixed `tm2_`. Results in `work/results/tellmf2/`.

### Amendment 2a (2026-11-28, before any sigma Dra or HD 122064 template measurement)

The C3K grid named in T1 is not available on the analysis host. In its
place: the public PHOENIX-ACES-AGSS-COND HiRes spectra (vacuum wavelengths,
R ~ 500,000), at the grid point nearest each star (tau Cet 5300 K, logg
4.5, [Fe/H] -0.5; sigma Dra 5300 K, 4.5, 0.0; HD 122064 4800 K, 4.5, 0.0).
The broadening is fitted as before. The acceptance rule is unchanged: the
PHOENIX-referenced tau Cet k_w must lie inside the NEID-referenced 95% CI.
If it fails, the pre-registered fallbacks apply. Already seen at this point:
the tau Cet NEID-referenced measurement (u = +0.18 km/s, so the DSST frame
is the observed frame; k_w = 0.84 slant mm in basis units, 95% CI
[0.84, 1.06]; k_d = 1.27).

A sign error in the first run of `tellmf_tmplfit.py` (it fitted r = +k tau
for r = ln D - ln S) was fixed before any of these numbers were used. The
fixed script fits ln S - ln D = k tau, so absorption gives k > 0.

### Amendment 2b (2026-11-28, before any sigma Dra or HD 122064 signature or PHOENIX fit)

- **PHOENIX acceptance test:** the PHOENIX-referenced tau Cet k_w is
  0.78 (95% CI [0.21, 2.10]; u = +0.26 km/s). It lies just below the
  NEID-referenced CI [0.84, 1.06], so PHOENIX fails the acceptance rule
  and the fallbacks apply.
- **HD 122064 fallback fails:** its two DSSTs (rj08, rj122) have stellar
  frames only 1.2 km/s apart in their observed frames. The two sets of
  telluric lines nearly coincide, and the joint fit cannot separate them
  (k_w = 4.9 and k_ref_w = 3.3, with the two columns nearly collinear).
  The fit is reported but not used.
- **Rule for both stars:** HD 122064 now gets the sigma Dra rule: the
  PHOENIX-referenced k_w and k_d times tau Cet's NEID/PHOENIX ratio
  (0.845/0.776 for water, 1.271/1.218 for dry), with u from the PHOENIX
  scan.
- **Template frame in the sims:** for the DSST-truth simulations, the
  template's telluric shift in the truth's rest frame is u + V0
  (production's V0).

### Outcome of addendum 2 (added after the run; see FINDINGS 2026-11-29)

- **T1:** the template's telluric imprint is measured. For tau Cet: water
  0.84 slant mm, O2 1.27 airmasses, effective BERV -28.4 km/s. A on p_net
  is 3.32 [1.97, 4.39] (from 3.67). The -16..-12 km/s bin is not
  explained. A on the telluric-free NEID-template series is 3.13 (point)
  and 2.83 (cell-averaged).
- **T2:**
  - SkyCalc basis: A 3.30 (p_obs), 2.92 (p_net). NEID does not lack weak
    lines in 5150-6300 A.
  - Water scaling: KITT confirms the 2 km scale height. Even unscaled
    station water gives A 1.83.
  - Photon weights: A 3.40.
- **T3:** A on p_net is 4.52 [3.19, 6.51] for sigma Dra and 3.03 [0.17,
  6.49] for HD 122064. Pairwise differences include 0; combined 3.7 +-
  0.5. sigma Dra's response cannot be told apart from an
  airmass-correlated error.
- **T4:** cross-fitted, tau Cet's ML excess goes from 1.82 to 1.58
  (d = -0.24 [-0.45, +0.06]). A production model needs the mask kept, or
  per-exposure water better than 20%.
