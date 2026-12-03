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

## Addendum 3 (2026-11-29, specfast and test-bed branches tellmf3): chunk-level matched filter, injection into real frames, data-driven telluric atlas

Written before any of the quantities below were computed. Looked at so far:
the per-order rms of the existing tellmf2 predictions (b_net, tau Cet:
~0 in orders 1-4, 12, 22-23; 0.1-0.4 m/s in 5-8, 11, 13-14, 21; 1.8-2.4
in 9, 10, 17; 4.5-11.5 in 15, 16, 18-20); one test refit of one tau Cet
frame with the production per-trace fitter, without injection (it
reproduces the production per-trace table to a median 0.02 m/s). No chunk
residual has been regressed on a prediction, nothing has been injected,
and no atlas residual has been looked at. Statistics, CIs (7-day blocks
headline) and water are those of the main pre-registration and addendum 2
unless stated. Signatures use b_net (addendum 2, T1) for each star, with
b_full as secondary.

### C. Chunk-level matched filter (tellurics vs a generic airmass error)

- **Chunk.** Production's fitting unit is one telescope trace x one order
  (92 per exposure). No finer unit exists in the per-trace fits, so a
  chunk here is that unit, as in the chunks study (FINDINGS 2026-11-28).
- **Response.** For each star, the chunk residual r_ic about the exposure
  RV: the residual of the frozen chain's level-1 joint fit
  (v_ic = E_i + O[c, era] + r_ic), with the chain's weights
  sig_ic = sqrt(beta^2 e_ic^2 + s^2), on the rows the fit keeps
  (chunks_common.chunk_rows). Nightly per-chunk means x_cn with errors
  E_cn.
- **Prediction.** The per-order prediction b (b_net; identical for the
  four traces of an order) is added to every trace's velocity and the
  same level-1 joint fit is rerun. q_ic = r_ic(v + b) - r_ic(v), on the
  rows kept in both; nightly means q_cn with the same weights. This
  removes from b exactly what the chain removes from the data (exposure
  RV, chunk-era offsets). Linearity check: the same with 10 b, divided
  by 10.
- **Fit.** x_cn = A_chunk q_cn + e_cn, Var(e_cn) = E_cn^2 + tau_c^2, with
  tau_c each chunk's ML excess of x_cn about zero (computed on the
  unperturbed residuals, before any fit to q). Weighted least squares, no
  intercept (the chunk-era offsets are already removed). CIs: 1000 7-day
  block bootstraps of nights (all chunks of a night move together).
- **A by telluric strength.** Orders ranked by the rms of q_cn over
  nights and traces: weak (the 8 lowest), middle (the next 8), strong
  (the top 7). A_chunk in each bin. For the weak bin, also the ML excess
  of x_cn, compared with the strong bin.
- **Placebo 1 (order permutation).** The prediction is permuted between
  orders: q'_{t,o} = q_{t,pi(o)}, the same pi for all four traces,
  1000 random non-identity permutations. This keeps the BERV, airmass and
  water time pattern of every prediction and breaks only its link to the
  order's own telluric lines. Reported: the placebo median and 95% range
  of A, and p = fraction of placebo A >= the real A_chunk. The requested
  "shuffle between chunks within an order" is degenerate here (the four
  traces of an order share one prediction), so it is replaced by this
  one.
- **Placebo 2 (strong orders only).** As 1, permuting only among the 7
  strong orders (all 5039 non-identity permutations); weak and middle
  orders keep their own prediction.
- **Specificity fit.** x_cn = A q_cn + a_o (X_n - <X>) + b_o (W_n X_n -
  <W X>), with per-order free responses a_o, b_o to the nightly airmass
  and slant water (same for the four traces of an order). These absorb
  any order-dependent linear response to airmass and water, including the
  part of the telluric error at fixed BERV. A then rests on the BERV
  (line-crossing) structure of each order's prediction, which a generic
  airmass error does not have. Reported: A and its CI.
- **Stars.** tau Cet first (primary), then sigma Dra, then HD 122064 (GPS
  water only, as addendum 2). For sigma Dra and HD 122064 the chunk
  residuals come from each star's own level-1 fit (as in the chunks
  study).
- **Reading.**
  - *Tellurics at chunk level:* the 7-day CI of A_chunk excludes 0 AND
    A_chunk exceeds the 97.5th percentile of placebo 1.
  - *Telluric amplitude carried by the chunks:* in addition, the CI of
    A_chunk overlaps the star's exposure-level CI of A (addendum 2). A
    chunk-level response that is consistent with 1 but not with the
    exposure-level A means that the chunks carry the tellurics at the
    model's strength, and that the extra exposure-level amplitude comes
    from a part that is common to all chunks (which r_ic removes), not
    from per-order telluric errors.
  - *Generic airmass error:* no chunk-level detection, or a detection
    that fails placebo 1, or one that the specificity fit removes (its
    CI includes 0 while the plain fit's does not).

### I. Amplitude by injection into real frames

- **Frames.** 96 tau Cet frames of the frozen series with finite primary
  water, chosen by BERV rank (every k-th frame of the series sorted by
  BERV, k = floor(N / 96), starting at k / 2), all four traces.
- **Injection.** Flux x T_s and inverse variance / T_s with
  T_s = exp(-s (W X tau_w + X tau_d)) (NEID slant basis, primary water,
  the exposure's airmass), convolved with the 1.10 km/s Gaussian that
  brings the basis to R ~ 80,000 (as in tellmf_sim), evaluated on each
  trace's pipeline wavelengths after preshift. Scales s = 0, 1, 3. The
  frame already carries its own tellurics; the injection adds to them.
- **Fitter.** The production per-trace fit unchanged (run_lsfillum
  level "base", as the frozen chain's per-trace table: quadratic
  wavelength, iodine strength, 3-term continuum and velocity free; LSF
  fixed to the B-star sigma map; D(p); production telluric mask; DSST
  template). Production has no free LSF parameter, so the "LSF freedom"
  part of the hypothesis cannot act in production; the wavelength
  freedom can.
- **Measured response.** dv_s = v(s) - v(0) per trace (m/s), on traces
  that pass production's gate at both scales.
- **Linear prediction for the same injection.** s x b_full of the
  tellmf prediction (NEID truth and template, pred_tau_tmpl.npz) for that
  exposure and order.
- **Response ratios** (primary s = 1):
  - *trace level:* R_tr = sum(dv b) / sum(b^2) over traces, per order and
    over all orders;
  - *chain level (primary):* dv_1 is added to these frames' traces
    (nothing elsewhere) and the frozen chain rerun, giving p_inj per
    exposure; the same with b_full gives p_lin. R = weighted slope
    through the origin of p_inj on p_lin over the 96 exposures;
  - CIs from 1000 bootstraps of exposures;
  - linearity from s = 3 (R_3 = slope of dv_3 / 3 on dv_1).
- **Parameter coupling.** Changes of the wavelength coefficients and of
  the iodine strength with s, expressed as the velocity of the wavelength
  solution at the order centre, regressed on b like dv.
- **Reading.** R in [2, 5] supports "the production fit amplifies weak
  tellurics" as the source of A ~ 3.7. R consistent with 1 (CI includes
  1, excludes 2) rejects it: then the linearised model predicts the
  production response correctly, and A ~ 3.7 is not a fitter effect.

### T. Data-driven telluric atlas (feasibility prototype)

- **Data.** Residuals rho = obs / model - 1 of the production fit (s = 0)
  of orders 1-4 (4990-5200 A, where NEID's model is zero and SkyCalc has
  weak water), 9, 10, 15, 16 and 18-20, all four traces, all tau Cet
  frames of the frozen series with finite primary water. Traces failing
  production's gate are dropped.
- **Model ("wobble-lite"), per order, on a common log-lambda grid of
  0.6 km/s in the observer frame (fitted wavelengths):**
  1. Star term: rho is shifted to the star's frame by each exposure's
     BERV and its weighted mean (a stellar residual spectrum) is
     subtracted.
  2. Observer-frame regression per grid point:
     rho_j = a + beta_w (W_j X_j - <W X>) + beta_d (X_j - <X>) + e_j,
     weights 1 / (e_j^2 + s^2) with s the per-point robust scatter and
     two passes of 5-sigma clipping.
  3. Steps 1-2 are iterated twice. The intercept a absorbs everything
     fixed in the observer frame (iodine mismatch, fixed-pattern
     features).
  The empirical water optical depth per slant mm is tau_w,emp = -beta_w.
- **Comparison with NEID.** tau_w,NEID is the slant basis convolved as
  for the injection. Per order:
  - kappa = weighted slope through the origin of tau_w,emp on
    tau_w,NEID, over all grid points (masked pixels included) and,
    separately, over the unmasked ones;
  - the correlation r;
  - CIs from 200 7-day block bootstraps of nights;
  - a check on the GPS-water exposures only.
- **Extra lines.** In orders 1-4: features with tau_w,emp > 4 sigma
  (per-point bootstrap sigma), and their match (within 2 km/s) to the
  SkyCalc water lines (tellmf2 skycalc_basis.npz), against the matches
  expected by chance at random positions.
- **Feasibility.** The per-point 1-sigma noise of tau_w,emp, as a line
  depth at 5 mm zenith water and airmass 1.2, against the depths of the
  weak lines that drive the signature.
- **Substitution.** For the prototype orders, the linearised biases are
  recomputed (tellmf_sim, --only-orders) with tau_w,emp in place of the
  NEID water basis; both bases get the same extra convolution.
  kappa_b = slope of b_emp on b_NEID over exposures, per order, and the
  implied change of A on those orders (A / kappa_b).
- **Reading.** kappa ~ 1 means NEID's lines have MINERVA's strength at
  the GPS water (no line-strength or water-scale explanation for A).
  kappa ~ 3-4 would place the amplitude in the lines or the water scale.
  The atlas is "achievable" if its per-point noise is below the depth of
  the lines that carry most of the predicted signature (orders 15-20).

Prior art (for the write-up): wobble (Bedell et al. 2019; star and
tellurics as separate linear components in ln flux, with tellurics
scaling with airmass); SELENITE (Leet et al. 2019; an empirical telluric
model built by regressing hot-star spectra on water and airmass); the
APERO pipeline and the LBL method (Cook et al. 2022; Artigau et al.
2022: a TAPAS pre-cleaning followed by an empirical residual model
learned from hot stars, and per-line weighting).

Ledger rows prefixed `tm3_`. Results in `work/results/tellmf3/`.

### Amendment 3a (2026-11-29, before any injection or fit)

The frame rule in I, read literally (every 3rd of the 332 BERV-sorted
frames, stopped at 96), covers only BERV -27.8 to -3.7 km/s. The intent
was to span the whole BERV range, so all 111 frames of the every-3rd rule
are used (BERV -27.8 to +26.8 km/s). The atlas (T) uses the other 221 frames plus
these 111 (s = 0 fits).

### Amendment 3b (2026-11-29, after an outside review; before any of these quantities, any chunk-level fit or any injection result)

Additions and changes. Already run when this was written: the chunk-table
builds had been started (no fit to q) and the refits had restarted with
the new scales (no result read). One frozen-chain level-1 run of tau Cet
takes ~260 s, which sets what can go through the full chain.

1. **Per-order matched filter (first, cheap).** C's fit with b_full in
   place of b_net (q_full: the order-relative residuals of the chain's
   level 1 against the per-order predictions). Reported: A over all
   orders, and A for orders 18-20 together and for each of them. Order
   19's prediction is ~11 m/s rms, ~40x the combined signature, so
   A ~ 3.7 there means ~40 m/s of water-correlated order-relative signal.
   Reading: A_order(18-20) consistent with the exposure-level A (~3.7)
   and excluding 1 supports tellurics carrying the amplitude; A_order
   consistent with 1 and excluding ~3 means the combined A = 3.7 is not
   telluric.
2. **Null distribution for the exposure-level A (tau Cet).**
   - *Spectral placebos* (`scripts/tellmf_placebo.py`): the telluric
     spectrum moved with the static mask moved too. 140 shifts (70 of
     -100 to -5 km/s and 70 of +5 to +100 km/s, evenly spaced) and 60
     line-position shuffles (1 A blocks permuted within each order, mask
     with them). Each gives a per-order b like b_full.
   - *Chain for the placebos:* 200 full chain runs would take ~15 h, so
     the placebos (and, for like-for-like, the real b_full) go through
     the chain's linear operator. That is level 1 with the unperturbed
     fit's kept rows and (beta, s) fixed, giving exposure RVs. The
     zero-point step is either omitted or replaced by subtracting the
     weighted mean per zero-point era. The choice is the one that better
     reproduces the full-chain p_obs for the real b_full (correlation),
     made before any placebo A is computed.
   - *Fit:* the primary nightly ML fit of A, on the production residual
     series. Reported: the real A (linear operator), the placebo mean,
     sd and 95% range, and the rank of the real A. The placebo sd is
     compared with the 7-day-block bootstrap sd.
   - *Bootstraps:* season blocks (seasons separated by > 60 d gaps) and
     BERV blocks (nights grouped in 4 km/s bins of nightly BERV, the
     bins resampled), 2000 each, for the published primary fit (p_net,
     full chain).
   - The earlier +-15 km/s placebos did not move the mask, so they were
     not like-for-like.
3. **Non-linearity of the chain.** The full chain with 3 b_net and
   10 b_net (tau Cet). Reported: r and slope of p(3)/3 and p(10)/10
   against p(1), the A refitted on each, and the linear-operator p
   against the full-chain p.
4. **Injection scales.** I uses s = 0, 1 and 4 (4 replaces 3, close to
   the data's A). Linearity is R_4 = slope of dv_4 / 4 on dv_1.
5. **Water-only test (same-BERV night pairs).** Nightly residuals and
   signatures of tau Cet (primary series, p_net and p_obs). Nights are
   sorted by BERV and paired greedily with their nearest unpaired
   neighbour within |dBERV| < 0.5 km/s (disjoint pairs). Fit
   dx = A dp + e, Var(e) = E_i^2 + E_j^2 + 2 s^2, with s the series' ML
   excess; CI from 2000 bootstraps of pairs. Static structure (anything
   fixed in the star or observer frame at a given BERV) cancels in each
   pair, so A here rests on water and airmass differences only.
6. **Common error vector.** When A is compared between variants (iodine
   atlases, b_net vs b_full, linear vs full chain), each fit is repeated
   with one error vector: the production series' nightly errors on the
   nights common to the variants (exposure level), and the production
   chunk table's sig and tau_c, matched by (frame, trace, order) (chunk
   level). Both versions are reported.
7. **Iodine atlas variants (C and item 1).** The iodine2 study's tau Cet
   per-trace refits with the telluric-free NEID template are fitted as
   well: the NIST atlas (`eval_tc/vtab/base`) and I2_0.1
   (`eval_tc/vtab/aI201`). Both use the b_full prediction, since the NEID
   template carries no tellurics. Their exposure-level A (the
   coordinator reports 3.3 and 2.0) is set beside the chunk-level A of
   the same series.

### Amendment 3c (2026-11-29, after an adversarial reviewer's design critique and predictions; before any result of addendum 3 is computed)

When this was written, no A, kappa, R or placebo had been computed. The
chunk tables (residuals and predictions, no fit) of tau Cet were built,
and the refits were running. The reviewer's predictions are filed
separately and are not used here except as listed below.

1. **F1: per-order water-only test (run first).**
   - *Prediction:* d = b_full(W, X) - b_full(W_med, X) for each exposure
     and order. That is the water-variable part at the exposure's own
     BERV and airmass, from the existing median-water sims (tellmf
     pred_median for tau Cet; tellmf2 pred_*_med for sigma Dra and
     HD 122064). It goes through the level-1 residual operator as in C,
     giving q_w.
   - *Fit:* x_cn = A_w q_w,cn + delta_{o, k(n)} + e_cn, with free offsets
     delta for each order (shared by its four traces) and each 2 km/s bin
     k of nightly BERV, and errors as in C. The offsets absorb everything
     static at a given BERV.
   - *Water:* GPS only is primary (spectral water comes from the same
     spectra), with primary water as secondary.
   - *Reported:* A_w for all orders, for group M (18-20, the masked
     orders), for group U (9, 10, 15, 16, 17), and per order. CIs from
     7-day, season and BERV (4 km/s) block bootstraps.
   - *Reading:* ~3.7 means strong tellurics; ~1 means tellurics at model
     strength (plus static structure elsewhere); ~0 means an atlas
     defect, static structure or coincidence; 1.5-2.5 with a CI covering
     both means "partly, undetermined".
2. **Per-order filter (3b.1 and C).**
   - Groups M (18-20) and U (9, 10, 15-17) have equal standing, each with
     its own A and CIs (7-day, season and BERV blocks). The all-order A
     is dominated by order 19 and is secondary.
   - Reading for A_order in 1.5-2.5 with a CI covering 1 or 3.7: "partly,
     undetermined".
   - C's "specificity fit" is renamed the *airmass/water-absorbed fit*.
     It leaves A resting on the BERV line-crossing structure, which is
     also where static structure lives, so it is not a specificity test
     and is reported as descriptive only.
3. **Placebos (3b.2).**
   - Placebos are ranked on the variance explained f, not on A.
   - Reported: the effective number of independent placebos,
     N_eff = (sum lambda)^2 / sum lambda^2 over the eigenvalues of the
     correlation matrix of the placebos' nightly signatures (expected
     ~50-60), and the smallest attainable p-value, 1 / N_eff.
   - The placebos calibrate significance. They do not discriminate
     between causes.
   - *Pass mark for the linear operator:* r >= 0.95 with the full-chain
     p_obs and slope within 10% of 1. If neither zero-point variant
     passes, the placebo null is reported as not like-for-like with the
     published A.
4. **F2: profile of A through the full chain.** The perturbation in 3b.3
   is added to data that already contain the effect. So the chain is
   also run on v - k b_net for k = 0, 1, 2, 3, 4, 5 (tau Cet, production
   series). Reported: the ML nightly excess against k, and the k at its
   minimum (a parabola through the three lowest points).
5. **F3: conjunction rule (fixed now).** The telluric RV term is taken to
   be A = 1, and the rest of the matched-filter amplitude to be something
   else, if all three hold:
   - kappa ~ 1 (GPS-only, unmasked points, orders 15-20 combined: CI
     includes 1 and excludes 2.5);
   - the injection ratio R ~ 1 (chain level: CI includes 1 and excludes
     2);
   - the combo study's A2 machinery slope ~ 1 (as that study reports;
     quoted, not computed here).
   If any one of the three is at 3-4 (CI excluding 2), tellurics carry
   the amplitude. Otherwise the rule is undetermined.
6. **F4: kappa from B-star iodine frames.** The atlas regression of T
   (observer-frame part, no star term) on the B-star production
   residuals (`results/bstar_resid_pass1.npz`). Water: GPS AZAM/P014
   scaled to the site, matched as in amendment 1 (GPS only). Reported:
   kappa per prototype order present in that file, with a night-block
   bootstrap CI.
7. **F6: BERV-reversed control (order level).** The tau Cet prediction is
   recomputed with each exposure's BERV negated (water and airmass kept),
   through tellmf_sim and the level-1 residual operator. C's fit and F1
   are then applied to it. Expected ~0 under every hypothesis; it checks
   the order-level null.
8. **Empirical atlas (T).**
   - Primary: the GPS-only exposures.
   - The observer-frame regression replaces the single intercept with
     per-BERV-bin intercepts (4 km/s bins), so that stellar structure
     correlated with season, and therefore with water, cannot leak into
     beta_w.
   - The single-intercept and all-water versions are secondary.
   - Errors in W bias kappa low by ~10-20%; this is noted when reading
     kappa.

Results already in hand when this was written: none.

### Outcome of addendum 3 (added after the run; see FINDINGS 2026-11-29, round 3, draft)

- **C and 3b.1 (chunk and order level, b_net):**
  - A_chunk is 1.03 [0.77, 1.27] for tau Cet, 1.03 [0.69, 1.34] for
    sigma Dra and 1.33 [0.97, 1.62] for HD 122064; combined
    1.11 +- 0.09.
  - Placebo 1 sits at 0 for every star, and the real A exceeds all 1000
    permutations.
  - Groups: M (18-20) 0.92 +- 0.11 combined; U (9, 10, 15-17)
    1.92 +- 0.11.
- **F1 (water only, GPS water):** 1.21, 1.25 and 0.86; combined
  1.18 +- 0.14.
- **F6 (BERV reversed):** 0.15 [-0.04, 0.36].
- **Iodine variants:** A_chunk is 1.09 (NIST) and 0.85 (I2_0.1); the
  exposure-level A on the same series is 2.56 and 2.17.
- **3b.2 (spectral placebos, mask moved; the linear operator passes the
  pass mark):**
  - The real A is 4.19 against placebos at -0.13 +- 0.89; none reaches
    the real value.
  - Ranked on f: real 0.348, placebo 97.5th percentile 0.148.
  - N_eff = 8.9.
  - Bootstraps of the published 3.32: season [2.32, 4.26], BERV
    [1.36, 4.69].
- **3b.3 and F2:** the full chain is non-linear (p(3)/3 r 0.73, p(10)/10
  r 0.65). The F2 profile is still falling at k = 5.
- **3b.5:** same-BERV pairs give -0.55 [-3.83, 4.03] (uninformative).
- **I:** R is 0.81 [0.72, 0.88] at trace level and 1.05 [0.91, 1.17] at
  chain level. No amplification.
- **T:**
  - GPS-only kappa is 0.73-0.96 in orders 9-20 (unmasked 0.54-0.93).
  - SkyCalc water lines are detected where NEID's model is zero (orders
    1-2, kappa vs SkyCalc 1.0).
  - Substitution does not raise A.
- **F4:** B-star kappa is 0.49-1.12 (62 frames, 11 nights).
- **F3:** formally undetermined (kappa below 1, combo slope not
  available here), but nothing is at 3-4.
- **Post hoc:** p_A built with the measured per-order responses gives
  A = 2.2-2.3, CI down to 1.3.
