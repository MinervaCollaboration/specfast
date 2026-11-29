# Surface-component mixture vs a single temperature shift (NEID solar)

Pre-registration, written 2026-11-28 before any statistic below was
computed. Inputs are the weak-line study's per-line measurements (same 767
frames on 77 days, cuts, templates and per-era zero points; FINDINGS
2026-11-28 "Weak lines and collective bias"). No mixture fit, component
basis or validation series had been computed when this file was committed.

Question (PI): the disk-integrated solar spectrum is a mixture of surface
components (quiet photosphere 5772 K; umbrae ~3900-4500 K, darker for
larger spots; penumbrae ~5000-5500 K; plage and network slightly hotter
with a mu-dependent contrast and suppressed convective blueshift). A single
daily temperature shift dT (the weak-line study: 0.71 K rms, r = 0.92 with
CaHK, daily RV 2.18 -> 1.62 m/s as a cross-fitted regressor) is only a
first-order proxy and must fail where component spectra are non-linear in
T (molecular bands that exist only in umbrae). Do daily covering fractions
of components, fitted to the spectrum, correct activity RVs better than dT?

## Data and observables

- Per frame and line window: the fractional depth change delta (and error)
  and the LBL velocity, from `neid_lbl.py measure --depth` (60,219 windows,
  depth >= 0.002 in the 2021 reference coadd). Zero points per era as the
  atlas (`zero_and_clip`); daily inverse-variance means.
- Depth-fit line set: resolved (FWHM >= 4 km/s), telluric model < 1% in
  every frame, measured in >= 90% of frames, any depth >= 0.002 (so
  molecular and other weak features are included); clean atlas lines
  (depth >= 0.03, median error <= 100 m/s) as a variant.
- Daily RV: robust combination of the 8,370 clean lines, era-centred (as
  the weak-line study; 2.18 m/s rms).

## Model

Linearised in the covering fractions, the continuum-normalised disk
spectrum relative to the era template changes by

    F(lambda, t)/F_ref - 1 = sum_k df_k(t) c_k(lambda) [S_k(lambda - v_k)/S_q(lambda) - 1]

with df_k the change of the disk (projected, limb-darkening-weighted) area
fraction of component k relative to the era mean, c_k the continuum flux
ratio of component k to the quiet photosphere, S the continuum-normalised
spectra. Projected on each window's depth basis (as the weak-line study's
PHOENIX dT coefficients), the depth change of line l is

    delta_l(t) = d0(t) + sum_k df_k(t) D_lk

with d0 a free uniform depth change (normalisation, scattered light).

Components and their D_lk:
- U, umbra: PHOENIX-ACES 4300 K, log g 4.5, [Fe/H] 0 (variants 4000 and
  4600 K), against 5800 K as the quiet photosphere, broadened to the
  coadd (the weak-line study's fitted broadening), D_lk = c_k x the
  projection of template x (S_k/S_q - 1). Non-linear in T by construction:
  molecular features appear.
- P, penumbra: PHOENIX 5400 K.
- S, two-temperature spot: U + P with a fixed penumbra/umbra area ratio of
  4 (umbra ~20% of the spot area).
- T, the single temperature shift: PHOENIX d ln F / dT (5700-5900 K), the
  weak-line study's dT (reference).
- E, plage/network ("activity spectrum"): 1D models cannot represent plage
  (blueshift suppression, magnetic broadening), so its basis is empirical:
  per line, the slope of the daily delta_l on NEID's era-centred CaIIHK
  index, fitted on the training half only. df_E is then in CaHK-equivalent
  units. Spatially resolved FTS atlases were considered; none with plage
  spectra was obtainable offline here.
- Velocity per component: each df_k enters the daily RV with an effective
  velocity u_k (rotation-weighted position on the disk plus convective
  shift), a constant fitted on the training half (the regression slope of
  the daily RV on df_k). The daily change of u_k with spot position
  (rotational modulation) is not identifiable from depths; it is tested
  separately with an external spot-position RV prediction (Validation).
  The theory velocity leakage of each component's line-shape change
  (template x (S_k/S_q - 1) projected on dT/dv) is subtracted per line
  before the RV is combined (expected negligible; it was 0.013 m/s for dT).

Fit per day: weighted least squares of the daily delta_l on [1, D_lk...],
robust (5-sigma, three iterations, as `daily_fit`), with a weak Gaussian
(ridge) prior on each df_k of width 10x its plausible daily range (umbra
1e-3, penumbra 4e-3 of the disk; E: 10x the CaHK range), to keep
near-degenerate bases bounded. Identifiability first: from the daily depth
errors, the Fisher matrix of each mixture gives the predicted daily error
of df_k and the basis correlations; reported before the RV comparison.

## Tests

1. Models compared (each a cross-fitted linear regression of the daily RV
   on its daily regressors, slopes fitted on one day half, applied to the
   other, both ways, pooled; halves = the atlas split, alternating days in
   each era):
   - none;
   - CaHK (NEID DRP index, era-centred);
   - T (single dT, the weak-line study's estimator);
   - 1-component mixtures: E alone; S alone; U alone;
   - 2-component: S + E; T + U (temperature plus umbral non-linearity);
   - 3-component: U + P + E.
   Each mixture's df_k come from its own joint depth fit (E's basis learnt
   on the training half, so evaluation days never enter E).
   Metric: daily RV rms of the pooled out-of-sample residuals and their ML
   excess beyond the daily photon error; paired differences vs none and vs
   T with 95% CIs from 2000 day-bootstrap and 2000 7-day-block bootstrap
   resamples. Robustness: 20 random half-splits within eras (median and
   range of the difference vs T).
2. Decision rule: covering fractions beat dT if the best mixture chosen on
   the training half (choice among the six mixtures, cross-fitted, pooled)
   has a difference vs T whose upper 95% limit (day bootstrap) is < 0.
   Secondary: any single pre-listed mixture with upper limit < 0 vs T is
   reported as suggestive only (seven comparisons).
3. Validation of df_k: NOAA/SWPC daily Solar Region Summaries (public,
   via a public mirror) for each observing day (the report valid at the end
   of that UT day): total corrected sunspot area, and the projected,
   limb-darkened disk fraction sum_i A_i mu_i LD(mu_i) / sum LD; the
   umbra/penumbra split is not in the reports, so the umbra and penumbra
   fractions are not separately validated. External rotational spot RV:
   -(1 - contrast) x sum_i A_i mu_i LD(mu_i) v_rot(x_i) / (disk flux), with
   solar differential rotation; used both as a validation of the sign and
   size of a spot RV and as an extra regressor (alone and with the best
   mixture). Correlations (era-centred, Pearson with day-bootstrap CIs) of
   df_U, df_P, df_S, df_E and dT with spot area, the projected spot
   fraction, the SILSO sunspot number and CaHK. Amplitude: the regression
   slope of df_S on the projected spot fraction (1 if the PHOENIX spot
   model and the filling factor agree). Plage has no external series here
   beyond CaHK.
4. Transfer (discussion): spot- vs plage-dominated stars, and whether a
   component basis (PHOENIX at star-specific Teff contrasts, plus an
   empirical activity spectrum learnt from the star's own CaHK) transfers
   where a solar line list does not; tau Ceti scale from the weak-line
   study.

Outputs: `work/results/spotmix/` (results.json, series.npz); code
`scripts/neid_spotmix.py`; ledger rows `sm_*`.

## Outcome (added after the run; see FINDINGS 2026-11-28 "Surface-component mixture")

- Decision rule (best training-chosen mixture vs dT, upper 95% < 0): not
  met. Main line set -0.07 [-0.24, +0.12] m/s; clean set +0.06 [-0.09,
  +0.22]. dT, CaHK, dT + U and U + P + E all reach 1.65-1.66 m/s.
- Fitted spot fractions anti-correlate with SRS spot areas (spot bases are
  nearly collinear with a negative dT); the umbral term does not track
  spots, and umbra-only features are dominated by weak-feature
  systematics 30-70x the expected umbral signal.
- Deviations from this plan: the theory leakage was not subtracted
  separately (the cross-fitted slope absorbs it; <= 0.011 m/s); a post-hoc
  umbra-only-feature fit was added and is labelled as such.
