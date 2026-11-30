# NRES nres6: two held-out tests on sample q (pre-registration)

Written 2026-11-29, after the per-exposure features (`feat6.csv`: geometry, flux bands, pedestal
share, calibration, acquisition and guider items) were built and before any of the fits below was
run on radial velocities. The commit that adds this text to specfast (branch `nres6`) is the time
stamp. Everything below the line "Results" is added afterwards; the text above it is not edited
after the fits (corrections are appended and marked post-registration).

Sample q throughout: 442 exposures, 19 quiet stars, E1+E2+E3, era `all` zero-points (nres3-nres5).
Scripts live in the private workspace (`rescue/v6/`: ped6, feat6, testA6, testB6); outputs in `results/nres6/`.

## Features available (built before any fit; no RVs read)

- Geometry from `nres4/sky_features.csv`: HA, parallactic angle q, altitude. Regressors
  gsin = tan z sin q, gcos = tan z cos q, secz1 = sec z - 1.
- Within sample q, east-of-meridian exposures are at higher airmass than west ones (median sec z - 1
  east/west: CPT 0.66/0.44, ELP 0.56/0.33, LSC 0.49/0.23, TLV 0.46/0.32). An unmatched west-minus-east
  difference therefore mixes the two hypotheses; only the airmass-matched difference separates them.
  corr(HA, gsin) = 0.99 at every site, so the geometry and linear-HA models are nearly the same
  regressor; they are not expected to be distinguishable from each other.
- Blue pedestal share (interorder background over BANZAI 1-D flux, 416-500 nm): measured on the 2-D
  frames for 61 q exposures (HD 4628, HD 146233, HD 9562; median 1.7%); for the rest modelled per site
  as (a F_all + b t_exp + c) / F_blue from the 273 nres4 extractions (leave-one-star-out r = 0.67 on
  those frames, but only r = 0.43 within star and cell on the 61 measured q frames and r = -0.24
  uncentred). The modelled share is a weak proxy; (c) is also run on the 61 measured frames alone.
  q median share 2.2% (16-84%: 1.4-3.6%).
- log blue S/N: 0.5 ln(blue counts); blue count rate ln(F_blue / t_exp).

## Test A: why is the chromatic HA term blue-only?

**Response.** Per exposure, the chromatic index C = (weighted mean of the absolute per-order
residual over orders with lambda < 500 nm) minus (the same over 530-600 nm). The per-order residual
is exactly chromA's: block RV minus its (star, order, segment) mean, plus E3, minus the achromatic
era-cell zero point, averaged over segments, outlier-clipped, two-way centred per (star, order) and
(era cell, order); weights 1/(sigma^2 + 15^2). Differencing removes the achromatic per-visit term.
Secondary response: the blue mean alone (not differenced), B.

**H_geo (geometry).** Dispersion moves blue light on the fibre face along q; the effect is a fixed
projection per unit, so C depends on gsin, gcos: antisymmetric about the meridian.
**H_ped (background / extinction).** C depends on airmass, the blue pedestal share or blue S/N:
symmetric about the meridian, no east-west sign flip.

**Primary statistic (the discriminator).** Per site, C (exposure level) regressed on a west
indicator [HA > 0] plus a linear secz1 term, with star and era-cell effects (two-way centred).
Delta_EW = the west-indicator coefficient = west minus east at matched airmass. Pooled statistic:
the inverse-variance mean of CPT and TLV (the two blue-only sites). 95% CI from 1000 night-block
bootstrap resamples (blocks = site-nights). Also reported: ELP, LSC, a quadratic-airmass variant,
and a nearest-neighbour matched-pair version (each west exposure paired with the east exposure of
the same star and site closest in airmass, |d secz| < 0.15).

**Predictions.**
- H_geo: Delta_EW > 0 at CPT and TLV, of order s_C x (<HA>_W - <HA>_E) ~ +4..+6 m/s/h x 4.5 h
  ~ +18..+28 m/s (s_C from the chromA slopes at 422-501 nm minus 555-591 nm). The airmass
  coefficient carries little or nothing once the side is in. Within each side, the airmass slope
  has OPPOSITE signs east and west (|HA| grows with airmass on both sides).
- H_ped: Delta_EW = 0 at matched airmass; the airmass (or pedestal/S/N) coefficient is non-zero;
  within each side, the airmass slope has the SAME sign east and west.

**Decision rule (fixed before computing).**
- **H_geo favoured** (antisymmetric) if the pooled CPT+TLV Delta_EW 95% CI lies entirely above 0.
- **H_ped favoured** (symmetric) if the pooled Delta_EW CI contains 0 AND excludes +10 m/s, AND
  the pooled airmass coefficient CI excludes 0.
- **Inconclusive** otherwise.
- Supporting (reported, not part of the verdict): the east/west airmass-slope signs; the held-out
  ranking below.

**Held-out comparison (secondary).** 2-fold over stars x 50 splits, per-site coefficients fitted on
the training stars, regressors two-way centred like the response. Score: rms of the held-out
chromatic visit index (star-night mean, star-centred), and the held-out weighted chi2 per exposure.
Delta vs no term with a night-block bootstrap CI on the split-averaged out-of-fold residuals.
Models: none; (a) gsin+gcos per site; (a') per site x era cell; (b) secz1; (c) pedestal share;
(c') pedestal share on the 61 measured frames only; (d) log blue S/N; (e) a+b, a+c, a+d, b+c+d;
control: linear HA; placebos: a, b, c, d, HA with whole-exposure regressors permuted within site
(20 permutations each). H_geo predicts (a) ~ HA < none and (b)-(d) ~ none, (e) ~ (a); H_ped predicts
(b)-(d) < none and (a) no better than (b).

## Test B': what is the ~17 m/s achromatic per-visit term?

**Response.** The exposure residual `resid` of berv3.prep (achromatic, E1+E2+E3, era `all`
zero-points in sample); visit = (star, site, night) mean, star-centred. Night to night 21.4 m/s.

**Checks first.** (i) Confirm that the q RVs come from BANZAI 1-D flux (code path). (ii) Residual vs
trace offset dy on the 61 q exposures with a 2-D extraction (nres4 ext): slope and Spearman; the
nres4 BANZAI immunity (<= 3 m/s) is the expectation.

**Candidates (per exposure, averaged per visit; within-star centred; held out).**
- ThAr fibre: total ThAr line flux (log), ThAr saturation proxy (share of ThAr flux in lines whose
  1-D peak > 2x SATURATE), median chi2 of the brightest 5% of lines, ThAr centroid formal error,
  E2 drift relative to the arc (e12_minus_e1), E2 formal error, E2 line rms, E3 value, E3 formal
  error (nearest arc), arc age dt_arc, E3 gap.
- Calibration set identity: arc file and flat file (random effects: training-star mean residual per
  set applied to held-out stars' visits on the same set).
- Fibre: 0 vs 2 is already an era-cell zero point; tested: fibre switch from the star's previous
  visit; per-fibre night-to-night rms.
- Acquisition: first exposure of a visit vs repeats (within-visit contrast), minutes since block
  start, log hours since the previous science frame on the unit, NRES pressure, ND position.
- Guider: signed mean guide offsets x, y (per site), guide offset magnitude, AGFWHM, sky.
- Star colour (empirical ln F_530-600 / F_416-500 at low airmass) x geometry (gsin, gcos), the
  guider effective-wavelength proxy; per-star rms vs colour and V.
- Case study: HD 26965's two requests on one TLV night.

**Scoring.** Held-out (2-fold over stars x 40 splits) linear model per candidate (global and per
site), score = night-to-night rms of held-out visits; Delta vs no term with a night-block bootstrap
95% CI (1000 resamples) on the split-averaged held-out visit residuals; placebo = candidate permuted
within site (20 permutations), 95th percentile. A candidate "explains part of the term" only if
its held-out Delta CI lies below 0 AND its Delta is below the placebo 2.5th percentile. With ~25
candidates, about one false positive at 95% is expected; any single hit is flagged as needing
replication.

## Results

(Everything below was written after the fits.)

### Test A: geometry or background?

Sanity check: the HA slope of C is +6.7 (CPT), +4.4 (ELP), +0.3 (LSC) and +2.5 (TLV) m/s per hour,
consistent with chromA's blue-minus-red slopes.

**Primary statistic: west minus east at matched airmass (C; m/s; 95% night-block CI, 1000).**

| site | Delta_EW | airmass coefficient | airmass slope, east only | airmass slope, west only |
|---|---|---|---|---|
| CPT | +29.2 [+11.6, +42.3] | -12.8 [-40.6, +16.2] | -30.5 [-47.0, -6.0] | +33.7 [-2.4, +58.6] |
| ELP | +21.8 [+3.3, +39.3] | +17.0 [-19.1, +48.6] | +2.1 [-17.0, +17.3] | +34.8 [-7.3, +67.7] |
| LSC | +1.0 [-7.7, +11.8] | +11.7 [-5.2, +29.3] | +5.9 [-7.6, +15.7] | +12.6 [-8.6, +28.9] |
| TLV | +0.3 [-14.9, +19.7] | -2.3 [-32.3, +26.7] | -23.9 [-45.7, -2.9] | +48.1 [+2.3, +85.7] |
| **CPT+TLV pooled** | **+16.5 [+4.5, +27.9]** | -8.2 [-29.4, +13.5] | | |

- With a quadratic airmass term the pooled value is +16.7 [+4.5, +27.8]. For the blue mean B
  (not differenced) it is +17.8 [+6.7, +30.4].
- **Verdict under the pre-registered rule: H_geo favoured (antisymmetric).** The pooled CPT+TLV CI
  lies above 0. The airmass coefficient is consistent with 0 at every site, and the pooled
  coefficient is -8 [-29, +14]. So the H_ped condition fails as well.
- The signal is carried by CPT (and ELP). TLV on its own shows no step at matched airmass (+0.3).
  Its east-only and west-only airmass slopes do have opposite signs (-24 and +48, both CIs
  excluding 0), which is the antisymmetric signature H_geo predicts. CPT shows the same pattern.
  H_ped predicts slopes of the same sign on both sides; LSC (the null site) is the only site where
  the two slopes share a sign.
- **The nearest-neighbour matched-pair version does not confirm it** (a reported variant, not the
  primary). West minus east in C: CPT +13.3 [-6.9, +34.6] (12 pairs), ELP +20.9 [+3.0, +43.1] (15),
  LSC +1.9 [-5.3, +7.0] (37), TLV -12.6 [-38.1, +13.4] (49). CPT+TLV pooled: -7.5 [-27.2, +13.8].
  There are few pairs per star, TLV's C scatters most (28.6 m/s per visit), and the pairs use only
  stars seen on both sides. So the antisymmetry is solid at CPT and ELP, and unconfirmed at TLV.

**Held out (2-fold over stars x 50, per-site coefficients): rms of the chromatic visit index C.**
With no term it is 21.69 (CPT 21.55, ELP 19.19, LSC 12.64, TLV 28.62).

| model | held out | Delta [95%] | placebo median (2.5%) | CPT | ELP | LSC | TLV |
|---|---|---|---|---|---|---|---|
| geometry gsin+gcos | 20.65 | -1.04 [-2.36, +0.35] | +0.27 (+0.01) | -4.93 | -1.60 | +0.60 | -0.02 |
| geometry per site x era | 46.86 | +25.2 (overfit) | +25.1 | -4.78 | +67.0 | +15.3 | +3.2 |
| airmass | 22.04 | +0.35 [-0.03, +0.80] | +0.15 | +0.41 | +0.81 | +0.01 | +0.27 |
| pedestal share | 22.15 | +0.46 [+0.12, +0.80] | +0.09 | +0.82 | +0.93 | +0.32 | +0.17 |
| log blue S/N | 21.67 | -0.02 [-0.97, +1.10] | +0.20 | +0.49 | +0.91 | -1.06 | -0.31 |
| geometry + airmass | 21.35 | -0.33 [-1.65, +1.10] | +0.48 | -4.29 | -0.46 | +0.73 | +0.84 |
| geometry + pedestal | 21.01 | -0.67 [-2.08, +0.75] | +0.40 | -4.45 | -0.90 | +0.79 | +0.28 |
| geometry + log S/N | 20.53 | -1.15 [-3.35, +1.36] | +0.44 | -5.44 | -1.14 | -0.00 | -0.06 |
| airmass + pedestal + S/N | 22.61 | +0.93 [-0.42, +2.54] | +0.38 | +1.00 | +2.94 | -0.32 | +0.48 |
| linear HA (control) | 20.61 | -1.07 [-2.36, +0.18] | +0.18 | -5.03 | -0.45 | +0.34 | -0.46 |
| HA + airmass | 20.95 | -0.74 [-2.10, +0.66] | +0.32 | -4.53 | -0.54 | +0.37 | +0.17 |

- Only the antisymmetric models (geometry and linear HA) beat their placebos. Both gain about
  5 m/s at CPT and nothing at TLV. The pooled CIs just include 0.
- Every symmetric model (airmass, pedestal, S/N, and all three together) does no better than no
  term or worse. Adding any of them to geometry makes the held-out score worse.
- Geometry and linear HA are indistinguishable (corr 0.99), as stated in the pre-registration.
- *Measured* pedestal share (61 frames, 3 stars; share -0.2% to 9.4%): Spearman with C -0.12.
  Held out, the rms goes from 16.99 to 17.43 (geometry on the same frames 17.72); low power.
- The pedestal share in sample q is small (median 2.2%). A flat additive pedestal changes line
  depth, not line position.

**Conclusion A.** The blue chromatic term is antisymmetric about the meridian, not symmetric in
airmass: H_geo-type, not background or extinction. This holds at CPT (and ELP's blue excess); at
TLV the pre-registered step is absent and only the opposite-sign slopes point the same way. The
data cannot tell tan z (sin q, cos q) from linear HA, so "geometry" here means "a pointing-
antisymmetric term". It does not single out atmospheric dispersion over, for example, feed
flexure, which also changes sign across the meridian. A fixed
per-unit direction could not be tested: the per-era version overfits (13+ cells).

### Test B': the achromatic per-visit term

- **RV source confirmed.** The sample-q RVs come from the BANZAI-NRES e92-1d science-fibre flux
  (cache.py `read_banzai_1d`, read by rv2.py).
- **Trace offset.** On the 61 q exposures with a 2-D extraction, dy has a within-star sd of
  0.012 px. The exposure-residual slope is -8 m/s/px [-144, +139] (Spearman -0.01). Our optimal
  extraction's bias was -819 m/s/px. The implied rms is 0.1 m/s. **Trace offset is not a
  candidate** for sample q.
- **Held-out screen** (250 visits, night to night 21.23 m/s; 2-fold over stars x 40; global and
  per-site fits): **no candidate is a hit.** No Delta CI lies below 0 for any candidate. The best
  point estimates:
  - log ThAr flux, global: -0.25 [-0.91, +0.38];
  - brightest-ThAr-line chi2, per site: -0.34 [-2.45, +0.97];
  - colour x tan z cos q: -0.04 [-0.57, +0.58].
  - All others are +0.02 to +2.3 m/s worse than no term. That covers the ThAr saturation proxy,
    ThAr centroid error, E2 drift and its error and rms, E3 value, E3 error, arc age (signed and
    absolute), E3 gap, fibre switch, minutes since block start, hours since the previous frame on
    the unit, NRES pressure, ND position, signed guide offsets, guide-offset magnitude, AGFWHM,
    guide sky and exposure time.
  - The joint ThAr+E2+E3 model is +3.5 (global) and +31 (per site, overfit). Acquisition jointly
    +0.5; guider offsets +0.4; colour x geometry +0.5.
- **Calibration-set identity.** Arc file: +0.49 [+0.03, +0.97]. Flat file: +0.48. Visits of
  different stars on the same arc file give sigma_common -4.8 m/s (187 pairs); on the same flat,
  -4.4 m/s (527 pairs). No shared calibration-set offset.
- **Fibre.** Fibre 0 gives 21.8 m/s, fibre 2 gives 20.3.
  - Exploratory, not pre-registered as a variance test: visits where the star changed fibre since
    its previous visit scatter more, 26.1 vs 17.9 (difference CI [+0.1, +16.4]). This is driven by
    ELP (37 vs 20); at TLV it is 20.7 vs 20.9.
  - Per-star fibre offsets are not the cause. Leave-one-visit-out with star x fibre means does
    worse than star means (+0.5 [-0.5, +1.6]). The per-star fibre-2 minus fibre-0 rms is 14.4
    against 12.7 expected from noise.
- **Acquisition.**
  - The first exposure of a visit is -1.8 [-3.1, -0.4] m/s below the later ones (190 visits).
  - Within a visit the residual rises with minutes since block start (Spearman +0.16).
  - This is a real but small (~2 m/s) settling term, an order of magnitude below 17 m/s.
- **Star level.** Per-star rms vs the colour proxy: Spearman -0.22. Vs V: +0.40 (19 stars; p ~ 0.09).
- **HD 26965, TLV night 59529.**
  - Two requests 3.7 h apart, on the same fibre, arc set and flat set. Exposure residuals are
    +67.6, +31.5 in the first and +34.3, +24.0 in the second.
  - Over the night the ThAr drift (E2 minus arc) went from -4.5 to +28.2 m/s and HA from -3.0 to
    +0.9 h; the residual did not follow either.
  - A 36 m/s jump between two consecutive exposures of one request (5x the usual within-visit
    scatter) shows the term can change within minutes (these frames have no guider table).
  - The shared star-night part (~+30 m/s in both requests) could be nightly or chance; one case.

**Conclusion B'.** Nothing tested explains the ~17 m/s achromatic per-visit term. Not the
simultaneous ThAr fibre (flux, saturation, centroid errors, E2/E3 values and errors, arc age),
calibration-set identity, fibre choice, acquisition timing, guider offsets, star colour x
geometry, nor trace offset. The only effects found are small: a ~2 m/s first-exposure/settling
term, and an exploratory larger scatter after fibre switches at ELP. The term remains unexplained.

### Files

- `feat6.csv` / `feat6.txt` (features; pedestal model), `ped6_ext.csv` (pedestal training set).
- `testA6.txt`, `testA6_ew.csv`, `testA6_pairs.csv`, `testA6_heldout.csv`, `testA6_index.csv`.
- `testB6.txt`, `testB6.csv`, `testB6_hd26965.csv`, `explB6.txt` (exploratory follow-up).
- `ledger_rows.csv` (run_id prefix `nr7_`).
