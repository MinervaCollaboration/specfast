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
