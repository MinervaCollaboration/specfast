# NRES nres5: red-order test of the chromatic hour-angle term (pre-registration)

Written 2026-11-29, before any red-order (echelle orders 52-77, ~600-870 nm) radial velocity was
computed. The commit that adds this text to specfast (branch `nres5`) is the time stamp. Everything
below the line "Results" is added afterwards; the text above it is not edited after the red RVs exist
(corrections, if any, are appended and marked as post-registration).

## What is being tested

The nres4 entry found an hour-angle (HA) slope in the absolute per-order RV residuals of the quiet
sample (sample q: 442 exposures, 19 stars, orders 78-112 = 416-598 nm; script `chromA`). In m/s per
hour at 422/453/501/555/591 nm:

| site | 422 | 453 | 501 | 555 | 591 |
|---|---|---|---|---|---|
| CPT | +8.4 | +6.7 | +2.4 | +0.1 | +0.6 |
| ELP | +10.1 | +9.6 | +6.0 | +4.5 | +4.3 |
| LSC | +0.2 | +0.0 | -0.3 | -0.7 | +0.3 |
| TLV | +9.1 | +4.5 | +0.9 | -0.0 | +1.5 |

Hypothesis (H_disp): telescope-feed flexure plus atmospheric dispersion plus incomplete far-field
scrambling of the octagonal fibre, coupled through chromatic defocus of the spectrograph camera (no
white pupil; all-spherical, standard-glass optics). The unfiltered guider centres the light at an
effective wavelength lambda_g. Atmospheric dispersion displaces light of wavelength lambda from the
guided point by 206265 [n(lambda) - n(lambda_g)] tan z arcsec along the parallactic angle, so the HA
slope of the RV at wavelength lambda is

    s(lambda) = A * D(lambda),   D(lambda) = 206265 [n(lambda) - n(lambda_g)] <tan z>_site

with n the Edlen-type air index at the site's median pressure and temperature, and <tan z> the
site's mean tan z over sample q. A is in m/s per hour per arcsec of dispersion offset.

Within 416-598 nm, lambda_g is degenerate with an achromatic constant. Orders 52-77 break the
degeneracy: blueward of lambda_g, D > 0; redward, D < 0.

## Sample geometry (computed from sample q, no RVs)

| site | N exp | <tan z> | median tan z | 16-84% | median abs(HA) (h) | P (hPa) | T (C) |
|---|---|---|---|---|---|---|---|
| CPT | 77 | 1.154 | 1.251 | 0.70-1.58 | 2.94 | 831 | 10.8 |
| ELP | 92 | 1.032 | 1.037 | 0.58-1.51 | 2.89 | 801 | 16.4 |
| LSC | 125 | 1.026 | 1.007 | 0.58-1.56 | 2.18 | 786 | 12.0 |
| TLV | 148 | 0.938 | 0.886 | 0.38-1.50 | 2.33 | 913* | 15.4 |

All sites: mean tan z 1.020, median 1.025. *TLV headers carry pressure 0; the standard atmosphere
at the site altitude (875 m) is used.

## Fit to the blue slopes (chromA bootstrap errors), and the prediction

| site | lambda_g (nm) | dchi2<1 range | A (m/s/h/arcsec) | chi2 / dof | constant-only chi2 / dof |
|---|---|---|---|---|---|
| CPT | 572.5 | 560-588.5 | +9.67 | 3.5 / 3 | 45.5 / 4 |
| TLV | 595 | 568-658 | +5.18 | 11.5 / 3 | 18.5 / 4 |
| ELP | 759.5 (grid edge) | >688 | +10.7 | 0.6 / 3 | 4.9 / 4 |
| LSC | unconstrained | - | +0.6 | 0.8 / 3 | 0.8 / 4 |

**Prediction under H_disp.** At CPT and TLV the absolute per-order HA slope crosses zero near
570-600 nm and turns NEGATIVE redward:

    P_site(lambda) = -A * 206265 [n(lambda_g) - n(lambda)] <tan z>_site

| site | 660 nm | 720 nm | 780 nm | 800 nm | 840 nm | 800 nm at tan z = 1 |
|---|---|---|---|---|---|---|
| CPT | -2.3 | -3.4 | -4.3 | -4.5 (dchi2<1: -3.6 to -5.3) | -5.0 | -3.9 |
| TLV | -0.8 | -1.3 | -1.7 | -1.8 (dchi2<1: -0.7 to -2.7) | -2.0 | -1.9 |

n(lambda_g) - n(800 nm) is 0.407 arcsec (CPT) and 0.373 arcsec (TLV) per unit tan z.

**Alternative (H_alt: an achromatic or blue-only effect).** Red slopes ~0 at CPT and TLV (their
555-591 nm slopes are ~0), and ~+4 m/s/h at ELP (its achromatic level).

## Measurement (fixed before computing)

- Orders 52-77 from the re-fetched e92-1d frames of the same 442 exposures; E1+E2 ("e12")
  wavelengths from the same stable model and the frame's own ThAr-fibre drift; template-matching RVs
  with the rv.py/rv2.py configuration (templates inferred from each star's own spectra; BANZAI-NRES
  telluric mask, 50% humidity spectrum < 0.98, +-0.12 A). Orders 78-112 RVs are not recomputed.
- Order selection: a segment is dropped if its telluric mask fraction exceeds 0.6 (less than 40% of
  pixels unmasked) or if fewer than 500 common good pixels remain.
- The red per-order residual is built exactly as in chromA (block RV minus its (star, order,
  segment) mean, plus the E3 shift, minus the SAME achromatic era-cell zero point taken from the
  78-112 RVs), averaged over segments, outlier-clipped, two-way centred per (star, order) and
  (era cell, order). The exposure-level outlier cut uses the blue orders only, as in chromA, so the
  blue slopes are unchanged.
- Bins: the chromA bins (380-430-480-530-580-630 nm) extended by 630-680-730-780-830-870 nm.
- **Primary statistic.** Per site, the HA slope fitted jointly to all exposure-orders with order
  wavelength in 700-870 nm ("red band"), chromA weights (15 m/s per-order excess). Its 95% CI is the
  2.5-97.5 percentile of 1000 night-block bootstrap resamples (blocks = site-nights). The predicted
  value P_site is the formula above evaluated at the weight-averaged wavelength of the red band.

## Decision rule (fixed before computing)

- **SUPPORTED** if all hold:
  1. CPT red-band slope: 95% CI upper bound < 0, and P_CPT lies inside the 95% CI;
  2. TLV red-band slope: 95% CI contains P_TLV (TLV is the weaker prediction and only must not
     contradict it);
  3. conclusion 1 still holds with the water-band orders excluded (orders overlapping 715-735 nm or
     810-840 nm, and the O2 A band 759-770 nm).
- **FALSIFIED** if either:
  1. at BOTH CPT and TLV the red-band 95% CI contains 0 and excludes the predicted negative value
     (CI lower bound > P_site); or
  2. the CPT red-band 95% CI lies entirely above 0 (wrong sign).
- **PARTIAL** if the CPT red-band slope is significantly negative (CI upper < 0) but excludes
  P_CPT (sign right, amplitude wrong), or if criterion 3 fails.
- **INCONCLUSIVE** otherwise (e.g. the CIs contain both 0 and P).

ELP is reported as a check of H_alt (+4 expected under H_alt, about -0.5 under H_disp with its
poorly constrained lambda_g); LSC is the null site (~0 under both).

## Secondary analyses (fixed before computing; reported, not part of the verdict)

- Fit of s(lambda) to all bins (blue + red) per site: dispersion shape with lambda_g and A free,
  and the same plus an achromatic constant.
- Held-out comparison, 2-fold over stars x 50 splits, per-site parameters, score = held-out
  weighted chi2 of the two-way-centred exposure-order residuals predicted as s_site(lambda) * HA:
  zero model; achromatic (s = const); dispersion shape; dispersion shape + constant; smooth
  chromatic (quadratic in 1/lambda); placebos = the dispersion and smooth models with HA permuted
  within site.
- Telluric leakage: red-band slope with water-band orders excluded; correlation of the per-exposure
  red-band residual with humidity (and with precipitable water vapour if available); red-band slope
  per humidity tercile.
- Wavelength-solution rms per order (arc lines against the stable model) and telluric mask fraction
  per order.

## Post-registration deviations (appended; decided before any red-order slope was computed)

1. **Spike mask (ThAr-fibre leakage).** The first red run (tau Cet) did not converge (exposure
   velocities jumping by up to 2.4 km/s between sweeps). Cause: strong Ar lines of the simultaneous
   ThAr fibre leak into the science fibre as ~4-px spikes at fixed detector pixels, 40-200x the
   stellar continuum (e.g. order 62 near px 1370, order 60 near px 1572); segments containing them
   had reduced chi2 of 10^3. Added to the red RVs only: per exposure, pixels with flux/blaze > 1.25x
   the local envelope (64-px running max of a 15-px running median) are masked, dilated +-4 px;
   pixels flagged in >= 20% of a star's exposures are masked in every exposure, dilated +-5 px.
   With it, tau Cet converges to 0.09 m/s per sweep in 6 sweeps (rv2 tolerance 0.05). The 78-112 RVs
   are not changed. No slope had been computed when this was decided.
2. **Order 53** (~875-886 nm) lies outside the pre-registered bins (to 870 nm) and is reported only
   per order. Order 52 has no pixels with valid wavelengths common to all exposures and is skipped
   by rv.build.

## Results

(appended 2026-11-29 after the red-order RVs were computed; scripts v5/rv5.py, v4/chromA_red.py,
v4/chromA_red_clean.py; outputs chromA_red.txt, chromA_red_slopes.csv, chromA_red_orders.csv,
chromA_red_fits.csv, chromA_red_heldout.csv, chromA_red_clean.txt)

**Data.** 442/442 exposures. 346 e92-1d frames re-fetched (none failed), cached with all 68 orders
(1.4 GB, FITS deleted); the 96 original-three-star frames come from the existing all-order cache.
Re-fetched frames are bit-identical to the full2 cache in orders 78-112. E1+E2 wavelengths for
orders 52-77 from the same stable models (recomputed 78-112 wavelengths agree with full2 to 0 m/s).
Wavelength-model per-line precision (arc-line scatter about the static reference after the arc's
drift), orders 54-77: 53-96 m/s per line (0.04-0.07 px), as good as or better than 78-112 (73-129 m/s);
orders 52-53: 151 and 118 m/s (fewer lines). Absolute accuracy at the reference positions: 150-620 m/s
per order (constant per era; absorbed by the inferred templates). Table: wave_rms_per_order.csv.
RVs: 19 stars, 82-85 segments each; 16-19 segments dropped per star by the 0.6 bad-fraction rule
(heaviest: orders 57, 64, 65 with telluric fraction 0.61-0.66 and 71-75% of segments dropped, 61
(O2 A) 0.59 / 50%, 52 0.54 / 50%). Per-order mask table: red_orders_mask.csv. Convergence: 5 of 19
stars met the 0.05 m/s rule; the rest ended 6 sweeps with max relative exposure change 0.02-3.4 m/s
(the full2 blue runs ended with up to 246 m/s; 16 of them unconverged).

**Absolute HA slopes (m/s per hour), bin centres in nm, night-block bootstrap 95% CI** (bins 0-3
identical to chromA; the 580-630 bin now also contains orders 76-77):

| site | 422 | 453 | 501 | 555 | 598 | 657 | 709 | 753 | 805 | 849 |
|---|---|---|---|---|---|---|---|---|---|---|
| CPT | +8.4 | +6.7 | +2.4 | +0.1 | +0.1 | +0.1 [-0.8,+1.1] | +1.1 [-0.7,+2.5] | +1.3 [-2.2,+4.0] | +0.8 [-5.0,+3.9] | +7.0 [+1.2,+15.6] |
| ELP | +10.1 | +9.6 | +6.0 | +4.5 | +4.1 | +2.9 [+0.6,+5.6] | +2.6 [-1.3,+7.6] | +1.6 [-2.2,+5.6] | -0.4 [-7.1,+6.5] | -5.5 [-16.8,+4.2] |
| LSC | +0.2 | +0.0 | -0.3 | -0.7 | +0.4 | +0.1 [-1.4,+2.1] | -0.6 [-4.4,+3.5] | +5.5 [+2.4,+9.7] | -1.8 [-8.3,+5.8] | +3.4 [-3.0,+8.3] |
| TLV | +9.1 | +4.5 | +0.9 | -0.0 | +0.9 | +0.3 [-0.7,+1.4] | -1.0 [-2.9,+1.9] | -1.1 [-3.9,+1.7] | +4.8 [+1.5,+8.4] | +2.7 [+0.2,+5.6] |

**Primary statistic (red band 700-870 nm):**

| site | lambda_eff | slope [95% CI] | P (H_disp) | no water-band orders | telluric fraction < 0.2 |
|---|---|---|---|---|---|
| CPT | 781 nm | +2.38 [+0.84, +3.77] | -4.32 | +1.55 [-0.63, +3.75] | +0.36 [-1.43, +2.39] |
| TLV | 781 nm | +0.69 [-0.97, +2.04] | -1.70 | +1.45 [-1.07, +3.68] | -0.41 [-2.96, +2.26] |
| ELP | 779 nm | -0.14 [-4.97, +4.46] | -0.25 | +0.35 [-5.02, +4.89] | +0.27 [-3.85, +3.78] |
| LSC | 779 nm | +3.25 [+0.36, +6.91] | -0.51 | +3.64 [-0.50, +9.19] | +7.16 [+2.77, +13.48] |

**VERDICT under the pre-registered rule: FALSIFIED.** Falsification condition 2 holds for the primary
statistic (CPT red-band CI entirely above 0). With the water-band orders excluded, condition 1
holds instead (CPT and TLV CIs both contain 0 and exclude P). In no variant is the CPT red slope
negative; P_CPT = -4.3 is excluded by >= 5 m/s/h in every variant.

**Exploratory (not pre-registered): telluric-clean 600-690 nm orders** (69, 70, 73, 75, 76, 77; the
best red data): CPT -0.12 [-0.71, +0.58] vs H_disp -1.80; TLV +0.15 [-0.61, +1.14] vs -0.46; ELP
+3.72 [+1.26, +6.41] (H_alt +4); LSC +0.23 [-1.10, +1.69].

**Fits to all bins** (chromA_red_fits.csv; the bootstrap covariance of the 10 bins is poorly
conditioned, so the full-covariance chi2 values are large; diagonal chi2 in brackets): CPT disp
lambda_g 459 nm, A +1.95, chi2 235/8 [83]; disp+const lambda_g 705 nm (unconstrained, 430-870),
chi2 235/7 [29]; constant-only 334/9. TLV disp chi2 66/8 [36] vs constant 65/9. ELP disp+const:
const +2.5 m/s/h, chi2 35/7 [1.9]. With the red bins the dispersion shape no longer fits CPT or TLV;
the blue lambda_g ~570-600 nm solution is ruled out.

**Held-out (2-fold over stars x 50; chi2 reduction vs no HA term, mean +- sd over splits):**
- scored on all orders: smooth chromatic +2734 +- 745, dispersion +2476 +- 678, dispersion+const
  +2378 +- 706, achromatic +1408 +- 646; placebos -348 to -558.
- scored on the red orders only: every model is worse than no term (achromatic -394, dispersion+const
  -194, dispersion -136, smooth -37); placebos -57 to -129. Models trained mostly on the blue do not
  predict the red, and the dispersion shape's negative red prediction is the wrong direction.
- scored on blue only: smooth +2771, dispersion +2612, achromatic +1802.

**Telluric water.** The red-band per-exposure residual is not correlated with ground humidity at
CPT (Spearman +0.17, p 0.13), ELP (0.00) or LSC (-0.06); at TLV (median humidity 63%) it is (+0.19,
p 0.02). Humidity is not correlated with HA (|rho| <= 0.27). Red-band slopes by humidity tercile
scatter without trend. No PWV is in the archived headers. The noisy 750-870 nm bins (LSC 753 +5.5,
TLV 805 +4.8, CPT 849 +7.0) sit in or next to the water and O2 bands; the clean 600-690 nm orders
are flat at CPT, TLV and LSC.

**Reading.** At CPT and TLV the HA term is a blue-only effect: large at 420-450 nm, zero from 555 nm
through 690 nm, and not negative redward. At ELP it is a roughly achromatic +3-4 m/s/h plus extra in
the blue, declining slowly to the red. The dispersion-coupled mechanism, with an unfiltered-guider
lambda_g of 570-600 nm, is falsified as the cause of the blue slope at CPT and TLV. Not excluded: a
mechanism whose chromatic response is confined to the blue (e.g. camera defocus coupling that is
strong only in the blue, or dispersion with a guider wavelength far in the red together with a
blue-only coupling).

**Caveats.** (1) The ThAr-leak spike mask is a post-registration addition (see above). (2) The red
block RVs scatter more than their formal errors (2x at 600-700 nm, 4-5x beyond 800 nm, probably
unmasked weak water lines), so the chromA weights overweight the far red; the bootstrap CIs include
this. (3) Red templates are inferred from sample-q exposures only; the blue ones from all full2
exposures of each star.
