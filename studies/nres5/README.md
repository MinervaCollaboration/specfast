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

(appended after the red-order RVs are computed)
