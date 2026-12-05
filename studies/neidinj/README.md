# NEID injection test: where does the 1.13 block residual / formal excess come from?

Pre-registration, written 2026-12-03 before any injection was run or any
residual statistic below was computed. Follows the solar floor study
(branch neidfloor, PR #12). That study found specfast's incoherent noise
on the Sun to be its formal error x ~1.1, the same as the per-block
excess beta = 1.13 of the 2026-11-25 solar runs, and white.

beta, as in those runs: the rms over good blocks of (block v - exposure v
- per-segment offset) / block formal sigma. The block formal sigma is the
unscaled Gauss-Newton covariance with the template held fixed.

## Data and truth

To keep compute small (one process, threads = 1), one day and four orders:
2021-04-03 (the same quality cut as the solar runs, ~40 frames), orders m
= 99, 117, 123, 135 (620, 524, 499, 454 nm; all of each order's 1024-px
segments that pass the telluric mask), and the same model as sfrun.py
(infer, L1 wavelengths fixed, Gaussian LSF R = 110k, cubic continuum
after the blaze, telluric mask).

- **Real fit R:** infer mode on the real frames, 6 sweeps. beta_R is
  measured on it (prediction: 1.10-1.16, as in the full run).
- **Truth T:** R's final template, continuum and wavelength per block,
  and exposure velocity (the velocity every block of an exposure is
  evaluated at). Noiseless model m = T evaluated per block.
- **Noise:** synthetic data = m + N(0, sigma_L1) per pixel, with sigma_L1
  from the L1 variance, masked pixels kept masked. Four realisations
  (seeds 1-4).

## Tests

- **(a) Template fixed at truth:** start at T, template held at T's, zero
  points held, nuisance steps only (to a 0.02 m/s tolerance). beta_a
  is computed from the block v against the true exposure velocity (no
  offsets fitted), and also as defined above.
- **(b) Infer:** the same noisy data, fitted exactly as R was: flat start,
  template learned, 6 sweeps. beta_b as defined above. The exposure-level
  ratio is the rms of (exposure v - true v - mean) over the exposure
  formal error.
- **(c) Pixel residuals of R:** r = (data - model) / sigma_L1 per pixel,
  binned in deciles of the per-pixel S/N (flux / sigma, the flux level)
  and in five bins of normalised model depth (continuum to line core).
  Reference: the same statistic on (b)'s synthetic fits, which has the
  same fitting procedure and degrees of freedom. The ratio rms_R / rms_b
  per bin is the excess of real pixel noise over the variance array.

## Predictions and reading

- (a): beta_a = 1.00 +- 0.03. If it is above 1.05, specfast's error
  propagation is wrong given its own inputs (core).
- (b): beta_b - beta_a <= 0.03. With a 0.7 km/s barycentric range in a
  day, template noise is nearly common to all exposures and goes into the
  segment offsets. If beta_b exceeds beta_a by more than 0.05, the formal
  errors leave out the template's uncertainty (core: template module or
  combine).
- (c): if rms_R / rms_b is above 1 and grows with S/N, the L1 variance
  or flat-field structure is low (NEID-specific). If it is flat in S/N
  but grows toward line cores, it is model mismatch (template, LSF), which
  is core or stellar. A flat ratio of ~1 in both bins means the pixel noise
  is right.
- **Remainder:** whatever of beta_R^2 - 1 is not explained by (a)-(c) is
  real per-segment velocity scatter, stellar (granulation acting on
  different lines differently) or instrumental. This test cannot tell those
  apart. Reported as the remainder, not attributed.

All four seeds are reported; the means are quoted with their seed-to-seed
error.

## Results (2026-12-03; inj.py, output inj_out.txt)

1000 blocks (25 segments x 40 exposures), 4 seeds. One clarification
discovered on a one-order smoke test, before the full run: beta as defined
subtracts the exposure and segment means, which removes degrees of freedom
(about sqrt(24/25 x 39/40) = 0.97 here, ~0.99 in the 109-segment runs).
So beta on this subset is compared real vs synthetic at the same
definition, and beta_true (against the injected velocity, no means
removed) is the clean check of error propagation.

| | beta | beta_true | exposure ratio |
|---|---|---|---|
| (a) template fixed at truth | 0.940 +- 0.015 | 0.976 +- 0.012 | 1.06 +- 0.07 |
| (b) infer, flat start | 0.932 +- 0.015 | 0.955 +- 0.013 | 1.06 +- 0.06 |
| real fit R | **1.069** | | |

(c) pixel rms, real / synthetic (b, mean of 4 seeds):

| S/N decile (67 ... 619) | 1.02 1.03 1.03 1.03 1.02 1.03 1.03 1.03 1.04 **1.08** |
|---|---|
| normalised depth (<0.02, 0.02-0.1, 0.1-0.25, 0.25-0.5, >0.5) | 1.04 1.03 1.03 1.03 1.02 |

- **(a) passes:** specfast's error propagation is right given its inputs
  (beta_true 0.98 +- 0.01, slightly conservative; exposure level 1.06 +-
  0.07).
- **(b) passes:** learning the template from the same frames adds nothing
  (beta_b - beta_a = -0.008, paired over seeds 95% CI -0.010 to -0.005: nonzero but negligible). Over one day the template's noise is
  common to all exposures and goes into the segment offsets. No core
  template or combine issue.
- **The excess is real:** beta_R / beta_synthetic = 1.069 / 0.936 = 1.14,
  the same ~1.13 as the full runs, now against the correct synthetic
  baseline.
- **(c) the L1 variance is ~3% low,** flat in S/N up to the top decile,
  where it is 8% low (flux-dependent: flat-field or fixed-pattern noise,
  NEID-specific). It is a little larger in the continuum than in line cores
  (1.04 vs 1.02), so it is not template or LSF mismatch. A 3% pixel excess
  explains only ~3% of the 14% in block velocities: in variance, ~20% of
  the excess (1.03^2 - 1 of 1.14^2 - 1).
- **Remainder (~80% of the excess variance):** real per-segment velocity
  scatter, ~0.5 sigma per block. Not attributed (pre-registered).

### Exploratory (not pre-registered): which orders carry the remainder

beta per order, real / synthetic mean (same definition): m135 (454 nm)
0.99 / 0.94 = 1.05; m123 (499 nm) 0.96 / 0.91 = 1.05; m117 (524 nm)
1.06 / 0.94 = 1.12; **m99 (620 nm) 1.22 / 0.93 = 1.31**. The excess grows
to the red, as the per-line within-day excess does in the weak-lines study
(relative excess rising with wavelength). The leading candidate is
telluric absorption too weak for the 0.99 mask, varying with airmass
through the day. The test would be beta per segment against the summed
NEID telluric-model depth in that segment, or a mask at 0.999. Not done
here.
