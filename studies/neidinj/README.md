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
