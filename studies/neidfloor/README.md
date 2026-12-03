# NEID solar floor: does specfast reach the photon limit on the Sun?

Pre-registration, written 2026-12-03 before any statistic below was
computed. It uses only the per-block velocities already produced for
FINDINGS 2026-11-25 "NEID solar data through specfast (PR #9)" (runs
e2021_inf and e2024_inf: 6 days, 40 x 55 s frames each, 18 orders at
409-639 nm, 109 segments, infer mode, per-era template). No new fits.

## Question

On the Sun, specfast's within-day rms is 0.80 / 0.87 m/s (2021 / 2024) and
the NEID DRP's 0.78 / 0.81 m/s, against formal errors of 0.22-0.25 m/s per
exposure. The two pipelines correlate at r = 0.92-0.97 inside the noon
block. Is the ~0.8 m/s the Sun (or another signal common to all orders),
with specfast at its photon limit, or does specfast carry incoherent noise
above its formal error?

## Method

For each exposure, block velocities minus a per-(segment, era) zero point
(the weighted mean of that segment over its era's exposures), good blocks
only, combined by inverse-variance weights into:

- **Split S (segments):** half A = even segment index within each order,
  half B = odd. Both halves sample every order, so a chromatic signal is
  common to both.
- **Split O (orders):** half A = even order index in the 18-order list,
  half B = odd. Interleaved in wavelength.

Per day, residuals about the day's linear trend in time (the FINDINGS
intraday convention; also reported about the daily mean), then:

1. **Incoherent noise per exposure:** rho = sd(v_A - v_B) / median
   sqrt(sigma_A^2 + sigma_B^2), the half-difference scatter over its formal
   error (formal sigma_A, sigma_B from the block weights, scaled by nothing).
   The full-set incoherent noise is then rho x the full formal error.
2. **Common signal:** sqrt(cov(v_A, v_B)), compared with the full within-day
   rms and with the DRP's.
3. **Binning curve:** rms of consecutive-exposure bins of N = 1, 2, 4, 8
   within the contiguous noon block, for specfast, the DRP and v_A - v_B.
   White noise falls as N^-1/2; the solar signal (granulation,
   supergranulation) does not.
4. **specfast - DRP:** the per-exposure difference against what the
   incoherent noise of each pipeline allows (they share photons, so this
   is a consistency check, not a test).

## Predictions and decision rule

- Prediction: rho is 1.0-1.2 (the segment-level excess is 1.13), and the
  common signal is 0.75-0.85 m/s, matching the DRP's within-day rms, so the
  0.8 m/s is common to all orders and both pipelines: the Sun, at this
  cadence, not specfast.
- **specfast at the photon limit on the Sun** if rho <= 1.2 in both splits
  and both eras, and the half-difference bins down as N^-1/2 (slope within
  0.1 of -0.5).
- **Report to specfast core** (error model) if rho > 1.2 in either split,
  or if the half-difference bins down slower than white: an incoherent
  floor that the formal errors miss.
- A split-S vs split-O difference in the common part would mean a
  chromatic common signal; reported, not acted on here.

## Not in scope

The day-to-day floor (nightly-mean rms), activity correction, and the
77-day line-atlas data set; those are later studies.
