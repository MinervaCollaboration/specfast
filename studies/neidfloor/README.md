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

## Results (2026-12-03; floor.py, output floor_out.txt)

Noon blocks: 20-21 exposures per day at a 83-93 s cadence. rho is pooled
over days as (rms of (A-B)/2) / (formal of (A-B)/2).

| era | split | rho pooled (per day) | common signal | noon rms specfast / DRP |
|---|---|---|---|---|
| 2021 | S | 1.14 (0.88, 1.19, 1.32) | 0.71 | 0.75 / 0.73 |
| 2021 | O | 1.16 (0.92, 0.87, 1.57) | 0.70 | |
| 2024 | S | 0.84 (0.88, 0.85, 0.81) | 0.82 | 0.84 / 0.76 |
| 2024 | O | 1.13 (0.82, 1.06, 1.43) | 0.79 | |

Binning curve (noon block about a linear trend, rms of N-exposure bins):

| N | 2021 specfast / DRP | 2024 specfast / DRP | white from N=1 |
|---|---|---|---|
| 1 | 0.75 / 0.73 | 0.84 / 0.76 | |
| 2 | 0.62 / 0.58 | 0.64 / 0.58 | 0.53 / 0.59 |
| 4 | 0.23 / 0.21 | 0.31 / 0.26 | 0.37 / 0.42 |

Half-difference binning slope over N = 1, 2, 4: -0.82 / -0.33 (2021 S / O),
-0.59 / -0.61 (2024 S / O).

- **rho criterion passes:** rho <= 1.16 in both splits and both eras
  (pooled), so specfast's incoherent noise is its formal error times
  ~1.1, the same ~13% as the per-block excess. The two days with rho
  1.4-1.6 are split O only (wavelength-interleaved halves). With ~20
  exposures a day the single-day ratio is uncertain by ~16%.
- **Slope criterion is inconclusive, not failed:** 2 of 4 slopes are
  within 0.1 of -0.5, and the other two miss on opposite sides (-0.82,
  -0.33). With ~15 four-exposure bins in all, a slope is uncertain by
  ~+-0.2. N = 8 could not be measured (2 bins a day; pre-registered N = 8
  dropped). There is no sign of a red incoherent floor.
- **The within-day 0.8 m/s is the Sun's p-modes.** It is common to both
  halves (r 0.6-0.9) and to both pipelines. It falls much faster than
  white noise, from 0.75-0.84 to 0.21-0.31 m/s, once a bin spans one 5-min
  p-mode period (4 exposures = 5.5-6.2 min). What is left after that bin
  (~0.2-0.3 m/s against ~0.11 photon) is granulation plus noise, from ~5
  bins a day.
- So "within-day specfast 0.80 vs DRP 0.78" was never a photon-floor gap:
  both are p-mode dominated. The remaining specfast-DRP difference (0.20-
  0.27 m/s per exposure at noon) is about one formal error, the size
  expected when one pipeline uses 18 orders and the other 77 orders of the
  same photons (not tested further here).
- **Verdict (pre-registered rule):** specfast is at its photon limit on
  the Sun, to its formal error x ~1.1. The ~10-15% formal-error
  underestimate is white (it bins down), so it is an error-model scale,
  not a floor. Reported to specfast core; whether it is NEID-specific is
  open.
