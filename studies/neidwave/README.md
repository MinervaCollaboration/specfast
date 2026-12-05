# NEID segment-day offsets at 475-525 nm: NEID's daily wavelengths, or an instrument change the etalon sees?

Pre-registration, written 2026-12-03 before any L2 file below was
downloaded and before any statistic was computed. Follows neidframe
(PR #15). There an exploratory split found the cross-year block excess
dominated by day-to-day, segment-specific velocity offsets in orders
m129-m117 (475-525 nm): +-5-10 m/s per 1024-px segment and day, +-25-33
m/s in m129 on 2025-07-15 and 08-24. Order means were stable and there was
no BERV correlation.

## Target quantity (fixed)

O(d, s): for each segment s and day d, the mean over the day's frames of
the block velocity residual r = v - exposure v - per-segment era offset,
from the neidframe fits (same 15 days, 112 frames, 10 orders, offsets
solved jointly as in neidframe's analyze.zscores). **Green set:** the 24
segments of m129, m123, m120, m117. **Control set:** the other 39 segments
(m141, m135, m111, m108, m102, m99).

## Data

The 112 frames' public L2 files (re-downloaded; ~12 GB). SCI products as
before. New: the CAL fibre (CALFLUX, CALVAR, CALWAVE; the solar CAL
fibre carries the etalon) and header calibration keys.

## Test M: NEID's own daily wavelength solution (metadata)

- delta_NEID(d, s): the velocity-equivalent change of NEID's SCI
  wavelengths in segment s on day d, relative to the 15-day median, after
  removing the day's uniform part. That is c x median over the segment's
  pixels of [ln lambda_d(x) - ln lambda_med(x)], minus that day's median
  over all 63 segments. lambda_d is the day's first frame (NEID's L1 is
  uniform within a day to 1 cm/s).
- **M1 (primary of test M):** Pearson r and OLS slope of O on delta_NEID
  over green (d, s), with a bootstrap over days (2,000 resamples, seed 0).
  If NEID's daily changes are errors, O = +delta_NEID (slope 1). If they
  track a real change, or if NEID's solution is static, O does not follow
  delta_NEID.
  - **"NEID's daily solution causes the offsets"** if r > 0.5 and the
    slope's 95% CI excludes 0 and includes 1.
  - **"not in the delivered wavelengths"** if |r| < 0.2.
  - Otherwise **partial**, with r and the slope reported.
  The sd of delta_NEID in the green and control sets is reported either way.
- **M2 (descriptive, no decision):** per day, the green set's
  across-segment sd of O, tabulated against the header calibration keys
  (WAVECAL, DRIFTREF, DRIFTFUN, drift and zero-point drift, DQ bits, and
  any per-order calibration-source keys found in the L2 header, listed as
  found).

## Arm W: the etalon in the CAL fibre (specfast.wavecal)

- Etalon lines: in a reference frame (the first frame of 2025-04-13,
  mid-span), local maxima of CALFLUX at >= 5 px separation, in the 10
  orders. Each line's wavelength is its CALWAVE value in the reference
  frame (NEID's etalon is stabilised, so it is a fixed comb within the
  era). `identify_lines` predicts each frame's positions from its own
  CALWAVE, and `fit_lines` fits centroids (defaults).
- Static positions and per-exposure perturbation: `fit_stable_model`
  with the CAL fibre as the only and reference fibre, and **its default
  per-exposure drift model `drift="bilinear"`** (low order in pixel and
  order; other arguments default). Two variants, fixed now:
  - **V1:** D_e from the model as built (bilinear).
  - **V2:** V1 plus **one local term per (frame, segment)**: the weighted
    mean of that segment's etalon-line residuals after V1. No other terms
    will be added after looking.
- E(d, s): D_e (V1) or D_e + local (V2), converted to velocity per segment
  (pixels x the segment's dv/dx). Centred as O was: minus each frame's
  mean over all 63 segments, minus each segment's era mean, then averaged
  over the day's frames. The sign is such that a positional shift of the
  CAL lines by +dx implies the SCI wavelengths are off by +dx, and so
  O = +E if the two fibres share the distortion.
- **Primary of arm W:** variance reduction R = 1 - var(O - E) / var(O)
  over green (d, s), with E at slope 1 (not fitted). Day bootstrap as
  above.
  - **"The etalon refit removes the offsets"** if R >= 0.5 with the 95%
    CI lower bound > 0, for V1 or V2 (each reported).
  - If only V2 passes, the local term is needed. It counts as
    **constrained in m129** only if the median formal error of the m129
    local terms (day means) is < 1/3 of sd(O) over m129.
  - If neither passes, the fallback is a cross-star learned
    (segment, day) correction (specfast core's call).
- **Etalon line density** per segment (lines with fitted centroids in >=
  90% of frames), for all 63 segments, with the 475-525 nm segments
  highlighted. Reported whatever the result.
- Controls: R, r(O, E) and r(O, delta_NEID) on the control set.

## Confirmation (only if arm W passes)

Rerun the neidframe fit for the green orders with each frame's SCI
wavelengths multiplied by (1 - E_frame,s/c) per segment (the passing
variant, per-frame E). Paired statistic: the day-to-day segment excess
(neidframe's split), before and after. Ledgered as a paired row.

Every statistic above gets a ledger row.

## Test M results (2026-12-03; wave_m.py -> wave_m_out.txt; run before any L2 download)

| set | n (d, s) | sd(O) | sd(delta_NEID) | r(O, delta_NEID) | slope |
|---|---|---|---|---|---|
| green (m129-m117) | 360 | 4.77 m/s | 5.30 m/s | **+0.894 [+0.746, +0.933]** | **+0.81 [+0.74, +0.84]** |
| control | 585 | 5.35 m/s | 1.39 m/s | +0.145 [+0.052, +0.255] | +0.56 [+0.19, +0.99] |

- **Pre-registered M1 verdict: partial**, only because the slope's CI
  excludes 1 (r = 0.89 is far above 0.5). Substantively, NEID's delivered
  SCI wavelengths change **locally from day to day** in the 475-525 nm
  orders (sd 5.3 m/s per segment beyond the day's uniform drift, against
  1.4 m/s in the other orders). The segment-day velocity offsets follow
  those changes with slope 0.81, about 80% of their variance (r^2). The
  changes behave as errors of NEID's daily solution, not as tracking of a
  real instrument change: if they were real, correcting for them would
  have removed the offsets, not caused them. A slope below 1 may be
  errors-in-variables (a pixel median vs a line-weighted velocity) or a
  real ~20% part. Not separated here.
- M2: every day uses WAVECAL LFCplusThAr and the same DRIFTREF master. The
  three worst days (green across-segment sd 10.5, 9.8, 5.8 m/s on 07-15,
  08-24, 10-21) are the three with the zero-point drift (header ZPTDRIFT)
  furthest from the others' -95..-104: -86.0, -89.8, -62.8 (10-21 also has
  drift0 -5.3). 11-13 and 11-28 (sd 4.3-4.4; -90.2, -88.9) follow the same
  pattern. Descriptive only.

## Addendum (2026-12-03, written after test M and before running it): arm S, a static era wavelength map

Prompted by M1 and declared before computing. Refit the neidframe groups
containing the green orders (orders 141,135,129,123 and 120,117,111; same
frames and settings) with each frame's SCI wavelengths replaced by a
**static map times a uniform scale**: lambda_e(x) = lambda_med(x) x
exp(u_e). Here lambda_med is the per-pixel median over the 15 days of
NEID's daily wavelengths, and u_e is the median over all 76 cached orders'
pixels of ln(lambda_e / lambda_med). This keeps NEID's uniform drift and
removes its day-to-day local changes.

- **Primary of arm S:** ratio var(O_S) / var(O) over green (d, s), with
  O_S recomputed from the refit the same way. Day bootstrap. Prediction
  from M1 (1 - r^2): ~0.2.
  - **"A static map removes the offsets"** if the ratio is <= 0.5 with the
    95% CI upper bound < 1.
- Secondary: the same ratio on the control orders in those groups (141,
  135, 111; prediction ~1), and the paired change of neidframe's within-day
  and day-to-day X per order.

## Arm W status (2026-12-03): blocked on data

None of the 112 L2 files could be downloaded: the public archive answered
"File is not available" for every one. A fresh metadata query returns no
solar frames for 2025-02-13, 2024-05-17 or 2026-11-01-02, while night-time
targets on the same dates are still listed. The solar L2 files were
listed and downloadable when the line-atlas caches were built (2026-11),
and those caches keep only the SCI fibre. Arm W waits until the solar L2
files are public again. Nothing of arm W has been computed.

## Arm S results (2026-12-03; fit_static.py, wave_s.py -> wave_s_out.txt)

Both refits converged (3 sweeps).

| set | sd(O) base -> static | var ratio [95% CI, day bootstrap] |
|---|---|---|
| **green** (24 segments) | 4.77 -> **1.81 m/s** | **0.143 [0.087, 0.333]** |
| control in these groups (m141, m135, m111; 18 segments) | 2.37 -> 2.10 m/s | 0.789 [0.590, 0.983] |

**Verdict (addendum rule): a static map removes the offsets.** The ratio
0.14 matches the 1 - r^2 = 0.20 that test M predicted.

Per order, X total / within-day / day-to-day (sigma^2), base -> static:
m129 3.58 / 0.02 / 4.87 -> **0.09 / 0.02 / 0.11**; m123 2.10 / 0.13 / 1.96
-> 0.30 / 0.13 / 0.22; m120 1.94 / 0.25 / 1.76 -> 0.67 / 0.25 / 0.47; m117
0.87 / 0.10 / 0.96 -> 0.36 / 0.10 / 0.34; m111 0.40 -> 0.31; m135 0.17 ->
0.09; m141 0.08 -> 0.05. Within-day X is unchanged everywhere, as it
should be: the wavelengths change per day, not within one.

- NEID's day-to-day local wavelength changes are errors for this
  purpose. Replacing them with one static map per era, keeping NEID's
  uniform per-frame drift, removes ~86% of the segment-day offset variance
  in 475-525 nm, and some in the other orders too.
- A remainder is left in m120 and m117 (day-to-day 0.47 and 0.34
  sigma^2): possibly real local changes, which a reference-fibre solution
  (arm W, blocked) could test.
