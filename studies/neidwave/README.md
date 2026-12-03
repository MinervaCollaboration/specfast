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
