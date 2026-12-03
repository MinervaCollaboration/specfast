# NEID: in which frame do the residuals cohere? (detector map vs template vs noise)

Pre-registration, written 2026-12-03 before any fit below was run and
before any residual was computed. Follows neidtell (PR #14). There, the
per-segment block excess X tracked segment S/N (exploratory) and was not
tellurics.

## Question

The residuals carry per-segment velocity scatter beyond the noise. Is the
residual structure behind it:
- fixed on the **detector** (flat field, PRNU, detector response)? Core
  action: a measured map for the PR #10 engine's detector-map hook.
- fixed in the **stellar rest frame** (template error the inferred template
  does not absorb)? Core action: the template module.
- in **neither** (noise-like)? Core action: a fractional noise term in the
  error model.

## Data (fixed)

- One wavelength era: NEID DRP v1.5.3, master wavelength group starting
  2024-09-02. Solar days from the line-atlas caches, 2025-02-13 to
  2025-12-18 (22 days, 10 frames each, ~17-22 h UT).
- Day cut, fixed from header quantities only (median EXTSNR >= 200 and
  median exposure-meter CV <= 0.27). It keeps **16 days**: 2025-02-13,
  02-27, 03-21, 03-28, 04-13, 04-25, 05-02, 05-11, 06-09, 06-17, 07-15,
  08-24, 10-21, 11-13, 11-28, 12-18. It drops 07-01, 08-17, 09-07, 09-17,
  10-10 and 12-03. Frame cut: the solar runs' rule (EXTSNR >= 0.8 x the
  day's 90th percentile; meter CV <= 1.3 x the day's median).
- The solar BERV spans about -1.4 to +0.06 km/s over these days, so the
  stellar spectrum moves by up to ~2 px on the detector between days. Large
  shifts are not possible for the Sun. One pixel is enough to decorrelate
  pixel-scale detector structure.
- Orders m = 141, 135, 129, 123, 120, 117, 111, 108, 102, 99 (435-620 nm),
  spanning the neidtell X range. All 1024-px segments pass the 0.99 mask.

## Fit (as the solar runs)

specfast infer mode (sfrun.py's build and run): L1 wavelengths fixed
(reference wavelengths x the per-frame scale), Gaussian LSF R = 110k, cubic
continuum after the blaze, telluric mask T < 0.99 in any frame, one
template per segment learned from all 16 days, 6 sweeps. Run in three
order groups (one process each). Saved per block and pixel: the
fractional residual u = (data - model)/model and its weight
w = (model/sigma)^2.

Caveat, fixed in advance: an inferred template absorbs whatever coheres in
the stellar frame. Stellar-frame coherence in its residuals therefore
means the template under-fits, which is still the template-module action.
It also absorbs the part of a detector pattern that the spread of shifts
averages over. Both kinds of residual survive only partly. The test asks
which frame the surviving residual coheres in.

## Primary statistic

Per stellar shift of frame e, in pixels: delta_e = [ln(1 + zb_e) + v_e/c
- ln(1 + s_e)] / (d ln lambda / d pixel), per order, with zb the order's
barycentric z, v the fitted exposure velocity and s the wavelength scale.
For frame pairs (e, f) on **different days**, per order, weighted
covariances over pixels:

- C_det(e, f) = cov(u_e(x), u_f(x))
- C_star(e, f) = cov(u_e(x), u_f(x + Delta_ef)), with u_f linearly
  interpolated and Delta_ef = delta_f - delta_e.

Covariance, not correlation, so the interpolation's smoothing of the
noise does not bias C_star. Pairs are classed by |Delta_ef|:
**same** (<= 0.25 px) and **separated** (>= 1.0 px). Then:

- C_same = mean C_det over same pairs (= C_star there): the reproducible
  residual variance.
- **f_det = mean C_det(separated) / C_same**, **f_star = mean
  C_star(separated) / C_same**.

Uncertainty: a bootstrap over days (1,000 resamples, seed 0) recomputes
both fractions.

**Decision (fixed):**
1. Reproducible structure? C_same > 0 at one-sided bootstrap p < 0.01.
   If not: **neither** (noise-like).
2. **Detector** if f_det >= 0.5 and f_det - f_star >= 0.3 with the 95% CI
   of the difference above 0.
3. **Stellar** if f_star >= 0.5 and f_star - f_det >= 0.3 with the CI above
   0.
4. Otherwise (structure present, neither frame dominant): **mixed /
   unresolved**, with the fractions reported.

Expected signatures: a pixel-scale detector pattern gives f_det ~ 1 and
f_star ~ 0. A line-scale stellar pattern gives f_star ~ 1 and f_det =
its autocorrelation at the shift (~0.2-0.5).

## Secondary (reported whatever they show)

- **S0, does the pattern carry the excess?** Per segment, the block excess
  X (mean z^2 - 1, as neidtell) on these data, and Spearman rho(X,
  C_same per segment). Prediction: > 0, one-sided p < 0.05.
- **S1, S/N at fixed wavelength:** within each order, the rank of segment
  X against the rank of segment median S/N (the blaze changes S/N within
  an order at nearly fixed wavelength). Pooled Spearman of within-order
  ranks, permutation within orders (10,000, seed 0). Prediction: > 0,
  one-sided p < 0.05. Also per pixel: the mean of the squared normalised
  residual against (S/N)^2 within each order. Its slope gives a fractional
  term eps^2 per order. Reported per order: a common eps across orders
  points to a fractional pixel term, eps rising with wavelength to
  something else.
- **S2, time correlation:** the lag-1 autocorrelation (consecutive frames,
  ~30 min apart, same day) of each segment's block z residuals, pooled.
  Prediction under a drifting coherent pattern: > 0, one-sided bootstrap
  over days p < 0.05. Under noise: 0.

Every statistic above gets a ledger row.

## Amendments before unblinding (2026-12-03, committed before any frame statistic on the real residuals)

1. **Shift sign.** In specfast's convention the observed redshift is
   z_meas = (1 + v/c)/(1 + zb) - 1, so delta_e = [ln(1 + z_meas,e) -
   ln(1 + s_e)] / (d ln lambda / d pixel). The formula above had the sign
   of the zb term wrong. The code uses specfast.conventions.measured_redshift.
2. **2025-12-18 dropped (15 days).** In the first fit its block velocities
   scattered at 13-20 sigma (other days 1.5-3). Its header drift is 83
   m/s (other days 1-4), and its reference wavelengths are offset
   non-uniformly across orders. Its wavelengths are not the era master,
   which breaks this study's one-solution assumption. Refit without it.
   Only block-velocity scatter was looked at, never the pixel-residual
   frame statistics.
3. **Discriminator validation** (validate.py, injected into the first
   fit's frame layout, 63 segments, 85,838 same and 147,817 separated
   pairs):

   | injected (rms 1e-3) | f_det | f_star | pre-registered verdict |
   |---|---|---|---|
   | pixel-scale detector pattern | 0.995 | 0.000 | DETECTOR |
   | stellar-frame pattern, ~1.3 px Gaussian scale | 0.715 | 0.981 | **MIXED** (margin 0.27 < 0.3) |
   | photon noise only | (C_same p = 0.29) | | NEITHER |

   A line-scale stellar pattern stays ~0.7 correlated at the 1-2 px shifts
   the Sun allows, so the 0.3 margin cannot call STELLAR. The
   pre-registered verdict stays the primary. Alongside it the **validated
   rule** is reported: the same rule with a 0.15 margin, which calls both
   injections correctly. Under noise only, S0's statistic came out at
   rho = +0.27 (p = 0.02) against the real X, so S0 is reported against
   that null, not against 0.
4. Observation from the first fit, not a test: on normal days block z rms
   is 1.5-2.2 (X ~ 1.3-3.8), far above the 2021/2024 runs (X 0.26). Those
   spanned 2 months; these days span a year (solar annual BERV range ~1.4
   km/s), with one per-segment offset for the year.

## Results (2026-12-03; analyze.py -> frame_out.txt)

15 days, 112 frames, 63 segments; 85,825 same-shift pairs and 100,045
separated pairs (different days). Fits: two groups converged; the 141-123
group stopped at 6 sweeps (last changes < 0.03 m/s).

- **Primary: NEITHER (both the pre-registered and the validated rule).**
  C_same = -6.0e-8 (fractional^2), one-sided p(<= 0) = 0.88. f_det and
  f_star are undefined (C_same <= 0). Per order, C_same is between -3e-7
  and -3e-8 in 9 of 10 orders (m120 +3e-7).
- **Reading and sensitivity.** The slightly negative C_same is the template
  fit's own effect. The template is learned from these frames, so
  residuals of different frames anticorrelate by about -sigma^2/N ~ -1e-7
  (fractional sigma ~ 1/300, N = 112). So no reproducible pixel pattern
  exceeds variance ~1e-7 (rms ~3e-4) at a fixed stellar or detector
  position. The ~7e-4 fractional term suggested by neidinj/neidtell
  (variance ~5e-7) would have shown clearly if it were a static detector
  pattern; pixel-scale detector structure cannot be absorbed by the
  template when the shifts spread over ~2 px. **The excess is not a static
  flat-field / PRNU map**, and not stellar-frame template under-fit.
- **S0:** rho(X, C_same) = +0.32 (p 0.006). Not informative: noise-only
  injection gave +0.27 (p 0.02) against the same X (amendment 3).
- **S1 fails:** within-order rho(X, S/N) = +0.14, p = 0.15. At fixed
  wavelength the excess does not follow S/N. Pixel eps per order rises with
  wavelength, not common: 2.8e-4 (435 nm), ~0-3e-4 (454-499), 4.4e-4 (524),
  5.3-6.1e-4 (553-568), 8.1-8.3e-4 (601-620). The intercepts (zero-S/N
  normalised variance) are 1.06-1.10 (m120 1.34), consistent with the L1
  variance running ~4% low in sigma (neidinj). The neidtell S/N
  correlation was S/N standing in for wavelength.
- **S2:** lag-1 autocorrelation -0.131 [-0.181, -0.097]. The statistic
  demeans each (segment, day) of ~7.5 frames, which forces about -1/(n-1)
  = -0.15 by itself (a flaw in the pre-registered statistic). Against
  that, it is ~0 (+0.02): no time correlation within a day, which is
  against a drifting coherent pattern.

**Verdict:** the pixel-level excess is noise-like (no reproducible
detector or stellar pattern, no time correlation). It grows with wavelength
and does not follow S/N within an order. Per the decision tree the core
action is in the error model. The evidence asks for a per-order (wavelength-
dependent) noise inflation, not a single fractional term.

### Exploratory (not pre-registered; split_explore.txt)

Over a year the block excess is much larger (X = 1.06) than over the 2021
and 2024 two-month day sets (0.26). Split per order into within-day and
day-to-day parts:
- **Within-day excess** grows to the red: +0.02 at 435-475 nm, 0.10-0.25
  at 499-568 nm, 0.37 at 601-620 nm. This is the red-growing excess of the
  earlier studies, now shown to be noise-like.
- **Day-to-day per-segment offsets** carry most of the cross-year excess.
  They are concentrated in m129-m117 (475-525 nm): 4.9, 2.0, 1.8, 1.0
  sigma^2 against 0.1-0.35 elsewhere. They are uncorrelated with BERV (|r|
  <= 0.16, except -0.37 in m135). They are segment-specific, not
  order-level: order means stay within ~+-2 m/s while segments move +-5-10
  m/s with alternating signs, and in m129 by +-25-33 m/s on 2025-07-15 and
  08-24. These are the same orders as the 2023B/2024B step in the tau Cet
  study (FINDINGS 2026-11-25). Local, day-to-day distortions of NEID's
  wavelength solution in the 475-525 nm orders are the leading candidate
  (or day-specific data defects). Untested.

Per-order table for the specfast excess-variance model: per_order_table.csv
(eps = 0 where the fitted slope was negative; X in sigma^2 units; the
within-day and day-to-day columns are exploratory; m120's intercept 1.34 is
anomalous). Days: the 15 listed in fit.py; 2025-12-18 is flagged (excluded:
not the era wavelength master).
