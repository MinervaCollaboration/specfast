# NEID tau Ceti: the within-night gap, the 487-524 nm step, and what the etalon sees

Pre-registration, written 2026-12-03 before any statistic below was
computed. Data: the 124 tau Ceti frames (25 nights, 2023B-2025B) of the
2026-11-25 run tau_inf (FINDINGS "NEID tau Ceti through specfast"), with
L2 files on disk (SCI and CAL fibres; the CAL fibre carries the etalon).
Follows neidframe (PR #15) and neidwave (PR #16).

**Correction recorded before computing:** the 11-25 entry says the master
wavelength file was unchanged across 2023B-2025B. The L2 headers
(DRIFTREF) show three masters: 20201216_v002 (2023B and 2024A frames),
20240902_v001 (2024B, most of 2025B) and 20260130_v001 (the last 2025B
nights, applied in reprocessing). The 2024-03-01 split falls in the gap
between 2024A (January) and 2024B (September), so it is equivalent to
splitting at the master change. Below, **era = master file** per frame.

## Part A: the within-night gap (0.51 vs formal 0.32 m/s)

On the existing tau_inf per-block velocities, and repeated on the Part B
refit:
- Split halves per exposure: S (alternate segments in each order) and O
  (alternate orders). Within-night residuals: each half's exposure
  velocity minus its nightly mean.
- **A1 (primary):** rho = sd((A - B)/2 within-night residuals) / formal of
  (A - B)/2, pooled over nights. Common signal = sqrt(cov(A, B)) of the
  within-night residuals.
- **Decision:** "**the gap is common to all orders (stellar or
  instrument-common)**" if rho <= 1.2 in both splits and the common part
  is >= 0.3 m/s. "**specfast incoherent noise**" if rho > 1.3 in either
  split. Otherwise intermediate. The expected tau Ceti p-mode and
  granulation amplitude for 60-110 s exposures is not computed here (it
  needs a literature-verified value); this part only separates common from
  incoherent.

## Part B: the 487-524 nm step, and a static-map refit

- **B1:** per segment s, step_s = mean block residual (block v - exposure
  v - one all-era segment offset; offsets solved jointly) in the
  20240902-master frames minus that in the 20201216-master frames.
  Delta_s = c x median over the segment's pixels of [ln lambda_new(x) - ln
  lambda_old(x)], minus its median over all segments (uniform part out).
  lambda_era is the per-pixel median of that era's frames' L1 wavelengths.
  Pearson r and OLS slope of step on Delta over the segments (bootstrap
  over segments, 2,000, seed 0). Decision as neidwave M1: "**the master
  change carries the step**" if r > 0.5 and the slope CI excludes 0 and
  includes 1; "**not the master**" if |r| < 0.2; otherwise partial. Sign:
  if the new master's wavelengths are spuriously longer by Delta, era-2
  velocities are higher by Delta. If the master change tracks a real
  instrument change, the step does not follow Delta.
- **B2 (refit):** tau_inf's settings (infer, 18 orders, L1 per-frame
  structure) with each frame's wavelengths replaced by its era's static
  map times a uniform per-frame scale u_e (median over all cached orders
  of ln(lambda_e / lambda_era)). Segment offsets per era. Run in three
  order parts as tau_inf.
  - **Primary B2:** night-to-night excess (taustats definition: rms of
    nightly means beyond the within-night expectation, per-season offsets
    removed), base (tau_inf_era) -> static. Paired bootstrap over nights.
    "**Improves**" if the paired difference's 95% CI is below 0;
    otherwise "no measurable change at exposure level".
  - Secondary: per-order night-to-night segment X (neidframe's split)
    before and after, green (m129-m117) and other orders. Prediction: a
    large drop in green, as on the Sun.

## Part C: the etalon in the CAL fibre

Orders: green m129, m123, m120, m117 and control m141, m135, m111, m108,
m102, m99.
- Lines: in a reference frame (the first frame of the first 20240902-era
  night), local maxima of CALFLUX at >= 5 px separation, with wavelengths
  from that frame's CALWAVE as a fixed comb. Per frame, `identify_lines`
  uses its own CALWAVE, then `fit_lines` (defaults).
- Per era: `fit_stable_model` with the CAL fibre as the only and reference
  fibre, default arguments, `drift="bilinear"` (**V1**). **V2** = V1 plus
  one local term per (frame, segment): the weighted mean of that segment's
  line residuals after V1, with its formal error. No other terms.
- Line density per segment (lines fitted in >= 90% of the era's frames),
  reported for all segments.
- **C1 (primary): is there real local distortion?** For green segments, Q
  = var(night means of the V2 local term) / mean(formal^2 of those night
  means), pooled. Bootstrap over nights. "**Real local distortion
  present**" if Q >= 2 with the CI lower bound > 1. "**None beyond
  noise**" if the CI includes 1.
- **C2:** r(etalon local night means, delta_NEID(night, s)), where
  delta_NEID is NEID's per-night local SCI wavelength change as in
  neidwave M. If NEID's daily local changes were tracking real changes
  the etalon also sees, r > 0.5; if spurious, ~0.
- **C3:** with the B2 residual segment-night offsets O_S, the variance
  ratio var(O_S - E) / var(O_S) over green (night, s), E = the V2 local
  term in velocity, slope 1. "**The etalon removes the remainder**" if <=
  0.5 with the CI upper bound < 1.

Every statistic gets a ledger row.

## Amendment before computing Part C (2026-12-03)

A look at the CAL fibre's raw signal (integrated S/N per order; no line
fits, no statistic of the tests) shows the etalon light varies with
epoch. 2023B and 2025B frames have clean lines (spacing 15-16 px, peaks
1,800-3,600 counts in m123-m129). In the 2024B frames the CAL fibre
carries almost no light from ~520 nm redward (integrated S/N <= 200, often
<= 0) and pure noise in m129 on 2024-09-05. The pre-registered reference
frame (first frame of the first 20240902-era night, a 2024B frame) would
therefore have no etalon lines in the green orders. **Changed:** the
reference frame per era is the era's frame with the highest integrated CAL
S/N summed over the green orders, and the line list is built per era. All
other Part C choices are unchanged. Eras or orders with too few lines
are reported as untestable by the existing coverage rule
(fit_stable_model's default min_frac = 0.5).

## Results (2026-12-03)

### Part A: the within-night gap is common to all orders

| fit | split | within-night rms (formal) | rho | common signal |
|---|---|---|---|---|
| tau_inf (L1 wavelengths) | S / O | 0.509 (0.319) | 0.91 / 0.97 | 0.417 / 0.405 m/s |
| B2 static maps (122 frames) | S / O | 0.507 (0.318) | 0.97 / 0.93 | 0.403 / 0.412 m/s |

**Verdict: common to all orders** (rho <= 1.2 in both splits, common part
>= 0.3 m/s), in both fits. specfast is at its formal error within a night.
The 0.51 vs 0.32 m/s gap is a ~0.40 m/s signal shared by every order:
stellar (p-modes and granulation at 60-110 s) or instrument-common. This
test cannot tell those apart, and the static map leaves it unchanged.

### Part B1: the 487-524 nm step is the master change

109 segments: sd(step) 6.74 m/s, sd(Delta) 8.02 m/s, **r = +0.908 [0.852,
0.940], slope +0.76 [0.68, 0.85]**. Formal call **partial** (the slope CI
excludes 1), as on the Sun (0.81). The between-season step follows the
local difference between NEID's 20201216 and 20240902 masters. Per-era
segment offsets absorb it in RVs, as tau_inf_era did.

### Part B2: static per-master maps improve tau Ceti's night-to-night excess

The refit's frame cut kept 122 of tau_inf's 124 frames (dropped
2023-11-27T04:23 and 2024-11-11T04:53), so the baseline is restricted to
the same 122 for the paired test (score.py prints it).

| fit (122 frames, 25 nights) | night-to-night excess |
|---|---|
| L1 wavelengths, offsets split at 2024-03-01 (pre-registered base) | 0.561 m/s |
| L1 wavelengths, offsets per master | 0.575 m/s |
| **static per-master maps, offsets per master** | **0.466 m/s** |

Paired: static - base = **-0.096 m/s [-0.172, -0.006]** (pre-registered
base) and -0.109 [-0.184, -0.015] against the per-master baseline.
**Verdict: improves.** Per order, night-to-night segment X (sigma^2),
L1 -> static: m132 1.57 -> 0.13, m129 0.65 -> 0.06, m126 2.63 -> 0.08, m123
3.11 -> 0.10, m120 3.80 -> 0.51, m117 1.39 -> 0.22; elsewhere modest drops
(e.g. m111 0.28 -> 0.12). Within-night X is unchanged. On tau Ceti the
affected range is 462-525 nm (m132-m117).

### Part C: the etalon cannot see distortions this small on tau Ceti

- Testable era: 20201216 only (58 frames, 14 nights; 1,376 lines kept, rms
  0.041 px). 20240902: untestable (the 2024B CAL fibre is nearly dark in
  these orders, so too few lines for the dispersion fit). 20260130: 8
  frames.
- Line density in green (median lines per frame and segment, 20201216
  era): m129 1-19; m117 0-10; m120 and m123 25-68 in the middle segments,
  1-7 at the order ends. Sparse exactly in m129 and m117.
- **C1:** local term night means in green: sd 14.7 m/s vs formal 11.8,
  **Q = 1.55 [1.08, 2.11] -> intermediate**. Control: Q = 0.74 [0.40,
  1.17].
- **C2:** r(etalon local, delta_NEID) = +0.015 [-0.010, +0.029]. Not
  informative: in this era NEID's local changes have sd 1.45 m/s, against
  the etalon's 15 m/s noise per (night, segment).
- **C3:** var(O_S - E) / var(O_S) = 49 [32, 77] -> **not removed**. The
  etalon local term (~15 m/s noise) is far noisier than the 2.1 m/s it
  should explain.
- Reading: with tau Ceti's 60-110 s exposures the simultaneous etalon is
  ~5x too faint per (night, segment) to measure local distortions of a few
  m/s, and in 2024B it is almost absent. The question "is any real local
  distortion left?" remains open. It needs bright calibration exposures
  (daily etalon/LFC frames) or long science exposures.
