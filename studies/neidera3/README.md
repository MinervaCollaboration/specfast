# NEID tau Ceti, round 3: segment projection after the core conditioning fix

Pre-registration, written 2026-12-04 before any run below was started.
It follows neidera2 (round 2, FINDINGS 2026-12-04):
- Round 2's arm (ii) (`segment_continuum: 2`) was uninterpretable because
  of a core defect: `project_block` inverted ill-conditioned normal
  equations, and in order m117 this gave segment velocities up to 1.8e6
  m/s with sigma ~3 m/s.
- Core fixed it on segcont at ac13b1a (PR #20) with a column-scaled SVD
  solve and a Legendre per-segment basis over unmasked pixels.
  Unidentifiable segments, and those over `outputs.segment_max_vif` (1e4,
  the default, kept), get NaN plus a `vseg_flag` (0 ok, 1 too few pixels,
  2 degenerate, -1 no projection).
- The same flaw existed in milder form on the default path (round 1's
  max |vseg - v|/sd was 27).

This round re-runs both projections on the fixed code. It is a new
comparison. Round 2's primary (sub-block velocities, which do not use the
projection) and its verdicts stand.

## Data and fixed settings

As neidera and neidera2:
- 122 frames, 18 orders, SCI, blaze-divided `.proc.fits`;
- infer mode, gaussian LSF at R = 110,000;
- telluric mask 0.99, continuum degree 2, `fit_perturbation: false`;
- 10 sweeps, tol 0.05 m/s;
- eras: run A uses DATE-OBS with `min_frames: 1` (delivered L1); run B
  uses DRIFTREF with `drift_order: 0`.

Code: branch neidera2 with segcont ac13b1a merged.

## Runs

Whole-order blocks, warm-started from round 1's `runA`/`runB` state.pkl.
The engine runs one at a time with 6 workers. Each launch checks
MemAvailable (>= 18 GB), and a watchdog kills the run below 3 GB. Peak RSS
is summed over the whole process tree, grandchildren included.

- **Ad3 / Bd3:** `outputs: {segments: 9}` (default projection, no segment
  continuum): round 1's configuration on the fixed code.
- **Ac3 / Bc3:** `outputs: {segments: 9, segment_continuum: 2}`: round 2's
  arm (ii) on the fixed code.

## Missing-data rule (fixed now)

A segment is missing if any of the following holds:
- `vseg_flag != 0`;
- vseg or its variance is not finite;
- its sigma <= 0.01 m/s (round 1's rule);
- its block did not converge.

## Statistics

As neidera V2 and neidera2:
- exposure velocities from vseg and diag(vseg_cov), with one offset per
  (order, segment, era);
- night-to-night excess with per-season offsets removed;
- paired bootstrap over nights (2,000, seed 0);
- the 23 nights of the 20201216 and 20240902 eras.

- **Primary:** Bc3 - Ac3 (the era map under the segment-continuum
  projection). "**Improves**" if the 95% CI is below 0, otherwise "no
  measurable change at exposure level".
- **Secondary:** Bd3 - Ad3, same rule.
- **Remedy checks** (threshold 0.70 m/s, as round 2):
  - Ac3 excess <= 0.70 reads "the segment-continuum projection removes
    the projection scatter".
  - Ad3 excess <= 0.70 reads "the fixed default projection removes it".
  - Both are compared against round 1's run A (1.017 segment level, 0.583
    order level) and round 2's A2 (0.527).
- **Engine check** (reported, no verdict): fraction of segments by
  vseg_flag per order, and the 50/99/max of |vseg - v|/sd over good
  segments.
- Reported without verdicts:
  - all 25 nights;
  - the 20240902 era alone;
  - the engine's exposures.fits;
  - per-order night-to-night X;
  - within-night rms vs formal;
  - peak memory per run.

Every statistic gets a ledger row. Engine problems go to core. No setting
changes after the primary is computed.

## Results (2026-12-04)

The four runs ran one at a time, 6 workers each, all with rc 0, in 6-7
minutes each. MemAvailable was 25 GB at each launch.
- **Peak tree RSS: 20.4-22.4 GB**, summed over the whole process tree.
  This overcounts pages the forked workers share, so the true peak is
  lower, but these runs use most of the analysis machine's 30 GB.
- Scoring: `score_r3.py` (committed before the runs, 497984b), output
  `r3_out.txt`.

**Engine check:**
- The m117 defect is gone. Over good segments, |vseg - v|/sd is
  0.87 / 5.2 / 27.0 (50 / 99 / max percentiles) in Ac3, against 4.4e5
  in round 2's Ac.
- vseg_flag: 80.2% 0, 19.8% 1 (too few pixels: the edge segments the
  blaze floor masks), no 2 and no -1. The fractions are identical in all
  four runs.
- The default path still reaches |dv|/sd 27: Ad3,
  neidL2_20251125T045653, m123 segment 7, dv -146.9 m/s, sd 5.44, flag 0.
- `segment_continuum: 2` was applied (provenance), but it barely changes
  the segment velocities. |vseg(Ac3) - vseg(Ad3)| is 0.15 m/s median and
  25 m/s at the 99th percentile, and the sd ratio is 1.001.

| statistic (23 nights unless noted) | A | B | B - A [95% CI] |
|---|---|---|---|
| **Primary: segment-continuum vseg, Ac3/Bc3** | 0.958 | 0.967 | **+0.009 [-0.101, +0.102]** |
| Ac3/Bc3, 25 nights | 0.974 | 0.995 | +0.021 [-0.090, +0.131] |
| Ac3/Bc3, 20240902 era only (11) | 0.863 | 0.873 | +0.010 [-0.284, +0.237] |
| Secondary: default vseg, Ad3/Bd3 | 1.020 | 1.031 | +0.011 [-0.095, +0.103] |
| Ad3/Bd3, 25 nights | 1.041 | 1.065 | +0.024 [-0.083, +0.131] |
| Ad3/Bd3, 20240902 era only (11) | 0.913 | 0.928 | +0.016 [-0.272, +0.249] |
| engine exposures.fits (all four runs) | 0.586 | 0.554 | (no verdict) |

Verdicts:
- **Primary: no measurable change at exposure level.**
- **Secondary: no measurable change at exposure level.**
- **Remedy checks: neither projection removes the projection scatter.**
  Ac3 is 0.958 and Ad3 1.020, both above 0.70 and close to round 1's
  1.017.
  - The fixed default projection reproduces round 1: the conditioning
    flaw was not the source of the ~0.4 m/s.
  - Sub-order blocks remain the only remedy found (round 2's A2: 0.527).
- Within-night rms: 0.58 m/s (formal 0.36) for the projections, against
  0.466 for round 2's sub-blocks.
- Per-order night-to-night X: same pattern as rounds 1-2. The era map
  lowers the green orders except m120 (5.47 -> 2.88).
