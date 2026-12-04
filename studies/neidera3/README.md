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
