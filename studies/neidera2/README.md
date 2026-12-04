# NEID tau Ceti, round 2: era map with segment-scale continuum freedom (PR #20)

Pre-registration, written 2026-12-04 before any statistic below was
computed. Follows neidera (round 1, FINDINGS 2026-12-04). There, the era map
did not change the registered exposure-level statistic (+0.013 [-0.092,
+0.104] m/s). Post hoc, the engine's projected segment velocities carried
~0.4 m/s more night-to-night scatter than its order velocities (1.0 vs 0.58
m/s). Core's PR #20 (branch segcont) adds two remedies:
- (i) `model.blocks.split: N`: sub-order blocks, each with its own
  continuum.
- (ii) `outputs.segment_continuum: d`: per-segment continuum terms in the
  projection only.

Wholly masked segments now return NaN.

This is a new comparison, not a retune of round 1. Round 1's verdict
stands.

## Data and fixed settings

As neidera:
- the same 122 frames and 18 orders, SCI;
- products: blaze-divided `.proc.fits`;
- infer mode, gaussian LSF at R = 110,000;
- telluric mask 0.99, continuum degree 2, `fit_perturbation: false`.

Era definitions as round 1: run A uses DATE-OBS as the era key with
`min_frames: 1` (delivered L1); run B uses DRIFTREF with `drift_order: 0`.

## Choice of N (fixed before the diagnostic is computed)

N = 9 (1,024 px per sub-block, the prototype's segment scale). Diagnostic,
reported but not used to change N: on round 1's run A, take the nightly
mean of each segment's residual (segment v minus exposure v minus the
(order, segment, era) offset), and correlate the anomalies of segments
k and k+L within an order over (order, night), for L = 1..4.
- If the lag-1 correlation is < 0.1, the structure is finer than a
  segment. The core's synthetic test says neither remedy can then help,
  and that expectation is written down before scoring.
- Otherwise the structure is at or above segment scale and (i) is expected
  to help.

## Runs

The engine runs one at a time with at most 6 workers. Each launch checks
MemAvailable first, and a watchdog kills the run if MemAvailable drops
below 3 GB. Peak RSS of the worker tree is recorded.

- **Arm (i), main:** two stages. Stage 1 is round 1's runs A and B as they
  are. Stage 2: `model.blocks: {split: 9}`, star infer, `solver.warm_start:
  <round-1 run>/state.pkl`, `outputs.segments: 1`, other settings as
  stage 1. Gives runs **A2** (from runA) and **B2** (from runB).
- **Arm (ii), secondary:** round 1's configuration plus `outputs:
  {segments: 9, segment_continuum: 2}`, warm-started from the round-1
  state, with the same sweeps and tolerance. Gives runs **Ac** and **Bc**.

## Statistics

As neidera V2:
- exposure velocities from the finest velocities the run releases, with
  one offset per (order, piece, era) solved jointly: sub-block v and
  v_err for A2/B2; vseg and diag(vseg_cov) for Ac/Bc;
- night-to-night excess with per-season offsets removed;
- paired bootstrap over nights (2,000, seed 0);
- the 23 nights of the 20201216 and 20240902 eras.

- **Primary (arm i):** B2 - A2. "**Improves**" if the 95% CI is below 0,
  otherwise "no measurable change at exposure level".
- **Remedy check (arm i, no B):** A2's excess against round 1's run A
  (1.017, segment level) and run A's order level (0.583, post hoc). Read
  as "split removes the projection scatter" if A2 <= 0.70 m/s.
- **Secondary (arm ii):** Bc - Ac with the same rule, reported as a
  secondary verdict.
- Reported without verdicts:
  - the engine's own exposure velocities (exposures.fits) for every run;
  - all 25 nights;
  - the 20240902 era alone;
  - per-order night-to-night segment X;
  - within-night rms vs formal;
  - peak memory per run.

Every statistic gets a ledger row. Engine problems go to core.
No setting changes after the primary is computed.

## Diagnostic for N (computed after the rule above was committed)

`ndiag.py`, output `ndiag_out.txt`: correlation of nightly segment anomalies
between segments k and k+L of an order in round 1's run A: lag 1 +0.029,
lag 2 +0.010, lag 3 +0.016, lag 4 +0.002 (1,544-2,894 pairs). Lag 1 is
< 0.1, so **by the rule the structure is finer than a segment and neither
remedy is expected to help**. Caveat: each segment's nightly mean carries
photon noise of several m/s, so this correlation is diluted and the test
is weak. N stays 9 as fixed. The runs go ahead.
