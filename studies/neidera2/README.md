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

## Results (2026-12-04)

The four runs ran one at a time, 6 workers each, all with rc 0:
- A2: 2,788 s; B2: 2,798 s; Ac: 530 s; Bc: 401 s.
- MemAvailable was 25 GB at each launch and the watchdog never fired.
- **Peak memory was not measured.** The RSS logger sampled only
  `timeout` and its direct child. The engine's workers are grandchildren,
  so the logged 0.4-0.5 GB is not a peak.

Run notes:
- Split runs: 15,860 sub-blocks, 99.5% converged per sweep, 10 sweeps.
- Per-block fit states did not carry over to the sub-blocks ("searched,
  cold fit"), but the template did: there was no cold-start stacking, and
  the sweep-1 chi2 was below round 1's final.

Scoring: `score_r2.py` (committed before scoring, ed38798), output
`r2_out.txt`.

| statistic (23 nights unless noted) | A | B | B - A [95% CI] |
|---|---|---|---|
| **Primary, arm (i): sub-block velocities, A2/B2** | 0.527 | 0.501 | **-0.026 [-0.133, +0.067]** |
| arm (i), 25 nights | 0.623 | 0.608 | -0.015 [-0.127, +0.091] |
| arm (i), 20240902 era only (11) | 0.625 | 0.561 | -0.063 [-0.311, +0.110] |
| Secondary, arm (ii): vseg, Ac/Bc | 0.000 | 0.000 | +0.000 [-83.6, +90.9] |
| engine exposures.fits, A2 / B2 | 0.539 | 0.515 | (no verdict) |
| engine exposures.fits, Ac / Bc | 0.586 | 0.554 | (no verdict) |

- **Primary verdict: no measurable change at exposure level.** The era map
  still does not measurably help.
- **Remedy check: A2 = 0.527 <= 0.70, so split removes the projection
  scatter.** Round 1's segment-level excess was 1.017 m/s and its order
  level 0.583. The diagnostic for N predicted no help; the remedy check
  says otherwise. That diagnostic was weak (photon-diluted), as written
  above.
- Within-night rms: 0.466 m/s (A2) vs 0.587 in round 1 (formal 0.315 vs
  0.356).
- Per-order night-to-night X, A2 -> B2: the green orders drop from
  0.65-8.5 to 0.07-0.14, except m120 (3.84 -> 1.53). Full table in
  `r2_out.txt`.
- **Secondary (arm ii): uninterpretable, no verdict.** Order m117's
  projected segment velocities (`segment_continuum: 2`) are off from the
  block velocity by up to 1.8e6 m/s, with sigma ~3 m/s; the block
  velocity itself is sane. Within-night rms was ~600 m/s.
  - 453 of 15,860 good segments are off by more than 200 m/s; most are in
    m117 segments 1-7, a few in m96 segment 8 and m102 segment 0.
  - Round 1 (no segment continuum) has nothing like this.
  - Reported to core as an engine defect.

### Post hoc (after the above; no verdicts)

`posthoc_r2.py`, output `posthoc_r2_out.txt`: m117 dropped.
- Arm (i): A2 0.511 -> B2 0.501, -0.010 [-0.124, +0.093].
- Arm (ii): Ac 0.996 -> Bc 1.027, +0.031 [-0.085, +0.140].

Without m117, the projection continuum leaves the segment-level excess
where round 1 had it (~1.0 m/s). Sub-order blocks bring it down to the
order level or below (~0.5).
