# NEID tau Ceti through specfast-doppler with the static era map (PR #19)

Pre-registration, written 2026-12-04 before any statistic below was
computed. It validates the core option `model.wavelength.base: era_map`
(specfast PR #19, branch staticwave) against the neidtau2 prototype
(PR #17, FINDINGS 2026-12-03 "NEID tau Ceti: ... static maps cut the
night-to-night excess"). It is NEID's first run through the doppler engine
(`specfast-doppler`); the prototype ran the template module directly.

## Data

The 122 tau Ceti frames of neidtau2 B2 (25 nights, 2023B-2025B; frame list
`frames.txt`), NEID DRP L2 files (L1 extensions unchanged). Echelle orders
m = 150, 147, 144, 141, 138, 135, 132, 129, 126, 123, 120, 117, 114, 111,
108, 102, 99, 96 (L1 index 173 - m), the 18 orders of tau_inf and B2. SCI
channel only. Eras (DRIFTREF): 20201216_v002 (58 frames), 20240902_v001,
20260130_v001 (8 frames).

## Product conversion (`specfast.converters.neid_proc`)

The engine reads only `.proc.fits`. Each L2 file is written in that layout
from `read_neid`: flux / inverse variance / wavelength / mask, shape (SCI,
SKY, CAL) x 122 orders x 9216 px, flux in electrons with `X2GAIN = 1`, the
NEID primary header copied (DATE-OBS, EXPTIME, DRIFTREF, ...), plus
`AIRMASS1` = AIRMASS. Check before any fit: `read_proc` of the written file
returns `read_neid`'s flux, variance and wavelengths to float32 precision.

## Engine configuration (fixed now)

- star: tau Ceti from the frames' queue header (QRA, QDEC, QEPOCH 2015.5,
  QPMRA/QPMDEC in arcsec/yr, QPLX, QRV); provisional barycentric only.
- `model.star.mode: infer`, one template per order over all frames.
- LSF: `gaussian`, sigma 1.157 km/s (R = 110,000) for every order, fixed
  (as the prototype).
- No iodine (`iodine.learned_correction: false`, no atlas).
- Tellurics: `mask` with threshold 0.99, the atlas being the per-wavelength
  minimum over the 122 frames of NEID's own telluric model (L2 TELLURIC),
  as the prototype's `--tell mask`.
- `wavelength.fit_perturbation: false`; CTI, detector map, BERV pattern
  off; `outputs.segments: 9` (~1024 px); solver defaults (10 sweeps, tol
  0.05 m/s), 6 processes.
- `continuum_degree`: chosen on a pilot of run A on the first 6 frames
  (2 nights) at degrees 2, 4, 6, 8: the smallest degree whose median
  reduced chi2 is within 2% of the next degree's. Only chi2 is looked at
  in the pilot.

Two runs differ only in the era definition:

- **Run A (delivered):** `era_map.keyword: DATE-OBS`, `min_frames: 1`.
  Every frame is its own era, so its map is its own delivered L1
  wavelengths and its drift is 0: the engine's equivalent of tau_inf's
  "L1 wavelengths fixed". Check: drift 0 and wiggle 0 for every frame.
- **Run B (era map):** `era_map.keyword: DRIFTREF`, `drift_order: 0`,
  `min_frames: 3`, `source: science`.

## V1 (primary, implementation): does the engine build the prototype's maps?

From run B's `wavelength_era_map.npz` against neidtau2's `eras.npz`
(lambda_era = per-pixel median of the era's L1 wavelengths, u_e = median
over 24 cached orders of ln(lambda_e / lambda_era)):

- Map: per (era, order, segment of 1024 px) c x median of ln(M_engine /
  lambda_era), minus its median over all of that era's (order, segment).
  **rms <= 0.3 m/s in every era.**
- Drift: engine drift (m/s) minus c x u_e per frame, each minus its era
  median. **rms <= 1.0 m/s** (the prototype's u used 24 orders, the
  engine's drift uses the run's 18).
- Verdict "**implemented as prototyped**" if both hold; otherwise the
  differences go to specfast core before V2 is read.

## V2 (primary, velocities): does the engine reproduce the improvement?

Exposure velocities from the engine's segment velocities (`vseg`, `vseg_cov`
diagonal) with one offset per (order, segment, master era), solved jointly
(neidtau2 score.py `exposure_v`). Night-to-night excess as neidtau2 B2:
rms of nightly means beyond the within-night expectation, per-season
offsets removed. Paired bootstrap over nights (2,000, seed 0).

- **"Reproduces"** if the B - A difference's 95% CI is below 0.
  Otherwise "no measurable change at exposure level".
- Reported against the prototype: B - A vs the prototype's -0.109 m/s
  [-0.184, -0.015] (static vs per-master L1 baseline).

Secondary (reported, no verdict): per-order night-to-night segment X, A ->
B (prototype: green m132-m117 fall from 0.65-3.8 to 0.06-0.51); within-night
rms vs formal; r and rms of the nightly means of engine B vs the
prototype's static fit and of engine A vs tau_inf_era.

Every statistic gets a ledger row. Engine problems go to specfast core with
evidence. No engine setting changes after V2 is computed.

## Amendment 1 (2026-12-04, before any velocity statistic)

The first pilot run (continuum degree 2) failed the engine's fit gates in
every block. Cause: NEID's L1 flux keeps the blaze (a factor ~50 along an
order), and the engine fits one block per whole 9216-px order with a
low-order continuum (fit frac_rms 5-60). The prototype divided by the DRP
blaze (SCIBLAZE) and used only pixels with blaze >= 15% of the order
maximum. **Changed:** the converter does the same (`write_neid_proc(...,
blaze=True)`: flux / blaze, variance / blaze^2, pixels below 15% of the
order's blaze peak masked). Nothing else changes; the continuum-degree
pilot is rerun on the new products. Only fit-quality numbers (frac_rms,
chi2) were seen.

## Amendment 2 (2026-12-04, before any velocity statistic): the 20260130 era

V1 showed the 20260130 era has only 2 nights (2025-12-23, 2026-01-07), so
its "static map" is one night's solution. Fixed now, before V2 is computed:
- Both runs still fit all 122 frames, unchanged.
- **Primary V2** is computed over the **23 nights of the 20201216 and
  20240902 eras** (the 2 nights of the 20260130 era are left out of the
  night-to-night excess; exposure velocities and offsets are solved on all
  frames first). Decision rule unchanged.
- Reported separately, no verdict: the same statistic over all 25 nights
  (the original definition, comparable to the prototype's -0.109), and the
  two 20260130 nights' nightly means A vs B.
- Also reported, no verdict: the primary statistic restricted to the 11
  nights of the 20240902 era, the only era where V1 found per-night local
  solutions.

## Results so far (2026-12-04)

### V1: the engine builds the era maps correctly; the prototype's maps used a different frame set

`v1.py` (output `v1_out.txt`), `v1_frames.py` (`v1_frames.txt`).

| era (DRIFTREF) | frames | map vs prototype rms (max) | drift vs prototype rms, r | pre-registered call |
|---|---|---|---|---|
| 20201216_v002 | 57 | 0.15 (0.93) m/s | 0.000 m/s, +1.000 | pass |
| 20240902_v001 | 57 | 3.16 (13.6) m/s | 0.000 m/s, +1.000 | fail |
| 20260130_v001 | 8 | 12.8 (96) m/s | 0.000 m/s, +1.000 | fail |

**Formal verdict: differences** (two eras fail the 0.3 m/s map criterion).
They come from the prototype, not the engine:
- In every era, the engine's map equals a direct per-pixel median of the
  run's own frames (drift removed) to 0.000 m/s.
- The prototype's eras.npz was built from all 132 cached frames, including
  the 10 that the RV-blind frame cut later dropped: 62 vs 57 frames in
  20240902, and 10 vs 8 in 20260130. In those two eras the median is
  sensitive to which nights are in it, because whole nights differ (below).
  In 20260130 the median switches between the 2025-12-23 solution and the
  2026-01-07 one.
- The per-frame uniform drifts are identical (rms 0.000 m/s, r = 1.000).
  Each NEID frame's delivered map is its night's solution times a uniform
  scale, so the median over 18 or 24 orders gives the same number.

What the maps show (per night, delivered minus era map, uniform part out):
- **20201216 era:** every night's solution equals the era map to 0.2-0.6
  m/s per segment. In this era the DRP applied the master times the drift,
  so an era map changes nothing here.
- **20240902 era:** each night has its own local solution. It is identical
  for all frames of a night and differs from the era map by a median
  |segment| of 0.3-2.1 m/s, with tails to hundreds of m/s. The worst
  segments are at the low-blaze order ends, which the blaze floor masks in
  the fits.
- **20260130 era:** two nights only. The map is the 2025-12-23 solution,
  and 2026-01-07 differs from it by a median |segment| of 1.9 m/s.
So the era map can only change velocities in the 20240902 and 20260130
eras.

### Continuum-degree pilot (after core cdd7963: infer starts cold)

Run A settings, first 6 frames, 3 sweeps, all 108 blocks converged:

| degree | median chi2r | median frac_rms |
|---|---|---|
| 2 | 0.9527 | 0.0062 |
| 4 | 0.9523 | 0.0062 |
| 6 | 0.9518 | 0.0062 |
| 8 | 0.9513 | 0.0062 |

Rule: smallest degree within 2% of the next -> **continuum_degree 2**.

Scoring (`score_v2.py`) was written and committed before runs A and B
finished. It was smoke-tested only on two pilot outputs (6 frames, run A
settings at degree 2 vs 4). Scoring detail fixed then: segments the
engine returns with zero variance count as no data. These are wholly
masked segments, which the engine reports with vseg equal to the block
velocity and a covariance of 0; this was reported to core.

V2 waited on a core fix (now in, cdd7963): in infer mode the engine fit
velocities against a flat template in its first sweep, every block
returned sigma 0 and failed the fit gates. The study stayed in infer mode.

### V2: no measurable change at exposure level (registered statistic)

Runs A and B: 122 frames, 18 orders, 2,196 blocks, all converged in 3
sweeps. A first attempt ran A and B in parallel and run A was OOM-killed
(12 workers x ~2.4 GB on a 30 GB machine); A was rerun alone, unchanged.
`score_v2.py`, output `v2_out.txt`.

| nights | excess A (delivered) | excess B (era map) | B - A [95% CI] |
|---|---|---|---|
| **23 (primary: 20201216 + 20240902 eras)** | 1.017 | 1.030 | **+0.013 [-0.092, +0.104]** |
| 25 (prototype definition; prototype -0.109 [-0.184, -0.015]) | 1.037 | 1.062 | +0.025 [-0.080, +0.132] |
| 11 (20240902 era only) | 0.904 | 0.923 | +0.019 [-0.266, +0.253] |

**Verdict: no measurable change at exposure level.** The engine does not
reproduce the prototype's improvement on this statistic. Within-night rms
0.587 m/s in both runs (formal 0.356). 20260130-era nights (A -> B):
2025-12-22 +1.61 -> +1.79, 2026-01-06 -0.13 -> -0.27 m/s.

Per-order night-to-night segment X (sigma^2) does reproduce the
prototype's pattern: green m132 1.31 -> 0.11, m129 0.58 -> 0.11, m126 2.91
-> 0.08, m123 7.40 -> 0.19, m120 5.47 -> 2.89, m117 1.03 -> 0.16; other
orders change little (e.g. m111 0.23 -> 0.07, m102 0.73 -> 0.69). Within-night X
is unchanged. The era map removes the segment-scale night-to-night
structure in green, as on the prototype; m120 keeps the largest remainder
(prototype: 0.51).

But the registered statistic is dominated by a term the prototype does not
have. The night-to-night excess from the engine's segment velocities is
~1.0 m/s, against 0.575 for the prototype's L1 baseline. Nightly means of
engine A vs tau_inf correlate at r 0.24 (rms difference 1.1 m/s).

### Post hoc (after the registered result; no verdicts)

`posthoc_v2.py`, output `posthoc_v2_out.txt`.
- The same paired test on the engine's block (whole-order) velocities, one
  offset per (order, era): excess **0.583 -> 0.548, B - A -0.035 [-0.131,
  +0.049]**. On the engine's own exposure velocities (exposures.fits): 0.584
  -> 0.553. Within-night rms 0.472 (formal 0.315).
- So at block level the engine's L1 baseline matches the prototype's
  (0.575), and the era map moves it about a third as far as the prototype's
  (0.466). The ~1.0 m/s comes from combining the projected segment
  velocities (`vseg`). Their within-block correlations are modest (median
  +0.11) and do not explain it. Segment velocities projected out of a
  whole-order fit carry night-to-night scatter that the block velocity does
  not. Reported to core. Candidate: a quadratic continuum over 9216 px
  leaves segment-scale shape that varies night to night and is absorbed
  segment by segment. The prototype fitted a separate continuum per
  1024-px segment.
- Engine vs prototype exposure velocities (per-season offsets only): their
  difference has 0.10 m/s rms within a night, 0.51 m/s night to night.
  The engine's provisional barycentric correction differs from NEID's
  (SSBZ, m129) by 2.83 +- 0.28 m/s, too little to explain it.
