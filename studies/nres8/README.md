# nres8: NRES through the Doppler engine, with the joint excess-variance error model (pre-registration DRAFT)

**Status: DRAFT, not locked.** It locks (commit hash recorded here and in the ledger) after (a) the
engine's per-frame observatory site is on main, and (b) the engine configuration below is final and
committed under `studies/nres8/`. The held-out test rows are not touched before then.

Protocol: the collaboration's NRES held-out protocol (locked 2026-12-05). Split: `split.csv`,
sha256 `4093eeba14da699d0c12aea154ae283c3166a7d3faa63adfde4c4f22e6653f76`; 14-day night blocks;
704 train / 343 test frames. TOI hosts are not used for tuning. Disclosure: a per-cell
residual/formal table of the old block velocities was computed on all 27 stars (train and test) on
2026-12-03, before the split existed. The covariates below (S/N, cell) were motivated in part by it.

## Question
Does re-weighting the engine's block velocities with ONE jointly fitted excess-variance model (spectral
type, hour angle, telescope/era cell, order, S/N) lower the held-out night-to-night scatter of the RV
standards, compared with the current NRES baseline (bluew2 W: fixed blue weight 0.25)?

## Data and chain (fixed before the test rows are seen)
- Frames: the standards (non-TOI names) of the full2 sample, flags as full2/toi1 (S/N < 10, missing
  wavelengths, wrong target dropped).
- Spectra: the cached BANZAI-NRES optimal extractions of the science fibre, written to `.proc.fits` by
  `specfast.converters.nres_proc.write_proc_arrays`. Lamp-flat blaze divided (floor 0.15). Wavelengths:
  the frozen full2 E1+E2 ("e12") solutions, as in W.
- Engine: specfast commit [to be fixed at lock], `instrument: nres` (with per-frame site keys). Orders
  m = 78-112 (the full2/toi1 RV orders). Wavelength `base: pipeline` with `fit_perturbation: false` (no
  gas cell: a block's velocity and wavelength zero point are degenerate). Gaussian LSF, sigma 2.3 km/s
  (ThAr line width, R ~ 55k), fixed. Telluric lines masked as full2. Star template: per star,
  `mode: infer` (cold start). Stars whose `separability.tsv` raises the barycentric-spread WARNING are
  run, reported, and LEFT OUT of the primary metric (decided before the test rows are seen, from
  separability alone).
- Exact config files: `studies/nres8/engine_*.yaml` [to be committed before lock].

## Variants
- **W (baseline):** the bluew2 W exposure RVs (fixed blue weight 0.25 in variance on m >= 96).
- **E0 (engine, no error model):** the engine's exposure velocities (inverse formal variance weights).
  Reported only, no verdict.
- **V (engine + error model):** `specfast-errmodel fit` on the TRAIN rows only (mask from `split.csv`
  via `train_mask_from_split`), then `apply`: exposure velocities re-combined with weights 1/var_b.
  - Model: var_b = a sigma_b^2 + s^2(z_b), log s^2 = c . x(z). `a` fitted.
  - Covariates, all in ONE model:
    - `order` (categorical);
    - `cell` = site|fibre|era (categorical; nests telescope, since each fibre is one telescope);
    - `teff_bin` (categorical: < 5300, 5300-5900, > 5900 K, literature Teff);
    - `ha` (hours at mid-exposure, from the per-frame site longitude and header RA; degree 2);
    - `snr` (log S/N, degree 1).
  - `fit_on: night`, as the error-model default for within-night scatter.
- No other variant, covariate set or setting is tried on the test rows. Choices made on train only (e.g.
  dropping a covariate whose REML fit fails to converge) are recorded as deviations before test is read.

## Primary metric (exactly one)
Held-out (test) night-to-night rms of the standards. Era-cell zero-points are refitted in sample, as
bluew2. Paired difference V - W. 7-day night-block bootstrap, 2000 draws, seed 0, 95% CI.
**Adopt V iff mean(V - W) <= -0.3 m/s AND the CI upper bound < 0.** No per-star verdicts.

## Reported, no verdict
- E0 - W and V - E0 on the same test rows.
- The fitted model's coefficients (per covariate), with their train-set uncertainties.
- Train-set calibration (`specfast-errmodel summary`): z-scores of block residuals by covariate.
- The same metric by Teff bin and S/N tertile (descriptive).
- separability.tsv per star.

## Deviations
(none yet)
