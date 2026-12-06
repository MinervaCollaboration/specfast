# chromatic1 (NEID arm): per-exposure chromatic nuisance on a held-out NEID star

The pre-registration is core's PREREG.md, locked 2026-12-05 with sha256
5aae12f3eb1bf214bd477ed44aff6cdcb7eb48d8e845c7baed1f8d582467a33f. This
directory holds the NEID session's implementation.

## Step 0 (run before any held-out data; `step0.py`, `step0_out.txt`)

neidsun C2 pipeline, rerun exactly on 1,000 noise draws: noise r mean
-0.000, sd 0.245; observed r = -0.516; z = -2.11 (P = 0.012). |z| >= 2, so
the study proceeds. C2 is a ~2-sigma effect: its night-bootstrap CI was
overconfident.

## Star selection (RV-blind; `count_out.txt` in the run directory, reproduced here)

Rule as locked. Nights with >= 2 Sci exposures of >= 60 s, DRP v1.5.x,
before 2026-01-30, counted from archive metadata with every rv/ccf column
dropped at download:

| star | nights |
|---|---|
| **HD 185144 (winner)** | **265** |
| HD 127334 | 160 |
| HD 26965 | 110 |
| HD 10476 | 109 |
| HD 9407 | 101 |
| HD 4628 | 84 |
| HD 166620 | 26 |
| HD 86728 | 22 |

The most recent 150 qualifying frames span 34 nights, 2025-04-29 to
2025-12-05, all in the 20240902 era.

## Pre-data clarifications (committed in df87e76, 2026-12-05T07:18:39-05:00; accepted by core)

1. **Gauge.** The mean of k over exposures is degenerate with offsets
   linear in ln lambda, and through the per-exposure lambda_ref it leaks
   into v_e. It is fixed by sum_e k_e/sigma_k,e^2 = 0 per era.
   - Consequence: k captures only exposure-to-exposure chromatic
     variation around each era's static pattern.
   - With one era in the primary, that is variation around the whole
     sigma Dra set's pattern.
2. **Injection gate:** injected minus uninjected exposure velocities,
   through the same pipeline.
   - For a linear estimator with lambda_ref at the centroid, an
     achromatic injection is recovered exactly by construction.
   - The gate is therefore an implementation check, not evidence that k
     leaves real signal alone.
   - The real risk is a stellar signal that is itself chromatic
     (activity). The chromatic injection speaks to that, and stays
     report-only as locked.
   - The full-data sinusoid fit is reported with its noise stated.

## Runs (2026-12-05)

- Frames converted blaze-divided; tell_min below 0.99 on 1.3% of the grid.
- Star astrometry from the queue headers.
- Stage 1 at 6 workers was killed by the watchdog after 4 min: tree RSS
  24 GB, MemAvailable < 3 GB. That run is kept as `S1_killed_6w`.
- Rerun at 3 workers, a resource setting within the PREREG's <= 6:
  - S1: 1,155 s, peak 13.7 GB;
  - S2: split 9, warm-started, 947 s, converged in 2 sweeps, peak 13.5
    GB.

## Results (`score.py`, `score_out.txt`)

- 150 exposures on 34 nights, all in the 20240902 era; 19,423 good
  sub-blocks.
- **Injection gate passes** (exactly 1.0000 both ways). As stated before
  the data, this is an implementation check only.
  - Full-data sinusoid fit at 7.3 d: K = 0.891 both ways. The noise
    there is ~0.2 m/s.
  - Chromatic injection: k recovered with slope 1.000; v shift 0.0007
    m/s.
- **Primary: rms of nightly means 0.722 -> 0.722 m/s, difference +0.000
  [-0.000, +0.000]. Do not adopt.**
- Secondary, no verdicts:
  - ML excess 0.692 both ways;
  - within-night rms 0.361 both ways (formal 0.244);
  - r(k, airmass) +0.018, r(k, BERV) +0.050;
  - HA is not in the headers, so not computed;
  - r(nightly k, nightly RV) +0.228 (tau Ceti's C2 under the ln lambda
    abscissa was +0.548, same sign).

**The null is structural, and the design could not have shown a gain.**
- With lambda_ref at each exposure's inverse-variance centroid, the slope
  regressor has zero weighted mean within every exposure. So v_e is the
  same weighted mean with or without k, and k can only move v_e through
  the offsets (here by < 0.001 m/s).
- The zero-covariance property that Step 0(a) sought makes the per-
  exposure k orthogonal to the RV. It removes nothing.
- The post hoc gain in neidsun C2 came from regressing the nightly RV on
  k. That amounts to evaluating the velocity at a different, fitted pivot
  wavelength, which is a different model.
- A test of that model needs the pivot fixed from data independent of the
  scored star: a prior or a calibration, the option core first named.
  This was not noticed when the PREREG was locked; both reviews missed it.
