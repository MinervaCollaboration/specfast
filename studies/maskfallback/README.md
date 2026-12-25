# maskfallback, NEID arm

The pre-registration is `PREREG.md`, locked 2026-12-18 with sha256
3edd77b2a3323342ea5a7abdb783932baead5c7f08e060fcdd73fe6caf564b71. This
file records the NEID session's implementation. Everything under
"Implementation notes" was written and committed **before any engine run
on the selected frames and before any velocity was read**.

## Window selection (RV-blind; `select_windows.py`)

Archive L2 metadata as downloaded for chromatic1, with every rv/ccf column
dropped; the script asserts that none is present. Steps 1-3 of the locked
rule: `HD26965_select_out.txt`, `HD10476_select_out.txt`.

- **HD 26965:** 110 qualifying nights, 220 frames. Only one window has
  >= 8 nights: 2023B, BERV [+4.45, +9.45) km/s, 10 nights, 20 frames.
- **HD 26965 is short** (fewer than 2 windows), so HD 10476 is added, as
  locked. HD 10476: 109 nights, 224 frames. Three windows have >= 8
  nights:
  - 2021B [-30.07, -25.07) km/s: 8 nights, 16 frames;
  - 2022B [-29.43, -24.43) km/s: 9 nights, 18 frames;
  - 2023B [-10.89, -5.89) km/s: 8 nights, 16 frames.
- **Step 4 (one DRIFTREF era per window):** DRIFTREF is not in the archive
  metadata, so it is read from the primary headers of the downloaded L2
  files. Only DRIFTREF is read. Result (`era_test_out.txt`): all four
  windows are in one era, the 20201216_v002 master.
- No window exceeds 15 nights, so the cap does not bind.
- Step 5 (the entry condition) is read from each window's method-A
  `separability.tsv` before any velocity. Result (`entry_out.txt`): all
  four windows are degenerate in 18/18 orders (separability 0.24-0.32),
  so all four enter. 35 nights, 70 frames.

## Implementation notes (pre-run)

Where the PREREG leaves a detail open, it is fixed here.

1. **BERV for windowing.** astropy's `radial_velocity_correction`
   (barycentric) at WIYN (31.9583 N, 111.6003 W, 2091 m), for the
   queue-header qra/qdec, at date_obs + exptime/2, averaged over the
   night's qualifying exposures. This is only used to form windows, which
   are 5 km/s wide, so proper motion and timing at the second level do not
   matter.
2. **Engine inputs** follow chromatic1's `prep.py`:
   - proc files blaze-divided;
   - star astrometry from the queue headers;
   - LSF sigma 1.157 km/s;
   - IAG atlas as the template file;
   - telluric minimum over the NEID TELLURIC model of the star's
     candidate-window frames, one per star and shared by A, B and R.
3. **Configs:**
   - A is the calibration run's S1/S2 pair with `star.mode: infer`.
   - B is the same pair with `star.mode: modify` and
     `star.prior_sigma: 0.0372`.
   - R is A on the union of the star's windows.
   - Every run: 6 workers, at engine 5fe2e7b, one run at a time under the
     shared slot.
   - For HD 26965, R equals A (one window). It is reported as such.
4. **Per-exposure velocities:**
   - A, B and R: `exposures.fits` columns `v` and `v_err`, SCI channel, of
     stage S2. `v` uses the engine's own provisional barycentric
     correction (astropy, catalogue astrometry), never SSBZ. That keeps
     perspective acceleration, as C's `barycentric_z` does.
   - C: as locked, with `combine_series` per window, and `v_mps` / `sigma_mps`
     converted to barycentric with `specfast.conventions.barycentric_velocity`.
   - Common frames, nightly means, offsets, statistic, bootstrap and
     decision: exactly as locked.
5. **Injection** (one implementation for every method, `inject.py`):
   - Signal: v_inj(t) = K sin(2 pi (t - t0) / P), with K = 1 m/s,
     P = 7.3 d, t0 = BJD_TDB 2460000.0. t is header SSBJD100, the DRP's
     BJD_TDB of the flux-weighted midpoint.
   - Synthetic check: on a 400-line spectrum, the resampler matches an
     exact pixel-averaged shift to 2e-5 rms in flux, and to 0.03% of K by
     a linear shift estimator, at 1 and 10 m/s.
   - Applied in the observed frame, to every order of the SCI channel of
     the proc file.
   - Resampler:
     - per order, a cubic spline of flux against ln lambda through the
       good pixels;
     - evaluated on 10 sub-pixels per native pixel, at ln lambda - ln(1 +
       v_inj / c);
     - each pixel takes the mean of its 10 sub-pixels.
     - Variance and mask are unchanged.
   - Null: the same resampler with v_inj = 0. The sub-pixel averaging
     makes it a real resampling, not the identity.
   - Engine runs: injected and null for A and B on every scored window,
     each as a full S1/S2 pair. C is run on both, too.
   - **Recovery:**
     - Per method, pooled over windows: weighted least squares of
       d_e = v_inj,e - v_null,e on K sin(phase_e) plus one offset per
       window, with weights 1/v_err,e^2 from the null run.
     - Null error: e_e = v_null,e - v_real,e, the same fit, giving
       K_null. rms_null is the rms of e_e about its per-window means.
     - Pass iff |K_hat - 1 m/s| <= 3 x rms_null. This is the PREREG's
       literal rule and is loose: with N = 16-20 frames per window, K_hat's
       standard error is about rms_null x sqrt(2/N), so the rule allows
       about 9 sigma.
     - **Supplementary, reported, not a verdict:** sigma_K from the same
       WLS, scaled by its residual scatter: sqrt([(X^T W X)^-1]_KK x
       chi2_red), with no floor at chi2_red = 1. Also z = (K_hat - 1) /
       sigma_K per method, with |z| > 3 flagged in the report. (Added at
       core's review, before any run.)
     - The common-frames rule applies within each method's three runs.
   - A method that fails is reported and excluded from the decision, as
     locked. If C fails: no adoption.
6. **Statistic details:**
   - Per-window offsets are the unweighted means of that window's nightly
     means.
   - s = sqrt(mean r^2), with no dof correction. With 8-10 nights and one
     offset per window, s understates the per-night scatter by about
     sqrt((n - 1) / n).
   - That factor is the same for every method, so D and the comparison
     are unaffected. Do not read s as an absolute scatter.
   - Bootstrap: default_rng(0), nights resampled per window in sorted
     window-tag order.
7. **Night** = UTC - 19 h; **season** is the July-June year (as neidera
   `score_v2.season`).
8. **Known asymmetry, post hoc:**
   - C is timed at the flux-weighted mid-exposure; the engine at
     DATE-OBS + EXPTIME/2.
   - On tau Ceti the offset is +0.38 s median, up to 8.7 s. Earth
     rotation gives up to ~0.03 m/s per s.
   - It is reported with the measured offsets per window, plus a
     sensitivity re-score with A and B moved to the flux-weighted time.
   - Labelled post hoc, not used for the verdict.
   - Since then, specfast main 65852ca (PR #63) has made the flux-weighted
     mid-exposure the engine default. This study stays pinned at engine
     5fe2e7b, so its verdict uses geometric timing for A, B and R.

## Result (2026-12-24; `score_out.txt`)

- **DECISION: FAIL.**
  - s_A 1.556, s_B 1.614, s_C 1.336 m/s.
  - D_A -0.220, 95% [-0.379, +0.087]; D_B -0.278, 95% [-0.466, +0.073].
  - Both upper bounds must be < 0, so the fallback is not adopted.
- Injection: all three methods pass the verdict rule. The supplementary
  z flags all three, with sigma_K <= 0.0003 m/s.
- Details and reported items: FINDINGS 2026-12-24. Ledger rows maskfb_*.
