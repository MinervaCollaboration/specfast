# maskfallback: can a binary-mask CCF stand in when the template cannot be learned?

Status: LOCKED 2026-12-18 at core approval. Nothing has been run. No
frames have been selected. Core approved the draft whose sha256 was
1f522eba6a5bd075aa51c2b279432b7cace22bf1ee832f34eee484f1d70b1946; only
this status paragraph changed at lock. The lock commit pins this file,
and its sha256 (recorded in the lock commit message) goes in the ledger's
config field. The NEID arm is written by the NEID session. The NRES arm
uses the same design; the NRES session fills in its own star list and
runs it.

## Question

Take a star whose barycentric spread is too small for the engine to learn
a template: the separability WARNING from `separability.tsv` fires. On
such a star, does a binary-mask CCF give lower night-to-night scatter than
the engine's own options on the same frames?

## Scope (fixed)

- **Non-iodine instruments only.** For MINERVA/KiwiSpec and HIRES the
  iodine region covers nearly all usable orders. Their precise wavelength
  scale comes from the iodine model inside the engine, so a proc-level CCF
  has no independent wavelength scale. **For them the fallback does not
  exist, and this study says nothing about them.**
- The fallback is only considered when the WARNING fires. On
  well-separated data the CCF is already known to be worse:
  - NEID tau Ceti night-to-night excess: specfast 0.56, NEID DRP CCF
    0.77 m/s.
  - Per-order CCF scatter is 2-3x the formal error.
  - FINDINGS 2026-11-25 and 2026-11-28 give the details.
  - This study does not revisit that.
- **Expected outcome, stated in advance:** the CCF does not win. A
  learned template that is degenerate only in its observatory-frame terms
  may still beat a solar-line mask on a K dwarf. The test is worth running
  because the alternative is guessing.

## Methods compared (all on the same proc frames and the same 18 NEID orders)

- **A: engine, infer mode on the window alone.** This is the
  configuration that raises the WARNING. Two-stage B2 config: era map,
  DRIFTREF, drift_order 0; S1 whole-order, then S2 split 9 warm-started
  from S1, segments 1.
- **B: engine, the WARNING's own remedy.** Modify mode with the IAG solar
  atlas prior, as `aux.py` builds it, and `star.prior_sigma` fixed by
  rule. Otherwise B2.
  - **The prior_sigma rule:** the same recipe as the 0.0185 in the sigma
    Dra transfer (FINDINGS, "Transfer").
  - **Calibration run, which is not a scored method:** tau Ceti, the 122
    neidera frames, B2 config, modify mode with the IAG prior (`aux.py`),
    default `star.prior_sigma`.
  - **The value:** the median over the 18 orders of the per-order rms of
    (flux - prior) over nodes with |flux - prior| > 1e-12.
    - Both are taken from the run's templates.npz, on the template's own
      ln lambda node grid.
    - This puts the value in prior_sigma's own units: the L2 term is
      1/prior_sigma^2 per node on (flux - prior).
    - No continuum or LSF step.
  - **Why not the infer template against IAG:** that difference mixes
    resolution and normalisation mismatch with the star-versus-atlas
    difference. It is also not in prior_sigma's units.
  - **Timing:** the calibration runs on the frozen engine commit, before
    any window run, and is computed by `calib.py`.
  - **Result** (`calib_out.txt`):
    - Run label `maskcal`, on engine 5fe2e7b, with the default prior_sigma
      of 0.05.
    - **prior_sigma = 0.0372**: the median of the per-order rms, which
      range over 0.0213-0.0555. 66% of nodes are covered.
    - No order is flagged degenerate.
- **C: the mask CCF.**
  - Core's module, landed on main through a PR. Its unit and regression
    tests, including the NEID-vs-DRP arm, must pass at the commit named
    here before lock: specfast main 47ea880bd1684951ee52a46e518b6998ca79aa98
    (the PR #57 merge). At that commit tests/test_maskccf.py passes (12
    tests) and the arm reproduces `regress_drp_18.txt` and
    `regress_drp_all.txt` byte for byte (rms about the mean 1.340 and
    0.856 m/s).
  - Mask from `data/neid_solar_line_atlas.csv`, with depth weights,
    Gaussian peak fit and per-order weights.
  - **Velocity and barycentric correction:** the module returns a
    topocentric velocity. Its own barycentric correction (`barycentric_z`)
    is applied at the flux-weighted mid-exposure, never at the DRP's SSBZ:
    - the shutter midpoint (SHUTOPEN/SHUTCLSD, UTC),
    - plus the flux-weighting offset SSBJD100 - BJD_TDB(shutter midpoint),
      computed with astropy's light travel time.
  - **Line set:** one `line_range_kms` per star, used for every frame:
    topocentric RV +- 35 km/s, covering the full BERV range. Otherwise the
    line set changes with BERV and the zero point jumps.
  - `exclude_nm` = () on NEID.
  - **Combining frames:** every series-level velocity (the fallback
    statistic and the DRP check) comes from `combine_series` over the
    frames being scored, i.e. each window separately:
    - `measure()` with no per-frame clip;
    - the order set fixed for the series (orders usable in >= 50% of
      frames);
    - per-order zero points;
    - one residual clip at 5 x max(sigma, the order's robust scatter);
    - formal errors.
- **R (reported, no verdict): engine infer on the union of a star's
  windows.** The wider spread lets the template separate. R shows what
  degradation costs A, and so whether the fallback question matters at
  all.

**Common frames.** A frame enters scoring only if all of A, B and C give
a finite velocity with a positive formal error. Frames failing any
method are dropped from all three and counted.

## Data (RV-blind)

### Star

- **Primary:** HD 26965. It is the next star by chromatic1's locked
  selection rule after HD 185144 and HD 127334 (110 qualifying nights;
  `studies/chromatic1/README.md`), and has not been used in any NEID study.
- **If HD 26965 is short:** if it yields fewer than 2 windows or fewer
  than 20 scored nights in total, add HD 10476, the next star by the same
  rule.

### Windows (from archive metadata only, with every rv/ccf column dropped)

1. **Qualifying nights:** chromatic1's rule. That is >= 2 Sci exposures of
   >= 60 s, DRP v1.5.x, before 2026-01-30.
2. **Nightly BERV:** the mean barycentric velocity of the night's
   exposures, computed with astropy from the queue-header coordinates and
   exposure mid-times.
3. **Grouping:** within each observing season, sort nights by nightly
   BERV. Greedily form windows [b, b + 5 km/s), starting at the lowest
   unassigned night.
   - A 5 km/s range gives separability <= ~0.3 at NEID's resolution
     (2.355 x 1.157 km/s), well below the 0.5 threshold.
4. **Keep a window if:** it has >= 8 nights, all in one DRIFTREF era.
   - Use all of the window's qualifying frames.
   - With more than 15 nights, keep the 15 most recent.
5. **Entry condition, checked from engine output before any velocities
   are read:** method A's `separability.tsv` must flag the window
   degenerate in >= 9 of the 18 orders. A window that does not warn is
   dropped and reported.

### Secondary (disclosed partly contaminated, no verdict)

- **Stars:** tau Ceti and HD 127334, windowed by the same rule.
- **Why contaminated:** their full-data specfast night-to-night scatter
  is known. The degraded-engine and CCF results are not.

## Statistic

- **Per method and window:**
  - Nightly means are inverse-variance weighted from the per-exposure
    velocities and formal errors.
  - Night = UTC - 19 h.
  - One free offset per window.
- **Pooled:**
  - s_X = rms over all scored nights of all primary windows, with
    per-window offsets removed.
  - D_A = s_C - s_A and D_B = s_C - s_B.
- **CIs:** paired night bootstrap, resampling nights within each window
  (stratified), 2000 draws, seed 0.
  - The per-window offsets are re-estimated inside each draw from that
    draw's nights, not held at their full-sample values.
  - The 95% bounds of D_A and D_B are percentile bounds of the draws.
- HD 26965's ~40 d activity signal is common to all methods on the same
  nights, so the paired design cancels it.

## Decision (one rule, fixed)

Pass **iff the 95% upper bounds of D_A and D_B are both < 0**, with
>= 20 scored nights.

**What a pass means.**
- NEID as a product is out of scope: its L2 CCFs exist.
- A pass qualifies the module's fallback role for non-iodine instruments.
- It is used on a given instrument only after that instrument's own arm
  passes. NRES runs the same design on its own stars.
- The CCF must beat both of the engine's options. Requiring both controls
  false adoption, and needs no multiplicity correction.
- Otherwise: do not adopt. The documented remedy stays B.
- Failing does not rule out the cross-check and regression roles.

**Reported without verdicts:**
- the calibration run's per-order range of rms(flux - prior), 0.021-0.056,
  and its 66% node coverage. prior_sigma = 0.0372 is the rule's value,
  recorded unadjusted. The run's default prior_sigma of 0.05 may shrink
  the template toward the prior, so the value may understate the true
  star-minus-atlas rms;
- per-window D_A and D_B;
- s_R, and s_A - s_R (the cost of degradation);
- the secondary stars;
- dropped frames per method;
- a CCF variant on all usable NEID orders;
- the CCF minus NEID DRP CCFRVMOD per exposure, a check of the module
  (also the NEID regression arm).

## Pre-specified checks, run before scoring

- **Injected shift:**
  - Inject K = 1 m/s, P = 7.3 d by resampling the flux, identically for
    every method: a shift in ln lambda by cubic spline on 10x-oversampled
    pixels.
  - Why not shift the stored wavelength array: A and B take their
    wavelengths from the era map plus DRIFTREF, so the engine would never
    see that shift.
  - Run the same resampler with zero shift as the null.
  - Tolerance on recovered K: 3x the null run's rms recovery error,
    measured, not assumed.
  - A method that fails is reported and excluded from the decision. If C
    fails: no adoption.
- **CCF against NEID DRP** (`regress_drp.py`):
  - The rms of (module - CCFRVMOD) about the mean difference must be
    <= 2 m/s. The masks differ, so the zero points differ by an arbitrary
    constant.
  - Run on tau Ceti's 122 frames, on the 18 orders and on all orders.
  - It catches gross module errors and is not a verdict on either. It
    must pass at the locked module commit.

## Compute (shared analysis machine)

- **Threads:** 1 per process (OMP, OPENBLAS, MKL, NUMEXPR).
- **Processes:** about 20 on the machine in total.
- **One engine run at a time across all sessions,** using the machine's
  shared engine-slot lock:
  - Acquire it with an atomic mkdir. The lock holds the owner, PID and
    start time, and is removed when the run finishes.
  - Wait on it, or on the run's PID with kill -0, always with a timeout.
- **Workers:** up to 6 per run. The engine is post-#22 and this is a new
  study.
- MemAvailable gate before each run.
- Windows are about 25-45 frames, so A, B and R are short runs.
- **Freezing:** both commits are named in the lock and stay fixed through
  scoring.
  - Engine: specfast main 5fe2e7bf6937b2a1af05a63d2f633c2ad2f05eb4 (the
    PR #56 merge), used for the calibration and every window run.
  - CCF module: specfast main 47ea880bd1684951ee52a46e518b6998ca79aa98
    (the PR #57 merge).
- Never wait by command-line pattern (no pgrep -f or ps | grep).

## Ledger

- One row per (method, window), plus the pooled D_A and D_B rows with
  baseline_run set.
- source = this file's basename. The PREREG sha256 goes in the config
  field.
