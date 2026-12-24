# specfast: findings log

Dated conclusions from the experiments run on the test bed (the original
pipeline code). Each entry: what was tested, the result, what it means for the
design, and where the code and data live. DESIGN.md holds the current
architecture; this file holds the evidence behind it. Newest last.

Paths below are relative to the project's private local workspace
(`minerva-rv/`): test-bed repo (branches named below, local
only); results `work/results/`.

## 2026-11-20 Reproduction and review of the test bed

- Reproduced 51 Peg: K = 54.0 +/- 1.9 m/s (DSST), against the test bed's 52.6 +/- 3.6.
- Review: `minerva-rv/review/review.md`. Verdict: (c),
  inspiration only. JDE: keep the code as the test bed; specfast is the
  replacement.
- Per-exposure errors are formal weighted-mean errors (1/sqrt(sum w)),
  not order-to-order spread.
- The self-calibration subtracts per-(telescope, order) offsets of
  ~250 m/s rms. The 51 Peg K depends on the estimator: median 54.0,
  leave-one-out 60.8, two-way 55.0, none 59.1.
- Splitting each order into 4 velocity chunks improves the Wilson-window
  rms from 2.27 to 2.10 m/s. There is static structure between segments
  of one order. Design: per-segment velocities.

## 2026-11-20 B-star LSF (branch bstar-lsf)

- The B-star sigma map scatters 0.009 km/s (MAD), against 0.019 for
  daytime sky. 51 Peg K moves by at most 0.3 m/s.
- sigma varies along an order: ~9% broader in pixels toward the red.
- Design: B stars are the LSF calibration, and daytime sky is the last
  resort.

## 2026-11-20 Header and wavelength recovery (branches offsets-2018, standards)

- HD 122064 2018 zero-fits: a TARGRA -> TARGRAT header change (151 files).
  Fixing it recovers 25 RVs.
- Frames from Dec 2016 to Jan 2017 were reduced with a stale wavelength
  solution, off by ~70 px. `preshift.py` recovers 21 frames.
- Design: a header normalization layer; every failure is logged.

## 2026-11-20 Joint offset and error model (branch offsets-2018)

- Model: v = RV_e + O[group, era] + noise, sigma^2 = beta^2 sigma_i^2 + s^2,
  fitted by REML with the offsets marginalized.
- Errors are calibrated in the Wilson window (rms 2.44 m/s).
- 51 Peg K = 54.0-55.4 +/- 2.0-2.2 m/s, with an exposure random effect
  s_exp ~ 3 m/s.
- The |vsun| quality gate does not matter.

## 2026-11-20 Era breaks and global zero-points (branch standards)

- Era starts from the vacuum and thermometer logs: listed in DESIGN.md.
  Work in `minerva-rv/work/eras/`.
- Multi-star zero-points (y_s = gamma_s + Z[era]):
  - The realignment step is +9.4 +/- 1.0 m/s (delta chi^2 88).
  - 2019-09-18: +2.3 +/- 0.9 m/s, marginal.
  - The 2017 outage needs no zero-point of its own.
  - The 2016 step cannot be split between the September leak and the
    November opening.
- RMS before -> after the zero-points:

  | Star | Before | After |
  |---|---|---|
  | HD 122064 | 9.3 | 8.5 |
  | tau Cet | 4.9 | 4.6 |
  | sigma Dra | 11.4 | 9.7 |
  | HD 62613 | 10.9 | 10.0 |
  | HD 26965 | 6.4 | 6.0 |
  | 61 Cyg A | 6.8 | 6.7 |
  | iota Per | 6.4 | 6.6 |

- Open: iota Per shows no 2016 jump.

## 2026-11-20 Why not Keck precision (diagnosis)

- Within a night the scatter is close to the formal errors, so S/N does
  not dominate the long-term rms. My first number (tau Cet 1.5 vs 2.1 m/s)
  used a different definition. The free-LSF run measures 2.89 m/s rms
  about each night's weighted mean, on nights with >= 2 exposures; its
  median error is 2.11.
- Night to night there is 4-13 m/s of scatter, already full at a 1-day lag.
- Nightly RVs from different telescopes correlate at only 0.04-0.12.
  Telescopes 1 and 2 (~13 m/s) are worse than 0 and 3 (5-8 m/s).
- The error does not correlate with the barycentric velocity or with
  |dBERV/dt|.
- Flux-weighted midpoint: FLUXMID equals the geometric midpoint in
  90-100% of frames before 2022. It is unused by the code, but not the
  dominant term.
- First suspect: the frozen LSF cannot track per-telescope, per-night
  illumination changes. The free-LSF test (below) largely rules this out.

## 2026-11-20 KiwiSpec optical model

- 7 constants per era fit iodine-anchored wavelength solutions to
  0.04-0.05 px. Details in DESIGN.md.
- The model and its write-up are collaboration-private and stay out of
  this repo.

## 2026-11-20 Wavelength ladder and stitching search (branch wavemodel)

- Data: 209 matched HD 122064 exposures from 2016-2020, plus 51 Peg.

  | Model | 2016-20 RMS (m/s) | sqrt(chi2_r) |
  |---|---|---|
  | Free quadratic | 10.1 | 1.68 |
  | Optical model + per-order offset and slope | 9.7 | 1.60 |
  | Free quartic | 9.4 | 1.51 |
  | Rigid optical model (x0 per fibre only) | 12.8 | 3.05 |

  The rigid model underestimates its errors by ~30%.
- The per-trace table is stable to ~0.015 px only, so keep per-order
  freedom.
- The optical model as the starting guess rescues 23 exposures from Dec
  2016 to Mar 2017.
- The ~250 m/s per-(telescope, order) offsets do not change with the
  wavelength model, so they are template or line-list zero points.
  **Corrected 2026-11-22:** they are mostly the I2_0.1 atlas's
  air-dispersion error; see "Iodine atlas and learned observer-frame
  correction".
- No detector stitching: any step at a 512-px boundary is below ~0.02 px.
- There is a smooth optical along-order distortion of +/-0.1 px
  (~70-100 m/s), period ~800 px.
  - It is identical across orders and fibres within an era.
  - It follows the spectrum, not the detector, across the remount.
  - Design: a per-era calibration term D(x).
- Results: `work/results/wavemodel/`. Plot:
  `work/plots/wavemodel/stitch_overlay_W3.png`.
- Next: fix D(x) in the fit and re-run the quadratic and quartic, and the
  per-segment structure.

## 2026-11-21 Free-LSF ladder (branch freelsf)

Tested on tau Cet (331 exposures), sigma Dra (395) and HD 122064. Levels:

- L0: frozen B-star sigma (production; reproduced bit-identical).
- L1: free sigma per (exposure, tel, order).
- L2: L1 plus Gauss-Hermite h3.
- L3: sum of Gaussians.
- S0-S3: shared variants.
  - S0: a fixed sigma and h3 per (tel, order, era).
  - S1: one sigma scale per (exposure, tel).
  - S2: S1 plus an h3 offset per (exposure, tel), on top of the fixed h3.
  - S3: the nightly h3 change only.

Results:

- No variant changes the nightly rms by more than about 3% on tau Cet
  (L0 4.62 m/s) or sigma Dra (11.17). L2 and L3 are worse.
- HD 122064: S3 improves the nightly rms 9.2 -> 8.1, but the within-night
  rms rises.
- sigma varies night to night by 1-3% per telescope, most on tel 1. It
  barely moves the velocity (10-25 m/s per unit scale, under 1 m/s in
  practice).
- h3 correlates with the per-telescope residual (pooled r +0.23 to +0.51;
  strongest on tels 1 and 2), and the sign is right. Correcting for it
  trims telescope-specific scatter by 5-15% but adds 5-8% within-night
  noise.
- Nightly means from different telescopes stay uncorrelated (r 0-0.2) at
  every level. So the nightly scatter is independent errors per
  telescope, averaged together. Look at the per-fibre light path and
  illumination, not a common LSF.
- Headers have no guiding-error, FWHM or seeing keywords. h3 correlates
  weakly with throughput (r +0.2 to +0.3) and with fibre position on the
  guider (YFIBER, up to +0.31).
- Lead: a fixed per-(tel, order) h3 pattern shrinks the era zero-point
  steps (two-star fit 10.9 / 13.5 -> 4.7 / 3.4 m/s). The steps are partly
  degenerate with a fixed LSF asymmetry; verify with the 7-star fit.
- Bug: `joint_offsets.joint_fit` references errors to the mean of all
  exposures, including ones dropped later, which inflates rv_err
  (tau Cet L1 median 2.56 -> 3.57). Fixed in `freelsf_eval`; still
  present in `standards_eval.level1`.

Decision: keep the frozen symmetric sigma. If an LSF term is ever added,
use a shared h3 per (exposure, tel), regularized (nightly average, or a
model in throughput and fibre position).

Results: `work/results/freelsf/`; plots in `work/plots/freelsf/`.

## 2026-11-21 Fibre cross-talk / extraction (branch xtalk)

- Slit order per spectral order is T1, T2, T3, T4: tels 1 and 2 (the worst)
  are the middle fibres, 15.5 px from each neighbour. The edge fibres sit
  next to the adjacent order's T4/T1 trace. That inter-order gap shrinks
  from ~44 px at one detector edge to ~10 px (~8 sigma) at the other
  (y < 400); below y ~ 400 it is the smallest separation on the chip
  (JDE pointed this out). Even there, the leakage after a local
  background is <= 3e-4.
- The cross-dispersion profile is Gaussian with sigma 1.3 px, so the
  neighbours are ~12 sigma apart. Leakage into a neighbour's aperture is
  a smooth scattered-light pedestal (0.5-1.4% in a box), not a profile wing.
- Effective leakage in the delivered 1D spectra: 1e-5 to 7e-5 (pipeline
  v1.0.0, a simultaneous profile fit); <= 1e-3 in v0.x.
- Simulated sensitivity: same-order contamination ~0.03 m/s per 1%,
  because the ghost carries the iodine too. Cross-order ~0.5 m/s per 1%,
  and only on the edge fibres. Predicted error <= 0.15 m/s, against an
  observed 4-13 m/s.
- On real data, the neighbour-flux coefficient is consistent with zero
  for every star and telescope. Some own-throughput coefficients are
  significant: tau Cet tel 1 +10.4 +/- 2.8 m/s per dex; sigma Dra tel 0
  +10.6 +/- 3.0 and tel 1 +4.4 +/- 1.3. This points to the fibre's own
  illumination.
- Conclusion: cross-talk is ruled out. Extraction needs no rework for
  this; specfast's extraction requirements go in DESIGN.md.
- Legacy pipeline: v0.x fits each trace alone and zeroes windows below
  20 counts; v1.0.0 fits all 116 profiles per column jointly, plus a
  polynomial background. Raw 2D frames are in the observatory archive.
- Results: `work/xtalk/`. Raw frames: `data/raw2d/`.

## 2026-11-21 Guiding and flux-weighted midpoints (branch fluxmid)

Data found in the observatory archive:
- FAU guide images, 2015-2026. 2,324 of
  the 2,451 (exposure, telescope) pairs are usable.
- Guide-loop logs (minerva-control): star and fibre
  position per guide frame.
- Exposure-meter logs: 1 Hz, summed over
  all four fibres, 2016-2020 only.
- FLUXMID: minerva-control writes UNKNOWN. The old IDL values are
  unreliable (r = 0.04 against the FAU). The code uses DATE-OBS +
  EXPTIME/2.

Midpoint error:
- dt (flux-weighted minus geometric): robust sigma 2-5 s, rms ~40 s,
  dominated by rare lost-star cases. The per-telescope part is 24 s rms,
  uncorrelated between telescopes.
- Predicted barycentric error 0.2-0.7 m/s rms (2-2.5 with a coupling
  model), uncorrelated with the residuals. Midpoint corrections leave the
  per-telescope rms unchanged.
- Rejected as the cause.

The one real timing effect:
- In 2016-2020, 30-50% of (exposure, telescope) pairs have a guide gap of
  ~215 s (median) right after shutter open, and the star is 1.7" (median)
  off the fibre by the next frame.
- Suspected cause: `takeSpectrum` -> `getHdr` stalling the guide loop
  (control.py ~L1873); not proven.
- Correcting the epoch improves tau Cet nightly 4.63 -> 4.0-4.3 m/s (beats
  shuffled nulls); no effect on sigma Dra or HD 122064.
- To do: the robofast guider must keep imaging while headers are collected.

The per-telescope scatter is episodic:
- 2-13% of exposures beyond 4 MAD drive it; the core per-telescope sigma
  is only 2-3.3 m/s.
- T2, May-Jul 2019: the guider held the star 7-11" off the fibre.
- T2 on tau Cet, Oct-Nov 2018: about 1" off per the stamps, though the
  log says 0.3". Residuals -6 to -11 m/s, throughput -0.6 dex.
- In typical exposures T1 and T2 are not worse guided (median offset
  0.40", against 0.46-0.48" for T3 and T4).

Throughput dependence:
- Own relative throughput still predicts the residual: tau Cet T2
  +6.3 +/- 0.6 m/s per dex; T1 +3.6. Guiding offset and jitter do not
  explain it.
- For T2 the residual depends equally on relative and absolute flux, a
  count-level (S/N) bias on that trace. Candidate: charge-transfer
  inefficiency or nonlinearity (untested).

Time conventions: DATE-OBS is shutter-open UTC (2.3-2.4 s after the
control log). There is no constant clock offset (+17 +/- 29 s). The
barycentric and template-shift signs are correct.

Paths: `data/fau_stamps/`, `data/fau_logs/`, `data/expmeter/`,
`work/fluxmid/`, `work/results/fluxmid/`, `work/plots/fluxmid/`.

## 2026-11-21 Pre-2018 extractions were never redone

- In our copies and in the archived pipeline products, 2016 to
  mid-2018 is still v0.1-v0.6: per-trace +/-5 px window fits that zero
  low-flux windows. Five versions in two years.
- v1.0.0 (joint fit of all traces in a column, plus background) was
  only ever run forward from mid-2018.
- Raw 2D frames for every night are in the archive. A re-extraction
  test is proposed.

## 2026-11-21 Literature: MAROON-X (what it says about our suspects)

No published RV error budget table: checked Seifahrt+2018 (arXiv:1805.09276),
+2020 commissioning (2106.02157) and +2022 two-year review (2210.06563).

- Blending: the design requires >= 10 px between slices and orders.
  No measured cross-talk is published. Ji+2025 (arXiv:2505.19994) simulate
  it with an ESPRESSO-like PSF and box extraction (worst case): science-to-
  science contamination of 0.1% gives per-trace offsets up to a few m/s,
  reduced by averaging traces; below 0.01% it is negligible.
- Line-profile changes are their main long-term limit. After a 2021
  outage the profile width and shape changed, and these "have different
  impact on the calibration source and on stellar data and lead to
  unrecoverable RV offsets". An iodine cell avoids that mismatch only if
  the forward model captures the profile shape.
- Guiding: active tip-tilt at 1-10 s, requirement < 0.05 arcsec. The
  fibre and target positions are logged at the guide rate.
- Barycentric: they use an exposure meter, and plan a chromatic one for
  extinction-driven midpoint differences between arms.
- S/N changes between exposures: "no significant impact".
- Their precision: ~30 cm/s within a ~2-week run. Long-term run offsets
  are uncertain by 0.5-1.5 m/s (etalon chromatic drift). The instrument
  drifts 1.8-7 m/s per mK and ~10 m/s per night, removed by the
  simultaneous etalon.

## Open threads

- **Theoretical iodine atlas: shelved (JDE 2026-11-24).** Idea: replace or
  check the NIST FTS scan with a synthetic atlas from theoretical I2 B-X
  line positions (MHz-level) and strengths, forward-modelled through the
  LSF (observed iodine features at R ~ 80k are blends of many transitions
  with hyperfine structure, so centroids can't be mapped to line positions
  directly). Why shelved: the NIST scan's wavelength scale only shifts the
  zero point; its noise (0.3%/sample, ~0.18 m/s) and per-feature depth
  errors (1%, ~0.25 m/s) are far below the 1.75 m/s common excess. The one
  open atlas question is an ~8% static line-shape disagreement between the
  NIST scan and I2_0.1 at R = 80k. Revisit if the B-star local-window
  wavelength residuals show structure that follows iodine features rather
  than the detector or the optics. Public sources: no machine-readable B-X
  line list for 500-630 nm was found; options are a PGOPHER synthetic
  atlas from published constants, the Knoeckel, Bodermann & Tiemann (2004,
  EPJ D) line-position model (< 30 MHz, 2 sigma; distributed as IodineSpec,
  likely commercial), or the Ross & Salami (2005) Doppler-limited FTS atlas
  (14500-20000 cm-1, available from the authors on request).

- **B-star coverage caveat (2026-11-24).** Every B-star result so far
  (frozen LSF sigma per (telescope, order), the iodine and lsfgrad
  branches, the lsfillum static map) used 107 frames from 2017-03 to
  2018-02: a partial copy, not a data limit. The archive's pipeline
  products hold ~1,870 B-star frames over 2016-2026 in the same
  extraction as the star frames (2016: 831; 2019: 314; 2023-26 thin: 44,
  27, 25, 5). Per-era LSF maps are now built from 1,136 of them (lsfillum,
  2026-11-25); other conclusions that rest on one B-star year should be
  rechecked.

- Per-telescope nightly scatter (tels 1 and 2 worst): fibre illumination,
  guiding, modal noise, scrambling. Check FAU guide logs and fibre position.
- LSF asymmetry vs era steps: 7-star Z with a fixed h3 pattern.
- Fix the joint_fit error reference in standards_eval.
- The 96.5% K-recovery scale loss in injection tests (iodine branch).
- Continuum model: smooth 10-20 A residual structure the quadratic misses.
- The residual 41-59 m/s per-order offset pattern (DSST wavelength tilt?).
- T2 count-level slope (not the extraction, not detector nonlinearity):
  concentrated in Jul-Dec 2018, before the 2018-12-22 T2 throughput jump.
  Look at what changed in 2018-07 and 2018-12 (fibre, guiding, alignment).
  JDE (2026-11-22): December 2018 was a site trip. The mirrors were
  cleaned, and the main job was repairing T3, which had sheared its hard
  stop and wrapped its cables. On 2018-12-22: T2 throughput jumps, T2 LSF
  width +2.9% (gradient unchanged; corrected 2026-11-22 from "T1", a 0-based
  index slip), spectrograph temperatures flat
  (+/-0.01 C), iodine cell, CCD and pressure unchanged. So it is a
  telescope/fibre-side break. The cleaning included re-collimation, and
  the SBIG guide cameras were replaced with ZWOs on the same trip, so the
  guiding changed too (camera, pixel scale, cadence; header XFIBER/YFIBER
  are in different pixel units before and after). T3's fibre runs with its cables, so T3 data
  before the repair may carry fibre-stress (FRD / modal) effects.
- Flux-weighted midpoint: look for exposure-meter logs.
- iota Per's missing 2016 jump.
- Recalibrate the optical model from B-star frames.
- Inferred-template mode; Korg prototype; specfast skeleton.

## 2026-11-21: The two iodine atlases differ by air dispersion

Both atlases ship with the legacy pipeline (`minerva_dopcode/templates/`):

- `MINERVA_I2_0.1_nm.npy`:
  - 500-620 nm, resampled to a uniform grid in wavelength;
  - used by the legacy dopcode and by the test bed, where it is assumed
    to be in vacuum.
- `MINERVA_NIST_scan_201808.npy`:
  - 469-704 nm, still on its native FTS grid, uniform in wavenumber to
    1.7e-10, so its wavelength is exact vacuum 1e7/sigma;
  - Wilson's pipeline switched to it in 2018-09 ("SXW NIST new scan
    201809" in `wilsonpipeline/four_chunk_gauss_mw.py`).

Method: continuum-normalize both, broaden to R = 80k, then cross-correlate
in 2 nm chunks (58 chunks).

Results:

- **The shift is a smooth ramp.** NIST minus I2_0.1 runs from +632 m/s at
  501 nm down to +16 m/s at 614 nm (median 283 m/s).
- **The ramp is air dispersion.** It matches (n_air(lambda) - n_air(614 nm))
  * c from the standard-air formula: 647, 537, 433, 336, 243, 158, 76, 0 m/s
  predicted against 632, 537, 430, 341, 263, 174, 91, 16 m/s measured.
- **Which file is wrong:** I2_0.1 was most likely converted between air and
  vacuum with a constant (non-dispersive) index, so its wavelength scale is
  off by about +/- 300 m/s, a smooth function of wavelength.
- **Why the RV fit doesn't see it:**
  - across one order the error changes by only ~20-30 m/s;
  - the per-order wavelength offset and slope absorb it, which is probably
    why "neither atlas seemed better" in RVs.
- **It still touches two things:**
  - the per-(telescope, order) velocity offsets;
  - any model that shares a wavelength solution across orders (the optical
    model).
- **Line depths:** the optical-depth ratio NIST/I2_0.1 is 1.05 (p10-p90
  1.04-1.075). Since the fitted iodine strength absorbs this, the two are
  consistent with a cell-temperature or column difference.
- **Shape residual:** after shift and scale, 0.6% rms at R = 80k, against a
  line-depth rms of 7.7%. This is an ~8% shape disagreement and is
  unexplained (FTS resolution or line shape, noise, or temperature). A
  data-driven iodine correction would arbitrate it.

Next: use the NIST scan as the wavelength reference. Test both atlases
chunk by chunk on B-star iodine frames (lower chi2 per chunk), and in the
learned observer-frame residual test.

## 2026-11-21: Re-extracting pre-mid-2018 with v1.0.0 (branch reextract)

v1.0.0 runs in a local Python 2.7 environment and reproduces the archived
v1.0.0 products (7 frames from 2018-10/11: flux ratio 0.9999-1.0000,
per-pixel scatter 0.02-0.04 sigma, identical wavelength HDU). Changes:
paths and I/O, plus a mathematically identical diagonal shortcut in
`chi_fit` (2.3x faster, <= 8e-8 sigma). Fallbacks, all flagged in headers:
a 2016 trace file from v1.0.0's own `trace_fitter` (T4 rebuilt from T2/T3
spacing), the no-slit-flat path for 2016 (saturated slit flats), and the
nearest night's bias for 52 nights. v1.0.0 uses the n20161123 wavelength
solution for everything (no ThAr frames exist).

Coverage: 553 of 555 star frames (tau Cet, HD 122064, 51 Peg) and all 187
daytime frames. 2 crash (a trace runs off the chip). 21 faint HD 122064
exposures (mostly Feb-Apr 2018, T3 only) fall below the RV code's 150-count
floor because v1.0.0 removes ~140 counts of blue background; 8 exposures
are recovered. The stale wavelength problem is gone: Dec 2016-Feb 2017
offsets are +0.6 px with no preshift, against -69.7 px (44 of 46 patched).

L0 RVs, same exposures (rms / nightly / within-night, m/s):

| Set | Original | v1.0.0 |
|---|---|---|
| tau Cet, pre-2018 span (80) | 5.66 / 6.08 / 3.14 | 7.92 / 6.89 / 9.23 |
| tau Cet, all years (331) | 4.60 / 4.63 / 2.89 | 5.33 / 4.93 / 4.85 |
| HD 122064 (187) | 5.86 / 5.62 / 5.25 | 5.93 / 6.00 / 4.09 |
| Wilson+19 window (22) | 8.95 / 9.12 / 6.31 | 8.05 / 7.49 / 7.36 |
| 51 Peg K (16) | 54.3 +/- 2.0 | 53.1 +/- 2.2 |

- Bright-star RVs change by only ~1.2 m/s per exposure. The tau Cet
  within-night loss comes from a few faint 2017 exposures moving 10-30 m/s.
- Per telescope, T2 improves (HD 122064 nightly 9.0 -> 3.2) while T1 and T3
  get worse; the combined RMS doesn't improve.
- Era steps barely move: 2016-11-22 is 9.6 +/- 1.3 -> 8.5 +/- 1.5;
  2017-10-02 is -1.3 -> -2.5 (+/- ~1.5).
- Fitted LSF widths shift by -0.009 km/s, below the 0.02 threshold for
  rebuilding the B-star LSF map.
- **Count-level bias is not the extraction:** the tau Cet T2 slope with
  log counts (+6.6 +/- 0.6 m/s per dex) exists only in post-2018-07 data,
  which was always v1.0.0. Pre-2018 data shows ~0 slope with either
  extraction (HD 122064: all telescopes within +/- 2). Caveat: tau Cet has
  only 15-17 pre-2018 T2 exposures.
- **Daytime sky:** the extraction changes the answer (per-order velocity
  fingerprint changes by 17.8 m/s rms per telescope and order; day means
  shift -3 to -22 m/s; New Year day-to-day rms 27.0 -> 20.8 m/s), but
  v1.0.0 extracts these frames badly: its Gaussian profile gives reduced
  chi2 ~ 37 at daytime signal levels and cosmic-ray rejection flags
  profile pixels in 20-80% of columns. (The "27% low flux" was wrong:
  the original daytime extraction is itself 1.22-1.26x the raw box sum;
  see the extract2 entry.) Any redo should use
  a better extractor, not v1.0.0 (one-off in the test bed; out of scope for
  specfast).

Verdict: don't reprocess the archive with v1.0.0. It fixes the stale
wavelength (already handled by the preshift) but loses faint frames and
doesn't improve bright ones. A full redo would be ~10,000 frames, ~430
CPU-h and ~190 GB from the archive. Keep these products as an alternative
for the two stars; wait for specfast's extraction (see DESIGN "Extraction").

Originals verified unchanged (sha256 of 1,423 local files; size, mtime and
inode of 741 archive files). Products and README:
`minerva-rv/data/reextract_v1/`; RV results:
`work/results/reextract/`; test-bed branch `reextract` (f35bb48, 8595a84).

## 2026-11-22: Iodine atlas and learned observer-frame correction (branch iodine)

Baseline: L0 (frozen B-star sigma, telluric mask 0.98, two-star
zero-points); the I2_0.1 run reproduces the telluric M98 run exactly.

**Atlas choice (nightly rms / within-night / excess, m/s):**

| | tau Cet | sigma Dra |
|---|---|---|
| I2_0.1 | 4.61 / 2.88 / 2.61 | 11.18 / 5.40 / 9.71 |
| NIST 2018-08 | 4.88 / 3.04 / 3.00 | 11.15 / 5.22 / 9.64 |
| I2_0.1, dispersion-corrected | 4.73 / 2.91 / 2.84 | 11.14 / 5.31 / 9.42 |

- **RVs: a wash.** Swapping atlases moves nightly RVs by 0.8-1.8 m/s rms,
  uncorrelated; tau Cet's 4.61 -> 4.88 is just that added noise.
- **Fit quality favours NIST.** Star chunk chi2_r is ~2% lower. On B-star
  frames (1,821 traces) total chi2 is 3.5% lower and 64% of traces
  improve. The gain is all redward of ~5650 A (13-20% near 5700 and above
  6000 A); a few blue bands are 2-6% worse.
- **Depth:** the NIST/I2_0.1 depth ratio rises from 1.03 to 1.18 toward the
  red, so it is not one column factor. The fitted strength absorbs it
  (0.96-0.97). The B-star sigma is 1% larger with NIST.
- **The per-(telescope, order) offsets are the I2_0.1 dispersion error.**
  They fall from ~210 to 42-60 m/s rms with either NIST or the
  ramp-corrected I2_0.1, and the change per order follows the air ramp
  (+620 m/s in order 1 to ~0 in order 23). The per-telescope part is only
  ~3 m/s. What remains is a 41-59 m/s order pattern, correlated between
  stars (r 0.64; possibly the DSST templates' own wavelength tilt,
  untested), plus 13-25 m/s per (telescope, order). Measured NIST - I2_0.1
  = 0.95 x Ciddor ramp + 23 m/s (10 m/s rms). Era zero-points unchanged.

**Learned static observer-frame correction (Wobble-style, all 7 standards,
each star's rest-frame part removed):**

- **The structure is real:** 0.7-3.7% rms per order. It reproduces between
  disjoint star sets (r 0.97-1.00) and between telescopes (0.90-0.98).
  Across the 2016-11 remount it stays coherent in observed wavelength
  (r 0.87-0.97) but not in pixels (0.2-0.8), so it lives in the wavelength
  frame.
- **Composition:** about half is smooth 10-20 A wiggles (~1.0% rms),
  continuum or blaze shape the quadratic continuum can't follow. About
  half is at line scale (~0.8%), largely common to both atlases, so model
  error (likely LSF shape) rather than atlas choice; NIST leaves less of
  it in the red.
- **Regression:** a water term is significant only in water-rich orders
  and tracks the telluric branch's water column (r 0.98); dry airmass is
  not significant.
- **Hold-out** (learned on 5 stars, applied to tau Cet and sigma Dra):
  per-trace chi2_r halves (tau Cet 4.84 -> 2.41) and formal errors shrink
  25-30%, but nightly RVs barely move. tau Cet goes 4.88 -> 4.71 (excess
  3.00 -> 1.92) and sigma Dra 11.15 -> 10.85; the paired variance changes
  are ~1 sigma. T1 gets worse on both stars, and a per-telescope
  correction is clearly worse (6.55; not investigated).
- **Injection-recovery:** with a 5 m/s 1-yr signal phased with BC, the
  correction absorbs 0.6% (~0.03 m/s). Even uncorrected the chain
  recovers only 96.5% of K at both 1 yr and 47.3 d; that scale loss is
  untraced.

Verdict: use the NIST scan as the reference atlas. A learned
observer-frame correction is safe but buys no RV precision here; fix the
continuum model first. The line-scale residual points at the LSF shape.

Code: test-bed branch `iodine` (36b7499..a0afc5b, local). Atlases:
`work/calib_data/I2_NIST201808_vac.fits`, `I2_0.1_dispcorr.fits`. Results:
`work/results/iodine/`; plots `work/plots/iodine/`.

## 2026-11-22: Tellurics (branch telluric)

Stars: tau Cet and sigma Dra, L0 (frozen B-star LSF), two-star zero-points.
HD 122064 not run.

**Mask threshold doesn't matter.** tau Cet nightly rms / common excess
(m/s) at atlas-T thresholds: 0.95 4.68 / 2.76; 0.98 4.61 / 2.61;
0.99 4.55 / 2.53; 0.995 4.61 / 2.21; no mask 4.54 / 2.66. At 0.999 it
masks 42% of pixels (the atlas noise floor) and degrades to 8.66.
sigma Dra: 10.8-11.7 nightly across the same ladder. BC correlation
r <= 0.14 everywhere; the structure function is the same at all lags.

- Masked pixels at 0.98: 1.2% overall; orders 18 / 19 / 20 (590 nm water
  band) 7.6 / 12 / 3.3%; most orders 0%.
- Only orders 18-20 respond (order-relative nightly rms 30 / 32 / 23 m/s
  for tau Cet against a clean-order median of 18.5). Unmasked, order 19
  doubles, but the joint fit down-weights it, so the combined RV doesn't
  suffer.
- The mask is static (atlas T < 0.98 -> err = inf on the observed-frame
  grid; `fit_order.TELL_THRESH`); it doesn't scale with water or airmass.

**The common mode isn't telluric.** A per-exposure spectral water column
(fitted per trace, shared across orders and telescopes) tracks surface
absolute humidity at r = 0.57-0.64 per exposure and 0.77-0.83 nightly, so
it works as a PWV proxy. The common-mode nightly residual is uncorrelated
with airmass, BC, water column, dew point and humidity (all |r| <= 0.10,
<= 0.13 in-season). In sigma Dra, the per-order residual-vs-water slope
scales with the order's water depth (r 0.80 across orders).

**Fitted telluric model (atlas^a, shared column) is worse than a mask:**
tau Cet nightly 6.19, sqrt(chi2_r) 2.23, BC slope +0.26 m/s per km/s.

- Clean-template test (atlas set to 1 where T > 0.99; 120 tau Cet
  exposures): in the clean orders 4-13 the BC-correlated error drops from a
  median slope of +0.27 to +0.004 m/s per km/s. So the raw atlas's
  0.1-0.3% noise, raised to the fitted power, made fixed features the star
  sweeps across with BC.
- The water orders are unchanged by cleaning (order 18 slope +2.7, order 19
  +2.0 m/s per km/s): one scaled column, with line shapes fixed by the
  atlas, is not a good enough water model at MINERVA's resolution.
- Subset combined nightly rms: mask 0.98 4.76, no mask 4.55, raw model
  6.03, clean model with shared column 4.65 (still BC-correlated through
  orders 18-19). Matches the mask; doesn't beat it.

**CAMAL** (archived data, 154 nights 2017-05..2018-06; 780 /
823 / 860 nm photometry): as reduced (every 15th triplet, per-star
Langley), its water index correlates only r ~ 0.3 with the spectral column
and surface humidity on 21 overlap nights. The spectral column is the
better proxy.

**Correction (2026-11-24): this was our own crude reduction of CAMAL's raw
images, not CAMAL's product.** We copied raw CAMAL frames from the
observatory archive and did our own aperture photometry on every 15th
780/823/860 nm triplet, with a per-star Langley fit and our own water
index; we never used the CAMAL team's PWV, which is calibrated against
GPS (CAMAL PI, via JDE). So the r ~ 0.3 measures our reduction, not
CAMAL, and "the spectral column is the better proxy" is withdrawn. The
PI also notes that PWV decorrelates faster than one might think (so
matching must be close in time) and that the water lines in the iodine
region are tiny, so the spectral column is noisy. Consequence: the null
result "the common mode is uncorrelated with water column" used a noisy
proxy and is weaker than stated; redo it with CAMAL's calibrated PWV,
time-matched per exposure.

Verdict: keep a static mask at 0.98-0.99; treat orders 18-20 specially;
no fitted atlas-power model; keep the spectral water column as a
diagnostic. Tellurics don't explain the shared 2-3 m/s.

Code: test-bed branch `telluric` (local; `drivers/run_telluric.py` now
resumable). Results: `work/results/telluric/`; CAMAL photometry:
`data/camal/`.

## 2026-11-22: Extraction pilot "x2" (branch extract2)

Prototype extractor:
- empirical per-trace profiles (flat-relative optimal extraction), fitted
  jointly per column;
- a 2D scattered-light model;
- per-exposure trace re-centring and width;
- cosmic-ray rejection against the model;
- an honest variance model, with no zeroed windows.

Fibre flats exist only for 2016-01 and 2016-11, so most eras use profiles
stacked from bright frames, chosen by held-out chi2 (1.15-2.1 against
1.3-12 for Gaussians).

**Verdict: don't re-extract the archive for bright-star RVs.** It fails
JDE's rule (> 1 m/s nightly gain, or the T2 slope disappearing). Use the
extractor in specfast for faint targets and diagnostics.

Same exposures (rms / nightly / within-night, m/s):

| Set | original | v1.0.0 | x2 |
|---|---|---|---|
| tau Cet pre-2018 (80) | 5.65 / 6.07 / 3.08 | 7.93 / 6.86 / 9.28 | 5.94 / 6.19 / 4.07 |
| tau Cet post-2018 (103; original = v1.0.0) | 3.77 / 3.79 / 2.18 | same | 3.64 / 3.65 / 2.17 |
| HD 122064 pre-2018 (187) | 5.85 / 5.61 / 5.24 | 5.93 / 5.99 / 4.09 | 5.41 / 5.21 / 3.87 |
| 51 Peg K | 54.3 +/- 2.0 (rms 4.8) | 53.1 +/- 2.2 (5.0) | 55.0 +/- 1.7 (3.9) |

- **Coverage:** all 658 star frames extract, including the 2 that crashed
  v1.0.0. 9 of the 21 faint HD 122064 frames that v1.0.0 lost come back.
- **Per telescope:** T2 pre-2018 improves (tau Cet nightly 15.8 -> 3.2;
  HD 122064 9.0 -> 3.8).
- **tau Cet common excess:** pre-2018 0.0 (original) / 4.4 (v1.0.0) / 2.4
  (x2); post-2018 3.4 -> 3.6. Not an extraction effect.
- **Ablation (tau Cet):**
  - empirical profile: -0.75 m/s nightly pre-2018, ~0 post-2018;
  - 2D scattered light: combined RV about the same, but per-telescope
    results collapse without it (T2 pre-2018 3.2 -> 15.8, T3 post-2018
    6.1 -> 20.5);
  - per-trace re-centring is essential (without it, nightly 8.9 pre-2018
    and 7.2 post-2018).
- **T2 count slope is not the extractor:** +10.2 +/- 0.9 m/s/dex
  (original) vs +10.4 +/- 0.9 (x2) on the same 103 post-2018 exposures.
  It is concentrated in Jul-Dec 2018 (+14 +/- 5); after the 2018-12-22 T2
  throughput jump it is +3.9 +/- 0.9, and profile width adds nothing. No
  sign of nonlinearity: profile width is flat with counts to < 0.5%/dex
  within seasons (no multi-level flat series exists for a direct test).
- **Diagnostics:** width, centroid and background fraction don't predict
  RV residuals (|r| < 0.4, < 1.5 m/s per sigma), except the T2
  counts/epoch confound above.
- **Daytime frames are now sane:** profile chi2_r 8.2 (v1.0.0 ~37);
  cosmic-ray flags in 3.4% of columns (v1.0.0 35%, up to 74%); flux 1.9%
  above v1.0.0. Correction: both are 0.80x the original daytime
  extraction because the original is 1.22-1.26x the raw box sum (a
  normalization difference, not lost flux).

**Calibrations (darks and slit flats; JDE asked to verify the early
conclusion that they add more noise than signal):**

- **Darks: don't use. Confirmed.** Dark current is 0.7-1.1 e-/px per
  900 s, smooth, with no persistent hot pixels; read noise is 3.9 e- and
  scattered light under the traces is 2.8 e-/px. The 2D background absorbs
  the dark level. A master from 5 x 300 s scaled to 1800 s carries
  ~15 e-/px of noise: it roughly doubles pre-2018 bright-star rms and cuts
  the faint survivors from 9 to 2.
- **Slit flats: confirmed for nightly flats; use only a stacked one.** The
  true pixel response varies by 0.39%. A nightly 3-frame master has
  0.42%/px noise, so dividing adds as much as it removes. 17-35-night
  stacks with the illumination divided out reach 0.07-0.16%. Science
  peak-pixel noise is 1.6% (tau Cet), 28% (faint) and 0.6% (daytime), so a
  stacked flat matters only for bright and daytime frames. On 31 tau Cet
  nights the three flat options agree within ~0.1 m/s. 2016 slit flats
  show no pixel signal; 2020-22 has none usable and nothing exists after
  2022, so those epochs borrow the 2018-19 stack.

Full-run cost if ever wanted: ~10,000 frames; ~64 CPU-h extraction (22 s
per frame against v1.0.0's ~155 s) plus ~42 CPU-h of L0 fits; ~190 GB
streamed from the archive (~18 h); ~73 GB of products; ~1 day of wall time
at 8 processes.

Code: test-bed branch `extract2` (ee8441b..4e256fd, local). Data:
`minerva-rv/data/extract2/` (README); results:
`work/results/extract2/` (README has every table). Originals verified by
sha256.

## 2026-11-22: extract2 refinement round, frozen as x2-0.2

- **The 12 still-lost faint HD 122064 frames:** 11 were dropped silently
  by the RV code's 150-count floor (T3 only; 112-144 e-/column, S/N 300-430
  per trace). 1 failed on a singular column in the joint solve (fixed).
  With the floor removed and honest-error weighting, all 12 are usable:
  13-17 of 23 orders pass, errors 18-24 m/s, residual/sigma rms 1.15, none
  beyond 3 sigma, and the other 227 exposures move by 0.00 m/s. They must be
  used weighted (unweighted rms rises 6.0 -> 7.9).
- **Daytime profiles:** per-era daytime profiles (16 column blocks, 0.33 px
  knots) bring daytime chi2_r 8.2 -> 3.5 and cosmic-ray flags 3.4% ->
  0.12%. Star frames are unaffected.
- **Stacked pixel-to-pixel flat** is the default (2016 and 2020+ borrow
  the 2018-19 stack, flagged).
- **No regression on bright stars:** tau Cet pre-2018 nightly 6.08 vs
  6.07 for the original.
- **A 2018-07 era break** helps nobody consistently; not adopted.

Frozen as tag x2-0.2 (test-bed branch extract2, 0d548b9). The full
pre-mid-2018 run started 2026-11-22: 10,435 frames over 501 nights, to
`minerva-rv/data/extract2/full/`, with a manifest and failure
log.

### Full run result (2026-11-23)

- **Frames:** 10,433 of 10,435 pre-2018-07 frames extracted (5,341
  daytime, 5,092 stellar). The 2 failures are bad raw files in the archive
  (n20171027.daytimeSkyExpmeter.0032 is 0 bytes; n20170410.HD97601.0024 has
  no FITS header). Flagged: 1,454 nearest-night biases, 2016 frames on the
  2018-19 flat stack, 1,442 frames with all four telescopes dark.
- **Cost:** ~17 h wall (archive transfer 0.6-2 MB/s), ~105 GB streamed,
  ~22 s CPU per frame, 48 GB of products.
- **Faint frames:** with the 150-count floor removed, all 21 HD 122064
  frames v1.0.0 lost come back (288 exposures vs 213 original). The 60
  additions have median error 49 m/s and rms z 1.12, so they are honest.
- **L0 vs original, same exposures (m/s):**

  | Set | Original | x2-0.2 |
  |---|---|---|
  | tau Cet pre-2018, all 80: rms / nightly / within | 5.65 / 6.07 / 3.08 | 7.42 / 8.24 / 4.42 |
  | tau Cet pre-2018, err < 6 (68): rms / nightly / weighted / sqrt(chi2_r) | 3.61 / 3.24 / 3.12 / 1.23 | 3.41 / 3.01 / 2.89 / 1.13 |
  | HD 122064, all 187: rms / nightly / within | 5.85 / 5.61 / 5.24 | 4.94 / 4.68 / 3.54 |
  | HD 122064, err < 6 (168): rms / nightly | 4.26 / 3.92 | 4.56 / 4.19 |
  | 51 Peg K / residual rms | 54.3 +/- 2.0 / 4.8 | 55.2 +/- 1.7 / 3.8 |

  The tau Cet all-exposure row is one exposure (n20170929.0010, error 33
  m/s, moves +47 m/s). Bright exposures move a few tenths of a m/s; the
  gains are faint frames and robustness, as the pilot said.
- **Bias:** the mean of 479 nightly bias masters has no 2D structure (0.09
  ADU rms), so the nightly 3-frame master only adds ~2.7 ADU (3.5 e-) of
  pixel noise. A stacked bias (or overscan only) removes the n20170929
  outlier (tau Cet all-exposure rms 7.42 -> 5.62, nightly 8.24 -> 6.15),
  bright frames unchanged. Same pattern as darks and nightly flats. Not in
  the full products (x2-0.3 would be another ~17 h).
- Coverage note: only pre-2018-07 frames were re-extracted; later data are
  still the original v1.0.0 products.
- Products: `minerva-rv/data/extract2/full/` (manifest,
  failures, run log); results `work/results/extract2/`; code test-bed branch
  `extract2` (e69a5cd, local). `reextract_v1/raw/` deleted; originals'
  checksums re-verified.

### x2-0.4: detector fixes, validated (2026-11-23)

Tag x2-0.4 (testbed commit 062e8b2). The partial x2-0.3 tree was deleted;
only its manifest and logs are kept.

Fixes:
- Saturation is flagged at 62,000 ADU raw.
- Bias comes from the overscan (first 6 columns skipped, saturated or
  bleeding rows rejected), with an era level where no overscan is usable.
- Read noise is fixed at 2.85 ADU (4.8 in 2016-03-22..04-01) and gain at
  1.265.
- The raw layout is read from the data shape; every odd layout and the
  camera-native frames were tested end to end.
- Warm-CCD frames are extracted but flagged.
- The 2016 nightly pixel flats are saturated and are dropped; 2016 frames
  use the 2018-19 stack.
- Two post-2018 profiles had dry-run or warm-CCD inputs and were rebuilt
  without them.

Validation on 555 frames (L0):

| | x2-0.4 | x2-0.3 | Original extraction |
|---|---|---|---|
| tau Cet rms / nightly / sqrt(chi2_r) (error < 6 m/s, 68 exposures) | 3.44 / 3.10 / 1.14 | 3.43 / 3.11 / 1.14 | 3.61 / 3.24 / 1.23 |
| HD 122064 faint pull (6-15 m/s class) | 1.15 | 1.15 | 1.58 |

- HD 122064 bright frames are unchanged.
- The fixes did not move the faint pulls measurably closer to 1, within
  the scatter of 12-18 exposures.
- 51 Peg K = 55.3 +- 1.7 m/s.

The fixes matter for correctness (saturation, read noise, odd layouts),
not for bright-star precision. Robofast dry runs (from n20261108) are
excluded by date and listed in the manifest with a reason. The
whole-archive run is in progress: pre-2018 first, then 11,302 post-2018
frames.

## 2026-11-23: Per-telescope era breaks from the data (testbed branch telbreaks)

Asked: which per-telescope breaks do the data support? Method: one row per
(exposure, telescope) from flux, header fibre positions, x2-0.2 trace
diagnostics, LSF width/h3, FAU guide offset and star size, and
per-telescope RV deviations for 8 standards. A changepoint search (BIC,
bootstrap dates) proposed candidates. It finds ~0.5 false breaks per series
on synthetic episodic noise, so only breaks where several quantities agree
were kept. The deciding test was the RV chain (L0, joint_fit, common-mode
zero-points) with per-telescope eras or exclusions, in 23 variants.

Base nightly rms: tau Cet / sigma Dra / HD 122064 = 4.63 / 11.24 / 9.23 m/s.

| Break | What steps | RV result |
|---|---|---|
| **2018-12-17, T2 + T3** (site trip; no data 12-15..19) | T2 relative throughput +1.3 dex, LSF width +1.5%, h3 +0.008, FAU star size -2.1", RV +10.6 m/s; T3 throughput -0.37 dex, RV -3.7 | **4.46 / 11.01 / 8.82** (best). T2 alone 4.42 / 11.09 / 9.05; all four telescopes 4.69 / 11.05 / 8.83 (T1, T4 only react to T2) |
| 2018-07-01, T3 | - | 4.86 / 11.22 / 9.02: worse. Drop |
| 2019-09-18 per telescope | - | No gain over the instrument-wide era. Keep instrument-wide only |
| T2 2019-05-08..07-14 | star 7-11" off the fibre, throughput -1.3 dex | As an era: worse. **As an exclusion: sigma Dra 10.98, within-night rms 5.37 -> 4.70** |
| T2 2018-10-29..12-14 | RV -12.6 m/s (known mis-guiding) | Era or exclusion: no gain. Flag |
| T3 2019-11-05..12-04 | throughput -0.7 dex, RV -5 then +6 | Era: no gain. Flag (exclusion untested) |
| 2019-10-20, all | LSF width +0.9% (end of the excluded window) | Covered by the common-mode zero-point |
| T3 2017-12-16, T4 2017-03-08 | LSF width -3.6% / -1.8% | No gain |

- The 2018-12-22 date was wrong: nights 12-20 and 12-21 are already in the
  new state. It made no difference here only because the three test stars
  have no RVs on those nights.
- T2's 2017-10..2018-12 deficit (~10x fainter in starlight) was the
  telescope feed, not the fibre: daytime sky shows only a 0.06-0.3 dex
  deficit. The trip fixed it. The ZWO guide cameras went in on that trip:
  header fibre positions change units on 2018-12-20.
- The 2025-11 T1/T2 LSF step is the 2024-03-15 instrument era seen late (no
  T1/T2 data 2022-11..2025-11). Some cross-dispersion steps coincide with
  x2 profile-era boundaries, so they are extraction artefacts.
- No 2015 era is needed: the archive starts 2016-01-15, and the first star
  frames are on 2016-01-29.
- Limits: only tau Cet, sigma Dra and HD 122064 were tested, and the last two
  end in early 2020, so post-2020 per-telescope breaks are untestable. Static
  h3 at the 2018-12-17 break (T2 h3 +0.008) is plausible but untested.

### Held-out test (2026-11-26, testbed branch telbreak-holdout)

Asked: the overfit study found the frozen breaks help only tau Cet (-0.30).
Are they real or tuned to tau Cet? Frozen v5 set: T2 and T3 at
2018-12-17, T3 2024-11-20, T2 2025-12-10; exclusions T2 2019-05-08..07-14
and T3 2019-11-05..12-04. Full v5 chain (x2-0.4, timing from 2018, CTI,
floor 100, era zero-points) on 34 stars. Splits were fixed in advance.

- **The T2 2018-12-17 break (the site trip) is real.**
  - It is reselected in 7 of 8 half-splits (night or season, tau Cet
    alone or with sigma Dra and HD 122064). No other knob is chosen
    consistently.
  - Held out on tau Cet, alone: -0.23 [-0.47, +0.01], -0.45 [-0.76,
    -0.14], -0.59 [-0.83, -0.34], +0.00 [-0.11, +0.12] m/s ML excess
    (night A->B, B->A, season A->B, B->A).
  - It is far outside a null of 500 random-date draws: in-sample tau
    Cet gain -0.42 for the fixed set vs null 5-95% [-0.22, +0.01],
    P < 0.002.
  - **It improves stars never used to choose it**, paired, all data:
    HD 19373 -0.49 [-0.68, -0.29], HD 26965 -0.35 [-0.62, -0.13],
    HD 34411 -0.39 [-0.68, -0.07], HD 84737 -0.99 [-1.67, -0.57];
    sigma Dra -0.29 [-0.52, -0.08] in 2018-19. Over 16 other stars
    that span the break, 2018-19: 6 significant improvements, 1
    significant worsening (HD 62613 +0.12); median -0.06. Overall,
    HD 62613 +0.21 and 55 Cnc +0.48 get worse.
  - "Only tau Cet benefits" was sample size: HD 122064 has 4 nights of
    T2 after the trip.
  - Reservation: fitted on seasons B and scored on seasons A, the T2
    step gives nothing. The pre-trip T2 level was probably not constant
    (episode E1, 2018-10..12, sits inside it); untested.
- **The other knobs are not supported.**
  - T3 2018-12-17: about 0 in ML excess, slightly worse nightly rms.
  - T3 2024-11-20: no star has T3 data after it.
  - T2 2025-12-10: only tau Cet can test it; held out 0 to +0.14.
  - Both exclusions: about 0 on tau Cet. HD 190360 gets worse by +1.32
    [+0.88, +2.20] (19 of its 50 nights are in the T2 2019 window).
  - Recommendation: keep T2 2018-12-17; drop T3 2018-12-17, T2
    2025-12-10 and both exclusions unless an independent diagnostic
    supports them.
- **The original selection procedure could not tell real breaks from
  noise:** its 3-star nightly-rms objective is not unusual against the
  null (P = 0.21). Random exclusions alone cut sigma Dra's nightly rms by
  up to 1.9 m/s. ML excess discriminates; nightly rms does not.
- Caveats: HD 161797 (-3.7) and HD 95128 (-3.1) move in ML excess but
  not in weighted rms; do not use them as evidence. HD 93148 failed
  (ZeroDivisionError at level 1). The per-star era zero-point fit
  returns NaN for stars missing an adopted era; the holdout driver
  refits on the eras each star spans.
- Ledger: run ids `tbho_*`, `v5_x04_notelbrk` (baseline),
  `v5_x04_brkonly`, `v5_x04_tbh`. Test-3 rows hold the real gain in
  value and the null's 2.5-97.5% range in ci_lo/ci_hi.

## 2026-11-22: Fibre feed (JDE) and what it implies

Each telescope feeds an octagonal fibre butt-coupled to a circular fibre.
(As designed, Bottom et al. 2014, SPIE 9147, 91472E: 50 um octagonal
fibres, 2.3 arcsec on the sky, fed directly at the telescope's f/6.6 with
no focal-ratio conversion; closed-loop guiding at ~0.2 arcsec rms, i.e.
~9% of the fibre diameter; no mode scrambler or agitator is described.)
Light travels in the octagonal leg's cladding as well as its core, and the
circular fibre's core cuts part of that cladding light at the joint.

How the input could reach the LSF and the counts:

- How much light goes into high-angle and cladding modes of the
  octagonal leg depends on the input: star centring, seeing, collimation
  and mirror scatter.
- The circular core accepts only part of the cladding light, at the edge
  of its face. So the transmitted flux AND the near- and far-field
  illumination entering the circular leg (which scrambles radially poorly)
  both depend on the input.
- That gives a direct mechanism for:
  - throughput-LSF correlations (h3 vs throughput r 0.2-0.3; vs YFIBER up
    to 0.31);
  - count-dependent RVs (the T2 slope);
  - T2's +2.9% width jump at the 2018-12 trip (cleaning and
    re-collimation changed the input angles).

Tests:

- **Per telescope:** LSF width and h3 against relative throughput and FAU
  guide offset and seeing on ordinary nights.
- **extract2 per-trace diagnostics:** cross-dispersion width and profile
  wings against the same, since cladding light enters at the edge of the
  circular core and should change the output near-field.
- **The T2 count slope:** whether it tracks guide offset and throughput
  deficit rather than counts themselves.

specfast implication: the LSF can't be fixed per telescope; it needs a
regularized dependence on the fibre-feed state (throughput deficit, guide
offset, profile shape). Hardware note for later: a cladding-mode stripper
on the octagonal leg ahead of the joint would remove the input-dependent
cladding light.

### Interim results (branch feed, 2026-11-22; tests 1, 3, 4; test 2 pilot only)

Outputs: `work/results/feed/`. Feed proxies tried: own relative throughput
`lthru` (clouds removed), cloud-driven counts `lcom`, FAU guide offset,
jitter, FAU half-flux radius, autofocus HFR. Partials take out era,
airmass and time; three stars pooled.

- **LSF vs feed state.** Throughput tracks the LSF; guide offset and seeing
  don't (all |r| <= 0.2, and they explain little of throughput itself).
  - Width scale vs `lthru`: T3 r = -0.47 (z 10.5, -1.7%/dex, same within a
    night), T4 -0.29, T1 -0.18, T2 ~0 (sign flips by era).
  - It is the feed, not S/N: on T3 `lthru` gives -2.05 +/- 0.25%/dex and
    `lcom` -0.25 +/- 0.20. T1/T4 are mixed.
  - h3 vs `lthru`: T2 r = +0.34 (z 7); other telescopes ~0.
  - Leave-one-star-out width prediction: r 0.56-0.76 on T3 before
    2018-12-22, 0.1-0.5 after.
- **Cross-dispersion (pilot).** Profile halo at 3-7 px vs `lthru`: T3 r =
  -0.46, T2 -0.39. The cross-dispersion width tracks the spectral LSF width
  (r 0.62 T1, 0.64 T3, 0.39 T2/T4). Near field and LSF move together, as
  the feed mechanism predicts.
- **T2 count slope.**
  - Jul-Dec 2018: counts were a proxy for throughput. With `lthru` added the
    count slope goes from +6.4 to +0.1 m/s/dex; guide offset carries +17 +/- 6
    m/s per arcsec (the Oct-Nov 2018 mis-guided episode).
  - After 2018-12-22: not the feed. tau Cet +3.5 +/- 0.6 m/s/dex barely moves
    with feed regressors, and clouds give the same slope as own throughput,
    so it is a count-level (S/N) effect. Per-exposure fitted width + h3
    remove it (+0.7 +/- 0.5), but fitted h3 is partly circular.
- **Payoff (fixed-kernel refits; nightly rms m/s, tau Cet / sigma Dra / HD 122064).**

  | Model | tau Cet | sigma Dra | HD 122064 |
  |---|---|---|---|
  | L0 (production) | 4.63 | 11.24 | 9.23 |
  | S1 free width | 4.57 | 11.21 | 9.36 |
  | S3 free h3 | 4.50 | 11.17 | 8.07 |
  | F1 feed-predicted width | 4.65 | 11.18 | 9.37 |
  | F2 feed-predicted width + h3 | 4.45 | 11.26 | 9.10 |

  - A predicted width does nothing (F1 = L0): width moves v by < 1 m/s.
  - Predicted h3 adds no within-night noise (free h3 does: tau Cet 3.11 vs
    2.89), but gains only 0-4% nightly. F2 cuts the post-trip T2 count
    slope on sigma Dra from +6.1 to +1.3 m/s/dex.

**Correction (same day): F2's gain is static per-era h3, not the feed state.**
Control F2i keeps only F2's intercepts (one width scale and one h3 offset
per star, tel and feed era; no per-exposure variation): nightly 4.46 /
11.08 / 9.00 (tau Cet total 4.32 vs F2 4.36, L0 4.60). The per-exposure
feed part adds +0.0 / +0.18 / +0.10 m/s. Ablations agree: h3 from
throughput/fibre position/airmass (F2t) 4.46 / 11.24 / 9.09; h3 from
cloud counts only (F2c) 4.43 / 11.22 / 9.11. The per-exposure part only
cancels the post-trip sigma Dra T2 count slope (+5.6 -> +1.3 m/s/dex), and
that needs h3 tracking total counts, consistent with a count-level effect.
Caveat: the feed eras add breaks at 2018-07-01, 2018-12-22 and 2019-09-18,
where joint_fit has no per-telescope zero-point, so the per-(tel, era) h3
may just be acting as a per-tel offset (cf. freelsf: static h3 shrinks the
era steps).

Conclusion: the feed mechanism is real (throughput, LSF width, T2 h3 and
the near field move together), but a feed-constrained per-exposure LSF does
not beat L0.

**Zero-points vs static h3** (extra per-(tel, order, era) offsets in
joint_fit at 2018-07-01, 2018-12-22 and 2019-09-18; `work/results/feed/lsfpred_z/`).
Nightly / total rms m/s:

| Model | tau Cet | sigma Dra | HD 122064 | Z step 2019-09-18 |
|---|---|---|---|---|
| L0 | 4.63 / 4.60 | 11.24 / 9.65 | 9.23 / 8.51 | 11.48 |
| L0 + ZP | 4.78 / 4.60 | 11.08 / 9.57 | 8.80 / 8.22 | 11.11 |
| F2i (static h3 per era) | 4.46 / 4.32 | 11.08 / 9.53 | 9.00 / 8.49 | 8.87 |
| F2i + ZP | 4.67 / 4.44 | 10.92 / 9.45 | 8.69 / 8.26 | 8.94 |

- sigma Dra and HD 122064: zero-points alone give all of F2i's gain or
  more, so there it is per-tel era offsets.
- tau Cet: zero-points hurt; static h3 helps, so it changes the per-order
  velocities, not just their offset. Static h3 alone absorbs ~2.6 m/s of the
  2019-09-18 common-mode step (zero-points don't).
- T2's post-trip count slope is unchanged by zero-points.
- Every variant is within ~5% of L0. None of the gain is per-exposure feed
  state.

specfast: allow per-telescope offsets at the 2018-07-01, 2018-12-22 and
2019-09-18 breaks, and a static per-(tel, era) h3; test both on all
standards.

**Test 2 on the full re-extraction** (216 of 501 nights, 1,627 exposure-tel
rows; re-run when the full run completes): cross-dispersion core width
tracks the spectral LSF width on every telescope (r 0.52-0.61, within-night
0.35-0.62). Cross-dispersion width vs own throughput: T3 -1.6 +/- 0.35%/dex
(clouds +0.3, a feed effect), T2 -1.2 (clouds -0.44, partly), T4 -1.0
(clouds -0.84, mostly counts). Halo at 3-7 px vs throughput: T2 r = -0.37,
T3 -0.25 (weaker than the pilot's -0.46), T4 opposite sign (+0.28).

**Final verdict (feed thread):** the feed effect is real on T3 (LSF and
near-field width) and T2 (h3), but too small to matter for RV. The post-trip
T2 count slope is a count-level h3 effect, not the feed. Guide offset and
seeing don't predict the LSF. The T3 results still support a cladding-mode
stripper as a hardware fix. Code: test-bed branch `feed` (local); results
`work/results/feed/`, fetched FAU stamp sizes and autofocus records in
`data/feed/`.

## 2026-11-22: LSF width gradient along each order (branch lsfgrad)

JDE's question: the free-LSF tests assumed one width per order. Could the
along-order width variation dominate the exposure-to-exposure variation?
**No.** Results: `work/results/lsfgrad/`. Telescopes 1-based (T1-T4).

- **The gradient is real, large and static.** Width changes by g = -0.05 to
  -0.11 blue to red (+/-3-5% at the order ends), plus significant curvature.
  Its per-(exposure, tel) scatter (0.005-0.015) moves the end widths by only
  0.25-0.75%, against 1-3% scatter in the mean width. Steady night to night,
  no step at 2018-12-22 (T2's mean width jumps +2.9 +/- 0.4% there; its
  gradient moves +0.001 +/- 0.003), no steps at era breaks. It anticorrelates
  with the mean width (r -0.5 to -0.8) and weakly tracks throughput
  (r +0.16 to +0.39); |r| < 0.16 with airmass and fibre position.
- **Two-star ladder (tau Cet + sigma Dra, nightly rms m/s):** L0 4.61 / 11.18;
  static gradient G0 4.62 / 11.05; with curvature 4.62 / 11.06; free width +
  gradient per trace 4.65 / 10.91; one width scale + gradient offset per
  exposure (SG1) 4.57 / 11.09. HD 122064: L0 9.19, G0 9.19, G1 9.47. RVs
  move 0.4-1.1 m/s rms; no variant gains more than ~1%. Only adding h3 (G2)
  moves the era zero-point steps (to ~4 m/s), as freelsf L2 did.
- **The gradient is a tracer, not a cause.** tau Cet T2: r(gradient, RV) =
  -0.48, but SG1 moves the RV the wrong way (r +0.26), and the correlation
  is mostly exposure-level; it tracks throughput/illumination. sigma Dra T1:
  r +0.67, and SG1 does fix it (exposure rms 10.2 -> 7.1, nightly 7.7 -> 6.5),
  but T1's era offsets swamp that in the combined rms. Other telescopes
  |r| <= 0.15.
- **Injection** (tau Cet exposure, noise-free, BC swept +/-30 km/s, fitted
  with constant width): the B-star gradient gives 1.26 m/s peak-to-peak,
  ~0.33 m/s rms combined over orders, jagged in BC with no trend (lines
  sliding through the iodine forest), linear in the gradient (3x: 4.0 m/s
  p-p). Not a smooth annual term; real per-order BC slopes are unchanged.
- **Per-segment structure:** the static per-(tel, order, quarter) rms is
  75.8 m/s without and 75.6 with the gradient. Something else (e.g. the
  +/-0.1 px along-order distortion) makes it.
- Constant-width fits sit 0.08-0.16% below the gradient model's mean
  width; per-(tel, order) offsets move 1.3-1.8 m/s.
- B-star map caveats: order 4 missing (stellar mask); halves/thirds fits
  biased in order 23 and in curvature.

Verdict: keep the constant-width production LSF. If an LSF term is ever
added per exposure, make it h3. Correction: the interim "T1" width jump
and "T1" r = -0.48 were 0-based index 1, i.e. **T2**; fixed above.

## 2026-11-24: Wavelength distortion and the order pattern (branch wavedist)

Test-bed branch `wavedist` (private test-bed repo, commit 1e625de). The
fixed per-era along-order distortion D(p) (from the wavemodel branch) goes
inside the wavelength solution. Variants: quadratic (Q), Q + D, quartic
(R), R + D. Chain: NIST atlas, frozen B-star LSF sigma, telluric mask 0.98,
joint offsets, common-mode era zero-points, original extractions.

**Q1: D(x) improves the fit, not the RVs.** Nightly / within-night /
sqrt(chi2_r), m/s:

| Star | Q | Q + D | R | R + D |
|---|---|---|---|---|
| tau Cet | 4.87 / 3.05 / 1.56 | 4.92 / 2.96 / 1.62 | 5.63 / 3.19 / 1.56 | 5.78 / 3.21 / 1.60 |
| sigma Dra | 11.12 / 5.17 / 1.72 | 11.15 / 5.23 / 1.78 | 10.78 / 5.36 / 1.72 | 10.69 / 5.41 / 1.81 |
| HD 122064 (2016-20, 232 exp.) | 9.18 / 6.49 / 1.36 | 9.16 / 6.49 / 1.37 | 9.02 / 6.85 / 1.28 | 9.06 / 6.67 / 1.31 |

- 51 Peg (16 exposures): K = 54.46 +/- 1.79 (Q), 54.45 +/- 1.53 (Q + D),
  54.67 +/- 1.77 (R), 54.78 +/- 1.64 (R + D) m/s; residual rms 4.22 / 3.64 /
  4.22 / 3.89. With the solar atlas as template: 55.72 / 55.91 +/- 1.97.
- Median per-trace chi2_r relative to Q: Q + D 0.959-0.984, R 0.991-0.997,
  R + D 0.951-0.979. D is worth 4-5x what the quartic buys.
- D moves per-trace velocities by 20-30 m/s rms, but statically per
  (tel, order), so the joint offsets absorb it and exposure RVs do not
  move. The quartic hurts tau Cet (4.87 -> 5.63) and gains nothing else.
- Era zero-point steps (tau Cet + sigma Dra) shrink: 11.7 / 14.0 (Q),
  9.6 / 11.7 (Q + D), 7.2 / 9.1 m/s (R + D). Part of the era steps is
  wavelength-model error.
- Residual pixel-position error common to all tels and orders (tau Cet
  stacks): 0.071 px (Q), 0.037 (Q + D), 0.015 (R + D); stable 2017-18 vs
  2019+ (r 0.98), so one D holds from the remount to 2026. Caveat: the HD
  122064 post-remount stack is inconsistent (0.17 px, uncorrelated between
  periods), possibly the preshift-rescued Dec 2016-Mar 2017 frames; not
  investigated.
- Earlier, under the old I2_0.1 atlas (wavemodel W5, HD 122064, 209
  exposures): Q 10.14, Q + D 10.28, R 9.40 m/s rms. Same conclusion.

**Q2: per-segment structure is real and mostly common to all
telescopes.** Static per-(tel, order, quarter) rms; split-half noise 3-5
m/s, split-half r 0.99-1.00.

| Variant | tau Cet | HD 122064 | sigma Dra |
|---|---|---|---|
| Independent quarters (lsfgrad definition), Q | 76.6 | 120.3 | - |
| Independent quarters, Q + D | 76.7 | 120.3 | - |
| Shared solution, 4 segment velocities, Q | 106.8 | 133.7 | - |
| Shared solution, Q + D | 86.2 | 122.4 | 79.1 |
| Shared solution, R + D | 81.1 | 117.8 | - |

- Reproduces the lsfgrad 75.8 m/s. With independent quarters each
  quarter's own quadratic absorbs D.
- D removes most of the mean segment pattern common to all orders (tau
  Cet [+39, -60, +86, -23] -> [+11, -9, +20, +2] m/s; HD 122064 [+21, -56,
  +79, -32] -> [-0.5, -17, +23, +11]). What remains is order-specific.
- Common to all telescopes: 78-120 m/s; per-telescope remainder 8-21
  m/s (4-8 with independent quarters). Not a per-fibre effect.
- Across stars: common part 76.6, per-star part 60.6 m/s. Pair
  correlations: tau Cet / sigma Dra 0.77 (same Keck template run), sigma
  Dra / HD 122064 0.52, tau Cet / HD 122064 0.18. The star-specific part
  follows the template.
- Stable in time (pre/post remount r 0.87-0.91; 2017-18 vs 2019+ r
  0.97-0.99). Quarter-scale cells cannot tell a 68 px move from a fixed
  position.

**Q3: the 41-59 m/s order pattern is mostly the DSST templates.** Order
pattern = per-order offset after removing a per-(tel, era) mean.

| Star (template run) | Order pattern rms | Per-(tel, order) rms |
|---|---|---|
| tau Cet (rj82) | 59.5 | 12 (noise 13) |
| sigma Dra (rj82) | 40.9 | 5 (noise 4) |
| HD 122064 (rj08) | 105.9 | 17 |
| HD 201091 (rj08) | 73.4 | 13 |
| HD 62613 (rj06) | 82.6 | 5 |
| HD 26965 (rj06) | 71.5 | 4 |
| HD 19373 (rj76) | 123.7 | 16 |

- Same-run pairs correlate at r 0.64 (rj82) and 0.86 (rj06), but the rj08
  pair at -0.02; different-run pairs -0.76 to +0.63.
- Decisive: HD 122064 with template rj08 -> rj122 on the same data changes
  the order pattern by 82 m/s rms, zigzagging order to order with no slope;
  the pattern falls from 106 to 54 m/s (37 after a quadratic in order). The
  per-(tel, order) part does not change.
- 51 Peg DSST vs solar atlas: 90 m/s rms (a +12 m/s per order tilt plus
  44.5 m/s order-to-order scatter).
- Minor: D changes the pattern by 2-6 m/s; atlas choice (NIST vs I2_0.1)
  by 0-5 m/s.
- A floor of ~38 m/s rms common to all 7 stars remains (each star departs
  from it by 25-119 m/s). Unidentified: iodine- or MINERVA-side, possibly
  mixed with convective-shift and line-mix effects.

**Verdict.** D is a real calibration term worth fitting, but neither D nor
the wavelength model's degree causes the nightly scatter. Each DSST
carries per-order (and per-segment) wavelength zero-point errors of 40-100
m/s, common to all telescopes; per-(tel, order) offsets have been absorbing
them all along.

**Design consequence (DESIGN.md "Wavelength" and "Templates"):**
- Per-era calibration products: D(p), common to all orders and fibres,
  re-derived at each optical change; a static per-trace optical-model
  curve as the starting guess and prior.
- Per exposure, per trace: a quadratic in x' = (p + D(p)) / p_med. No
  quartic.
- Nuisance offsets per (template, order), or per (template, order,
  segment) when segments are fitted separately, shared by all telescopes
  and stored with the template, not the instrument. The per-(tel, order)
  remainder is only 5-17 m/s.
- Move to inferred templates on the instrument's own iodine-calibrated
  scale; until then the per-order offsets stay.
- G-CLEF: the comb measures D(p), the per-trace solution and era drifts
  directly, but not the template's wavelength scale. Its templates must be
  built from its own comb-calibrated spectra, or carry per-order template
  offsets. A comb should also show whether the ~38 m/s common floor is
  iodine-side.

## 2026-11-24: G-CLEF extraction modes from simulated frames

Simulation (collaboration-private code and inputs): noise-free raw frames
ray-traced from the G-CLEF optical design with specfast's tracer and a
deterministic linear renderer (PyEchelle's photon renderer is Monte Carlo
only). GMT PRV mode: seven hexagonal science slices plus comb fibres at
the slit ends (the calibration-fibre placement is assumed). Solar
spectrum in the science slices, 25 GHz comb, flats; 512 px chunks of
three blue orders; geometric PSF, optionally plus a scattered-light halo
(2% in 4 px; harsh case 5% in 8 px). RVs from a linearised forward model
against the known spectrum, comparing perturbed with reference frames at
zero injected velocity. Modes: m1 1D simultaneous profile fitting
(per-frame weights); m1f with fixed model weights; m1fc m1f after
subtracting a 2D comb-light model; m2 spectro-perfectionism (m2b:
resolution matrix per fibre); m3 2D forward model.

Results, cm/s, combined over the seven slices:

| Perturbation | m1 | m1fc | m2 | m2b | m3 |
|---|---|---|---|---|---|
| Slice flux tilt 5%, no halo | <= 0.01 | ~0 | 0 | 0 | 0 |
| Slice flux tilt 5%, 2% halo | 0.2-1.2 | 0.5-0.7 | 1.1-1.8 | 0.01 | 0 |
| Comb flux x1.2, 2% halo | -11.7 to +3.8 | 0 | - | <= 0.12 | 0 |
| Star x0.01 (comb unchanged), no halo | -4 to -14 | 0 | 0 | 0 | 0 |
| Star x0.01, 2% halo | 530-2900 | 0 | - | 11-59 | 0 |
| Trace offset 0.01 px across dispersion, cal vs science | -0.9 | | -85 | | -109 |

- Per-frame (Horne) weights make the LSF depend on flux (4-14 cm/s);
  fixed model weights remove it.
- Comb light leaking into the adjacent science slice through PSF wings
  is the largest extraction term; a per-exposure LSF fit does not remove
  it, a 2D comb-light model does (an empty slot between comb and
  science mostly does).
- Mode 1's extracted LSF tracks the true one: centroid within 0.03 m/s,
  width within 6e-4 px of 2.28 px; under 1% illumination gradients it
  follows the true LSF change to 0.2 cm/s.
- Mode 2 needs the trace position across the dispersion to ~1e-3 px per
  fibre and the halo amplitude and width to ~1%; mode 3 needs a perfect
  PSF. Neither is required.
- **Illumination inside a fibre dominates and no mode removes it.** Per
  1% linear near-field gradient: about -6.4 m/s along the dispersion,
  +0.26 m/s along the slit in m1 (1.1 m/s in m2/m3, because the sheared
  fibre image turns an unmodelled cross-dispersion shift into a
  wavelength shift); far-field gradient 0.1-0.7 m/s by order; comb-fibre
  near field alone 0.15-0.4 m/s. A 1% gradient is a centroid shift of
  ~1.4e-3 of the core, so 10 cm/s needs the near-field centroid stable
  to ~2e-5 of the core (scrambling).
- Runtime per arm per exposure, one core: m1 ~1 min; m2 ~1.5 h (in
  patches); m3 10-15 min per fit but ~500 core-hours to build its PSF
  operators per PSF model.

Verdict: mode 1 with fixed weights and 2D comb-light subtraction meets
10 cm/s for extraction; modes 2 and 3 are not needed. G-CLEF's budget is
set by fibre illumination stability, which belongs to the instrument
(scrambling, pupil stability) and to the per-exposure illumination LSF
kernel, not to extraction. Caveats: one 512 px chunk per case (leakage
errors flip sign between orders and partly average); no pixel response,
charge transfer, red arm or sky; mode 2 PSF not estimated from comb
frames, so its requirements are not shown to be achievable. Reusable,
design-free pieces for specfast: the simultaneous column trace fit, a
spectro-perfectionism class with per-fibre R, the linearised
differential RV fit, halo helpers.

## 2026-11-24: Iodine information content and modelling tolerances (testbed branch iodinfo)

Test-bed branch `iodinfo` (private test-bed repo, commit 3ca5715).
Synthetic, noise-free, linear response, one trace: all 23 iodine orders
(503-620 nm, 2048 px), specfast's forward model and the PR #7 template
code, NIST 2018-08 iodine scan, B-star LSF widths, D(p) fixed. Templates:
Kurucz solar atlas, and a K-dwarf proxy (solar depths x1.85). Flat S/N,
no blaze or read noise; BERV averaged over +/-25 km/s.

**Cramer-Rao bound on the exposure RV, per trace (m/s; S/N 100 / 200):**

| Model family | Sun | K dwarf |
|---|---|---|
| Only v free (photon limit) | 1.78 / 0.89 | 1.19 / 0.60 |
| (c) LSF known, wavelength per order | 2.07 / 1.04 | 1.57 / 0.79 |
| (b) LSF smooth across orders, per-exposure h3; any N | 2.24-2.27 / 1.12-1.13 | 1.79-1.81 / 0.90-0.91 |
| (d) as (b), template inferred, N = 30 / 100 / 300 | 2.41 / 2.29 / 2.25 (S/N 100) | 1.93 / 1.83 / 1.81 |
| (a) legacy chunk LSF (sigma, h3, h4) | 2.67 / 1.34 | 2.18 / 1.09 |
| (a) legacy chunk sum of Gaussians | 2.98 / 1.49 | 2.45 / 1.23 |

- The LSF-velocity degeneracy breaks: symmetric LSF terms cost nothing
  once shared across orders; only a per-exposure mean h3 couples to v
  (r -0.32), costing 8% (Sun) to 14% (K dwarf) in sigma. Pooling beyond
  N = 3 adds nothing: 23 orders of iodine already pin the shape.
- Inferring the template costs < 10% more by N ~ 30 with a BERV spread of
  >= +/-5 km/s; within 5% of the known template by N ~ 100.
- Legacy chunk fitting costs 30-45% in sigma: real but not a floor.
- Iodine's information is not the limit: everything but v known is only
  1.2-1.3x better than (b). More orders or bluer light would gain more.

**Sensitivity (bias at plausible error sizes; Sun):**

| Rank | Error | Bias, m/s | Tolerance for 1 m/s / 30 cm/s / 10 cm/s |
|---|---|---|---|
| 1 | LSF h3 change per exposure, 0.01 (if not fitted) | 17.2 | 6e-4 / 1.7e-4 / 6e-5; zero if fitted per exposure |
| 2 | h3 change across orders, 0.01 | 5.1 | 2e-3 / 6e-4 / 2e-4; zero if fitted |
| 3 | Model grid 0.25 km/s with the raw NIST scan | 0.69 | needs ~0.05 km/s grid (or a pre-smoothed atlas) |
| 4 | Template line depths 1% | 0.42-0.46 | 2% / 0.7% / 0.2%; zero with an inferred template |
| 5 | D(p) error, 0.01 px | 0.33 | 0.03 / 0.009 / 0.003 px |
| 6 | Iodine per-feature depth 1% | 0.25 | 4% / 1.2% / 0.4% |
| 7 | Static LSF shape (h3, h4 0.01; width 1%) | 0.14-0.21 | ~0.006 / 0.002 / 0.0006 |
| 8 | Iodine atlas noise 0.3% per sample | 0.18 | 1.7% / 0.5% / 0.17% |
| 9 | Stitching step 0.02 px | 0.14 | 0.15 / 0.044 / 0.015 px |
| 10 | Micro-tellurics (synthetic: 1 line per 2 A, 0.1-1% deep) | 0.09 | 10x / 3x / 1x this population |
| 13 | Detector dx, 3e-3 px rms per edge | 0.05 | 0.057 / 0.017 / 0.006 px |
| 14 | Cell temperature 1 K | 0.001 | negligible |

- An atlas wavelength-scale error only moves the zero point.
- A telluric correction from an atlas's sub-1% structure (noise and solar
  residuals) would inject up to 1.5 m/s: an upper bound, not a
  measurement.

**Verdict (supports JDE's view).** The 0.5-1 m/s floor of iodine
programmes is a modelling limit, chiefly LSF asymmetry (h3) varying per
exposure and template line-depth errors, not iodine's information
content. Attainable per trace at S/N 200: ~1.1 m/s (Sun-like), ~0.9 m/s
(K dwarf); a season of N = 100 averages to ~0.1 m/s photon-limited.
- 1 m/s: fit a per-exposure h3 shared across orders (the measured T2 h3
  jump of 0.008 would otherwise cost ~14 m/s).
- 30 cm/s: also an inferred template, D(p) to 0.01 px, a model grid
  finer than 0.25 km/s, iodine depths to ~1%, static LSF shape pooled to
  ~0.002, stitching to 0.04 px.
- 10 cm/s: at least six terms each held to ~5 cm/s, several of them (D,
  detector dx, static LSF, atlas depths) needing external calibration
  that iodine data alone cannot supply. Not impossible, but not from
  iodine data alone.

Caveats: synthetic and noise-free, one trace, Gaussian LSF as truth,
scaled-solar K dwarf, iodine atlas exactly known in (d). The 0.25 km/s
grid artefact should be checked on real data before sub-30 cm/s work.

## 2026-11-25: specfast joint model: the iodine gauge, 51 Peg, the port deficit, and iodine depth vs time (PR #10, 92c6a80)

**Gauge (`iodine.gauge: template`) changes nothing measurable on tau Cet:**
- Every metric is within ±0.02 m/s of the ungauged joint run (ML excess
  2.29 -> 2.29).
- Convergence still plateaus at about 1.35 m/s of offset change per
  sweep, so the drift is not along the iodine-correction/template
  direction.
- Untested guess: per-order zero points vs template shift under the
  modify-mode prior.

**The learned iodine correction is essential.** Switching it off (warm
start) raises tau Cet's ML excess to 14.2 m/s (+11.9 [10.1, 12.9]) and
chi2 by 18%. The atlas's optical-depth errors (~0.02) then go into the
modify-mode template as ~10 m/s errors that follow BERV.

**51 Peg (17 frames, 2017, 9.3 km/s BERV range):**

| Run | K (m/s) | rms (m/s) | BERV slope (m/s per km/s) |
|---|---|---|---|
| test-bed copy (v5eq) | 56.1 ± 1.3 | 3.4 | +0.3 |
| joint, own iodine correction | 57.3 ± 3.6 | 10.0 | +3.2 |
| joint, correction off | 58.1 ± 7.3 | 18.0 | +5.8 |
| joint, fixed template | 57.2 ± 1.9 | 5.1 | 0.0 |
| joint, modify template + tau Cet's correction frozen | 56.4 ± 1.5 | 4.6 | +0.2 |

- Carrying the correction over from a star with wide BERV coverage
  removes the BERV trend.
- This supports one observatory-frame correction shared by all targets
  (DESIGN, 03af581). A multi-star fit (M1) is next: 4 standards plus
  3 B stars, ~750 frames.

**Port deficit confirmed.** specfast's copy of the chain (v5eq) vs the
test bed's own x2-0.4 fits, identical exposures:
- ML excess +0.36 [0.14, 0.56] m/s, and +0.70 [0.31, 1.35] in 2020+.
- wrms +0.29 [0.15, 0.42].
- The same without timing (+0.34).

Where it comes from:
- specfast drops more traces (1968 test-bed-only vs 412 specfast-only),
  not because of the count floor.
- The per-(exposure, telescope) difference in 2020+ is 0.6 m/s for T1,
  T2 and T4 but **2.35 m/s for T3**.
- Per-order mean offsets reach ±12-16 m/s in 2020+ (orders 9, 10, 12).
- Next: atlas interpolation and grid phase on 2020+ T3.

**Water column vs residuals:** r = -0.27 [-0.38, -0.18] over all eras
(2016 -0.57, 2018-19 -0.37, 2020+ -0.05), about 0 within nights. This
may be seasonal confounding (water vs BERV season); it is not shown to
be a cause.

**Iodine depth falls with the cell temperature since 2020 (tau Cet).**
The per-exposure iodine scale k, normalised by its (telescope, order)
median, by period:

| 2016 | 2017 | 2018-19 | 2020 | 2024 | 2025 | 2026 |
|---|---|---|---|---|---|---|
| 1.03 | 1.00 | 1.04 | 0.97 | 0.94 | 0.925 | 0.92 |

- **The cell temperature is a real reading, recorded in 0.1 C steps.**
  The setpoint is always 55.0. The reading is 55.0 ± 0.1 C through
  2022, so the cell held its setpoint until then.
  - In 2024 it reads 54.8-54.9, in 2025 54.6-54.9 (mostly 54.7-54.8),
    and in 2026 54.6-54.8.
  - The cell has drifted 0.2-0.4 C below its setpoint since sometime
    in 2023-24. There are almost no tau Cet frames in 2021-23.
- Within 2020+, k tracks the temperature (r 0.85, 0.17 per K).
- The temperature does not explain all of the decline. 2020 is
  slightly warm (55.1) but already has k 0.97, compared with 1.04 in
  2018-19 at 55.0. So there is probably a slow decline in addition to
  the temperature effect.
- **The independent iodine-cell PT100 does not measure the cell
  itself.** It read 27-31 C, so it sat on the housing or mount, not at
  the cell's 55 C. It is cell-related only until it lost contact in
  2023-06.
  - Yearly means: 2016-18 27.5-28.0, 2019 28.5, 2020 30.4, 2021 29.7,
    2022 26.8.
  - The warm housing in 2020 coincides with the cell reading 55.1. The
    later cold period coincides with the cell reading below its
    setpoint (the room/bench probe is ~23 C in 2024-26).
  - Suggestion (not tested): the cell's control loop does not fully
    reject ambient temperature, so the cell follows the room by
    roughly 0.1-0.4 C.
- The absolute median k is 0.934: the NIST atlas is 5-7% too deep.
- k could also absorb LSF-width changes; the B-star test in the M1
  follow-up below rules that out.
- Earlier: the cell temperature does not correlate with the nightly RV
  residuals, so the fitted k absorbs the depth change.

### Follow-up: one iodine correction shared by all targets (M1; PR #10, 1ac0f54)

The joint model now takes a list of targets. The learned iodine
correction is solved once per order from every target's normal
equations, and each target keeps its own template and zero points.

**Synthetic test:** two stars with different BERV, plus a featureless
star, observed through a wrong iodine atlas. The learned correction
recovers the injected error (r 0.885) and the RVs are photon-limited.

**M1 data:** 428 frames from 2017 on, chi2r-weighted:
- tau Cet, sigma Dra and HD 122064 (up to 150 each);
- 51 Peg (17);
- 6 B stars (25 each, featureless).

2016 is excluded because sigma Dra's 2016-02 frames fit at chi2r 24.

Results:
- **Who constrains the shared correction.** Information shares: B
  stars 0.39, tau Cet 0.35, sigma Dra 0.22, HD 122064 0.03, 51 Peg
  0.01. The multi-star correction agrees with the tau-Cet-only one at
  median r 0.78 over orders (red orders 21-23 ~0.37).
- **51 Peg's BERV trend is gone with its own adjusted template:**
  slope -0.02 m/s per km/s, K 56.1 ± 1.7, rms 4.7. Learned on 51 Peg
  alone it was +3.2 and 57.3 ± 3.6.
- **The gauge is unnecessary with several targets:** gauge on vs off
  gives r 0.999 between corrections and a tau Cet excess change of
  -0.01.
- **tau Cet's excess does not move:** 2.40 -> 2.34, d -0.06 [-0.34,
  +0.25], 97 exposures, 2017+. The shared correction fixes
  short-baseline stars, not the ~1.4 m/s per-exposure term. The
  convergence plateau (offset increments of a few m/s per sweep) also
  remains.

**The iodine-depth drop since 2024 is the cell.** All B-star frames
from 2022 on, with the correction fixed and the depth k free per
exposure:

| Year | 2022 | 2023 | 2024 | 2025 | 2026 |
|---|---|---|---|---|---|
| B stars | 1.006 | 1.017 | 0.949 | 0.921 | 0.912 |
| tau Cet | 0.996 | - | 0.931 | 0.921 | 0.916 |

- The B stars have no stellar lines, yet they show the same 8-9% drop.
- Within 2020+, k follows the cell temperature: B stars r 0.88,
  0.22 per K; tau Cet r 0.84, 0.21 per K.
- An LSF-width change would not follow the cell temperature within an
  era. The cause is the cell running ~0.3 C cold.
- In 2017-23 k is flat at 0.98-1.02 for every star.

**The 2020+ T3 port deficit is the iodine grid.** specfast's copy of
the chain vs the test bed on 2020+ T3 (32 exposures):

| Variant | per-exposure difference, robust sd (m/s) |
|---|---|
| base | 2.11 |
| atlas interpolated in transmission | 1.34 |
| grid shifted by half a step | 1.12 |
| both | 0.93 |

- The worst orders fall from 17-22 to 4-6 m/s.
- A half-step shift of the 0.25 km/s grid moving per-exposure
  velocities by 1-2 m/s means **the grid undersamples the iodine.**
  This violates DESIGN's < 0.1 m/s per exposure convergence
  requirement. specfast needs a finer grid, or a sampling-invariant
  atlas representation, before the port comparison means anything.

**Fix: average the iodine over each grid cell (PR #10, 322e50a).**
- Cause: the NIST atlas was point-sampled at the grid nodes, and its
  lines are narrower than 0.25 km/s.
  - A half-step phase changes the iodine factor by up to 5% and a
    block's velocity by 10-15 m/s.
  - Point sampling at 0.0625 km/s still leaves ~0.9 m/s per block.
    That is why grid refinement alone had appeared converged.
- `iodine.supersample: n` averages the transmission over n sub-samples
  per cell.
- Grid-phase test (phase 0 vs 0.5) on tau Cet 2018+, 393
  exposure-telescopes. Robust sd of the per-(exposure, telescope)
  difference:

| Setting | per exposure-telescope (m/s) | per block (m/s) |
|---|---|---|
| 0.25 km/s, point-sampled (old default) | 2.05 | 4.3 |
| 0.25 km/s, supersample 4 | 0.14 | 0.72 |
| 0.125 km/s, supersample 4 (adopted) | **0.068** | 0.27 |

  The adopted setting meets the < 0.1 m/s requirement at ~2x the CPU.
- **The shared correction saturates at a few hundred frames.** Using
  the 219 highest-S/N frames instead of M1's 428 gives the same
  correction (r 0.999, difference 5% of its rms). Fewer frames do cost
  the per-star templates: tau Cet's excess +0.28 [+0.12, +0.43], and
  51 Peg K 60.7 with BERV slope +1.1. More data is for the templates,
  not the shared term.
- **The port deficit closes over all eras** with the adopted setting.
  specfast's copy of the chain, paired on identical exposures:
  - vs its old point-sampled self: ML excess -0.30 [-0.52, -0.11],
    wrms -0.20 [-0.32, -0.08]. The aliasing was costing real precision.
  - vs the test bed: ML excess +0.04 [-0.22, +0.29] (was +0.35); tau
    Cet's ML excess is 1.75 m/s, the same as the test bed's.
  - **Still worse in 2020+:** +0.65 [+0.24, +1.39], wrms +0.36. The T3
    outlier is gone (per-exposure difference 1.0 m/s, like T1/T2).
  - **Explained: 2020+, paired vs the test bed** (118 exposures, 58
    nights):

    | Switch | ML excess d | wrms d |
    |---|---|---|
    | base (interpolation in optical depth) | +0.65 [+0.24, +1.39] | +0.36 |
    | + common traces only | +0.55 | +0.32 |
    | + interpolation in transmission | +0.37 [+0.04, +0.90] | +0.06 |
    | + both | **+0.07 [-0.18, +0.41]** | +0.03 |

    - Calibration inputs were already identical.
    - Interpolating the atlas linearly in optical depth vs in
      transmission halves the per-trace difference (4.8 -> 2.5 m/s).
      It accounts for most of the wrms and about half of the excess.
    - The trace gates account for the rest. Restricting the test bed
      to the common traces raises its own 2020+ excess, 1.39 -> 1.66.
  - **Why the interpolation choice matters:** the NIST atlas is
    sampled every 0.227 km/s, about the width of a line core. So
    linear interpolation in optical depth and in transmission differ
    at the percent level in the cores, at any model grid. Neither is
    exact: the atlas is under-resolved for linear interpolation.
  - **Linear in transmission is the right choice (c7d2bef, all 371 tau
    Cet frames, phase-invariant grid).**

    | Interpolation | chi2/ndata | median chi2r | median iodine k |
    |---|---|---|---|
    | linear in optical depth | 6.587 | 4.632 | 0.935 |
    | linear in transmission | 6.381 | 4.474 | 1.001 |
    | cubic spline in optical depth | 13.207 | 7.234 | 0.956 |

    - The cubic spline sharpens the line cores and doubles chi2. The
      NIST samples behave like bin averages, not point samples of a
      band-limited function, so a band-limited interpolant through them
      is the wrong reconstruction. Linear in transmission is close to
      preserving the bin averages.
    - With transmission, k is 1.00: the "NIST is 5-7% too deep" seen
      with optical-depth interpolation was partly that interpolation.
    - Paired tau Cet, timing from 2018:

      | Comparison | ML excess d | wrms d |
      |---|---|---|
      | optical depth -> transmission, all (326 exp, 195 nights) | -0.13 [-0.29, +0.07] | -0.14 [-0.24, -0.03] |
      | optical depth -> transmission, 2020+ | -0.49 [-0.96, -0.22] | -0.30 [-0.44, -0.16] |
      | transmission -> cubic, all | +3.50 [+2.78, +4.26] | |
      | test bed v5 -> specfast v5eq (transmission), all | **-0.09 [-0.21, +0.04]** | -0.06 [-0.13, +0.02] |
      | same, 2020+ | +0.16 [-0.09, +0.61] | |

    - **The v5eq port is closed:** specfast matches or slightly beats
      the test bed in every era. Its tau Cet ML excess is 1.62 m/s.
    - **The interpolation choice alone moves RVs by 0.71 m/s per
      (exposure, telescope), and 0.76 m/s in the part common to all
      telescopes** (258 exposures). An iodine-model error is shared by
      every telescope, so this is a candidate contributor to the
      unexplained common per-exposure term. Whether the learned
      correction (M1) absorbs it is running.
- **The multi-star joint model is unchanged by the grid fix**
  (tau Cet 0.00 [-0.05, +0.05]).
  - The aliasing is a static observed-frame error, and the learned
    iodine correction and depth absorb it: the correction moves (r
    0.969 vs before) while the RVs do not.
  - The v5-equivalent chain has no learned correction, so the error
    leaks into its velocities through each exposure's wavelength shift.
  - On the 97-exposure subset, the joint model still does not beat the
    v5-equivalent chain: +0.57 [-0.28, +1.62] m/s.
  - 51 Peg: K 56.0 ± 1.6, BERV slope +0.12.
- **The multi-star joint model with transmission interpolation**
  (`sf_m1_g0125ss4_tinterp`, 5 sweeps, still not converged: dv_p95 2.2):
  - tau Cet vs M1 at the grid fix: -0.07 [-0.18, +0.04]. vs v5eq with
    transmission (97 exposures): +0.64 [-0.20, +1.62]. The joint model
    still does not beat v5eq.
  - **The learned correction absorbs about half of the interpolation
    sensitivity for tau Cet:** per (exposure, telescope) and
    telescope-common robust sd 0.34 / 0.34 m/s (v5eq: 0.71 / 0.76). The
    correction itself moves by 0.009 rms, about 40% of its size. Absorption
    is weaker for sigma Dra (1.25 / 1.49) and 51 Peg (1.22).
  - So an iodine-model error of this kind is not removed by learning the
    correction; at most half of it is. The model of the iodine must be
    right in the first place, not learned around.
- **Water column** correlates with the joint model's level-1 residual (r
  -0.27 [-0.38, -0.18]) and with joint minus v5eq (-0.24). It may be
  seasonal; not yet separated from season.
- **Not done:** single-component ablations of the joint model (LSF,
  wavelength, telluric, CTI, BERV function, illumination kernel, infer
  mode). The convergence plateau (per-order zero-point increments of
  1.3-4.6 m/s per sweep in every joint and M1 run) is unresolved; a
  trade between the per-order zero point and a template shift is the
  working guess, untested.
- **The test bed's sampling (testbed branch i2super, 72386b6): the
  representation error is real but is not the 1.4 m/s term.**
  - Half-step grid-phase shift, tau Cet, 868 exposure-telescopes, robust
    sd per exposure-telescope / telescope-common, m/s:

    | Setting | per exp-tel | telescope-common |
    |---|---|---|
    | 0.25 km/s point-sampled (production) | 0.94 | 0.57 |
    | 0.25, iodine cell-averaged x4 | 0.33 | 0.23 |
    | 0.125, iodine cell-averaged x4 (specfast's setting) | 0.14 | 0.11 |
    | 0.25, iodine and stellar template cell-averaged x4, cubic pixel resampling | **0.03** | **0.03** |

  - The leftover after the iodine fix is the stellar template: DSST's
    native step (0.33 km/s) is coarser than the grid, so point-sampling it
    is phase-sensitive too. Cell-averaging both meets the < 0.1 m/s
    requirement at 0.25 km/s, at 2.5-3.5x the CPU.
  - **The converged model leaves the excess unchanged.** Full frozen v5
    chain (timing from 2018, CTI, breaks, T2 count slope, 100 e- floor),
    all three stars refit, paired: tau Cet 1.80 -> 1.80, +0.00 [-0.07,
    +0.07] m/s, and no era moves significantly (2020+ +0.11 [-0.05,
    +0.43]). sigma Dra all -0.03 [-0.06, +0.00]; 2016 **-0.18 [-0.23,
    -0.11]**. HD 122064 +0.00 [-0.06, +0.06].
  - The ~0.4 m/s rms per-exposure representation error mostly averages
    out within nights or is absorbed by the zero-points. The 1.4 m/s
    common term comes from outside the model-grid representation.
  - Point sampling at 0.0625 km/s is already close to converged in the
    test bed (0.11 / 0.07 m/s from the converged setting), which explains
    the earlier unchanged excess at 0.0625.
  - The half-step phase alone moves the excess by up to 0.1 m/s at the
    old setting, so single-run differences below ~0.1 are not significant
    there.
  - Ledger: baseline `v5_x04_cti_t18f100` (not the overfit `v5_x04_cti`,
    which has timing everywhere and no floor); `v5_x04_cti_i2ss4cs`
    (converged), `v5_x04_cti_i2ss4`, `v5_x04_cti_i2ss4g125`,
    `v5_x04_cti_g0625pt`.

## 2026-11-27: All stars, the test bed's chain as left vs frozen v5 (testbed branch allstars, 1b208d5)

Form A is the test bed as left (pristine checkout, paths only).
Form B is the frozen v5 chain: timing from 2018, CTI, floor 100, frozen
breaks, era zero-points. Both run on x2-0.4. The timing term exists only
for tau Cet, sigma Dra and HD 122064 (no FAU or exposure-meter curves for
the others). 135 targets have frames; scored A on 55 stars, B on 44; 47
targets the test bed never registered were added (configuration only).
Unusable, excluded: HD 16160 (80-110 m/s, cause unknown), HD 219834
(binary?), Procyon (solar atlas), HD 97601, eta Cas A, HD 9407, HD 93148
and the TOIs, HD 161797 and HD 95128 (excess moves without wrms).

- **ML nightly excess, A -> B, all eras:** tau Cet 2.51 -> **1.80
  [1.4, 2.2]**; sigma Dra 7.22 -> 3.00; HD 122064 5.00 -> 3.62; iota Per
  4.45 -> 2.85; HD 62613 4.72 -> 3.30; o2 Eri 4.86 -> 4.19; rho CrB 6.48 ->
  4.52; HD 127334 2.22 -> 2.02; HD 84737 1.59 -> 1.36. Quiet stars without
  timing (HD 48682, HD 34411, HD 55575) are unchanged at 2.6-2.8.
- **Paired chain effect (B - A, x04):** tau Cet -0.71 [-1.26, -0.15]
  (2018-19 -1.14); sigma Dra -4.26; HD 122064 -1.41. Most of the gain is
  in 2018-19. **B is worse than A in 2017** for tau Cet (0.27 -> 1.85) and
  HD 62613 (+1.90), and for HD 62613 also in 2018-19 and 2020+.
- **Paired extraction effect (x04 - original):** tau Cet none (A -0.01, B
  -0.06). sigma Dra B +0.37, all in 2016 (+0.86); HD 122064 B +0.94 (2016
  +1.21). **The test bed's unmodified code shows the same 2016 shift** (sigma
  Dra +0.89 [+0.17, +1.48]), so the 2016 deficit is the extraction, not
  our corrections. HD 62613 is better on x04 (-0.37).
- **Planet K recovered** (B / A vs literature): 51 Peg b 55.3 / 55.7
  (55.9); 55 Cnc b 71.8 / 71.4 (71.4), e 6.3 / 6.8 (6.0), f 5.2 / 2.9
  (5.1); rho CrB b 67.8 / 64.5 (67.4); HD 217107 b 139.7 / 139.6 (140).
  Periods longer than 1.5x the span are fitted as a quadratic trend.
- **A nightly term shared between stars exists, but it is not most of
  tau Cet's excess.** Random-night-effect model over 44 stars, form B,
  shuffled-night null: all-telescope shared term 0.84 [0.50, 1.10] m/s
  (null 95th percentile 0.61); same-telescope 1.14 [1.0, 1.3]. It
  survives a 30-day running-mean removal (0.81). By era: 2016 2.3
  (provisional), 2017 below 0.8, 2018-19 0.7-1.0. tau Cet's nightly
  residual vs the mean of other stars that night: covariance +0.15
  (null [-0.76, +0.71]), +0.46 detrended, so at most ~0.7 m/s of tau
  Cet's excess is shared with other stars; the rest is per star or per
  pointing. The shared term correlates weakly with enclosure humidity
  (r -0.14 / -0.18, p < 0.002; about 80 covariates tested, only this
  survives); not with iodine-cell, bench, CCD temperature or pressure.
  This supersedes the thermal study's "no shared term".
- Ledger: `as_testbed_x04`, `as_testbed_orig`, `as_v5_x04`, `as_v5_orig`
  (renamed from the agent's ids to avoid clashing with the overfit runs).
  Flagged stars carry "FLAGGED unusable" in notes.

## 2026-11-27: Independent review (read-only, a second model)

A reviewer read FINDINGS, DESIGN, the ledger and the code review and
spot-checked numbers in the result files. Its new results are not yet
reproduced by us; they set the next experiments.

- **tau Cet's excess is coherent over days, not random night to
  night.** Nightly-residual covariance vs lag (excess variance 3.14
  m/s^2): <= 1.5 d +3.36 +/- 0.62; 1.5-4.5 d +1.72 +/- 0.37; 4.5-15 d
  +0.04 +/- 0.20. The noise-only simulation gives +0.18 at the shortest
  lag. At short lag the covariance is positive only for |dBERV| < 1.5
  km/s. The full e2esim shows the same lag structure (its error is a
  function of BERV) but repeats across years at equal BERV far more than
  the data do (same-BERV cross-season covariance +3.4 simulated vs +0.66
  real). The "already full at a 1-day lag" statement in the diagnosis
  section predates v5 and is stale.
- **The excess falls by era:** 2017 2.2, 2018-19 1.74, 2020+ 1.31 m/s.
  The "1.4 m/s unexplained" is an era average and uses a simulation whose
  template mismatch is known to be inflated; for 2020+ about 0.9 is left.
- **A 2016 drift is shared by sigma Dra and HD 122064** (-2.5 to -4.9 m/s
  in 2016-05..06, at the enclosure set-point step). The thermal study's
  +/-15-day running median removed it. tau Cet vs sigma Dra stays null.
- **The formal errors overstate within-night scatter by ~20%**
  (within-night chi2r 0.65), so "within-night excess 0" is censored; the
  excess runs 2.00 -> 1.48 as the error scale goes x0.85 -> x1.18.
- **Weaker than stated:** "tellurics ruled out" (a linear test against a
  noisy proxy; the 0.995 mask lowered common excess 2.61 -> 2.21 at L0 and
  was never rerun under v5; a crude dry/wet split of the spectral water
  column gives 1.32 vs 2.07, unverified); the night-block bootstrap
  assumes independent nights, so CIs are too narrow given multi-day
  coherence (use blocks of a week or more); several pre-protocol
  conclusions were scored on nightly rms; the photon floor is quoted
  three ways.
- **Missing control:** the per-order common nightly scatter of 8-10 m/s
  divided by sqrt(23) is 1.7-2.1 m/s, the size of the excess. Untested:
  whether the excess is just the average of order-specific errors.
- **Ranked next experiments:** (1) order-split covariance (interleaved
  halves, blue vs red); (2) lag and BERV covariance on all stars: does the
  coherence time scale as 1/(dBERV/dt)?; (3) paired v5 rerun with
  stricter telluric masks (0.995, clean-model mask, orders 18-20 dropped),
  scored on ML excess and lag-1 covariance, plus calibrated PWV; (4)
  simulation variants that reproduce strong short-lag and weak
  annual-repeat covariance; (5) the same simulation for sigma Dra; (6) a
  2016-04 zero-point for sigma Dra and HD 122064.
- Recommended stopping: 2016 extraction forensics, more per-exposure LSF
  kernels, per-telescope break tuning, atlas work, G-CLEF extraction-mode
  simulations; fix the joint model's convergence before adding physics.
- **PI answers (2026-11-27):** there is no ADC. Atmospheric pressure may
  be in the FITS headers and is in the nightly logs; spectrograph pressure
  is in both. Spectrograph focus was never intentionally changed. Hour
  angle and B-star cadence are to be read from the data. External RVs for
  2017-19 probably exist (archive search running). An on-sky alternating
  two-standard test is approved in principle, about a month from
  resuming observing. Calibrated CAMAL PWV is not readily available; the
  route is to rerun the CAMAL team's public reduction code on the archived
  raw images (running).

## 2026-11-27: Structure of the excess: order split, lag vs BERV, stricter masks (testbed branch structure, eae31db)

The structure rerun of the frozen v5 chain reproduces the allstars tau
Cet series exactly (1.80; maximum difference 0 m/s on 352 exposures).

- **tau Cet's excess is mostly order-specific.** Nightly residuals from
  two order halves (odd/even; blue = orders 1-9 vs red = 10-23, equal
  information) share only 0.37 [-0.26, 0.80] and 0.21 [-0.53, 0.72] of
  the full excess variance. Each half's excess is 1.86-2.90 m/s, as
  expected for independent order errors (sqrt(2) x 1.80 = 2.55).
- **The other stars' excess is mostly common to all orders:** sigma Dra
  0.94 [0.69, 1.21] (odd/even) and 0.87 (blue/red); HD 122064 0.65-0.79;
  quiet stars HD 127334, HD 55575 0.65-1.06. So their excess is an
  achromatic shift of unknown origin (star, timing or instrument), unlike
  tau Cet's. HD 84737's covariance is 3x its excess squared: its formal
  errors are overstated, so ML excess understates it.
- **The coherence follows BERV, not elapsed time** (22 stars, each
  normalised by its excess variance, 30-day-block CIs, within-star
  permutation null):
  - lag <= 1.5 d +0.70 [0.49, 0.84]; 1.5-4.5 d +0.55; 4.5-15 d +0.22;
    > 45 d -0.07.
  - At 4.5-15 d lag: |dBERV| < 0.7 km/s +0.67 [0.24, 0.89], 0.7-1.5
    +0.34, 1.5-3 +0.07. At <= 4.5 d lag: +0.69 / +0.47 / +0.19 for the
    same |dBERV| bins.
  - Same BERV, lag > 200 d: +0.28 [-0.04, 0.50]; different BERV (> 3
    km/s): -0.12. Repeat across seasons is weak.
  - Coherence time: tau Cet 2.2 d (BERV rate 0.32 km/s/d), sigma Dra 34
    d (0.07; 17 d without 2016), HD 122064 40 d (0.08), HD 143761 1.6 d
    (0.26). Log-log slope of coherence time vs BERV rate over 14 stars
    -1.04 [-1.84, +1.53] (-1 = BERV mismatch, 0 = fixed days); wide.
  - The same picture holds without 2016. tau Cet alone has too few pairs
    in the deciding cells (4.5-15 d, |dBERV| < 0.7: +0.08 [-0.93, +0.86]);
    the pooled result is driven by the slow-BERV stars.
- **Interpretation for tau Cet:** static observed-frame spectral
  structure that the star's lines cross as BERV changes, leaving a
  different error in each order: template mismatch (DSST, already
  suspected in 2016), iodine-model mismatch, or a residual
  detector/wavelength pattern. Not an instrument drift common to all
  orders, not the atmosphere, not a telescope. The weak cross-season
  repeat means the structure is not fixed for all time (era-dependent LSF
  or wavelength, or a template-iodine interaction), which the e2esim
  (+3.4 same-BERV cross-season) does not reproduce.
- **No hour-angle or airmass dependence:** tau Cet split at median |HA|
  +0.01 [-0.74, +0.83], at median airmass +0.31 [-0.41, +1.09]; across 17
  stars no consistent sign. (No ADC on MINERVA.) An iodine B-star frame was
  taken on 199 of tau Cet's 214 dates; on the other 15 the excess is 3.29
  vs 1.69 (-1.60 [-3.13, +0.33]).
- **Stricter telluric masks do not help** (paired, 352 exp / 214 nights):
  0.995 refit +0.12 [-0.13, +0.36], with multi-day coherence rising;
  orders 18-20 dropped -0.07 [-0.21, +0.07]; both -0.04. No independent
  clean telluric model exists in the test bed (its "clean" variant equals
  the production mask); NEID's L2 telluric model is the only candidate.
- **Water (spectral column; frame-name join, 332/352 matched, mid-times
  agree to 0.00 min):** dry vs wet nights 1.40 vs 2.09, +0.69 [-0.11,
  +1.49]; airmass-corrected +0.52; against the +/-15-day local median
  +0.35 [-0.48, +1.12]; variance model g = +0.35 per sd, p = 0.10. A
  floor(MJD) night key drops half the nights and exaggerates the split
  (1.04 vs 1.87). Water stays a weak suspect, not significant.
- **Week-long bootstrap blocks widen CIs 1.05-1.6x.** With 7-day blocks:
  test bed -> v5 on x04 -0.71 [-1.38, +0.04] (no longer significant;
  2018-19 -1.14 [-2.06, +0.09]); no timing -> timing18 -0.61 [-1.09,
  -0.13] (survives; marginal on the original extraction). tau Cet level
  1.80 [1.31, 2.24]. Adopt 7-day blocks for headline comparisons.
- Ledger: `st_split_*`, `st_lagcov`, `st_absha_high`, `st_am_high`,
  `st_blk7`, `st_blk14`, `st_tell0995`, `st_drop1820`,
  `st_tell0995_drop1820`, `st_water_wet_*`.

## 2026-11-27: Instrument history from the project's meeting records

A timeline of ~1200 dated events (private) was compiled from the
project's meeting records. Facts that bear on the RV analysis:

- **Templates were already suspected in 2016:** the Keck DSST
  deconvolution was called the dominant error, adding ~1 m/s scatter
  correlated with the barycentric correction, and Keck-MINERVA template
  mismatch was raised again in 2017. This is the BERV-dependent mismatch
  the independent review points to.
- **No set-point step in 2016-04/05.** The only recorded 2016 enclosure
  set-point change is +2 C in late January (with the slit removed and the
  clock and DATE-OBS conventions fixed then). Candidates for the shared
  2016-05..06 drift: an extraction update (~04-08, older data left on the
  old reduction), exposure-meter-terminated exposures (~04-26), an NTP
  outage (03-29..04-15, +/-20 s), a second instrument's heat load and
  coupling to the vacuum chamber, and 2 C peak-to-peak room cycling.
- **Feed:** no scrambler, double scrambler or agitator was ever
  installed. The fibre assembly fitted at installation (2015-12, poor FRD,
  round-to-octagonal splices) appears to be the feed for the whole data
  set; it was re-polished and re-routed in early 2017 (throughput ~10x,
  telescope balance changed).
- **2017:** fibres re-polished; B-star cadence cut to one per night (B+I2
  frames absent 2017-03..09); a vacuum leak after an April outage with a
  2 px cross-dispersion shift and an IP change that did not recover; CCD
  to -80 C and chiller replaced in September. These explain why 2017
  behaves differently.
- **2018-09 trip** (not 2018-12): iodine cell back after an FTS rescan
  (the NIST 2018-08 atlas), all telescopes recollimated, mirrors cleaned,
  guide units refocused. The 2018-12 trip replaced guide cameras and
  repaired T3.
- **2019-09-18 and 2019-10-20 steps:** a guide-unit race condition fixed
  (one-image lag, wrong fibre position), room HVAC failure with a +1 C
  set-point change, then the iodine stage controller swapped with its home
  reversed.
- **Likely zero-point step not yet in the era list: 2021-05** (outage
  killed the thermal-control PDU; baseline temperatures shifted). Thermal
  control was degraded 2020-06..10 and 2021-05..09, and the room HVAC was
  dead 2023-06..2024-03.
- **The exposure meter was retired in 2021-09**; flux-weighted timing
  after that rests on guide images only.
- Air vs vacuum wavelengths were already flagged in 2016 (cf. the atlas
  air-dispersion finding).

## 2026-11-27: External precise RVs for 2016-2020 (stellar bound in MINERVA's worst era)

Public tables only, no spectra. Night-to-night = rms of nightly-mean
differences < 3 d apart / sqrt(2), not detrended: an upper bound on
star + instrument.

| Source | Star | Nights 2017-19 | Night-to-night 2017-19 (m/s) |
|---|---|---|---|
| HARPS RVBank v2 (Perdelwitz+2024, VizieR J/A+A/683/A125) | tau Cet | 33 | 1.1 |
| APF / HIRES, California Legacy Survey (Rosenthal+2021, J/ApJS/255/8) | tau Cet | 83 / 43 | 1.8 / 1.5 |
| same | sigma Dra | 154 / 23 | 2.2 / 1.0 (3 pairs) |
| same | HD 122064 | 69 / 4 | 1.7 |
| SONG iodine (Heeren+2023, J/A+A/674/A164) | sigma Dra | 375 | 2.5 |
| CORALIE (ESO reprocessing) | tau Cet | 113 | 2.2 |
| ESPRESSO GTO (Figueira+2025, arXiv 2507.07514) | tau Cet | 50 (2018-22: nightly rms 0.7 over 3.5 yr) | not computed |

- **tau Cet's stellar nightly term in 2017-19 is at most about 1 m/s
  (HARPS), and ESPRESSO's 0.7 m/s nightly rms over 2018-22 bounds it
  further.** With NEID's <= 0.6 for 2023-25, the star cannot supply most
  of MINERVA's 1.75 m/s excess in 2018-19.
- For sigma Dra and HD 122064 the bounds (1.7-2.2 m/s) include the other
  instruments' own floors, so they do not yet separate stellar from
  instrumental.
- Not obtained: ESPRESSO nightly RVs (DACE, manual download); the ESO
  HARPS DRS catalogue holds 69 tau Cet nights 2016-20 without spectra.
- Next: put HARPS / ESPRESSO / APF nightly means on MINERVA's nights and
  test whether MINERVA's nightly residual correlates with them (shared
  stellar signal) on overlapping or adjacent nights.

## 2026-11-27: CAMAL PWV from the CAMAL team's own reduction code (testbed branch camal-orig, 1c0cf56)

This replaces the crude reduction withdrawn on 2026-11-24. We reran the
CAMAL team's public reduction code (the code behind arXiv:1706.01798) on
the archived raw frames. The port to Python 3 is mechanical and scripted:
exact, asserted substitutions on the untouched originals (syntax, library
API moves, paths; upload/email/backup code removed). The algorithm is
unchanged, including a Python 2 dict-order bug that sometimes fits a star
with another star's temperature grid (13 nights, ~0.1 mm; flagged).

- **Coverage:** PWV for 128 of 143 archived nights (2017-05-12 to
  2018-06-09), 90,948 triplets; PWV 0.23-24.6 mm (5/50/95th percentiles
  1.25 / 3.91 / 12.3 mm). Every point carries flags for what had to be
  guessed or repaired: star temperatures from the target list (34
  nights), schedules rebuilt from frame names (56 nights the team never
  reduced), an opt-in fix for truncated triplets or unreadable files (46
  nights), a reseed on one night. 22 nights are entirely unflagged. No
  original output survives, so there is no direct check against the
  team's own numbers.
- **Against GPS:** Kitt Peak (53 nights, 2017): r = 0.45 per sample, 0.63
  for night means; CAMAL reads lower by a median 2.4 mm (Sep-Dec 2017
  -0.8 mm, robust rms 2.0 mm; May-Jul 2017 -3.8 mm, the nights with
  guessed temperatures and monsoon onset). Amado, at the foot of the
  mountain (8 nights): r = 0.70, reads ~4 mm above CAMAL as expected for
  the lower site. Kitt Peak has no 2018 Jan-Jun data.
- **Against our spectral water column:** r = 0.88 (Spearman 0.95; slant
  vs CAMAL x airmass 0.91; night means 0.90), but on only 19 exposures,
  11 nights. The spectral column tracks water after all; the earlier
  r ~ 0.3 was our photometry.
- **Against RV residuals (quick look, frozen v5 on x2-0.4):** 203
  exposures of 7 quiet or slow-orbit stars on 83 CAMAL nights (only 12 of
  tau Cet), 143 star-nights, residuals about each star-season median.
  r(night PWV, nightly residual) = +0.02 [-0.12, +0.15];
  r(PWV, |residual|) = -0.17 [-0.32, -0.02] (marginal; likely leftover orbits/offsets, not evidence that wet nights are better);
  wet-minus-dry excess +0.3 [-11, +12] m/s (useless: season-median
  residuals leave orbits and offsets in). Within nights (28 exposures
  with PWV within 30 min): slope -0.8 m/s per mm, r = -0.19. Night-block
  bootstrap CIs. Not ledgered: not an ML-excess run.

Verdict: CAMAL now exists as a calibrated-in-shape PWV series for
2017-05..2018-06, but its overlap with MINERVA RV exposures is small
(162 of 826 era exposures within 20 min) and the RV test is
underpowered. It neither confirms nor refutes a water effect; the earlier
tau Cet dry/wet split (wet 2.09 vs dry 1.40 m/s, +0.69 [-0.11, +1.49],
spectral column) remains the better-powered test: wetter looks worse, at
p ~ 0.1. The spectral column is
reinstated as a usable water proxy for the full baseline.

## 2026-11-27: Spectrograph thermal state and fibre illumination (testbed branch thermalillum, 9d95c8c)

Neither explains the excess. CIs are 7-day night-block bootstraps with all
stars resampled together; "per sd" means per standard deviation of the
covariate. Responses: exposure, nightly, within-night and order-differential
(odd-even, blue-red) residuals of 16 quiet stars, frozen v5 on x2-0.4.

**Thermal and pressure.** Enclosure logs (2020-2026), PT100 logs
(detector mount, camera, CCD coolant supply/return, optics) and
spectrograph/pump pressure, reduced to 1-minute means; atmospheric
pressure and humidity from headers. No channel is labelled G10.
- Positive control: the cross-dispersion trace centroid follows the
  detector-mount sensor at +0.34 [+0.25, +0.41] px/C (nightly r = +0.70),
  as the 4.4 um/C mount expansion predicts. Sensors and timing are right.
- But the RVs do not follow it: detector mount vs nightly residual
  +0.15 [-0.06, +0.65] m/s/C (tau Cet), +0.18 [-0.09, +0.64] (pooled).
  The iodine lines move with the stellar lines, so the predicted ~10 m/s
  for 0.03 C does not appear in the RVs (<0.02 m/s).
- 2,086 single tests (31 channels x mean / within-exposure change / rate,
  plus header values): 6.2% nominal p<0.05, none past Bonferroni. Joint
  6-PC model with week-wise 10-fold CV: held-out R^2 -0.008 pooled (null
  median -0.009, p = 0.44); tau Cet p = 0.73; order differentials
  p = 0.70-0.93.
- 95% bounds per channel: pooled nightly median 0.32, 90th pct 0.49 m/s;
  tau Cet nightly median 0.56, 90th pct 0.83 m/s.
- Weak leads, none surviving correction: enclosure humidity
  -0.28 [-0.44, -0.13] m/s per sd (same sign as the shared-term finding);
  sigma Dra alone joint p = 0.035 (held-out R^2 ~ 0).
- Wavelength-solution drift is not recoverable from the per-trace fits.

**Fibre illumination / scrambling.** Each telescope's RV minus the mean
of the other telescopes in the same exposure (cancels star, template and
BERV), demeaned per star x telescope x feed era, against per-telescope
illumination diagnostics from the extraction and guiding/seeing/focus/LSF
covariates.
- Real per-telescope effects: profile core excess vs the era profile
  -0.62 [-0.77, -0.50] m/s per sd (same sign on every telescope and star,
  strongest on T3; survives a throughput control); T3 fibre position
  -1.15 [-1.59, -0.77] (a nightly state); relative throughput
  +0.32 [+0.14, +0.49]. Higher throughput goes with less halo and a
  narrower LSF. Guide offset, guide rms, seeing and focus: |effect| <= 0.3,
  mostly consistent with zero, and they do not move the halo.
- Payoff (correction cross-fitted on alternate weeks, paired): tau Cet
  +0.00 [-0.05, +0.05] m/s; sigma Dra -0.05 [-0.16, +0.03]; HD 122064
  -0.05 [-0.17, +0.03]; pooled 16 stars -0.03 [-0.05, -0.00]. The
  per-telescope effects average down across telescopes; a six-term
  correction makes tau Cet worse (+0.23 [+0.00, +0.54]).

Verdict: thermal state is ruled out at the ~0.5 m/s level per channel.
Fibre illumination is real per telescope (fibre alignment and near-field
state, clearest on T3) and argues for a mode scrambler / cladding-mode
stripper on hardware grounds, but it is not the ~1.7 m/s excess.
Humidity remains a weak lead.

## 2026-11-27: Humidity (testbed branch humidity, 632bf62 pre-registration, 0f45659 code)

The vacuum tank is dry, but the fibres and camera see the room air. Sources:
outside RH from the site weather station (2016-02..2026-03, 99% of
exposures), spectrograph-room RH from the clean-room HVAC return air
(integer %, 2019-04..2024-03, 28% of exposures; clock drift fitted),
telescope-enclosure RH from headers. The header spectrograph-humidity
keyword is never filled. Correction to the thermalillum entry: its
"enclosure humidity" is the telescope enclosure 1 sensor, not the
spectrograph room.

- Room RH follows outside within ~1 h (peak r = 0.63) and is 93%
  explained by the outside water content at room temperature: the room
  has no humidity control.
- Seven tests were pre-registered (each needs p < 0.0071). CIs are 7-day
  night-block bootstraps; because humidity varies on months, each was
  also checked against the humidity series shifted by 30-365 d.

| Test | Effect | p (boot) | time-shift p |
|---|---|---|---|
| 16 quiet stars nightly vs 24-h outside RH | -0.23 [-0.39, -0.06] m/s per sd | 0.006 | 0.11 |
| tau Cet nightly vs 24-h outside RH | -0.30 [-0.61, +0.10] | 0.08 | |
| shared nightly term vs 24-h outside RH | r = -0.14 | 7e-4 | 0.01-0.03 |
| 16 quiet stars nightly vs 24-h room RH | -0.56 [-0.84, -0.26]; -1.07 per 10% RH | 1e-4 | 0.10 |
| per-telescope minus other telescopes | all within +-0.10 | 0.97 | |
| per-telescope profile core excess | r = +0.047 | 0.011 (fails) | |
| wet minus dry nightly excess | -0.10 [-0.46, +0.33] | 0.77 | |

- Best single predictor: outside RH at the exposure, -0.38 [-0.54, -0.20]
  m/s per sd (-0.26 per 10% RH, r = -0.11), time-shift p = 0.007; 14 of 15
  stars negative; also within nights. Longer leads are weaker.
- Room RH result is almost all 2019 (402 of 443 nights) and driven by
  tau Cet and sigma Dra; fitted with outside RH, they share it.
- No fibre-specific effect (excluded at ~0.3 m/s per sd); no sign of
  humidity-driven focal-ratio degradation; order differentials null.
- Not simple telluric water: same sign in all BERV terciles, and RH beats a
  slant water proxy when both are fitted.
- tau Cet wet/dry by outside RH: dry 1.68, wet 1.40 m/s, so it does not
  reproduce the spectral-water split (that column tracks slant water and
  room RH, r = 0.75 / 0.69, not outside RH, r = 0.36).
- Payoff (alternate-week cross-fit, paired): outside RH -0.011
  [-0.050, +0.026] m/s pooled, tau Cet -0.02 [-0.13, +0.12], sigma Dra
  -0.15 [-0.27, -0.03]; room RH (2019-24 only) -0.11 [-0.20, -0.00],
  probably one 2019 episode.

Verdict: a real but small common-mode humidity term (more humid, lower RV;
~1% of nightly variance), acting within about an hour on all telescopes
alike. It is not tau Cet's excess. If it matters for G-CLEF it argues for
humidity control around the fibre exit and camera.

## 2026-11-28: Chunk-by-chunk analysis (testbed branch chunks, 6a5762c)

A chunk is one telescope trace x one order (4 x 23 = 92), fixed in the
observer frame; its RV is the residual of the chain's level-1 joint fit
relative to the exposure RV (so it sees only chunk-specific error, not the
part common to all chunks). Base chain reproduces structure's series
exactly. CIs: 7-day night-block bootstrap; selections cross-fitted.

- **Chunk-specific error is a small part of the excess.** Errors
  independent across chunks add 0.30 [0.14, 0.35] (m/s)^2 for tau Cet
  against a chain excess^2 of 3.24 (9%, at most ~0.55 m/s in quadrature);
  1-5% for the other stars. That caps any mask.
- **It is real and shared at the order (wavelength) level.** Every star
  rejects equal chunks (p <= 0.023); split-half rho 0.3-0.65. Orders 17-20
  (Na D, water band) are worst for every star (order 19: 10-29 m/s chunk
  excess). Badness agrees between tau Cet and each solar-type star
  (Spearman +0.29..+0.48 against a ceiling of 0.57-0.75); shuffling traces
  within an order keeps it, so it is wavelength, not detector or fibre.
  HD 122064 (K4V) agrees with no one.
- **Chromatic slope in every star:** nightly RV-vs-wavelength slope excess
  4.9 [2.6, 6.1] m/s per 1000 A for tau Cet, 3.3-6.1 for the others.
- **BERV structure is strong, repeatable and wavelength-located** for
  tau Cet (cross-season Z +34.6; null 95% [-4.8, 5.7]; 75 of 92 chunks at
  q < 0.1) and sigma Dra (+19.4); weak elsewhere. Curves agree across the
  four traces of an order (0.47) and not across orders of one trace
  (-0.03). It does not transfer between stars, and on the same night
  chunk residuals of different stars are uncorrelated. Feature map:
  peaks are not enriched on telluric lines; features that persist under
  both templates include a shallow telluric line at 5077.24 A
  (T = 0.983, just above the 0.98 mask) and the window edges of orders
  19, 20 and 23, where stellar lines cross the fixed window.
- **No out-of-sample payoff** (tau Cet, season split): weight by chunk
  excess +0.00 [-0.08, +0.12]; mask 9 worst +0.14 [-0.04, +0.32];
  spline-correct 9 worst BERV chunks -0.06 [-0.23, +0.14]; mask 9 worst
  BERV chunks +0.04 [-0.11, +0.22]. Transfers between stars null both
  ways. In-sample greedy dropping of 20 chunks gives 1.80 -> 1.15
  (-0.65 [-1.01, -0.27]) but +0.09 [-0.23, +0.48] held out: the size of
  the overfitting trap.
- **NEID template (dsst_cs vs neid_cs):** chain excess 1.79 -> 1.76;
  chunk-specific variance falls ~40% (0.27 -> 0.16) and the chromatic
  slope 5.0 -> 3.1, but the bad chunks stay (per-chunk excess rho 0.88,
  BERV strength rho 0.87, at the reliability ceiling) and ~88% of the
  repeatable BERV structure survives (Z 32.8 -> 28.8). The
  template-dependent part is ~16% of the BERV-curve variance.

Verdict: the bad chunks are fixed in wavelength and common to the G/K
dwarfs, not tau Cet's DSST template; the BERV structure is mostly
template-independent. But chunk-specific error is only ~9% of tau Cet's
excess, so masks and weights cannot recover it; the rest is common to all
chunks (possibly chromatic). The 5077 A line was already inside the 0.995
mask test (structure entry: +0.12, no gain).

## 2026-11-28: NRES rescue, first pass (branch nres, 9b31c79)

LCO's NRES (R ~ 53,000, simultaneous ThAr fibre, 1-m telescopes at four
sites) stopped operating on 2026-08-01; it is specfast's third instrument,
an archival test bed for the no-gas-cell calibration path. Scoping found
that the public BANZAI-NRES pipeline never uses the simultaneous ThAr
fibre (each frame takes the nearest afternoon arc's wavelengths), fits each
arc from scratch as one unweighted 2-D polynomial per fibre, uses a
logg 5.5 PHOENIX template for every dwarf (sometimes misclassified),
uses 21 of 67 orders, and takes each order's CCF maximum without a peak
fit. Its quoted errors do not describe the night-to-night term.

**E0, cleaned archive RVs** (tau Cet, sigma Dra, HD 26965, 2020-2025; 157
spectra; flags fixed in advance: wrong template 6, S/N < 30 8, stale arc
> 3 d 35, calibration failure 24; 96 clean on 51 star-nights; zero-points
per site and science fibre; 7-day block bootstrap):
night-to-night 29.1 [19.1, 35.3] m/s (CPT 18, ELP 34, LSC 24, TLV 37);
within-night 12.2 [8.5, 15.2]; fibre 0 - fibre 2: CPT -51, ELP +156,
LSC -182 m/s.

**E1 + E2 pilot** (tau Cet, LSC 2022, 10 exposures on 5 nights, both
fibres; RVs from the template module in infer mode, wavelengths fixed per
variant). E1: static reference line positions, a low-order per-arc shift
shared by all lit fibres, one dispersion law m*lambda = P(x, m) on the
ThAr fibre and a static offset map per science fibre (0.059 px per line
arc to arc, 1.5-2 m/s per arc). E2: frame-to-frame drift from the ~900
simultaneous ThAr lines (5-6 m/s per 143-s frame), relative to a static
science-vs-arc offset per unit, era and fibre.

| method | night-to-night | paired vs archive | within-night | fibre 0 - 2 |
|---|---|---|---|---|
| archive (BANZAI CCF) | 18.3 | | 10.3 | -153 |
| specfast, BANZAI wavelengths | 14.3 | -4.0 [-5.9, -0.7] | 3.2 | -159 |
| E1 | 13.7 | -4.7 [-15.2, +1.9] | 3.2 | -396 |
| E1 + E2, drift averaged per night | 4.9 | -13.4 [-18.6, -1.0] | 3.2 | -395 |

- Night-to-night: promising (18 -> 5 m/s, paired) but five nights at one
  site; the network go/no-go waits for the full three-star run.
- The fibre split grows, not vanishes, once both fibres are on one
  ThAr-consistent scale: BANZAI's arc solutions are biased by +66 to +230
  m/s depending on fibre and era, which partly cancelled a real ~-395 m/s
  displacement of starlight relative to lamp light. In the pilot, fibre 0
  and fibre 2 were used in different months, so fibre and era are
  confounded; the two-fibre sites can separate them.
- Re-extraction from raw was not needed for the pilot.

**TESS inventory (partial, 2016-01..2020-10 only):** 27,975 public NRES
science exposures, 6,494 matching 443 TOI hosts; 219 targets with >= 5
nights, 59 with >= 10; 5,425 matched exposures have raw frames but no
BANZAI product (mostly 2018-19). Counts are lower bounds.

The archive rate-limited anonymous access mid-download; the full E0-E2
run on all three stars and sites is scripted to resume.

## 2026-11-28: NRES rescue, full run (3 stars, 4 sites)

Same chain as the first pass, now on tau Cet, sigma Dra and HD 26965 at
all four sites. Paired set: 60 E0-clean exposures on 31 star-nights
present in every method. Zero-points per (site, science fibre), one mean
per star (no era breaks), 7-day night-block bootstrap.

| night-to-night rms, m/s | all | CPT | ELP | LSC | TLV |
|---|---|---|---|---|---|
| archive (BANZAI CCF), E0 | 32.3 | 8.3 | 36.6 | 22.6 | 37.4 |
| specfast, BANZAI wavelengths | 19.9 | 12.3 | 32.5 | 9.5 | 16.3 |
| E1 | 60.8 | 15.8 | 24.7 | 132.9 | 15.8 |
| E1 + E2 | 22.5 | 12.1 | 13.0 | 11.4 | 30.6 |
| nights / exposures | 31 / 60 | 4 / 6 | 7 / 13 | 6 / 12 | 14 / 29 |

- **The pilot's 4.9 m/s does not generalise.** Network-wide, specfast
  template matching on BANZAI's own wavelengths beats the archive (-12.4
  [-21.1, -3.0] m/s paired); E1 + E2 does no better than that (-9.8
  [-23.9, +4.7] vs the archive). No site reaches the 10 m/s go
  criterion with confidence; per-site CIs are wide (4-14 nights).
- **Within-night, E1 + E2 is good:** 0.9 m/s at CPT, 3.8 at LSC, 4.3 at
  ELP (archive 3.3 / 8.8 / 4.7). The limit is night-to-night, i.e. the
  wavelength solution from one night to the next, not photon noise or
  the per-exposure drift.
- **E1 alone is unstable** (LSC 133 m/s): the one-scale ThAr solution
  fails on some nights without the simultaneous fibre.
- **The fibre offset is real and stable, not an era artefact:** fibre 0 -
  fibre 2 = -382 [-405, -370] m/s at LSC and +241 [+224, +253] at ELP
  with E1 + E2, opposite signs at the two two-fibre sites, tighter than
  with BANZAI wavelengths (-182, +170). It is a per-(site, fibre)
  constant that a zero-point absorbs; it does not limit precision.
- Era breaks were not fitted; the first pass found BANZAI's arc bias
  changes by era, so a per-era zero-point is the next thing to try, as is
  more stars (the TESS inventory gives 317 targets with >= 5 nights).

TESS inventory, now complete (2016-01..2026-11, token-authenticated
listing): 55,979 public NRES science exposures, 10,557 on 828 TESS
targets (698 TOIs); 317 targets with >= 5 nights, 108 with >= 10, 31
with >= 20. 5,380 matched exposures (mostly 2018-19) have raw frames but
no BANZAI product. 149 targets are matched only by position (<= 5'),
because the 2018-20 archive coordinates are often arcminutes off.

## 2026-11-28: NEID-built template for tau Cet (testbed branch neidtemplate, 99cf2b9)

Template: 48 public NEID L2 HR spectra of tau Cet (extsnr >= 280, one per
night, BERV -27..+18 km/s), telluric-corrected and masked, shifted to rest,
co-added, continuum from DSST on scales > 10 A only, deconvolved by the
width fitted against DSST (relative sigma 0.896 km/s; NEID's nominal LSF
is 1.14, so DSST looks under-deconvolved by ~0.7 km/s in quadrature),
placed on DSST's frame and cell-averaged as in the chain. Co-add vs DSST
0.76% rms (Mg b 2.4%); DSST has a ~0.2 km/s velocity tilt across the band
against NEID's comb wavelengths (absorbed by per-order zero-points).

Frozen v5 on x2-0.4, 352 exposures, 214 nights, paired 7-day block CIs:
- **ML nightly excess: 1.79 -> 1.76 m/s, -0.03 [-0.22, +0.18].** No era
  moves; point-sampled pair the same; dropping Na D changes nothing.
- Lag <= 1.5 d covariance -0.19 [-0.42, +0.03]; BERV-matched and
  cross-season covariances, BERV slope and cubic-in-BERV rms
  (0.46 -> 0.37) all unchanged within CIs.
- **The order split changes:** common/total excess variance rises
  odd/even 0.41 -> 0.69 (+0.29 [+0.02, +0.70]) and blue/red 0.19 -> 0.63
  (+0.44 [+0.01, +1.29]); each half's excess drops while the full excess
  stays. DSST added order-specific errors that average out across orders;
  what remains is closer to achromatic. This weakens the structure
  entry's "tau Cet's excess is order-specific".
- Per-trace fits: lower reduced chi2 on 96% of 19,558 traces (median
  4.51 -> 3.92); Mg b order 11.3 -> 4.2 (a DSST defect).
- **Residual stack** (persistent rms, 1e-3 of continuum, DSST / NEID):
  observer frame 5.2 / 5.4; detector 3.6 / 3.6; stellar 3.6 / 2.5. The
  observer-frame pattern is the same in all four telescopes (between-
  telescope covariance equals within-telescope persistence) and is not on
  the detector (the pixel-wavelength mapping moves 6 km/s per trace, yet
  detector-frame persistence is lower). The template error is the stellar-
  frame part and falls with NEID, mainly in orders 14-20. What remains
  fixed in wavelength points to the iodine model/LSF or telluric residuals;
  its RV impact is not established (residuals are orthogonal to the
  velocity derivative).

Verdict: the stellar template is not what limits tau Cet. NEID fits better
and removes the template's order-specific errors, but the excess is
unchanged at ~1.8 m/s, now closer to achromatic. Together with the chunk
analysis, the remaining excess is common across orders and telescopes.

## 2026-11-28: Stable-line atlas from NEID solar data (specfast branch lineatlas)

> **Caveat added 2026-12-03:** this run held NEID's L1 (per-day) wavelengths
> fixed. Those carry day-to-day local errors at 475-525 nm (FINDINGS
> 2026-12-03, "NEID's day-to-day wavelength changes cause the 475-525 nm
> segment offsets"); results here include that term until rerun with a
> static era map.

Question: are some solar absorption lines individually stable (in both
NEID eras and at low and high activity), and does restricting to or
weighting by them lower RV scatter on the Sun and on tau Ceti?

**Literature first.** Line selection in Sun-like stars typically buys a
factor ~1.5-2 in rms on HARPS alpha Cen B (Dumusque 2018; Cretignier et
al. 2020: uncorrelated lines 0.89 vs ~2.1 m/s; Siegel et al. 2022: 2.67 ->
1.29 m/s) and 44% on the NEID Sun with an aggressive scatter-minimising
selection of 24 of 3830 line/order pairs (Pandey et al. 2026, FLARES,
2.01 -> 1.12 m/s). Activity sensitivity scales inversely with line depth
and with formation temperature (Cretignier 2020; Al Moulla et al. 2022,
2024). Only FLARES publishes a per-line solar table (Zenodo
10.5281/zenodo.20937741, CC BY 4.0); the Geneva and Siegel line tags are
not public. ESPRESSO masks ship with the ESO pipeline; the NEID DRP masks
are not publicly hosted.

**Data.** 120 new NEID solar days, 2021-01 to 2026-11 (two per month,
chosen from archive metadata by frame count and span only; 10 frames
spread over each day), plus the six 40-frame days of the earlier test,
streamed into compact caches (orders m = 154-79). RV-blind cuts: comb
wavelength calibration only (eight "ThAr-only" days sit ~30 m/s off in
NEID's own CCFs as well), S/N >= 150, exposure-meter flux variability
<= 0.27 (clear sky 0.245-0.255) and S/N >= 0.8 x the day's best (clouds),
>= 4 good frames, and NEID's CCF velocities consistent within the day
(robust sd <= 3 m/s; catches feed or instrument glitches such as
2021-10-24 at +150 m/s, independently of any line choice). 767 frames on
77 days remain (25 pre-fire, 52 post-fire). One template per NEID master
wavelength file (pre-fire; post-fire 20201216, 20240902, 20260130 and
20260920 / DRP v1.5.4), per-line zero points per template era plus a
break at 2024-03-01.

**Method.** `specfast.doppler.lbl`: median co-add template per order with
per-frame continua; 17,331 line windows between the template's maxima;
per-line velocity = projection of the residual on dT/dv (Bouchy 2001,
Dumusque 2018, Artigau 2022). Clean lines: NEID telluric model < 1%
anywhere in the window in every frame, measured in >= 90% of frames,
FWHM >= 4 km/s, median per-frame error <= 100 m/s (8,370). Lines combine
per frame with 5-sigma clipping. The robust combination matters: on tau
Ceti a plain weighted mean of all lines gave 2.75 m/s nightly in a first run, because a
few red-order lines (sky emission, tellurics) are off by tens of m/s.
Per line: an unbiased day-to-day excess variance (mean of D^2 - E^2 over
era-centred daily means), on pre-fire, post-fire, low- and high-sunspot
days separately; within-day excess; slopes against the common daily RV
(beta) and the sunspot number. "Universal" stable: excess below the
clean-line median in all four subsets. Cross-fit: alternate days in each
era form two halves; select on one, evaluate on the other, both ways;
2000 day-bootstrap resamples, paired.

**The LBL velocities.** Daily rms 2.11 m/s with all clean lines (NEID DRP
CCF 2.94 on the same days); per exposure the LBL matched the CCF to
0.25 m/s on three clean 2021 days (first test). Within eras the daily RV tracks the sunspot
number (r = 0.48, 2.7 m/s per 100 SN; 2.11 -> 1.85 m/s after regression).

**Per-line statistics.**
- Per-line excess is large and repeatable. The median clean line
  scatters 11 m/s day to day beyond photon noise; 44% have an excess
  above 3 sigma, 22% are consistent with zero. Spearman of per-line excess
  between disjoint day halves 0.78, pre- vs post-fire 0.63, low vs high
  activity 0.76. Universal sets chosen on the two halves share 2,092 lines
  against 869 by chance. **So some lines are "universally" more stable.**
- What predicts stability: depth above all (photon-weighted mean excess
  1475 (m/s)^2 at depth 0.03-0.1, 404 at 0.1-0.2, 143 at 0.2-0.4, 57 at
  0.4-0.6, 38 above 0.6), then width (broader is better) and blending; it
  is higher at 4500-5500 A, rises weakly with excitation potential
  (Spearman +0.13) and does not depend on the Lande factor (atomic data
  from VALD via FLARES, 2,950 matched lines).
- Per-line activity response is not measurable line by line here: beta
  and the sunspot slope are not repeatable between halves (Spearman 0.13,
  0.10). Binned by depth, shallow lines follow the common daily RV less
  (beta 0.62 at depth < 0.1, 0.81 at 0.1-0.2, ~0.9 deeper).
- The universal set (all days) is 3,065 of 8,370 clean lines (37%) but
  carries 81% of the photon weight: the unstable lines are mostly the
  shallow ones that photon weighting already down-weights.

**Payoff (m/s, 95% CIs).**

| | Sun, daily rms (cross-fit, 77 days) | diff vs all | tau Cet, nightly rms (25 nights) | diff vs all |
|---|---|---|---|---|
| all clean lines | 2.01 [1.61, 2.38] | | 0.647 [0.45, 0.81] | |
| universal stable set | 1.96 | -0.05 [-0.15, +0.05] | 0.605 | -0.04 [-0.10, +0.04] |
| lowest-excess 50% | 1.98 | -0.04 [-0.11, +0.03] | 0.610 | -0.04 [-0.10, +0.04] |
| lowest-|beta| 50% | 1.99 | -0.02 [-0.08, +0.05] | 0.621 | -0.03 [-0.07, +0.03] |
| excess-variance weights | 1.99 | -0.022 [-0.042, -0.005] | 0.662 | +0.01 [-0.00, +0.04] |
| FLARES top 24 (40 windows) | 2.21 (all days) | +0.10 [-0.24, +0.51] | 0.965 | +0.32 [+0.04, +0.58] |
| FLARES top 10% (467) | 1.97 (all days) | -0.14 [-0.26, -0.03] | 0.679 | +0.03 [-0.10, +0.17] |
| NEID DRP CCF | 2.94 | | 0.717 | |

tau Ceti uses the solar selection from all solar days (no tau data in the
choice). The FLARES rows on the Sun are not out of sample: FLARES was
selected on 2021-2025 NEID solar data that overlap these days.

- **The stable subset buys 2-7% at most, not significant on either star.**
  Per-line excess is mostly independent between lines, so it averages
  down over thousands of lines (~0.1 m/s), while the 2 m/s daily scatter
  is common to all lines and about half of it tracks solar activity. A
  selection only helps if lines differ in their response to the common
  term, and that response cannot be measured line by line at this S/N.
- Published lists do not transfer cleanly: FLARES's 24 lines are
  photon-limited on tau Ceti and not better on the independent part of
  the solar data; its top 10% helps on the Sun (partly in sample) and not
  on tau Ceti.

**MINERVA.** Every line in 500-620 nm carries its MINERVA order (tau Cet
frame). Per order, the share of stable-line information against tau Cet's
chunk-specific excess (chunk-by-chunk entry): Spearman +0.36 (p 0.09; a
benefit would be negative), stable fraction +0.24 (p 0.27). Stable lines
do not explain MINERVA's bad chunks, consistent with that entry's finding
that chunk-specific error is ~9% of tau Cet's excess.

Verdict: individually stable solar lines exist and are the same in both
eras and at both activity levels, but restricting or weighting to them
does not lower the daily or nightly RV scatter measurably; the remaining
stellar term is common to all lines. For NEID, NRES and G-CLEF the useful
products are the line windows and the robust LBL combination (0.65 m/s
nightly on tau Ceti vs 0.72 for the DRP CCF), not a stable-line mask.

Atlas: `data/neid_solar_line_atlas.csv` (10,265 rows: clean lines and
resolved telluric-flagged lines). Columns: NEID order m; rest vacuum
wavelength in the solar template frame and window edges (A); depth; FWHM
(km/s); blend (1 - lower flanking maximum / continuum); `tell_max` (max
NEID telluric absorption in the window over all solar frames); `clean`;
median per-frame error (m/s); day-to-day excess variance ((m/s)^2,
unbiased, can be negative) on pre-fire, post-fire, low- and high-activity
days and all days, with its standard error; within-day excess variance;
`beta` (slope vs the common daily RV) and the slope vs sunspot number
(m/s per 100), with errors; excitation energy, log gf and Lande factor
where a FLARES line matches within 1 km/s (VALD via Pandey et al. 2026,
CC BY 4.0); MINERVA order (1-23, -1 outside); `stable` (universal set on
all days); `flares_top24`. Species identifications are not included.
Code: `scripts/neid_lbl_cache.py`, `scripts/neid_lbl.py`,
`scripts/neid_lineatlas.py`; ledger rows `la_*`.

## 2026-11-28: Weak lines and collective bias (specfast branch weaklines)

Question (PI): lines that are individually too noisy, or too weak to see in
one frame, could still shift together and bias the velocity in a
time-variable way. Addenda (PI, same day, before results): test it through
theory, i.e. variable blending (a blend component changing depth moves the
centroid by ~ w d s) and a temperature nuisance parameter
(v_line = v_common + a_line dT [+ b_line B]); rule out an instrumental
origin of the atlas's per-line excess first (coordinator: the relative
excess rises to the red with a step near 4500 A); and say what all of it
predicts for tau Ceti with KiwiSpec. Tests and decision rules were
pre-registered in `studies/weaklines/README.md` (39a2fdd; instrumental
addendum 64316d7) before any statistic was computed.

**Literature.** LBL activity response against line depth and formation
height: Dumusque 2018; Cretignier et al. 2020; Al Moulla et al. 2022, 2024;
Siegel et al. 2022. Solar convective blueshift against depth ("third
signature"): Reiners et al. 2016 (IAG atlas; about -500 m/s for lines
shallower than ~0.3, rising toward zero for the deepest); Liebing et al.
2021 for other stars. Disk-averaged temperature from the template's
temperature derivative ("dTemp"): Artigau et al. 2024 (AJ 168), built on the
LBL framework of Artigau et al. 2022. Nothing below is a new estimator
except the group N test and the window-level depth leakage kappa.

**Data and method.** The atlas's 767 NEID solar frames on 77 days, its
templates, cuts and per-era zero points (8,370 clean lines, identical to
the atlas). The 2021 reference coadd searched down to depth 0.002 gives
60,219 windows; those with depth >= 0.03 are exactly the atlas's 17,331.
New per-line measurements (`lbl.line_velocities(depth=True)`): each
window's fractional depth change per frame, the joint (velocity, depth)
velocity, and kappa, the velocity a pure depth change of the window leaks
into its LBL velocity. Group test: per frame, the robust mean velocity of a
bin of lines and of the other clean lines; daily means; ML excess of the
difference beyond photon noise (day and 7-day block bootstraps). The "N
test" fits the excess variance of random subsets of the bin as
c^2 + s^2/N: c does not average down (coherent), s is the independent
per-line part. Null: line-to-bin assignment shuffled. Code:
`scripts/neid_weaklines.py`, `scripts/weaklines_sim.py`,
`scripts/neid_cah_index.py`.

**I. The per-line excess is mostly instrumental and line-local.**
- The step is an order boundary: the relative day-to-day excess is
  0.07-0.16 in every order bluer than m = 134 (<= 4575 A) and 0.35-0.9 in
  orders 133-121 (4607-5070 A), ~0.25-0.3 in 120-104 and 0.3-1.6 redder.
  The within-day relative excess has no step there (0.11 vs 0.13 either
  side) but rises smoothly to the red (0.07 at 4000 A, ~2 at 7700 A).
- So there are two terms: within-day scatter above photon noise that grows
  to the red (a photon-error model or an unmodelled within-day term such as
  weak tellurics or sky; not stellar day-to-day variability), and a
  day-to-day term that starts at one order and is strongest in orders
  133-121. The cached data carry no calibration-source map; a start at one
  order points at the daily wavelength calibration, not the Sun.
- It is not order-wide: removing each order's daily offset (relative to all
  lines) takes out 5% of the photon-weighted per-line excess variance (2%
  of the median), quarter-order segments 18% (14%). Most of the excess is
  line-local, independent between lines, which is why it averages down and
  does not reach the daily RV.
- Orders 121-133 do carry order-coherent daily offsets of ~3.3 m/s (median
  per-order ML excess; 0.6-0.8 m/s elsewhere in the blue and green, 1.9 in
  the red), coherent within the order in the N test (order 126:
  c^2 = 11 [1, 31] (m/s)^2) and uncorrelated with activity. Being relative
  to all lines, removing them leaves the daily RV unchanged (2.18 -> 2.16
  m/s).
- Pre-registered decision (detrend if order offsets carry > 50%): not met.
  The stellar tests ran on raw and on order-detrended residuals; none of
  their conclusions changes.

**1. Coherent groups.** Depth bins: the bin's daily RV minus that of the other
clean lines; ML excess beyond photon noise with day-bootstrap 95% CIs (7-day
blocks give the same); shuffle null = random bins of the same size (100
for depth, 25 for the other properties; the pre-registration said 200, cut
for run time).

| depth | lines | photon weight | excess (m/s) | shuffle 95th pct | coherent c^2 ((m/s)^2) | r with sunspots |
|---|---|---|---|---|---|---|
| 0.03-0.06 | 412 | 0.2% | 3.77 [2.64, 5.00] | 0.67 | 5.0 [-3.1, 17.4] | -0.06 |
| 0.06-0.1 | 736 | 0.5% | 3.16 [1.05, 5.21] | 0.46 | 7.8 [-1.6, 24.6] | -0.31 |
| 0.1-0.2 | 1365 | 2.5% | 2.34 [0.62, 3.88] | 0.35 | 5.3 [-0.0, 15.3] | -0.29 |
| 0.2-0.4 | 1973 | 12.7% | 0.65 [0.40, 0.85] | 0.33 | 0.37 [0.15, 0.64] | -0.04 |
| 0.4-0.6 | 1740 | 27.9% | 0.42 [0.30, 0.52] | 0.30 | 0.14 [0.05, 0.23] | +0.35 [+0.12, +0.56] |
| >= 0.6 | 2144 | 56.2% | 0.60 [0.39, 0.79] | 0.30 | 0.35 [0.14, 0.60] | -0.02 |

- Every depth bin beats all 100 shuffles (p = 0.01, the smallest 100
  shuffles can give; the pre-registered p < 0.0017 could not be reached
  with 100 shuffles, a design slip). The weak bins exceed the null 5-10x:
  lines shallower than 0.2 move day to day relative to the rest by
  2-4 m/s.
- Coherent or independent? The N test puts most of the weak-bin excess in
  the coherent term (c ~ 2.2-2.8 m/s), but with per-line noise of
  20-60 m/s its 95% intervals include zero for depth < 0.2. For depth
  >= 0.2 the coherent part is significant and small (c = 0.4-0.6 m/s).
- Not activity: the weak-bin differences do not track the sunspot number
  (r -0.06 to -0.31, all CIs include zero), CaHK (-0.15 to -0.34), the
  common RV or S/N. The only activity-correlated bin is depth 0.4-0.6
  (sunspots +0.35, CaHK +0.47), in line with the depth dependence of the
  activity response (Cretignier et al. 2020). Order detrending changes
  nothing (weak bins 3.41, 2.96, 2.18 m/s).
- Weight decides: lines shallower than 0.2 carry 3.2% of the photon
  weight, so even fully coherent they move the all-line daily RV by
  0.006 + 0.017 + 0.058 = 0.08 m/s.
- Error quintiles say the same: the best-measured fifth (78% of the
  weight) and the rest differ by 1.3 m/s [0.6, 2.0] day to day (c^2 = 1.8
  [0.4, 4.0]); the worst fifths by 2.4-3.5 m/s.
- Excitation potential, Lande g and blend bins: differences of 0.2-0.7 m/s,
  at the shuffle null (p 0.04-0.8), coherent parts consistent with zero
  except blend 0.15-0.4 (c^2 = 0.12 [0.04, 0.26]). Telluric proximity:
  lines with 0-1% telluric absorption differ by 0.5-0.6 m/s (like the clean
  bins), 1-5% by 1.2 m/s, > 5% by 265 m/s (those lines are in no RV here;
  their shuffle null is not meaningful because its pool contains them).
- Pre-registered decision (depth < 0.1: lower limit of c > 0 and shuffle
  p < 0.0017): not met as written. The weak-line differential is real; its
  coherence is not established at 95%; its weight bounds its effect on
  NEID's RV to <= 0.08 m/s.

**2. Microlines from the deep coadds.** The era coadds reach ~5e-4 per
pixel (median over orders, from the difference of two independent era
coadds), so a 0.5%-deep line is detected at S/N ~30. 5,157 windows with
depth 0.002-0.03 in the reference coadd are resolved, telluric-free and
measured in >= 90% of frames; 5,151 are also found, with depth within a
factor 2, in an independent era coadd (2024 or 2026), so they are real
(median depth 0.0125, 10-90% 0.005-0.026). 1,312 are below 3 sigma in one
frame. As a group they move day to day against the clean lines by
14.3 m/s [12.2, 16.0] (ML excess; 7-day blocks [12.1, 16.1]), nearly all
coherent (c = 14.4 m/s, c^2 [153, 266]); the sub-threshold set by
28 m/s [23, 32] (c = 25). Neither tracks the sunspot number (r = 0.03
[-0.17, +0.27]), CaHK (-0.11), the common RV (-0.02) or S/N (-0.02). A
14 m/s shift of a 1%-deep, 8 km/s-wide line is a flux asymmetry of ~2e-5 of
the continuum, so these velocities are as sensitive to normalisation and
scattered light as to the star. Their photon weight is 0.1% of all
features: they move an all-feature daily RV by 0.016 m/s, and adding them
to the clean lines leaves the daily rms at 2.18 m/s. Decision rule
(contribution > 0.1 m/s): not met.

**A. Variable blending.**
- Line depths respond to activity: the per-line slope of depth against
  sunspot number is repeatable between day halves (Spearman 0.26); lines
  get shallower with activity (median -0.07% per 100 SN).
- Leakage of a depth change into velocity (kappa): median |kappa| 43 m/s per
  unit fractional depth change, 90th percentile 1.5 km/s (blends). For a
  uniform deepening of a window kappa depends only on the heights of the
  window edges (sum h dT/dv is a boundary term), so it captures a
  neighbour's wing, not every blend geometry.
- Prediction vs measurement: regressing the measured per-line velocity
  slopes against sunspots on kappa x (depth slope) gives 0.92 [0.78, 1.06]:
  the predicted leakage is there with the right size and sign, but it is 5%
  of the excess variance of the slopes (0.35 of 7.0 (m/s per 100 SN)^2)
  and 0.4% of the photon-weighted per-line excess variance. Summed over
  lines it moves the daily RV by 0.012 m/s rms. The w d s scale agrees:
  median daily depth change 0.23%, median blend 0.045, s = 3 km/s give
  0.3 m/s per line and ~0.008 m/s after sqrt(N).
- The joint (velocity, depth) fit removes it: daily rms 2.1793 -> 2.1758
  m/s, -0.0035 [-0.0071, -0.0000]; relative excess per depth bin falls by
  3-8%.
- Ca II H (3969.6 A, cached order 154; K is outside the cached orders): the
  core index tracks NEID's CaIIHK at r = 0.96 and the sunspot number at
  0.58. The flux-weighted core centroid (+/- 0.6 A) moves by 6.3 [-3.8,
  +18] km/s per unit core index (r = 0.12), not detected: the 95% upper
  limit is ~23 m/s rms for the Sun's day-to-day activity, against a per-day
  centroid precision of ~66 m/s. The centroid does not follow the H2V/H2R
  asymmetry either (r = -0.17). Whatever the emission core and its
  H-epsilon neighbour (1.6 A away) do to the shape, it is not a measurable
  shift at this S/N, and Ca H carries no RV weight here.

**B. Temperature nuisance parameter.**
- Theory coefficients from PHOENIX-ACES (5700/5800/5900 K, log g 4.5,
  [Fe/H] 0; broadened 2.5 km/s, the best match to the coadd): each window's
  depth response per K and velocity leakage a_T per K (the coadd times
  d ln F/dT, projected on the window's dT/dv). a_T scatters (median |a_T|
  0.34 m/s per K) but averages to -0.018 m/s per K over the
  photon-weighted clean lines: the sqrt(N) cancellation the PI expected.
- The depth route works: per day, the clean lines' depth changes regressed
  on PHOENIX's depth response give a PHOENIX-equivalent dT of 0.71 K rms
  (median error 0.04 K; ML excess 0.71 K) that tracks NEID's CaIIHK at
  r = 0.92, the sunspot number at 0.62 and the daily RV at 0.68. Its own
  velocity leakage (a_T x dT) is 0.013 m/s rms.
- As an activity regressor (slope fitted on one day half, applied to the
  other) it lowers the daily RV rms 2.18 -> 1.62 m/s (-0.56 [-0.90,
  -0.22]), as well as NEID's CaIIHK index (1.66; -0.52 [-0.83, -0.21]) and
  better than the sunspot number (1.93; -0.25 [-0.48, -0.00]). It comes
  from the same spectra and lines as the RV and needs no separate activity
  channel.
- The nuisance fit as specified (v_line = v_c + a_line x(day), a_line from
  theory, x free per day, v_c the corrected RV) does not help:
  convective-blueshift pattern -0.04 [-0.30, +0.22] m/s; PHOENIX a_T 0.000
  [-0.002, +0.001]; both -0.04 [-0.30, +0.22]; cross-fit (variant chosen on
  the other day half) +0.06 [-0.09, +0.28]. With a Lande-g term (2,428
  matched lines) it is worse, +0.25 [+0.08, +0.42]. Pre-registered decision:
  no. The convective pattern is the line-core velocity against PHOENIX (1D,
  no convective shifts): -950 to -1010 m/s at depth 0.07-0.45, rising to
  -635 m/s at 0.85, the third-signature shape (the zero point carries
  PHOENIX's line-list offset; a_line is referenced to the deepest lines).
  FLARES's tabulated wavelengths cannot serve: they sit 10 m/s from our
  template centres with 110 m/s scatter, i.e. they are measured positions,
  not laboratory ones.
- Why the per-line nuisance fails while the dT regression works: activity
  moves strong and weak lines nearly alike (simulated RV response to the
  convective pattern: 231 m/s per unit suppression at KiwiSpec, 222 at NEID,
  for tau Ceti, against a ~370 m/s spread across depths), so separating it
  line by line means extrapolating to the deepest lines, which amplifies
  noise; regressing on a precise external-like index does not.

**C and 3. Simulation: what weak lines can do to MINERVA.** specfast
forward model (`weaklines_sim.py`). Truth: the NEID coadd of the star
(tau Ceti's own NEID template from 129 frames with its own windows; and
the Sun). KiwiSpec: Gaussian LSF bringing it to R ~ 80,000, 1.3 km/s
pixels, 128-pixel chunks, iodine cell (legacy 0.1 nm atlas), per-chunk
velocity, quadratic wavelength, linear continuum and iodine strength
fitted; 365 chunks over 5000-6200 A; photon weights at S/N 150 per pixel
(1.5 m/s per exposure). NEID: no cell, known wavelengths, 0.6 km/s pixels.
Biases are linearised in the mismatch and agree with full non-linear fits
on six chunks to <= 10% (e.g. 15.7 vs 14.4, -6.49 vs -6.57, 20.18 vs
20.18 m/s). BERV -28..+28 km/s; tau Ceti numbers, the Sun in brackets
where it differs.

| scenario | KiwiSpec | NEID |
|---|---|---|
| RV response to a 1 m/s shift of lines of depth < 0.03 / 0.03-0.06 / 0.06-0.1 / 0.1-0.2 | 0.0015 / 0.0036 / 0.0092 / 0.041 | 0.0012 / 0.0028 / 0.0070 / 0.031 |
| same, depth 0.2-0.4 / 0.4-0.6 / >= 0.6 | 0.124 / 0.233 / 0.571 | 0.104 / 0.225 / 0.608 |
| template lacks lines shallower than 0.01 / 0.02 / 0.03 / 0.05 (rms over BERV) | 0.05 / 0.10 / 0.21 / 0.29 | 0.01 / 0.03 / 0.05 / 0.14 |
| template white noise, S/N 300 per NEID pixel (rms over BERV) | 0.16 | 0.11 |
| temperature leakage, per K (Sun) | -0.013 | -0.013 |
| convective-pattern suppression, per unit | 231 [247] | 222 [237] |
| unmodelled tellurics (NEID model, PWV 10.7 mm), masked at 1% / 2% / unmasked (rms over BERV) | 0.23 / 0.42 / 0.95 | 0.19 / 0.23 / 0.51 |

- KiwiSpec leans on weak lines ~30% more than NEID (lower resolution
  blends them into stronger features), but lines shallower than 0.1 carry
  only 1.4% of its velocity information (NEID 1.1%), depth < 0.2 5.5%.
- Measured solar weak-line differentials times the KiwiSpec
  responses: 3.77 x 0.0036 + 3.16 x 0.0092 + 2.34 x 0.041 + 14.3 x 0.0015
  (microlines) = 0.16 m/s if all were coherent and of one sign (NEID 0.12).
  If the term is stellar it scales with activity (tau Ceti ~6x lower,
  ~0.03 m/s); if it is NEID-specific it does not transfer at all.
- Missing weak lines in the template move with BERV: 0.05-0.10 m/s if the
  template lacks lines below 1-2% (about DSST's 0.76% rms disagreement
  with the NEID coadd), 0.2 m/s below 3%, plus 0.16 m/s from template noise
  at S/N 300. This agrees with the NEID-template swap on real data
  (FINDINGS "NEID-built template", -0.03 [-0.22, +0.18] m/s).
- Unmodelled weak tellurics fixed in the observer frame are the largest
  weak-line-type term: 0.2-0.4 m/s rms over BERV at 10.7 mm of water with a
  1-2% mask, plus a 0.25 m/s offset that scales with water; with night-to-
  night water variations of ~50% this is ~0.3-0.5 m/s night to night at
  10.7 mm and about half that at 5-6 mm. It is BERV- and water-dependent,
  hence testable on MINERVA residuals with a calibrated PWV.

**tau Ceti.** NEID's CaIIHK index varies 0.00031 rms night to night for
tau Ceti (25 nights, season-centred) against 0.0020 day to day for the Sun
(77 days, era-centred): tau Ceti's activity signal is ~6x smaller. Scaled
by that: variable-blending leakage ~0.002 m/s, temperature leakage
~0.0015 m/s (dT ~0.1 K), and the activity RV term ~0.2 m/s (the Sun's
activity-correlated 1.5 m/s / 6), which moves KiwiSpec and NEID alike (4%
apart) and is inside NEID's 0.65 m/s nightly tau Ceti scatter. (Our own Ca
II H core index gives a similar rms for both stars, 0.0011 vs 0.0013; for
tau Ceti it is dominated by noise or normalisation at 3970 A, so the
DRP index is used.) Measured directly on the same NEID tau Ceti data
(129 frames, 25 nights, `neid_weaklines_tau.py`, solar PHOENIX
coefficients): dT 0.10 K rms (ML excess 0.09 K, error 0.06 K), r with
CaIIHK 0.75 but r with the nightly RV 0.00; leakage 0.003 m/s; regressing
the nightly RV on dT does not help (0.645 -> 0.658 m/s). tau Ceti's
0.64 m/s nightly NEID scatter is not temperature- or activity-like.

**Verdict.** No: collective weak-line bias is real in the data but cannot be a
material part of MINERVA's 1.5-1.8 m/s. On the Sun, lines shallower than
0.2, and 5,151 microlines seen only in the deep coadds, move relative to
the strong lines by 2-4 m/s (microlines 14 m/s) day to day, far beyond any
shuffle. But the term is not tied to activity, and weak lines carry 1-5% of
the velocity information at both NEID and KiwiSpec resolution, so it moves
the RV by <= 0.08 m/s (NEID) and <= 0.16 m/s (KiwiSpec, simulated, all
coherent), ~0.03 m/s scaled to tau Ceti. Theory says the same for tau
Ceti: variable-blending leakage ~0.002 m/s, temperature leakage 0.003 m/s
(dT measured at 0.10 K), and an activity term of ~0.2 m/s that every
spectrograph shares. The weak-line-type terms that are MINERVA-specific
come from the template and the atmosphere, not the star: weak lines
missing from a DSST-like template (0.05-0.2 m/s, BERV-dependent;
consistent with the real NEID-template swap) and unmodelled weak tellurics
(0.2-0.5 m/s night to night, depending on water and on the mask). In
quadrature these give <= ~0.5 m/s, at most ~10% of the excess variance.
Most of the atlas's per-line excess is instrumental and line-local
(calibration-like, starting at order 133). By-products worth keeping: a
spectral dT index from the same spectra that decorrelates the solar daily
RV as well as CaHK (2.18 -> 1.62 m/s), and the joint (velocity, depth)
fit. Next: the telluric term is the one to test on MINERVA (residuals
against calibrated, time-matched PWV times the simulated BERV pattern).

Results: `work/results/weaklines/` (`full1`-`full3`:
Test 1 by property; `full2`: I, 2, A, B; `sim/`: simulations; `run/`: LBL
measurements). Ledger rows `wl_*`.

## 2026-11-28: Surface-component mixture vs a single temperature shift (specfast branch spotmix)

Question (PI): the Sun is not one temperature. Umbrae are ~3900-4500 K,
penumbrae ~5000-5500 K, and plage and network are slightly hotter, with
suppressed convective blueshift. Is the disk-integrated spectrum, modelled
as a mixture of such components with daily covering fractions, a better
activity-RV correction than the weak-line study's single depth-derived dT
(2.18 -> 1.62 m/s, cross-fitted)? A single dT should fail where component
spectra are non-linear in T, i.e. where molecular features appear only in
umbrae. Tests and decision rules were pre-registered in
`studies/spotmix/README.md` (6f58819) before any fit was run. Code:
`scripts/neid_spotmix.py` (53a09cd).

**Prior work.** Disk-resolved Sun-as-a-star studies find that the solar
activity RV comes mostly from the suppression of convective blueshift in
plage and network. The rotational spot term is small (Meunier et al. 2010;
Haywood et al. 2016; Milbourne et al. 2019; Haywood et al. 2022).
SDO/HMI-NEID comparisons find the same in the low-activity 2021 data
(Ervin et al. 2022). Line-by-line activity responses depend on depth and
formation temperature (Cretignier et al. 2020; Al Moulla et al. 2022,
2024). A disk-averaged temperature from the template's temperature
derivative is the "dTemp" of Artigau et al. 2024. Fitting PHOENIX
components to the depth changes of individual lines, as done here, is a
linearised filling-factor model in the spirit of these works. It is not a
new estimator, and it uses no disk-resolved data.

**Method.**
- Data: the weak-line study's per-line measurements (767 frames, 77 days,
  same cuts, era zero points and daily RV, 2.18 m/s rms).
- Per day, the lines' fractional depth changes are fitted with a free
  uniform depth offset plus sum_k df_k D_lk:
  - df_k is the change of component k's disk fraction, relative to the
    era mean;
  - D_lk is the projection, on line l's depth basis, of template x c_k x
    (S_k/S_q - 1), with S the broadened, continuum-normalised PHOENIX-ACES
    spectra, S_q at 5800 K, and c_k the continuum ratio (0.20 at 5500 A
    for 4300 K, 0.72 for 5400 K).
- Components:
  - U, umbra (4300 K);
  - P, penumbra (5400 K);
  - S, a two-temperature spot (U + P at a 1:4 area ratio);
  - T, the weak-line study's dT basis (identical: r = 0.9999998);
  - E, an empirical "activity spectrum": each line's depth slope against
    NEID's CaIIHK, learnt on the training half only, because 1D models
    cannot represent plage.
- Each df_k series enters the daily RV through a constant effective
  velocity, fitted on one day half and applied to the other (both ways,
  pooled). The theory line-shape leakage is absorbed by that slope; it is
  <= 0.011 m/s rms anyway.
- Ridge priors are 10x the plausible daily range and do not bind.
- Two depth-fit line sets:
  - pre-registered main: resolved, telluric-free lines of any depth
    (17,579, which includes weak and molecular features);
  - clean atlas lines (8,370).
- Validation: NOAA/SWPC daily Solar Region Summaries for every observing
  day (median 470 MSH). From them come the projected, limb-darkened spot
  disk fraction (4.9e-4 rms day to day, era-centred) and a predicted
  rotational spot RV (contrast 0.32, differential rotation).

**Identifiability.**
- Daily fit errors: df_U 1.3e-4 of the disk, df_S 1.7e-4, dT 0.053 K.
- The SRS areas imply umbral changes of only 1.0e-4 rms (umbra = 20% of
  spot area), so an umbra is at best a 1-sigma-per-day signal.
- The bases are not independent. Weighted cosines are S vs T -0.95, P vs
  T -0.98, U vs T -0.61, and U vs P +0.72. To first order, a penumbra or
  spot is a negative temperature shift.

**Cross-fitted daily RV rms (m/s, 77 days).** "vs dT" is the paired
difference against the dT row in the same line set, with a 95%
day-bootstrap CI. The 7-day block bootstrap gives the same intervals to
+/-0.02.

| model | rms, main set | vs dT | rms, clean set | vs dT |
|---|---|---|---|---|
| none | 2.179 | +0.45 [+0.13, +0.76] | 2.179 | +0.53 [+0.20, +0.86] |
| CaHK | 1.658 | -0.07 [-0.22, +0.08] | 1.658 | +0.01 [-0.12, +0.13] |
| sunspot number | 1.934 | +0.20 [-0.02, +0.43] | 1.934 | +0.28 [+0.05, +0.52] |
| **dT (single)** | **1.731** | | **1.650** | |
| E | 2.014 | +0.28 [+0.12, +0.44] | 1.802 | +0.15 [+0.02, +0.27] |
| S (two-temperature spot) | 1.897 | +0.17 [+0.07, +0.25] | 1.715 | +0.07 [+0.01, +0.11] |
| U | 2.110 | +0.38 [+0.16, +0.60] | 1.849 | +0.20 [+0.07, +0.33] |
| S + E | 1.843 | +0.11 [+0.02, +0.19] | 1.679 | +0.03 [-0.03, +0.08] |
| dT + U | 1.660 | -0.07 [-0.23, +0.11] | 1.661 | +0.01 [-0.13, +0.17] |
| U + P + E | 1.655 | -0.08 [-0.23, +0.11] | 1.666 | +0.02 [-0.11, +0.16] |
| best mixture, chosen on training half | 1.660 (dT+U both halves) | -0.07 [-0.24, +0.12] | 1.704 (S+E / dT+U) | +0.06 [-0.09, +0.22] |

- **Pre-registered decision (best mixture vs dT, upper 95% limit < 0):
  not met** in either line set. No single mixture meets it either.
- Notes on the dT row and the main set:
  - The clean-set dT row (1.650) uses the same basis as the weak-line
    study's 1.62. The small gap comes from the line set (lines without a
    finite umbral basis are dropped) and the robust weights. It was not
    pursued.
  - On the main set dT alone is worse (1.73), and adding U brings it back
    to the clean-line dT (1.66). Over 20 random half-splits within eras,
    dT + U beats main-set dT in 95% of splits (median -0.12 m/s). But
    nothing beats clean-set dT. What U absorbs on the main set is the
    weak features' noise, not umbrae (next paragraph).
- Spot-only bases are worse than dT, and the empirical activity spectrum
  is worse than the CaHK index it was learnt from. With 38 training days
  per half, each line's CaHK slope is too noisy.

**Validation: the fitted covering fractions are not spot filling
factors.**
- dT tracks the SRS projected spot fraction at r = 0.41 [0.23, 0.57] and
  CaHK at 0.87.
- The fitted spot fractions run the wrong way:
  - S alone gives df_S of 1.9e-3 rms, 4x the SRS spot changes. It
    correlates with the SRS spot fraction at -0.31 [-0.50, -0.11] and
    with CaHK at -0.74, with a slope of -1.2 against the SRS fraction.
    The fit uses the spot basis as an anti-temperature: the disk gets
    hotter with activity, so the "spot" fraction goes negative.
  - In dT + U, df_U has 1.4e-3 rms (10x its error, 15x the expected
    umbral change) and r = 0.08 [-0.14, +0.28] with spot area.
  - In U + P + E, df_U has r = 0.09 [-0.10, +0.29], and df_P is again
    anti-correlated (-0.28).
- Post hoc, umbra-only features: 712 features (182) whose umbral depth
  response is >= 3 (>= 10) and > 5x their response to a 400 K shift
  (molecular bands and low-excitation lines). Fitted alone, they give an
  umbral fraction with 6.9e-3 (3.5e-3) rms, against 2.5e-4 noise and
  1.0e-4 expected. Their r with spot area is 0.08 [-0.13, +0.31]; with
  CaHK it is 0.24 [0.07, 0.40].
  - Their scatter is the weak-feature systematics that the weak-line study
    found (microlines moving 14 m/s against the strong lines, not tied to
    activity; per-line excess mostly instrumental). That is 30-70x the
    umbral signal. Correlations with S/N are <= 0.16.
- Rotational spot RV from the SRS regions:
  - predicted 0.14 m/s rms day to day, correlating with the daily RV at
    r = 0.17 [-0.07, +0.40];
  - subtracting it (no fit) moves the daily rms 2.18 -> 2.16 m/s (CI of
    the change [-0.06, +0.01]);
  - adding it to dT as a second regressor: 1.644 vs 1.731 m/s for main-set
    dT, i.e. within the clean-set dT.
  - Spots are a minor solar RV term here, as in the disk-resolved studies
    cited above.

**Transfer to other stars.**
- On the Sun the activity signal in line depths is warming (plage and
  network), and 1D PHOENIX captures it as well as anything: dT. The spot
  component is ~1e-3 of the disk, ~2e-4 of the flux, and its specific
  non-linear signature (molecular features) is 1e-4. That is below what
  any line set reaches with NEID's systematics.
- For spot-dominated stars (young or active K and M dwarfs; spot
  fractions of several percent) that signature is 30-100x larger. It
  would rise to or above this floor, and a cool component's
  molecular-band depths would then constrain the spot fraction and
  temperature directly. That is where a mixture should beat dT. It is
  untested here.
- For quiet, plage-dominated Sun-like stars, dT or CaHK is the right
  regressor. For tau Ceti even that does not correlate with the RV
  (weak-line study: dT 0.10 K, r = 0.00).
- Unlike a solar stable-line list, the PHOENIX component bases are
  physics. They can be computed for any template and Teff, so they
  transfer. The empirical activity spectrum E does not: it has to be
  learnt per star from that star's own activity index, and on the Sun even
  77 days are too few to beat the index itself.

**Limitations.**
- The 1D LTE PHOENIX spectra carry no centre-to-limb or magnetic
  broadening, and a sunspot umbra is not a 4300 K dwarf atmosphere. That
  only matters if the umbral signal were detectable.
- The SRS gives total spot area, not the umbra/penumbra split, and no
  plage areas.
- Two days per month do not support FF'-type rotational spot models.

**Verdict.** No: on NEID solar data, covering fractions of surface
components do not beat a single temperature shift. dT, CaHK, dT + U,
U + P + E and the training-chosen mixture all land at 1.65-1.66 m/s
daily, within +/-0.1 m/s of each other. The fitted "spot" fractions do
not track independent spot areas; they are temperature in disguise.
For NEID-solar methods work, the depth-derived dT from the clean lines
remains the simplest activity regressor that comes from the spectra
themselves.

Results: `work/results/spotmix/full/` (results.json, series.npz). SRS
inputs come from a public mirror of the NOAA/SWPC reports. Ledger rows
`sm_*`.

## 2026-11-28: Daytime sky through the frozen v5 chain (testbed branch daysky2)

Question: with a near-perfect template (scattered sunlight against the
solar FTS atlas), does the frozen v5 chain on x2-0.4 reach small scatter?
If so, tau Cet's ~1.7 m/s excess would be its template.

Setup: 4,418 iodine-in daytime frames on 192 days, allstars form B
unchanged except the solar atlas template and a solar barycentric
correction (barycorrpy, Sun target, predictive; equals the geometric
Sun-observer velocity plus the constant gravitational redshift, which the
offsets absorb). rms_max 0.15. A sparse level-1 solver, algebraically
identical (1e-11 m/s), replaces the 15 GB dense one. Photon errors 1.1
m/s per exposure, 0.23 m/s per day. CIs: 7-day block bootstrap.

| series | days | day-to-day rms | within-day rms |
|---|---|---|---|
| frozen chain, unclipped | 194 | 51.3 [12.1, 87.4] | 12.7 |
| after a 5-sigma robust clean (35 exp, 3 days; not part of the chain) | 190 | **10.6 [8.8, 12.4]** | **4.4 [3.9, 5.0]** |

- **The daytime sky stays at ~10 m/s.** By era 10.2 / 9.9 / 7.6 m/s
  (2016 / 2017 / 2018-19); all four telescopes agree (e.g. 8.1 / 8.1 /
  6.3 / 8.6 in 2018-19). The extraction is irrelevant: original vs
  x2-0.4 on the same 253 exposures, 10.75 vs 10.64, paired -0.10
  [-0.33, +0.19].
- **The test bed's New Year 27 m/s reproduced** (27.4 on 187 exposures, 26.96
  exactly on the 185 shared with v1.0.0). It is almost all 2018-01-03
  (day mean -721 m/s). The frozen chain gives 7.6 m/s that week on both
  extractions.
- **The test bed's daytime ramp survives:** +2.56 m/s/hr [+2.03, +3.10], 91% of
  129 days positive; cold / warm / hot days +2.60 / +0.95 / +0.14 m/s/hr.
  Not BERV-like: the within-day and across-day vshift slopes have
  opposite signs. Pointing and airmass are untestable (99% of frames
  point north at 45 deg).
- **The Sun's error is achromatic, tau Cet's is not.** Odd/even-order
  covariance fraction: Sun 0.91 [0.83, 0.98], tau Cet 0.37. The pattern of
  bad (telescope, order) chunks does correlate with tau Cet's (Spearman
  +0.48) and sigma Dra's (+0.38): a small shared observer-frame component.
- **No shared nightly term with the stars:** Sun day means against the
  quiet stars' nightly residual on the following night, r = +0.01
  [-0.26, +0.25] (n = 84). At this scatter that excludes only a shared
  term above ~3.5 m/s.

Verdict: the daytime sky carries a sky-light-specific, achromatic,
clock- and temperature-dependent ~10 m/s error that is absent from
starlight. It swamps the perfect-template control, so this test neither
confirms nor refutes tau Cet's template as the cause of its excess.
Leading untested suspect: the B-star LSF map applied to diffuse sky
light. Also untested: the IAG atlas, photon-weighted mid-times, and
solar-disk weighting.

Results: `work/results/daysky2/` (README.md, stats.out, tod.out,
orders.out, common_*.out, repro/). Ledger rows `ds_*`.
## 2026-11-28: Telluric matched filter (specfast branch tellmf, testbed branch tellmf)

Question: do unmodelled weak tellurics account for part of tau Cet's
~1.5 m/s unexplained night-to-night excess? Instead of another mask ladder,
predict each exposure's telluric RV error and regress the residuals on it
with one free amplitude A (A = 1 if the model is right). Pre-registered in
`studies/tellmf/README.md` (8bd2cae), with one amendment made after a water
QC and before A was computed (c6debb6).

**Prediction.** Telluric basis from NEID's per-frame telluric models (1,126
solar frames on 126 days): per pixel, tau = W tau_w + X tau_d. The DRP's
water column reads as line of sight (the slant form fits with 45% lower
residual than the zenith form; R^2 0.97). Each of the 23 production orders
is fitted as one unit with the specfast KiwiSpec model: real pixel
wavelengths minus production's 2 A trims, R ~ 80,000 fixed LSF, iodine,
quadratic wavelength, 3-term continuum. Truth and template are tau Ceti's
NEID coadd, and production's static mask (atlas T < 0.98) is applied. The
per-order linearised biases agree with full non-linear fits to <= 2% (12%
for one order-18 case at 10x absorption). They are added to the production
per-trace velocities and the frozen v5 chain is rerun (level 1 with
per-order offsets, joint era zero points with sigma Dra; the unperturbed
rerun reproduces the allstars series exactly). The signature p is the
chain output minus the unperturbed chain output. Linear: x1 against x0.1
injections give r = 0.96 with equal rms. **Correction (2026-11-29,
outside review):** the pre-registered x10 check failed (r = 0.60, max
difference 1.4 m/s; `tellmf.out`) and was not reported here. The chain
is non-linear at a few times p, where A ~ 3.7 puts the truth, so A is
not a clean amplitude and "A x rms(p)" is not a clean contribution.
The review also found that A depends on the iodine atlas (tau Cet: NIST
3.3, I2_0.1 2.0, I2_0.1 dispersion-corrected 1.8, linear learned
observer-frame pattern 0.5-0.8), and that a BERV-rank placebo null
gives a scatter in A of ~1.2, so the detection is nearer 3 sigma. The
telluric, atlas and learned-pattern results are largely the same ~1 m/s,
not additive terms.
- Photon-weighted, the prediction is 0.20 m/s rms per exposure (cf.
  weaklines_sim, 0.23 at 10.7 mm). Through the chain it is 0.26 per
  exposure and 0.25 m/s nightly. Per order it is large and mostly
  cancels: rms 11 m/s in order 19, 7-8 in orders 18 and 20, and 2-7 in
  orders 9-10 and 15-17. The dry component is negligible here (0.006 m/s).

**Water.** SuomiNet GPS (public). The nearest stations are AZAM (19 km,
0.96 km altitude) and P014 (39 km, 1.10 km); both are scaled to the site
with a 2 km scale height, and SuomiNet ends in mid-2024. The match
tolerance is +-30 min (bracketing interpolation; median offset 12 min).
Exposures without GPS take the spectral column calibrated to GPS (r = 0.92
on 186 common exposures). Sources: GPS 186 exposures, spectral column 146,
none 20; median 4.0 mm zenith (5-95%: 1.4-9.8). Amendment: KITT (Kitt
Peak), the pre-registered first choice, failed QC. In 2018 it jumps
5 -> 75 mm within hours, has a median of 15 mm, and reads 2-10x above
P014 on common exposures. It is kept as the "prereg" variant.

**Result: tellurics detected, at ~3.7x the predicted amplitude.** Nightly
fit, 207 nights / 332 exposures:

| water | A | 7-day block 95% | implied m/s (A x rms p) | fraction of excess variance |
|---|---|---|---|---|
| primary (GPS, else spectral) | 3.67 | [2.37, 4.95] (night [2.32, 5.03]) | 0.92 [0.50, 1.29] | 0.27 [0.09, 0.46] |
| GPS only (186 exp, 120 nights) | 3.64 | [1.68, 5.36] | 0.84 [0.31, 1.34] | 0.23 |
| spectral column only | 3.52 | [2.28, 4.75] | 0.93 [0.52, 1.31] | 0.27 |
| median water (BERV + airmass only) | 4.65 | [2.53, 6.66] | 0.78 [0.36, 1.18] | 0.21 |
| prereg (KITT first) | 2.34 | [1.25, 4.23] | 0.76 [0.41, 1.14] | 0.21 |

- Subtracting the fitted A p lowers the ML excess from 1.82 to 1.55 m/s;
  subtracting p at A = 1 lowers it to 1.70. The exposure-level fit gives
  A = 3.83 [2.46, 5.11].
- The decision rules give: detected (CI excludes 0); the model as built is
  not consistent (CI excludes 1, too small by ~3.7x); material (0.92 >
  0.5 m/s). In quadrature 0.92 m/s is ~38% of the 1.5 m/s unexplained
  variance.
- Water and dry amplitudes: A_w 3.79 [2.34, 5.14]; A_d unconstrained
  (dry signature 0.006 m/s).
- **BERV structure.** The binned residuals follow the binned prediction:
  r = 0.84 across 10 bins of 4 km/s. The chi^2 against flat is 56.6 and
  against the unscaled prediction 45.9 (9 dof). The largest predicted
  bins have the largest residuals: BERV +8..+12 km/s, prediction +1.09,
  residual +4.9 [3.0, 6.6], 5 nights; BERV -8..-4, prediction -0.26,
  residual -1.6 [-2.5, -0.8]. One bin, -16..-12 (-3.3 m/s, prediction
  -0.05), is not predicted.

**Checks (post hoc; not pre-registered, run after A was seen).**
- Water dependence: fitted jointly, the median-water part (BERV and
  airmass only) gives A = 3.38 [1.02, 5.50] and the water-variation part
  (primary minus median water) gives 4.13 [1.64, 7.60]. The residuals
  follow the water as well as the BERV pattern.
- Leverage: without the 13 nights at BERV > +4, A = 3.20 [1.53, 5.30];
  leaving out each BERV bin in turn gives 3.2-4.1. By era, 2016-2019 gives
  3.59 [1.65, 5.22] and 2020-2026 gives 3.51 [1.34, 6.24].
- Specificity: a cubic in nightly BERV alone explains 9% of the excess
  variance and does not absorb p (A = 3.53 [0.71, 4.97] jointly).
  Placebos built from the same telluric spectrum shifted by -15 km/s give
  A = 0.05 [-0.80, 1.08]. Shifted by +15 km/s they give -1.14 [-1.84,
  -0.52], but that placebo is anticorrelated with p (r = -0.61); fitted
  jointly, A = 2.99 [1.34, 4.71] and A_placebo = -0.47 [-1.25, +0.32].
- Orders: fitted jointly, the signature from orders 18-20 gives 2.15
  [-0.16, 4.35] and the one from the other orders 2.89 [1.25, 4.93]. The
  two parts are anticorrelated (r = -0.55), which is consistent with the
  earlier finding that dropping orders 18-20 changes nothing (-0.07
  [-0.21, +0.07]).

**Why 3.7x? Not resolved.** Candidates, none tested here:
(i) the DSST template was observed through the atmosphere, so it carries
telluric lines at its own epoch. That adds a second, star-frame telluric
term the model omits, which can about double the response.
(ii) NEID's telluric model may lack, or underestimate, the weakest water
lines.
(iii) The water scaling to the site (scale height, stations 1.3 km below
the site) may be off.
(iv) Production's per-trace weights (excess-dominated) favour the water
orders more than photon weights do.
A 3.7x error is larger than (iii) alone plausibly gives.

**Verdict.** Yes: unmodelled weak tellurics are a material part of tau
Cet's excess. A signature built only from a telluric model, the exposures'
BERV, water and airmass, and production's mask and chain matches the
residuals at A = 3.7 [2.4, 5.0] (7-day blocks). It explains ~27% of the
excess variance, ~0.9 [0.5, 1.3] m/s of the 1.5 m/s unexplained, and
passes the placebo, water, leverage and era checks. Its size is ~4x the
first-principles prediction, so the model has the right shape and the
wrong amplitude. This reverses the masking-based conclusion that
tellurics are <= 0.4 m/s: masking cannot remove them, because the effect
comes from many shallow lines spread over many orders whose errors
largely cancel between orders. Next: test candidate (i) by predicting the
template's own telluric imprint at its observing epoch; fit a per-exposure
telluric model with the NEID basis in production (scaled column, no
mask); then rerun this test on sigma Dra and HD 122064, whose excess is
mostly achromatic and slow in BERV.

Results: `work/results/tellmf/` (`tellmf.out`, `diag.out`). Ledger rows
`tm_*` (the `tm_diag_*` rows are post hoc).

## 2026-11-29: Telluric matched filter, follow-up: the template's tellurics, line strength, replication, payoff (specfast and test-bed branches tellmf2)

Question: why does the predicted telluric signature fit tau Cet's
residuals at A = 3.7 instead of 1? Does the effect replicate on sigma Dra
and HD 122064? What does correcting it buy? Pre-registered in
`studies/tellmf/README.md`, addendum 2 (49c4854), with two amendments made
before the affected numbers were computed (2a, 9796643: PHOENIX replaces a
C3K grid that is not on the host; 2b, 04e6d01: PHOENIX narrowly fails its
acceptance test and the HD 122064 two-template fallback is degenerate).
Each A below has a 7-day block 95% CI. Primary water and the frozen v5
chain are used throughout.

**The template's own tellurics are measured, but small.**
- **Measurement:** each DSST comes from five iodine-free exposures on one
  night. `scripts/tellmf_tmplfit.py` fits the template against a
  telluric-free reference with the NEID water/dry basis. Against the
  telluric-divided NEID template of tau Cet:
  - the tellurics sit at u = +0.18 km/s in the DSST's frame (the DSST frame
    is the observed frame);
  - water k_w = 0.84 slant mm (95% CI [0.84, 1.06]), a dry Keck night;
  - O2 k_d = 1.27 airmasses (individual O2 lines are 30% deep in the
    DSST);
  - the template epoch's effective BERV is -28.4 km/s, at the crowded end
    of tau Cet's MINERVA BERV range.
- **Through the chain:** the template term is 0.07 m/s rms nightly
  (observation term 0.29), and is almost uncorrelated with it (r = -0.09).
- **Primary T1:** with the template term (p_net = p_obs - p_tmpl),
  **A = 3.32 [1.97, 4.39]** (from 3.67), 0.87 [0.43, 1.24] m/s, 23% of the
  excess variance. In the joint fit the template amplitude is
  unconstrained (A_K = -1.1 [-9.0, +7.0]).
- **BERV bins:** the -16..-12 km/s bin is not explained. Its residual is
  -3.27 [-4.66, -2.01] m/s, against +0.21 predicted (A p_net).
- **Empirical check:** the neidtemplate study's production fits with a
  telluric-free NEID template still show the effect. A on p_obs is 3.13
  [1.58, 4.74] (point sampling), 2.83 [1.29, 4.38] (cell-averaged),
  consistent with the DSST runs with p_net (3.32 and 3.04). The amplitude
  is not a template artefact.

**Water-line strength: not the line list, not the water scale, not the weights.**

| model change (tau Cet) | A (p_obs) | A (p_net) |
|---|---|---|
| tellmf as published (NEID basis, H = 2 km) | 3.67 [2.36, 5.06] | 3.32 [1.97, 4.39] |
| ESO SkyCalc basis (LBLRTM/HITRAN), template remeasured | 3.30 [2.20, 4.32] | 2.92 [1.66, 4.02] |
| water scale height 1.0 / 1.5 / 3.0 km | 6.80 / 4.46 / 2.91 | 5.01 / 3.83 / 2.70 |
| no altitude scaling (station water at the site; impossible upper bound) | | 1.83 [1.18, 2.46] |
| KITT-calibrated site water (99 of 114 exposures pass QC) | | 3.24 [1.95, 4.34] |
| photon-weighted order combination, no chain | 3.40 [1.34, 5.35] | 2.70 [0.54, 4.62] |

- **Line list:** NEID's model does not lack weak water lines relative to
  SkyCalc. Over 5150-6300 A SkyCalc has 8% less integrated water depth,
  and 6% less in lines weaker than 0.5% at 5 mm.
  - SkyCalc does have weak water absorption at 4990-5160 A, where NEID's
    model is identically zero (MINERVA orders 1-4).
  - With SkyCalc, the chain signature is 7% larger and A drops by 10%.
- **Water scale:**
  - QC-passed KITT (2.07 km) agrees with the altitude-scaled AZAM/P014
    composite to 1% (median ratio 1.00), confirming the 2 km scale height.
  - A falls to 1 only if the site had about 3.5x the scaled water, which
    is more than the stations 1.3 km below report.
- **Weights:** the chain's per-trace weights and offsets already carry the
  signature, and photon weights give the same A.
- **Decomposition check:** p_w + p_d reproduces p (r = 0.998).

**Replication (DSST as truth and template, each star's own imprint).**
The imprints use the pre-registered fallback, PHOENIX times tau Cet's
NEID/PHOENIX ratio:
- sigma Dra (template BERV -5.2 km/s): k_w 1.5, poorly constrained (CI of
  the unscaled fit [-2.0, 2.2]).
- HD 122064 (template BERV -12.4 km/s): k_w 8.0, a wet night (CI [5.2,
  9.9] unscaled).

| star | exp / nights | excess | A (p_obs) | A (p_net) | contribution (p_net) | variance explained |
|---|---|---|---|---|---|---|
| tau Cet (DSST truth) | 332 / 207 | 1.82 | 3.09 [1.44, 4.75] | 3.30 [1.94, 4.83] | | 0.28 |
| sigma Dra | 396 / 234 | 2.99 | 2.57 [1.33, 4.28] | 4.52 [3.19, 6.51] | 1.68 [1.23, 2.13] m/s | 0.34 [0.21, 0.51] |
| HD 122064 (GPS only) | 193 / 100 | 3.56 | 7.34 [2.10, 12.70] | 3.03 [0.17, 6.49] | 1.01 [0.04, 1.98] m/s | 0.06 [-0.01, 0.25] |

- **Agreement:** all pairwise differences of the p_net A's include 0
  (tau Cet - sigma Dra -1.25 [-3.53, +0.82]; tau Cet - HD 122064 +0.30
  [-3.77, +3.38]). The inverse-variance combined A is **3.7 +- 0.5**.
- **The template term matters for these stars.** Their template epochs sit
  inside their BERV ranges, so template and observed lines overlap. It
  moves sigma Dra's A from 2.6 to 4.5 (variance explained 0.10 to 0.34),
  and HD 122064's (wet template) from 7.3 to 3.0.
- **Caveat on sigma Dra:**
  - Its BERV spans only +-4.7 km/s, so its signature is driven by airmass
    and water.
  - With every exposure at the median water it fits better (A 13.6, 51% of
    the variance) than with the measured water.
  - So sigma Dra's response cannot be told apart from another
    airmass-correlated error, and it rests on a poorly measured template
    water. HD 122064 is detected only marginally.

**Correction payoff (tau Cet).**
- **Cross-fitted:** A is fitted on half the 7-day blocks and A p_obs
  subtracted from the other half (200 splits). The ML excess goes from
  1.82 to **1.58 m/s, d = -0.24 [-0.45, +0.06]**, i.e. 0.9 m/s removed in
  quadrature (95% range 0-1.2).
  - With p_net: -0.20 [-0.41, +0.17]. At A = 1 with no fit: -0.12.
  - The held-out gain is the in-sample gain (1.82 to 1.55-1.60), so the
    fit does not overfit, but its CI touches 0.
- **Production telluric model (sim, photon weights):**
  - Dropping the mask buys no photon precision (sigma ratio 0.997).
  - A scaled NEID model fitted unmasked, with per-exposure water good to
    33% (the spectral-vs-GPS scatter), leaves 0.34 m/s rms at A = 1, more
    than the 0.20 it removes. It breaks even only at a 20% water error.
  - Keeping the mask and modelling the weak lines leaves 0.07 m/s at
    A = 1 (0.25 at A = 3.7).
  - The useful production change is "mask plus scaled weak-line model",
    and only if the 3.7x amplitude is understood or fitted.

**Verdict.** The telluric signature is real and replicates in shape on two
more stars with a consistent amplitude (combined A 3.7 +- 0.5). None of
the candidates tested explains the 3-4x amplitude:
- the template's own tellurics: 3.7 to 3.3, and the -16..-12 bin
  unexplained;
- an independent HITRAN-based line list: 3.3 to 2.9;
- the water altitude scaling, confirmed by KITT;
- production's order weighting.

For tau Cet, tellurics explain ~0.9 m/s of the 1.5 m/s unexplained (in
quadrature; 23-27% of the excess variance in-sample). Held out, they
remove 0.24 [-0.06, 0.45] m/s of the 1.82 m/s excess (0.9 m/s in
quadrature, CI down to 0). The rest of the 1.5 m/s is not telluric by this
test.

Remaining candidates for the amplitude, untested here:
- the response of the real production fit to weak lines being larger than
  the linearised specfast model's: production's iodine/LSF/continuum
  degeneracies, template mismatch, the per-chunk wavelength freedom;
- telluric line shapes broader than NEID's (pressure broadening at the
  site);
- an airmass-correlated non-telluric error that shares the signature's
  shape. sigma Dra's median-water fit points this way.

Results: `work/results/tellmf2/` (`tellmf2.out`, `tellmf2.json`, `tmpl/`,
`sim/`). Ledger rows `tm2_*`.

## 2026-11-29: Telluric matched filter, round 3: chunk/order level, injection into real frames, data-driven atlas (specfast and test-bed branches tellmf3)

Question: is the tau Cet telluric signature real, or a generic
airmass-correlated error? The exposure-level matched filter fits it at
A = 3.3-3.7. Why is it ~4x?

Pre-registered in `studies/tellmf/README.md`:
- addendum 3 (12f1cc0);
- amendment 3a (the injection frames span the whole BERV range);
- amendment 3b (8b5d3d8, after an outside review);
- amendment 3c (ed7ae44, after an adversarial reviewer's design critique
  and filed predictions).

Every amendment was committed before the quantities it covers were
computed. Nothing in this section was computed before 3c. Items marked
POST HOC were not pre-registered. CIs are 95%; "7d / season / BERV" mean
7-day, season and 4 km/s BERV-block bootstraps of nights.

**Chunk = (telescope trace, order).** Production fits each order as one
unit, so the chunk-level filter is the per-order filter.
- *Response:* the order-relative residual about the exposure RV, i.e.
  the residual of the frozen chain's level-1 joint fit.
- *Prediction:* the same level-1 operator applied to the per-order
  prediction b, with the base fit's kept rows and error model fixed.
  That operator is exactly linear (x10 reproduces x1 to 1e-10 m/s).

**1. At chunk and order level the tellurics are present at the model's
strength (A ~ 1) in all three stars.**

| star | A_chunk, all orders (b_net) | M: orders 18-20 | U: orders 9, 10, 15-17 | F1 water-only, GPS water | placebo 1 (orders permuted): median [95%] |
|---|---|---|---|---|---|
| tau Cet | 1.03 [0.77, 1.27] (season [0.88, 1.23], BERV [0.71, 1.38]) | 0.79 [0.43, 1.17] | 1.49 [1.16, 1.80] | 1.21 [0.84, 1.65] | 0.00 [-0.29, +0.27] |
| sigma Dra | 1.03 [0.69, 1.34] | 0.55 [0.11, 1.01] | 2.42 [2.10, 2.76] | 1.25 [0.75, 1.59] | -0.01 [-0.23, +0.23] |
| HD 122064 (GPS only) | 1.33 [0.97, 1.62] | 1.22 [0.87, 1.53] | 1.85 [1.25, 2.33] | 0.86 [0.04, 1.54] | +0.01 [-0.51, +0.63] |
| combined (inverse variance) | 1.11 +- 0.09 | 0.92 +- 0.11 | 1.92 +- 0.11 | 1.18 +- 0.14 | |

- **Placebos.**
  - No permutation of the prediction among the 23 orders reaches the real
    A (p < 0.001 for each star). Permuting only among the 7 strong orders
    (5039 permutations) gives p <= 0.0004.
  - So each order's residuals follow that order's own telluric
    prediction, not an airmass or water pattern shared by all orders.
  - Order 19's prediction is 11 m/s rms; at A = 3.7 it would put ~40 m/s
    into that order. Order 19 alone gives 0.59 [0.1, 1.3].
- **F1, water only.** GPS water; free offsets per order and 2 km/s
  BERV bin absorb everything static.
  - A = 1.21, 1.25 and 0.86 for tau Cet, sigma Dra and HD 122064
    (combined 1.18 +- 0.14). The M and U groups agree.
  - Primary water gives 1.15, 1.19 and 0.86.
  - Reading (3c): ~1, tellurics at the model's strength. The
    water-variable part, which only tellurics produce, has the predicted
    amplitude.
- **F6, BERV-reversed control (tau Cet).** A = 0.15 [-0.04, 0.36]; water
  only 0.44 [-0.07, 0.90] (GPS). The reversed water term shares the
  exposure's water and airmass, so a small positive value is expected.
- **Groups.**
  - The masked orders (M) respond at or below 1 in every star.
  - The unmasked strong orders (U) respond above 1: 1.5, 2.4 and 1.9.
    tau Cet's BERV-block CI is [0.95, 1.92].
  - In the water-only fit U is consistent with 1 (tau Cet 1.28
    [0.64, 2.73]; sigma Dra 1.32 [0.72, 1.85]). So the excess over 1 in
    U lies in the BERV structure, not the water scaling.
  - By 3c's reading, sigma Dra's U (CI excluding both 1 and 3.7) is
    "partly".
- **Strength bins (tau Cet).** Strong 1.04 [0.79, 1.28]. Middle -0.35
  [-1.48, 0.61] (predictions 0.8 m/s rms against chunk excesses of
  ~7 m/s). The weak bin, 4.7 [2.4, 7.2], rests on 0.26 m/s predictions
  and is not meaningful.
- **Iodine atlas (3b.7).** On iodine2's refits with the telluric-free
  NEID template:
  - A_chunk is 1.09 [0.91, 1.25] with NIST and 0.85 [0.66, 1.04] with
    I2_0.1 (unchanged with production errors).
  - The exposure-level A on the same series is 2.56 and 2.17 (with
    production errors 2.58 and 2.20), against 3.67 on the production
    (DSST) series.
  - The atlas moves the exposure-level A and barely moves the
    chunk-level one.
- The airmass/water-absorbed fit (formerly "specificity") was not run;
  3c reclassified it as descriptive.

**2. At exposure level the signature is significant, but its amplitude
is not the per-order telluric response.**

- **Spectral placebos (3b.2, 3c).**
  - *Placebos:* 140 shifts of +-5 to 100 km/s and 60 shuffles of 1 A
    blocks, all with the mask moved too.
  - *Chain:* the chain's linear operator, which passes the pass mark
    (r 0.962 with the full chain, slope 0.956). The real A on it is 4.19.
  - *Result:* the placebos give A = -0.13 +- 0.89 (95% [-2.09, 1.52];
    shifts -0.22 +- 0.95, shuffles 0.07 +- 0.65), and none reaches the
    real value.
  - *Ranked on variance explained:* real f = 0.348; placebo mean 0.038;
    97.5th percentile 0.148; none at or above the real value.
  - *Effective number of independent placebos* (eigenvalue participation
    ratio of their nightly signatures): only 8.9. The formal p-floor is
    therefore ~0.1, although the real A sits 4.9 placebo sd above the
    placebo mean.
  - The placebo sd (0.89) exceeds the 7-day bootstrap sd (0.62).
- **Block bootstraps of the published A = 3.32 (p_net, full chain).**
  7d [1.98, 4.50] (sd 0.62); season [2.32, 4.26] (sd 0.49); BERV
  [1.36, 4.69] (sd 0.82).
- **Same-BERV night pairs (water only).** 97 pairs give A = -0.55
  [-3.83, 4.03]: uninformative.
- **Chain non-linearity.**
  - Full chain: p(3)/3 against p(1) has r 0.73 and slope 0.89;
    p(10)/10 has r 0.65 and slope 0.66. The refitted A is 2.65 and 2.26
    (x1: 3.32). The full chain is markedly non-linear, through clipping
    and the re-estimated error model.
  - **F2:** the ML excess of chain(v - k b_net) for k = 0-5 is 1.82,
    1.69, 1.60, 1.55, 1.53 and 1.52, still falling at k = 5. The
    non-linearity does not inflate A.
- **Common errors (3b.6).** A does not change with the production
  errors.

**3. Injection into real frames: the production fitter does not
amplify.**

- **Setup.** The NEID model was injected at each exposure's water,
  airmass and BERV into 111 tau Cet frames (6168 traces), and the
  production per-trace fit was rerun.
- **Trace level:** R = 0.81 [0.72, 0.88] (r 0.72). Strong orders range
  0.54-0.94 (order 19 0.80, order 20 0.91). At s = 4, dv4/4 = 1.14 dv1.
- **Wavelength solution:** its velocity at the order centre moves by
  0.14 per unit b (0.54 in order 20). The wavelength freedom absorbs part
  of the error rather than amplifying it.
- **Chain level (primary):** R = 1.05 [0.91, 1.17], but rms p_inj is
  0.334 against rms p_lin 0.259 m/s (r 0.79).
- **Reading:** R is consistent with 1 and excludes 2. "Self-calibration
  amplifies the telluric response 3-4x" is rejected.
- Production has no free LSF parameter (the B-star sigma map is fixed).

**4. Data-driven telluric atlas (prototype, tau Cet, 332 frames).**

- **Method.** Production-fit residuals, wobble-lite: a star-frame mean
  is removed, then each 0.6 km/s observer-frame point is regressed on
  slant water and airmass. Primary: GPS water (186 frames) with
  per-BERV-bin intercepts.
- **Recovers NEID's water lines.**

  | order | kappa all points | kappa unmasked | r |
  |---|---|---|---|
  | 9 | 0.90 [0.84, 0.95] | 0.86 [0.79, 0.92] | 0.71 |
  | 10 | 0.95 [0.88, 1.02] | 0.92 [0.85, 0.99] | 0.69 |
  | 15 | 0.96 [0.88, 1.03] | 0.89 [0.82, 0.97] | 0.91 |
  | 16 | 0.96 [0.88, 1.02] | 0.93 [0.86, 1.00] | 0.84 |
  | 18 | 0.73 [0.69, 0.78] | 0.57 [0.53, 0.61] | 0.93 |
  | 19 | 0.76 [0.71, 0.82] | 0.54 [0.50, 0.58] | 0.99 |
  | 20 | 0.90 [0.85, 0.99] | 0.76 [0.71, 0.83] | 0.96 |

  - Single-intercept and all-water versions agree within ~0.1.
  - Water errors bias kappa low by 10-20% (amendment 3c), so the lines
    are not stronger than NEID's at the GPS water, and the water scale
    is right.
  - The intercept shows no excess static water-like component.
- **Finds the lines NEID lacks.** In orders 1-2 (5030-5110 A, where
  NEID's model is zero), 45 of 57 and 32 of 42 of the 4-sigma features
  fall on SkyCalc water lines (chance 20% and 17%). Against SkyCalc,
  kappa is 1.03 and 1.02 (r 0.88, 0.71).
- **Feasibility.**
  - The per-point noise is 1.3-2.2e-4 per slant mm: a depth of
    0.8-1.4e-3 at 6 slant mm, against 3-5e-3 for the weak lines that
    carry the signature in orders 15-20.
  - A MINERVA telluric atlas at KiwiSpec resolution is achievable from
    the archive. Adding the other stars and the B-star frames would cut
    the noise further.
- **F4, B stars.** Only 62 frames on 11 nights in the existing file.
  Kappa is 0.49-1.12 in orders 9-20 (median 0.71), with poorly defined
  CIs. Not 3-4.
- **Substitution** (prototype orders 9, 10, 15, 16, 18-20; both bases
  given the same extra convolution).
  - kappa_b, the slope of b_emp on b_NEID: 0.97-1.09 in orders 18-20 and
    0.44-0.86 in 9-16. With a 3-sigma threshold (post hoc) it is
    0.82-1.01 throughout.
  - The prototype's noise adds bias variance that does not cancel: the
    combined kappa_b is 0.49 (r 0.13).
  - So substituting it would not raise the predicted amplitude, and at
    this noise level it is not yet usable for a combined prediction.

**F3 conjunction rule.**
- kappa 0.54-0.93 on unmasked points (0.73-0.96 on all points), orders
  15-20: below 1 and far from 2.5.
- R = 1.05 [0.91, 1.17].
- The combo study's machinery slope (added at merge): 0.75 [0.42, 0.94],
  i.e. at or below 1 (see the combo section below).
- The rule's strict "~1" (a CI covering 1) is not met by every kappa
  (they fall below 1), so the rule is formally undetermined. None of the
  three is at 3-4, so neither line strength nor fitter gain carries the
  amplitude.
- Note added at merge: all three are at or below 1. Under the rule as
  pre-registered (F3), the telluric RV term is A ~ 1 and the excess
  exposure-level amplitude is not telluric. That is the outside
  reviewer's favoured hypothesis (real tellurics at A ~ 1 plus static
  structure that p projects onto by chance, prior 0.50). Scored against
  the reviewer's written predictions:
  - per-order A in the masked orders, predicted 0.7-1.8: hit (0.92);
  - unmasked strong orders, predicted 0.7-1.6: miss, high (1.92), in
    the reviewer's "partly" band;
  - injection R, predicted 0.8-1.3: hit (0.81 trace, 1.05 chain);
  - kappa, predicted 0.7-1.1: hit (0.73-0.96);
  - same-BERV pairs, predicted uninformative: hit;
  - chain non-linearity, predicted p(3)/3 r >= 0.9: miss (0.73), although
    the full-chain profile still rules out non-linearity as the cause;
  - F5 (from combo), predicted that the water-variable part would not
    survive: miss (2.3-2.6).

**5. Why ~4x at exposure level: a near-cancelling sum (POST HOC).**

- **The cancellation.** Per order the predictions are large (3-11 m/s
  rms in orders 9-20). Summed over orders they cancel to ~0.27 m/s, a
  factor ~30.
  - Any order-dependent departure of the true response from the model
    unbalances that sum.
  - The injection shows this: per-order responses of 0.54-0.94 give an
    exposure-level injected signature ~1.3x the linear one (r 0.79).
- **Test: p_A = chain(v + A_o b_net).** A_o is the per-order response
  measured at chunk level, which does not use the exposure residuals.
  - p_A has rms 0.43-0.45 m/s (p_net: 0.30).
  - At A = 1 it explains 18-19% of the excess variance (1.82 to 1.64
    m/s), against ~8% for p_net at A = 1.
  - Fitted, A = 2.24 [1.26, 3.31] (group A_o) or 2.30 [1.27, 3.26] (per
    order).
  - About half of the 4x is accounted for. The A_o are noisy and the
    construction is post hoc.

**Verdict.**
- **Telluric, not a generic airmass error.**
  - At order level, each order's residuals follow its own telluric
    prediction. Order-permutation placebos sit at 0, the BERV-reversed
    control near 0, and the water-only part has the predicted amplitude
    in all three stars (1.18 +- 0.14).
  - The atlas prototype recovers NEID's water lines in MINERVA's own
    spectra with kappa 0.73-0.96 (all points).
  - A generic airmass error does none of this.
- **Amplitude ~1, not ~4.**
  - Per order, A_chunk = 1.11 +- 0.09 combined.
  - The production fitter does not amplify (R = 1.05).
  - The lines are not stronger than NEID's at the GPS water (kappa <= 1).
- **Why 4x at exposure level.** The exposure-level signature is a
  ~30x-cancelling sum of per-order errors. Its fitted amplitude depends
  on how that cancellation is unbalanced:
  - by order-dependent responses (masked orders below 1, unmasked strong
    orders above 1; the injection shows the same kind of imbalance);
  - by structure common to all orders, projected onto p partly by
    chance.
  - Rebuilding p with the measured per-order responses halves the excess
    amplitude.
  - The iodine atlas changes the exposure-level A (3.7, 2.6, 2.2) and
    leaves A_chunk ~1.
- **Consequence.** tau Cet's telluric RV term is better estimated by p_A
  at A = 1 (~0.43 m/s nightly rms, ~18% of the excess variance) than by
  3.7 p (0.9 m/s). The rest of the exposure-level fit is not established
  as telluric.
- **Production.** Correct tellurics per order: the mask plus a weak-line
  model at A = 1, preferably from a MINERVA-built atlas, which also
  covers 5030-5110 A. Do not apply a fitted A to the exposure-level
  signature.

Code: specfast `scripts/tellmf_placebo.py`, plus a `load_inputs` refactor
of `scripts/tellmf_sim.py`. Test bed `tellmf3_*.py` (f826c5b). Results:
`work/results/tellmf3/`:
- `chunks.out`, `expo_fit.log`, `inject.out`, `pA.out`;
- `atlas.out`, `atlas_bstar.out`, `subst.json`.

Ledger rows `tm3_*`.

## 2026-11-29: Iodine atlas swap and a learned observer-frame correction (testbed branch iodine2)

Chain: frozen v5, x2-0.4, NEID template (tau Cet), DSST (sigma Dra).
Baselines reproduce the existing tables bit for bit. Pre-registered:
tau Cet ML nightly excess, paired, 7-day night-block 95% CI; a change
counts if |change| >= 0.3 m/s and the CI excludes 0. tau Cet baseline
352 exp / 214 nights, excess 1.77 [1.28, 2.24] m/s.

**Atlas swap** (full refits, each atlas with its matched B-star LSF
width; default is the NIST 2018-08 scan):

| atlas | tau Cet change | sigma Dra change (baseline 2.82) |
|---|---|---|
| I2_0.1 | -0.26 [-0.63, +0.02] | -0.28 [-0.39, -0.16] |
| I2_0.1, dispersion-corrected | **-0.32 [-0.68, -0.02]** | -0.16 [-0.27, -0.04] |

- NIST fits 0.5-0.8% better in chi2 yet gives the higher excess for both
  stars, as on the old chain (11-22: 3.00 vs 2.61).
- The change is spread over eras and telescopes; none is significant
  alone. It passes the threshold only just, and two atlases were
  compared. Face value: 1.77 -> 1.45 m/s, ~1.0 m/s in quadrature
  (0.3-1.4).

**Learned observer-frame correction** (a static per-order pattern in
observed wavelength, learned cross-season on five other stars with
each star's rest-frame residual removed): the pattern is real (0.7-3.4%
rms per order, r 0.93-0.99 between season halves) and halves chi2. But
the pre-registered full production refit makes tau Cet worse, +0.94
[+0.26, +1.66] (sigma Dra +0.56 [-0.07, +1.31]). Its line-scale
features act as a second, wrong wavelength reference next to the
iodine (7.7 m/s rms per trace when the pattern follows the fitted
wavelength solution). The linear, fixed-wavelength form gives -0.28
[-0.72, +0.20] (tau Cet) and -0.52 [-0.74, -0.26] (sigma Dra). It
absorbs < 1% of an injected 1-yr or 50-d signal.

Excluded for tau Cet (95%, in quadrature): the learned static
correction as a production fix; a smooth continuum/blaze observer-frame
term > 0.92 m/s; a star-transferable static line-depth term > 1.43 m/s
(weak). Nothing water-linked beyond the static pattern. The atlas is
the only iodine-side candidate left; check the wavelength-solution side
(per-telescope/per-order offsets and era zero-points) before switching
back to I2_0.1.

Results: `work/results/iodine2/` (README.md, eval.out/json,
learn.out/json). Ledger rows `i2_tc_*`, `i2_sd_*`.

## 2026-11-29: The order-specific remainder of tau Cet's excess: four outside hypotheses (testbed branch remainder, f601474)

Frozen v5 chain, x2-0.4, DSST, 352 exposures / 214 nights, ML excess 1.80. Pre-registered in
`results/remainder/README.md` (1051d62). CIs are 7-day block bootstraps unless stated.

- **H1, a nightly intra-order wavelength state: detected, small.** Each B-star iodine
  frame's variable window residuals (bstarwave, static map and per-trace quadratic removed)
  were projected through tau Cet's per-window velocity response and combined over orders
  with tau Cet's weights. On the 164 nights with a B-star signature, the nightly prediction
  (rms 2.35 m/s, mostly measurement noise) fits the residuals at **A = 0.29 [0.07, 0.52]**
  (season blocks [0.12, 0.60]; A = 1 if the model is right). The within-era shuffled-night
  placebo gives p = 0.007, and a placebo taken 20-60 days away gives p < 0.002.
  - The prediction is order-specific, like tau Cet's excess: odd- vs even-order r = 0.00.
    Its slow part is telescope-specific: same telescope, different frame, same night
    0.98 m/s; same frame, different telescope -0.15.
  - Its nightly reliability is only ~0.5 (frame-split r 0.37), so A is attenuated. Noise-free
    B-star maps would predict at most ~0.9 m/s (rough).
  - Payoff: in-sample, the excess goes 1.69 -> 1.60 (-0.09 [-0.23, -0.01]; 0.54 m/s in
    quadrature). Cross-fitted on all 214 nights it goes 1.80 -> 1.74 (95% of splits
    -0.08..+0.04).
  - Post hoc: most of the signal is slow. With both series high-passed at +-15 d,
    A = 0.15 [-0.02, 0.34]. By era: 2018-19 0.30 [0.08, 0.60]; 2017 and 2020+ are not
    significant on their own. Leaving out each season gives 0.23-0.39.
  - LSF width (B-star s0 x tau Cet dv/dsigma, which is 10-150 m/s per km/s by order) predicts
    only 0.05 m/s nightly: negligible. Post hoc h3 term (dv/dh3 ~ 1700 m/s per unit,
    achromatic): A = 0.11 [-0.10, 0.30], placebo p 0.44.
  - The static map S times tau Cet's BERV-dependent response (H1b) is unstable:
    A = 0.82 [-0.14, 1.66], but the unweighted correlation is negative (-0.23). Excess
    change -0.06 [-0.22, 0.00].
  - The 8-10/sqrt(23) arithmetic does not by itself explain the remainder. The measured
    B-star wavelength state accounts for ~0.5 m/s (in quadrature) of tau Cet's excess at
    most, as observed today.
- **H2, the 15 nights without a B-star frame: not a B-star effect, no obvious fix.** The
  frozen chain uses a static LSF, and B-star frames never enter it, so these nights are
  treated exactly like the others.
  - 8 of the 15 are T1-only nights in 2026-01/02, 17-26 days from any B-star frame; the
    others are 2017-09 and scattered single nights.
  - Their distinguishing property is fewer telescopes: median 1 vs 3, and 9 of the 15 are
    single-exposure nights. B-star nights observed with one telescope are just as bad
    (3.19 on 27 nights).
  - A per-telescope variance model (s_c^2 + s_t^2/ntel) is unconstrained (s_t 0 [0, 3.1]),
    because 2-telescope nights are unusually good (0.45).
  - Share: dropping the 15 nights changes the excess by -0.11 [-0.27, -0.01]; their
    variance share is 0.12 [0.01, 0.32] (0.62 m/s in quadrature). The split is fragile:
    era-matched permutation p = 0.068; without the two largest |z| nights their excess is
    2.23.
- **H3, the error model: the remainder is larger, not smaller.** Calibrating the errors on
  within-night scatter needs k = 0.78 [0.70, 0.85] (chi2r 0.60). k is similar per era
  (0.73-0.83) and less extreme per telescope (all telescopes 0.87). The recalibrated nightly
  excess is:
  - one k: 2.19 [1.75, 2.70];
  - per era: 2.21 [1.77, 2.77];
  - per era and telescope: 2.14 [1.68, 2.91];
  - additive model (0.75 e, 0.10 m/s): 2.24 [1.78, 2.72].

  Each CI re-estimates k in every bootstrap draw. The "1.5 unexplained" (sqrt(s^2 - 1.0^2))
  becomes **1.9-2.0 m/s [1.35, 2.73]**, against 1.50 [0.85, 1.99] with formal errors. 2020+
  moves most (1.39 -> 2.32). Caveat: within-night calibration measures the white part only;
  noise that is correlated within a night is counted as excess by construction.
- **H4, a night-time thermal ramp: ruled out.**
  - Within-night slope vs time since sunset: -0.01 [-0.14, +0.12] m/s/h (112 nights);
    cold -0.04 [-0.21, 0.14], warm +0.04, against +2.6 for the daytime sky.
  - Nightly slopes: hours since sunset -0.02 [-0.27, 0.21], HA +0.08 [-0.26, 0.42],
    echelle dT/dt -0.1 [-27, +21] m/s per C/h (rms 0.016 C/h). Each changes the excess by
    <= 0.01.
  - Applying the daytime ramp at face value would raise the excess to 6.1.
  - Aliasing: time since sunset follows BERV (nightly r 0.81) but not the tellmf signature
    (r 0.05). Fitted jointly, A_tellmf goes 3.67 -> 3.73 [2.23, 5.14].
- **Accounting.** No hypothesis explains the remainder:
  - H4: 0.
  - H2: a fragile 0.6 m/s concentrated in single-telescope nights, with no mechanism.
  - H1: a real nightly wavelength state worth ~0.5 m/s in quadrature in-sample, and less
    held out.
  - H3: with errors calibrated on within-night scatter, the unexplained part grows to
    ~1.9-2.0 m/s.

  Next: better per-night B-star wavelength maps (more B-star frames per night, or the tau
  Cet frames' own iodine), and per-telescope noise terms in the excess model.

## 2026-11-25: Autofocus-in-exposure spectra: keep and correct (testbed branch afexp)

Question (JDE via the robofast session): are the 2016-04..2020-01 spectra
with autofocus inside the exposure worth keeping?

- **The damage is a common-mode timing shift.** Autofocus usually hit
  every telescope of an exposure (tau Cet: all four in 30 of 44
  four-telescope exposures). Affected vs matched unaffected exposures on
  the same night: tau Cet 2018-19 affected sit +1.52 [+0.04, +3.35] m/s
  high with no timing correction, +0.38 [-0.19, +0.97] with the FAU-flux
  correction, and affected scatter matches unaffected (z rms 0.85 vs
  0.79). No telescope-specific excess for any star (tau Cet z rms 0.97 vs
  0.95, extra scatter 0.00 [0, 0.39] m/s).
- **Which flux record:** any record that treats the autofocus span as
  zero light into the fibre fixes the offset; the exposure meter is best
  (offset -0.03, z rms 0.81 vs 0.88). Counting the autofocus frames as
  ordinary guider flux does not (+1.47, as bad as uncorrected +1.51).
- **No illumination effect:** after correction, residuals don't track
  the defocus step, when autofocus ended, the affected fraction, guide
  offsets or gaps, or airmass (|rho| <= 0.10, p >= 0.11).
- **Options on tau Cet:** dropping the affected telescopes loses 41 of
  207 nights and worsens fixed-weight nightly rms by +0.37 [+0.07, +0.70]
  m/s (held-out half +0.42); inflating their errors gives no real gain.

Decision: keep them, with a per-telescope flux-time record that sets the
autofocus span to zero fibre flux (exposure meter where alive). 2016-17
are thin and the pre-2018 guider-flux amplitude is only partly supported
(timing re-validation), so use the exposure-meter record there. HD 122064
in 2017 is the one hint of residual scatter (12 exposures, not
significant).

## 2026-11-25: The 2016 deficit of x2-0.4: not the flat, partly the wavelength solution (testbed branch flat2016)

Follow-up to the paired finding that x2-0.4 is worse than the original
extraction in 2016 only (sigma Dra +0.95, HD 122064 +1.00 m/s ML excess).
Frozen v5 chain, each variant's 2016 rows replacing x04's, paired
night-block bootstrap on the same 2016 exposures (ML excess difference,
m/s, 95% CI):

| 2016 | x04 vs original | no pixel flat vs x04 | original wavelength solution vs x04 | both vs x04 |
|---|---|---|---|---|
| sigma Dra (146 exp, 53 nights) | +0.95 [+0.66, +1.24] | +0.11 [+0.06, +0.15] (worse) | -0.17 [-0.24, -0.09] | -0.06 [-0.12, +0.01] |
| HD 122064 (112 exp, 42 nights) | +1.00 [-0.01, +1.91] | -0.05 [-0.14, +0.01] | -0.16 [-0.31, -0.03] | -0.18 [-0.37, 0.00] |
| tau Cet (22 exp, 11 nights) | +0.88 [0.00, +3.68] | n.s. | n.s. | n.s. |

- **Not the flat.** The original pipeline never pixel-flat-fielded (no
  flat division in v0.1-v0.4.1; v1.0.0 resets its flat to ones), so "the
  original's flat" is "no flat", and removing x04's flat makes sigma Dra
  slightly worse. 2016 has no usable slit flats (Jan-Jun flooded at
  52-56k ADU; Aug-Nov lamp off). The 2018-19 stack agrees with 2016 fibre
  flats as well as with post-realignment ones, and changes extracted flux
  by only ~0.1% per pixel.
- **The wavelength solution is a small real part.** The original 2016
  products' solution differs from the v1.0.0 solution x04 uses by 0.57 px
  rms, per-order offsets spread over ~114 m/s, identical in every frame
  (from 2017 on the two are identical). Using the original solution
  recovers ~15-20% of the deficit for sigma Dra (wrms -0.12). For HD
  122064 the gain is offset by harm to unchanged 2017 exposures through
  the chain's shared offsets, so it is not reliable.
- **~80% of the 2016 deficit is unexplained.** x04 has much lower 2016
  within-night scatter (HD 122064 5.39 -> 2.79) but more night-to-night
  excess: an error coherent within a night, consistent with a profile or
  trace-file effect. Next: the e2016a self-profile vs a fibre-flat
  profile, and the 2016 trace file vs the original's 2016-01-30 traces.

Decision: keep x04's 2016 flat; no archive re-run yet.

### Follow-up: fibre-flat profile and reference traces (flat2016, 278701f)

Same frozen chain and scoring, on the 402 frames taken before the
2016-11 realignment. Two variants:
- **fprof:** the fibre-flat profile replaces the 2016 self-profile.
- **trv02:** reference traces rebuilt the way the original v0.2 built
  them, from the four 2016-01-30 fibre flats, with a centre every 20
  columns and a 6th-order polynomial per trace. 94 of 116 traces were
  refitted; the faint and edge traces are kept.
  - They differ from x04's 2016 trace file mainly by per-trace offsets
    (median -0.28 px, up to 1.8 px), which x04's per-frame re-centring
    absorbs.
  - After removing a constant and slope per trace, the shapes differ by
    only 0.014 px (median), at most 0.06 px.

ML excess change vs x04, m/s, 95% CI:

| 2016 | fprof | trv02 |
|---|---|---|
| sigma Dra | -0.23 [-0.40, -0.12] | **-0.36 [-0.51, -0.25]** |
| HD 122064 | +0.03 [+0.01, +0.06] | -0.06 [-0.13, +0.01] |
| tau Cet | 0.00 | -0.01 |

- **Neither variant harms the exposures it leaves unchanged.** 2017 and
  later move by at most ±0.04 m/s.
- **The traces are the biggest lever found for 2016.** Once re-centred,
  trv02's final centres differ from x04's by only ~0.02 px rms, yet
  sigma Dra's excess moves by 0.36 m/s. The 2016 RVs are sensitive to
  trace-shape differences below 0.05 px.
- x04's 2016 trace file needs larger per-frame shifts than trv02 does
  (0.25 vs 0.17 px rms), so it matches the early-2016 frames worse.
- **Still unexplained:** relative to the original extraction, sigma Dra
  is +0.59 [+0.26, +0.93] m/s worse with trv02 and HD 122064 about
  +0.9. That is about 60% of sigma Dra's deficit and most of HD
  122064's.

**specfast requirement:** the trace reference must match the epoch
(rebuilt after every optical change). Trace-shape differences of
~0.02 px after re-centring reach the RVs at the 0.3 m/s level.

**Combinations (flat2016, 8460045).** ML excess change vs x04, m/s, 95%
CI:

| 2016 variant | sigma Dra vs x04 | sigma Dra vs original | HD 122064 vs x04 | HD 122064 unchanged 2017-03..12 |
|---|---|---|---|---|
| trv02 | -0.36 | +0.59 | -0.06 | -0.02 |
| trv02 + original wavelength | **-0.52 [-0.66, -0.38]** | **+0.43 [+0.14, +0.79]** | -0.15 [-0.25, -0.04] | **+0.34 [0.00, +0.77]** |
| per-frame traces (trfr) | -0.33 | +0.62 | -0.08 | -0.02 |
| trfr + original wavelength | -0.47 | +0.48 | -0.17 | +0.34 |

- **For sigma Dra the effects add** (-0.36 and -0.17 give -0.52).
- **The original wavelength solution always costs HD 122064's unchanged
  2017 exposures** (+0.31 to +0.75 across every variant that uses it).
  It acts through the era offsets the chain shares across eras. tau Cet
  2016 also gets slightly worse (+0.19, 11 nights).
- **Re-measuring the traces on every frame is no better than the static
  v0.2-style traces.** The lever is the reference trace shape, not
  per-frame tracking. That qualifies the requirement above: what
  matters is a trace reference that matches the epoch.

Decision for an x2-0.5 2016 re-extraction (not run): use trv02. The
original wavelength solution goes in only if the chain gets an
independent 2016 offset, so it can't leak into 2017.

Still unexplained: in 2016, relative to the original extraction,
sigma Dra is +0.43-0.59 m/s worse and HD 122064 about +0.85. Not
explained by the flat, the profile, the traces or the wavelength
solution.

## 2026-11-25: Why autofocus ran inside exposures, and why the FAU status keyword can't flag it

Of 789 (exposure, telescope) cases in 2016-2020 where a FAU autofocus run
ends inside a tau Cet, sigma Dra or HD 122064 exposure, the header's FAU
status at shutter open reads GUIDING in 760, ACQUIRING in 18 and is
missing in 11. A filter on that keyword would remove almost none of them.

Cause, from the legacy control code's history: from 2016-04 to 2020-01 each
telescope's thread ran coarse acquisition -> fine acquisition (which sets
the "acquired" flag) -> autofocus -> guiding. The spectrograph waited only
for every telescope's "acquired" flag, so the exposure started right after
fine acquisition and the autofocus ran during it, while the status
keyword (written at exposure start from the acquired and guiding flags)
read GUIDING. The guiding step then reset and re-acquired mid-exposure. A
2020-01 change put autofocus first and dropped the separate fine
acquisition, so from then on autofocus inside an exposure needs the
acquisition timeout to expire. (2018 headers also carry a misspelled
duplicate status keyword with the same values.)

Consequence: for 2016-04..2020-01 data the FAU status keyword cannot
identify affected telescopes; the FAU autofocus records or the guide-image
flux record are needed. specfast should take the per-telescope flux-time
record as the timing input and treat header status keywords as hints only.

## 2026-11-25: Spectrograph temperature sensors vs RV residuals (testbed branch thermal)

Sources: the PT100 logs (four 4-channel loggers, ~10 s sampling, 2016-02 on)
and the thermal-enclosure controller logs (2015-01 to 2019-12; the live
thermal-log share was unreachable). Channel map from the logger configs:
A1/A2 echelle side/top, A3 optical bench, A4 air in vacuum, B1 iodine-cell
enclosure (~27.8 C; not the 55 C cell heater), B2 input optics, B3/B4 CCD
water supply/return, C1 vacuum input window, C2 CCD shutter, C3 CCD mount,
C4 camera, D1 top of grism, D2 CCD invar table leg, D3 CCD housing, D4
vacuum input port (2016 only); enclosure air, table, HVAC and collimator
channels. Coverage of tau Cet exposures 93-96% in every era. Thermal
history: 25.06 +- 0.002 C per day until 2019-01; 24.5-25.9 C with 0.1-1 C
night-to-night swings from 2019-09; 21.7 C in 2020-09; ~25 C in 2022;
uncontrolled 20-23.7 C in 2024-26 (these excursions give the test power).

Header caveats: TEMPA1..D4 are single 10-s samples taken 0-25 s before the
exposure starts, not exposure averages. **The TEMPE01..12 header labels
are wrong**: the legacy control code reads column i+4 but labels it with
config entry i, so every label is shifted by four channels (TEMPE01,
labelled "air top south corner", is the outside average).

Method: per exposure, the sensor mean over the exposure, change within
it, dT/dt, change since the start of the night and change of the nightly
mean since the previous night; nightly weights 1/(e^2 + 1.8^2); residuals
and covariates detrended with a +-15-day running median, nights permuted
within era; family-wise correction over 140 tests per (star, era) and 24
families (2,744 tests in all). Inter-sensor correlation makes the null
count of nominal p < 0.05 hits large (median 58, 95th percentile 134 of
1,820); 187 observed is within it.

- **No sensor explains the nightly or within-night residuals** of tau Cet,
  sigma Dra or HD 122064: best corrected p 0.46 (nightly), 0.74 (within).
- **Echelle** (A1/A2), nightly, detrended: tau Cet +0.30 +- 0.38 m/s per C
  overall; 95% upper limit on its contribution 0.50 m/s (0.58 in 2018-19,
  1.1 in 2020+; only ~2 m/s in 2016-17, when the sensors barely moved).
  Held-out variance explained ~0.
- **Only lead, slow and confounded:** the 2016-04 enclosure set-point step
  (25.18 -> 24.96 C) coincides with a sigma Dra / HD 122064 drift
  (Feb-Jun 2016); it does not survive detrending or the correction.
- **No shared nightly shift between stars** observed on the same night
  (detrended): tau Cet x sigma Dra r = -0.09 (45 nights), tau Cet x HD
  122064 +0.05 (16), sigma Dra x HD 122064 -0.10 (51). If the ~1.4 m/s
  term were a nightly instrument state shared by all stars, tau Cet x
  sigma Dra would show r ~ +0.2.
- **Not random clock offsets.** A nightly clock error would scale with
  dBERV/dt; an ML fit of the nightly excess as a + sigma_t |dBERV/dt|
  gives no gain for tau Cet (sigma_t 7.5 s, dlnL 0.00) or sigma Dra, whose
  dBERV/dt is near zero yet whose excess is 3.1 m/s.

**Implication.** The ~1.4 m/s unexplained term is common to the four
telescopes but not to the stars observed that night: it lives in the
exposure of one star, not in a nightly instrument state. Candidates:
the star itself (NEID bounds tau Ceti at <= 0.6 m/s), or something
per-exposure and fibre-common that depends on that star's spectrum or
pointing (template x exposure conditions, per-exposure iodine/LSF/
wavelength freedom interacting with the star's lines).

## 2026-11-25: Iodine-cell temperature and the barycentric timing model

**Iodine-cell temperature vs nightly residuals** (x2-0.4 v5c nightly means,
weighted with the 1.8 m/s excess added in quadrature, permutation p):
tau Cet r = +0.01 (p = 0.93); sigma Dra +0.24; HD 122064 -0.09. The
logged cell temperature (I2TEMPA) has 0.1 C resolution and sits at the 55.0
C set point in 71% of exposures (range 54.6-55.2), so the test only rules
out a strong effect at the >0.1 C level. The permutation p for sigma Dra
overstates significance: its residuals have ~2 m/s red noise, and any
slow covariate correlates with them. The iodine-stage position (I2POSAF)
takes four values that change at 2016-12, 2019-10 and 2022-07, i.e. it is an
era marker already covered by the era zero-points; its residual
correlations (sigma Dra -0.30, HD 122064 -0.36, tau Cet +0.03) are
era-level, not nightly. tau Cet's nightly residuals show weak
correlations with CCD temperature (+0.16) and exposure time (-0.16); none
with bench temperature or spectrograph pressure.

**How timing enters the barycentric correction.** The test bed evaluates
the barycentric correction once, at the geometric midpoint, and the timing
correction shifts it to the flux-weighted midpoint, linearly (dv =
dBERV/dt x dt). It does not integrate the correction over the flux-time
profile. The neglected curvature term is 1/2 BERV'' var(t); for a uniform
exposure it is small: tau Cet (median 906 s) rms 0.03 m/s (range -0.06 to
+0.18), sigma Dra and HD 122064 (1800 s) rms 0.06-0.07 (up to +-0.14).
Gappy profiles change var(t) but keep it at the ~0.1-0.2 m/s level, far
below the ~1.4 m/s common term. For the mm/s goal it must still be done
properly: specfast releases raw redshifts with the flux-time record, and
EXOZIPPy's raw-redshift mode integrates the correction over it.

## 2026-11-25: End-to-end simulation of the tau Cet data set (testbed branch e2esim)

Question: can the v5 analysis chain by itself produce tau Cet's 1.78 m/s
common nightly excess?

**Simulation.** All 358 x2-0.4 tau Cet exposures rebuilt trace by trace
with their real headers, BERV, masks, flux, blaze and read noise; constant
true RV; fitted by the unchanged test-bed code and v5 chain (without the
timing and T2 regressions, which correct real effects). Truth: the real
fitted wavelengths with D and the static table S; NIST iodine interpolated
in optical depth on a 0.02 km/s grid; the per-era B-star LSF maps with
h3/h4; photon + read noise; the star = a stack of all 132 NEID tau Ceti
L2 frames with NEID's LSF removed (Wiener filter), which differs from the
DSST template by ~1% rms; tellurics from a fit to NEID's per-frame
telluric models with a random nightly water column. (A first round with
the Hinkle/Wallace telluric atlas injected fake micro-tellurics from the
atlas's own sub-1% noise: 4.04 m/s with a BERV slope the real data lack;
superseded.)

| Run | ML nightly excess (m/s) |
|---|---|
| real data, same chain | 1.78 [1.62, 1.95] |
| simulation, full | 1.97 [1.82, 2.14] (second seed 1.93) |
| noise only | 0.00 [0, 0.25] |
| truth star = DSST (no template mismatch) | 0.69 [0.53, 0.84] |
| half the template mismatch | 1.30 |
| iodine on the model's 0.25 km/s grid | 1.86 |
| LSF = the model's Gaussian | 1.75 |
| no tellurics | 2.13 |
| no static wavelength table S | 1.74 |
| + real-like per-exposure LSF variation | 2.14 |

Quadrature attribution: template mismatch 1.85; static wavelength table
0.92; static LSF asymmetry (h3/h4) 0.90-0.94; iodine atlas representation
0.65; tellurics ~0; real-like LSF variation 0.84 (the only term with a
per-telescope part). The simulation reproduces the real trace-level misfit
(median chi2_r 4.41 vs 4.61).

**Same size, different kind.** In the simulation the analysis error is a
fixed function of BERV: BERV-binned leave-one-out means explain 62% of it
(75% of the template part). In the real residuals the same test explains
only 10-16%. Even half the template mismatch leaves the series 41%
BERV-coherent, so the real template mismatch is at most ~0.4-0.5 of the
simulated one (the truth spectrum's own ~1% errors likely inflate it). The
simulated analysis error correlates with the real nightly residuals at r
~ +0.2-0.3, i.e. ~0.6-0.8 m/s of the simulated pattern is in the data.

**Conclusion.**
- The analysis accounts for ~1.0-1.2 m/s of the 1.78: non-template terms
  (S, LSF asymmetry, atlas, ~0.7 together) plus a template term of at most
  ~0.8.
- **~1.4 m/s is not produced by any simulated analysis term**: random
  night to night, common to all telescopes, not a function of BERV.
  Suspects: something shared by all fibres that changes nightly (the
  iodine cell or spectrograph state; shared timing or shutter;
  per-exposure detector-map changes common to all fibres; something in
  the extraction common to all traces).
- Fixes worth ~0.5-0.9 m/s each: an inferred template, per-era S and
  per-era LSF-asymmetry calibration. None reaches the remaining ~1.4.

**The formal errors are not photon errors.** They are ~2.2x the photon
errors, inflated by the per-trace misfit (noise-only: 0.90 m/s nightly;
with the misfit: 1.78). "Photon-limited within a night" in earlier entries
means at the level of these inflated errors; the true photon floor for tau
Cet is ~0.5 m/s nightly. The model misfit (chi2_r ~4.5 per trace) is itself
a target.

## 2026-11-25: Timing correction re-validated per star and era (testbed branch overfit)

Under the evaluation protocol (DESIGN.md): v5 residuals without timing
regressed on each timing variant's predicted shift, per star and era, with
a per-night random term (slope 1 = correction right, 0 = noise).

| dv_best slope | 2016 | 2017 | 2018-19 | 2020+ |
|---|---|---|---|---|
| tau Cet | 0.10 +- 0.27 | 0.63 +- 0.21 | 1.01 +- 0.12 | 0.97 +- 0.24 |
| sigma Dra | 0.69 +- 0.29 | -1.79 +- 0.58 (32 exp) | 1.10 +- 0.26 | - |
| HD 122064 | 0.13 +- 0.15 | 0.52 +- 0.29 | 1.03 +- 0.89 | - |

Pooled before / from 2018: tau Cet 0.47 +- 0.17 / 0.93 +- 0.10; sigma Dra
0.04 +- 0.25 / 1.08 +- 0.26; HD 122064 0.27 +- 0.14 / 1.04 +- 0.60.

- **The timing term is real from 2018 on** (slope ~1 for every star) and
  survives on a held-out half of tau Cet nights (-0.77 [-1.26, -0.13] m/s
  ML excess). In 2018-20 it accounts for ~2.3 m/s in quadrature of tau
  Cet's unweighted nightly rms and ~1.8 m/s of its ML excess. The
  autofocus-gap term is under-predicted there (slope 1.9-2.9).
- **Before 2018 it is not validated**: right sign, 0.1-0.6 of the
  predicted size, and it makes HD 122064 worse (+0.58 [+0.26, +0.94]). The
  exposure meter was alive throughout and dv_best is effectively the FAU
  flux x guide-coupling model in every era (r = 0.95-1.00 with the meter
  version), so the meter is not what changed. What changed at the 2018-12
  site trip was the guide system (new cameras and plate scale, refocused
  FAUs; before it the FAU images were broad and T2/T4 not focused at the
  fibre). Hypothesis (untested): before the trip the FAU flux did not track
  the light entering the fibre.
- **Applied only from 2018**, tau Cet's ML excess is 1.89 [1.72, 2.08]
  (original) / 1.83 [1.66, 2.01] (x04) m/s, against 1.75 / 1.81 with timing
  everywhere and 2.39 / 2.44 with none. HD 122064 improves 3.16 -> 2.61.
  Rule adopted: timing from 2018 only; the pre-2018 flux record must be
  re-modelled before use, not scaled by a fitted slope.
- 51 Peg could not be tested (no timing rows).

This supersedes the "autofocus inside exposures in 2016-20" attribution in
the timing entry: it holds for 2018-20 only.

## 2026-11-25: Original vs x2-0.4, and how much of the chain is tuned to noise (testbed branch overfit)

Question (JDE): the test bed's v5 chain scored best on the original
extraction and worse on the nominally better x2-0.4. Real (copy what was
better) or spurious (find how we fooled ourselves)?

**Paired differences** (x04 minus original, same exposures, night-block
bootstrap, 95% CI; ML nightly excess):
- tau Cet: +0.06 [-0.08, +0.19]; nightly rms +0.11 [-0.39, +0.69];
  within-night +0.22 [-0.35, +0.80]. **No difference.** The earlier
  "2.47 vs 3.04 within-night" compared two separate CIs on a 92-exposure
  subset.
- sigma Dra +0.44 [+0.25, +0.62]; HD 122064 +0.77 [+0.33, +1.23]. **Real,
  and all in 2016** (sigma Dra 2016 +0.95 [+0.67, +1.25]; 2017-19 equal or
  better on x04; post-2018 sigma Dra x04 better by 0.20). In 2016 x2-0.4
  uses the 2018-19 pixel-flat stack (x04 uses stacked flats in every era;
  2016 is the only era whose stack comes from another epoch). The 2016
  differences persist for weeks within a star, partly track BERV, and are
  not shared between stars on the same night: a flat-field or
  wavelength-solution signature, not the chain (inferred; re-extraction
  test pending).
- Nothing flips along the chain: the difference is set before any v5
  step. What flipped was the metric. Unweighted nightly rms favours x04
  (it rescues faint frames); weighted rms and ML excess favour the
  original (2016 bright frames). The extraction comparison and the
  three-way comparison used different metrics and were both right.
- x04 keeps more faint traces (median 64 vs 46 per exposure) whose
  residuals are 1.15-1.31x their errors; with identical traces HD 122064's
  deficit falls from +0.82 to +0.35.

**Tuning and optimism.** About 200 looks at the residuals went into the
chain, almost all on the original extraction and scored on tau Cet's
unweighted nightly rms. With a fast stand-in for the chain (matches it to
0.01-0.05 m/s on tau Cet), a menu of 14 breaks, 4 exclusions and 240
regressions, and greedy selection:
- **Cross-validation** (20 random night halves): in nightly rms, 60-75% of
  the in-sample gain is optimism (tau Cet +0.45 in sample, +0.12 out). In
  ML excess optimism is small (+0.40 vs +0.33). The actual v5 knob set,
  frozen, shows about zero optimism (+0.37 in, +0.33 out) and helps x04
  equally: it was not tuned to the original's noise.
- **Null test** (40 noise-only realisations with the real times,
  telescopes, errors and covariates): the same search adopts all 12
  allowed knobs every time and "improves" nightly rms by 0.10-0.15 m/s
  (95th percentile 0.34), ML excess by 0.00-0.03 (<= 0.07). So
  nightly-rms gains of 0.1-0.2 m/s from a search are not evidence; ML
  excess is a much more honest metric.
- **Held-out stars, step by step:** the breaks help only tau Cet (-0.30);
  exclusions and the T2 count slope do about nothing. **Timing helps tau
  Cet (-0.69) but hurts HD 122064** (+0.58 [+0.28, +0.94] original, +0.35
  x04), all pre-2018. The RV residuals regressed on the timing correction
  give a slope of ~0 for every star pre-2018 (tau Cet 0.51 +- 0.58, sigma
  Dra -0.51 +- 0.89, HD 122064 0.06 +- 0.63) but 0.92 +- 0.32 for tau Cet
  post-2018. The pre-2018 timing corrections are not supported by the RVs.
  51 Peg K is unchanged by every step.

**How we fooled ourselves:** (1) compared two separate CIs on different
exposure sets; (2) compared results scored with different metrics; (3)
scored chain choices on a metric that a pure-noise search improves by
~0.15 m/s; (4) accepted timing on tau Cet and reported "no significant
change" elsewhere, although it degrades HD 122064.

Consequences: the tau Cet excess of ~1.75-1.8 m/s stands (it is in ML
excess, which barely responds to tuning, and NEID independently rules out
the star). The timing term's attribution (FINDINGS "timing") needs
re-validation per star and era. The evaluation protocol is now in
DESIGN.md.

## 2026-11-25: Three-way comparison and the tau Cet budget on x2-0.4 (testbed branch threeway)

Legacy production pipeline vs the test bed's v5 chain on the original
extraction (fit_v5, reproduced bit-exactly) vs the same chain on x2-0.4
(timing dv_best, T2 count-slope regression, kiwispec.yaml per-telescope
breaks, CTI, era zero-points). Legacy RVs are time-stamped with the UTC
JD of the header midpoint (not BJD); legacy covers 2016-02..2019-01.

tau Cet, 153 exposures common to all three; nightly rms / within-night /
ML nightly excess, m/s:

| Period (exp / nights) | Legacy | v5, original | v5, x2-0.4 + CTI |
|---|---|---|---|
| 2016-17 (60 / 44) | 16.3 / 9.7 / 14.7 | 3.95 / 2.57 / 2.47 | 4.95 / 2.18 / 2.28 |
| 2018-07..2019-01 (92 / 59) | 5.03 / 8.85 / 4.15 | 2.26 / 2.47 / 1.53 | 2.39 / 3.04 / 1.66 |
| overall (153 / 104) | 11.6 / 9.1 / 9.2 | 3.16 / 2.50 / 1.83 | 3.75 / 2.79 / 1.85 |

Legacy's scatter is uncorrelated with the test bed's (r <= 0.2) and is not
photons (formal errors are similar): the 3-4x gain is the pipeline.

**tau Cet budget on x2-0.4 + CTI** (all 352 exposures 2016-2026):
- ML nightly excess **1.78 [1.62, 1.96] m/s** (original extraction 1.75):
  the extraction is not the limiting term.
- Within-night: photon-limited (excess 0.00, < 0.28 m/s).
- Common to all four telescopes: the per-telescope part is < 0.62 m/s
  (95%).
- **Not BERV or season**: r(nightly residual, BERV) = +0.08; removing a
  BERV slope and an annual sinusoid leaves 1.77. (The BERV/season
  dependence seen in the per-exposure LSF kernels of lsfillum is absorbed
  there, not left in the v5 residuals.)
- Photon floor 1.48 m/s per four-telescope exposure, 1.05 m/s nightly;
  only 15% of exposures have all four telescopes.

**Per-era B-star LSF maps (Be0) in the full chain:** worse for tau Cet
(excess 1.78 -> 2.08), neutral for HD 122064, slightly worse for sigma Dra
(3.07 -> 3.46). lsfillum's gain (4.92 -> 4.77) was on the uncorrected QD
baseline and does not survive the v5 corrections.

Other stars on x2-0.4: sigma Dra nightly 10.94 -> 8.68 and HD 122064 8.58
-> 6.83 (smaller era steps, cleaner faint frames), but their ML excess
rises on common exposures (2.67 -> 3.07; 3.13 -> 3.85). 51 Peg K = 55.34
+- 1.28 (rms 3.19). CTI is a 0.2 m/s effect.

**Count floor:** removing the RV code's 150-count floor lets dark or
unfed fibres into the fit (median error 2.6 -> 7.8 m/s). A floor of 100 e-
per exposure-telescope recovers all 21 lost HD 122064 frames and leaves
the weighted result unchanged; specfast should keep a per-telescope count
floor near that level.

## 2026-11-25: Whole-archive re-extraction x2-0.4 (testbed branch extract2)

Every KiwiSpec star, B-star and daytime frame in the observatory archive
through 2026-11-07 is re-extracted with x2-0.4: 21,735 OK, 2 failed (bad
raw files: one empty, one with no FITS header), 582 excluded (robofast
dry runs from 2026-11-08). x2-0.4 = x2-0.2 plus the long-term stacked bias
(479 nights), the kiwispec.yaml detector constants (gain 1.265 e-/ADU,
read noise 2.85 ADU, 4.8 ADU in 2016-03-22..04-01; saturation 62,000 ADU
raw; overscan handling and raw layout read from the data shape; warm-CCD
flag), and post-2018 era profiles. 12,575 frames (2016, and 2020 on) use
the 2018-19 pixel-flat stack because they have no usable slit flats.
Flags carried per frame: 1,031 warm CCD, 1,084 with no usable overscan
(era bias level), 8,426 with a saturated raw pixel, 3,265 with all four
telescopes dark. Cost 158 CPU-h; 100 GB of products.

Same-exposure comparison with the original extraction, same RV code (m/s;
unweighted rms / nightly / within-night):

| set | original | x2-0.4 |
|---|---|---|
| tau Cet pre-2018 (80 exp) | 5.66 / 6.08 / 3.14 | 5.75 / 6.30 / 3.06 |
| tau Cet post-2018 (251) | 4.20 / 3.96 / 2.83 | 4.13 / 4.07 / 2.43 |
| HD 122064 pre-2018 (202) | 6.65 / 7.34 / 5.06 | 5.69 / 6.01 / 3.89 |
| HD 122064 post-2018 (19) | 4.77 / 4.84 / 3.41 | 3.81 / 3.85 / 3.08 |

- Bright exposures are unchanged to about +-0.2 m/s; the gains are on
  faint exposures (HD 122064 pre-2018 nightly 7.34 -> 6.01). The extraction
  is not what limits tau Cet.
- Pulls 0.96-1.30 in every error class. 51 Peg K = 55.3 +- 1.7 (rms 3.9)
  against 54.3 +- 2.0 (rms 4.8). x2 recovers exposures the original lost
  (tau Cet post-2018: 271 vs 251).
- The T2 count-level slope (+8.0 +- 0.6 m/s/dex) survives the new
  extraction, so it is not an extraction artefact.
- Ten of 21 lost HD 122064 frames sit at the RV code's 150-count floor;
  removing the floor and weighting by errors recovers all 21 (an RV-side
  change, not yet made).

## 2026-11-25: NEID tau Ceti through specfast: the stellar floor and the MINERVA overlap

> **Caveat added 2026-12-03:** this run held NEID's L1 (per-day) wavelengths
> fixed. Those carry day-to-day local errors at 475-525 nm (FINDINGS
> 2026-12-03, "NEID's day-to-day wavelength changes cause the 475-525 nm
> segment offsets"); results here include that term until rerun with a
> **Correction added 2026-12-03:** the master wavelength file did change
> between 2023B and 2024B (DRIFTREF 20201216_v002 -> 20240902_v001); the
> 487-524 nm step below follows the masters' local difference (FINDINGS
> 2026-12-03 "NEID tau Ceti: within-night gap...").
> This run also held L1 wavelengths fixed; see FINDINGS 2026-12-03 on the
> static era map.

Public NEID L2 (DRP v1.5.2, one master wavelength solution): 132 frames,
2023B (12 nights), 2024B and 2025B (including 11 nights MINERVA also
observed); 124 pass an RV-blind cut on S/N and exposure-meter flux
variability. BERV range +-22 km/s. 2021B (DRP v1.5.3) left out.

specfast infer mode on 18 telluric-light orders (409-639 nm), one
template, L1 wavelengths fixed, one offset per season (segment offsets
split at 2024-03-01, below):

| | specfast | NEID CCF (DRP) |
|---|---|---|
| rms per exposure | 0.73 m/s | 0.86 m/s |
| within-night rms (formal) | 0.51 (0.32) | 0.46 (0.32) |
| rms of nightly means (expected) | 0.61 (0.23) | 0.80 (0.22) |
| night-to-night excess | **0.56** | **0.77** |
| BERV slope | -0.004 m/s per km/s (r -0.07) | -0.016 (r -0.28; ~0.7 m/s across the season) |

The two pipelines differ by 0.63 m/s per exposure (r = 0.69) and 0.55
m/s in nightly means (r = 0.72). The ~0.4 m/s within-night excess in
both is consistent with tau Ceti's p-modes and granulation in 60-110 s
exposures.

- **tau Ceti's stellar night-to-night floor is <= 0.6-0.8 m/s**: the whole
  NEID excess, an upper limit on the star (it includes NEID's own
  instrument and pipeline terms). This replaces the literature estimate
  (~0.7 m/s) with a measurement.
- **MINERVA's excess is not stellar.** On the 11 overlap nights MINERVA's
  nightly means (testbed v5) scatter 3.3 m/s (formal ~2.0; chi2 21 for 11
  nights) and correlate with NEID's at r = +0.08 and with specfast-on-NEID
  at r = -0.03. NEID scatters 0.96 and specfast 0.81 m/s on the same
  nights. Only 11 nights with 1-4 MINERVA exposures each, but a stellar
  signal of MINERVA's excess size (~1.8 m/s) would have shown.
- **Modify mode with the DSST prior** (7 orders, 501-631 nm) agrees with
  infer mode on the same orders to 0.27 m/s rms (formal 0.53), excess
  0.62 m/s. DSST segment zero points span +-100-185 m/s (the known DSST
  zero-point problem); inferred templates avoid it.
- **NEID's "BERV slope" is not a barycentric-correction error.** specfast
  applied NEID's own barycentric correction (z_bary from the L2 header;
  0.08 m/s rms difference from re-applying it), so both pipelines share it
  and it cancels in their difference, yet NEID minus specfast still trends.
  Within each season tau Ceti's BERV and time are correlated at r = -0.93
  to -0.98, so a BERV slope can't be told from a drift through the season.
  A within-season time trend fits NEID at least as well (0.0096 +- 0.0019
  m/s per day, about 1.3 m/s over a season; NEID minus specfast 0.0073 +-
  0.0014). With both terms fitted, neither is cleanly separated. The likely
  sources are in NEID's CCF RVs (mask and template mismatch, telluric
  contamination that moves with BERV) or a slow instrument or calibration
  drift that specfast's template fit absorbs differently. A wrong proper
  motion or coordinate would give a secular trend, not one that resets each
  season.
- **Not tellurics either (per-order test).** NEID's per-order CCF RVs
  (L2 CCFRVnnn) were fitted for a within-season trend (per-season offsets)
  and compared with each order's telluric content from NEID's own telluric
  model. The 55 telluric-free orders (< 2% of pixels below T = 0.999,
  mostly < 520 nm) carry the trend (weighted mean +0.53 +- 0.20 m/s per
  140 days); the 22 telluric orders do not (-0.05 +- 0.47); the per-order
  slope anticorrelates with telluric pixel fraction (r = -0.44). The
  trend repeats in both full seasons (NEID CCFRVMOD +1.13 and +1.25 m/s
  per season in 2023B and 2024B; specfast +0.08 and +0.28 on the same
  exposures; 2025B spans only 43 days). So it depends on the RV method
  (CCF with NEID's mask vs a template fit to the data) on the same L1
  spectra, not on the star, the barycentric correction or tellurics.
  Candidates still open: CCF mask and line-blend mismatch, CCF order
  weights, and detector-frame errors (wavelength solution, pixel
  structure), which move across the stellar lines as BERV changes.
- **Red orders with NEID's telluric model divided out** (584-787 nm):
  per-order scatter reaches the formal error (2.1 vs 2.1-2.4 m/s; NEID's
  per-order CCF RVs scatter 7-14 m/s there). This works on tau Ceti, not on
  the Sun, because the +-22 km/s BERV spread separates star from
  tellurics. A red-only RV still has a 1.07 m/s excess.
- **An era break inside one DRP version.** Orders at 487-524 nm step by
  +-4-5 m/s between 2023B and 2024B (same sign in 2024B and 2025B), with
  0.9-1.2 m/s within-night scatter and no BERV dependence, although the
  DRP version and master wavelength file are unchanged. Splitting segment
  offsets at 2024-03-01 brings per-block residuals from 1.87x to 1.39x
  formal. NEID eras, like KiwiSpec's, must be found in the data; the DRP
  version is not enough.

Not all red-order and DSST runs reached the 0.02 m/s tolerance in 6
sweeps (last changes 0.003-0.015 m/s).

## 2026-11-25: Why two implementations of the same model disagree (cross-start test, PR #10)

specfast (v5-equivalent: point sampling, linear iodine depth) and the
test bed (wavedist QD) fitted the same model to the same exposures differ
by ~1.1-1.5 m/s per exposure, partly common across telescopes. Test on 40
exposures (2017-2020, 2,431 traces), parameters mapped exactly between
the two parameterizations:

- **Not the optimisers.** Each code's own solution is its own chi2
  minimum (the other code's solution is worse by a median chi2 of 807 and
  959). Started from the other's solution, specfast returns to its own
  velocity within a median 0.002 m/s and the test bed within 0.06 m/s;
  the disagreement is unchanged (per trace 6.4 -> 6.3 m/s robust,
  per exposure 1.47 -> 1.55).
- **The test bed's optimiser adds a little noise.** Spread of converged
  velocity over starts at v +-50 m/s and wavelength +-0.1 px: test bed
  (scipy trf) median 0.067, 90th percentile 0.38 m/s; specfast
  (Gauss-Newton) 0.004 / 0.03 m/s. At most a few tenths of a m/s per
  exposure; fixable with tighter tolerances.
- **The models differ in how the iodine atlas is represented.** Switching
  specfast's conventions toward the test bed's one at a time (10
  exposures; per-trace / per-exposure robust sd of the difference):

  | specfast variant | per trace | per exposure |
  |---|---|---|
  | base | 5.31 | 2.41 |
  | kernel truncated at 4 sigma | 5.35 | 2.40 |
  | atlas interpolated in transmission, not optical depth | 3.48 | 2.75 |
  | model grid anchored per trace | 4.52 | 2.37 |
  | all three | 1.72 | 1.02 |

  The remaining 1.7 m/s per trace is probably the pixel window, which
  still differs on 27% of traces.

**Reading.** The NIST scan (0.23 km/s steps) resampled onto a 0.25 km/s
model grid is not converged: the interpolation choice (linear in T or in
tau) and the grid phase move a trace's velocity by 3-5 m/s and an
exposure's by ~1 m/s. Neither convention is "right"; a 0.0625 km/s grid
moves per-trace velocities by ~2 m/s in both codes. These per-exposure
differences are not the common nightly excess, though they are of
similar size: the fine grid leaves both codes' ML excess unchanged
(test bed 1.54 -> 1.54, specfast 1.84 -> 1.81 m/s). Practical
consequence: the atlas must be represented on its native samples (or
oversampled well beyond them) with a stated interpolation, and the
representation tested by grid phase and interpolation changes, not by
grid step alone.

## 2026-11-25: Static optical LSF vs per-exposure illumination kernel (testbed branch lsfillum)

Question (JDE): the LSF varies across each order; fix the optical part
and fit only the variable part (illumination, assumed constant across the
detector) per exposure. Does that remove the night-to-night excess?

**Verdict: no.** The per-exposure kernel makes nightly rms worse on
tau Cet and sigma Dra. The one clear gain is a static, per-era LSF map
built from the B stars (Be0, 1,136 B-star frames over 2016-2026, 50,153
trace fits): tau Cet nightly 4.92 -> 4.77 m/s, within-night 2.96 -> 2.78,
RV-level sqrt(chi2r) 1.62 -> 1.50, and the two-star era zero-point steps
fall from 9.6 / 11.7 to 1.7 / 2.7 m/s (part of the era steps is static
LSF-shape change). (These are on the wavedist QD baseline, not the v5
episode-corrected numbers.)

Two-star fit (tau Cet + sigma Dra zero-points); nightly / within-night /
sqrt(chi2r), m/s:

| Level | tau Cet | sigma Dra |
|---|---|---|
| base (wavedist QD) | 4.92 / 2.96 / 1.62 | 11.15 / 5.23 / 1.78 |
| A: Gaussian map + per-exposure width, h3 | 5.44 / 2.99 / 1.65 | 11.38 / 5.64 |
| B0: one static B-star map | 4.97 / 2.86 / 1.64 | 11.06 / 5.47 / 1.80 |
| B-pix: B0 + per-exposure kernel | 5.08 / 3.01 / 1.62 | 11.15 / 5.84 / 1.78 |
| C: kernel linear along/across orders | 5.16 / 2.95 / 1.61 | 11.35 / 5.98 |
| **Be0: per-era B-star maps, no kernel** | **4.77 / 2.78 / 1.50** | **10.95 / 5.42 / 1.80** |
| Be0 + kernel | 5.00 / 2.99 / 1.61 | 11.11 / 5.80 / 1.82 |
| Be0 + kernel + hierarchical prior | 4.66 / 2.83 / 1.52 | 11.00 / 5.40 / 1.78 |
| E: 3 B-star PCs per exposure | 6.72 / 3.00 / 1.76 | 11.50 / 5.72 / 1.87 |

Kernels are gated (exposure-tels with < 8 usable traces keep the static
map; ungated they run to their bounds and move RVs by up to 400 m/s).

- **Why a better LSF fit gives worse RVs.** Spectral chi2 falls at every
  step (median chi2_r 4.53 -> 4.29), but the kernel's RV moves (2.3 m/s
  per night) barely track the RV error (corr -0.16 nightly), and the
  B-star-basis kernel E moves RVs in a direction that correlates
  *positively* with the error (+0.32 nightly). The common-to-all-telescopes
  part of the fitted kernel tracks BERV and season (E's h3-like component:
  r = +0.42 with BERV, +0.40 with season). So on stellar frames the
  per-exposure "LSF" mostly absorbs a BERV- and season-dependent
  star-iodine mismatch (template), not the instrument. Real LSF changes
  are best captured as static per-era maps from the B stars.
- **h3 does not soak up velocity.** Injection on a real tau Cet frame: dh3
  +0.005 recovered as 0.00517 with a -0.27 m/s leak (vs +7.8 m/s with h3
  unfitted); a +5 m/s injection recovered as 4.70 with the kernel free and
  4.68 frozen. d<v>/dh3 = -16 m/s per 0.01, matching iodinfo.
- **The kernel is mostly constant across the detector** (JDE's assumption
  holds): along-order terms and the across-order h3 term are at noise. An
  across-order width term is real (sd 0.005-0.010 vs error 0.002) but
  RV-neutral.
- **Illumination vs thermal focus.** Per-exposure width follows throughput
  and seeing (FAU star size) more than temperature; only T3 is strongly
  covariate-driven (spectrograph pressure t = -5.9, iodine-cell
  temperature t = -3.4). Width-temperature slopes are significant per
  trace (57 of 92 cells, |t| > 3) but RV-neutral (map linear in bench
  temperature: 4.91 vs 4.94). B-star PCA: PC1 (76%) is a uniform width
  change common to all telescopes; PC2 (10%) is width varying across
  orders, red-heavy (the thermal-focus signature); PC3 (2.5%) is an h3/h4
  mix that differs by telescope. Velocity sensitivity per 1 sd of B-star
  variation: PC1 +0.25, PC2 +0.88, PC3 -1.68 m/s.
- **Known events seen in the kernel.** T2 at the 2018-12-17 break: dh3
  +0.009, width +0.019 (the per-era B-star maps independently show T2 h3
  going from +0.0004 to +0.0081, so a real LSF change). T2 feed deficit
  2018-10..12: dh3 -0.008. T1, T3, T4 show nothing at the T2 events.
- **HD 122064 is the exception.** Its 2016-20 data are dominated by T2
  feed problems, and the kernel genuinely corrects them: nightly 9.16 ->
  7.96 (within-night 6.49 -> 7.38); the kernel's RV change anticorrelates
  with the RV error (-0.44). 51 Peg: K stable (54.45 +- 1.53 -> 54.75 +-
  1.26), residual rms 3.64 -> 2.87.

**Decision for specfast:** the default LSF is a static per-era optical map
from the B stars (DESIGN.md "optics" frame). A per-exposure illumination
kernel stays available, off by default, under a hierarchical per
(telescope, era) prior, and only for exposures with enough traces; it
should be switched on where a feed problem is known (T2 2018). The
BERV/season mismatch it exposes belongs to the template (infer mode), not
the LSF.

Eras with no B-star frames fall back to the all-era map: e2016b, e2026,
and T4 in e2024. A consistent per-era run on the new extraction (x2) waits
for x2-0.4.

## 2026-11-25: NEID solar data through specfast (PR #9)

> **Caveat added 2026-12-03:** this run held NEID's L1 (per-day) wavelengths
> fixed. Those carry day-to-day local errors at 475-525 nm (FINDINGS
> 2026-12-03, "NEID's day-to-day wavelength changes cause the 475-525 nm
> segment offsets"); results here include that term until rerun with a
> static era map.

specfast reads NEID's public L1/L2 (converter and instrument description,
PR #9) and runs its template module with no iodine on the solar feed: six
clear days (40 x 55 s frames each), low activity 2021-04-03, 05-02, 05-29
(sunspot number 0-15) and high activity 2024-04-22, 05-17, 06-03 (SN
203-266). Infer mode, L1 wavelengths fixed, Gaussian LSF at R = 110k,
1024-px segments, 18 telluric-light orders (409-639 nm), one template per
NEID era.

| | 2021 (low activity) | 2024 (high activity) |
|---|---|---|
| rms(specfast - NEID DRP) per exposure | 0.33 m/s | 0.36 m/s |
| daily means: specfast / NEID / difference | 0.40 / 0.34 / 0.15 | 2.12 / 2.01 / 0.13 |
| within-day rms: specfast / NEID | 0.80 / 0.78 | 0.87 / 0.81 |
| formal error: specfast (18 orders) / NEID (77 orders) | 0.22 / 0.23 | 0.25 / 0.25 |
| residual / formal per segment | 1.13 | 1.12 |
| per-order scatter: specfast / NEID CCF | 0.7-1.7 / 1.8-3.7 | 0.8-1.8 / 2.2-4.5 |

- specfast matches NEID's pipeline to ~0.35 m/s per exposure and ~0.14
  m/s in daily means at equal formal error from a quarter of the orders;
  its clean orders are photon-limited (1.0-1.4x formal), NEID's per-order
  CCF scatter 2-3x. Modify mode (IAG solar atlas prior) agrees with infer
  mode to 0.02 m/s.
- **NEID needs era breaks too:** one template across 2021 and 2024
  inflates residuals to 2.8x formal; per-era templates (or per-(segment,
  era) offsets) fix it. Between the eras NEID's master wavelength solution
  changed and the instrument was recommissioned after the 2022 fire.
- **Red telluric orders are not photon-limited** (2-5x formal, drifting
  against NEID). The Sun's barycentric spread within a day (~0.14 km/s)
  can't separate template from tellurics (the separability check flags
  it), so solar tellurics need an external model.
- Template zero points against the IAG solar atlas are chromatic (+15..+25
  m/s at 600-750 nm, -15..-40 at 410-460 nm): the atlas's or NEID's
  absolute scale; open.
- Public solar data: 2021-01..2024-06 and 2025-02..2026-11, ~250 frames
  per day; L2 contains L1 plus tellurics, PWV, CCFs, activity indices, a
  chromatic exposure meter and per-order flux-weighted barycentric
  corrections. tau Ceti: 1188 public frames on 158 nights (not yet
  downloaded). L0 extraction scoped: it needs exactly G-CLEF's
  calibration path (per-fibre flats, 2D scattered light, fixed weights,
  comb-light subtraction, a comb pixel-position map).
- SDO/HMI activity references for the validation set were compiled from
  memory and still need verifying.

## 2026-11-25: Wavelength structure measured on B-star iodine frames (testbed branch bstarwave)

Test-bed branch `bstarwave` (private test-bed repo, afae175). 50,132
B-star traces from 892 frames (2016-2026); 2.61M independent 32-px
windows, each with a local shift fitted against the NIST atlas through the
per-era B-star LSF (no stellar template involved). Same-night pairs show the
formal window errors are ~1.18x too small.

| Model | chi2_r | Excess beyond noise (px / m/s) |
|---|---|---|
| Quadratic | 11.2 | 0.072 / 82 |
| Quadratic + D | 3.51 | 0.036 / 41 |
| Quartic + D | 2.69 | 0.029 / 34 |
| Sextic + D | 1.93 | 0.021 / 24 |
| Spline, 128-px knots + D | 1.83 | 0.017 / 20 |
| **Static table S (cross-fitted) + quadratic + D** | **1.62** | **0.018 / 21** |
| Static table + sextic + D | 1.55 | 0.016 / 19 |

- **JDE was right that the solution needs much more than a quadratic, but
  nearly all of it is static.** Same-night pairs (< 2.4 h) show nothing
  varying beyond noise; per-(tel, era) maps of ~0.04 px (48 m/s) have
  split-half r 0.87-0.98, are ~90% common to all telescopes (r 0.82-0.90),
  stable across eras (r 0.86-0.97), move with the spectrum across the
  remount (r 0.70-0.79 at the same wavelength vs 0.49-0.57 at the same
  pixel: optics or the iodine/LSF model, not the detector), and are
  identical for 8 different B stars (r 0.97-0.99). Largest in the red
  orders 19-23 and at order edges.
- **Per exposure:** higher-order terms are worth <= 1 m/s at exposure
  level; a small all-order degree 4-6 component (~0.01 px) correlates only
  with exposure time (untested, possibly count-level).
- **Cost in RV if left unmodelled:** 11-18 m/s rms per (tel, order) and
  21-35 m/s per quarter-segment, static, absorbed by the nuisance offsets;
  ~25 m/s of the 77-120 m/s static per-segment structure in star fits is
  wavelength, the rest template (as wavedist concluded). It predicts
  per-order BERV curves of ~4 m/s rms (stars cross it as BERV changes):
  weak match to bervcheck overall (r 0.16) but good in orders 8 and 19.
- **Stitching:** e2v CCD42-40-class, block layout unpublished. The pixel
  flat shows no stitch line crossing the dispersion (it can't see lines
  along the dispersion). Local step fits at 256/512/1024 multiples: no
  common detector step above ~0.01 px (signs flip across the remount;
  1536 is a marginal candidate). Predicted BERV errors from such steps
  0.6-1.0 m/s rms per order, uncorrelated with bervcheck. Stitching does
  not explain the BERV pattern.
- e2016c (Dec 2016-Apr 2017) B-star frames are unreliable (stale
  wavelengths); its map falls back to e2017.

Design consequence: wavelength = p + D(p) + S(tel, era, order, p) as
per-era calibration products from B stars, plus a per-exposure quadratic.
Product: kiwispec_wavestatic_v1.fits (collaboration-private results directory).

## 2026-11-24: Is the common nightly excess stellar? (testbed branch activity)

Test-bed branch `activity` (private test-bed repo, 5f054de). Chain =
episodes v5 (reproduced exactly).

**Literature (compiled by an agent; citations to be verified before use):**

| | tau Cet | sigma Dra | HD 122064 |
|---|---|---|---|
| Type, log R'HK | G8V, -4.96, flat, no cycle | K0V, -4.81, ~6 yr cycle (RV K ~2.0 m/s, correlated with S) | K3V, -4.83..-4.95, 12.8 yr cycle (RV K ~1.75 m/s at ~3100 d, attributed to activity) |
| Survey precision | HARPS ~0.9 m/s nightly; ESPRESSO ~0.7 | APF jitter ~0.6 m/s | HIRES floor 1-2 m/s |
| Expected stellar total at MINERVA cadence | ~0.7 m/s | 1.0-1.7 m/s | 0.8-1.2 m/s |
| Observed nightly excess | 1.75 | 2.66 | 3.13 |

So stellar activity is ~15% of tau Cet's excess variance and roughly half
of the other two (cycle terms dominate). tau Cet's 0.6-0.9 m/s red noise
matches the stellar prediction; the ~2 m/s red noise of sigma Dra and HD
122064 is ~2x it. p-modes are negligible for 15-30 min exposures.

**Diagnostics:**
- **Telescope-split test** (random halves of each exposure's telescopes;
  their covariance is noise-free): common nightly signal 1.79 / 2.72 /
  2.91 m/s, matching the ML excess. The excess is entirely common.
- **Chromatic RV:** a spot predicts ~-0.09 of the RV per 100 nm over
  500-620 nm, 6-15x below the per-night slope noise (5-8 m/s per 100 nm):
  chromatic RV cannot see activity in this band at this S/N. There is a
  common chromatic nightly term (3-5 m/s per 100 nm), but it does not track
  the RV excess (tau Cet kappa +0.4 +/- 1.2; sigma Dra -1.0 +/- 0.5, ~10x the
  spot prediction and look-elsewhere level).
- **Order structure:** a common, non-achromatic per-order nightly scatter of
  ~8-10 m/s per order (tau Cet), uncorrelated with the excess (|r| < 0.2),
  mostly cancelling in the exposure RV; partly the BERV pattern.
  Instrumental or template-related, not stellar.
- **Frame-separated shape terms** (instrument LSF width/skew vs star-only
  broadening/skew/line depth, by joint residual projection): all vary night
  to night far beyond noise, mostly in common across telescopes; none
  correlates with the excess (|z| <= 2.0).
- **Line groups** (depth, colour, from ~1000-2000 template lines) and **Na D
  / Mg b core indices:** null against the excess (one 2.7 sd hit, sigma Dra
  Na D1 on 49 nights, at look-elsewhere level).
- **Held-out checks** (train on alternate seasons): shape-term and
  chromatic regressions and activity-selected line masks give no
  consistent gain against random masks of equal weight.

Verdict: the common nightly excess is mostly not stellar for tau Cet
(and about half stellar for sigma Dra and HD 122064). It is achromatic and
common to all telescopes, which points at spectrograph- or analysis-side
terms shared by every fibre: the wavelength/LSF model, the iodine model,
the template, or a common instrument mode. Large instrument-common nightly
modes exist (chromatic slope, per-order scatter, LSF width, line depth)
and must be modelled as instrument terms before any stellar attribution.
Stellar mitigation is validated on NEID solar data first.

## 2026-11-24: T2/T3 episodes and the tau Cet budget (testbed branch episodes)

Test-bed branch `episodes` (private test-bed repo, 4a40185). Per-telescope
differentials (each telescope minus the weighted mean of the others in the
same exposure, timing-corrected), pooled over tau Cet, sigma Dra and HD
122064, segmented for mean and scatter changes (penalty from shuffled
series).

- **The chain was not applying kiwispec.yaml's per-telescope breaks or
  exclusions** (only branch telbreaks had them). Applied: tau Cet nightly
  4.30 -> 4.13 m/s, sigma Dra 11.25 -> 10.94, HD 122064 9.01 -> 8.59.
- **Episodes:**

  | Episode | Telescope, dates | Step / extra scatter | Cause | Remedy |
  |---|---|---|---|---|
  | E1 | T2, 2018-10-10..12-09 | -10.0 +/- 1.0 m/s, 4.2 m/s scatter (tracks guide offset, +11 m/s per arcsec) | T2 feed between the 2018-09 and 2018-12 trips (FAU star size 5.5" vs 1.5", throughput -1.1 dex, h3 -0.009) | the yaml 2018-12-17 break |
  | E2 | T2, at the 2018-12 trip | +1.7 | ZWO cameras and refocus | the yaml break |
  | E4 | T2 vs T1, 2025-12-10..2026-01-12 | -4.7 +/- 1.1 | T2 throughput down ~0.3 dex from 12-10; unidentified | a break (no gain on tau Cet) |
  | T2 count slope | T2 after 2018-12 | +3.8 m/s/dex | count-level, T2 only (not CTI) | regression, 0.33 m/s |

  T3 has no episode in any star. After the fixes every telescope's
  differential is consistent with its errors (chi2_r 0.92-1.02).
- **Why T2 and T3 looked 2x worse:** the per-telescope figure was an
  unweighted rms, and T2/T3 have more low-throughput nights (18% of T3
  nights have errors > 8 m/s). Their remaining rms matches formal errors
  plus the common excess to ~15%.

**tau Cet budget after timing, breaks and regressions (m/s):**

| | Nightly | Within-night |
|---|---|---|
| Observed rms (unweighted) | 4.12 | 2.56 |
| Weighted rms | 2.42 | |
| Formal (photon) error, median | 1.79 | 2.05 per exposure |
| ML excess beyond formal | **1.75 [1.58, 1.93]** | **0.00 (< 0.33)** |

- The unweighted nightly rms is mostly photon noise from a few faint
  nights: 7 nights above 10 m/s (3%) contribute ~2.9 m/s in quadrature.
- Formal errors are photon errors x 0.85 on every telescope; rms(z) 0.98
  on good nights.
- Quadrature contributions removed from the nightly excess: timing 1.83
  (ML; 2.39 on the unweighted rms), the per-telescope breaks 1.06, the T2
  count slope 0.33; exclusions ~0.
- **What remains: a nightly excess of ~1.75 m/s, the same on all four
  telescopes** (per-telescope part < 0.64 m/s at 95%). Within a night the
  data are photon-limited. sigma Dra and HD 122064 have ML nightly excess
  2.66 and 3.13 m/s (weighted rms 3.0, 3.5), within-night 0.
- Photon floor with four healthy telescopes at T1/T4 counts: 1.51 m/s per
  exposure, ~1.07 nightly at 2 exposures; with the 1.75 excess, ~2.05
  nightly. Today the median exposure has 3 telescopes; 16% have all four.

Verdict: tau Cet's error is photon noise within a night plus a ~1.75 m/s
night-to-night term common to all telescopes. That common term is the
limiting systematic; candidates are the star, the templates (the
BERV-dependent pattern is ~1.1 of it), the wavelength/LSF model and an
instrument common mode. Report weighted or ML nightly statistics, and make
the per-telescope breaks part of the standard chain.

### Follow-up: is the 1.75 m/s excess real, and does binning help? (2026-11-24)

- **Not a gain error.** The formal errors are fitted photon errors x 0.85
  (beta, the same on every telescope), and the within-night scatter matches
  them (excess 0.00, < 0.33 m/s). So the error scale is calibrated on the
  data. To absorb a 1.75 m/s nightly excess on 1.79 m/s formal errors they
  would have to be 1.4x larger, i.e. the gain wrong by ~2x; the PTC gain
  (1.265 e-/ADU) and the legacy value (1.30) agree to 3%.
- **Binning in time** (weighted bins of nights with formal error < 5 m/s,
  after all fixes; compared with simulated white noise of formal error +
  the fitted nightly excess, same sampling):

  | Bin (days) | tau Cet wrms | white | sigma Dra wrms | white | HD 122064 wrms | white |
  |---|---|---|---|---|---|---|
  | 1 | 2.31 | 2.21 | 2.83 | 2.85 | 3.24 | 3.40 |
  | 16 | 1.38 | 1.02 | 2.49 | 1.21 | 2.56 | 1.53 |
  | 64 | 1.11 | 0.73 | 2.24 | 0.73 | 2.21 | 0.97 |
  | 256 | 0.79 | 0.54 | 1.72 | 0.43 | 1.03 | 0.59 |

  tau Cet averages down to ~1 m/s on months and ~0.8 m/s per ~year bin,
  with a red component of ~0.6-0.9 m/s beyond white on 16-256 day scales.
  sigma Dra and HD 122064 carry ~2 m/s of red noise on weeks to months
  (stellar activity is a candidate: era zero-points already remove the
  common instrument mode at era level). Cross-star correlation of binned
  residuals is inconclusive (5-14 overlapping bins). Results:
  work/results/allan/ (collaboration-private).

## 2026-11-24: Charge-transfer inefficiency (testbed branch cti)

Test-bed branch `cti` (private test-bed repo, 5c2a42b).
- **Geometry:** dispersion runs along the serial register; the single
  amplifier is at the blue end of every order, so a pixel makes 51-2098
  serial transfers and deferred charge trails redward. Cross-dispersion
  is the parallel direction (shifts no wavelengths to first order).
- **CTE per era (serial EPER, 2016-2026):** charge lost per transfer
  ~4e-6 at 1k ADU, ~1.3e-6 at 10k (CTE 0.999995 / 0.9999987); deferred
  charge ~9 ADU x (S / 1000 ADU)^0.5 per row; trail 2.5e-4 S exp(-k/2.2) +
  1.5e-4 S exp(-k/18-24). No era trend beyond +/-30% and no CCD-temperature
  dependence over -85..-90 C. Parallel CTI not measurable.
- **Prediction (specfast forward model, trap model calibrated to EPER):**
  an apparent redshift falling with counts, +0.24..+0.29 m/s at tau Cet's
  ~1e4 ADU per column; slope -0.2 to -0.46 m/s/dex locally (worst case -0.7
  to -1.2), identical for all telescopes.
- **Observed:** the count slope is T2-only (tau Cet T2 +2.8 +/- 1.1,
  sigma Dra +5.6 +/- 1.0 m/s/dex; T1, T3, T4 consistent with zero), positive,
  and has no dependence on the number of transfers (by order or quarter
  along the order). The across-night exposure slope vanishes within nights
  (a time confound).
- **Trace-level correction:** tau Cet nightly 4.87 -> 4.92 m/s (slightly
  worse); quadrature contribution ~0.26 m/s nightly, ~0.12 within-night
  (sigma Dra 0.44, HD 122064 0.35 nightly).

Verdict: CTI is real and minor (< 0.3 m/s at MINERVA's counts); the T2
count slope is a T2-specific feed effect, not the detector. A per-pixel
CTI term belongs in specfast's detector frame for faint targets and for
G-CLEF, not in MINERVA's bright-star budget.

## 2026-11-24: Timing errors: photon-weighted midpoints (testbed branch timing)

Test-bed branch `timing` (private test-bed repo, commit 764360e). A
midpoint error dt gives an RV error (d v_bary/dt) dt; the rotation term
d v_bary/dt = v_rot w cos(HA) cos(dec) peaks at the meridian (it does not
change sign there; the velocity does). Median |rate|: tau Cet 2.8 cm/s
per s, sigma Dra 0.8, HD 122064 1.4. Correction applied: the full
flux-weighted average of v_bary over the exposure minus v_bary at the
header midpoint (DATE-OBS + EXPTIME/2).

Midpoint sources:
- **Exposure meter (2016-02..2020-09, all 873 exposures):** one
  photon-counting PMT on a pick-off in the collimated beam, i.e. all four
  fibres summed; 1 s gates time-tagged on the spectrograph PC (the same
  clock as DATE-OBS); not gated by the shutter. tau Cet ~1100 c/s against
  ~20 background. Flux-weighted minus geometric epoch: robust sigma / rms
  37 / 73 s (tau Cet), 53 / 167 (sigma Dra), 51 / 110 (HD 122064). In ~30%
  of tau Cet and sigma Dra exposures the summed rate is below half its
  median in the first 10 s (~20% at 250 s): acquisition and autofocus were
  still running ~30 s after DATE-OBS.
- **FAU photometry x guide-log coupling (per telescope):** guide gaps
  over 100 s in 22-43% of (exposure, telescope) pairs per year in
  2016-2020, 0-8% after.
- **Clocks:** spectrograph PC vs the NTP-synced gateway, from 7,624
  backlight events: +0.7 s (sd 0.3) normally; 42-61 s behind and
  free-running 2016-12-12..2017-01-12; 7.6 s behind on 2018-12-29 (43
  exposures, 0.1-1.4 m/s; corrected).

tau Cet, wavedist QD level 1 (baseline nightly / within / total 4.92 /
2.96 / 4.76 m/s):

| Source | Predicted -> observed slope (within / nightly) | Refit nightly / within / total |
|---|---|---|
| Exposure meter (summed) | 1.10 +/- 0.14 / 0.85 +/- 0.17 | 4.67 / 2.62 / 4.46 |
| Meter split per telescope by the guide model | 1.00 +/- 0.13 / 0.95 +/- 0.14 | 4.45 / 2.62 / 4.31 |
| FAU flux x guide coupling | 0.92 +/- 0.12 / 0.96 +/- 0.13 | 4.36 / 2.64 / 4.20 |
| Best (split meter 2016-20, else FAU model; + clock) | | **4.30 / 2.65 / 4.12** |

- No fitted parameter; slopes ~1. Shuffled nulls (500 each): within-night
  3.20-3.26 vs 2.62 observed; nightly 5.17-5.32 vs 4.43-4.69 (p < 0.002).
  Dropping the 20 largest corrections keeps the gain.
- The per-telescope differential part is detected (slope 1.03 +/- 0.26;
  T1 1.85, T2 1.11, T3 1.26, T4 ~0).
- tau Cet's within-night trend with hour angle (-0.15 +/- 0.06 m/s per
  hour) disappears (-0.01 +/- 0.06).
- sigma Dra and HD 122064: no significant change (rates 3-4x lower,
  predicted 0.6-1.5 m/s against 5-11 m/s of other scatter).
- **Quadrature contribution, tau Cet:** nightly 2.26 +/- 0.49 m/s,
  within-night 1.30 +/- 0.76 (2016-2020: 2.30 and 1.74). Post-2020 typical
  timing error ~0.6 m/s, apart from three lost-guiding exposures (6.5-7.8
  m/s). This is the earlier flux-midpoint gain (4.63 -> 4.00, 2.3 m/s in
  quadrature).

Verdict: timing is a measured term, about a third of tau Cet's nightly
variance, and the largest single one identified so far. For robofast:
per-telescope flux logging (guider flux and offsets on every frame, no
gaps while headers are collected), no shutter until every telescope is
acquired and guiding, a flux-weighted midpoint and flux-weighted v_bary
per telescope in the header (or the record itself, for the raw-redshift
release), NTP on every PC with an alarm above 0.5 s, shutter times from
the camera hardware.

### Follow-up: FAU flux as a fibre-coupling record, and confocality (timing, adbf6df)

- **Guide gaps were autofocus.** 788 FAU autofocus runs end inside
  2016-2020 RV exposures, a median 176 s after shutter open; the header
  DEFOCUS values (-1.5, -1.2, -0.8, +1.5 mm) are autofocus steps caught by
  the header read. This is the main cause of the timing term.
- **Sandberg's 2016 method** (aperture at XFIBER/YFIBER, flux-weighted
  v_bary over FAU frames; JDE's undergraduate project): as run (10 px
  radius = 3.3" in 2016-18) it works but trails our FAU source (tau Cet
  refit nightly 4.55 vs 4.36); with a fibre-sized aperture his signed
  weights fail (epochs far outside the exposure). Guider plate scale
  0.334"/px to 2018-12-15, 0.265 after; fibre radius 3.4 / 4.3 px.
- **Coupling profile fitted to the exposure meter** (2016-2020, tau Cet and
  sigma Dra, 491 exposures): the meter is best predicted by a narrow kernel
  centred within ~1" of the fibre position (Gaussian sigma 0.5" or the
  fibre disc, R^2 0.915 with offsets; total star flux 0.71; rings never
  win). Timing with it: tau Cet refit nightly 4.34, within 2.61 (baseline
  4.92 / 2.96), slope ~1, quadrature 2.21 +/- 0.49 nightly. No FAU source
  is "as good as the meter" (R^2 of epoch offsets 0.6-0.77).
- **Confocality.** Autofocus sweeps inside exposures (558 runs) put the
  fibre's best focus within ~100 um of the guider's (330 um at f/6.6 blurs
  by one fibre diameter) for T2, T3 and T4, stable across eras. **T1 looks
  defocused at the fibre by +600-900 um** in both camera eras, and its
  coupling-vs-seeing slope in 2016-18 prefers a blurred (~8") fibre image.
  T2 was badly defocused in 2018 (FAU half-flux size 10.7"; the E1
  episode).
- So a FAU-based per-telescope flux record is trustworthy for timing if it
  uses a small kernel on the fibre and every frame. For robofast: no
  autofocus during science exposures; log every FAU frame with a
  fibre-centred flux; re-measure each telescope's fibre-to-guider focus
  offset (T1 first).

### Follow-up: 2016 fibre rasters and the 2016-02-05 backlight series (timing, 11e0e2d)

- **Rasters found** (JDE with Samson Johnson, spring 2016): the 2016 guide
  loop logged "applying offset to fiber position (x,y)" each cycle, and on
  2016-03-10 (T1, T2), 03-11 (T3), 03-31, 04-01, 04-02 (T2, T4) and 04-27
  (T4) it stepped through grids. The exposure meter (not gated by the
  shutter) recorded the fibre-coupled light throughout.
- **Coupling maps** (meter / FAU flux against star-fibre offset, fitted
  with the 2.3" octagon convolved with the image the fibre sees):

  | Night, tel | Peak vs logged fibre (") | FAU core FWHM (") | Extra blur at the fibre (disc D, ") | Quality |
  |---|---|---|---|---|
  | 03-10 T1 | (+0.2, -0.5) | 4.1 | < 1.4 (confocal) | good |
  | 03-10 T2 (1-D) | (-0.1, +0.1) | 3.7 | 5.5-6 | good |
  | 04-02 T2 | (-1.1, +0.2) | 4.2 | 7.5 | clean map |
  | 04-02 T4 | (+2.8, +1.7) | 3.1 (saturated) | ~3 | fair |
  | 03-31 T4 | (+1.2..+2.9, +1.4..+2.7) | 3.9 | ~6 | degenerate |
  | 03-11 T3 | (-0.2, -0.2) | 4.6 | unconstrained | other tels dominate the meter |

  Scintillation gives chi2_r 3-30, so the errors are underestimated. FAU
  images in early 2016 were broad (3.7-4.6" core FWHM, vs ~3" from 2017).
  No spectra were taken while stepping, so there is no RV-vs-offset slope.
- **Backlight series 2016-02-05:** the index 73-92 is the I2 stage
  position (mm), not a focus scan. Backlit fibre spot at its brightest: T2
  near a sharp fibre image (half-flux radius 0.9"); T3 moderately blurred
  (1.4"); T1 blurred (1.8", ~2.2x ideal); T4 worst (2.1", with a halo).
- **Reading:** alignment changed after spring 2016. T2 and T4 were
  blurred at the fibre then but T2 is confocal in 2017-20 (autofocus
  test); T1 was confocal in March 2016 but is +600-900 um out in 2017-20.
  JDE: every FAU has been refocused since. T1's current state is on the
  site-visit list.

## 2026-11-24: Legacy production pipeline, tau Cet baseline

The legacy Doppler code's last tau Cet output (run 2019-04-29 on the
gateway; per-telescope RVs, 441 rows, 211 exposures, 2016-02-09 to
2019-01-28) was binned the way the test bed bins: per-telescope offsets
(weighted), exposure = weighted mean over telescopes, nightly = rms of
weighted nightly means. Median exposure error 3.0-3.2 m/s.

| Selection | Exposures / nights | Nightly rms | Within-night rms |
|---|---|---|---|
| all | 211 / 121 | 19.5 | 15.3 |
| error < 10 m/s | 193 / 116 | 11.5 (10.8 with per-era offsets) | 10.4 |
| error < 6 m/s | 177 / 107 | 8.2 (7.1 with per-era offsets) | 6.5 |
| error < 6, 2018-19 only | 89 / 62 | 5.3 | 4.0 |
| error < 10, by year: 2016 / 2017 / 2018 / 2019 | | 8.3 / 15.4 / 6.5 / 3.5 | 13.5 / 4.2 / 5.6 / 2.2 |

The test bed on the original extractions gives 4.6 m/s nightly over all
331 exposures (2016-2026), ~6.1 pre-2018 and 3.7-3.8 post-2018, so the
reimplementation is already 1.5-2x better than legacy over the legacy
span, mostly through the within-night scatter (legacy 6.5-10 m/s against
~3). The selections differ (legacy rows cut on its own errors; the test
bed on its gates), so this is a baseline, not a matched comparison; a
matched-exposure comparison is still to do. Files: legacy_rv results
directory (collaboration-private).

## 2026-11-24: Do residuals depend on barycentric velocity? (testbed branch bervcheck)

Test-bed branch `bervcheck` (private test-bed repo, commit 7a43294), on the
wavedist level-1 joint fits (quadratic wavelength; Q + D agrees to ~10%).
BERV rebuilt from the fitted velocity shift. Nulls: BERV shuffled within
season; BERV series rotated within season (keeps slow drifts, the honest
null); cross-season reproducibility of the BERV curve.

- **Per order, yes.** Residuals carry a BERV-dependent pattern of 4-7 m/s
  per order (4 km/s bins; sigma Dra 2.5), significant against the rotate
  null (tau Cet +9.8 sd, HD 122064 +6-7 sd), repeating from season to
  season (tau Cet r 0.58, HD 122064 0.42-0.46; sigma Dra 0.26, marginal,
  its BERV range is only +/-4.7 km/s and most of its signal is drift).
  Mostly non-linear in BERV; largest in orders 17-23 (11-15 m/s for tau
  Cet); common to all four telescopes.
- **Mostly not template-specific.** HD 122064 with rj08 vs rj122 on the
  same 12,396 traces: the per-order BERV curves correlate at r 0.98. The
  template-dependent part (rj08 - rj122) is ~1.6 m/s per order and ~0.75
  m/s rms in the exposure RV.
- **Small in the exposure RVs.** The per-order patterns largely cancel when
  orders combine. BERV terms explain 8 +/- 5% of tau Cet's night-to-night
  excess variance (~1.1 of 3.8 m/s; 95% upper limit ~1.7 m/s; not
  significant within a season), ~3% for sigma Dra, ~0 for HD 122064.
- **Confounders.** The pattern survives demeaning per (tel, order,
  season) and does not line up across stars in day of year (no annual
  instrument cycle); partial regression on airmass and temperature leaves
  the slopes unchanged. Tellurics were not tested.
- **Cause of the template-independent ~95% is open:** a detector-frame
  error (the template-module injection test shows exactly this signature:
  static pixel errors give BERV-repeating, telescope-common errors), the
  LSF or wavelength model acting on the stellar lines, tellurics, or an
  error shared by both DSSTs of the same star (both are deconvolved
  spectra of HD 122064). Pixel shift vs BERV across stars was
  inconclusive (only two stars overlap).

Verdict: most of tau Cet's 3.8 m/s night-to-night excess is not BERV
related. Inferred templates remain the right design (they remove the
40-100 m/s zero-points and serve stars without DSSTs) but will not by
themselves fix MINERVA's nightly scatter. Next checks on this pattern:
the per-order BERV curve against a model of tellurics and against the
detector-frame hypothesis once a pixel map exists (flats), and against
an inferred template (PR #7) on real data.

## 2026-11-24: Template inference module, injection tests (specfast PR #7)

Module `specfast.doppler.template`: per-order template on a fine ln(lambda)
grid (oversample 4), modes modify (prior + regularized correction, per-order
zero points as template properties) and infer (flat start); alternating
solver (block Gauss-Newton, banded sparse template solve, observatory
corrections, optional detector map); components for the star, iodine (with
learned correction), tellurics (dry x airmass, fitted water) and the
detector frame (pixel-edge offsets dx(p), response), the last kept separate
from the optics; an automatic separability check. Synthetic truth only.

- **MINERVA-like** (star + iodine, BERV +/-25 km/s, S/N ~140; slow run 4
  orders x 400 px x 24 exposures). Modify from a DSST-like prior with order
  zero points off by up to ~100 m/s and line depths 10% wrong: template
  error 0.0057 (prior 0.0157), zero points recovered to -4.9..+2.5 m/s,
  order offsets 34 -> 0.25 m/s, RVs unbiased (BERV slope -0.11 +/- 0.13
  m/s per km/s). Infer from flat: template error 0.0055, zero points +/-11
  m/s (relative RVs only), same RV scatter.
- **G-CLEF-like** (no iodine, comb-known wavelengths, noise-free,
  micro-tellurics < 1% deep): modelled tellurics leave 0.06-0.19 m/s;
  masking at T < 0.98 leaves 4.1-4.6 m/s, matching the predicted
  first-order bias (r 0.98-0.99). The size depends on the injected line
  list; the point is that masking is not a 10 cm/s option.
- **Detector frame**: dx of 5e-3 px rms plus a 0.02 px stitching step,
  ignored, gives 1.74 m/s RV errors that repeat at equal BERV (r 0.999)
  and bend the template; supplied as a calibration, they vanish. Fitting
  the map from the star data alone recovers it only partly (r 0.3-0.5;
  1.7 -> 1.3-1.6 m/s): the detector map must be a calibration product.
- **Degeneracy**: a BERV spread of +/-0.2 km/s is flagged (star vs
  observatory and star vs detector unseparable); +/-25 km/s is not.

Limits: the alternation converges slowly (~0.6 per sweep; ~0.5 m/s
changes persist after 6 sweeps noise-free), so the joint sparse solve is
needed for 10 cm/s; one velocity per (exposure, order), no per-segment
velocities or per-(telescope, order) offsets yet; diagonal template
sigma; no sky or charge-transfer terms; formal RV sigma slightly
conservative (rms/sigma 0.6-0.9). Not yet run on real data: needs a
driver from ExtractedSpectrum files and an on-disk template product.

## 2026-11-23: specfast skeleton and the injection test (PR #1)

- A self-consistent synthetic test (star with 3 km/s lines plus a dense
  iodine forest, K = 50 m/s, barycentric shifts to +/-30 km/s; v, iodine
  strength, cubic wavelength and quadratic continuum free) recovers K to
  -7e-8 noise-free, and -1.5e-5 when the truth is made on a 5x finer grid.
  Noisy pulls have std 0.99-1.00.
- **Pixel integration matters at the test bed's grid.** A piecewise-linear
  (trapezoid) pixel integral on a 0.25 km/s grid biases K by -0.3% and
  leaves ~0.1 m/s rms of barycentric-dependent error; the size scales with
  the stellar line width, not the iodine's. The integral of a cubic Hermite
  interpolant cuts it ~200x at the same cost; specfast uses it.
- So the test bed's 96.5% recovery is not a property of a self-consistent
  forward model: it is model mismatch (template, atlas or LSF), with at
  most ~0.3% from the pixel integration if the test bed integrates the
  same way (unchecked).

## 2026-11-23: KiwiSpec detector and order constants (specfast PR #2)

- **Echelle orders:** m = 122 - product index (0..28 -> 122..94); m*lambda
  is constant to 1e-5 across orders. A 31.6 l/mm R4 echelle. Pipeline
  wavelengths are vacuum. The arm covers 498.9-648.9 nm; RV orders 1-23
  cover 503.0-619.9 nm.
- **The unassigned trace (trace 0) is T4 of m = 123**, one order bluer than
  product order 0 (single-fibre flats, trace gaps and spectra agree). At
  the red edge, m = 94 keeps only T1 (T3 of index 28 is off the chip in
  every era). The test-bed extractor's `to_proc` is right; its docstring
  is wrong.
- **Detector:** 2052 x 2090 raw (42 serial overscan columns; skip the first
  6, trailing charge). Gain 1.265 +/- 0.02 e-/ADU (photon transfer,
  2016-2021). Read noise 2.85 ADU = 3.6 e-, stable 2016-2026 except
  2016-03-22..04-01 (6.1 e-); header RDNOISE = 3.63 is in electrons.
  Saturation plateau 62,300-63,030 ADU raw (use 62,000); linearity checked
  to 28k ADU only.
- **Consequences for x2:** SAT_ADU = 64000 never flagged saturation; the
  MAD read noise (3.145 ADU) is an integer-rounding artefact; 2016-03..06
  slit flats are saturated, so the pixel flats built from them are
  meaningless. Fixes sent to the x2-0.3 run, which had just started.
- **Odd periods:** a warm CCD (+23 C) on 2023-03-27..04-04, 2023-06-13..24
  and 2023-09-06..2024-03-13, with saturated science frames; other readout
  layouts (extra overclocked rows 2016-09-28..30, 2019-03-26,
  2023-03-23..04-04; 2096 x 2052 in 2022-01-28..03-16; no overscan in 2015
  and some 2023-04/05 frames); 1,761 frames in the camera's native format
  (exposure time in PARAM24 ms; all of 2016-09-15..27).
- **Header keywords:** TARGRAT/TARGDECT were used 2018-02-24..06-14;
  SPECPRES = -999 means missing; I2POSAS takes in/out/flat; robofast frames
  (2026-11 on) have no SPECPRES or target coordinates.

## 2026-11-23: G-CLEF from its optical design (specfast PR #3)

`specfast-zemax2instrument` (new `specfast.optics`: archive unpacking,
lens-file parser, sequential ray tracer, echellogram, YAML writer) traced
the 2021-12 G-CLEF design in full (no black boxes). On KiwiSpec, with
stand-ins for its black boxes, it agrees with the earlier private model to
2.4 um median along dispersion, with a constant 2.8 px cross-dispersion
offset from air/vacuum index handling.

- Blue arm: echelle orders 175-114, 347.3-541.6 nm; red arm: 114-64,
  534.4-967.2 nm; dichroic ~540 nm with order 114 on both arms. 10560^2 x
  9 um detectors. Red coverage ends at ~967 nm, not 1100 nm, with a 0.2 nm
  gap near 952 nm.
- Resolving power from the full 100 um core is ~73,000 (8.2 px); the public
  papers quote 108,000 at 7.5 px per resolution element, so the definitions
  differ. To pin down.
- Fibres 13.3 px apart along the slit (~7.8 px cores); orders 105 px apart
  at m = 175. Nine PRV fibres at that pitch span ~107 px, so in the blue
  (m ~175-165) the end traces of adjacent orders overlap or are closer than
  one pitch: extraction must model neighbouring orders' end traces, and a
  bright comb/etalon fibre at a slit end would sit on the next order's end
  science slice.
- The design's PRV slit has 7 science + 2 calibration/sky fibres, which
  conflicts with simultaneous comb + etalon + ThAr as three channels.

### G-CLEF modes and resolution (public sources, 2026-11-23)

- Ben-Ami et al. 2018 (SPIE 10702, 107029K), GMT modes: PRV R = 108,000,
  hexagonal 100 um core, 7 science + 2 calibration/sky fibres; NS-PRV the
  same with circular fibres; MR R = 35,000, 300 um; HT 450 um.
- G-CLEF@Magellan (EPRV5 poster, 2023-03): natural-seeing MR R = 100,000
  (1.12 arcsec, science + sky fibre) and HR R = 140,000 (0.8 arcsec,
  science + sky), plus a MagAO-X-fed pupil-sliced extreme-HR mode,
  R > 300,000 with 4 x 2 fibres. Calibration light goes in through a pair
  of calibration fibres into science/sky fibre pairs. So Magellan is not
  only "one slice": the MagAO-X mode slices into 4.
- The design's chief-ray trace gives R ~73,000 for the full width of a
  100 um core image (8.2 px); the quoted numbers are higher by factors that
  don't follow from one simple definition (a uniform disk's FWHM is 0.87
  of its width, giving ~85,000). The fibre sizes for the Magellan modes
  aren't public. Unresolved; specfast measures the LSF empirically
  (comb/etalon), so R in the config is informational only.

### G-CLEF observing modes in the instrument schema (2026-11-23)

The descriptions now list observing modes (JDE: "update the schema").
Tracing each GMT mode's fibre row through the 2021-12 design:

| GMT mode | Core | R quoted | R design (blue / red) | Quoted / design | Row offset along dispersion (blue) |
|---|---|---|---|---|---|
| PRV | 100 um hex | 108,000 | 73,400 / 73,000 | 1.47 | +14 px |
| NS-PRV | 100 um round | 108,000 | 73,300 / 72,900 | 1.47 | -15 px |
| MR | 300 um | 35,000 | 24,700 / 24,500 | 1.42 | +85 px |
| HT | 450 um | 19,000 | 16,300 / 16,200 | 1.17 | -53 px |

- The design's R x core is constant (~7.3e6 um), as it must be for a
  geometric definition. The quoted values are 1.17-1.47x higher, and not
  by a constant factor, so the papers' definition is not one simple
  rescaling (for the 100 um modes perhaps a slicer or sampling
  convention). Still to ask the instrument team.
- The Magellan fibre sizes follow from the poster: the f/11 beam is
  converted to f/3 at the fibre, i.e. 10.6 arcsec/mm on 6.5 m, so MR
  (1.12 arcsec) is ~106 um and HR (0.8 arcsec) ~76 um. With the quoted R,
  R x core = 10.6e6 for both, matching GMT PRV (10.8e6). So the Magellan
  MR/HR fibres are PRV-like and smaller, and the quoted R follow the
  papers' PRV convention.
- Correction to the subsection above: on Magellan the calibration light
  is injected at the front end into science/sky fibre pairs; there are no
  separate calibration fibres on the slit. The sky fibre of each pair
  therefore carries the simultaneous reference (comb, etalon or ThAr)
  when one is used. The poster also lists a MagAO-X single-fibre mode
  (0.8 arcsec, R 140,000) and a 16-spaxel MagAO-X IFU (R > 200,000); the
  4 x 2 pupil-sliced extreme-HR mode (1.05 arcsec, R > 300,000) is on the
  natural-seeing interface, not MagAO-X.
- The 2021-12 design models only the GMT fibre rows, so the Magellan modes
  carry no per-arm design values yet.

## 2026-11-29: NRES rescue, era zero-points and 27 stars (branch nres2)

The archival chain from the full run, extended. The star set is 21 RV standards and quiet dwarfs
plus 5 planet hosts with published orbits subtracted (2018-2026, all four sites). The arcs give a
new per-arc science-fibre offset (`wavecal.fibre_offset_series`): the residual of science-fibre
lines relative to the ThAr fibre after the shared drift. Calibration eras come from arcs,
documented interventions and pipeline versions, never from star RVs; a random-break control and
leave-one-star-out (LOSO) zero-points guard against overfitting. All CIs are from a 7-day night-block
bootstrap.

**A correction to the previous entry.** Two tau Cet frames have no barycentric correction, and that
crashed tau Cet's runs silently. The full run's specfast rows are therefore sigma Dra and HD 26965
only. tau Cet is included here.

**Quiet sample: 515 exposures, 307 star-nights, 21 stars.** Night-to-night rms in m/s; paired
differences are against the archive.

| | all | CPT | ELP | LSC | TLV |
|---|---|---|---|---|---|
| archive, no eras | 63.3 [50.5, 70.1] | 49.6 | 104.3 | 45.2 | 43.6 |
| archive, eras | 37.2 [28.8, 40.0] | 41.7 | 36.2 | 33.7 | 37.9 |
| specfast, BANZAI wavelengths, eras | 30.9; -6.2 [-8.9, -3.4] | 42.6 | 30.7 | 27.3 | 24.3 |
| E1+E2+E3, eras | 30.2; -7.0 [-12.0, -1.9] | 34.3 | 32.1 | 30.4 | 25.0 [17.3, 29.8] |
| E1+E2+E3, eras, LOSO | 43.6; -0.4 [-9.4, +5.4] | | | | |

- **No site reaches 10 m/s night to night.**
- **Era zero-points give the largest gain** (archive 63 -> 37). Random breaks do as well, so the
  gain is generic absorption of offsets, mostly one ~+200 m/s ELP episode in 2023 seen by every
  method. It is not a validated era model.
- **The per-arc science-fibre offset is real** (tens of m/s, steps up to ~200 m/s, 2-3 m/s per arc).
  But it changes the night-to-night scatter by < 1 m/s once eras are fitted.
- **Within a night**, E1+E2 gives 6.8 [5.7, 7.9] against the archive's 16.9.
- **Shared nightly term across stars.** With eras it is consistent with zero: -5 [-13, +7] m/s for
  E1+E2+E3, 15 [-6, 22] for the archive. What remains (~25-30 m/s, star-specific, 5-54 m/s by
  star) repeats within a visit but not across visits or stars. It is not the wavelength solution.
  Per-acquisition fibre illumination or star-specific template/telluric errors are the candidates.
- **Brightness.**
  - As delivered, robust per-star scatter is 70-90 m/s at V 4-7 and ~150 m/s for V 9-10 TESS
    hosts (S/N ~23). Catastrophic frames dominate the plain rms at every magnitude.
  - After cleaning and recalibration: 25-35 m/s at V < 7, ~55-90 m/s at V 9-10. The photon limit
    is ~356 m/s / (S/N per pixel).

## 2026-11-29: NRES per-visit RV term: what it is not (branch nres3)

The nres2 entry left ~25-30 m/s of night-to-night scatter after the era zero-points. That scatter
repeats within a visit but is not shared between stars on the same night. This entry tests where it
comes from: detector artifacts, templates, illumination/dispersion, and acquisition. New code is
`specfast.diagnostics` (split-half covariance, block response, fixed-shape velocity fit, with tests).
All CIs come from a 7-day night-block bootstrap (500 resamples) with the zero-points refitted in each
replicate. "Held out" means the model was fitted on half the stars and judged on the other half
(2-fold, 20-50 random splits).

**A correction to the nres2 entry.** It named "per-acquisition fibre illumination (scrambling,
guiding/centring)" as a candidate cause. That was an untested guess, not a leading candidate. The
tests below find no guider or line-shape signature for it. The nres2 entry also listed
"star-specific template errors". The specfast chain infers each star's template from its own spectra,
so the archive's mis-chosen synthetic templates (400-700 K too hot, logg 5.0-5.5) never entered the
specfast RVs.

**Sample.** The nres2 quiet set without the two trend stars (HD 16160, HD 43587): 19 stars, 442
E0-clean exposures, 250 star-nights. E1+E2+E3, era `all` zero-points. Night to night it is
21.4 [14.9, 23.3] m/s; within a night, 6.8 [5.7, 7.8]. (nres2's 25-30 m/s was for a different
paired set that kept the trend stars.)

**Is the scatter really star-specific?** Only weakly. Levene p = 0.046 and Fligner p = 0.055 across
stars. Shuffling visits among stars reproduces the spread of the per-star rms (p = 0.31): with 7-18
visits per star, single stars at 10 or 38 m/s are mostly chance. Without the two worst (sigma Dra 38,
HD 13421 37) the pooled rms is 18.2. Per-star rms does not track Teff, logg, S/N or the share of
ELP visits (|Spearman| <= 0.25, 19 stars).

### Detector artifacts (hypothesis: fixed defects, so a nonlinear, star-specific function of BERV)

NRES pixels are 2.0 km/s at column 150 and 1.03 km/s at column 3950 (median 1.45). The stars' BERV
spans are 9-59 km/s (median 53, about 36 px), so lines sweep tens of pixels over any defect.

- **Per star, residual vs BERV, non-parametric.** A leave-one-visit-out kernel smoother
  (bandwidths 1.5, 3 and 6 km/s) makes the held-out rms worse: 26.0, 26.0 and 24.3 against 21.2.
  It also does no better than 300 within-star BERV permutations (p = 0.88-0.99).
- **Pixel phase**, sin/cos(2 pi v_topo / P), leave-one-visit-out. Periods of 1.03-2.0 km/s give a
  held-out rms of 24-38. That is no better than non-pixel control periods (26-30).
- **A common function of absolute line position** (v_sys - BERV), fitted jointly on half the stars
  and predicted for the rest. Held-out rms is 21.8-22.1, against 21.2 with no model.
- **Per-block functions of line position.** Each block is one order segment of ~950 px, 136 in all.
  Each block gets its own binned g_b(v_topo), fitted on the training stars' block velocities and
  carried into held-out exposure RVs. Night to night goes from 21.38 to 21.32. That bounds any
  position-dependent detector term at <= 1.6 m/s.
- **Is the term localized on the detector?** No. Exposure RVs were recomputed from disjoint halves
  of the blocks and the two halves compared visit by visit:
  - Interleaved (even/odd) orders share sigma_common = 21.3 [14.7, 23.2] m/s, with correlation 0.95
    [0.92, 0.97]. The half-difference is 3.4 m/s, about the noise.
  - Random block halves give 20.1-21.4 m/s common.
  - So nearly all of the term is common to every part of the detector. Localized defects
    (columns, traps, cosmetic regions) would make the halves disagree.
- **Signal dependence (CTE, traps).**
  - The visit residual against log S/N within star has a slope of -3.6 m/s per e-fold (Spearman
    -0.13; S/N varies by a median factor of 3.7 within a star). That is about 1.5 m/s of the 21.
  - Block velocities at the low-count order ends (segments 0 and 3) do depend on their counts:
    -45 m/s per e-fold within star-block, with the visit residual removed. The central segments
    show ~0. These blocks carry little RV weight.
- **Calibration frames.** For each camera (cpt fa13, elp fa17, lsc fa09, tlv fa18), two epochs of
  master bias, dark and lamp flat, the bad-pixel mask, and raw flats with overscan.
  - Serial CTI by EPER: 7e-7 at CPT and LSC, 1e-7 at ELP and TLV. At column ~2000 that is a
    centroid shift of <= 0.0014 px (~2 m/s), and only part of that changes between visits.
  - No trap-trail asymmetry stands out: deficit pixels on the flats are not followed by excess
    charge (serial asymmetry between -0.03 and +0.03, with no consistent sign across cameras). Parallel EPER could not be measured
    (no signal in the last row).
  - Hot columns: CPT 56-64, LSC 240-250, ELP 0, TLV 0. Bias column pattern: CPT 0.9 ADU, others
    0.1-0.3.
  - Lamp-flat pixel response on the traces: 0.10-0.26%.
  - The four archive bad-pixel masks are identical generic masks (0.195% of pixels, 8 full
    columns), so they say nothing about real defects.
  - The headers carry only camera names and a DETECTID. DB-74 appears at every site in 2020-21, so
    it is not a CCD serial. There is no lot information.
  - **ELP, the worst RV site (30 m/s here), has the lowest CTI, no hot columns and a clean bias.**
    Detector quality does not track RV performance.
- **Verdict: the detector hypothesis is not supported.** None of its predictions held up in a
  held-out test: dependence on BERV or pixel position, localization on the detector, or dependence
  on flux. Detector terms account for <= 2 m/s of the 21.

### Templates

PHOENIX-ACES templates were fitted block by block (vacuum wavelengths, E1+E2+E3) at two settings:
the archive's parameters, and each star's literature Teff/logg/[Fe/H] (Heiter+2015 benchmarks or
Brewer+2016; nearest grid point).

| template | night-to-night (m/s) | within night (m/s) |
|---|---|---|
| inferred (specfast) | 21.4 | 6.8 |
| PHOENIX, archive parameters | 20.8 | 10.0 |
| PHOENIX, literature parameters | 22.1 | 8.6 |

- Literature minus archive: +1.3 [-0.4, +3.3] night to night. Literature minus inferred:
  +0.8 [-1.1, +3.0].
- The correct parameters improve the within-night scatter (8.6 vs 10.0), but not the night-to-night
  scatter.
- The visit residuals are the same across templates: correlation 0.82 [0.73, 0.89] between the two
  PHOENIX settings, and 0.75 [0.62, 0.85] between literature PHOENIX and inferred.
- Template choice explains none of the term. A telluric cause is also disfavoured: the residual
  does not depend on BERV, and the telluric-rich red orders are the better ones.

### Illumination and dispersion

- **The term has a fixed shape on the detector.** Each block's response to the visit residual
  (beta = 1 means the block moves with the RV) is:
  - by wavelength: 0.78 at 5700 A, 0.77 at 5240, 1.37 at 4860, 1.82 at 4530, 1.84 at 4270;
  - by segment (low to high column): 1.84, 1.12, 0.98, 1.16.
  - So the blue orders and the order ends over-respond. Wavelength plus dispersion explain
    R2 = 0.45 of the map. A pure pixel translation would give the seg-0/seg-3 ratio of the local
    dispersion (1.61); 1.59 is observed. It would not give the blue excess.
- **Chromatic split.** The red (orders < 96) and blue halves share sigma_common = 20.1 [14.0, 22.1]
  (correlation 0.74), but the blue half scatters by 30.2 against 17.7 for the red.
- **Using fewer blocks:**
  - Red orders only: 17.7, -3.7 [-4.6, -1.7] against all blocks. The split was pre-specified but
    not held out.
  - Held-out mask of the 20% most discrepant blocks: 19.0, -2.4 [-3.0, -1.3].
  - Held-out fixed-shape correction (y_b = v + a (beta_b - 1)): 20.3, -1.1 [-1.5, -0.4].
- **Hour angle.**
  - The visit residual correlates with signed hour angle: Spearman +0.23 (1/sqrt(N) = 0.063). It is
    stronger in the chromatic index (+0.27).
  - East to west of the meridian it changes from -6.5 to +20.1 m/s at ELP and from -2.9 to +8.4
    at CPT, with no change at LSC and TLV.
  - tanZ x (sin q, cos q) for atmospheric dispersion does not predict it held out (21.2).
  - A held-out per-site linear hour-angle term gives 20.2, -1.2 [-2.1, -0.2], about 7 m/s in
    quadrature.
- **Line shape.** For each exposure and block, a fit to the star's own mean spectrum gave a
  velocity plus a width change and an asymmetry term.
  - The method reproduces the pipeline residual: correlation 0.88.
  - Neither width nor asymmetry correlates with the visit residual (Spearman +0.06, -0.09), and
    neither predicts it held out.
  - The per-visit RV change comes without a detectable change in line-spread function. That is
    unlike far-field/pupil illumination changes and closer to a pure image shift.
- **Header keywords** (442 archive headers): scheduler seeing, humidity, pressure, sky brightness,
  moon, CCD/NRES/enclosure temperatures, ND filter position, exposure time, airmass. All give
  |Spearman| <= 0.13, and none predicts the residual held out.
- **Guider and telescope**, from the raw frames (AGU tables, 337 exposures guided), compared with
  the visit residual:
  - Guide rms has median 0.32" (16-84%: 0.21-0.53); the mean guide offset has median 0.08".
  - Neither these nor AGFWHM, lost-star fraction, focus offset or mirror temperature correlate
    with the residual (|Spearman| <= 0.10), and none predicts it held out.
  - Poorly guided visits are not worse: rms by guide-rms tercile is 26.7 / 20.2 / 16.7 from best
    to worst.
  - The exposure meter worked in only 76 of 442 frames.
- **Verdict.** A chromatic, hour-angle-dependent component exists (blue orders over-respond; ELP
  and CPT west of the meridian). It accounts for ~7-12 m/s in quadrature, depending on whether one
  credits the held-out HA term or the red-only reweighting. The achromatic remainder, ~17 m/s, has
  no guider, seeing or line-shape signature.

### Acquisition and same-unit pairs

- **No same-unit pairs exist in this sample.** The raw frames' telescope tables show that each
  NRES unit was fed by a single enclosure (cpt domb, elp doma, lsc domb, tlv doma), and both
  science fibres were used from that one telescope. So the two-telescope comparison cannot be
  made.
- **Different stars, same night and telescope:** sigma_common = -5.3 [-10.2, +7.1] m/s over 179
  pairs. The term is not shared across stars within a night.
- **Same star, two separate requests on one night:** only HD 26965 (3.7 h apart), with visit
  offsets of +47 and +29 m/s. That suggests a shared star-night part, but it is one case.
- **Verdict.** The term behaves as one offset per star-visit: not nightly, not localized on the
  detector, independent of template. The archive metadata (guider, seeing, telescope) cannot
  attribute it, so per-acquisition illumination remains possible but undemonstrated.

**Summary of the 21 m/s:**

| candidate | held-out effect on night-to-night | share, in quadrature |
|---|---|---|
| detector (BERV/position, CTE) | <= 0.1 m/s | <= 2 m/s |
| templates | none | 0 |
| guider statistics | none | 0 |
| hour angle | -1.2 m/s | ~7 m/s |
| blue/edge over-response | -2.4 (held-out mask) to -3.7 (red only) | ~10-12 m/s |

About 17 m/s remains unexplained. It is achromatic and per star-visit.

## 2026-11-29: NRES faint-star excess and the chromatic hour-angle term (branch nres4)

The nres2 entry found TESS hosts at V 9-10 (S/N ~23) with 55-90 m/s of scatter, 4-6x their photon
limit. The nres3 entry found a chromatic hour-angle term at ELP and CPT. This entry tests the
suspected causes of both, with held-out tests and placebos. All CIs come from a 7-day night-block
bootstrap (500 resamples unless stated). "Held out" means fitted on half the stars and scored on
the other half.

**Who did what to the pixels.**
- *BANZAI-NRES (LCO), in every archive product used here:* overscan, bias, dark and gain on the 2-D
  frame (`e92-2d`), and the 1-D extraction (`e92-1d`) with the master lamp flat's weights.
  - Its source shows that `BackgroundSubtractor` is switched off. So the 1-D flux keeps the
    interorder (scattered) light as an additive pedestal.
  - There is no cosmic-ray rejection.
  - With a high-S/N flat the weights are nearly uniform across the 11-row trace, so it behaves
    like a box extraction.
- *Ours:*
  - E1+E2 wavelengths, template inference and RVs, as before.
  - New here (`specfast.converters.nres2d`, with tests): from the `e92-2d` image and the master
    flat, trace centres; a smooth interorder background from pixels > 7 px from every fibre centre;
    extraction of the unlit science fibre (mirrored about the ThAr fibre); and Horne optimal
    extraction with cosmic-ray clipping.
  - Our re-implementation of BANZAI's weighted sum reproduces the archive 1-D flux to < 1e-4.
- *Frames:* 273 `e92-2d` frames plus their 79 master flats were streamed and deleted after
  extraction (about 16 GB transferred; < 0.2 GB on disk at any time). They cover every TESS-host
  frame with an E1+E2 RV and three bright controls (HD 4628, HD 146233, HD 9562).

**The faint sample.**
- 13 TESS hosts with published orbits subtracted and quiet-sample zero-points.
- TOI-1355, TOI-1670 and TOI-5126 fail catastrophically (robust scatter > 300 m/s). They are kept
  separate ("cat").
- The other 10 hosts ("core") have 107 exposures (E1+E2, 6 sweeps): rms 146.7 m/s, robust
  47.3 m/s, photon 14.3 m/s. The bright per-exposure floor is 27.1 m/s, so ~31 m/s is expected.
- **The excess is concentrated in a few stars.**
  - Five stars are at expectation: HD 15337 34, HD 23472 29, TOI-1431 20, TOI-2076 22 and TOI-561
    47 m/s, against 28-38 expected.
  - The rest: TOI-1842 has one 1.3 km/s frame and a CPT-TLV offset. TOI-677 (an F star) has
    same-night pairs that differ by 100-400 m/s. TOI-836 has nightly offsets of +-150 m/s that
    repeat within the night. TOI-260 and TOI-784 are worse at CPT in 2021.
- **The pipeline at low S/N is not the cause.** The three bright controls were degraded to
  per-pixel S/N 19 with a 30% pedestal and matching noise. Their robust scatter goes from 19.9 to
  22.6 m/s (+2.6 [-4.4, +6.8]); the rms goes from 20.3 to 33.2 (outliers). Faint-core robust scatter
  is 40-43 m/s on the same chain, which leaves ~35 m/s of robust star- and frame-specific excess.

### Task A: suspects for the faint-star excess

| suspect | direct measurement | RV test | verdict |
|---|---|---|---|
| ThAr leakage into the science trace | unlit-fibre/ThAr high-pass regression, 273 frames: k = 6.6e-6 +- 1.9e-6 (per site -3.4e-5 to +1.5e-5); 2-D wing of bright ThAr lines at the unlit-fibre distance 3.4e-5 of peak | injected k x ThAr into each frame (solar-twin model at the frame's velocity): rms pull 0.03 m/s at 1e-5, 0.26 m/s (max 1.8) at 1e-4. ThAr amplitude vs residual: Spearman -0.09; held-out fit worse (-5.6 m/s). Masking +-3 px around strong ThAr lines: robust +3.4 [-7.5, +13.0] | **rejected** (< 1 m/s) |
| sky / Moon / twilight | NRES has no sky fibre. The unlit science fibre is not on sky (OBJECTS = none) and is ~0 after background subtraction. Sky was modelled instead: KS91 moonlight + twilight + per-site dark sky (r = 0.78 with the WMS sky meter), 2.6" fibre, solar-spectrum injection pull curve (max 2.6 km/s per unit flux ratio at dv ~ 4-5 km/s) | predicted sky/star flux ratio median 1e-4 (LSC, TLV) to 6e-4 (ELP); predicted pull max 1.6 m/s. Physical model applied with coefficient 1: mean r^2 changes by -1.7 [-9.2, +6.1] m^2/s^2 against an excess variance of ~2e4. Held-out free coefficient -2.2 m/s. Bright-moon frames (moon up, > 50% lit, < 60 deg away) are not worse (rms 29). ELP is not the brightest site in the WMS data (TLV is) | **rejected** |
| interorder background (pedestal) | BANZAI does not subtract it. Median 2.1 e-/px (up to 42); share of the 1-D flux median 4% (faint frames 6.6%, 90th percentile 23%, up to 47% at CPT in 2021-22). Faint residual magnitude correlates with it (Spearman +0.28; within star +0.19) | BANZAI-1D minus our background (same weights), faint core: rms +4.4 [-6.7, +16.3], robust -1.9 [-11.1, +5.2]; bright control 0.0 [-0.3, +0.3] | **present, but subtracting it does not reduce the scatter** |
| cosmic rays (not rejected by BANZAI) | ~400 CR-affected pixels per faint frame (130 bright); count does not track the residual (within-star Spearman -0.17) | high-pedestal frames (share >= 0.1, CPT 2021-22; 20 frames, 4 stars, a post-hoc subset): BANZAI 117 m/s, our extraction with CR clipping 69, the same without clipping 108 | **plausible for the CPT 2021-22 frames only**; not network-wide |
| extraction weights | our optimal extraction is biased by the frame's trace offset dy against the flat (sd 0.01-0.13 px, largest at LSC) times the line tilt: -819 m/s per px from HD 4628, -400 to -800 in every star where dy varies. BANZAI's near-box weights are immune (residual vs dy <= 3 m/s) | optimal, uncorrected: faint core robust +29.4 [+19.7, +50.0], HD 4628 15.5 -> 104.7 m/s. Corrected with the HD 4628 slope (held out by star class): faint core rms 61.9 -> 54.7 (-7.2 [-23.8, +9.5]), robust 39.7 -> 52.0; high-pedestal frames -40.4 [-68.3, -11.3] | **optimal extraction needs a tilt model**; no robust gain overall |

- **How much each explains.** The robust excess is ~35 m/s.
  - ThAr: ~0. Sky: ~0.
  - Background subtraction: at most ~11% of the robust excess variance (-1.9 m/s robust; CI
    includes 0).
  - Cosmic rays plus background, through our extraction: about half of the excess in the CPT
    2021-22 high-pedestal frames. That subset was chosen after looking at the data, so it needs
    confirmation.
  - The rest (TOI-677, TOI-836, TOI-1842's site offset, the three catastrophic stars) is star- or
    night-specific and untouched by any suspect.
- **Blue down-weighting** (the Task B correction) does not help faint stars: red-only rms +8.7
  [-10.2, +21.9], robust -0.6.
- **New faint scatter after fixes.** No fix gives a robust network-wide gain. The best are the
  background-subtracted BANZAI flux (faint core robust 40.8 m/s against 42.6) and the tilt-corrected
  own extraction (rms 54.7 against 61.9, CI includes 0).
- **TOI implication.** This counts open TFOPWG PC/APC candidates with NRES archive data, strict
  target match, >= 4 exposures and a catalogue-predicted K, scored by K / sigma_K >= 3.
  sigma per exposure = 27 m/s floor (+) 356/SNR(Tmag) (+) excess X. The counts are 29 at X = 0,
  21 at X = 35 (the robust excess), 17 at X = 50, 6 at X = 100 and 0 at X = 143 (the rms excess).
  So what decides the TOI yield is outlier-robust estimation (and dropping the few failing stars
  and frames), not a calibration fix found here.

### Task B: the chromatic hour-angle term

- **Ruled out a priori: spectrograph flexure.** Each NRES spectrograph sits on a fixed bench and
  does not move. Only the telescope-side feed moves.
- **Mount and optics.** The LCO 1-m mounts are equatorial: `ROTMODE = FIXED`, and `ROTSKYPA` is
  constant within each configuration. The guider is unfiltered (`air`). No ADC keyword appears in
  the archived headers, so no ADC state is logged and no split was possible.
- **Most of the chromatic index is calibration.** Blue-minus-red per exposure has an rms of 71 m/s
  with star means only. Era-cell offsets (they differ by up to ~230 m/s between units and eras) take
  it to 20.9 m/s per visit. All tests below use the era-centred index.
- **The term is real at CPT and ELP.**
  - Spearman of signed HA with the chromatic visit index: CPT +0.61, ELP +0.34 (placebo 95%
    < 0.29); LSC +0.01, TLV +0.18.
  - Stars seen on both sides of the meridian give a west-minus-east RV offset of median +28 m/s at
    ELP (5 stars), +10 at CPT (6), -4 at LSC (12) and -1 at TLV (16).
- **Hour angle, BERV and parallactic angle are tangled.** Within star, corr(HA, BERV) = -0.68, and
  for these stars rd sin q tracks HA (Spearman +0.98). Within-star joint fits per site:
  - CPT: BERV -0.46 +- 0.18 m/s per km/s (t -2.6), HA +1.6 +- 1.4 m/s/h.
  - ELP: HA +5.25 +- 1.04 m/s/h (t 5.1), BERV +0.45 +- 0.18.
  - LSC: nothing. TLV: HA t 1.9.
- **Held-out comparisons on the chromatic visit index** (2-fold over stars x 50, per site; no-term
  20.89 m/s; placebos permute the regressors within site):

  | model | held out | placebo |
  |---|---|---|
  | BERV (within star) | 20.90 | 21.65 |
  | linear HA | 20.59 | 21.57 |
  | DAR, rd (sin q, cos q), blue-red refraction difference | 21.07 | 22.13 |
  | tanZ (symmetric) | 21.61 | 21.71 |
  | BERV + HA | 20.98 | 22.13 |
  | BERV + DAR | 21.45 | 22.81 |
  | flux colour (continuum slope) | 21.82 | 21.57 |
  | sky (WMS + Moon + twilight) | 22.75 | 22.52 |
  | ThAr amplitude | 21.67 | 21.61 |

- **Feed offset x DAR, the joint vector model.**
  - Fitted on per-exposure, per-block chromatic velocities (exposure mean removed, star x block and
    era-cell x block centred). The image offset is a pointing-dependent feed offset F(HA[, Dec])
    plus DAR(lambda, z, q). The chromatic RV is g.D + 2 F^T K D (+ D^T K D), so the cross terms
    are h_i D_j with h = (1, sin HA, cos HA).
  - Held-out chromatic visit rms (2-fold x 20; no-term 21.37): tanZ 21.40, HA 21.35, BERV 21.33,
    BERV+HA 21.39, DAR-linear 21.24 (placebo 21.49), joint 22.81 (placebo 21.67), joint+BERV 23.13,
    joint+Dec 23.91, joint+quadratic 23.78.
  - In-sample dBIC (n = visits) is +22 to +196 for every term.
  - The fitted cross-term magnitudes overlap between sites (bootstrap over exposures): ELP 57
    [34, 94], LSC 27 [15, 107], TLV 13 [11, 90] m/s per arcsec; CPT is degenerate (constant and
    cos HA collinear). So ELP and CPT show no distinct feed offset.
- **Implied scrambling gain.**
  - Without scrambling, a shift of one fibre diameter (2.6") moves the line by about one resolution
    element (5.66 km/s), i.e. ~2.2 km/s per arcsec.
  - Linear DAR fitted to the chromatic index gives 45 +- 18 m/s per arcsec at CPT and 27 +- 8 at ELP,
    i.e. gains of ~50 and ~80 (2-sigma lower bounds 27 and 50). LSC and TLV give 21 +- 11 and
    20 +- 11, with no significant signal at the same refraction.
  - DAR moves the image on the fibre face (near field), which octagonal fibres scramble well;
    gains of hundreds or more are usual. So **DAR alone would need an unrealistically low gain**.
    It would also act at LSC and TLV, which show nothing. The far-field (feed-angle) path is not
    constrained by these data.
- **Detector-frame (BERV) test.**
  - Chromatic block residuals were binned by the star's topocentric line position, per unit and
    block (3 km/s bins), with the pattern taken from training stars. Held-out chromatic visit rms is
    22.26 against 21.37 with no pattern and 22.05 for the placebo. No fixed pixel-space pattern
    predicts held-out visits.
  - On the faint/extracted frames: within-star chromatic slope on BERV -1.06 +- 0.64 m/s per km/s
    (BANZAI), -0.58 +- 0.73 (minus background), -0.52 +- 0.61 (own extraction); no detector-frame
    pattern helps in any of them.
  - Every visit had simultaneous ThAr. Within site, ThAr intensity terciles show no consistent
    trend.
- **Verdict.**
  - The chromatic term at ELP and CPT is real (~10-30 m/s west minus east).
  - None of these predicts it better than no term held out: DAR with imperfect scrambling, feed
    offset x DAR, airmass/continuum slope, sky/scattered light, a detector-frame (BERV) pattern, or
    ThAr.
  - The only held-out gain is linear HA (20.89 -> 20.59 on the chromatic index; for RVs, held-out
    sign-step 21.23 -> 20.93).
  - A detector-frame or BERV origin is not supported. DAR via near-field scrambling is physically
    implausible at the required gain. Feed offset x DAR is disfavoured by cross-validation and BIC.
  - The robust correction stays the empirical one: down-weighting the blue orders (weight chosen
    on training stars) gives 21.4 -> 18.0 m/s night to night on the bright sample, -3.51
    [-4.30, -1.67].

New code: `specfast.converters.nres2d` (trace centres, interorder background, Horne extraction with
CR clipping, unlit-fibre position, leakage coefficient) with synthetic tests. Ledger rows have the
prefix `nr5_`.

## 2026-11-29: Atlas swap and telluric matched filter combined; is I2_0.1 better? (testbed branch combo)

Question: do the two remaining leads for tau Cet's ~1.5 m/s unexplained nightly excess, the I2_0.1 atlas (-0.32)
and the telluric matched filter (-0.24 held out), add, and is I2_0.1's gain a better wavelength reference or an
artefact? Pre-registered in `results/combo/README.md` with addenda A-C (outside reviews) before any combo number
was computed; D (frozen-fit signatures) and E (interpolated atlas) are post hoc. Frozen v5 chain, NEID template
(tau Cet), DSST (sigma Dra); all baselines and the iodine2 / tellmf2 tables reproduced exactly first.

**The two leads are the same effect for tau Cet.** 332 exposures / 207 nights, paired 7-day blocks:

| case | tau Cet excess | d vs NIST | sigma Dra d |
|---|---|---|---|
| NIST baseline | 1.78 | | (2.82) |
| I2_0.1 dispersion-corrected | 1.46 | -0.32 [-0.75, -0.02] | -0.16 [-0.28, -0.03] |
| telluric, cross-fitted | 1.64 | -0.14 [-0.42, +0.25] | -0.53 [-0.81, -0.21] |
| both | 1.42 | -0.36 [-0.79, +0.07] | -0.58 [-0.89, -0.17] |
| both - atlas | | -0.04 [-0.23, +0.24] | -0.42 [-0.71, -0.06] |

- For tau Cet the matched filter adds nothing once the atlas is swapped. The interaction test cannot tell
  additive from full overlap (both nulls survive). For sigma Dra it is the other way round: the atlas adds nothing
  once the telluric correction is in (both - telluric -0.05), and the interaction rejects additivity.
- Scoring with a common error vector changes nothing (<= 0.03).
- **A depends on the atlas.** With signatures through a frozen level-1 fit (the injected-chain signatures are
  not linear: clipping and the error scale move), A = 3.84 [2.25, 5.54] on NIST and 2.23 [0.51, 4.15] on I2_0.1,
  difference -1.61 [-2.62, -0.43] (season blocks [-2.29, -0.20]). Real tellurics predict no change. sigma Dra
  -0.51 [-0.83, -0.23]. The water-variable part of the signature survives on the learned-pattern series
  (2.3-2.6, CI excludes 0); the static part does not.
- **The telluric machinery is calibrated by the atlas.** The atlas difference ln(T_NIST/T_I2_0.1) pushed through
  the same specfast linearised model and chain predicts the measured nightly atlas shift with slope 0.75
  [0.42, 0.94] (season blocks), r 0.73, and the per-trace shifts with slope 0.81 (r 0.79). The machinery does not
  under-predict production's response to weak observer-frame features; A ~ 3.7 is not explained by fit
  amplification.
- **Atlas forensics.** No lab-air water in either scan (-0.04 +- 0.06 mm), no stellar imprint. The learned
  observer-frame pattern correlates with the atlas difference at lag 0 (r -0.19, 17 sigma): it had partly
  re-learned the atlas. The -16..-12 km/s BERV bin (tau Cet at ~0 observer-frame velocity), -3.0 m/s and
  unpredicted by tellurics, is -1.2 on I2_0.1.

**Wavelength-solution check.** The I2_0.1 gain comes from the velocities: with NIST's errors -0.34, with only
I2_0.1's errors +0.01. It is not from the gates (3 traces), the era zero-points (<= 0.3 m/s), the per-order
offsets (a smooth +-14 m/s order ramp, absorbed), a BERV-dependent dispersion change (none for tau Cet), the
matched LSF width (-0.03 of -0.26), or telluric pixels (velocity changes uncorrelated with the telluric
prediction; water orders contribute -0.02 (m/s)^2 of -1.17). It is the linear response to the atlas's line content,
concentrated in orders 6-15. NIST's better chi2 comes from red-order line depths that carry no velocity.
- But the B-star frames say neither atlas is right: at line scale they follow the NIST-I2_0.1 difference
  60% of the way to NIST (0.62 [0.59, 0.64]), while tau Cet's RVs prefer the full I2_0.1 line content (linear
  interpolation, minimum at w = 1.0 [0.5, 1.5]).

Verdict:
- I2_0.1 (dispersion-corrected) is an empirically better RV atlas for MINERVA by ~0.3 m/s in excess (~1 m/s in
  quadrature) for tau Cet. No artefact was found. Adopt it only as an interim choice: it is not a better
  wavelength reference, and its line content is not closer to the cell's.
- The telluric matched filter's extra amplitude is largely the same atlas error. For tau Cet the telluric
  correction is redundant after the swap. ~1.4 m/s of tau Cet's excess remains unexplained (1.42 after both).
- Next: test whether the RV-relevant part of the atlas difference is symmetric (fittable by a centroid-preserving
  effective atlas from B-star frames) or centroid-level. Do this through the validated linear machinery before
  any refit.

Results: `work/results/combo/` (README.md, fourway, patlas, wave, atlas, bstar, frozen, sigma_split, interp).
Ledger rows `cb_*`.

## 2026-11-30: Is the RV-relevant part of the NIST / I2_0.1 atlas difference symmetric or antisymmetric about the lines? (testbed branch atlassym)

Question (from the combo feasibility note): does the part of delta = ln(T_NIST / T_I2_0.1) that moves tau Cet's
nightly RVs sit in its even part about each FTS line centre (depth/width/strength: a centroid-preserving effective
atlas could capture it) or in its odd part (line positions: it could not)? Both atlases are FTS scans of MINERVA's
own starved iodine cell, so delta is a scan-to-scan difference. Pre-registered in `work/results/atlassym/README.md`
before any statistic was computed (addendum A, physical fit of the even part, added before any RV-side number).
Everything goes through combo's validated linear machinery: specfast linearised bias of a signed observer-frame
absorber (`tellmf_sim.py --signed-dry`), injected per trace into the frozen v5 NIST chain. All combo baselines
reproduced exactly first (chains max |dy| 0; tau Cet 1.78 / 1.46, sigma Dra 2.82 / 2.66; frozen C3 slope 0.75;
B-star s_delta 0.615).

**Decomposition.** At R ~ 255k (sigma 0.5 km/s), 19,413 NIST line centres (minima with prominence >= 0.002),
windows of half the nearest spacing: delta = S (even, rms 0.0094) + A (odd, 0.0040) + G (gaps, 0.0035). About
spacing-shuffled centres A is larger (0.0053): the scan difference is mostly depth/width/strength. Placebos:
midpoint centres (P1) and spacing-shuffled centres (P2); control: the per-chunk shift+stretch part of A.

**Shares of the measured nightly atlas shift** (tau Cet, 352 exposures / 214 nights; F_X = cov(shift, p_X) /
cov(shift, p_S + p_A + p_G); 7-day blocks):

| component | share F | predicted d ML excess |
|---|---|---|
| S (even) | 0.68 [0.45, 0.78] | -0.03 [-0.36, +0.26] |
| A (odd) | 0.01 [-0.09, +0.08] | +0.00 |
| G (gaps) | 0.31 [0.16, 0.61] | -0.02 |
| scan shift/stretch | -0.02 [-0.04, -0.00] | +0.01 |
| P2 placebo S / A | 0.98 / 0.05 | |
| all (= p_atlas) | 1 (slope 0.74, r 0.72) | -0.09 [-0.43, +0.22] (measured -0.35 [-0.71, -0.05]) |

- Pre-registered verdict: **uninformative** -- the placebo override fires: the odd fraction about the real lines
  (0.02) is indistinguishable from random centres (0.05; difference -0.03 [-0.29, +0.05]). At R ~ 80k any even/odd
  split on ~1 km/s windows puts the RV-relevant content in the even part; odd line-scale structure is smoothed away
  before it reaches a velocity.
- The antisymmetric branch is excluded at every resolution tried (sigma 0.5, 0.3 and the sim's 1.16 km/s: F_A <= 0.08
  at 95%). I2_0.1's predictable RV change is not a line-position (centroid) difference between the scans; a new scan
  or a centroid recalibration is not motivated.
- **What the even part is.** Per 2 nm chunk, a smooth depth term plus a Gaussian width term explain 38% of S (random
  centres 17%); I2_0.1 is the broader scan by 0.007 km^2/s^2 in sigma^2. That is instrumental (FTS resolution,
  apodization or resampling): a Doppler change of that size would need a ~200 K scan-temperature difference. But
  that physical part carries none of the RV change (share 0.00 [-0.05, +0.05]); the line-by-line remainder carries
  all of S's share (0.68). A scan-temperature difference (Boltzmann redistribution of line strengths) would be
  line-by-line; not testable without lower-state energies. A low-parameter cell fit would not reproduce the gain.
- **Per-order mixtures.** RV-fitted mixtures w (in units of the full swap) per order group vs the B-star line-scale
  preference (w_B 0.46 blue to 0.26 red): groups disagree marginally (chi2 p 0.04; orders 6-10 want w = 4.2
  [0.9, 7.8]); per order the RV side is noise. In the machinery's predicted space a B-star mixture loses nothing
  against the full swap (+0.02 [-0.12, +0.21]), but that space holds only ~0.1 of the 0.35 m/s measured gain.
- B-star frames on the decomposition: they follow I2_0.1 in the odd part (s_A 0.05 [0.01, 0.10]) and are ~60% NIST in
  the even part (0.59); the odd lever arm is small and the frames were fitted with I2_0.1, so this needs NIST-fitted
  residuals before it is read as a NIST centroid error.
- sigma Dra: descriptive only (its sim uses tau Cet's spectrum; calibration slope -0.26).

Verdict:
- The RV-relevant atlas difference is not centroid-level and not the resolution/depth part; it is line-by-line
  strength/shape content. A centroid-preserving effective atlas is not ruled out, and the constraint costs nothing at
  R ~ 80k, but its gain is bounded by what the linear response attributes to delta, -0.10 [-0.44, +0.19] m/s of
  excess, and the B-star frames prefer a different mixture than the RVs.
- New limiting factor: the linear response predicts the nightly atlas shift (r 0.72) but not the excess reduction
  (-0.09 predicted vs -0.35 measured). The unpredicted ~half of the shift carries most of I2_0.1's gain. Next:
  find it (non-linear sim response to delta on a subset; per-trace shift residual by order and BERV; NIST-fitted
  B-star residuals) before building any atlas. tau Cet's ~1.4 m/s unexplained excess is unchanged.

Results: `work/results/atlassym/` (README.md, repro.out, decomp.json, eval.out/json, bstar.out/json, phys.out/json).
Ledger rows `as_*` (ledger_rows.csv; not added to ledger.csv).

## 2026-11-29: NRES chromatic hour-angle term: per-order slopes and a pre-registered red-order test (branch nres5)

The nres4 entry found an hour-angle (HA) term in the chromatic index at CPT and ELP. This entry
resolves it per echelle order and tests one physical explanation with a prediction written down
before the data existed. Sample q throughout (442 exposures, 19 quiet stars, E1+E2+E3, era `all`
zero-points). CIs are night-block bootstrap percentiles (blocks = site-nights).

**Hypothesis under test (H_disp).** Telescope-feed flexure plus atmospheric dispersion plus
incomplete far-field scrambling of the octagonal fibre, coupled through chromatic defocus of the
camera. The unfiltered
guider centres the light at an effective wavelength lambda_g, and dispersion displaces light of
wavelength lambda by 206265 [n(lambda) - n(lambda_g)] tan z arcsec along the parallactic angle. So
the HA slope of the RV should follow s(lambda) = A D(lambda), with
D = 206265 [n(lambda) - n(lambda_g)] <tan z>, and change sign at lambda_g.

**chromS: per-order slopes after removing each exposure's mean RV.** This is not a valid sign test.
Removing the exposure mean over orders forces the per-order slopes to average ~0, so a sign change
across wavelength appears by construction. In m/s per hour at 422/453/~505/555/591 nm:
CPT +5.6/+4.0/-1.1/-3.0/-3.0, TLV +8.2/+2.7/-1.6/-1.9/-0.5. Only the chromatic shape can be read
from it.

**chromA: absolute per-order slopes.** No exposure-mean removal. The per-order residual is the
block RV minus its (star, order, segment) mean, plus E3, minus the achromatic era-cell zero point.
It is then two-way centred per (star, order) and (era cell, order). Orders 78-112 (416-598 nm), in
m/s per hour at 422/453/501/555/591 nm, with 1-sigma errors from 300 resamples:

| site | 422 | 453 | 501 | 555 | 591 | exposure mean |
|---|---|---|---|---|---|---|
| CPT | +8.4 +- 1.4 | +6.7 +- 1.4 | +2.4 +- 0.9 | +0.1 +- 0.6 | +0.6 +- 0.8 | +3.3 +- 0.8 |
| ELP | +10.1 +- 3.7 | +9.6 +- 2.7 | +6.0 +- 1.9 | +4.5 +- 1.5 | +4.3 +- 1.7 | +7.1 +- 1.9 |
| LSC | +0.2 +- 1.3 | +0.0 +- 1.2 | -0.3 +- 0.7 | -0.7 +- 0.7 | +0.3 +- 0.9 | -0.3 +- 0.7 |
| TLV | +9.1 +- 2.9 | +4.5 +- 1.4 | +0.9 +- 0.6 | -0.0 +- 0.5 | +1.5 +- 0.7 | +2.3 +- 0.7 |

H_disp fits these blue slopes well:
- CPT: lambda_g 572 nm [560, 588], A +9.7 m/s/h per arcsec, chi2 3.5/3 against 45.5/4 for a
  constant.
- TLV: lambda_g 595 nm, chi2 11.5/3.
- ELP: mostly achromatic.

Within 416-598 nm, however, lambda_g is degenerate with an achromatic constant.

**Pre-registration.** `studies/nres5/README.md` was committed before any red-order RV existed:
prediction, decision rule and falsification condition. A deviation, decided before any red slope,
was committed separately (see below).
- Prediction: the CPT and TLV slopes cross zero near 570-600 nm and turn negative redward. At
  ~780 nm the expected values are -4.3 (CPT, <tan z> 1.15) and -1.7 m/s/h (TLV, <tan z> 0.94).
- The alternative (achromatic or blue-only) predicts ~0 at CPT and TLV, and ~+4 at ELP.

**Red-order data (orders 52-77, ~600-890 nm).**
- *Frames.* The 346 archive frames not already held at full order coverage were re-fetched and
  cached with all orders. They are bit-identical to the earlier cache in orders 78-112.
- *Wavelengths.* E1+E2 wavelengths come from the same stable models; the master-arc line lists
  already covered orders 52-119. Recomputed 78-112 wavelengths agree with the earlier ones to 0 m/s.
  - Per-line wavelength precision in orders 54-77 is 53-96 m/s (0.04-0.07 px), as good as or better
    than 78-112 (73-129 m/s). Orders 52-53 have fewer lines (151 and 118 m/s).
- *RVs.* Template-matching RVs with the rv.py configuration (templates inferred per star, BANZAI-NRES
  telluric mask).
  - Segments with a bad-pixel fraction > 0.6 are dropped: 16-19 per star. The heaviest losses are
    the 720 and 820 nm water bands and the O2 A band (orders 57, 64, 65, 61; telluric fraction
    0.59-0.66).
- *Deviation: ThAr leakage.* Strong Ar lines of the simultaneous ThAr fibre leak into the science
  fibre in the red orders. They appear as 4-px spikes at fixed detector pixels, 40-200x the stellar
  continuum. Unmasked, they made the first red solve diverge (exposure velocities jumping by km/s).
  - The fix is a spike mask: flux > 1.25x the local envelope, dilated; pixels flagged in >= 20% of a
    star's exposures are masked in all of them. It is applied to the red orders only.
  - The blue RVs were not recomputed. Whether weaker leakage affects them is untested.

**Result: absolute HA slopes, m/s per hour, with 95% CIs from 1000 resamples.**

| site | 555 | 598 | 657 | 709 | 753 | 805 | 849 |
|---|---|---|---|---|---|---|---|
| CPT | +0.1 | +0.1 | +0.1 [-0.8, +1.1] | +1.1 [-0.7, +2.5] | +1.3 [-2.2, +4.0] | +0.8 [-5.0, +3.9] | +7.0 [+1.2, +15.6] |
| ELP | +4.5 | +4.1 | +2.9 [+0.6, +5.6] | +2.6 [-1.3, +7.6] | +1.6 [-2.2, +5.6] | -0.4 [-7.1, +6.5] | -5.5 [-16.8, +4.2] |
| LSC | -0.7 | +0.4 | +0.1 [-1.4, +2.1] | -0.6 [-4.4, +3.5] | +5.5 [+2.4, +9.7] | -1.8 [-8.3, +5.8] | +3.4 [-3.0, +8.3] |
| TLV | -0.0 | +0.9 | +0.3 [-0.7, +1.4] | -1.0 [-2.9, +1.9] | -1.1 [-3.9, +1.7] | +4.8 [+1.5, +8.4] | +2.7 [+0.2, +5.6] |

**Primary statistic: the red band, 700-870 nm.**

| site | slope [95% CI] | H_disp prediction | water-band orders excluded |
|---|---|---|---|
| CPT | +2.38 [+0.84, +3.77] | -4.32 | +1.55 [-0.63, +3.75] |
| TLV | +0.69 [-0.97, +2.04] | -1.70 | +1.45 [-1.07, +3.68] |

**Verdict under the pre-registered rule: FALSIFIED.**
- With all red-band orders, the CPT CI lies entirely above zero (falsification condition 2).
- With the water-band orders excluded, the CPT and TLV CIs both contain zero and exclude the
  prediction (condition 1).
- No variant gives a negative CPT slope.
- In the telluric-clean 600-690 nm orders (exploratory, not pre-registered):
  - CPT -0.12 [-0.71, +0.58] against a predicted -1.80;
  - TLV +0.15 [-0.61, +1.14] against -0.46;
  - ELP +3.72 [+1.26, +6.41], the achromatic level.
- Fits to all bins: the dispersion shape no longer fits CPT or TLV. The best lambda_g moves to
  ~460 nm or becomes unconstrained, and the 570-600 nm solution is excluded.
- Held out (2-fold over stars x 50), scored on all orders, chi2 reduction against no HA term: smooth
  chromatic +2734, dispersion +2476, dispersion + constant +2378, achromatic +1408; placebos -350
  to -560.
- Scored on the red orders alone, every model does worse than no term (dispersion -136, smooth -37).
- Telluric water: the red-band residual does not track ground humidity at CPT, ELP or LSC. At TLV
  (median 63%) it does weakly (Spearman +0.19, p 0.02). Humidity does not track HA. The archive
  headers have no PWV.

**What this means.**
- At CPT and TLV the HA term is blue-only: large at 420-450 nm, zero from 555 nm to at least 690 nm,
  and not negative redward.
- At ELP it is an achromatic +3-4 m/s/h plus extra in the blue.
- Dispersion coupling with a guider wavelength of 570-600 nm is falsified as the cause.
- Still open: a mechanism whose chromatic coupling acts only in the blue, for example a chromatic
  defocus response that is strong only shortward of ~500 nm.
- The empirical correction from nres4 (down-weighting the blue orders) remains the practical remedy.

**Caveats.**
- The spike mask was added after pre-registration.
- Red block RVs scatter 2x (600-700 nm) to 4-5x (> 800 nm) above their formal errors, probably from
  unmasked weak water lines. The bootstrap CIs include this scatter.
- 14 of 19 red solves stopped at 6 sweeps with a residual exposure change of 0.02-3.4 m/s (the
  original blue solves ended with up to 246 m/s).

Ledger rows have the prefix `nr6_`. The results README (with the per-order tables) is mirrored in
`studies/nres5/README.md`.

## 2026-11-29: NRES blue-only HA term: geometry, not background; the per-visit term is still unexplained (branch nres6)

Two held-out tests on sample q (442 exposures, 19 quiet stars, E1+E2+E3, era `all` zero-points),
pre-registered in `studies/nres6/README.md`. The pre-registration was committed before any fit;
the results were appended afterwards. No new data were fetched.

### Test A: why is the chromatic HA term blue-only?

- **Two candidate explanations.**
  - *Geometry:* dispersion moves blue light on the fibre face along the parallactic angle, which
    predicts a term antisymmetric about the meridian.
  - *Background/extinction:* BANZAI leaves the interorder pedestal in, and the blue loses flux
    fastest with airmass. That predicts a term symmetric in airmass.
- **Response.** The per-exposure chromatic index C = (absolute per-order residual, < 500 nm) minus
  (530-600 nm), built as in chromA. Differencing removes the achromatic per-visit term.
- **Why matching on airmass matters.** In this sample, east-of-meridian exposures sit at higher
  airmass than west ones (median sec z - 1: 0.66/0.44 at CPT, 0.46/0.32 at TLV). So only an
  airmass-matched comparison separates the two hypotheses.
- **Pre-registered discriminator.** West minus east at matched airmass (side indicator + linear
  airmass, star and era-cell effects). CPT+TLV pooled: **+16.5 [+4.5, +27.9] m/s**. CPT +29.2
  [+11.6, +42.3], ELP +21.8 [+3.3, +39.3], LSC +1.0 [-7.7, +11.8], TLV +0.3 [-14.9, +19.7].
  - The airmass coefficient is consistent with 0 everywhere (pooled -8 [-29, +14]).
  - East-only and west-only airmass slopes have opposite signs at CPT (-31 / +34) and TLV
    (-24 / +48), the antisymmetric signature. Only at LSC do they share a sign.
  - **Verdict under the pre-registered rule: geometry-type (antisymmetric) favoured; background
    rejected as the main cause.**
- **Caveat: one variant does not agree.** The nearest-airmass west/east pair version gives CPT
  +13 [-7, +35], ELP +21 [+3, +43], TLV -13 [-38, +13], CPT+TLV -7.5 [-27, +14]. The
  antisymmetry is solid at CPT and in ELP's blue excess, and unconfirmed at TLV.
- **Held out** (2-fold over stars x 50; chromatic visit rms 21.69 with no term):

  | model | held out | CPT | TLV |
  |---|---|---|---|
  | linear HA | -1.07 [-2.36, +0.18] | -5.0 | -0.5 |
  | geometry tan z (sin q, cos q) | -1.04 [-2.36, +0.35] | -4.9 | -0.0 |
  | airmass | +0.35 | +0.4 | +0.3 |
  | pedestal share | +0.46 | +0.8 | +0.2 |
  | blue S/N | -0.02 | +0.5 | -0.3 |
  | all three | +0.93 | +1.0 | +0.5 |

  - Only the antisymmetric models beat their placebos. Adding any symmetric term to geometry makes
    the held-out score worse.
  - The measured 2-D pedestal share (61 frames, 3 stars) does not track C (Spearman -0.12).
  - The blue pedestal share in sample q is only ~2% (median 2.2%).
- **What this does and does not show.**
  - Geometry and linear HA cannot be told apart here (corr 0.99). "Geometry" therefore means a
    pointing-antisymmetric term: dispersion on the fibre face or feed flexure.
  - A fixed per-unit direction could not be tested; the per-era fit overfits.
  - What remains open is why only the blue responds. That fits the chromatic-defocus coupling
    proposed in nres5.

### Test B': the ~17 m/s achromatic per-visit term

- **Checks.**
  - The q RVs are from BANZAI e92-1d flux.
  - Residual vs trace offset on the 61 q frames with a 2-D extraction: -8 [-144, +139] m/s/px, an
    implied 0.1 m/s. Trace offset is excluded.
- **Screen of 25 per-visit candidates**, held out (night to night 21.23 m/s): none passes the
  pre-registered rule. The best is -0.25 [-0.91, +0.38]. The candidates:
  - simultaneous ThAr flux, saturation proxy and line chi2;
  - ThAr centroid error;
  - E2 drift, error and rms;
  - E3 value, error and gap;
  - arc age;
  - calibration-set identity (different-star visits on the same arc file: sigma_common -4.8 m/s);
  - fibre and fibre switch;
  - minutes since block start, time since the previous frame on the unit;
  - NRES pressure, ND position;
  - signed guide offsets, AGFWHM, guide sky;
  - star colour x tan z (sin q, cos q).
- **Small real effects.**
  - The first exposure of a visit reads -1.8 [-3.1, -0.4] m/s below the later ones (settling).
  - Exploratory: visits after a fibre switch scatter more (26.1 vs 17.9 m/s, CI of the difference
    [+0.1, +16.4]). This is ELP-driven, and per-star fibre offsets do not explain it (no
    leave-one-visit-out gain).
- **HD 26965's double TLV visit.** Same fibre, arc and flat. Residuals +68/+31 and +34/+24 m/s; a
  36 m/s jump between consecutive exposures; uncorrelated with a 33 m/s ThAr drift over the night.
- **Verdict.** Nothing tested explains the achromatic per-visit term. Its cause remains unknown.

Ledger rows have the prefix `nr7_` (in the results directory, not committed). The results README is
mirrored in `studies/nres6/README.md`.

## 2026-11-29: NRES star position on the fibre from the archived guider images (branch nres7)

nres3-nres6 left a ~17 m/s achromatic per-visit term that behaves like a pure image shift, plus a blue-only
hour-angle (HA) term that is antisymmetric about the meridian. Neither had been compared with where the star
actually sits on the science fibre. The archived guider frames show it: the fibre hole in the guider mirror is a
dark octagon, radius 6.4 px (3.1"), at 0.48"/px. Sample q (442 exposures, 19 quiet stars). Pre-registered in
`studies/nres7/README.md` (commit 4aff849). The measurement was then frozen, with one deviation (D1), before any
RV statistic (eb501df).

**Data.** 18,697 guider frames (29 GB) from 192 of the 249 q requests. 57 requests, all from 2023-2025, have no
guider frames. 354 exposures are measurable.

**Measurement.**
- The guider saturates on 99% of frames, so the star centre comes from the point symmetry of the unsaturated
  wings. Frame-to-frame scatter is 0.22-0.25".
- The hole is fitted precisely (0.04 px) only in sky-lit acquisition frames (73 requests).
- **The hole is not fixed relative to the nominal fibre pixel (CRPIX).** Between requests it moves 0.3-0.4 px rms
  at CPT and several px at TLV and LSC. CRPIX was reset 1-7 times per guider camera.
  - RV-independent check: the spectrum count rate drops by ~half when the star is > 2" from the request's own hole
    (Spearman -0.42).
  - It barely tracks the offset when the hole is a CRPIX-setting or unit median.
- So the primary offset (D1) is star minus the request's sky-lit hole (138 exposures). Otherwise it is star minus
  the hole "island" inside the saturated core, linearly calibrated (r = 0.94-0.96 against the sky-lit offsets;
  92 exposures).
- Offsets: |d| median 0.66" (16-84%: 0.27-1.52"), within-star sd 0.50" / 0.91" (guider x / y). That is enough
  leverage: 17 m/s would need only ~20-35 m/s per arcsec (a scrambling gain of ~60-100).

**P, primary: visit residual follows the offset? Not supported.**
- Held out (2-fold over stars x50, per-site 2-vector), night to night 21.23 -> 21.95 m/s, Delta +0.73
  [+0.05, +1.54].
- Every variant is also worse than no term: per site x camera, request-level holes only, island only, sky
  east/north, (d_par, d_perp), offset scatter.
- In sample, rms(a.d) is 2.4 / 4.0 / 7.4 m/s at CPT / LSC / TLV (95% upper 8-13).
- ELP shows a_x = +45 [+20, +101] m/s per arcsec on only 14 visits, which fails held out. It is exploratory, and
  ELP needs more offsets.
- Star position on the fibre does not explain the 17 m/s term. It is bounded at <~ 10 m/s where it can be measured.

**S: blue-only HA term along the parallactic angle? Not supported, but the geometry is real.**
- The star's offset along the parallactic angle is antisymmetric about the meridian at matched airmass. West minus
  east: CPT +0.72" [+0.36, +1.16], ELP +2.5" [+1.0, +4.3], TLV +0.88" [+0.11, +1.60]. LSC, the site without the HA
  term, gives +0.20" [-0.07, +0.54]. This is a measured pointing-dependent feed offset.
- It does not carry the chromatic term. Adding it reduces the CPT+TLV west-minus-east of the chromatic index by 7%
  (>= 50% was required), and it does not predict the index held out.
- That fits nres5/nres6: an image displacement along q exists, but the blue-only response needs another
  coupling, not the star's position on the fibre face.

**M: flux-weighted midpoint from guider flux.**
- Flux weights are W1, star flux in unsaturated rings. FWHM is not measurable on saturated frames, so the coupling
  variant is secondary.
- Correction rms 0.37 m/s (95th percentile 0.54, max 3.0); midpoint shift rms 17 s.
- Applied with no fitted parameter: night to night -0.011 [-0.027, +0.004] m/s, within night -0.026
  [-0.053, +0.014]. Real but negligible here, as predicted.

**For robofast and future NRES-like feeds:**
- Log the fibre/hole position measured on sky every acquisition, and guide to it, not to a fixed pixel.
- Keep an unsaturated guide image: bright targets need short guider exposures or an ND filter.
- Log per-frame flux for the midpoint.

Ledger rows have the prefix `nr8_` (in the results directory, not committed). The results README is mirrored in
`studies/nres7/README.md`.

## 2026-11-30: NRES TOI RV production run: validation on known planets, products for open candidates (branch toi1)

The nres2-nres7 chain applied to every public NRES e92-1d spectrum of a TESS planet host, pre-registered
in `studies/toi1/README.md` (commit 347a573) before any RV was compared with a literature value.
Two deviations were committed before the validation statistic: D1 (50f3824) PHOENIX templates for every
host, because the inferred-template solve met its convergence rule for only 2 of 8 pilot hosts (where it
agreed with PHOENIX); D2 (5ed4179) era cells from the union of the old and new breaks, because
re-detecting jumps with the new arcs dropped some full2 breaks and raised the standards from 18.5 to 21.0
m/s.

**Sample.** Set C (validation): hosts with a CP/KP TOI, 223 hosts and 2173 frames, of which 112 hosts
have frames. Set P (science): 126 PC/APC TOIs on 121 hosts not in C with >= 4 frames, 1358 frames.
3326 frames were downloaded (no failures), 205 reused; 147 extra master arcs were measured for nights no
arc covered.

**Chain.** Frozen full2 E1+E2 wavelengths (reproduced exactly), E3 from old + new arcs, zero-points per
era cell from the 19 standards (18.5 m/s night to night with blue orders down-weighted x0.25), PHOENIX
block RVs with per-star broadening, flags for S/N < 10, missing wavelengths and wrong targets (absolute
RV > 10 km/s from the systemic). The fit is linear: K free at the published ephemeris (Keplerian shape if
e >= 0.1), a per-visit covariance (7 m/s within night, 17 m/s per visit plus a REML star jitter), robust
clipping. A cell without standards gets its own offset, never an invented zero-point.

**Validation (set C): PASS under the pre-registered rule.**
- 46 CP/KP planets with published K (NASA Exoplanet Archive composite) on 36 hosts.
- Weighted mean K/K_pub = 0.985 [0.963, 1.199] (host bootstrap). Pull rms 1.00 [0.77, 1.21], robust
  0.94, mean 0.00; no |pull| > 3.
- The weighted mean is essentially two planets: TOI-1431 b (290.7 +- 9.3 vs 294.1 m/s) and WASP-18 b
  (1763 +- 69 vs 1814). Without them, 1.03 +- 0.10 (44 planets, exploratory). Six planets are detected
  at >= 3 sigma (also TOI-677 b, TOI-2497 b, TOI-778 b, HAT-P-60 b); the rest are small planets with
  sigma_K of 6-200 m/s, which test the error model rather than the scale.
- Unchanged by blue weight 0 or 1 or by dropping frames without standards. Dropping position-loose
  target matches leaves 38 planets and a wider CI (INCONCLUSIVE).

**Set P.**
- 52 TOIs could be fitted; 65 fail the minimum-visits rule because their >= 4 exposures sit on 1-2 nights.
  Median sigma_K 58 m/s.
- 8 have K/sigma_K >= 3. Five are km/s signals (TOI-585.01, 1951.01, 4416.01, 877.01, 121.01): stellar or
  brown-dwarf companions at the transit ephemeris.
- Three are planetary in amplitude: TOI-3460.01 (79 +- 16 m/s), TOI-6564.01 (81 +- 19; since published
  with K = 80.3 +- 2.0, an independent check) and TOI-1719.01 (169 +- 50, 6x its predicted K).
- One significant negative K (TOI-6074.01). Three useful upper limits below the predicted K.
- The nres4 forecast (29 detections at no excess, 21 at 35 m/s) assumed every exposure independent. The
  per-visit floor makes same-night exposures nearly redundant, and most candidates have few visits;
  realised, 3 planetary-amplitude detections plus 5 companions.

**What this means.** With honest per-visit errors the recalibrated archive recovers published
semi-amplitudes without bias and with calibrated errors, but only hot Jupiters around Tmag < ~9.5 stars
are measured well; for typical open candidates NRES archival data give upper limits of ~100-200 m/s or
companion vetting, not masses.

Per-TOI table: `studies/toi1/toi_summary.csv`. Ledger rows have the prefix `toi1_` (in the results
directory, not committed).

## 2026-11-30: Iodine-strength history (starved or condensing cell?) and where I2_0.1's tau Cet gain comes from (testbed branches i2hist, atlasnl)

Two questions, each pre-registered before any number was computed (`work/results/i2hist/README.md`,
`work/results/atlasnl/README.md`; exploratory additions labelled there). MINERVA's iodine cell is a Yale-built cell
(40 mm ID, AR-coated wedge windows) filled at 50 C and run at 55 C on its own controller, probe and heater on the
body, so the windows are the likely cold spots. If a window falls below ~50 C the iodine condenses there and the
column follows the vapour pressure of the coldest point; otherwise ("starved") the column is fixed.

**Conversion used.** Solid-iodine vapour pressure, Gillespie & Fraser (1936): log10(p/Pa) = 18.37971 - 3512.830/T -
2.013 log10 T (41 Pa at 25 C, 287 Pa at 50 C), so the column changes by 7.1% per K of the coldest point. The fitter's
iodine model is 1 + istr (T - 1), a depth scale; computed from the atlas at R ~ 80k, d ln istr / d ln column = 0.66
(orders 0.53-0.92). Fitted istr is ~1.00 in every order: the NIST scan's column matches the cell's.

**1. Strength history (i2hist).** ln istr per trace from the frozen v5 per-trace fits (27 stars, NIST; tau Cet and
sigma Dra also with I2_0.1 dispersion-corrected) and from new sigma-free fits of 509 B-star iodine frames (one per
second night, 2016-2026, both atlases); per-(class, telescope, order, era) medians removed; eras split also at the
three iodine-stage position changes.
- The strength varies night to night far above its measurement noise (median exposure error 0.06-0.13%): excess rms
  1.3% (B stars), 0.7% (stars), growing from 0.2% (2016) to 2.3% (2022-26, B stars). If all column: 0.28 K rms at the
  coldest point (B stars).
- Pooled within-era slope on the iodine-enclosure air temperature (PT100 B1), 30-day block CIs: B stars +0.44% per K
  [+0.20, +0.65] (NIST) and +0.46% [+0.24, +0.66] (I2_0.1), r 0.5, circular-shift p 0.08-0.10; 27 stars +0.16%
  [-0.07, +0.35]; tau Cet +0.52% [+0.30, +0.63]. Seasonal minimum of the strength (day 333) within 3 months of the
  coldest season. **Pre-registered verdict: condensing.**
- Exploratory, per era: the slope is entirely 2022-07 onward, when the room is uncontrolled. Then the enclosure air
  ranged 20.9-33.1 C, the cell controller's own reading wandered 54.6-55.2 C with it (r 0.93), and the B-star strength
  followed with r 0.91-0.95 (9% peak to peak; +0.77% per K of enclosure air, unchanged with the fitted LSF width as a
  co-regressor). A fixed column cannot do that (Boltzmann redistribution is well under 1% per K); it is +1.2% column
  per K, i.e. the coldest point moves ~0.16 K per K of enclosure air. In the controlled eras (enclosure 25.06 +-
  0.002 C to 2019) there is no positive slope (2018-19 is negative, r -0.48), so the data cannot say whether the cell
  was starved then. Steps common to B stars and stars: 2018-10 (+1.3%), 2019-10 (stage move, -0.6% / -2.0%), 2020-09
  (+2.2% / +1.6%).
- **No effect on tau Cet:** held-out (7-day blocks) prediction of tau Cet's nightly residuals from its own strength or
  from the other stars' and B stars' strength that night changes the ML excess by +0.01 to +0.04 m/s (CIs include or
  exceed 0); slopes -0.07 to +0.03 m/s per 1% strength, |b| < 0.3-0.5 at 95%. The per-trace free istr absorbs the
  column change; the cell is not tau Cet's limiting factor.

**2. Where the atlas gain comes from (atlasnl).** atlassym found the specfast linearised response to the atlas
difference delta predicts the nightly NIST -> I2_0.1 shift (r 0.72) but only -0.09 of the -0.35 m/s gain in tau Cet's
ML excess.
- Level A (full set, 352 exposures / 214 nights, no new fits): the production I2_0.1 per-trace velocity changes pushed
  through the NIST chain with clipping and error model frozen reproduce the gain (-0.37 [-0.79, -0.06], 1.06 of it);
  re-clipping, error scale and the I2_0.1 errors move it by <= 0.03. Per trace the sim predicts the fitter's change
  with slope 0.67, r 0.57; the linear part carries -0.11, the unpredicted remainder -0.26 [-0.50, -0.02] (0.74 of the
  gain; with per-(telescope, order, era) means removed -0.20 [-0.42, 0.00]), in orders 6-15, on all four telescopes,
  and mostly at BERV > -14 km/s (-0.16 [-0.33, -0.01]).
- Level B (exact refits, 101 exposures / 59 nights, 11 effective atlases, production fitter, NIST sigma map;
  base and production I2_0.1 reproduced bit-exactly): measured gain there -0.24 [-0.68, +0.10] (CI includes 0, so
  fractions are descriptive). I2_0.1 with the NIST sigma map 0.83 of it; NIST minus delta only (r1) 0.88; the
  linearised simulation of the same delta 0.17. Even part S 0.63, odd part A -0.33, gaps G 0.04. The response is
  linear in the atlas (ladder curvature rms 1.2 m/s per trace of 12.1; r1 - 2 r05 -0.04); the chunk-level shift /
  depth part of the swap moves traces by ~8 m/s but per (telescope, order) constants, no gain (+0.11); the sigma map
  <= 0.04.
- Exploratory (written after level B): the same refits on noise-free data (each trace's own NIST model as data)
  reproduce the gain (0.88 / 0.92); the data-coupled part carries nothing (0.00 / -0.08). The fitter and the
  linearised simulation agree per trace at r 0.87 but differ by ~4.5 m/s rms per trace, deterministically, and that
  difference is what correlates with tau Cet's NIST residuals.
- B stars refitted with NIST (107 frames) keep 83% [79, 87] of the odd (line-centroid) part of the atlas difference
  in their residuals: atlassym's reading is confirmed -- the frames follow I2_0.1 in the line centroids (NIST has
  small centroid errors relative to the cell, ~0.07% at R ~ 80k, carrying no RV share); the even and gap parts are
  bracketed at 60-77% and 77-95% of the way to NIST.

Verdicts:
- Cell: condensing when its surroundings swing (2022-26); its column then varies by ~10% with the room. For the PI:
  window heating or insulation would restore a fixed column. Keep istr free per trace until then; it costs tau Cet
  nothing measurable.
- Atlas gain: pre-registered rule "model mismatch" -- not chain clipping or weights, not the LSF map, not non-
  linearity, not the chunk-level part, not data coupling. It is the production fitter's deterministic, configuration-
  dependent response to the line-by-line (even) part of the atlas difference, which specfast's linearised model does
  not reproduce. Until an ablation of the fitter's settings (iodine point sampling vs supersampling, D(p), telluric
  mask, LSF sigma, template) finds which one differs, the specfast machinery's predictions of atlas effects are
  incomplete for this fitter, and whether I2_0.1's gain is a better atlas or a fitter-specific cancellation stays
  open. tau Cet's ~1.4 m/s unexplained excess is unchanged.

Results: `work/results/i2hist/` (README.md, eval.out/json, kappa.json, series.npz, bstar_fits.fits) and
`work/results/atlasnl/` (README.md, eval.out/json, chains/, fits/, synth/, bstar/). Ledger rows `ih_*`, `nl_*`
(ledger_rows.csv in each; not added to ledger.csv).

## 2026-11-30: NRES TOI gamma+K vetting fits and era-cell confounding (branch toi2)

Follow-up to toi1, pre-registered in `studies/toi2/README.md` (512857d) before any K was computed. Same
exposure RVs. Model A fixes the TESS period and epoch, assumes a circular orbit, fits only gamma and K,
and fixes the noise at the toi1 model (7 m/s per exposure, 17 m/s per visit, no jitter). Checks: J adds
48 m/s jitter at Tmag >= 9; Z adds a per-cell zero-point random effect; B frees an offset per era cell.

**Zero-points are not exact.** On the standards, leaving one star out gives a cross-cell excess of
sigma_zp = 19.5 m/s [11.7, 27.9]; the formal zero-point errors are 21 m/s (median), because most cells
hold 1-3 standards. toi1 treated them as exact.

**Set C: the gamma + K fit fails the toi1 validation rule.** K/K_pub 0.899 [0.674, 0.987], pull rms
1.99 [1.35, 2.61] (robust 1.05), against toi1's 0.985 and 1.00. The tail is active stars without
jitter (AU Mic), eccentric planets fitted circular (TOI-677, TOI-4603), a two-visit A star (KELT-9) and
a sibling fixed at zero. Adding jitter or zero-point uncertainty brings the pull rms only to 1.8.

**Set P.** 92 TOIs fitted (40 newly, median sigma_K 70 m/s). 16 have K/sigma_K >= 3, 8 of them with
|K| < 1 km/s. The 3 new ones are km/s companions. No new upper limit below the predicted K (3 overall).
With pull rms ~2, only >= 6 sigma is safe: 8 TOIs, all with K >= 600 m/s.

**Confounding.** Six |K/sigma_K| >= 3 results lose their significance once each era cell has a free
offset: TOI-6260.01, 831.01, 6062.01, 4361.01, 5088.01 and 6074.01. TOI-6074.01's -62 +- 13 m/s is
entirely an ELP-vs-TLV cell comparison (B unconstrained). TOI-4494.01 changes sign (+600 to -557 m/s).

**What this means.** For archival NRES, gamma + K at fixed noise is not a safe vetting statistic: without
a jitter term and cell-offset uncertainty its errors are about 2x too small. Two-visit fits only flag
km/s companions. toi1's REML fit with free offsets per zero-point-less cell remains the calibrated
product; the per-TOI f_within column says how much of each K rests on cross-cell zero-points.

Per-TOI table: `studies/toi2/vet_table.csv`. Ledger rows have the prefix `toi2_` (in the results
directory, not committed).

## 2026-11-30: Which fitter setting carries the deterministic response to the atlas difference? (testbed branch atlasnl2)

Follow-up to atlasnl, where noise-free synthetic refits showed the production fitter reproduces ~0.9 of tau Cet's
I2_0.1 gain from the even, line-by-line part of the atlas difference alone, while the specfast linearised simulation
gave ~0.17. Pre-registered in `work/results/atlasnl2/README.md`, with addenda A-C that record every change made after
a result was seen. The atlasnl subset was used: 101 exposures, 59 nights, frozen NIST chain. The measured I2_0.1 gain
there is -0.24 m/s in ML excess, CI [-0.68, +0.10].

**Method.** The fitter's response is linear in the atlas and does not depend on the data, so each configuration was
run on its own noise-free model at the production solution. Every configuration got the Gauss-Newton response, and
every one the linear table could not rule out was also refitted exactly. That fallback happened because the
pre-registered validation failed: per trace the linear and exact responses agree to r 0.993, but the gain differed by
0.05-0.09 m/s. Two runs were broken and repaired before the final numbers:
- The iodine as T^k (specfast's optical-depth scale) produced NaN in a few saturated cores until the transmission was
  clipped at 1e-6, specfast's floor.
- One exact equal-weight refit failed to converge. Such failures are replaced by the trace's linear response, under a
  rule written before the recomputation.

**Per setting** (change in the synthetic delta-only gain against production, paired 7-day CIs). The rule: a setting
"carries" the response if it moves the gain by >= 0.10 m/s with a CI excluding 0.
- Numerical settings change nothing: iodine or template supersampling, a twice finer model grid, cubic resampling and
  pixel integration all move the gain by <= 0.01 m/s.
- Model settings move it by <= 0.06 m/s, each with a CI including 0 or a change under 0.05: window edges, D(p), the
  quadratic wavelength term, the continuum order, the telluric mask, LSF width or shape freedom, one global sigma,
  fixed istr, the T^k iodine model, and I2_0.1 as the base atlas.
- Equal pixel weights come closest: +0.10 [-0.01, +0.25] exact, +0.12 [+0.01, +0.26] linear. For the full I2_0.1
  swap they do carry: +0.23 [+0.05, +0.46].
- A flat star cannot be tested: with no stellar lines there is no stellar velocity.

**specfast side.** The sim was rerun with its settings matched step by step.
- **The atlasnl contrast was mostly an injection artefact.** atlasnl injected the sim's signature over all 352
  exposures but the fitter's over the subset only. Injected the same way, the as-run sim gives 0.42 of the gain
  against the fitter's 0.88. The difference, +0.11 [-0.07, +0.33] m/s, is not significant.
- Per trace, the sim's gap to the fitter (remainder 4.2 m/s rms, r 0.887) narrows most when the sim is linearised
  around NIST, the fitter's base atlas, with delta applied to the iodine optical depth: 2.8 m/s, r 0.951. That misses
  the pre-registered 2.25 m/s, and its gain is 0.33.

**Targeted checks** (exploratory: no single setting dominated). These are real-data refits of the subset.
- With the iodine as T^k, the I2_0.1 gain is unchanged: -0.24 [-0.65, +0.27], against -0.24 in production.
- With equal pixel weights the NIST excess gets much worse (+0.91 [+0.27, +1.67]) and the I2_0.1 gain is inconclusive:
  -0.10 [-0.49, +0.49].

Verdict:
- Under the pre-registered rules, nothing carries the response and nothing closes the gap: it is spread across
  settings. No numerical approximation in the production fitter is involved, and the fitter's iodine
  parameterisation is not either. What remains between sim and fitter is mostly the sim's linearisation point
  (I2_0.1 vs NIST base) and its idealised photon weights. The fitter's responses are not in question.
- Nothing found makes I2_0.1's gain an artefact of the fitter. It survives a change of iodine model, and it is
  sensitive only to how the pixels are weighted. That supports I2_0.1 as a genuinely better atlas for MINERVA's tau Cet
  RVs, at the ~0.3 m/s level the subset can resolve.
- For specfast: linearise atlas-difference predictions around the fitting atlas and apply the difference to the
  iodine itself, not as a pre-broadened absorber. Compare signatures only when they are injected into the same
  exposures.
- tau Cet's ~1.4 m/s unexplained excess is unchanged.

Results: `work/results/atlasnl2/` (README.md, eval.out / eval.json, lin/, sim/, chains/). Ledger rows `nl2_*`
(ledger_rows.csv, not added to ledger.csv).

## 2026-11-30: NRES blue orders: an additive floor or HA term does not beat the fixed weight; orbit-aware wrong-target test (branch bluew2)

The toi1 run down-weights orders >= 96 by a fixed factor 0.25 for every star. Two principled
alternatives were pre-registered in `studies/bluew2/README.md` (c5ec5a0), with all parameters fitted
leave-one-star-out on the 19 standards:
- F: an additive per-order systematic floor, smooth in wavelength (Fs: per site);
- H: a chromatic hour-angle term per site and wavelength bin, plus a floor.

**Verdict: W stays.**
- Sample q, held out: W 18.47, F 18.54 (+0.06 [-0.75, +1.22]), Fs 18.53, H 18.78 m/s. All CI upper
  bounds exceed the +1.0 m/s non-inferiority margin.
- Set-C hosts with published orbits, mean ln(visit scatter / W): faint-or-hot +0.08 (F) and +0.11 (H),
  worse, CIs include 0; bright FGK -0.14 (F) and -0.18 [-0.37, -0.02] (H).
- The set-C validation passes for every variant: K/K_pub 0.98-1.00, pull rms 0.94-1.00.

**Why.** The floor measured from order-to-order disagreement on the standards is large everywhere:
33-46 m/s in the red, 79 m/s at 450 nm, 144 m/s at 425 nm. It includes template and telluric order noise
as well as the hour-angle drift. As an additive term it nearly equalises the order weights, which helps
high-S/N stars and costs low-S/N ones: the reverse of the motivation. The blue orders carry only 37-40%
of the photon RV information on these hosts, even above 6200 K, so the fixed weight costs faint and hot
stars less than expected.

**Wrong-target fix.** toi1 flagged frames more than 10 km/s from the host's median absolute RV, which
flagged the orbit extremes of km/s binaries. The fix fits a circular orbit at the TOI ephemeris to the
absolute RVs when there are >= 4 visits, and flags only frames off that model. A deviation recorded
before any blue-weight variant was computed removed a contrast criterion and the 3-frame orbit fits,
which had cost 4 genuine host flags. Results:
- All 11 wrong-target hosts stay flagged.
- 32 frames recovered.
- TOI-585.01 keeps 10 of 10 frames (K 14271 +- 41 m/s); TOI-1951.01 keeps 8 of 8 (10677 +- 802).

Ledger rows have the prefix `bw2_` (in the results directory, not committed).

## 2026-11-30: Spectroscopic [M/H], Teff and vsini of 10 TOI hosts from archival NRES spectra, calibrated on the RV standards (branch feh1)

**Purpose.** Priors on metallicity (and Teff, vsini) for global fits of 10 TOI hosts. The method
was pre-registered in `studies/feh1/README.md` before any parameter was computed, with three
recorded deviations. The tables are in `studies/feh1/`.

**Data.**
- Rest-frame coadds of BANZAI-NRES e92-1d spectra, orders 78-112, telluric-masked.
- Each frame is shifted by its own absolute RV, so SB1 hosts coadd correctly.
- Calibrators: the 19 quiet RV standards of nres3 (sample q), and 7 further NRES standards (q+).
- Literature values come from catalogue files, not memory: Gaia benchmarks (Heiter+2015 /
  Jofre+2014), then Brewer+2016, Valenti & Fischer 2005 and PASTEL.
- [alpha/Fe] for each standard comes from Brewer+2016 or Valenti & Fischer.
- [M/H]_lit = [Fe/H] + log10(0.694 x 10^[alpha/Fe] + 0.306) (Salaris+1993).

**Model.**
- PHOENIX-ACES, solar-scaled: Teff 4600-8200, logg 3-5, [M/H] -1.5 to +0.5.
- Cubic interpolation of the spectra; LSF R = 53,000.
- Rotation convolved with radial-tangential macroturbulence; zeta from Doyle+2014.
- Per-order cubic continuum.
- Variants:
  - **A:** logg fixed at TIC v8.2;
  - **B:** all free;
  - **C:** SPC-style normalised CCF peak height on a (Teff, logg, [M/H], vsini) grid. The surface
    is spline-interpolated and maximised at the TIC logg. Mg b region (C-Mgb) or orders 78-104
    (C-multi).
- The solar-scaled fit measures an overall metallicity, called [M/H]_fit here.

**Calibration** (leave-one-out over the standards; constant offset, as registered).

| variant | sigma_cal [M/H] vs [M/H]_lit (vs [Fe/H]_lit) | sigma_cal Teff | note |
|---|---|---|---|
| A | 0.061 dex (0.092) | 111 K | offset -0.25 dex; Teff trend -213 K per 1000 K |
| B | 0.102 (0.124) | 147 K | logg sigma 0.30 |
| C-Mgb | 0.079 (0.091) | 69 K | HD 103095 ([Fe/H] -1.46) outside C's window |
| C-multi | 0.087 (0.111) | 83 K | |
| C, logg free | 0.12-0.14 | 133-194 K | logg biased by -0.5 to -0.9 |
| A, orders 78-112 (sensitivity) | 0.038 (0.077) | 59 K | no significant trend |

- **The pre-registered rule passes:** A, 0.061 <= 0.15 dex.
- **Every variant calibrates tighter against [M/H]_lit than against [Fe/H]_lit.** The grid
  measures overall metallicity. The [M/H]-calibrated number is what MIST's solar-scaled `star.feh`
  should take.
- **C reproduces SPC's quoted floors** (~50 K, 0.08-0.10 dex): 69 K and 0.079 dex. Without the
  logg prior it degrades 2-3x. The logg prior is what breaks the Teff-logg-[M/H] degeneracy, in
  SPC as in A.
- **A's residuals trend with Teff.** K dwarfs come out ~100 K too hot and only ~0.15 dex low; G
  dwarfs ~150 K too cool and ~0.29 dex low.
  - Adding the bluest orders (78-112: H-gamma and the dense blue line forest) removes the trend and
    halves the scatter. This was a registered sensitivity run, so it is not the primary. It is the
    configuration to use next time.
- **Small effects:**
  - [alpha/M] = +0.2 on tau Cet: +0.03 dex (with a 10% better chi^2).
  - Leave-one-node-out interpolation error: <= 0.017 dex.
  - Benchmark stars swapped to Brewer values: 0.056.
- **vsini** exceeds Brewer et al. 2016 by +2.0 km/s for slow rotators. Probably the true resolution
  is below the assumed 53,000, or zeta is underestimated. Below ~4 km/s, vsini is an upper limit.

**Targets** (calibrated; [M/H] is the MIST input):

| TOI | recommended [M/H] | Teff (K) | vsini (km/s) | note |
|---|---|---|---|---|
| 3460 | +0.20 +/- 0.12 | 6364 +/- 122 | 4.6 | TRES SPC +0.28 +/- 0.08: consistent |
| 6564 | -0.05 +/- 0.07 | 5835 +/- 86 | 3.5 | |
| 1719 | -0.17 +/- 0.09 | 5807 +/- 80 | 9.0 | A -0.24, widened for the blend (15% veiling +0.13); FIES SPC -0.10 +/- 0.08: consistent |
| 4597 | not measured | 7759 +/- 154 | 153 | delta Scuti; vsini > 100 |
| 6260 | not measured | 7269 +/- 131 | 103 | vsini > 100 |
| 877 | none | - | - | wrong star observed (below) |
| 4416 | -0.27 +/- 0.29 | 6487 +/- 150 | 19.6 | A (-0.51) and C (-0.03) disagree; A is unstable across order sets |
| 6074 | -0.04 +/- 0.07 | 5789 +/- 92 | 2.7 | |
| 585 | -0.02 +/- 0.07 | 6080 +/- 91 | 11.8 | its flagged frames are orbital motion: same answer with them |
| 1951 | +0.22 +/- 0.12 | 7061 +/- 155 | 26.6 | A by rule; B and C lower by 0.3; Teff near Gaia's 7229, not the TOI catalogue's 5877 |

- **Does C beat A on hot or fast rotators? Not demonstrably.** No standard rotates faster than
  10 km/s, so neither method is calibrated there.
  - TOI-585 (12 km/s): A and C agree to 0.06.
  - TOI-4416 (20 km/s): C is self-consistent (Mgb and multi agree), while A moves 0.4 dex between
    order sets.
  - TOI-1951 (27 km/s, 7000 K, S/N 18): C-Mgb is unmeasurable (jackknife 0.47 dex) and A and
    C-multi differ by 0.34.
  - TOI-4597 (153 km/s): unmeasurable by every method.
  - On the standards, A beats C in [M/H] (0.061 vs 0.079) and C-Mgb beats A in Teff (69 vs 111 K).
- **TOI-877: the archival "TOI-877" spectra are of another star.** All 7 frames point ~90" south
  of TOI-877, at Gaia DR3 5502795117060216192, and were matched to the TOI only loosely by
  position. That star is a sharp-lined ~5550 K G star whose RV ranges over 63.7-78.8 km/s; the TOI
  host is a 7700 K star.
  - Neither our parameters nor the toi1 RVs of "TOI-877" describe the TOI host.
  - The other nine targets point within 1.6".
- **SB2 search:** the 3-sigma CCF side peaks sit at fixed +-25-40 km/s lags, whatever the
  primary's velocity, so they are sidelobes. No moving secondary is seen.
- **TESS rotation** (quick look, information only): no target shows the same period in >= 2
  sectors at the registered power. TOI-1951 (2.41 d twice, weak) is the only repeated period.

Tables: `studies/feh1/` (targets_table.csv, calibration.csv, standards_fits.csv). Ledger rows `feh1_*`
(241; ledger_rows.csv with the NRES results, not added to ledger.csv; 0 validation errors).

## 2026-11-30: NRES TOI frames matched by header pointing: 4 fits retracted, validation unchanged (branch match2)

Pre-registered in `studies/match2/README.md` (46fcfd2) before the toi1 and toi2 tables were
recomputed.

**What was wrong.** toi1 matched archival frames to TOI hosts by OBJECT name or by position. The
position separation was measured from the archive's search-area centre, which is often 1-5' off the
pointing, so frames of other stars passed as "loose" matches.

**The fix.** The BANZAI header RA/DEC is the requested J2000 position. On exact matches it agrees
with the TOI catalogue to a median of 0.2-0.4".
- A frame is used only if its header pointing is within 5" + 30 yr x |PM| of the TOI host.
- The archive separation is kept for reference. The OBJECT name is recorded as a cross-check.
- 70 of 3531 frames are off target, on 14 hosts.

**Effect** (every change was pre-registered except two explained hosts without a K):
- **Retracted fits to other stars:**
  - TOI-877.01 (HD 47540; toi2 K 5725 +- 23 m/s).
  - TOI-6066.01 (the TOI-6065 host).
  - TOI-3052.01 (HD 106906).
  - TOI-3063.01 (the Be star QY Car; toi2 -16309 +- 2675 m/s, -6.1 sigma).
- **Now no_data:** TOI-7909.01, 5982.01 and 1943.01.
- **TOI-2459.01:** loses a frame of its wide co-moving companion HD 36223.
- **Corrected toi1 lists:**
  - The set-P km/s-companion list is TOI-585.01, 1951.01, 4416.01 and 121.01.
  - 7 TOIs reach K/sigma_K >= 3 (was 8).
- **Corrected toi2 lists:**
  - K/sigma_K >= 3: 15 TOIs (was 16).
  - K/sigma_K <= -3: 6 (was 7).
  - The "safe" K/sigma_K >= 6 list: 7 (was 8).
- **Unchanged:** the set-C validation statistic is identical (toi1 0.985 [0.963, 1.199], pull rms
  1.00, PASS; toi2 FAIL as before). No off-target host carries a validation planet.
- **Not followed up:**
  - TOI-5394: all 6 frames are flagged wrong-target by RV, but the pointing is right. Probably an SB
    or a wrong SIMBAD RV.
  - TOI-2048: 55 km/s from SIMBAD on 2 frames.
  - TOI-1643: a neighbour 2 mag fainter lies 3.1" away.

Tables: `studies/match2/` (toi_summary.csv, vet_table.csv, changed_rows.csv). Ledger rows `match2_`
(11, with the NRES results; not added to ledger.csv; 0 validation errors).

## 2026-12-03: specfast-doppler on tau Ceti, all eras: does the 1.78 m/s common nightly excess survive the joint model? (PR #10)

First full-archive run of the merged realdata branch (main merged, 144 tests
pass) at the adopted iodine sampling (0.125 km/s grid, cell-averaged x4,
atlas linear in transmission). Inputs reproduce the frozen v5 chain's
choices, converted from the test bed's products into the documented
`doppler.calib` formats: the x2-0.4 extraction (`.x2.proc.fits` +
diagnostics), the NIST 2018-08 FTS iodine scan, the DSST template, the
kiwispec.yaml per-telescope breaks plus the v5 extra T2 break and T3
exclusion, timing and T2 count-slope corrections recorded as correction
tables. The joint model adds the per-era B-star GH LSF maps (Be0), the
optics wavelength (static curves + D(p) + S(p) + per-block quadratic), the
learned iodine correction, modelled tellurics, a modify-mode template and
CTI in the forward model. Run configs and converters are
collaboration-private.

**Scoring is the threeway chain itself**: the engine's per-block
velocities go through the test bed's v5 chain (gates, timing from all
eras + T2 count slope, level 1 with REML error scale, era zero-points
jointly with sigma Dra's x2-0.4 fits) and `episodes_budget`. On the test
bed's own fits this reproduces the reference exactly: ML nightly excess
1.78 [1.62, 1.96], within-night 0.00 [0.00, 0.28], per-telescope part
< 0.62 m/s (95%). Paired differences use the night-block bootstrap
(evaluation protocol). The engine follows the instrument description's
exclusion windows (2017 vacuum outage, 2019-10, 2020-09), so it scores
325-326 of the 352 exposures; on the 324 common ones v5 has 1.65 m/s.
The coordinator-requested misfit metric is the per-trace pixel chi2_r
(median over the traces that enter level 1) and its square root, the
residual/formal ratio.

**All eras** (ML excess: 68% profile interval):

| Run | N / nights | nightly wrms | within-night excess | ML nightly excess | per-tel part (95%) | pixel chi2_r (ratio) | REML beta |
|---|---|---|---|---|---|---|---|
| test bed v5, x2-0.4 + CTI | 352 / 214 | 2.43 | 0.00 | 1.78 [1.62, 1.96] | < 0.62 | 4.66 (2.16) | 0.81 |
| specfast v5-equivalent | 326 / 195 | 2.35 | 0.00 | 1.65 [1.48, 1.84] | < 0.70 | 4.52 (2.13) | 0.79 |
| specfast joint, 8 sweeps | 325 / 195 | 2.46 | 0.94 [0.75, 1.13] | 2.30 [2.14, 2.48] | < 1.05 | 1.39 (1.18) | 1.15 |

Paired on identical exposures (v5 -> run, 95% CI):

| Comparison | ML excess d | wrms d |
|---|---|---|
| test bed v5 -> specfast v5-equivalent (324 exp) | +0.00 [-0.13, +0.12] | -0.00 [-0.08, +0.07] |
| test bed v5 -> joint (324 exp) | **+0.65 [+0.25, +1.04]** | +0.11 [-0.18, +0.38] |
| same, 2016 / 2017 | +4.08 / +1.13 [+0.58, +1.93] | +1.58 / +0.85 [+0.21, +1.26] |
| same, 2018-19 / 2020+ | +0.19 [-0.38, +0.74] / +0.49 [-0.42, +1.75] | -0.17 [-0.59, +0.25] / -0.19 [-0.65, +0.30] |
| joint of 11-25 (0.25 km/s, point-sampled) -> joint | -0.11 [-0.16, -0.04] | -0.11 [-0.17, -0.04] |

- **The port is exact.** The engine's v5-equivalent configuration and the
  test bed agree to 0.00 m/s in ML excess and wrms.
- **The joint model fits the pixels 3.3x better and the RVs no better.**
  Pixel chi2_r falls from 4.5 to 1.39 (residual/formal 2.13 -> 1.18), so
  the formal errors shrink by ~30% (exposure median 2.01 -> 1.42 m/s,
  photon floor nightly 1.04 -> 0.77). The nightly scatter does not
  shrink: wrms is unchanged overall, slightly (not significantly) lower
  from 2018 on, and worse in 2016-17. With smaller errors and the same
  scatter, the ML excess rises to 2.30 (2.19 beyond the within-night
  term), and within-night is no longer photon-limited (0.94 m/s).
- **No BERV or season dependence**: r(nightly residual, BERV) +0.06;
  removing BERV and season terms leaves 2.27.
- **Mostly common to all telescopes, but the joint errors expose a
  per-telescope part.** With honest errors the telescope-differential
  series have excesses of 1.70, 1.49, 1.50, 0.58 m/s (T1-T4), zero under
  v5's inflated errors. Their combined per-exposure share is < 1.05 m/s
  (95%), so at least ~2.0 of the 2.3 m/s is common. v5's "per-telescope
  part < 0.62" bound was set at an error scale ~1.75x photon
  (sqrt(chi2_r) x beta), which hides telescope disagreements of that size.
- The adopted iodine sampling helps a little over the 11-25 joint run
  (-0.11 in both metrics, every era).

**Ablations on one season** (2018-07..2019-01, 93 exposures, 60 nights;
the full-data ablations cost ~3.5 h each at 4 workers and were not run).
Cold-started joint fit (4 sweeps), then each variant warm-started for 3
sweeps; the control is the joint model continued for the same 3 sweeps.
Paired against the control:

| Variant | pixel chi2_r | ML excess | d ML excess | d wrms |
|---|---|---|---|---|
| control (joint, +3 sweeps) | 1.34 | 1.47 | (+0.05 vs before) | (+0.04) |
| frozen Gaussian LSF instead of the GH map | 1.38 | 1.35 | -0.12 [-0.32, +0.11] | -0.07 [-0.21, +0.09] |
| + illumination kernel, GH | 1.34 | 1.89 | **+0.42 [+0.11, +0.71]** | **+0.31 [+0.09, +0.52]** |
| + illumination kernel, B-star basis | 1.34 | 1.88 | **+0.41 [+0.17, +0.63]** | **+0.33 [+0.14, +0.49]** |
| learned iodine correction off | 1.59 | 5.85 | **+4.38 [+3.17, +5.47]** | **+3.99 [+2.94, +4.90]** |
| fixed DSST template, no learned correction | 4.00 | 1.84 | +0.37 [-0.29, +1.02] | **+0.61 [+0.21, +1.05]** |
| per-block polynomial wavelength from stored wavelengths (cold blocks) | 1.37 | 1.41 | -0.06 [-0.27, +0.16] | -0.05 [-0.22, +0.12] |

The per-block polynomial lowers the total chi2 by 28% at the same median
chi2_r, so the optics base fits a tail of poor blocks worse; the RVs do
not notice.

On these exposures v5 has ML excess 1.65 and wrms 2.23. The season joint
fit beats it on wrms (-0.47 [-0.87, -0.07] for the control) but not on
excess (-0.18 [-0.74, +0.42]). The season-only template sees one season's
BERV range; the all-era joint does not repeat the wrms gain in 2018-19
(-0.17, n.s.).

**What the pixel misfit is.** Inside the joint model the LSF shape is not
where the chi2 lives. A frozen Gaussian fits nearly as well as the per-era
GH map (1.38 vs 1.34), and the illumination kernel lowers chi2 by 1.2-1.4%
while making the RVs worse (the lsfillum result, reproduced). The step
from ~4 to ~1.35 is the star: the tabulated DSST template gives chi2_r 4.00
(the v5 value); learning the template takes it to 1.59; the learned
iodine correction takes it to 1.34. So the ~0.8% line-scale misfit that v5
leaves is mostly template mismatch, which the modify-mode template absorbs
(with the observed-frame iodine correction keeping the atlas error out of
the template).

**Answer: the common nightly excess survives the joint model.** Removing
the pixel misfit (chi2_r 4.5 -> 1.4) does not reduce the nightly scatter,
so the e2esim reading "noise-only 0.90 m/s, with the misfit 1.78" does not
hold in this direction: the misfit inflates v5's errors but is not what
scatters the nightly RVs. None of the model components the engine can
switch (LSF map vs Gaussian, illumination kernel, learned iodine
correction, template, wavelength base) takes the term. It remains
mostly common to all telescopes and not BERV- or season-dependent. It
lies outside the spectral model, so it is instrumental (feed, guiding,
timing) or stellar. Compare it as nightly wrms (2.35-2.46 m/s in
every model here), not as an excess over formal errors, because the excess
depends on the error scale each model reports.

**Engine issues found** (for the specfast core):
- The (exposure, channel) velocity combination's error ignores the
  block-to-block scatter. A starved fibre whose blocks scatter by km/s
  (frac_rms 0.4-0.9, mostly unconverged) comes out at +711 m/s with a
  13 m/s error. It passes the < 20 m/s filter of the convergence metric
  (dv_max 98-107 m/s in sweeps where nothing else moves) and the 1000 m/s
  template gate. The scorer's frac_rms gate removes it, so the RVs here
  are unaffected.
- Warm start across a change of `wavelength.base` (optics -> pipeline)
  silently reuses the per-block wavelength coefficients, which are
  perturbations of a different base: every block diverges and the run
  stops with "no block passed the fit gates". The run here used a state
  copy without per-block parameters.
- With `star.mode: fixed`, `iodine.learned_correction: true` is accepted
  and ignored (no correction grid is built, a `correction_file` is not
  applied); the run is identical to the correction-off run to the last
  digit. A fixed template cannot carry a learned or transferred iodine
  correction, so template and correction cannot be separated in that
  direction.
- The alternation is not monotone. Total chi2 rises between sweeps in the
  season runs (control: 48.40M -> 50.31M -> 50.61M), and the all-era run
  plateaus at dv_p95 0.5-0.9 m/s and per-order offset rms 1.25 m/s per
  sweep (tolerance 0.2 not reached in 8 sweeps), as on 11-25.
- Cost: 0.125 km/s with x4 cell averaging runs ~30 min of block fits
  plus ~25-40 min of template step per sweep for 18,812 blocks at 4
  workers (8 h for 8 sweeps), peak ~6.7 GB across the process tree.

Ledger rows `sf_season_*`, `sf_joint_g0125`, `sf_v5eq_g0125`,
`sf_joint_x04_1125`, `v5_x04_cti` (study "specfast PR #10 tau Cet
validation").
## 2026-12-03: NEID solar floor: specfast is photon-limited; the within-day 0.8 m/s is p-modes (branch neidfloor)

Pre-registered split-half test (studies/neidfloor/README.md) on the
per-block velocities of the 2026-11-25 solar runs (6 days, 18 orders, no
new fits). Each exposure's blocks are split into two halves, either
alternate segments within each order (S) or alternate orders (O). Noon
blocks: 20-21 exposures a day at a 83-93 s cadence.

- **Photon-limited:** the half-difference scatters at 1.14 / 1.16 (2021,
  S / O) and 0.84 / 1.13 (2024) times its formal error. So specfast's
  incoherent noise is its formal error x ~1.1, the same ~13% as the
  per-block residual/formal excess, and that excess is white (it bins
  down). It is a ~10-15% scale on the formal errors, not a floor.
- **The within-day ~0.8 m/s is the Sun's p-modes,** not specfast. It is
  common to both halves (0.70-0.82 m/s, r 0.6-0.9) and to the DRP. It falls
  from 0.75-0.84 to 0.21-0.31 m/s (DRP 0.21-0.26) once a bin covers one
  5-min period (4 exposures). A white signal would have fallen only to
  0.37-0.42. "specfast 0.80 vs DRP 0.78 within-day" therefore never measured
  the photon floor.
- The pre-registered binning-slope test is inconclusive (slopes -0.82,
  -0.33, -0.59, -0.61; about +-0.2 each from ~15 four-exposure bins; N = 8
  unmeasurable), with no sign of a red incoherent floor.
- Open: whether the ~1.1 formal-error scale is NEID-specific (L1 variance)
  or general to specfast's error model. A day-to-day floor test needs the
  77-day line-atlas data set.
## 2026-12-03: NEID injection test: specfast's errors are right; the 1.13 block excess is in the data (branch neidinj)

Pre-registered (studies/neidinj/README.md). One solar day (2021-04-03, 40
frames) and four orders (454-620 nm, 1000 blocks). The real infer fit is
taken as truth, and four noise realisations are drawn from NEID's L1
variance.

- **Error propagation is right:** with the template fixed at truth,
  block errors scatter at 0.98 +- 0.01 of formal (exposure level 1.06 +-
  0.07).
- **Template inference adds no hidden error:** infer mode on the same
  noise gives the same block scatter as the fixed template (difference
  -0.008, paired 95% CI -0.010 to -0.005). Over a day, template noise goes into the segment
  offsets.
- **The excess is in the real data:** real/synthetic block scatter =
  1.14. The L1 variance is ~3% low per pixel (8% in the top S/N decile;
  slightly more in the continuum than in line cores), which accounts for
  ~20% of the excess variance. The rest is real per-segment velocity
  scatter, ~0.5 sigma per block.
- Exploratory: that scatter grows to the red (real/synthetic 1.05 at
  454-499 nm, 1.12 at 524 nm, 1.31 at 620 nm). Candidate: telluric
  absorption below the 0.99 mask, changing with airmass through the day.
  Untested.
- Consequence: no change to the template module or the velocity
  combination. NEID formal errors should carry a ~1.03 pixel-noise scale,
  and the red-order excess is the next NEID-side test.
## 2026-12-03: NEID red-growing block excess: not tellurics; tracks S/N (branch neidtell)

Pre-registered on five solar days never explored (2021-05-02, 05-29,
2024-04-22, 05-17, 06-03; no new fits, existing per-block velocities).
The test: is the per-segment excess X (mean z^2 - 1) driven by weak
tellurics below the solar runs' 0.99 mask?

- The primary statistic passes (rho(X, weak-telluric depth) = +0.63, p =
  1e-4), but the pre-registered confound check fails: telluric depth and
  wavelength correlate at 0.84, and the partial given wavelength is +0.12
  (p = 0.11). The excess also does not vanish without tellurics: 74
  telluric-free segments have X = 0.18 [0.13, 0.24], above the 0.10
  allowed. **Verdict: a red-growing excess, not tellurics.**
- The excess rises from ~495 nm in telluric-free orders, is largest in
  m99 (620 nm, X up to 1.2) where unmasked tellurics are negligible, and
  peaks mid-order. Within the most telluric segments it does grow with
  airmass (+0.86 +- 0.34 per unit airmass; control tercile null), so
  tellurics may add a part.
- Exploratory: X tracks segment S/N (rho +0.70; partial given wavelength
  +0.38; mean X 0.08 / 0.17 / 0.53 by S/N tercile). A fractional pixel
  noise of ~7e-4 x flux (flat-field-like) fits the injection test's pixel
  excess (1.02 at S/N 300, 1.08 at 600). It would have to act coherently,
  e.g. a static pattern the spectrum drifts across, to give X ~ 0.5. A
  pre-registered within-order test on fresh days is the next step.
- Consequence: the PR #10 telluric-model follow-up is not warranted by this
  result (it was conditional on attribution to tellurics). A fractional or
  pattern noise term is the candidate error-model addition, pending the
  next test.
## 2026-12-03: NEID residual frame test: no detector or stellar pattern; the excess is noise-like and chromatic, plus day-to-day segment offsets at 475-525 nm (branch neidframe)

Pre-registered (studies/neidframe/README.md; amendments before unblinding:
a sign fix, 2025-12-18 dropped for a non-master wavelength solution, and a
discriminator validation). New specfast infer fits on 15 solar days of
2025 (one DRP v1.5.3 wavelength master, 112 frames, 10 orders 435-620 nm,
63 segments). The question: do the pixel residuals cohere between days in
detector coordinates (a flat-field/PRNU map for the PR #10 detector hook),
in the stellar frame (template under-fit), or in neither?

- **Neither.** Between days, at the same stellar and detector position,
  pixel residuals do not reproduce: C_same = -6e-8 (fractional^2), as
  expected from the template's own degrees of freedom. A static detector
  pattern with rms > ~3e-4 would have shown. Injection checks call a 1e-3
  detector pattern DETECTOR and noise NEITHER. A line-scale stellar pattern
  is only MIXED under the pre-registered margin (it correlates ~0.7 at
  1-2 px shifts), which is why a validated margin is reported too.
- **Not S/N:** at fixed wavelength, within orders, the excess does not
  follow S/N (rho +0.14, p 0.15). The fractional pixel term rises with
  wavelength (eps 3e-4 at 435 nm to 8e-4 at 620 nm). No time correlation
  within a day. The neidtell S/N lead was wavelength in disguise.
- **So for specfast core:** no detector map to populate yet, and no
  template-module change. The error model needs a per-order
  (wavelength-dependent) noise inflation. The noise-like excess is +0.02
  sigma^2 at 435-475 nm, growing to 0.37 at 600-620 nm (within-day).
- Exploratory: over a year most of the block excess is day-to-day,
  segment-specific offsets in 475-525 nm orders (up to 4.9 sigma^2;
  +-5-10 m/s per segment, +-25-33 m/s in m129 on two days; order means
  stable). These are the same orders that stepped between seasons in the
  tau Cet study. Candidate: local day-to-day distortions of NEID's
  wavelength solution there. Next NEID-side test.
## 2026-12-03: NEID's day-to-day wavelength changes cause the 475-525 nm segment offsets; a static era map removes them (branch neidwave)

Pre-registered (studies/neidwave/README.md), with arm S added by an
addendum declared before it was run. Same 15 days of 2025 and the same
fits as neidframe.

- **Test M:** NEID's delivered SCI wavelengths change locally from day to
  day in 475-525 nm (m129-m117): sd 5.3 m/s per 1024-px segment beyond each
  day's uniform drift, against 1.4 m/s elsewhere. The segment-day velocity
  offsets follow them: r = +0.89 [0.75, 0.93], slope 0.81 [0.74, 0.84]
  (formal call "partial": the slope CI excludes 1). The worst days are
  those with unusual header zero-point drift (07-15, 08-24, 10-21).
- **Arm S:** refitting with one static wavelength map for the era (the
  median of NEID's daily maps) times NEID's uniform per-frame scale cuts
  the green segment-day offset sd from 4.77 to 1.81 m/s (variance ratio
  0.14 [0.09, 0.33]). Day-to-day excess in m129 falls from 4.9 to 0.1
  sigma^2. Within-day excess is unchanged.
- **For specfast:** NEID's per-day L1 wavelengths should not be taken as
  fixed. A static per-era map plus a uniform (or low-order) per-frame drift
  is better on this data. Most of the cross-year "excess" was NEID's
  calibration, not noise or the star. Earlier NEID results that took L1
  wavelengths fixed (solar and tau Cet runs, the line atlas) carry this
  term. The tau Cet 487-524 nm era step is a likely instance.
- The arm that would test a reference-fibre (etalon) solution is blocked.
  The public archive no longer serves solar L2 files (every request
  answered "not available"; solar frames missing from fresh queries).
  The remainder in m120/m117 (0.3-0.5 sigma^2) is the open part.
- **Archive outage (2026-12-03):** solar L2 files from the public NEID
  archive are not downloadable and solar frames are missing from metadata
  queries (checked for 2024-05 to 2026-11 dates), while night-time data
  are still listed. To be re-queried in a few days. The local solar caches
  (SCI fibre only) and the 2021/2024 solar L2 files on disk are
  unaffected.
## 2026-12-03: NEID tau Ceti: within-night gap is common-mode; the 487-524 nm step is the master change; static maps cut the night-to-night excess (branch neidtau2)

Pre-registered (studies/neidtau2/README.md; one amendment before Part C).
124 tau Ceti frames (25 nights, 2023B-2025B), three NEID master wavelength
files (DRIFTREF), not one as the 11-25 entry said.

- **Within-night gap (0.51 vs 0.32 m/s) is common to all orders:** in a
  split-half test the incoherent part is at the formal error (rho 0.91-0.97)
  and a 0.40 m/s signal is shared by all orders, in both the original and
  the static-map fit. specfast is photon-limited within a night. The 0.40
  m/s is stellar (p-modes and granulation at 60-110 s) or
  instrument-common; not separated here.
- **The 2023B/2024B step at 487-524 nm follows the master change:** the
  per-segment step tracks the local difference between NEID's 20201216 and
  20240902 masters (r 0.91, slope 0.76 [0.68, 0.85]; formal call partial).
  NEID's local wavelength differences pass into velocities at ~0.8 both
  here and on the Sun.
- **Static per-master maps improve tau Ceti:** night-to-night excess 0.561
  -> 0.466 m/s (paired -0.096 [-0.172, -0.006]; 122 common frames).
  Segment night-to-night X at 462-525 nm drops 5-30x (m123 3.1 -> 0.10,
  m126 2.6 -> 0.08). This is the first exposure-level gain from the
  static-map treatment. tau Ceti's stellar night-to-night upper limit
  tightens from <= 0.56-0.60 to <= 0.47 m/s.
- **The simultaneous etalon cannot settle "any real local distortion
  left?":** on 60-110 s exposures it measures a segment to ~12-15 m/s per
  night, in 2024B it is nearly dark redward of ~520 nm, and its lines are
  sparse in m129 and m117. The checks: C1 Q 1.55 [1.08, 2.11]
  (intermediate), no correlation with NEID's local changes, and it does not
  remove the remainder (variance ratio 49). The remaining m120/m117 excess
  needs bright calibration frames.

## 2026-12-05: The joint model's 2016 penalty: a star-differential era step, not the LSF maps' extraction (testbed branch x2bstar)

**What the 2016-17 penalty is.** Mean tau Cet minus sigma Dra velocity per
era, relative to 2018-19 (m/s):

| run | 16a | 16c | 2017 | 19b |
|---|---|---|---|---|
| v5 | +9.0 +- 1.4 | +0.3 +- 0.9 | +0.5 +- 0.5 | -1.4 +- 0.6 |
| specfast v5-equivalent | +9.0 +- 1.3 | -0.9 +- 0.9 | +0.5 +- 0.5 | -1.0 +- 0.6 |
| specfast joint | **+17.1 +- 1.2** | **-3.3 +- 0.9** | +0.4 +- 0.5 | -2.3 +- 0.6 |

The scoring fits era zero-points shared by both stars. sigma Dra dominates
16a (143 exposures against tau Cet's 8), so any star-dependent step lands
on tau Cet. v5 already carried a 9 m/s one, hidden by its inflated errors.
The joint doubles it, and that is most of the joint's paired 2016 penalty
(ML excess +4.08). Correction to the 12-03 entry: 2016-17 does have its own
B-star maps. Only e2016b falls back to the all-era map, and tau Cet has no
exposures there.

**Hypothesis tested (pre-registered): the per-era B-star maps were fitted
on the legacy extraction, while the engine runs on x2-0.4.** Pilot: the
same B-star fitter on 40 x2-0.4 frames, 20 nights each from e2016a and
e2018d, paired trace by trace with the legacy fits (1,859 traces). Rule:
the extraction matters if a CI excludes 0 and |dh3| > 0.002 or |ds0/s0| > 1%.

| era | ds0/s0 | dh3 |
|---|---|---|
| 16a | +0.0007 [+0.0005, +0.0010] | +0.0001 [+0.0000, +0.0001] |
| 18d | +0.0005 [+0.0004, +0.0007] | +0.0000 [-0.0000, +0.0001] |

**Rejected:** every difference is 10-20x below threshold, although the two
extractions do differ (a 2.3% flux-scale difference and 1.1% pixel scatter
on a B-star trace). No rebuild is needed.

**The early LSF really was different.** On the x2-0.4 extraction too, the
16a B-star LSF is symmetric (h3 -0.0003 against +0.0060 in 2018-19), ~2%
narrower and more peaked (h4 -0.026 against -0.020). The era-0 map is right.
So the doubled step comes from how the joint handles a real LSF change.
Next suspects: the era-blind learned components (the template and the
learned iodine correction are learned mostly in the h3 ~ 0.006 eras),
tested by a joint with a frozen Gaussian LSF and by one with per-era
learned corrections, scored on the era-step table.

**Correction (same day): the joint row is not yet star-differential.**
The scoring chain builds the era zero-points from sigma Dra's test-bed
v5 fits in every run; sigma Dra has not been through the engine. So the
joint's "tau Cet minus sigma Dra" compares engine tau Cet with v5 sigma
Dra. Its extra +8 m/s in 16a (and -3.3 in 16c) may be a common-mode era
shift of the joint model, which would cancel once both stars share it.
Only v5's +9 m/s (both stars from v5) is established as star-differential.
The double-counting reading above is untested. The control is sigma Dra
through the same joint configuration, then rescoring with both stars from
the engine.

## 2026-12-05: Both stars through the joint model: the 2016 penalty was a scoring artefact; new star-differential steps in 2017 and late 2019 (testbed branch x2bstar)

The control above was run: sigma Dra through the same joint configuration
and engine code (cold start, 8 sweeps), then 4 more warm sweeps until
per-sweep motion fell to 0.09 m/s median. Era steps, tau Cet minus sigma
Dra, relative to 2018-19 (m/s):

| run | 16a | 16c | 2017 | 2018-19 | 19b |
|---|---|---|---|---|---|
| v5, both stars | +9.0 +- 1.4 | +0.3 +- 0.9 | +0.5 +- 0.5 | 0 +- 0.5 | -1.4 +- 0.6 |
| joint, v5 sigma Dra (mixed) | +17.1 +- 1.2 | -3.3 +- 0.9 | +0.4 +- 0.5 | 0 +- 0.4 | -2.3 +- 0.6 |
| joint, both stars, 8 sweeps | +3.5 +- 1.3 | -0.5 +- 0.6 | +6.5 +- 0.5 | 0 +- 0.8 | +5.3 +- 1.1 |
| joint, both stars, 12 sweeps | +3.6 +- 1.3 | -0.2 +- 0.7 | +6.8 +- 0.5 | 0 +- 0.8 | +5.5 +- 1.1 |

- **The +17 m/s 16a step was a mixed-pipeline artefact.** With both stars
  from the engine it is +3.6, below v5's +9. tau Cet's 2016 nightly wrms
  penalty against v5 is gone (-0.63 [-1.40, +0.27]).
- **The joint model has its own star-differential era structure, 5-7 m/s
  in 2017 and 19b,** which v5 does not have. Under the pre-registered rule
  it is converged (the steps moved 0.3 and 0.2 m/s over 4 more sweeps),
  so it is engine structure, not unconverged noise. It matches tau Cet's
  remaining 2017 penalty against v5 (nightly wrms +0.85 [+0.21, +1.26]).
- **sigma Dra itself is worse in the joint model than in v5,** on the
  same 370 exposures: nightly rms 9.95 against 9.05 (~4 m/s in
  quadrature).
- Overall, tau Cet against v5: ML nightly excess 2.16 vs 1.65 (+0.51
  [+0.12, +0.90]); nightly wrms 2.38 vs 2.34 (n.s.).

The exposure losses in 16c and 19b for both stars come from the
instrument configuration's excluded windows (a 2017 vacuum outage and a
2019 window), not from engine error gates.

Leading suspects are again the era-blind learned components (template,
learned iodine correction). Next: test whether the excluded windows
belong, then a both-star run with era-grouped iodine corrections and
templates, scored with both stars from the engine.

## 2026-12-06: Both stars, follow-up: a BERV-locked template/iodine trade-off for sigma Dra; taking the iodine correction from tau Ceti reduces it to v5's level and matches v5 (testbed branch x2bstar)

Each test below was pre-registered (rule written before the run) and is
reported by its rule. Metric: sigma Dra exposure velocities against barycentric
velocity (BERV), Pearson r and the swing (max minus min of 2 km/s bin
medians over [-6, +6) km/s, n >= 10 per bin).

**Cause of the 2017 / 19b steps.** The joint model's sigma Dra velocities
carry a BERV-locked error that v5's do not: engine minus v5 correlates
with BERV on every telescope (r +0.5 to +0.67), non-monotonic, about -15
m/s at BERV [-2, 0) and +11 to +14 at [+2, +4). sigma Dra's BERV spread
is narrow (std 2.6 km/s, range 9.4; separability 0.39 at 3.75 km/s,
separable only below ~3.1 km/s; tau Ceti 0.84, range 55 km/s), so a
learned template and a learned observed-frame iodine correction can trade
off along one BERV-locked direction. Its seasonal sampling turns that into
era steps.

| sigma Dra run | r | swing | sigma Dra nightly rms, 370 common exposures (v5 9.05) |
|---|---|---|---|
| v5 | -0.19 | 6.0 | 9.05 |
| joint (learned template + learned correction) | +0.41 | 13.4 | 9.95 (d +0.90 [-0.30, +2.13]) |
| (i) template pinned to the reference template | -0.89 | 87.1 | 33.62 (unconverged) |
| (ii) learned correction off | +0.49 | 24.1 | 12.14 (d +3.09 [+1.57, +4.68]) |
| **transfer: correction learned on tau Ceti, frozen; template regularised** | **+0.19** | **4.6** | **8.59 (d -0.47 [-1.38, +0.49])** |

(d = run minus v5, night-block bootstrap 95%.)

- (i) ambiguous, (ii) no effect by their rules. Pinning the template moves
  the error into the correction (opposite sign, 6x larger). Turning the
  correction off leaves the template to absorb the atlas's errors (same
  shape, 1.8x larger). Neither side alone can be fixed from sigma Dra's
  own data.
- **Transfer (pre-registered with a control):** the observed-frame
  correction is learned from tau Ceti (wide BERV), applied to sigma Dra
  with `iodine.learn: false, correction_file:`, and sigma Dra's template
  is regularised with `star.prior_sigma` 0.0185 (tau Ceti's own per-order
  template-minus-prior rms, median). Control C (tau Ceti with its own
  frozen correction) reproduces the learned joint: nightly wrms change
  -0.01 [-0.03, -0.00] against a +0.3 bound; no degeneracy rows.
  **Outcome by the locked rule: BERV confirms (|r| <= 0.20, swing <=
  6.7) and the v5 bar is matched (upper bound < +0.5), so the transfer is
  the remedy for narrow-BERV stars.** Both decisions sit within 0.01 of
  their thresholds (r 0.19, upper bound +0.49), so the rule does not
  discriminate strongly. The point estimates favour the transfer (rms
  8.59 vs 9.05, swing 4.6 vs 6.0), but the interval includes zero: it
  matches v5, it does not beat it.
- The first transfer run was **invalid (engine bug, fixed in PR #32):** a
  warm start overwrote `iodine.correction_file` with the warm state's
  learned correction, so it silently reran the sigma Dra correction and
  reproduced the joint. A validity check (the saved correction must
  equal the source file's) now guards the rerun, and the PR adds a
  regression test.
- Era steps, tau Ceti minus sigma Dra, both from the engine, relative to
  2018-19 (m/s): 16a +4.3 +- 1.3, 16c -1.1 +- 1.0, 2017 +3.2 +- 0.4, 19b
  +1.8 +- 0.7 (joint: +3.6, -0.2, +6.8, +5.5; v5: +9.0, +0.3, +0.5,
  -1.4). The transfer halves the 2017 step and cuts 19b by 2/3, but steps
  remain.
- chi2 rises 0.43% against sigma Dra's own correction. Its pixels prefer
  its own correction, which is the one that aliases into velocity.

Policy (specfast): a star whose separability check warns takes its
observed-frame iodine correction from a wide-BERV star
(`iodine.correction_file` with `learned_correction: true`, `learn:
false`) and keeps its template near its prior (a small
`star.prior_sigma`, as here, or `mode: fixed`). With every target fixed,
`learned_correction` must be set explicitly, otherwise the file is
ignored (the engine now warns).

### Remaining steps: residual BERV-locked error, and a template-freedom dose test

An era-grouped iodine correction was drafted for the remaining steps and
withdrawn before running. tau Ceti cannot support a correction in the
18-19 reference era (24 exposures, BERV range 2 km/s), where a group
correction could absorb a velocity offset. Exploratory checks (not
pre-registered) then showed:
- The remaining offsets are sigma Dra's, in the 18-19 era. tau Ceti's
  engine-minus-v5 is flat across 2017 and 18-19.
- They are predicted out of sample by sigma Dra's residual BERV curve and
  each era's mean BERV (18-19: +3.0 km/s; 2017: +1.0). The predictions
  come from the other eras' curve. Observed / predicted, relative to
  18-19: 2017 -4.6 / -4.0, 19b -6.5 / -4.9, 16a -1.2 / -1.4 m/s.
- The 2017 step appears on telescopes without the 2018-12-17
  per-telescope break.

This suggests the steps are the same template/iodine trade-off, aliased into eras
through seasonal BERV, not an era-dependent instrument term.

**Dose test (pre-registered):** with tau Ceti's correction frozen,
sigma Dra's template freedom was reduced in three mandatory doses. The
primary was the differential steps 2017 and 19b, with a paired
night-block bootstrap on common exposures (fixed seed):

| sigma Dra template | 2017 step | 19b step | BERV r / swing | sigma Dra nightly rms (v5 9.05), run - v5 [95%] |
|---|---|---|---|---|
| prior_sigma 0.0185 | +3.15 | +1.85 | +0.19 / 4.6 | 8.59, -0.47 [-1.38, +0.49] |
| prior_sigma 0.005 | +2.94 | +1.71 | +0.19 / 5.0 | 8.34, -0.71 [-1.59, +0.22] |
| fixed (reference template) | +0.99 | -1.95 | -0.11 / 3.3 | 7.77, -1.28 [-2.19, -0.46] |

Fixed minus 0.0185, change in |step|: 2017 -2.16 [-3.29, -0.69]; 19b
+0.11 [-2.47, +3.90].
- **Outcome by the locked rule: inconclusive.** Confirmation needed both
  steps to shrink monotonically with upper bounds < 0. 2017 does. 19b
  does not. Refutation needed both intervals to include 0, and 2017's
  does not.
- **Power:** 19b has only 17-19 sigma Dra exposures (interval about +-3
  m/s), so it could not resolve a change of 2017's size. Requiring both
  steps was a weakness of the rule. It is recorded, and the outcome is not
  changed.
- The 2017 response is a threshold, not gradual: 0.0185 -> 0.005 changes
  little, and the fixed template removes most of the step (+0.99; v5
  +0.5). Its per-telescope steps become uniform.
- **The best velocities come from the worst pixel fit:** chi2 is +89%
  with the fixed template. Pixel chi2 cannot be the model-selection
  criterion here.
- 16a rises under the fixed template (+6.86), toward v5's +9.0. This is
  ambiguous: it may be reference-template mismatch, or a real 16a effect
  the learned template was absorbing.

All three doses pass both adoption guards (BERV confirms; matches v5,
upper bound < +0.5). With three looks, "beats v5" is not a pre-registered
claim. The fixed dose's difference from v5 is reported as the estimate
and interval above. **Provisional, post-hoc default for sigma Dra: the
fixed template.** Selection rule stated after seeing the results: the
least template freedom that passes both guards. It is awaiting
confirmation. The mechanism question (absorption) is parked. The
operational one is answered: a transferred correction plus a constrained
template passes both guards.

## 2026-12-04: NEID tau Ceti through specfast-doppler with the static era map (PR #19; branch neidera)

NEID's first run through the doppler engine (it reads `.proc.fits`; new
converter `specfast.converters.neid_proc`). This validates
`wavelength.base: era_map` against the neidtau2 prototype (PR #17).
Pre-registered in `studies/neidera/README.md`, with two amendments made
before any velocity statistic: the flux is divided by the DRP blaze, and
the 2-night 20260130 era is excluded from the primary statistic. Data:
the 122 tau Ceti frames of neidtau2 B2 on 18 orders, infer mode. Run A
takes every frame as its own era, so it uses the delivered L1 wavelengths
exactly. Run B uses the era map with era key DRIFTREF and a uniform drift.

- **V1: the engine builds the maps right.** In every era the map equals a
  direct per-pixel median of the run's frames to 0.000 m/s, and the
  per-frame drifts match the prototype's exactly. The registered
  comparison with the prototype's maps fails in 2 of 3 eras (3.2 and 12.8
  m/s rms). The cause is the prototype's frame set: it built its maps from
  132 frames, including 10 that were later cut.
- **Where the era map can act:** within a night, NEID's delivered maps are
  identical apart from a uniform drift. In the 20201216 era every night
  equals the era map to 0.2-0.6 m/s per segment, so the option changes
  nothing there. In the 20240902 era each night has its own local solution
  (median |segment| 0.3-2.1 m/s, tails at the masked order ends).
  20260130 has 2 nights. Core added `era_map.min_nights`.
- **V2 (registered, segment velocities): no measurable change.**
  Night-to-night excess 1.017 -> 1.030 m/s, B - A +0.013 [-0.092, +0.104]
  over 23 nights. The prototype found -0.109 [-0.184, -0.015].
  Per-order segment X reproduces the prototype's green drop (m123 7.40 ->
  0.19, m126 2.91 -> 0.08; m120 5.47 -> 2.89 keeps the largest
  remainder).
- **Post hoc:** the engine's segment velocities, projected out of
  whole-order fits, add ~0.8 m/s of night-to-night scatter that its block
  velocities do not have. On block velocities the excess is 0.583 -> 0.548,
  -0.035 [-0.131, +0.049]. That baseline matches the prototype's L1
  baseline (0.575), but the gain is a third of the prototype's (0.466).
  Candidate cause: one quadratic continuum per 9216-px order where the
  prototype fitted a continuum per 1024-px segment. Not tested; to core.
- **Engine notes (to core):**
  - Infer mode could not start cold (fixed, cdd7963).
  - Wholly masked segments are returned with vseg = block v and zero
    covariance; they should be NaN.
  - Two 6-process runs in parallel on NEID OOM a 30 GB machine (~2.4 GB per
    worker).

Design consequence: the era map works as built, but on NEID tau Ceti its
benefit at exposure level is not yet established through the engine.
Before any claim, the vseg scatter and the whole-order continuum need
resolving. Code: `studies/neidera/` (README, v1.py, v1_frames.py,
score_v2.py, posthoc_v2.py and their outputs).

## 2026-12-04: NEID tau Ceti round 2: sub-order blocks remove the projection scatter; the era map still shows no measurable change (PR #20; branch neidera2)

Pre-registered in `studies/neidera2/README.md`. Same 122 frames, 18 orders
and settings as round 1. A2/B2 use `model.blocks: {split: 9}`, warm-started
from round 1. Ac/Bc use `outputs: {segments: 9, segment_continuum: 2}`.
Night-to-night excess, 23 nights, paired bootstrap over nights.

- Primary: era map (B2) vs delivered L1 (A2), sub-block velocities:
  0.527 -> 0.501 m/s, -0.026 [-0.133, +0.067]. **No measurable change at
  exposure level**, as in round 1.
- Remedy check: A2 0.527 m/s <= 0.70. **Splitting each order into 9
  sub-blocks removes the ~0.4 m/s that whole-order segment projection
  added.** Round 1 gave 1.017 at segment level and 0.583 at order level.
  - Within-night rms falls from 0.587 to 0.466 m/s.
  - The green orders' night-to-night X falls from 0.65-8.5 to below 0.15,
    except m120 (1.5).
  - A weak diagnostic run beforehand (lag-1 segment correlation 0.03)
    predicted no help; it was wrong.
- Secondary (projection continuum, Ac/Bc): **uninterpretable.** m117's
  projected segment velocities with `segment_continuum: 2` reach 1.8e6 m/s
  with sigma ~3 m/s, while its block velocity is sane. Reported to core.
  - Post hoc, without m117: Ac 0.996 -> Bc 1.027. The projection
    continuum alone leaves segment-level scatter at round 1's ~1.0 m/s.
- Peak memory was not measured: the logger missed the worker processes.

Design consequence: for NEID, use sub-order blocks rather than projected
segments for anything finer than an order. Code: `studies/neidera2/`
(README, ndiag.py, score_r2.py, posthoc_r2.py and their outputs).

## 2026-12-04: NEID wavelength calibration through specfast-doppler: where it stands (tau Ceti, rounds 1-2)

A summary of the two entries above. No new statistics.
- **Era map** (`wavelength.base: era_map`, DRIFTREF eras, uniform drift)
  works as built. On the 23 nights of the 20201216 + 20240902 eras it
  shows no measurable change in night-to-night excess against the
  delivered L1 wavelengths, either at segment level (round 1, +0.013
  [-0.092, +0.104] m/s) or at sub-block level (round 2, -0.026 [-0.133,
  +0.067]). The prototype's -0.109 m/s improvement is not reproduced
  through the engine.
- **Sub-order blocks** (`model.blocks: {split: 9}`) are the right
  resolution for NEID.
  - Night-to-night excess: 0.53 m/s, against 1.02 for projected segments
    and 0.58 for whole orders.
  - Within-night rms: 0.466 m/s against 0.315 formal.
- **Remaining structure:** order m120 still dominates the per-order
  night-to-night excess (X 1.5 sigma^2 with the era map). Its remainder
  stays NEID-side, with no tuning on it.
- **Projected segment continuum** (`outputs.segment_continuum`) is
  unscored until core fixes its conditioning on masked or partial
  segments. Any further arm is a new pre-registration.

## 2026-12-04: NEID tau Ceti round 3: the fixed segment projection still adds ~0.4 m/s; sub-order blocks remain the remedy (segcont ac13b1a; branch neidera2, studies/neidera3)

Pre-registered. Round 2's arm (ii) and round 1's default projection were
re-run on the core conditioning fix:
- **The m117 defect is gone:** the largest |vseg - v|/sd falls from
  4.4e5 to 27. No segments are flagged degenerate; 19.8% are flagged
  "too few pixels" (blaze-masked edges).
- **Era map:** segment-continuum projection +0.009 [-0.101, +0.102] m/s;
  default projection +0.011 [-0.095, +0.103]. Both show no measurable
  change.
- **Projection scatter** (23 nights, delivered-L1 run): segment
  continuum 0.958 m/s, default 1.020. Neither reaches 0.70, and the
  default reproduces round 1's 1.017.
  - The extra ~0.4 m/s over order level (0.583) was not caused by the
    conditioning flaw, and per-segment continuum terms in the projection
    do not remove it.
  - Sub-order blocks do: 0.527 (round 2).
- **Memory:** whole-order 6-worker NEID runs peak at 20-22 GB summed
  tree RSS (an overcount: shared pages are counted per worker).

Design consequence: for NEID, segment velocities should come from
sub-order blocks, not from projecting whole-order fits.
`studies/neidera3/`.

## 2026-12-04: NEID era map on tau Ceti: question closed (rounds 1-3)

Answered for tau Ceti: **the era map gives no measurable night-to-night
gain**. Three pre-registered rounds, 23 nights each:
- whole-order segment projection: +0.013 [-0.092, +0.104] m/s;
- sub-order blocks: -0.026 [-0.133, +0.067];
- fixed projection: +0.009 [-0.101, +0.102] and +0.011 [-0.095, +0.103].

Secondary, without verdicts:
- The era map removes the green-order night-to-night jumps (X from
  0.6-7.4 to 0.07-0.19 sigma^2), except m120.
- The stack (era map + split 9) gives a within-night rms of 0.466 m/s
  against 0.315 formal.

No further arms on this question. NEID setting: `model.blocks: {split: 9}`
for anything finer than an order; `segment_continuum` does not remove the
projection scatter on NEID. Open: whether the null holds for other NEID
standards, and order m120.

## 2026-12-05: NEID Sun and tau Ceti: p-modes, the daily solar trend is partly differential extinction, colour tracks tau Ceti's night-to-night RV (branch neidsun)

Pre-registered in `studies/neidsun/README.md`, with two amendments:
- Amendment 1, a day/night quality cut, added after Part P showed that
  weather days dominate the bulk DRP data.
- Amendment 2, a coding sign error in the differential-extinction model
  (left-handed frame), found after Part T's first run and fixed on
  physical grounds.

Data: DRP header RVs of 1,348 solar days and 158 tau Ceti nights; specfast
fits already made. No new spectral fits.

- **p-modes:**
  - As registered, the solar control failed for lack of a quality cut,
    so tau Ceti has no verdict.
  - Post hoc, on 623 clean days, the Sun shows the 5-min pattern clearly
    (ACF -0.63 at 166 s, +0.45 at 332 s).
  - tau Ceti leans the same way: DRP P = 0.037, specfast P = 0.013.
    Implied p-mode rms ~0.1 m/s, not the whole 0.4 m/s within-night
    signal.
- **Daily solar trend:** differential extinction is in the DRP RVs at the
  modelled amplitude: beta +1.07 [+0.88, +1.26], ~1 in every year. It
  sets the mean daily slope (~ -0.08 m/s/h).
  - But each day's slope scatters by 0.18 m/s/h beyond it, which the
    model doesn't explain (q 0.92). That scatter has no seasonal or
    exposure-count dependence, and its origin is open.
  - A per-day line removes both components. It is not a safe
    detrending: it was used only to isolate within-day noise in
    neidfloor.
- **Colour:**
  - **Sun:** within-day changes in the chromatic slope run opposite to
    differential extinction and are 2-3x its size: beta_k -1.22 [-2.00,
    -0.26], "chromatic, not as modelled". Something chromatic changes
    over the solar day.
  - **tau Ceti:** nightly chromatic slope against nightly RV, r -0.52
    [-0.79, -0.16]. A chromatic term is part of the night-to-night
    scatter.
  - Post hoc, removing it would lower the excess from 0.53 to 0.43 m/s
    (upper bound). The BERV test of a telluric origin is inconclusive.

Design consequences:
- A solar pipeline needs a differential-extinction correction; NEID's
  DRP headers don't apply one.
- A chromatic-slope nuisance term per exposure is worth a pre-registered
  test on held-out NEID data before any adoption.

## 2026-12-05: chromatic1 (NEID arm): the per-exposure chromatic slope as locked cannot change the RV; do not adopt (held-out sigma Dra)

Pre-registered by core (PREREG sha256 5aae12f3...), with the NEID
session's implementation in `studies/chromatic1/`.
- **Step 0:** neidsun C2's r = -0.52 against the exact pipeline on noise:
  z = -2.11. That only just clears the stop rule, so C2 is a ~2-sigma
  effect, and its bootstrap CI was overconfident.
- **Held-out star:** HD 185144 (sigma Dra), chosen RV-blind by the
  locked rule: 150 frames, 34 nights, 2025.
- **Primary:** rms of nightly means 0.722 m/s with and without k,
  difference +0.000. **Do not adopt.**
- **The null is structural.** With lambda_ref at each exposure's
  inverse-variance centroid, the slope regressor is orthogonal to the
  exposure velocity, so k cannot move v (< 0.001 m/s here).
  - neidsun C2's post hoc gain came from a different model: velocity
    evaluated at a fitted pivot wavelength.
  - Testing that needs the pivot calibrated independently of the scored
    star.
  - This was a core design error at lock time (core's own wording),
    which the NEID review also missed.
- Reported: r(nightly k, nightly RV) = +0.23 on sigma Dra, the same sign
  as tau Ceti (+0.55 with the ln lambda abscissa).
- Memory: whole-order NEID at 6 workers was killed at 24 GB with 150
  frames; 3 workers peaked at 13.7 GB.

## 2026-12-05: chromatic2 (NEID arm): a fixed-pivot chromatic correction does not reduce nightly scatter on held-out HD 127334; do not adopt

Pre-registered by core (PREREG sha256 0c02feba...). The NEID
implementation is in `studies/chromatic2/`.
- **The correction:** v' = v - beta k_e, where k_e is chromatic1's
  per-exposure slope.
  - beta = +0.112 [+0.061, +0.198] in ln lambda, so the pivot is about
    11% bluer than each exposure's centroid.
  - beta was fixed on the burned tau Ceti data before any held-out data
    was downloaded.
- **Held-out star:** HD 127334 (RV-blind, by the locked rule). 150
  frames on 48 scored nights across the 20201216 and 20240902 eras,
  2024-2025.
- **Checks:**
  - The achromatic injection is recovered exactly.
  - The chromatic-injection bias equals -beta, as designed.
  - The noise added, sd(beta k) = 0.354 m/s, exceeds the formal v error
    (0.287).
- **Primary:** rms of nightly means goes from 1.068 to 1.055 m/s, a
  change of **-0.013 [-0.064, +0.037]**. **Do not adopt.**
  - Per era (no verdict): -0.044 [-0.110, +0.021] and +0.013 [-0.061,
    +0.094].
- **Secondary:** sigma Dra (contaminated, no verdict) gives +0.010
  [-0.148, +0.173].
- **What this means:**
  - The colour-RV link is real in sign on all three stars:
    r(nightly k, nightly v) is +0.16, +0.22 and +0.55.
  - At NEID's per-exposure k precision, it cannot be removed without
    adding more noise than it takes out.
  - neidsun C2's post hoc gain does not transfer to a held-out star.
- Engine: 2 workers, run beside another 4-worker job; peak RSS 9.8 GB.

## 2026-12-09: Correction to the 2026-11-27 all-stars entry: HD 16160 (GJ 105) is usable; its excess is a long-period companion

The 2026-11-27 entry listed HD 16160 (GJ 105) as unusable, "80-110 m/s,
cause unknown". That is wrong. GJ 105 has a published MINERVA RV result,
and the excess is the star's long-period orbital motion, which the
all-stars scoring did not model (it fitted long periods only for known
planets).

Check (testbed branch allstars, form B on x2-0.4, per-frame median over
orders and telescopes, no telescope offsets or chain corrections, so the
rms here is not comparable with the scored excesses):

| star | N (nights) | rms about constant | quadratic | cubic | single sinusoid |
|---|---|---|---|---|---|
| HD 16160 | 329 (193) | 80.2 | 40.6 | **14.8** (nightly 16.4) | - |
| HD 219834 | 88 (74) | 282.8 | 240.3 | 92.8 | **56.5** |
| HD 97601 | 220 (53) | 90.3 | 74.8 | 74.2 | 74.2 |

- **HD 16160:** yearly medians +440 (2017), +211, +138, +154 (2020),
  +229 (2021), +564 m/s (2025): a smooth curve, minimum near 2019-20.
  After a cubic in time the scatter is in line with other stars at this
  raw stage. Usable; its model needs the companion's orbit, and the
  published MINERVA orbit becomes a validation target.
- **HD 219834:** a binary, as the old entry guessed, but not unusable. A
  single sinusoid with semi-amplitude about 600 m/s takes the rms from
  283 to 57 m/s. The 2.1-year span does not fix the period (periodogram
  peaks near 250 and 720 d). Usable only with a fitted orbit; precision
  well below the quiet stars.
- **HD 97601:** stays unexplained. No trend or periodic term helps
  (best 90 -> 74 m/s); the scatter is within each season. Keeps its flag,
  cause unknown.

What changes: the all-stars excesses for these stars were never usable
as noise numbers, and no other result in that entry depended on them
(they were excluded from the shared-term model). Future multi-star runs
fit a long-period term per star before any exclusion.

Astrometry note: the engine's barycentric correction takes coordinates
and proper motion from the run's target configuration, not the frame
headers. A target block without proper motion defaults to zero; for a
star moving about 2 arcsec/yr that is an annual error of a few m/s
within a decade of the catalogue epoch. Full-sample target configs must
carry Gaia astrometry.
## 2026-12-08: HIRES tau Ceti: the slit-fed LSF needs a richer per-exposure kernel (Gauss-Hermite h2-h8); 20.8 -> 6.0 m/s (PR #35; branch hires)

30 iodine frames of tau Ceti (B5 decker, 2010-2022), green CCD,
14 orders; 8 B-star iodine frames as featureless targets; static
Gauss-Hermite map from the B stars.
- **Two-term illumination (`gh`: width, skew), learned template:**
  rms 20.8 m/s; r(v, skew term) = -0.88, r(v, BERV) = -0.44. The
  velocity leaks into the skew term.
- **No illumination term:** 45.6 m/s, so the per-exposure LSF change is
  real and large.
- **Tellurics** (mask) and the **iodine atlas** (a second, higher-
  resolution FTS scan) change the rms by < 1 m/s: not the limit here.
- **`illumination: hermite`, h2-h8 per exposure** (new), fixed observed
  template (three co-added template frames, deconvolved by the static
  map): **6.0 m/s**, converged (largest last-sweep step 0.005).
  - r(v, BERV) = -0.09. r(v, h_n) <= 0.47 in |r| (the odd terms h3, h5,
    h7 at about 0.46; 30 points).
  - Per-exposure std of h2..h8: 0.055, 0.039, 0.027, 0.022, 0.009,
    0.008, 0.003. h8 is small, so no sign of a bimodal profile.
  - Era means: h2 = -0.072, so the stars' profile is narrower than the
    B-star map.
- **Linear wavelength trend of every coefficient (`illumination_trend`):**
  6.2 m/s; no gain on this data set.
- **Template:** with the 2-term kernel a fixed observed template gives
  12.4 m/s against the learned template's 20.8. With h2-h8, learned
  11.0 vs fixed 7.5 (an earlier empirical-basis version of the same
  kernel).
- **Open:** reduced chi2 ~9.4 with the fixed template (6.1 learned);
  per-order offsets rms 36 m/s. A better template should help.

## 2026-12-09: HIRES tau Ceti round 2: what limits the slit-fed LSF model at ~5 m/s (PR #35; branch hires)

Same 30 B5 iodine frames as above (photon limit 0.9 m/s per frame,
median; 0.7-1.5). Baseline: `hermite` h2-h8 per exposure, fixed
observed template. rms / robust sigma in m/s.
- **Template:** an 18-frame, four-night template (S/N ~800-930 per
  order) gives 5.3 / 4.5 (2022-only template: 6.0 / 6.7). Deconvolving
  it with the engine's own LSF (static map along the order + the fitted
  era-mean Hermite terms + pixel) instead of a single mid-order Gaussian:
  **5.0 / 4.0**, chi2 -2.4%. The template width and the LSF width trade
  against each other (the era-mean h2 moves from -0.069 to -0.087), so
  the instrument width must come from the B-star map.
- **The per-exposure asymmetry is large and real:** holding h3, h5, h7 at
  their era means (`illumination_hold`) gives 58 / 28 and a worse fit.
  A residual coupling remains in every model: v changes by ~3 m/s per
  1-sigma of h3, h5, h7 (alternating sign, one asymmetric mode), about
  5% of the frozen-asymmetry error.
- **No gain:** h2-h12 (h9-h12 come out at zero); a linear wavelength
  trend of the coefficients; `gaussians` (11 displaced Gaussians:
  diverged, the set is nearly degenerate); learning the template
  (`modify`: does not converge with 30 frames, a few frames 20-33 m/s
  off); a stricter telluric mask (0.998: 8% of pixels instead of 3%;
  same chi2 per pixel).
- **Along-order dependence of the coefficients** (`illumination_along_order`):
  chi2 -4.5% but the same rms; worth keeping in mind for the residual.
- **`slit` (optics (x) slit image):** 7.0 with slit_fraction 0.7, 5.8 /
  4.6 with the measured 0.82, chi2 +3% against the additive form. The
  slit image width measured from ThAr through two deckers (B1, B5): 6.15
  km/s full width mid-order for B5, falling ~3% blue to red along each
  order (anamorphic); the optical sigma 1.0-1.3 km/s mid-order, 1.6-2.1
  at the blue ends; f ~0.8-0.88 mid-order, 0.6-0.77 at the ends.
- **Rotator:** all frames in vertical-angle mode (slit along the
  parallactic angle): r(v, airmass) = 0.03 over airmass 1.2-2.9.
- **Detector stitching:** the green CCD's flats show a fixed row pair
  (-1%, +2.5% response) every 1024 rows (654, 1678, 2702, 3726) and at
  2156, in 2010 and 2022. A flat-derived position correction
  (`wavelength.distortion`) changes nothing (5.3 / 4.7, same chi2), and
  the BERV dependence of the segment-velocity jump across each boundary
  is consistent with zero (|slope| <= 0.7 +- 0.45 m/s per km/s). Not a
  limit at 5 m/s.
- **Order 12 (5890-5990 A)** is the worst order (31-46 m/s): the Na D
  segment sits ~1 km/s off; mask the D cores. Order ends show static
  segment-velocity trends of tens to hundreds of m/s.

## 2026-12-09 HIRES tau Ceti, round 3: where the asymmetry coupling lives (branch hires)

Same 30 frames and template as round 2 (best: 5.0 m/s rms, 4.0 robust).

- **Per-order illumination offsets** (`illumination_per_order`, offsets
  from the exposure kernel under a learned per-order mean and width):
  5.2 / 4.1, chi2 -1.2%. The order-to-order variation within a frame is
  small (0.003-0.008 against 0.02-0.05 frame to frame), only partly
  smooth across orders (a quadratic in order explains 26-60%). The
  illumination change is nearly common to all orders.
- **Along the order it is not:** regressing per-segment velocities on
  the frame's odd terms puts the coupling in the first quarter of every
  order (the blue end: +15-44 m/s per sigma, 13 of 14 orders), where the
  static LSF is ~1.8x wider than mid-order and the dispersion ~9%
  coarser. Quadratic along-order coefficients
  (`illumination_along_degree: 2`) remove that coupling and cut chi2 by
  9% (the largest gain since the multi-epoch template), but the frame
  velocities get worse (5.6 / 5.7).
- **Flats show no vignetting there:** quartz flats at three echelle
  settings show no throughput loss at the order starts relative to a
  sinc^2 blaze (+4-9% excess in two settings, ~0 in the third); the
  +-3% residual structure follows the blaze, not the detector. The blue
  end is aberrated (broad LSF), not vignetted, as far as a lamp-filled
  pupil can tell.
- **The odd Hermite terms move the centroid** (h3 = 0.02: ~70 m/s for a
  2 km/s sigma; h5, h7 similar). `illumination_centroid_free` removes
  the first moment of the perturbation: 4.8 / 4.1 (from 5.0 / 4.0; same
  chi2), with along-order 5.3 / 5.0. The correlation of v with the odd
  terms stays (r ~0.5, not via BERV); decorrelating it out of sample
  (leave-one-out) gives 4.4-4.6 m/s. The asymmetry coupling is ~2 m/s
  in quadrature; the rest of the ~4.5 m/s is elsewhere (photon limit
  ~1 m/s).
- **Edge trim** (12 A more off each order end): 4.5 / 4.4, r(v, BERV)
  halves; mixed.
- Worst segments now: orders 11-13 near Na D (segment scatter 50-190
  m/s against 20-30 elsewhere).

## 2026-12-11: nres8 pre-lock engine test (train rows only): NRES engine velocities carry a common slope against BERV; lock on hold (branch nres8)

The pre-lock check in `studies/nres8/README.md`: `prep.py --train-only` (587 train frames,
28 standards, one `infer` target per star, orders m = 78-112, whole-order blocks, pipeline e12
wavelengths without perturbation, fixed Gaussian LSF). The run converged to a fixed point in 7 of
10 sweeps (at sweep 7: median change 0.003 m/s, 95th percentile 0.01 m/s). 571 of 587 frames got an
exposure velocity; the others were gated for too few blocks. Separability warnings went to HD 23472,
HD 15337, sigma Dra and HD 217107, which stay out of the primary metric as pre-registered.

Comparison on the 319 train frames shared with bluew2 sample q (19 stars, 181 star-nights).
Nightly means were fitted with star offsets plus era-cell zero-points:

| | night-to-night rms (m/s) | with one common alpha * BERV term | alpha (m/s per km/s) |
|---|---|---|---|
| engine (E0) | 42.6 | 21.8 | -2.23 |
| W | 15.6 | 15.6 | -0.05 |

- The slope is negative for 15 of 19 stars. Per order it is near 0 in the red (about 6000 A) and
  grows toward the blue: about -1 near 5000 A and -7 to -10 at 4200-4400 A, where line flux is low.
  That is not tellurics.
- The barycentric correction agrees with the header BARYCORR to 4.5 m/s rms and does not track the
  residual.
- Within-night scatter is similar (engine 19, W 15.5 m/s per frame). The excess lies between nights.
- The hour-angle trend in engine minus W (corr 0.35) follows from this, because hour angle tracks
  season, and so BERV, for each star.
- Working reading, not yet tested: fixed detector-frame structure leaks into the inferred
  templates. The likeliest source is the residual of blaze/lamp-flat division under a degree-2
  continuum. It pulls velocities toward the observed frame, more strongly where line content is low.
  `model.berv_pattern` cannot remove a common term, because it subtracts the order mean, and it is
  disabled for multi-target runs.
- Also seen: 254 blocks with |v| > 1e7 m/s flagged converged (195 of them HD 23472). They do not
  reach the exposure velocities. `log.tsv` gives the reason `no_wavelength_start` for every block.
  Both were reported to the core owner.

What changes: the nres8 engine configuration is not final, so the PREREG does not lock. Its V-vs-W
question would be dominated by this bias, not by the error model. The test rows stay untouched.
The diagnosis and any fix are core questions. Only an input-side cause (converter blaze handling)
would be fixed on the NRES side, and then this train-only test is rerun before the lock.

## 2026-12-11 (later): nres8 BERV slope: caused by the inferred-template build, a true fixed point, not the blaze (branch nres8)

These follow-ups to the entry above used train rows only, the 10 bluest orders (idx 50-59, about
4150-4700 A) and the same configuration. Slopes are in m/s per km/s.

Each run was scored in two ways. Exposure level: inverse-variance means of block velocities over
the 181 sample-q star-nights. Block level: per-(target, order) medians removed, BERV demeaned per
target, blocks shared by both runs.

| run | exposure alpha | block alpha (all common) | block alpha (PHOENIX-gate subset) |
|---|---|---|---|
| infer, raw blaze | -5.08 | -6.45 +- 0.40 | -3.36 +- 0.57 |
| infer, blaze SG-smoothed 201 px | -5.07 | -6.20 +- 0.42 | -3.36 +- 0.60 |
| same, warm-started +3 / +6 / +10 sweeps | -5.07 / -5.07 / -5.10 | -6.20 / -6.20 / -6.25 | -3.36 |
| fixed PHOENIX-ACES (literature Teff/logg/[Fe/H]) | -0.35 | -2.64 +- 1.03 | -0.28 +- 0.70 |

- **Not the blaze.** The cached lamp-flat blaze carries a fixed pixel pattern (0.6% rms in the red,
  4.5% in the blue), but dividing by a smoothed blaze leaves alpha unchanged. The converter's
  `blaze_smooth` option stays in but is not used.
- **Not dispersion or barycentric.** The e12 and pipeline dispersions agree within 0.3 per mille;
  explaining the slope would need 5-12 per mille. The barycentric correction matches the header to
  4.5 m/s rms.
- **It comes from the inferred-template build.** On the same blocks, a fixed external template
  removes the slope that infer shows. The fixed-template residual on all blocks (-2.6 +- 1.0) is
  attributed, provisionally, to mismatch noise (reduced chi2 about 70).
- **A true fixed point.** Ten more warm-started sweeps move block velocities (median 0.02 m/s) but
  not alpha. Also seen: the order-offset rms alternates 17.9 / 20.3 on alternate sweeps, a 2-cycle,
  reported to the core owner.
- The bluew2 W pipeline builds its templates from the same frames and wavelengths and shows no
  slope (alpha -0.05). The effect is specific to how the engine's template is built, not unavoidable
  for data-built templates.

What changes: the core owner will build a learned observed-frame flux term, shared across exposures
and targets. NRES tests it on this train set before nres8 locks. Until then the engine's NRES
velocities are not used for science, and the TOI fits keep the W velocities.

## 2026-12-12: nres8 observed-frame term: learns real structure but does not remove the BERV slope (branch nres8)

The core owner's learned observed-frame flux term (`model.observed`: one dtau(ln lambda_obs) per
order, pooled over targets; node 1.5 km/s, prior and smoothness sigma 0.01, template gauge 30 km/s)
was tested as a pre-merge patch on the setup of the entry above: train rows only, idx 50-59,
inferred templates. There were two runs of 10 sweeps each: a cold start on the raw blaze, and a warm
start from the converged SG-smoothed run with the term switched on.

| run | exposure alpha | n2n rms (m/s) | minus alpha | block alpha (all common) | chi2 |
|---|---|---|---|---|---|
| infer, no term (warm3, reference) | -5.10 | 126.2 | 94.6 | -6.51 +- 0.43 | 151.52e6 |
| infer + term, cold, raw blaze | -5.07 | 126.6 | 95.6 | -6.21 +- 0.42 | 148.17e6 (fewer data) |
| infer + term, warm, smoothed blaze | -5.02 | 125.9 | 95.3 | -6.45 +- 0.43 | 150.57e6 |
| fixed PHOENIX-ACES, no term | -0.35 | 144.5 | 144.4 | | |

Per-order alpha is unchanged in every order (-4.5 at idx 50 to -12.2 at idx 59).

- **The term is active and finds real structure.** Its dtau is pixel-scale structure with 0.5-1.0%
  rms (peaks to 5%). It reproduces between the raw-blaze and smoothed-blaze runs, with correlation
  0.44-0.75 per order. So it is a stable observed-frame pattern, and it does not come from the blaze
  division. On the same data it lowers chi2 by 0.6%.
- **It does not touch the velocities.** Exposure alpha, block alpha, per-order alpha and
  night-to-night rms all stay at their no-term values to within noise.
- **Likely reason: the template keeps the freedom.** The engine's own separability check flags
  several standards as template-degenerate in all 10 orders: barycentric spread 2-3 km/s against
  the 5.4 km/s LSF, separability 0.15-0.31. For those stars, the per-star inferred template can
  carry the observed-frame structure as well as the shared term can. The term then takes only the
  part that is common to all stars, and the fixed point that sets alpha survives.
- **Next options (core owner's call):**
  - learn the term with templates held fixed (external or strongly prior-tied), then freeze it and
    infer templates;
  - or tie the templates of low-separability stars to their prior, as the engine's warning
    suggests.

nres8 stays unlocked. The TOI fits keep the W velocities.

## 2026-12-12 (later): nres8 BERV slope: the engine is cleared; the NRES data carry it (branch nres8)

These follow-ups to the observed-frame entry above used train rows only, idx 50-59. They ran on the core owner's
pre-merge patches (observed-frame term, simulation mode, residual output). Slopes are in m/s per km/s.

| test | result |
|---|---|
| observed term with `gauge: none` | exposure alpha -4.99 (gauge template -5.02; no term -5.10); dtau correlates 0.83-0.95 with the gauged one |
| fixed PHOENIX + observed term (gate relaxed, chi2r weighting, 4 sweeps) | dtau 1-2% rms, chi2 -4.3%; correlation with the infer-learned dtau -0.04 to +0.23 (median 0.05); alpha -0.31 |
| constant-RV simulation from the converged infer model, refit cold | alpha +0.05 (block level +0.01 +- 0.02); every order within +-0.1; n2n 5.6 m/s |
| same, refit warm | identical |

- **The engine does not create the slope.** On simulated data with the same frames, masks, blocks and
  barycentric spread, both refits give alpha consistent with zero: the cold start and the converged fixed
  point alike. The slope comes from something in the real spectra that the model does not contain.
- **Not seasonal.** Across stars, BERV and day of year correlate only weakly (-0.19/-0.29). A common
  annual term barely helps (rms 126 to 123 m/s, BIC worse). With both terms fitted, alpha stays at -4.95.
- **Not the wavelength inputs.** Each frame's wavelengths carry its own simultaneous-ThAr drift and no
  barycentric shift. The per-arc science-fibre offset, applied downstream as an RV correction, is 4.6 m/s
  rms within era cells; fitting it changes the rms from 94.6 to 92.9.
- **No shared observed-frame imprint.** The dtau learned against PHOENIX does not match the one learned
  under infer. The infer-learned pattern belongs to how infer builds its templates, not to the detector.
- **Residuals of the converged model** (fractional, 31-px high-pass):
  - There is a static pixel-frame pattern, 3-19 ppt rms, larger toward the blue.
  - Within one era its split halves correlate at r = 0.11-0.65. Between two eras that share stars, r is
    -0.03 to +0.07. So the pattern is era-specific.
  - A per-pixel BERV-dependent residual pattern does not reproduce (r about 0).
- **Additive light in the line cores.**
  - fibre0 lines are filled in at 1-3.5% of the continuum; fibre2 lines are over-deep in the blue.
  - It scales with 1/SNR (r = 0.2-0.6).
  - It is uncorrelated with BERV and with the velocity residual, so it improves line depths but not the
    velocities.
- **The excess scatter is blue-weighted.** After removing alpha, the engine's night-to-night rms is
  39 m/s on idx 26-60 but 95 m/s on idx 50-59, against a simulated photon floor of 5.6 m/s. The W
  pipeline gives 15.6 m/s on the same star-nights.

What changes:
- The residuals show only what the converged model did not absorb. The next test injects the measured
  per-era pixel pattern (and, separately, the additive term) into the simulated data, then refits.
- nres8 stays unlocked, and the TOI fits keep the W velocities.

## 2026-12-12 (evening): nres8 BERV slope: pixel pattern, fill-in, ThAr leak and moonlight ruled out (branch nres8)

These tests follow the entry above and use the same setup: train rows only, idx 50-59, slopes in m/s per km/s.
Data: the constant-RV simulation from the converged infer model, with its seed-1 noise realization. Into it we
injected structure measured from the real residuals, then refit cold with the same configuration as the clean
simulation (alpha +0.05, n2n 5.6 m/s).

| injection | alpha | n2n rms |
|---|---|---|
| none (clean simulation) | +0.05 | 5.6 m/s |
| per-era pixel pattern x1 (median 15 ppt rms) | +0.00 (block level +0.02 +- 0.03) | 20.4 m/s |
| per-era pixel pattern x3 | -0.11 (block level -0.03 +- 0.07) | 60.7 m/s |
| additive fill-in x1 (per channel and order) | +0.05 | 5.8 m/s |

- **The pixel pattern adds scatter, not slope.** n2n grows linearly with amplitude, after star and era-cell
  offsets: a fixed pattern meets each star's spectrum differently. At x1 it accounts for at most about
  20 of the 95 m/s blue excess. That is an upper bound, because the pattern estimated from small cells
  carries stacked noise. Alpha stays within 0.2 even at x3.
- **Additive fill-in does nothing** to alpha or to scatter. Correction to the entry above: its 1/SNR
  scaling did not survive a per-(channel, order) fit. The fill-in is about constant per channel and order:
  fibre0 about +17 ppt; fibre2 blue -30 to -4 ppt.
- **Lag test.** Cross-correlating residuals between frames in the star frame and the detector frame:
  - Once the star mix is controlled, there is no star-frame peak.
  - The detector-frame component is weak (r below about 0.2; HIRES tau Ceti gives 0.2-0.55).
  - One era cell shows an unexplained peak at +11 to +15 px that survives a 61-px high-pass.
- **ThAr leak from the simultaneous-calibration fibre.** The ThAr spectrum was rebuilt for each frame from
  its own fitted ThAr lines (487 frames).
  - Regressing the residuals on it shows no lag-0 detection (fibre0 below 1.2 sigma within +-4 px).
  - The linearized velocity pull per unit leak fraction has a 116 km/s frame-to-frame rms after star means,
    but a BERV slope of only +168.
  - A leak big enough to give alpha = -5 would have the wrong sign and add several km/s of scatter. The ThAr
    lines do not track the stellar lines, so a leak adds scatter, not a slope.
- **Moonlight or twilight is ruled out photometrically.** The training stars are V about 3-7. Full-moon sky
  in a 2.6-arcsec fibre is about 16 mag, so the contaminating fraction is 1e-4 to 1e-5. Alpha = -5 would
  need about 5e-3. The linear pull also holds only within about a line width of the observed-frame zero,
  while these stars span tens of km/s.

What changes:
- Still open: what puts the common BERV slope into the real NRES spectra. Excluded so far: the engine, the
  template, the observed-frame multiplicative term, seasonality, the wavelength inputs, the barycentric
  inputs, the static era pattern, additive fill-in, ThAr leak and moonlight.
- Next: a cross-validated static-pattern correction on the real data (each half of an era cell corrected with
  the other half's pattern; cells under 8 exposures untouched), with an uncorrected control. It targets the
  scatter; alpha is not expected to move.
- nres8 stays unlocked, and the TOI fits keep the W velocities.

## 2026-12-12 (night): nres8 BERV slope found: the engine's quadratic wavelength base; fixed by using the stored table (branch nres8)

This resolves the BERV slope of the entries above. Same setup: train rows only, idx 50-59, cold, 10 sweeps, slopes
in m/s per km/s, n2n over 181 star-nights.

**Cause (found by the core owner).** With `wavelength.base: pipeline` and `fit_perturbation: false`, the engine
did not use the stored per-frame wavelength row. It fitted a degree-2 polynomial (the default
`wavelength.degree`) to that row across the whole block and used the polynomial as the frame's solution for the
whole run. On a 4096-px NRES order, a quadratic misplaces pixels by several px, up to about 90 px in some blue
orders and eras. A position error delta-x(x) that is fixed on the detector gives a pull of
alpha(x) = -1000 * d(delta-x)/dx as the star moves across the pixels with BERV.

**Why the earlier tests missed it.**
- The simulation is generated with the same quadratic, so it is self-consistent and clean.
- The pull is common to all stars and both fibres, and does not depend on the star's RV.
- It depends on era, because the stored solutions differ in how far they are from a quadratic.
- The earlier argument that a fixed detector-frame error "would show in the arcs" assumed the engine used the arc
  solution. It did not.

**Segment velocities showed the signature.** With 8 equal-pixel segments per block, alpha was negative mid-order
and positive at the ends:

| | s0 | s1 | s2 | s3 | s4 | s5 | s6 | s7 |
|---|---|---|---|---|---|---|---|---|
| alpha | +1.9 | +2.5 | -2.5 | -6.4 | -6.4 | -3.8 | +0.6 | +7.2 |

It followed position along the order, not counts: chi2 64 for a quadratic in x against 92 for relative counts,
over 128 cells. The predicted -1000 * d(delta-x)/dx per segment matched in shape and size (about -6 at the centre
of idx 50, -10 against -12 measured at idx 59).

| run (cold blue) | alpha | n2n | n2n after alpha |
|---|---|---|---|
| degree-2 base (before) | -5.07 | 125.8 m/s | 94.5 m/s |
| `wavelength.degree: 8` | -0.19 | 31.2 m/s | 31.0 m/s |
| stored table (core patch `wavelength.pipeline_table`) | -0.17 | 31.2 m/s | 31.1 m/s |

- With the stored table, every order is within +-0.3. Per segment: +0.9 +0.1 -0.4 -0.0 -0.5 -0.5 -0.3 -2.8
  (errors 0.2-1.3).
- The last segment (high-pixel end, -2.8 +- 0.6) is the same with degree 8 and with the table. It is a separate,
  small block-edge effect.
- Most of the blue excess scatter was the same error. The scatter falls 3x. The W pipeline gives 15.6 m/s on the
  same star-nights, so about 27 m/s in quadrature remains to explain.

What changes:
- The nres8 PREREG needs `wavelength.pipeline_table` (a core change, pending its PR). The lock waits for the merge.
- The earlier "data carry it" entries stand as exclusions, but their conclusion is superseded: the slope came from
  the engine's wavelength base, not the NRES data.
- Next: the velocity-orthogonal static-pattern correction on the stored-table base, aimed at the remaining scatter.
- The TOI fits keep the W velocities until nres8 is locked and run.

## 2026-12-12 (night, later): nres8: a velocity-orthogonal static-pattern correction does not reduce the remaining scatter (branch nres8)

Run on the stored-table base: idx 50-59, cold, 10 sweeps. The cross-validated correction divides each half of
an era cell by the pattern stacked from the other half. Cells with fewer than 8 exposures are left alone. In each
64-px window the pattern's component along the model's fractional gradient is projected out first, so the
correction cannot shift velocities. The raw stack would shift each frame by 0.016 px rms (about 30 m/s); the
projected correction shifts nothing.

| run | alpha | n2n after alpha |
|---|---|---|
| stored table | -0.17 | 31.1 m/s |
| same data via the data round trip (control) | -0.17 | 31.1 m/s |
| corrected (2948 of 5870 blocks, 8.3 ppt median) | -0.17 | 31.3 m/s |

- The static pixel pattern is not the remaining excess over W (about 27 m/s in quadrature).
- The 20 m/s from the earlier injection was an upper bound, inflated by noise stacked from small cells.
- The correction is shelved.
- The HIRES tau Ceti test of the same idea failed for a reason specific to the iodine cell: there, the model
  gradient is dominated by iodine lines, so the projection removed the wrong direction.

## 2026-12-12 (night, latest): nres8: stored-table base on the full train range: n2n 18.5 m/s against W's 15.6 (branch nres8)

Run on the stored-table base: idx 26-60, cold, 10 sweeps, 587 frames, 181 star-nights. The score is the
night-to-night rms with star and era-cell offsets removed.

| run | orders | alpha (m/s per km/s) | n2n after alpha |
|---|---|---|---|
| quadratic base (nres8_trainrun) | 26-60 | -2.86 | 39.3 m/s |
| stored table | 26-60 | -0.04 | 18.5 m/s |
| quadratic base | 26-49 | -1.74 | 19.7 m/s |
| stored table | 26-49 | -0.03 | 16.2 m/s |
| quadratic base | 50-59 | -5.08 | 90.1 m/s |
| stored table | 50-59 | -0.16 | 31.1 m/s |

- Every per-order alpha is now within +-0.5. Before the fix, alpha grew to -12 in the bluest orders.
- The remaining excess over W is about 10 m/s in quadrature.
- The red orders alone come close to W; the blue orders are noisier, as their per-order scatter predicts.
- About 55% of the excess comes from two stars: HD 13421 (37.3 vs 28.8 m/s, 9 nights) and HD 45067 (33.8 vs
  22.7 m/s, 8 nights).
- The tlv|0|4 cell no longer stands out (20.8 vs 17.2 m/s), so its per-frame drift is not followed up.
- HD 103095 does better than W (14.9 vs 27.7 m/s).
- The nres8 pre-registration will use the stored table on idx 26-60. It is locked after the core pipeline_table
  change merges.

## 2026-12-13: nres8 result: the engine plus the joint error model does not beat bluew2 W on held-out NRES standards (branch nres8)

nres8 was locked at 9ba0972 (main f48a32c): stored-table wavelength base, sg201 blaze, orders idx 26-60, a
cold inferred template per star. The error model was fitted on train blocks only (order, era cell, Teff
bin, hour angle to degree 2, log S/N; fit_on night). Primary metric: test night-to-night rms, paired with
W, 7-day block bootstrap. sigma Dra was excluded by the pre-declared separability rule.

| | test n2n (60 frames, 34 star-nights) | minus W [95% CI] |
|---|---|---|
| W | 13.05 m/s | |
| E0 engine | 15.54 | +2.50 (boot +1.32 [-0.22, +5.49]) |
| V engine + error model | 14.63 | +1.58 (boot +1.05 [-1.44, +2.29]) |

- **Verdict: do not adopt V.**
- The error model helps the engine a little (V - E0 -0.9 m/s), but not enough to overtake W. The train rows
  show the same ordering: E0 18.75, V 18.56, W 15.93 m/s.
- **Edge sensitivity** (buffer 15 A per order end, pre-declared): V - W +1.76 m/s. The edge systematic does
  not drive the result.
- **Design flaw:** 55 of the 115 test frames with W sit in era cells with no train blocks. V is undefined
  there, so the paired metric used only 60 frames. Post hoc and labelled: E0 against W on all 115 is +3.0
  m/s (boot +1.6 [-0.4, +4.0]).
- **What this means:** after the BERV fix, the engine's NRES velocities are within about 2-3 m/s of the
  pipeline-weighted W, but not better. The TOI fits keep W. A future error-model study must handle unseen
  era cells by design, for example by pooling cells by site and fibre or by giving a cell-free fallback,
  and must pre-register that choice.

## 2026-12-24: maskfallback NEID result: the mask CCF does not pass as the fallback (branch maskfallback)

Locked PREREG `studies/maskfallback/PREREG.md` (sha256 3edd77b2...6b71,
commit 3d1ab39). Implementation notes reviewed by core and committed
before any run (0cf3b32). Output: `studies/maskfallback/score_out.txt`.

- **Data:** HD 26965 gave one window, so HD 10476 was added, as locked.
  Four windows, 35 nights, 70 frames, all in the 20201216_v002 era.
  Every window is degenerate in 18/18 orders (separability 0.24-0.32), so
  all entered.
  - No frame failed any method.
- **Injection check (verdict rule):** A, B and C all pass. K_hat is
  0.9987, 0.9987 and 1.0003 m/s; tolerances are 0.50, 0.52 and 0.022 m/s.
  - The pre-declared supplementary flags all three (|z| = 3.7, 4.7 and
    19.9). sigma_K is 0.0003 m/s or less, because injected-minus-null is
    nearly noiseless.
  - The deviations are 0.13% of K (A, B) and 0.03% (C).
- **Statistic:** s_A 1.556, s_B 1.614, s_C 1.336 m/s.
  - D_A = -0.220 m/s, 95% [-0.379, +0.087].
  - D_B = -0.278 m/s, 95% [-0.466, +0.073].
- **DECISION: FAIL.** Both upper bounds must be < 0. Do not adopt the
  fallback role; the documented remedy stays B. The cross-check and
  regression roles are unaffected.
- **Reported without verdicts:**
  - **Per-window D_A / D_B:**
    - HD 26965 2023B: -0.035 / -0.041;
    - HD 10476 2021B: +0.128 / +0.137;
    - HD 10476 2022B: -0.502 / -0.623;
    - HD 10476 2023B: -0.089 / -0.115 m/s.
  - **The 2022B window dominates the pooled numbers.** s is 2.2-2.9 m/s
    for every method there, against 0.7-1.0 elsewhere. Its C minus DRP
    CCFRVMOD rms is 3.69 m/s, against 0.35-0.73 in the other windows.
  - **R:** s_R 1.444 m/s; s_A - s_R = +0.111 m/s. Degradation costs A
    little here.
  - **C on all usable orders:** s 1.207 m/s.
  - **C minus DRP, per window:** rms about the mean 0.35 / 0.50 / 3.69 /
    0.73 m/s.
- **Against the expectation stated in advance** (the CCF does not win):
  the point estimate favours C in 3 of 4 windows, but the locked test
  does not support adoption.
- **Not yet done:**
  - the post-hoc timing re-score (README note 8);
  - a look at the 2022B window;
  - the secondary stars.
  - Any of these is labelled post hoc and cannot change the verdict.

## 2026-12-24 (later): maskfallback NEID, POST HOC: one low-SNR night carries the CCF's advantage; timing asymmetry larger than estimated (branch maskfallback)

All POST HOC, after the locked FAIL was seen. None of it changes the verdict.
Script `studies/maskfallback/posthoc.py`, output `posthoc_out.txt`.

- **Supplementary z flags (previous entry):** core attributes them to its
  own mis-specification. sigma_K was taken from the WLS of injected minus
  null, which cancels nearly all the noise. So sigma_K measures resampler
  precision, not recovery error, and |z| > 3 is not a real failure.
- **HD 10476 2022B:**
  - One night explains the window: 2023-01-01 UTC, night key 2022-12-31.
    Both exposures ran to the 541 s cap at airmass 1.49-1.55.
  - The first exposure has a median per-pixel SNR of 10, against about
    150 for the window. Its sigma is 9.4 m/s for C and 4.1 m/s for the
    DRP. Every method is off by +18 to +33 m/s on it.
  - The second exposure has sigma 2.7 / 1.8 m/s and dominates the
    night's weighted mean. There the methods differ by 2 m/s: C +4.3, A
    +6.0, B +6.3 m/s about the window mean.
  - No other frame in any window is unusual: the lowest median SNR
    elsewhere is 165. Moon angle is 58-103 deg.
  - The 3.69 m/s C - DRP rms in this window comes from the same low-SNR
    exposure. It is not a module or DRP fault.
- **Leave-one-night-out:**
  - Dropping that night: s_A 0.785, s_B 0.805, s_C 0.788 m/s.
  - D_A +0.003 [-0.123, +0.121], D_B -0.017 [-0.148, +0.109].
  - No single dropped night moves both upper bounds below 0.
  - On the 34 good nights the three methods are equal to within 0.02 m/s.
- **Timing re-score** (A and B moved to C's flux-weighted midpoint):
  - D_A -0.079 [-0.193, +0.136], D_B -0.138 [-0.274, +0.120]. s_A falls
    from 1.556 to 1.415 m/s.
  - Here the flux-weighted minus geometric offsets reach -45 to +54 s.
    That is far beyond tau Ceti's -5 to +9 s, which I had used for the
    "small" estimate. The velocity change is 0.32 m/s rms, 1.46 m/s max.
  - The +54 s offset is the bad night's dominant exposure. Most of C's
    pooled advantage was this timing asymmetry and that one night.
- **Reading:** on these degenerate windows a solar-line mask CCF and the
  engine's two options give the same night-to-night scatter, about
  0.8 m/s. There is no case for adopting the CCF as the fallback, and no
  case against B as the remedy.
- **Core:** the engine's flux-weighted-midpoint PR matters more than the
  tau Ceti numbers suggested: up to 1.5 m/s on interrupted exposures.
- **For the next design, not applied here:** a single SNR-10 exposure
  drove the pooled result. A pre-declared per-exposure SNR floor
  (core's suggestion) would have kept it out. This study keeps it, as
  locked.

## 2026-12-24 (evening): maskfallback NEID secondaries: HD 127334 (no verdict; tau Ceti on hold for disk) (branch maskfallback)

The PREREG's secondary stars are disclosed as partly contaminated and get
no verdict. Real frames only, with no injection check (`score.py score2`).

- **HD 127334 windows:** the same rule gives 4 windows with >= 8 nights.
  - Window 6 (2020B) mixes the HR master with an HE-mode master in 5 of
    its nights, so the era rule drops it.
  - The other 3 windows enter, each degenerate in 18/18 orders
    (separability 0.24-0.31): 31 nights, 108 frames. No frame failed any
    method.
- **Pooled:** s_A 5.129, s_B 5.141, s_C 5.398 m/s.
  - D_A +0.269 [-0.042, +0.454], D_B +0.257 [-0.045, +0.439].
  - **C is worse than both engine options in every window:** D_A +0.378,
    +0.477, +0.138 m/s.
- **Window 0 (2021 May-June):** s is about 8.2 m/s for every method.
  - One night, 2021-06-27, sits -27 to -28 m/s in A, B and C alike.
  - C minus DRP CCFRVMOD stays at 0.55 m/s rms in every window, so the
    DRP shows the same offset.
  - The offset is shared by all methods and the DRP, not a method
    effect. Its cause was not investigated (POST HOC note).
  - For the next design: a pre-declared night-quality rule (a drift-ref
    or calibration flag) would catch nights like this. Core suggested
    it. Not applied here.
- **R:** s_R 5.161 (s_A - s_R -0.032). C on all orders: 5.469 m/s.
- **Taken with the primary:**
  - on degenerate windows the CCF is not better than the engine's
    options;
  - with the one bad night out, it ties on the primary stars and is
    slightly worse on HD 127334.
- **tau Ceti** (5 windows, 333 frames) is on hold. Its about 56 GB of L2
  and proc would take the shared disk below the 2% floor until a scratch
  cleanup frees space.
