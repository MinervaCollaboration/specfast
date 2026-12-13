# nres9: does a per-visit line-shape change explain NRES's ~17 m/s per-visit term? (pre-registration DRAFT)

**Status: DRAFT, not locked.** It locks after nres8's engine chain is fixed. It uses the same frames,
configuration and split, with `outputs.shape_diagnostic: true` added. The held-out test rows are not
touched before then.

Protocol: the collaboration's NRES held-out protocol (locked 2026-12-05). Split sha256
`4093eeba14da699d0c12aea154ae283c3166a7d3faa63adfde4c4f22e6653f76`. One look at test per study.

## Question
NRES standards show an achromatic per-visit RV term of ~17 m/s that behaves like an image shift
(nres3-nres7 ruled out several causes). Is it accompanied by measurable line-shape changes (width,
asymmetry, depth) that predict it?

## What this study CANNOT test (stated before any result)
NRES has no gas cell, and its wavelengths are held fixed from the arcs. Without either, an
**achromatic centroid shift of the line-spread function (lsf_shift) is not identifiable**: it is
degenerate with the velocity, and `shapediag` flags it (flag 2, NaN). So **a null result on width, h3
or depth does NOT rule out an achromatic illumination shift**, which is the leading candidate for this
term. This study tests only the shape moments that ARE identifiable. A null leaves the
illumination-shift explanation untested, not refuted.

## Data
nres8's chain (engine, standards, flags, e12 wavelengths, Gaussian LSF), plus
`outputs.shape_diagnostic: true`: `shape.fits` per (exposure, channel), with the identifiable moments
of `shapediag.DIAG_TERMS` (excluding lsf_shift) and their covariance with v.

## The single regression (fitted on train, scored on test)
- Per-visit residual r_vis: the visit-mean RV of a standard (W exposure RVs, era-cell zero-points
  refitted on train) minus the star's train mean.
- Per-visit predictors: the visit aggregation (`shapediag` helper) of each identifiable moment,
  centred per star on train.
- Model: r_vis = sum_k beta_k m_k,vis. One linear model, all moments jointly, weighted by the visit
  variance. Fitted on TRAIN visits only.
- **V:** W exposure RVs corrected by -beta . m of their visit, with beta fixed from train.

## Primary metric (exactly one)
Held-out (test) night-to-night rms of the standards, V vs W. Era-cell zero-points refitted in sample.
7-day night-block bootstrap, 2000 draws, seed 0. **Adopt V iff mean(V - W) <= -0.3 m/s AND the CI
upper bound < 0.**

## Reported, no verdict
- beta_k with train uncertainties.
- The train-set fraction of per-visit variance explained.
- The per-visit term's amplitude before and after, on train and on test.
- The lsf_shift flag-2 fraction (expected 100%), as a check that the degeneracy is handled.

## Deviations
(none yet)
