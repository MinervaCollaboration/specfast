# chromatic2 (NEID arm): fixed-pivot chromatic correction

The pre-registration is core's PREREG.md, locked 2026-12-05 with sha256
0c02feba8c75da9292114f9d5bf247d45588e9ff041b2de7141494f152a38581.

Corrected RV: v' = v_e - beta k_e, with k, v, offsets and gauge exactly as
`../chromatic1/score.py`. beta is fixed once on the burned tau Ceti B2
set.

## Pre-beta clarifications (agreed with core before beta was computed)

1. **beta:**
   - OLS with intercept and equal night weights, of the nightly-mean v on
     the nightly-mean k, over the 23 nights of the 20201216 + 20240902
     eras (as C2).
   - Nightly v: the without-k fit, then night_stats nm (exposure weights
     1/se^2, season means removed).
   - Nightly k: the 1/sigma_k^2-weighted mean, with season means
     removed.
   - Night bootstrap CI: 2,000 draws, seed 0.
   - Caveat: noise in the nightly k biases an OLS beta towards 0, so
     beta is conservative. It is not corrected.
2. **Errors:** se' = sqrt(se^2 + beta^2 sigma_k^2) for v' (cov(v, k) = 0
   at the centroid); se for v.
3. **Eras:** pooled for the primary, and reported separately if there is
   more than one.

## Held-out star (RV-blind, locked rule; next after HD 185144)

HD 127334: the most recent 150 qualifying frames span 51 nights,
2024-02-11 to 2026-01-15, all in mode hr, with exposure times 408-1501 s.

## beta (fixed; `beta.py`, `beta_out.txt`; computed before any HD 127334 data was downloaded)

**beta = +0.112397** (ln lambda units), 95% night-bootstrap CI
[+0.061, +0.198], 23 tau Ceti nights.
- Equivalently, the pivot sits at lambda_ref x exp(-0.112), about 11%
  bluer than each exposure's centroid.
- Expected noise cost: beta x sigma_k ~ 0.11 x 2-3 = 0.2-0.3 m/s per
  exposure. That is comparable to the formal v error (0.24-0.33 m/s), so
  the noise check in the PREREG matters.

## Scorer note (before any HD 127334 engine output)

The noise-cost flag first tested beta x median sigma_k against the formal
error. The PREREG says sd(beta k_e). Running the sigma Dra secondary
showed the two differ: 0.227 against 0.394, with formal 0.235. The flag
was changed to the PREREG's sd(beta k_e). This changes no statistic, only
the note.

## Secondary: sigma Dra (disclosed contaminated, no verdict; `secondary_sigdra_out.txt`)

- Gate passes; chromatic-injection bias slope -0.1125 (expected -0.1124).
- Noise cost: sd(beta k) 0.394 m/s against formal 0.235. **The noise
  added exceeds the formal v error, so a gain is implausible.**
- rms of nightly means 0.722 -> 0.732, +0.010 [-0.148, +0.173].
- Within-night rms 0.361 -> 0.419.

## Primary: HD 127334 (`primary_out.txt`)

Engine: S1 whole-order and S2 split 9 (warm-started from S1), with 2
workers. Peak process-tree RSS was 9.6 GB for S1 and 9.8 GB for S2. The
engine code is unchanged from chromatic1.

- 150 exposures on 51 nights. Eras: 20201216 has 61 exposures, 20240902
  has 80, and 20260130 has 9 (excluded, per the PREREG). That leaves 48
  nights.
- **Checks:**
  - The gate passes: K is recovered as 1.0000.
  - Chromatic-injection bias slope: -0.1124, which equals -beta, as
    expected.
  - **Noise cost:** sd(beta k) is 0.354 m/s, against a formal v error of
    0.287. The noise added exceeds the formal error, so a gain is
    implausible.
- **PRIMARY:** rms of nightly means goes from 1.068 to 1.055 m/s, a
  change of v' - v = **-0.013 [-0.064, +0.037]**. The CI upper bound is
  >= 0, so **do not adopt**.
- Per era (no verdict):
  - 20201216 (21 nights): -0.044 [-0.110, +0.021].
  - 20240902 (27 nights): +0.013 [-0.061, +0.094].
- ML excess: 0.851 -> 0.795. Within-night rms: 0.918 -> 0.981 (formal
  0.313 -> 0.436).
- Reported:
  - r(nightly k, nightly v) = +0.159. The sign matches sigma Dra (+0.22)
    and tau Ceti (+0.55 with the ln lambda abscissa).
  - r(k, airmass) = -0.011.
  - r(k, BERV) = -0.144.

**Conclusion.** A fixed blue pivot, calibrated on tau Ceti, does not
reduce night-to-night scatter on a held-out star. The point estimate is
slightly negative, but noise in k costs more per exposure than the
correction can remove.
