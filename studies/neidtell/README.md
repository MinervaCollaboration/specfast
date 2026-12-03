# NEID: is the red-growing block excess weak tellurics?

Pre-registration, written 2026-12-03 before any statistic below was
computed on the test days.

## Origin, and why other days

The injection test (branch neidinj, PR #13) found real per-segment velocity
scatter of ~0.5 sigma per block beyond the noise. An exploratory,
not pre-registered split of it on **2021-04-03** grew to the red:
real/synthetic 1.05 at 454-499 nm, 1.12 at 524 nm, 1.31 at 620 nm. The
candidate is telluric absorption too shallow for the solar runs' mask
(pixels with NEID's telluric model T < 0.99 in any exposure of an era
are masked), which deepens with airmass through the day. The trend was
found by exploring 2021-04-03, so that day is **excluded** here.

## Data (no new fits)

- Test days: **2021-05-02, 2021-05-29, 2024-04-22, 2024-05-17,
  2024-06-03** (156 frames). Not 2021-04-03.
- Block velocities: the existing solar runs e2021_inf and e2024_inf
  (FINDINGS 2026-11-25; 18 orders, 109 segments, infer, per-era template).
  The 2021 template was learned with 2021-04-03 included. That is
  acceptable: only the test days' blocks are scored.
- Per block: z = (v - exposure v - per-(segment, era) offset) / sigma, as
  in the runs' beta.
- Telluric model: NEID's per-exposure model T (L2) from the same caches.
  The runs' mask is rebuilt exactly as it was: per era and order, T < 0.99
  in any exposure of the era's three days.
- Airmass: sec(zenith angle) per frame, from the cache.

## Quantities per segment (109 segments)

- **X** = mean of z^2 - 1 over all test-day blocks of the segment (both
  eras pooled): the segment's excess variance in units of sigma^2.
- **W** = weak-telluric depth: per test-day exposure, sum over the
  segment's unmasked pixels of (1 - T), then the mean over exposures.
  In pixel units (equivalent width in pixels).
- **N_lines** (variant): the number of local minima of the mean over
  exposures of (1 - T) with depth 0.001-0.01 in unmasked pixels.

## Primary statistic (one, fixed)

Spearman rank correlation rho(X, W) across the 109 segments.
**Prediction: rho > 0, one-sided permutation p < 0.01** (10,000
permutations, seed 0). The hypothesis fails if p >= 0.01.

## Secondary (pre-registered, reported whatever they show)

- **S1, the wavelength confound:** partial Spearman of X and W given
  segment wavelength (ranks of X and of W each residualised on the rank of
  wavelength by least squares, then correlated). Prediction: > 0, one-sided
  p < 0.05. If the primary passes and S1 fails, the conclusion is "a
  red-growing excess", **not** tellurics.
- **S2, airmass:** blocks in the top tercile of W. z^2 - 1 against airmass
  - 1, both demeaned within each (segment, day), with a pooled slope and a
  bootstrap over exposures (2,000 resamples, seed 0). Prediction: slope > 0,
  one-sided p < 0.05. The bottom tercile is the control: its slope should
  be consistent with 0 (|slope / se| < 2).
- **S3, vanish:** segments whose unmasked pixels never have 1 - T > 0.001
  in any test-day exposure ("telluric-free"). Prediction: their mean X is
  < 0.10, and less than half the mean X of the top-W tercile. 0.10 allows
  for the ~3% low L1 variance (X ~ +0.06) and the offset degrees of freedom
  (~ -0.02). With fewer than 5 telluric-free segments, S3 is reported as
  untestable.
- **S4, variant:** the primary with N_lines in place of W. Reported and
  ledgered, not decisive.

Every statistic above gets a ledger row, whatever it shows.

## If it holds

Follow-up for specfast core (sent there, not done here): does the PR #10
engine's per-exposure water-column telluric model, or a deeper mask (T <
0.999), absorb the excess? Done as a run with a paired ledger row against
the solar runs.
