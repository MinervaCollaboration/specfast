# toi1: NRES TOI RV production run (pre-registration)

Pre-registered 2026-11-29, before any RV of a set-C planet was compared with a literature value.
Analysis scripts (outside the repo: select1, nea1, fetch1, arcs1, model1, zp1, rvP1, rvI1, prep1,
assemble1, fit1, run1, val1; shared settings in `c1.py`).


## Sample (from the NRES TESS-target inventory, TOI-catalogue hosts)

- **Set C (validation):** hosts with at least one TOI dispositioned CP or KP (TFOPWG), any number of
  e92-1d frames: 223 hosts, 285 TOIs (270 CP/KP), 2173 e92-1d frames, all on 112 hosts (141 CP/KP TOIs
  on hosts with frames).
- **Set P (science):** TOIs dispositioned PC or APC on hosts not in C, host with >= 4 e92-1d frames:
  126 TOIs on 121 hosts, 1358 frames. (Host-strict variant, every TOI of the host PC/APC: 120 hosts,
  125 TOIs, 1352 frames.)
- These differ from the brief's approximate counts (~182 / ~1645 and ~115 / ~1311); the definitions
  above are the ones used.

## Literature source (fixed in advance)

NASA Exoplanet Archive `pscomppars` (composite parameters) for every sample host, retrieved
2026-11-30T03:52Z by TIC ID, sha256 in the commit message of the
pre-registration commit). A TOI is matched to an archive planet of the same TIC when the periods agree
within 1%. Set-P ephemerides, radii and predicted K: ExoFOP TOI catalogue as downloaded 2026-11-27
.

## Pipeline (per frame)

1. **Frames:** BANZAI-NRES e92-1d, science fibre, orders 78-112, BANZAI blaze and mask (full2 cache
   format; FITS deleted after caching). Frames cached by earlier runs are reused.
2. **Wavelengths (E1+E2):** the full2 stable wavelength models, rebuilt from the same arcs and frames
   (reproduces full2 e12 wavelengths exactly; checked), and the same static science-vs-arc ThAr
   offsets. Each frame: its own simultaneous-ThAr drift (linear basis, >= 150 lines). Arcs are measured
   additionally only for frames with no measured arc of the same site within +-7 days (one arc per
   site and 14-day window, the one used by most uncovered frames). New arcs feed E3 and the era breaks;
   they change an existing wavelength model only where that era had < 2 old arcs (new model, flagged).
3. **E3:** per-arc science-fibre offset from old + new arcs, interpolated in time, applied as an RV
   correction (also recomputed for the standards).
4. **Era cells and zero-points:** cells site|fibre|era with breaks = documented interventions + ThAr
   arc jumps (> 0.5 px) + science-fibre offset jumps (> 20 m/s, > 5 sigma) over old + new arcs +
   the frozen full2 BANZAI-version breaks. Zero-points from the RV standards (sample q: 19 quiet stars,
   442 exposures, existing full2 inferred-template blocks) with the same blue weight and new E3.
   A TOI frame in a cell with no standards gets no correction and is flagged `has_zp = False`; the fit
   gives each such cell its own offset (never an invented zero-point).
5. **Orders and blue down-weighting:** orders 78-112; orders >= 96 (< ~500 nm) down-weighted by 0.25
   in variance. Recomputed on sample q: w = 1 / 0.5 / 0.25 / 0.1 / 0 give 21.5 / 19.7 / 18.5 / 17.5 /
   17.8 m/s night to night, and w = 0 is chosen on 88 of 100 training halves (0.25 on 12). 0.25 is used
   because nres4 found red-only no better for faint stars and the blue orders carry photon
   information; w = 0 and w = 1 are reported as sensitivity runs.
6. **Tellurics:** BANZAI-NRES telluric line list mask (+-0.12 A), as rv.py.
7. **Templates:** inferred from the star's own frames (rv2 configuration) when the host has >= 8 good
   frames with sqrt(sum SNR^2) >= 100; otherwise PHOENIX-ACES at the nearest grid point to the TOI
   catalogue Teff/logg/[Fe/H] (missing Teff -> NEA st_teff -> 5500 K; logg 4.5; [Fe/H] 0), Gaussian
   broadening chosen per star from {3, 5, 8, 12, 18, 27, 40} km/s by chi2 on its 3 best frames. If an
   inferred solve diverges (last max relative exposure change > 10 m/s after 6 sweeps) the host falls
   back to PHOENIX.
8. **Exposure RV:** block velocities (order x ~1000-px segment) minus their star mean, 4-sigma
   clipped weighted mean, error scaled by sqrt(max(chi2r, 1)); + E3 - zero-point. Barycentric
   correction and BJD_TDB from BANZAI (exposure midpoint; flux-weighted midpoint negligible, nres7).
9. **Frame flags (frame not used):** download/cache failure; no barycentric correction; BANZAI S/N <
   10; no E1+E2 wavelengths; wrong target: PHOENIX absolute RV more than 10 km/s from the NEA systemic
   RV (if listed) or else from the host median. Host flag `wrong_target_host` (host median off the NEA
   systemic RV by > 10 km/s, or > 50% of frames wrong): excluded from the validation statistic.
   (A Gaia DR3 RV check was planned but the Gaia TAP services were unreachable from this machine.)

## K fit (per host, `fit1.py`)

rv = gamma (+ one offset per no-zero-point cell) + sum_p K_p S_p(t) + fixed signals + noise.
- Targets (K free): the host's sample TOIs (set C: all TOIs except FP/FA; set P: PC/APC). Shape at
  fixed published period and transit time: NEA values when matched (Keplerian with published e, omega
  if e >= 0.1, else circular), else the TOI catalogue period and epoch, circular. K is signed (not
  constrained positive).
- Fixed: the host's other NEA planets with K, P and a time reference, subtracted at published values.
- Covariance: per visit (host, site, local night): diag(sigma_i^2 + 7^2) + (17^2 + s^2) J, i.e. a
  7 m/s within-night term, the 17 m/s unattributed per-visit floor and a per-star jitter s >= 0 fitted
  by restricted maximum likelihood (REML).
- Robust: up to 3 passes dropping exposures with |residual| > 5 x max(1, robust scale) of the
  normalised residuals, at most 20% of the host's exposures.
- Minimum data: visits >= parameters + 1 and exposures >= parameters + 2.
- Self-test (injected K = 80 m/s, 30 m/s per-visit noise, one 2 km/s outlier in 1/3 of trials): pull
  mean +0.09, rms 1.05 over 300 trials.

## Validation statistic (set C) and pass rule

Validation planets: CP/KP TOIs matched to an NEA planet with finite K and K error, fit ok, host not
`wrong_target_host`. rho = K / K_pub with sigma_rho = sqrt(sigma_K^2 + (rho sigma_Kpub)^2) / K_pub;
pull = (K - K_pub) / sqrt(sigma_K^2 + sigma_Kpub^2). Reported: the rho distribution, its inverse-
variance weighted mean with a 95% host-bootstrap CI (2000), pull mean, rms and robust rms with CIs.
- **PASS:** the weighted-mean-ratio CI contains 1, its half-width is <= 0.15, and the pull rms is in
  [0.75, 1.5].
- **INCONCLUSIVE:** CI contains 1 and pull rms in range, but half-width > 0.15.
- **FAIL:** otherwise.

## Set-P product

Per TOI: K, sigma_K, K/sigma_K, 95% upper limit (95th percentile of N(K, sigma_K) truncated at K >= 0),
jitter, numbers of exposures and visits. Detection: K/sigma_K >= 3 (and >= 5 reported). Useful upper
limit: K_up95 below the TOI catalogue predicted K (mass-radius estimate). Compared with the nres4
forecast (29 detections at no excess, 21 at 35 m/s excess, strict matches, >= 4 exposures).

## Pilot and sanity checks (before the full validation statistic)

~13 set-C hosts spanning Tmag 5.1-10.7 (pilot_tics.txt). Checks, none using literature K: inferred
solves converge or end with max relative change < 10 m/s; within-visit rms of exposures about their
visit mean per host is not more than 3x its expectation (median formal error (+) 7 m/s); E2 success
fraction; PHOENIX broadening not at the grid edge for slow rotators. Any change after the pilot is
recorded as a deviation in a separate commit before the validation statistic is computed.

## Sensitivity runs (not primary)

Blue weight 0 and 1; PHOENIX templates for every host; frames in no-zero-point cells excluded;
position-loose target matches excluded.

## Deviations

**D1 (2026-11-30, after the pilot, before any validation statistic): PHOENIX templates for every host.**
In the pilot, 8 hosts qualified for inferred templates; the inferred solve met the pre-registered
convergence criterion (last max relative exposure change <= 10 m/s after 6 sweeps) for only 2
(HD 15337, TOI-1431). For those two the inferred and PHOENIX exposure RVs agree (rms difference 10 and
28 m/s, correlation 0.97 and 0.99; host rms 38 vs 39 and 208 vs 206 m/s); the other 6 ended with
changes of 21-397 m/s and would have fallen back to PHOENIX anyway. Extrapolated to the full sample the
inferred solves would cost ~15 h on 8 cores for hosts that mostly fall back. The template rule is
therefore replaced by PHOENIX (as specified in step 7) for every host. Nothing else changes.
Pilot sanity (PHOENIX, no literature values): within-visit rms / expectation 0.13-1.89 on the 7 hosts
with multi-exposure visits (none above 3); 33 ELP frames of Dec 2019-Jan 2020 had no wavelength model
before the new arcs; one pilot host (Gaia-2) has no frame with S/N >= 10; a cell-label bug (fibre
written as 0.0) that left every frame without a zero-point was fixed.

**D2 (2026-11-30, before any validation statistic): era cells from the union of the old and new breaks.**
Re-running the pre-registered jump detection on old + new arcs (143 new arcs measured) lost some of the
full2 breaks: a new arc between two old arcs can split one > 20 m/s science-fibre step into two smaller
steps. With those cells the standards' night-to-night rms rose from 18.5 to 21.0 m/s (blue weight 0.25).
The cells are therefore built from the union of the frozen full2 era-'all' breaks and the new breaks:
46 cells, standards 18.49 m/s. No TOI RV was used in this decision.

Full-sample sanity (no literature): within-visit rms / expectation median 0.89 over 156 hosts with
multi-exposure visits; 6 hosts exceed 3 (km/s-level scatter within a visit: blends or binaries, one
Kepler host with 4 frames in one visit); they are left to the robust fit, not removed by hand.
No new wavelength model was needed (the new arcs changed no e12 wavelength); 45 frames (ELP, two
model eras with too few lines/arcs) have no wavelengths.

## Results (2026-11-30)

**Correction (match2, 2026-11-30):** 70 frames (14 hosts) were of other stars; the frame-to-TOI
match now requires the header pointing to be on the TOI host (`studies/match2/README.md`). The set-P
km/s-companion list and counts below are corrected; TOI-877.01 (the star observed is HD 47540),
6066.01 and 3052.01 are retracted, and the corrected per-TOI table is `studies/match2/toi_summary.csv`.
The set-C validation statistic is unchanged.

### Data and pipeline
- 3326 frames downloaded (0 failures) plus 205 reused from earlier caches: 3531 sample frames.
  148 master arcs selected for uncovered nights, 147 measured (143 new to the model set).
- Frame flags: set C 2173 frames -> 1765 usable (S/N < 10: 344, no wavelengths: 37, wrong target: 35);
  set P 1358 -> 1080 usable (S/N < 10: 198, no wavelengths: 11, wrong target: 69). 94% of usable frames
  have a standards zero-point; the rest get their own offsets in the fit.
- Hosts flagged wrong_target_host: 4 in C (incl. TOI-260, whose NEA systemic RV, +3.3 km/s, disagrees
  with our -10.7 km/s), 7 in P. None carries a validation planet.
- Standards (sample q) with the toi1 cells and blue weight 0.25: 18.49 m/s night to night.
- Fit status per target TOI: C 77 ok / 54 insufficient (median 1 visit) / 145 no data / 6 no period;
  P 52 ok / 65 insufficient (median 2 visits) / 6 no data / 3 no period.

### Set C validation (pre-registered statistic): PASS
- 46 CP/KP planets with published K and error, on 36 hosts.
- Weighted mean K/K_pub = 0.985 [0.963, 1.199] (95%, host bootstrap). The weight is dominated by
  TOI-1431 b (58%; K 290.7 +- 9.3 vs 294.1) and WASP-18 b (37%; 1763 +- 69 vs 1814).
  Exploratory: without those two, 44 planets give 1.03 +- 0.10; the 10 with K_pub > 50 m/s give
  0.985 +- 0.024.
- Pull rms 1.00 [0.77, 1.21]; robust 0.94; mean -0.00; no |pull| > 3, 2 above 2.
- Six planets are detected at K/sigma_K >= 3: TOI-1431 b, WASP-18 b, TOI-677 b (102 +- 15 vs 113),
  TOI-2497 b (296 +- 64 vs 300), TOI-778 b (396 +- 81 vs 271), HAT-P-60 b (112 +- 30 vs 54).
  The other 40 are small planets with K of a few m/s and sigma_K of 6-200 m/s.
- Sensitivity (all PASS except one): blue weight 0 -> 0.988 [0.954, 1.236], pull rms 1.00; weight 1 ->
  1.006 [0.933, 1.192], 1.02; no-zero-point frames excluded -> 0.985 [0.966, 1.232], 0.98;
  position-loose matches excluded (38 planets) -> 0.996 [0.978, 1.535], 1.02, INCONCLUSIVE (CI too wide).

### Set P
- 49 TOIs on 49 hosts fitted (corrected from 52: TOI-877.01, 6066.01 and 3052.01 were fits to other
  stars). Median sigma_K 58 m/s.
- 7 have K/sigma_K >= 3 (4 >= 5). Four are km/s signals, i.e. stellar or brown-dwarf companions at the
  transit ephemeris, not planets: TOI-585.01 (14.5 km/s), TOI-1951.01 (10.8), TOI-4416.01 (7.2),
  TOI-121.01 (5.4). (TOI-877.01, 5.8 km/s, was removed: its frames are of HD 47540.) Three are planetary in amplitude: TOI-3460.01 (79 +- 16 m/s,
  predicted 98), TOI-6564.01 (81 +- 19; independently published since the TOI list, K = 80.3 +- 2.0),
  TOI-1719.01 (169 +- 50, predicted 28; worth a look, 11 visits, jitter 77 m/s).
- One significant negative K: TOI-6074.01 (-62 +- 13 m/s; ephemeris or phase problem, or activity).
- Useful upper limits (K_up95 < predicted K): 3 of 47 (TOI-4598.01, TOI-5148.01, TOI-6564.01);
  none below half the prediction.
- nres4 forecast: 29 (no excess) / 21 (35 m/s excess) at K/sigma_K >= 3. Realised: 3 planetary-amplitude
  detections plus 4 stellar companions. The forecast counted every candidate with >= 4 exposures; most
  have their exposures on 1-2 nights (65 of 126 P TOIs fail the >= parameters + 1 visits rule), and
  the per-visit floor (17 m/s plus fitted jitter) makes exposures within a visit nearly redundant.

### Achieved per-host scatter (set C fitted hosts, exploratory)
Median fitted star jitter on top of the 17 m/s visit floor: 3 m/s at Tmag 5-8, 0 at 8-9, 48 at 9-10;
median residual rms 24 / 43 / 94 m/s.

### Files
`toi_summary.csv` (this directory): one row per sample TOI with TOI/TIC identifiers and derived
quantities only (K, sigma_K, upper limit, jitter, visits, published and predicted K, ratio, pull).
