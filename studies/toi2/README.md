# toi2: gamma + K vetting fits for set P (and C), and a site/era-cell confounding diagnostic (pre-registration)

Pre-registered 2026-11-30 before any K of this study was computed. Inputs are the toi1 per-exposure
RVs (unchanged; no new data). Scripts: vet2 (fits), zpunc2 (standards), val2 (summaries).

## Requested fit (model A, primary)
- Every set-P TOI (PC/APC, hosts not in set C, >= 4 frames) with >= 2 usable visits: the 46 that toi1
  marked insufficient and the 52 it fitted (same fit for a consistent table). 19 have one visit and get
  no K. Set C is refitted the same way (3).
- Ephemeris fixed at the TESS (TOI catalogue) period and epoch; circular:
  rv = gamma + K (-sin(2 pi (t - Tc) / P)). The host's other published planets are subtracted (as toi1).
- Noise fixed at the toi1 model, no jitter fitted: per visit (host, site, local night)
  C = diag(sigma_i^2 + 7^2) + 17^2 J. toi1 exposure-level robust clipping.
- Only gamma and K are fitted: when a host's frames fall in more than one offset group (all
  zero-point cells together, or a cell without a standards zero-point), the group with the most visits
  is kept and the others' frames are dropped (counted).
- Multi-TOI hosts: joint gamma + one K per TOI when visits >= 1 + number of TOIs and all pairwise K
  correlations are below 0.9 in absolute value; otherwise each TOI alone with the others at K = 0
  (column `multi`).
- Reported: K, sigma_K, K/sigma_K, K_up95 (95th percentile of N(K, sigma_K) truncated at 0), K_pred,
  phase leverage (sd and range of s_v = sin(2 pi (t_v - Tc) / P) over visits) and flags degen_node (all
  |s_v| < 0.3) and degen_same (range of s_v < 0.5).
- Detection: K/sigma_K >= 3. Useful upper limit: K_up95 < K_pred.

## Caution recorded in advance
With 2 visits a gamma + K fit has no residual degree of freedom, so the per-visit noise cannot be
checked from the data. toi1 found a median fitted jitter of 48 m/s on top of the 17 m/s floor for
set-C hosts at Tmag 9-10 (0-3 m/s for brighter hosts), so model A will understate sigma_K for faint or
active stars. Model J is the check.

## Checks (not primary)
- J: model A with per-visit variance 17^2 + J^2, J = 0 for Tmag < 9 and 48 m/s for Tmag >= 9.
- Z: model A plus a zero-point random effect sigma_zp^2 shared by frames of the same era cell.
  sigma_zp from the standards (leave-one-star-out cross-cell excess, computed before any K):
  19.5 m/s [11.7, 27.9]; formal zero-point errors median 20.9 m/s; within-cell visit scatter of the
  standards 15.9 m/s. toi1 treated the zero-points as exact.
- B (confounding): model A plus a free offset per era cell (site|fibre|era) over all the host's
  frames. Within-cell information fraction f_within = sigma_K(A)^2 / sigma_K(B)^2 (0 if B cannot be
  estimated, i.e. no cell has two visits at different phases). A detection is "confounded" if
  |K_B/sigma_B| < 2 or B cannot be estimated; "vanish_J" / "vanish_Z" likewise for J and Z.
- Set C: the toi1 validation statistic and pass rule (weighted K/K_pub CI contains 1 with half-width
  <= 0.15, pull rms in [0.75, 1.5]) with models A and Z. Eccentric planets are fitted circular here,
  which biases their K low.

## Results (2026-11-30)

### Standards: cross-cell zero-point uncertainty
Leave-one-star-out cross-cell excess sigma_zp = 19.5 m/s [11.7, 27.9] (138 star-cell pairs, 19 stars);
formal zero-point errors median 20.9 m/s (max 28.3), because most of the 46 cells hold 1-3 standards;
within-cell visit scatter 15.9 m/s. toi1 treated the zero-points as exact, so its sigma_K is too small
wherever K rests on comparing cells.

### Set C check: FAIL
- Model A (58 CP/KP planets on 47 hosts): weighted K/K_pub 0.899 [0.674, 0.987]; pull rms 1.99
  [1.35, 2.61] (robust 1.05); 5 pulls beyond 3. Model Z: 0.912 [0.715, 0.987], pull rms 1.84.
  toi1 (REML jitter, published e, NEA ephemeris, free offsets): 0.985 [0.963, 1.199], pull rms 1.00.
- The five beyond 3: AU Mic b (toi1 jitter 188 m/s), TOI-677 b (e = 0.46 fitted circular; 72 vs 113),
  KELT-9 b (2 visits, same phase), TOI-4603 b (e = 0.32, 2 visits), TOI-4599.02 (fitted with its
  sibling fixed at 0).
- Exploratory, not pre-registered: model J 1.79; circular planets only 1.94; without AU Mic and KELT-9
  1.63. The fixed-noise gamma + K fit understates sigma_K by about a factor 1.6-2 for these hosts, and
  the robust pull (1.0-1.3) says the core is right and the tail is not.

### Set P (model A)

**Correction (match2, 2026-11-30):** TOI-877.01, 6066.01, 3052.01 and 3063.01 were fitted on frames
of other stars (HD 47540, the TOI-6065 host, HD 106906 and the Be star QY Car); with the header-pointing
match (`studies/match2/README.md`) they have no data. The counts and lists below are corrected; the
corrected table is `studies/match2/vet_table.csv`. Set C is unchanged.

- 126 TOIs: 89 fitted (1 on a wrong-target host, excluded: 88), 23 with one visit, 11 no data, 3 no period
  (corrected from 93 / 24 / 6). 39 of the fitted were insufficient in toi1 (median sigma_K 70 m/s; 28 for the 49 already fitted).
- K/sigma_K >= 3: 15 (8 with |K| < 1 km/s; corrected from 16, TOI-877.01 removed). New among the previously insufficient: 3, all km/s:
  TOI-1784.01 (17.6 km/s), TOI-4597.01 (2.6 km/s, 2 visits), TOI-6260.01 (4.7 km/s, 2 visits in 2
  cells, confounded).
- Planetary-amplitude detections (all were fitted in toi1): TOI-2463.01 (817 +- 59), TOI-4494.01
  (600 +- 44, sign flips with free cell offsets: -557 +- 59), TOI-5099.01 (311 +- 59, predicted 6.6),
  TOI-1719.01 (152 +- 26), TOI-3460.01 (79 +- 15), TOI-831.01 (94 +- 22, confounded),
  TOI-6564.01 (81 +- 19), TOI-1302.01 (169 +- 48).
- K/sigma_K <= -3: 6 (3 new: TOI-4361.01, 5088.01, 6062.01; corrected from 7, TOI-3063.01 removed: its
  frames are QY Car).
- K_up95 < K_pred: 3 of 85 (TOI-4598.01, 5148.01, 6564.01), none new; TOI-4598.01's limit comes with a
  significant negative K (-59 +- 18), so it is not a clean limit.
- Given the set-C pull rms of ~2, only K/sigma_K >= 6 is safe under model A: 7 TOIs, all with K >= 600
  m/s (TOI-585.01, 1951.01, 121.01, 4416.01, 1784.01, 2463.01, 4494.01; corrected from 8, TOI-877.01 removed).
- Geometry: degen_same 12 (10 new; corrected from 13 / 11), degen_node 1. Multi-TOI hosts: 4 joint, 4 separate.

### Confounding (model B, free offset per era cell)
Detections (|K/sigma_K| >= 3 in A) whose significance vanishes with free cell offsets: TOI-6260.01,
TOI-831.01 (positive), TOI-6062.01, TOI-4361.01, TOI-5088.01, TOI-6074.01 (negative). TOI-6074.01:
-61.7 +- 13.2 in A, -3.2 sigma with the zero-point random effect, unconstrained in B (f_within 0):
entirely a cross-cell comparison, as suspected. TOI-4494.01 keeps significance but changes sign.
f_within is computed against model A, which may drop frames, so it can exceed 1 (3 cases).

### Files
`vet_table.csv` (this directory): every set-C and set-P TOI, TOI/TIC identifiers and derived quantities only.
