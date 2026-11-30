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

## Results
(to follow)
