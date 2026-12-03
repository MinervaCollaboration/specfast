# bluew2: principled treatment of the blue orders, and an orbit-aware wrong-target test (pre-registration)

Pre-registered 2026-11-30 before anything was computed. Inputs: the toi1 block velocities (standards:
the full2 inferred-template blocks of sample q; TOI hosts: the toi1 PHOENIX blocks), toi1 E3, era cells
and flags. No new data.

## Variants (exposure RV = 4-sigma-clipped weighted mean of star-centred block velocities, as toi1)
- **W (baseline):** toi1, orders >= 96 down-weighted by 0.25 in variance.
- **F (additive floor):** block variance sigma_b^2 + n_o sigma_sys(lambda_o)^2, n_o = blocks of order o in
  the exposure, so each order's combined variance gains sigma_sys(lambda_o)^2. sigma_sys from the
  standards: per exposure and order, d = v_order - v_ref, v_ref = weighted mean of the red orders
  (78-95) other than o; sigma_sys^2(o) = clipped mean of d^2 - sigma_order^2 - sigma_ref^2 (5-sigma
  clip, 3 passes; floored at 1 m^2/s^2); smooth function ln sigma_sys^2 = a + b x + c x^2,
  x = (lambda_o - 5000 A)/1000 A, least squares over orders. **F_site:** the same per site.
- **H (hour-angle term + floor):** per site and wavelength bin (orders 78-84, 85-90, 91-95, 96-103,
  104-112), d = beta_{site,bin} HA (HA in hours at the exposure midpoint, from header RA and site
  longitude), least squares; block velocities corrected by -beta HA; then a residual floor as F
  fitted on the corrected d. (Only the chromatic part of the HA term is identifiable this way; an
  achromatic part, e.g. ELP's, is not corrected.)
- All parameters fitted leave-one-star-out on sample q (19 stars) for the q evaluation; on all 19
  standards for the TOI hosts.

## Evaluation
1. **Primary (bright FGK, non-inferiority):** sample q night-to-night rms with held-out parameters,
   era-cell zero-points refitted in sample (toi1 cells, E3), paired difference V - W with a 7-day
   night-block bootstrap (500). Also split by S/N tertile and by Teff (< 5300, 5300-6200, > 6200 K;
   literature values).
2. **Faint and hot stars (set C, published orbits):** per host, toi1 usable frames, all NEA planets with
   published K subtracted (Keplerian), one offset per offset group (all zero-point cells together,
   each no-zero-point cell separately), visit means; per-host robust visit scatter
   s = 1.4826 MAD of visit residuals (hosts with >= 4 visits). Hosts split by TOI-catalogue Teff
   (< 5300, 5300-6200, > 6200 K) and by median S/N tertile. Statistic: mean over hosts of
   ln(s_V / s_W) with a 2000-sample host bootstrap CI, for the target group "faint or hot" (lowest S/N
   tertile or Teff > 6200 K) and for "bright FGK" (others).
3. **Set-C validation** rerun with each variant (toi1 fit, statistic and pass rule).
4. **Per-order RV information** (sum over blocks of 1/sigma_b^2, per order, as a fraction of the
   exposure total) by Teff bin, for standards and TOI hosts.

**Decision rule.** A variant wins if all hold: (i) q: rms_V - rms_W <= +0.5 m/s and the CI upper bound
<= +1.0 m/s; (ii) faint-or-hot set-C group: mean ln(s_V/s_W) < 0 with the 95% CI upper bound < 0;
(iii) bright-FGK set-C group: CI upper bound of mean ln(s_V/s_W) <= +0.05; (iv) set-C validation PASS.
If several win, the one with the lowest faint-or-hot statistic. Otherwise W stays.

## Wrong-target test (bug fix)
toi1 flagged a frame when its PHOENIX absolute RV was > 10 km/s from the NEA systemic RV or the host
median, which flags the orbit extremes of km/s binaries (TOI-585.01: 5 of 10 frames; TOI-1951.01: 1 of 8).
New frame rule:
- Per host, fit the absolute RVs with M0 (a constant: the median) and with M1 (constant + circular
  K at each TOI ephemeris, robust: 3 passes excluding |residual| > 10 km/s). Use M1 if K > 3 km/s and it
  halves the robust scatter of v_abs; otherwise M0.
- Flag a frame if |v_abs - model| > 10 km/s, or v_abs is missing, or its template-match contrast is
  below 0.3 x the host median (different spectrum).
- Host rule unchanged: the host median v_abs > 10 km/s from the NEA systemic RV, or > 50% of frames
  flagged.
- Check: TOI-260 and the 7 set-P hosts flagged by toi1 must stay flagged; report frames recovered and
  newly flagged.

## Deliverable
If a variant wins: per-exposure RVs (toi1 format) for TOI-3460, 6564, 1719, 4597, 6260, 877, 4416, 6074,
585 and 1951 in a new file, with the winning variant and the fixed wrong-target flags. If none wins:
the same file with W and the fixed flags, labelled as such.

## Deviations

**D1 (wrong-target rule; before any blue-weight variant was computed).** The pre-registered rule
failed its own check: with M1 allowed on as few as 3 frames, a circular orbit fitted any scatter and 4 of
the 7 set-P wrong-target hosts lost their flag; the contrast criterion newly flagged ~90 frames whose
absolute RVs agree with their host (contrast tracks S/N, not identity). Revised: M1 only with >= 4
visits and >= n_par + 3 frames, contrast criterion dropped. Result: all 11 toi1 wrong-target hosts stay
flagged (incl. TOI-260 and the 7 set-P hosts); TOI-585.01 0 of 10 frames flagged (toi1: 5),
TOI-1951.01 0 of 8 (toi1: 1); 32 frames recovered and 4 newly flagged overall.

## Results (2026-11-30)

**Verdict: no variant wins; W (fixed weight 0.25) stays.** Every variant fails criterion (i) on its CI
upper bound, and none improves the faint-or-hot set-C group (criterion ii); the improvement, where any,
is on bright stars, the opposite of the hypothesis.

| | q night-to-night (held out) | minus W [95%] | set-C faint-or-hot ln(s/s_W) [95%] | set-C bright FGK ln(s/s_W) [95%] | set-C K/K_pub | pull rms | validation |
|---|---|---|---|---|---|---|---|
| W | 18.47 [12.84, 20.04] | | | | 0.984 [0.960, 1.195] | 1.00 | PASS |
| F | 18.54 | +0.06 [-0.75, +1.22] | +0.084 [-0.094, +0.268] | -0.140 [-0.312, +0.021] | 0.999 [0.941, 1.218] | 0.95 | PASS |
| Fs | 18.53 | +0.06 [-0.78, +1.29] | +0.061 [-0.108, +0.251] | -0.082 [-0.241, +0.074] | 0.995 [0.934, 1.220] | 0.94 | PASS |
| H | 18.78 | +0.30 [-0.57, +1.17] | +0.105 [-0.075, +0.305] | -0.181 [-0.366, -0.015] | 1.003 [0.939, 1.234] | 0.96 | PASS |

(Set-C groups: 33 hosts with published orbits and >= 4 visits; 17 faint-or-hot, 16 bright FGK.)

- **Sample q splits** (W / F / Fs / H, m/s): S/N high 18.1 / 17.5 / 17.2 / 18.1; mid 16.9 / 15.5 / 15.4 /
  15.5; low 20.3 / 22.0 / 22.3 / 22.2. Teff < 5300: 18.9 / 18.3 / 18.2 / 18.6; 5300-6200: 18.2 / 18.7 /
  18.7 / 18.9 (no standard is hotter than 6200 K).
- **Set-C visit scatter** (median per host, W / F / Fs / H): Teff < 5300 34 / 29 / 28 / 32; 5300-6200
  22 / 22 / 21 / 22; > 6200 96 / 92 / 93 / 96; S/N low 52 / 69 / 69 / 73; mid 53 / 49 / 48 / 48;
  high 21 / 22 / 21 / 22.
- **The fitted floor is large everywhere:** sigma_sys(lambda) 33-46 m/s at 5100-5900 A, 79 m/s at
  4500 A, 144 m/s at 4250 A (per order 17-58 m/s in the red, 39-142 m/s in the blue). Measured on the
  standards' inferred-template order velocities against the red orders, it contains template and
  telluric order noise as well as the HA drift. Applied as an additive floor it nearly equalises the
  order weights: it helps where photon noise is small and costs the low-S/N stars, the reverse of the
  intended effect.
- **H:** fitted chromatic HA slopes (relative to the red orders, m/s per hour, bins red to blue):
  CPT +5.1, +0.3, -3.4, -4.2, -9.3; ELP +4.1, +0.3, -3.8, -4.7, -11.6; LSC ~0; TLV -1.8, -0.5, +1.7,
  +5.4, +12.6. The CPT and TLV signs disagree with nres5, which found both positive in the blue; the
  hour-angle convention here (header RA, mean sidereal time) was not cross-checked against nres5's, so
  H is reported as-is. H gives no held-out gain on q.
- **Blue share of the photon RV information** (orders >= 96, PHOENIX blocks of the TOI hosts, median
  per host): Teff < 5300 0.37, 5300-6200 0.38, > 6200 0.40 (16-84%: 0.32-0.49). The blue does not carry
  most of the information even for the hot hosts here; per-order values are in the results directory (outside the repo).

**Wrong-target fix** (D1 rule): all 11 toi1 wrong-target hosts stay flagged (TOI-260 by its systemic
RV, the 7 set-P hosts); 32 frames recovered, 4 newly flagged. TOI-585.01: 0 of 10 frames flagged
(toi1: 5); K 14271 +- 41 m/s on 10 frames (toi1: 14486 +- 55 on 5). TOI-1951.01: 0 of 8 (toi1: 1);
K 10677 +- 802 (toi1: 10816 +- 1265). With W and the fixed flags the set-C validation still passes
(0.984 [0.960, 1.195], pull rms 1.00).

**Deliverable:** no variant won, so the per-exposure file (outside the repo) holds the 10 requested TOIs
(131 frames, 121 usable) with W and the fixed wrong-target flags, labelled in a `variant` column.
