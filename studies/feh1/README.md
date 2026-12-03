# feh1: spectroscopic metallicity, Teff, logg and vsini of 10 TESS TOI hosts from archival NRES spectra (pre-registration)

Pre-registered 2026-11-30 before any stellar parameter of this study was computed (only the PHOENIX
nodes had been downloaded and the literature tables of the standards assembled). Purpose: an
[M/H] prior (and Teff, vsini) for global fits of 10 TOI hosts, calibrated on the NRES RV standards,
and compared with ExoFOP spectroscopy where it exists. Scripts and per-star products are kept with
the other NRES rescue scripts (not in this repository); this file records the method and the rules.

## Targets

| TOI | TIC | expected difficulty |
|---|---|---|
| 3460 | 39858507 | faint M companion at 3.1" (negligible) |
| 6564 | 453668803 | - |
| 1719 | 293617835 | evolved (logg ~3.3-3.7); 0.1" companion 1.7 mag fainter at 832 nm, blended |
| 4597 | 68573534 | delta Scuti, vsini ~175 km/s: [M/H] probably unmeasurable |
| 6260 | 60984804 | hot (TIC 7700 K), broad lines |
| 877 | 255704097 | ~0.4 Msun companion on a 446-d orbit: check for SB2 |
| 4416 | 79605791 | broad lines |
| 6074 | 99896567 | - |
| 585 | 190990336 | stellar-mass companion; ~500 ppm secondary eclipse, so its optical light is negligible |
| 1951 | 356590734 | stellar-mass companion; Teff disputed (TIC 5877-6529 K vs Gaia 7229 K) |

## Labels: which metallicity is which

- The model grid is PHOENIX-ACES-AGSS-COND-2011 (Husser et al. 2013), solar-scaled ([alpha/M] = 0).
  A fit of it measures an overall, solar-scaled metallicity, written **[M/H]_fit** here. It is not
  [Fe/H]. (SPC reports the same kind of quantity, [m/H].)
- Literature calibrators give **[Fe/H]_lit**. From these and [alpha/Fe]_lit we form
  **[M/H]_lit = [Fe/H]_lit + log10(0.694 x 10^[alpha/Fe]_lit + 0.306)** (Salaris et al. 1993).
- Every variant is calibrated twice: against [Fe/H]_lit and against [M/H]_lit. Both offsets and
  leave-one-out scatters are reported, and we say which is tighter.
- **The quantity handed to MIST** (solar-scaled tracks; EXOZIPPy `star.feh` / initial [Fe/H]) is the
  overall metallicity: the [M/H]-calibrated value. For a solar-scaled track [Fe/H] = [M/H], so this is
  the number to put in `star.feh`. If the [Fe/H] calibration turns out tighter, the prior is still
  stated as [M/H], converted with [alpha/Fe] = 0.00 +/- 0.05 for thin-disk stars with
  [Fe/H] > -0.3 (and the Salaris formula otherwise), the conversion error added in quadrature.

## Calibration standards

- **Sample q (primary):** the 19 quiet NRES RV standards of the nres3 study (442 E0-clean exposures).
- **Sample q+ (secondary):** q plus 7 further RV standards observed by NRES and not in q (HD 89744,
  HD 143761, HD 186427, HD 217107, HD 3651, HD 43587, HD 16160). Their RV trends are irrelevant here.
  HD 89744 (6290 K) extends the Teff range.
- **Literature values,** from catalogue files downloaded from VizieR (not from memory), in this order:
  1. Gaia FGK benchmarks (HD 103095, HD 23249, HD 146233, tau Cet): Teff and logg from Heiter et al.
     2015 (from Jofre et al. 2014 where PASTEL lacks the Heiter value), [Fe/H] from Jofre et al. 2014.
  2. Brewer et al. 2016: Teff, logg, [Fe/H]; [alpha/Fe] = mean([Mg,Si,Ca,Ti/H]) - [Fe/H].
  3. Valenti & Fischer 2005: Teff, logg, [Fe/H]; [alpha/Fe] = mean([Si,Ti/H]) - [Fe/H].
  4. PASTEL (Soubiran et al. 2016): median of entries since 2000 with all three parameters;
     [alpha/Fe] = 0 (flagged). Only HD 13421 uses this.
  - [alpha/Fe] of a benchmark star comes from Brewer if present, else Valenti & Fischer.
  - Sensitivity: the benchmark stars also present in Brewer et al. 2016 re-run with Brewer values.
- Literature vsini (Brewer, with their macroturbulence) is compared for information only.
  Valenti & Fischer vsini has no macroturbulence term and is not compared.
- Coverage: q spans Teff 4830-6080 K, logg 3.76-4.69, [Fe/H] -1.46 to +0.33. Several targets are
  hotter. **A target whose fitted Teff exceeds 6300 K is outside the calibrated range**: it is
  flagged, and 0.10 dex ([M/H]) and 100 K (Teff) are added in quadrature to its calibration error.

## Data and coadds

- **Frames.** BANZAI-NRES e92-1d, science fibre, orders 78-112, BANZAI blaze and mask.
  - Standards: the q (or q+) exposures that are E0-clean in the full2 tables. Rest-frame velocity:
    each frame's absolute E0 RV.
  - Targets: the toi1 exposure table. Rest-frame velocity: each frame's absolute PHOENIX RV
    (`v_abs_kms`), which follows orbital motion, so SB1 hosts are coadded correctly.
  - Frames flagged `low_snr`, `wrong_target`, `no_wave` or for a cache failure are dropped. `nozp`
    (no RV zero-point) is irrelevant to spectroscopy, so those frames are kept.
  - Sensitivity for TOI-585: its five `wrong_target` frames lie 9-12 km/s from the host median,
    which a stellar companion could cause. A coadd that includes them is reported as a check.
- **Wavelengths.** E1+E2 wavelengths where they exist, otherwise BANZAI's; both are vacuum.
  lambda_rest = lambda_obs (1 + z_bary) / (1 + v_abs / c).
- **Coadd, per order.**
  - Grid: uniform in ln(lambda), 1.0 km/s steps, columns 150-3950.
  - Each frame: flux / blaze, BANZAI mask, telluric mask (BANZAI-NRES telluric line list +-0.12 A,
    applied in the topocentric frame), then linear interpolation onto the grid.
  - Each frame-order is scaled to the running coadd by a quadratic in wavelength (two iterations).
  - Inverse-variance weights, which weight by S/N^2.
  - A coadd pixel is kept if its summed weight is >= 0.3 x the order median.
- **Orders.**
  - Primary: 78-104 (lambda >~ 4540 A).
  - Sensitivities: 78-112 (all) and 78-95 (red only).
  - The bluest orders are excluded from the primary in advance: they are the most crowded, have the
    lowest S/N for the cool standards, and misbehave in the RV studies.

## Model

- **Grid nodes.**
  - Teff 4600-7000 K in 100 K steps, then 7200-8200 K in 200 K steps.
  - logg 3.0-5.0 in steps of 0.5.
  - [M/H] -1.0, -0.5, 0.0, +0.5 everywhere, plus -1.5 for Teff <= 5400 K.
- **Node preparation.**
  - Vacuum wavelengths 4180-6200 A, resampled to 0.1 km/s.
  - Gaussian LSF at R = 53,000 (FWHM 5.66 km/s), then decimated to 0.5 km/s.
  - Divided by a pseudo-continuum: a cubic spline through the 97th percentile in 5 A bins. This is
    only for numerical conditioning; the per-order polynomial absorbs the rest.
- **Interpolation.** 4-point cubic Lagrange in each of Teff, logg and [M/H]. The window is shifted at
  the grid edges, and the order is reduced when fewer nodes exist. Every window node must exist.
- **Broadening.**
  - Rotation: Gray's kernel with linear limb darkening, epsilon = 0.6.
  - Convolved with a radial-tangential macroturbulence kernel: zeta_R = zeta_T = zeta, the same limb
    darkening, integrated numerically over the disk.
  - zeta from Doyle et al. 2014 at the current Teff and logg:
    zeta = 3.21 + 2.33e-3 (T - 5777) + 2.00e-6 (T - 5777)^2 - 2.00 (logg - 4.44) km/s,
    with T clipped to that relation's range [5200, 6400] K, and zeta >= 0.5 km/s.
  - **The reported vsini is the projected rotation under this zeta assumption.** It is never called
    vrot.
  - Sensitivity for stars with vsini < 10 km/s: variant A refitted with zeta x 0, 0.5 and 1.5.
- **Per order:** the model is a cubic polynomial (solved linearly at every evaluation) times the
  broadened, Doppler-shifted (free dv, common to all orders) interpolated spectrum.

## Variants

### A (primary): logg fixed

- Free: Teff, [M/H], vsini, dv. logg is fixed at the TIC v8.2 value (Gaia DR2 distance, radius and
  mass).
  - Standards: TIC v8.2 by cone search. Standards with no TIC logg (HD 23249; HD 89744 in q+)
    use their literature logg, flagged.
  - Targets: the TIC v8.2 row on ExoFOP.
- Chi^2 with the coadd variance. Pass 2 masks pixels with |normalised residual| > 5 x their robust
  (MAD) scatter from pass 1.
- **Start:** a node search over Teff (200 K steps), [M/H] nodes and vsini {2, 5, 10, 20, 40, 80, 160}
  on every 4th order.
- **Optimiser:** Nelder-Mead in (Teff, [M/H], ln vsini, dv).
- **Statistical errors:** jackknife over 7 interleaved order groups.
- **Sensitivity A':** logg updated once for the fitted Teff at fixed L and M:
  logg' = logg_TIC + 4 log10(Teff_A / Teff_TIC).

### B: all four free

As A, with logg free in [3.0, 5.0].

### C: SPC-style (Buchhave et al. 2012, 2014)

- **Normalised cross-correlation,** sum (o - <o>)(t - <t>) / (N sigma_o sigma_t), of the rest-frame
  coadd against each grid node. Lags -15 to +15 km/s in 0.5 km/s steps; the score is the peak
  height.
- **Normalisation:** each order of both the observation and the template is divided by a quadratic
  fitted to its upper envelope (iterative clipping: 1.5 sigma below, 3 sigma above, 5 iterations).
  There is no other continuum fitting.
- **vsini is a grid axis:** {0.5, 2, 4, 6, 8, 10, 13, 16, 20, 25, 30, 40, 50, 60, 80, 100, 120, 150,
  180, 220} km/s, with the same rotation x macroturbulence kernel as A and B (zeta at the node's Teff
  and logg).
- **Surface:** the peak heights on (Teff, logg, [M/H], vsini).
  - The surface is interpolated, not the spectra: a cubic spline on the rectangular sub-grid, with
    a window of Teff +-600 K around the best node of a coarse pass (200 K steps) and the [M/H] nodes
    present at every Teff in the window.
  - logg is fixed at the same TIC v8.2 prior as A (interpolated in the surface).
  - The maximum is found by Nelder-Mead from the best node.
- **Regions:**
  - **C-Mgb:** orders covering 5050-5360 A (the SPC region).
  - **C-multi:** the A orders 78-104; per-order CCFs averaged with weights equal to the number of
    valid pixels.
- **Diagnostic:** C with logg free.
- **Statistical errors:** C-multi by the same order-group jackknife; C-Mgb by a jackknife over 5
  contiguous sub-blocks of the region.

## Calibration (each variant, identical procedure)

- For a quantity X: d_i = X_fit,i - X_lit,i.
  - Offset: the mean of d over the standards.
  - Leave-one-out residual: r_i = d_i - mean_{j != i} d_j.
  - sigma_cal = rms(r_i), with a bootstrap 68% interval over stars (2000 resamples).
- Quantities:
  - [M/H]_fit vs [Fe/H]_lit and vs [M/H]_lit;
  - Teff;
  - logg (B and C-free only);
  - vsini vs Brewer (information only).
- **Pass rule (primary):** variant A, sample q, [M/H]_fit calibrated against [M/H]_lit:
  sigma_cal <= 0.15 dex. Reported alongside: the same for [Fe/H]_lit, for B and both Cs, and on q+.
  For C the scatter is set beside SPC's quoted floors (~50 K, ~0.08-0.10 dex).
- **Calibrated target value:** X_fit - offset. Error: sqrt(sigma_stat^2 + sigma_cal^2), plus the
  out-of-range term above where it applies. A constant offset only. A linear trend in Teff is
  reported as a check, not applied.

## Rules fixed in advance

- **Unmeasurable:** [M/H] is reported as not measured, with no number forced, if any of these hold:
  - fitted vsini > 100 km/s;
  - jackknife sigma_stat([M/H]) > 0.3 dex;
  - the best fit sits on a grid edge in Teff or [M/H];
  - the coadd has fewer than 2 usable frames.
- **External comparison:**
  - ExoFOP SPC values: TOI-1719 (FIES, 19 spectra, [m/H] ~ -0.10 +/- 0.08), TOI-3460 (TRES,
    +0.28 +/- 0.08).
  - "Consistent" means |ours - SPC| <= 2 sqrt(sigma_ours^2 + 0.08^2).
  - The TIC/TOI-catalogue Teff and logg are compared for all 10.
- **Recommendation per target** (A, B or C): the variant whose calibration on q is tightest in [M/H]
  wins by default. A target-specific override is allowed only for a reason written down beside it:
  rotation beyond the calibrated range, or an edge or failure flag.

## Checks

- **Interpolation, leave one node out:** mock spectra at the nodes (5800, 4.5, 0.0) and
  (6500, 4.0, -0.5), broadened to vsini 3 km/s and sampled on a real coadd grid with S/N 200 noise.
  Each is fitted with that [M/H] layer removed from the grid. The recovered offsets are an upper
  bound on the interpolation error: the spacing doubles. The standards sit off-node, so sigma_cal
  already includes the real interpolation error.
- **Alpha:** tau Cet ([alpha/Fe] = +0.19) is fitted with A on a local grid (Teff 5200-5700,
  logg 4.0-5.0, [M/H] -1.0-0.0) at [alpha/M] = 0 and at +0.2. We report Delta [M/H]_fit, i.e. the
  sensitivity to [alpha/M] = +0.2 for one typical star. (PHOENIX-ACES offers +0.2 only for
  [M/H] <= 0.)
- **SB2 / blends:**
  - Per frame, a normalised CCF against the star's A best-fit template over +-200 km/s.
  - A secondary peak > 3x the CCF noise rms, outside +-3x the primary width, is reported, with its
    velocity change between frames relative to the primary.
  - For TOI-1719, A is refitted with fixed featureless veiling of 15% (upper bound on the dilution
    bias of a companion ~1.7-2 mag fainter).
- **TESS rotation (information only; no rotation modelling):**
  - A Lomb-Scargle quick look at SPOC 2-min PDCSAP light curves, per sector.
  - A target has a usable rotation signal if the same period (within 10%), between 0.5 and 13 d,
    is found in >= 2 sectors with peak power > 0.1.
  - Recorded so that a later vsini / (2 pi R / Prot) analysis knows which targets it would help.

## Deviations from the pre-registration (recorded before any parameter was computed)

1. **Node pseudo-continuum (2026-11-30, before the grid was built).** A spline through the 97th
   percentile in 5 A bins would follow the Balmer wings (H-beta lies in order ~95) and remove them
   from the model. The observed spectrum keeps them, and the per-order cubic cannot absorb them.
   That defeats the "conditioning only" intent. Each node is instead divided by a blackbody at its
   own Teff, normalised to median 1. This is smooth and removes no spectral feature; the per-order
   cubic absorbs the remaining slope.
2. **Unmeasurable standards (2026-11-30, after the A fits and before any B or C calibration).** The
   unmeasurable rule is applied to the standards too: a standard flagged by it in a variant is left
   out of that variant's calibration. This affects HD 103095 in C: its [M/H] = -1.46 needs the
   -1.5 layer, which exists only for Teff <= 5400 K, so C's rectangular window cannot reach it.
   - A C search-window boundary is not a grid edge. Only an [M/H] edge, or Teff at the grid limits
     (4600 or 8200 K), counts as "on a grid edge".
   - No standard is flagged in A, so A's calibration is unchanged by this.
3. **Correction of a description.** Order 104 reaches ~4444 A, not ~4540 A. The primary orders are
   78-104 as registered; only the wavelength quoted beside them was wrong.

## Results (2026-11-30)

Tables in this directory:
- `targets_table.csv`: every variant per target, plus the recommended priors.
- `calibration.csv`: the leave-one-out calibration of every variant, sample and quantity.
- `standards_fits.csv`: the fit of each standard next to its literature values.

The FINDINGS entry of the same date gives the narrative.

### Calibration on sample q (19 standards; leave-one-out; 95% bootstrap interval)

| variant | [M/H]_fit - [M/H]_lit: offset, sigma_cal | sigma_cal vs [Fe/H]_lit | Teff: offset, sigma_cal |
|---|---|---|---|
| A (primary) | -0.248, 0.061 [0.038, 0.075] | 0.092 | -34 K, 111 K |
| B | -0.289, 0.102 | 0.124 | -86 K, 147 K (logg sigma 0.30) |
| C-Mgb | -0.322, 0.079 [0.035, 0.112] | 0.091 | +47 K, 69 K |
| C-multi | -0.368, 0.087 | 0.111 | -83 K, 83 K |
| C-Mgb, logg free | -0.503, 0.135 | 0.150 | -289 K, 194 K (logg offset -0.90) |
| A, orders 78-112 (sensitivity) | -0.172, 0.038 [0.026, 0.046] | 0.077 | +52 K, 59 K |

- **Pass rule (A, sigma_cal <= 0.15 dex): PASS (0.061).**
- [M/H]_lit calibrates tighter than [Fe/H]_lit in every variant.
- A shows a Teff trend of -213 +/- 29 K per 1000 K and an [M/H] trend of -0.095 +/- 0.023 dex per
  1000 K. These are reported, not applied.
- Robustness:
  - q+ (26 stars): A 0.058.
  - Benchmarks with Brewer values: A 0.056.
- Checks:
  - Leave-one-node-out interpolation: <= 0.017 dex.
  - [alpha/M] = +0.2 on tau Cet: Delta [M/H]_fit = +0.03 dex.
- **vsini** exceeds Brewer et al. 2016 by +2.0 km/s (scatter 1.3). Below ~4 km/s it is an upper
  limit.

### Targets: recommended priors

The [M/H] values below are calibrated against [M/H]_lit and are the overall metallicity, for MIST
`star.feh`.

| TOI | [M/H] | Teff (K) | vsini (km/s) | basis |
|---|---|---|---|---|
| 3460 | +0.20 +/- 0.12 | 6364 +/- 122 | 4.6 | A (hot term included); TRES SPC +0.28 +/- 0.08, consistent |
| 6564 | -0.05 +/- 0.07 | 5835 +/- 86 | 3.5 | A |
| 1719 | -0.17 +/- 0.09 | 5807 +/- 80 | 9.0 | A = -0.24 +/- 0.06, widened up to A + 15% veiling (+0.13) for the blended companion; FIES SPC -0.10 +/- 0.08, consistent |
| 4597 | not measured | 7759 +/- 154 | 153 | vsini > 100 (pre-registered rule) |
| 6260 | not measured | 7269 +/- 131 | 103 | vsini > 100 (pre-registered rule) |
| 877 | none | none | - | the NRES frames point ~90" from TOI-877, at Gaia DR3 5502795117060216192 (a ~5550 K star whose RV varies by 15 km/s), so they are not the TOI host |
| 4416 | -0.27 +/- 0.29 | 6487 +/- 150 | 19.6 | vsini beyond the calibrated range; A (-0.51) and C (-0.03) disagree; midpoint |
| 6074 | -0.04 +/- 0.07 | 5789 +/- 92 | 2.7 | A |
| 585 | -0.02 +/- 0.07 | 6080 +/- 91 | 11.8 | A (C agrees: +0.04) |
| 1951 | +0.22 +/- 0.12 | 7061 +/- 155 | 26.6 | A by rule. B (-0.06) and C-multi (-0.12) are lower, at 1.7 sigma; +0.05 +/- 0.22 would be cautious |

- The midpoint and Teff selection rules were written after the results were seen.
- No target shows a moving secondary in the CCFs.
- No target has a usable TESS rotation signal by the registered rule.
