# NRES nres7: where the star sits on the fibre, from the archived guider images (pre-registration)

Written 2026-11-29, before any guider frame was measured and before any offset was compared with a
radial velocity. The commit that adds this text to specfast (branch `nres7`, `studies/nres7/README.md`)
is the time stamp. Everything below the line "Results" is added afterwards; the text above it is not
edited after the fits (corrections are appended and marked post-registration).

Sample q throughout: 442 exposures, 19 quiet stars (V 3.5-6.5), 249 requests, E1+E2+E3, era `all`
zero-points (nres3-nres6). Scripts: `rescue/v7/`. Outputs here.

## Why

nres3 found that the ~17 m/s achromatic per-visit term behaves like a pure image shift on the detector
(block response by segment 1.59 against 1.61 for a pure translation; no line-shape change), is not
shared between stars on a night, and is not predicted by the guider tables' statistics. Those tables
report the guider's error against its own reference point, not where the star is relative to the
fibre. nres6 found the blue-only HA term antisymmetric about the meridian (pointing-dependent
geometry). Neither test measured where the star sits on the science fibre face. The guider images do:
the fibre hole in the guider mirror shows as a dark octagon (~10 px) at the nominal fibre position
(header CRPIX1/2) in sky-lit frames and inside an unsaturated star image.

## Data and measurement (developed without RVs; frozen before the tests)

- Guider frames: archive `configuration_type=GUIDE`, raw, every frame of each q request (acquisition
  included), into `agu/<REQNUM>/`. Coverage logged per site and year.
- Per frame: header AGSTATE, exposure, UTSTART, CRPIX, WCS (CD matrix) and AGCAM;
  - **fibre-hole centre** from frames where it is visible (sky-lit frames, and the dark spot inside an
    unsaturated star image), fitted with a blurred-disc template; CRPIX stability per unit (site x
    guider camera) and era is established from these, and the hole position adopted per frame is the
    measured unit/era hole centre (CRPIX plus the unit/era median hole-minus-CRPIX offset) unless the
    hole is measured in that frame;
  - **star centre** from the point symmetry of the PSF wings: the centre minimizing the squared
    difference between the image and its 180-degree rotation (variance-stabilized), with saturated
    pixels, the fibre hole and their point reflections masked. This uses only unsaturated wing and
    spike pixels, so it works for saturated stars;
  - **star flux** = background-subtracted counts in a large aperture (saturated pixels flagged and
    counted; saturation fraction recorded), and wing flux in an annulus that is unsaturated.
- Per spectrum exposure (frames with UTSTART inside DATE-OBS..DATE-OBS+EXPTIME, plus partial overlap
  weighted by overlap time): flux-weighted mean star-minus-hole offset d = (dx, dy) in arcsec on the
  guider axes, its scatter, the fraction of frames GUIDING, the saturation fraction, the number of
  measured frames. Valid exposure: >= 3 frames with a star centre. Offsets also projected on the sky
  (east, north) with the frame WCS, and on the parallactic direction (d_par, toward the zenith) and
  across it (d_perp).
- The dispersion direction on the fibre face cannot be mapped from the archive, so the primary model
  keeps guider x/y and fits a 2-vector per unit.
- The measurement code and its per-exposure output (`offsets7.csv`) are frozen, and the file's
  sha256 committed, before step "Tests" is run.

## Primary test (P): does the visit residual follow the star-minus-fibre offset?

**Response.** The exposure residual `resid` of `berv3.prep` (achromatic, E1+E2+E3, era `all`
zero-points in sample), visit = (star, site, night) mean, star-centred, as in nres6 Test B'.
**Regressor.** The visit mean of the exposures' flux-weighted mean offset d = (dx, dy) (arcsec, guider
axes), centred within star (as in Test B').
**Model (H_off).** r_visit = a_u . d_visit, with a fixed coefficient 2-vector a_u per unit. Primary
unit = site (each NRES unit was fed by one telescope in this sample). Secondary: unit = site x guider
camera (only cells with >= 10 training visits; else the site vector).
**Scoring.** Held out, 2-fold over stars, 50 random splits; night-to-night rms of the held-out visit
residual (re-centred per star), Delta vs no term; 95% CI from 1000 night-block bootstrap resamples
(7-day blocks, as in nres6); placebo = offsets permuted among visits within site (20 permutations x
10 splits). Visits without a valid offset get the no-term prediction (0) and are kept in the score;
the score is also reported on the visits with offsets only.
**Hit rule (fixed now).**
- **HIT** if the held-out Delta CI lies entirely below 0 AND Delta is below the placebo 2.5
  percentile.
- **Explains the term** if HIT AND the held-out variance explained, sqrt(rms0^2 - rms_heldout^2), is
  >= 8.5 m/s (half the 17 m/s term in amplitude, a quarter of its variance) on the visits with offsets.
- **Not supported** otherwise. A null result is reported with the bound implied by the fitted
  coefficients and the measured offset scatter.
**Physical scale (for interpretation, not the rule).** Without scrambling a shift of one fibre
diameter moves the line by about one resolution element (~2.2 km/s per arcsec); with a scrambling
gain G the coefficient is ~2200/G m/s per arcsec. A 17 m/s term from offsets of rms s arcsec needs
|a| ~ 17/s m/s per arcsec (e.g. 57 at 0.3", i.e. G ~ 40).
Also reported (not part of the rule): exposure-level within-visit version (exposure residual minus
visit mean against offset minus visit mean); offset scatter and guiding fraction against |residual|;
per-site fitted vectors with bootstrap CIs and their stability between eras.

## Secondary test (S): the blue-only HA term

**Response.** The nres6 chromatic index C (blue < 500 nm minus 530-600 nm, two-way centred per star and
era cell; `nres6/testA6_index.csv`), exposure level.
**H_off-chrom.** The blue-only meridian-antisymmetric term is the star's position on the fibre along
the parallactic angle: C = b_u d_par (+ c_u d_perp), per site.
**Predictions under H_off-chrom.**
1. d_par (two-way centred) changes sign across the meridian like the HA term (west minus east at
   matched airmass of the same sign as C's at CPT, ELP).
2. Held-out (2-fold over stars x 50, per site) C on (d_par, d_perp) beats no term and its placebo
   (same rule as P: CI below 0 and below the placebo 2.5 percentile).
3. Adding d_par to the nres6 airmass-matched discriminator (west indicator + linear secz1) reduces
   the CPT+TLV pooled west-minus-east coefficient (+16.5 m/s in nres6) by >= 50%.
**Verdict.** Supported if 2 and 3 hold; not supported if 2 fails. Also reported: C on guider (dx, dy)
per site held out.

## Flux-weighted midpoint (exposure-meter substitute)

- Flux into the fibre per guider frame: (W1) the star flux measured in the frame (total counts, wing
  flux where the core saturates); (W2) W1 x the coupling of a Gaussian PSF (FWHM from the frame,
  exposure median if not measured) into a 2.6" disc at the measured star-minus-hole offset. W2 is
  primary if the FWHM and offsets are measurable for most frames, else W1; the README states which.
- Per exposure: flux-weighted barycentric velocity over the frames' mid-times (each frame weighted by
  its flux times its overlap with the exposure) minus the barycentric velocity at the geometric
  midpoint, both computed with the same code (astropy, site coordinates, header RA/Dec); the
  difference is the correction to the RV.
- Prediction: rms of the correction <= 1-2 m/s for 60-1200 s exposures (rates of a few cm/s per s,
  midpoint shifts of tens of seconds). Applied with coefficient 1 (no fitted parameter): Delta
  night-to-night and Delta within-night rms with night-block bootstrap CIs; also the predicted ->
  observed slope of the within-night residual on the correction.

## Measurement freeze and deviation D1 (added before any offset-vs-RV statistic)

Written after all 18,697 guider frames were measured and before `test7.py` read a radial velocity.
Frozen per-exposure file `offsets7.csv`, sha256 `102ad8c796510885ff49953045e57f2cdd3dc46196b0ff62ef0f9207b5294612`.

**D1: which hole position defines the offset.** Measuring the frames showed:
- The hole can be fitted precisely only in sky-lit frames without a star nearby (usually the first
  acquisition frame of a request): radius 6.37 px (16-84% 6.29-6.45), centre error 0.04 px, repeatable within a
  request to 0.06-0.10 px. 124 frames in 73 requests.
- Two other estimates are biased. A fit to a star frame, using the point-reflected star image as the expectation,
  is pulled 0.5-1.5 px away from the star relative to the sky-lit fit of the same request. The unsaturated "island"
  that the hole leaves inside a saturated stellar core has a centroid pulled against the star's offset
  (island minus hole correlates -0.5 to -0.7 with star minus hole).
- The hole is not fixed relative to CRPIX. Between requests on the same CRPIX setting it moves by 0.3-0.4 px
  (rms) at CPT, and by up to 3 px (sd) at TLV and LSC. CRPIX itself was reset 1-7 times per guider camera.
  Fallbacks (CRPIX-setting or unit median hole) therefore do not locate the fibre for a given request.
- An RV-independent check confirms this: the spectrum count rate (ln SNR^2/EXPTIME, star-centred) drops with
  |star - hole| when the hole is the request's own sky-lit fit (Spearman -0.42; median -0.66, i.e. ~half the
  flux, beyond 2"). It barely tracks the offset when the hole is a fallback (-0.13 for the CRPIX-setting median,
  +0.30 for the unit median). See `throughput7.txt`.
- The star-minus-island offset tracks the star-minus-hole offset closely where both exist (r = 0.94 / 0.96 in
  x / y, 57 exposures): the island bias scales the offset but does not scramble it.

So the **primary offset** is star minus the request's sky-lit hole (138 exposures). Otherwise it is star minus
island, mapped onto that scale with a per-axis linear fit on the 57 overlap exposures (x = 0.722 x_isl - 0.08",
y = 0.802 y_isl + 0.08"; 92 exposures). Otherwise there is no offset (212 exposures). Sensitivity runs:
request-level hole only; the definition as written (all fallbacks, 354 exposures); star minus island only.
d_par and d_perp use the primary offset. Everything else in the plan is unchanged.

**Flux weights.** 98% of frames are saturated and the FWHM cannot be measured (no frame-level FWHM for the
median exposure). By the rule above, **W1 (star flux) is primary**. The flux is measured in three fixed 5-px
rings outside every saturated ring of the exposure's frames. W2 uses a fixed 2" FWHM and is reported only as a
variant.

**Coverage.** Guider frames overlap 356 of 442 exposures; 354 are valid (>= 3 frames with a star centre). None
exist for ELP after 2022, TLV after early 2023, or any site in 2025.

## Results

(appended after the measurement is frozen and the tests are run)

Run 2026-11-29 after the freeze commit. Scripts `rescue/v7/` (aguget7, meas7, run7, expo7, bary7, test7,
ledger7). Outputs: `expo7.txt` (measurement and coverage), `throughput7.txt`, `test7.txt` (all tests),
`test7_P.csv`, `test7_S.csv`, `test7_M*.csv`, `offsets7.csv`, `frames7_all.csv`, `holes7*.csv`,
`ledger_rows.csv` (`nr8_`). Guider frames: `agu/<REQNUM>/` (18,697 frames, 29 GB, 192 of 249 requests; 57
requests, all from 2023-2025, have none; kept).

### Measurement

- 18,697 frames, 0 download failures. 98.9% have saturated pixels (V 3.5-6.5 on an unfiltered guider). AGSTATE:
  GUIDING_CLOSED_LOOP 89%, GUIDE_SOURCE_LOST_TEMP 3%, acquisition states 7%. Median 30 frames per exposure, 68%
  time coverage.
- Star centre from point symmetry of the unsaturated wings: frame-to-frame scatter within an exposure 0.22" / 0.25"
  (x / y). The PSF is not point-symmetric at large radius: fits restricted to the outer wings (> rsat + 20 px)
  differ from the full fit by up to 2 px. The fit is dominated by the ring just outside the saturated core, so a
  star centre here means the centre of the inner wings.
- Hole: see D1. The hole wanders relative to CRPIX: 0.3-0.4 px rms between requests on 1-10 night spacings at CPT,
  and several px at TLV/LSC. Offsets (primary, 230 exposures): |d| median 0.66" (16-84%: 0.27-1.52"); 13% beyond
  2". Within-star sd 0.50" (x), 0.91" (y). Per site: |d| median CPT 0.64, ELP 1.01, LSC 0.43, TLV 1.00".
- Throughput: the spectrum count rate is flat for |d| < 2" and drops by ~half beyond (request-level holes).
- Coverage of primary offsets: 127 of 250 visits (CPT 37/47, ELP 14/54, LSC 39/70, TLV 37/79).

### P (primary): visit residual vs offset - NOT SUPPORTED

Held out (2-fold over stars x50), night-to-night rms (m/s), Delta [95%], placebo median (2.5 pct):

| model | all 250 visits | 127 visits with offsets | placebo |
|---|---|---|---|
| **primary (dx, dy) per site** | 21.23 -> 21.95, **+0.73 [+0.05, +1.54]** | 22.16 -> 23.40, +1.24 [+0.01, +2.88] | +1.66 (+0.86) |
| (dx, dy) per site x guider camera | +0.82 [+0.11, +1.72] | +1.41 [+0.12, +3.20] | +1.30 (+0.49) |
| request-level hole only | +0.53 [-0.14, +1.37] | +0.89 [-0.39, +2.63] | +0.96 (+0.30) |
| star minus island | +0.45 [-0.17, +1.11] | +0.75 [-0.39, +2.01] | +1.90 (+0.64) |
| sky (east, north) | +1.56 [+0.61, +2.58] | +2.78 [+1.10, +4.65] | +1.48 (+0.25) |
| (d_par, d_perp) | +0.81 [+0.04, +1.68] | +1.52 [+0.14, +3.24] | +1.43 (+0.68) |
| as written (all hole fallbacks, 354 exp.) | +57.9 (outlier-driven blow-up) | +7.2 [-0.3, +21.9] | +3.67 (+0.41) |
| offset scatter (sd x, sd y) | +0.86 [+0.17, +1.84] | +0.48 [-0.16, +1.19] | +1.24 (+0.09) |

- No variant beats no term, and none is better than its placebo by the rule. Under the pre-registered rule the
  verdict is **not supported** (variance explained held out: none).
- In sample (within-star centred, per site, 95% night-block CIs), with rms(a.d) and its 95% upper bound:
  - CPT a = (-2.2 [-12, +7], +3.3 [-2, +15]) m/s/", rms 2.4 (< 10.8).
  - LSC (+11.8 [0, +24], -4.6 [-11, +4]), rms 4.0 (< 8.3).
  - TLV (+4.1 [-6, +13], -6.0 [-11, +5]), rms 7.4 (< 12.8).
  - ELP (+44.8 [+20, +101], +6.4 [-13, +39]), rms 21.8 (< 58). This rests on 14 visits (Spearman with dx +0.71)
    and does not survive holding out. It is exploratory and should be rechecked when more ELP offsets exist.
- Within a visit, the residual on the offset is consistent with 0 at every site. Within-visit offsets change by
  only 0.03-0.09", so this test has little power.
- |residual| vs |offset|: Spearman +0.12. vs guiding / saturation / lost fractions: |rho| <= 0.12.
- Bound: at CPT, LSC and TLV, star position on the fibre contributes <= 8-13 m/s (95%, in sample) and nothing
  measurable held out. Physically, the fitted slopes (|a| <~ 10-25 m/s per arcsec) mean a scrambling gain of
  >~ 100 on 2.2 km/s per arcsec, against ~40 needed for 17 m/s from these offsets.

### S: blue-only HA term vs the offset along the parallactic angle - NOT SUPPORTED

- Prediction 1 **holds**: d_par is antisymmetric about the meridian at matched airmass. West minus east:
  CPT +0.72" [+0.36, +1.16], ELP +2.5" [+1.0, +4.3], TLV +0.88" [+0.11, +1.60], LSC +0.20" [-0.07, +0.54]. The star
  sits further toward the zenith on the fibre-hole after the meridian, at the three sites with the HA term and not
  at LSC.
- Prediction 3 **fails**: adding d_par changes the CPT+TLV pooled west-minus-east of C from +22.5 [+10.8, +34.9] to
  +21.0 [+6.4, +35.9] m/s (7%; >= 50% required). The d_par coefficient of C is -8.8 [-16.6, +6.1] m/s per arcsec at
  CPT and consistent with 0 elsewhere.
- Prediction 2 **fails**: held out, C on (d_par, d_perp) gives +1.80 [-0.97, +4.22], on d_par +3.71, on (dx, dy)
  -0.02 [-3.09, +2.79], against placebo medians of +0.25 to +0.58. The linear-HA control also fails on this
  230-exposure subset (+4.76), so S2 has little power here.
- So the pointing-dependent feed offset along q is real, but it does not carry the blue-only term.

### M: flux-weighted midpoint (W1 primary, star flux; no fitted parameter)

- Correction (flux-weighted v_bary minus header-midpoint v_bary): rms 0.37 m/s over 354 exposures; median |.| 0.05;
  95th percentile 0.54; max 3.0 m/s. Flux-weighted midpoint shift rms 16.6 s. W2 (Gaussian coupling, fixed 2"
  FWHM): rms 0.45.
- Applied: night to night 21.229 -> 21.219 (-0.011 [-0.027, +0.004]); within night 6.765 -> 6.739 (-0.026
  [-0.053, +0.014]). Predicted -> observed within-visit slope +1.9 [-0.9, +4.9], consistent with 1 and
  uninformative. As expected: a sub-m/s term, not detectable against 7-21 m/s. It is worth applying for
  completeness (it cannot hurt at this level) but it is not a lever.

### Caveats

- Saturation: 99% of frames are saturated; centres come from the wings, and the PSF wings are not point-symmetric
  at the 1-2 px level. A constant bias drops out (within-star centring, era cells); one that varies with seeing or
  saturation radius does not.
- The hole is visible only in sky-lit acquisition frames (73 requests) or as an island in the saturated core. Where
  neither exists (212 exposures, including all of ELP 2022), no offset is used. ELP has 14 visits with offsets.
- The hole is ~6.4 px (3.1") in radius, larger than a 2.6" fibre. Coupling stays flat for |d| < 2". Whether the
  fibre is centred in the hole cannot be checked from the archive.
- d_par uses the frame WCS orientation; ROTSKYPA is fixed per configuration.
