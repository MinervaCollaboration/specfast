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
