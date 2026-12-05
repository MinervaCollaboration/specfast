# NEID Sun and tau Ceti: p-modes, the daily RV trend, and RV vs colour

Pre-registration, written 2026-12-05 before any statistic below was
computed. Up to now only the metadata has been examined: counts,
cadence, exposure times and pipeline versions.

## Why

- The solar floor study (neidfloor, FINDINGS 2026-12-03) removed a
  straight line in time from each day's noon block before binning. That
  isolates within-day noise, but a per-day line absorbs real signal, and
  nobody has asked where the line comes from.
- An RV-versus-wavelength slope was fitted per solar exposure in
  November and never analysed.
- tau Ceti has a ~0.4 m/s within-night signal common to all orders that
  could come from the star or the instrument.

Three parts, each with one primary statistic and a decision rule fixed
here. Part P runs first.

## Data

- **Solar DRP:** CCFRVMOD from the NEID public archive's solar L2 headers,
  2021-2025, 361,373 exposures on 1,578 days. Selection:
  - DRP v1.5.3 (95% of exposures);
  - exposure time >= 50 s;
  - CCFRVMOD valid;
  - exposures within 20 m/s of their day's median;
  - days with >= 100 exposures spanning >= 4 h.

  Times are exposure midpoints (DATE-OBS + EXPTIME/2).
- **tau Ceti DRP:** CCFRVMOD from 1,188 tau Ceti L2 headers on 158 nights
  (DRP v1.5.2-1.5.4), exposure time >= 60 s, nights with >= 3 such
  exposures.
- **specfast:**
  - Sun: the six 2021/2024 days already fitted (runs e2021_inf and
    e2024_inf, 18 orders), with the per-exposure chromatic slopes fitted
    in November.
  - tau Ceti: neidera2 run A2 (split 9, delivered wavelengths, 122
    frames).

No new spectral fits.

## Differential-extinction model (fixed here, no free parameters)

The solar feed integrates the whole disk. Extinction differs across the
disk (airmass grows towards the horizon), so the rotating disk is
unevenly weighted, which shifts the RV by an amount that depends on hour
angle, season and wavelength. Model per exposure midpoint:
- **Site:** latitude 31.9583 N, longitude 111.5967 W, 2,091 m. Sun
  centre: astropy, no refraction.
- **Geometry:**
  - solar rotation pole: IAU (RA 286.13, Dec 63.87 deg);
  - sidereal differential rotation 14.713 - 2.396 sin^2 B - 1.787 sin^4 B
    deg/day;
  - radius 695,700 km;
  - disk sampled on a 60 x 60 grid in 3-D.
- **Limb darkening:** quadratic, u1 = 0.47, u2 = 0.23.
- **Extinction:** tau(lambda) = 0.0088 (795/1013.25) lambda_um^-4.15
  (Rayleigh at the site's pressure) + 0.05 (lambda/0.55um)^-1.3
  (aerosol). Kasten-Young airmass per disk point, from its zenith
  distance (Sun centre plus the point's offset along the vertical).
- **Output:** RV_DE = (intensity x extinction)-weighted mean line-of-sight
  rotation velocity, minus the same without extinction. The DRP is
  evaluated at 550 nm.
- Ignored: convective blueshift's centre-to-limb change and differential
  refraction.
- The amplitude depends on tau, uncertain to ~30%. The rules below
  therefore test the shape and sign, and allow the scale to range over
  0.5-1.5.

## Part P: p-modes (Sun as positive control, then tau Ceti)

Residuals: Sun, each DRP exposure minus the mean of its day's exposures
within +-15 min (a high-pass filter used only in this part; nothing is
removed from any science RV); tau Ceti, each exposure minus its night's
mean. Pairs are taken within contiguous runs (gaps < 120 s for the Sun,
< 300 s for tau Ceti).

- **P1, positive control (solar DRP):** autocorrelation of the residuals
  at lags of k = 1..6 exposures (83 s cadence), pooled over days.
  - The 5-min p-modes (~3.1 mHz) predict ACF(2) ~ 166 s < 0 and ACF(4) ~
    332 s > ACF(2).
  - **The method detects p-modes** if ACF(2) < -0.1 and ACF(4) - ACF(2)
    > 0.2, both with 95% day-bootstrap CIs (2,000, seed 0) excluding 0.
  - Otherwise the method fails and P2 is reported without a verdict.
- **P2, primary (tau Ceti DRP):** lag-1 statistic gamma = sum(r_i
  r_i+1) / sum(r_i^2) over consecutive pairs, pooled over nights (median
  spacing 128 s).
  - Null: the exposure order permuted within each night (5,000, seed 0).
    This keeps the bias that subtracting the nightly mean adds.
  - Prediction for p-modes at ~4 mHz (Teixeira et al. 2009): 128 s is
    about half a period, so gamma falls below the null.
  - **p-modes contribute** if gamma is below the null's 2.5th percentile.
    **Slow correlated signal (drift-like)** if it is above the 97.5th.
    Otherwise **no lag-1 signal**.
  - Reported: the p-mode rms implied by gamma, against the 0.40 m/s
    common signal.
- Reported without verdicts:
  - the same statistics on specfast's six solar days and on A2's tau
    Ceti exposures;
  - the solar ACF to k = 8.

## Part T: the daily solar RV trend

- **T, primary (solar DRP):** for each selected day:
  - the OLS slope (m/s per hour) of CCFRVMOD against time, over all its
    exposures;
  - the same slope for RV_DE at the same times.

  Across days, fit slope_meas = c + beta slope_DE (OLS; CI from a day
  bootstrap, 2,000, seed 0). Residual fraction q = std(slope_meas - c -
  beta slope_DE) / std(slope_meas).
  - **Differential extinction explains the daily trend** if the beta CI
    excludes 0, 0.5 <= beta <= 1.5, and q <= 0.7.
  - **The DRP already removes it** if the beta CI includes 0 and
    excludes 0.5.
  - Otherwise **partly explained**: beta and q are reported.
- Reported without verdicts:
  - beta per year and per DRP version;
  - beta per exposure, fitting v - day mean = beta (RV_DE - day mean);
  - the residual slopes against day of year, time of day and the
    exposure count;
  - specfast's six days: specfast slope against DRP slope against model
    slope.

## Part C: RV vs colour

- **C1, primary (Sun, specfast, six days):** the per-exposure chromatic
  slope k (m/s per unit of 550/lambda - 1) against the model's k_DE.
  - k_DE is the slope of RV_DE(lambda) at the run's segment wavelengths,
    fitted the same way.
  - Within-day: (k - day mean) = beta_k (k_DE - day mean). The CI comes
    from a bootstrap of 4-exposure blocks within days (2,000, seed 0).
  - **Colour tracks differential extinction** if the beta_k CI excludes
    0 and contains 1; **not detected** if it includes 0; otherwise
    **chromatic, not as modelled**.
- **C2, primary (tau Ceti, specfast A2):** a per-exposure k from the
  sub-block velocities (piece wavelength = sub-block centre; the same
  alternating fit, offsets per (order, piece, era)).
  - Pearson r between the nightly mean k and the nightly mean exposure
    velocity (per-season offsets removed, as neidera), 23 nights; CI from
    a night bootstrap.
  - **Colour tracks the night-to-night RV** if the CI excludes 0.
- Reported without verdicts:
  - k against airmass and hour angle, for the Sun and tau Ceti;
  - specfast - DRP per exposure (p-mode-free) against airmass and hour
    angle on the six solar days.

Every statistic gets a ledger row. No setting changes after a primary is
computed; anything added later is labelled post hoc.

## Amendment 1 (2026-12-05, after Part P, before Parts T and C were computed)

Part P as registered (`partP.py`, `partP_out.txt`) ran on DRP header RVs
with no quality cut.
- The solar set's high-passed rms is 3.3 m/s, against 0.55 on the six
  curated days. The per-day distribution is bimodal: about half the days
  are 0.6-0.8 m/s, the rest 4-9 m/s (weather).
- On tau Ceti, a few bad nights dominate the pooled rms of 3.5 m/s; the
  median night has 0.34 m/s.

This is a flaw in the selection, not in the tests. Only these data-quality
distributions were examined. No Part T or C statistic had been computed.

The amendment:
- **Sun, all parts:** keep days whose high-passed (+-15 min) rms is <= 1.0
  m/s (623 of 1,348 days).
- **tau Ceti DRP:** keep nights whose within-night rms is <= 1.0 m/s.
- **Part T primary:** the amended selection. The registered all-days
  version is also reported.
- **Part P:** the registered result stands: P1 fails, so P2 gets no
  verdict. The rerun with the amendment is **post hoc**, and its rules
  are read as descriptions, not verdicts.

## Amendment 2 (2026-12-05, after Part T first ran): coding error in the model's sign

`de.py` built unit vectors in (North, East, Up), from astropy's alt/az
angles. That frame is left-handed, so every cross product, and with it
the sense of solar rotation, was reversed: RV_DE came out with exactly
the wrong sign. Part T's first run (`partT_out_signbug.txt`) found beta =
-1.07 [-1.26, -0.88]: the right magnitude with the wrong sign.

The error was found because of that result. It is fixed on physical
grounds that do not depend on the data:
- The celestial east limb of the Sun approaches us (spots cross the disk
  east to west).
- In the morning, the lower and more extinguished limb is roughly the
  east limb.
- So differential extinction redshifts in the morning and decreases
  through the day.

`de.py` now uses (North, West, Up), and a self-test confirms an
east-limb line-of-sight velocity of -1.9 km/s, with RV_DE +0.42 / 0.00 /
-0.73 m/s in the morning / at noon / in the afternoon. The physics,
parameters and rules are unchanged. The fix flips RV_DE's sign exactly,
so beta flips and q is unchanged. Part T is rerun (`partT_out.txt`).
Readers should weigh it knowing the sign was corrected after seeing the
first result.

## Results (2026-12-05)

Outputs: `partP_out.txt`, `partP_posthoc_out.txt`, `partT_out.txt` (and
`partT_out_signbug.txt`), `partC_out.txt`, `partC_posthoc_out.txt`.

### Part P: p-modes

- **As registered: P1 fails, so P2 has no verdict.** Without a quality
  cut, the solar DRP set's ACF(2) is -0.100 [-0.112, -0.089]. Cloudy
  days dominate it (high-passed rms 3.3 m/s). The tau Ceti DRP gamma of
  +0.57 is driven by a few bad nights.
- **Post hoc, with amendment 1's cuts:**
  - **Sun:** a textbook 5-min pattern. ACF at 83, 166, 249 and 332 s is
    -0.02, -0.63, +0.18, +0.45 (model -0.03, -0.73, ..., +0.27), and
    ACF(4) - ACF(2) is +1.08 [+1.06, +1.10]. 623 days.
  - **tau Ceti DRP:** gamma -0.203 against a null of -0.141 (95% [-0.209,
    -0.074]), P = 0.037. That is just inside the null band. If it is
    p-modes, they are ~0.1 m/s rms of the 0.37 m/s within-night scatter.
  - **specfast A2 tau Ceti** (reported without verdict): gamma -0.390
    against a null of -0.195, P = 0.013.
  - Both lean in the p-mode direction, and the effect is small. The
    p-modes are not the whole ~0.4 m/s within-night signal.
- On the six curated days, specfast and the DRP show the same p-mode
  autocorrelation (ACF(2) -0.58 to -0.69).

### Part T: the daily solar trend

| selection | days | beta [95% CI] | q | verdict |
|---|---|---|---|---|
| **amendment 1 (primary)** | 623 | **+1.07 [+0.88, +1.26]** | 0.915 | **partly explained** |
| as registered (no cut) | 1,348 | +1.74 [+1.36, +2.24] | 0.969 | (no verdict) |

- Differential extinction is in the DRP's solar RVs at the modelled
  amplitude: beta ~ 1 in every year (0.65-1.52), intercept ~ 0. The DRP
  does not remove it.
  - It accounts for the mean daily slope (~ -0.08 m/s/h).
  - It also accounts for the shape within a day: per exposure, beta is
    +1.006.
- **But it is a small part of each day's trend.**
  - Measured day slopes scatter by 0.20 m/s/h (+-0.6 m/s at the ends of
    a 6-h day), against 0.075 for the model. The residual 0.18 m/s/h is
    not correlated with season or with exposures per day.
  - Its origin is open: supergranulation or the evolution of active
    regions on hour timescales, or something instrumental. This study
    cannot tell them apart.
- **Consequence:** a per-day straight line removes the differential
  extinction plus this unexplained 0.18 m/s/h component. Neither is
  planetary on the Sun. The line also has no physical model, and on a
  star it would absorb any signal with a period of days. It was used only
  in neidfloor, to isolate within-day noise, and is used in no RV
  statistic.

### Part C: RV vs colour

- **C1, Sun, six days: chromatic, not as modelled.** beta_k = -1.22
  [-2.00, -0.26].
  - The blue-minus-red slope k rises through the day on 5 of 6 days
    (+0.3 to +1.0 per hour, in units of 550/lambda - 1). The model
    predicts -0.33 per hour, so the measured slope has the opposite sign
    and is 2-3x larger.
  - Something chromatic changes over the day, and it is not differential
    extinction.
  - The p-mode-free specfast - DRP difference does follow DE(550) as
    predicted (regression +0.70). specfast's bluer order set sees more
    differential extinction.
- **C2, tau Ceti: colour tracks the night-to-night RV.** r(nightly k,
  nightly RV) = -0.52 [-0.79, -0.16], 23 nights.
  - With WLS, an exposure's mean velocity is uncorrelated with its slope
    under noise alone, so this is not a fitting artefact.
  - Post hoc:
    - nightly k against BERV: +0.15 [-0.40, +0.71], inconclusive;
    - removing a fitted k term would lower the night-to-night excess
      from 0.527 to 0.433 m/s (one term fitted after looking, so an upper
      bound, not a method).
  - Reported without verdicts: within-night r(k, hour angle) +0.20 and
    r(k, airmass) +0.10 on tau Ceti; on the Sun, +0.20 and +0.13.

### What this says about splitting orders

Sub-order blocks beat whole-order velocities only modestly (0.527 against
0.583 m/s, not tested). They beat whole-order projection by a lot (0.53
against ~1.0). C2 shows a chromatic component in tau Ceti's
night-to-night RV. A colour-dependent error inside an order would make a
single whole-order velocity, or a projection from one, mis-weight its
pieces. That fits the split result, but it does not separate unmodelled
continuum or wavelength structure from unmasked microtellurics. The
BERV test is the one that could, and here it is inconclusive.
