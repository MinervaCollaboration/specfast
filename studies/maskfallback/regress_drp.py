"""maskfallback NEID regression arm: the mask-CCF module against NEID DRP CCFs.

usage: python regress_drp.py PROC_DIR L2_DIR FRAMES.txt [ORDERS]
Per frame: the module's CCF on the blaze-divided proc spectrum (SCI), with its own
barycentric correction at the flux-weighted mid-exposure, combined over the series by
maskccf.combine_series (fixed order set, per-order zero points, one residual clip),
against the DRP's CCFRVMOD
(L2 CCFS header). Check (PREREG): rms of (module - DRP) about the mean difference
<= 2 m/s; the masks differ, so the zero points differ by an arbitrary constant.
Mid-exposure (independent of the DRP's barycentric velocity): shutter midpoint
(SHUTOPEN/SHUTCLSD, UTC) plus the flux-weighting offset SSBJD100 - BJD_TDB(shutter
midpoint), with the BJD of the shutter midpoint from astropy's light travel time.
ORDERS: "18" (the study's 18 orders, default) or "all".
Line set fixed per star: topocentric range QRV +- 35 km/s for every frame.
"""
import os
import sys

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

import astropy.units as u  # noqa: E402
import numpy as np  # noqa: E402
from astropy.coordinates import Angle, EarthLocation, SkyCoord  # noqa: E402
from astropy.io import fits  # noqa: E402
from astropy.time import Time  # noqa: E402

from specfast.conventions import barycentric_velocity  # noqa: E402
from specfast.doppler import maskccf  # noqa: E402

ORDERS_M = (150, 147, 144, 141, 138, 135, 132, 129, 126, 123, 120, 117, 114, 111, 108, 102, 99, 96)
IDX18 = [173 - m for m in ORDERS_M]


def star_from_header(h):
    return dict(ra_deg=float(Angle(h["QRA"], unit=u.hourangle).deg), dec_deg=float(Angle(h["QDEC"], unit=u.deg).deg),
                pmra_masyr=1000 * float(h["QPMRA"]), pmdec_masyr=1000 * float(h["QPMDEC"]),
                parallax_mas=float(h["QPLX"]), rv_kms=float(h["QRV"]), epoch_jyear=float(h["QEPOCH"]))


def mid_time(h, star, loc):
    t0 = Time(h["SHUTOPEN"], scale="utc")
    t1 = Time(h["SHUTCLSD"], scale="utc")
    tm = t0 + (t1 - t0) / 2
    c = SkyCoord(ra=star["ra_deg"] * u.deg, dec=star["dec_deg"] * u.deg)
    bjd = (tm.tdb + tm.light_travel_time(c, location=loc)).jd
    off = (float(h["SSBJD100"]) - bjd) * 86400.0
    return tm + off * u.s, off


def main(proc, l2, frames, which="18"):
    names = open(frames).read().split()
    rows, results = [], []
    lr = None
    for n in names:
        with fits.open(f"{proc}/{n}.proc.fits", memmap=False) as hl:
            h = hl[0].header
            flux, ivar = hl[0].data[0].astype(float), hl["IVAR"].data[0].astype(float)
            wave, good = hl["WAVE"].data[0].astype(float), hl["MASK"].data[0].astype(bool)
        star = star_from_header(h)
        loc = EarthLocation(lat=float(h["OBSLAT"]) * u.deg, lon=float(h["OBSLON"]) * u.deg, height=float(h["OBSALT"]) * u.m)
        site = dict(latitude_deg=float(h["OBSLAT"]), longitude_deg=float(h["OBSLON"]), height_m=float(h["OBSALT"]))
        if lr is None:
            lr = (star["rv_kms"] - 35.0, star["rv_kms"] + 35.0)
        t, off = mid_time(h, star, loc)
        zb = float(np.atleast_1d(maskccf.barycentric_z(t, star, site))[0])
        idx = IDX18 if which == "18" else list(range(flux.shape[0]))
        var = np.where(ivar > 0, 1.0 / np.where(ivar > 0, ivar, 1.0), np.inf)
        g = good & (ivar > 0) & np.isfinite(flux) & (wave > 0)
        res = maskccf.measure(wave[idx], flux[idx], var[idx], v_center_kms=float(np.atleast_1d(
            maskccf.topocentric_guess_kms(star["rv_kms"], zb))[0]), orders=idx, good=g[idx], exclude_nm=(),
            line_range_kms=lr)
        results.append(res)
        c = fits.getheader(f"{l2}/{n}.fits", "CCFS")
        rows.append([t.mjd, np.nan, np.nan, 1e3 * float(c["CCFRVMOD"]), 1e3 * float(c["DVRMSMOD"]), off,
                     zb * 299792458.0, float(h["SSBZ100"]) * 299792458.0, np.nan, np.nan])
    ser = maskccf.combine_series(results)
    a = np.array(rows, float)
    for i in range(len(rows)):
        a[i, 1] = barycentric_velocity(ser.v_mps[i] / 299792458.0, a[i, 6] / 299792458.0)
    a[:, 2], a[:, 8], a[:, 9] = ser.sigma_mps, ser.chi2_red, ser.n_orders
    print(f"series: {len(ser.orders)} orders in the fixed set; {int(ser.clipped.sum())} (frame, order) entries clipped; "
          f"zero points span {np.ptp(ser.zero_points_mps):.0f} m/s")
    d = a[:, 1] - a[:, 3]
    ok = np.isfinite(d)
    dd = d[ok] - d[ok].mean()
    rms = np.sqrt(np.mean(dd**2))
    print(f"NEID regression arm ({which} orders): {ok.sum()}/{len(rows)} frames; module - DRP mean {d[ok].mean():+.2f} m/s, "
          f"rms about the mean {rms:.3f} m/s (<= 2 m/s: {'PASS' if rms <= 2.0 else 'FAIL'})")
    print(f"  median sigma: module {np.nanmedian(a[:, 2]):.3f}, DRP {np.nanmedian(a[:, 4]):.3f} m/s; "
          f"r(module, DRP) {np.corrcoef(a[ok, 1], a[ok, 3])[0, 1]:+.3f}")
    print(f"  flux-weighting offset SSBJD - shutter mid: median {np.median(a[:, 5]):+.2f} s, range "
          f"[{a[:, 5].min():+.2f}, {a[:, 5].max():+.2f}] s")
    print(f"  module z_B - DRP SSBZ100: rms {np.std(a[:, 6] - a[:, 7]):.3f} m/s, mean {np.mean(a[:, 6] - a[:, 7]):+.3f} m/s")
    seas = np.where(a[:, 0] < 60400, "2023B", np.where(a[:, 0] < 60650, "2024B", "2025B"))
    for s in np.unique(seas):
        m = ok & (seas == s)
        print(f"  {s}: {m.sum()} frames; module - DRP mean {d[m].mean():+.2f}, rms about own mean {np.std(d[m]):.3f} m/s")
    print(f"  median chi2_red {np.nanmedian(a[:, 8]):.2f}; orders used median {np.median(a[:, 9]):.0f}")


if __name__ == "__main__":
    main(*sys.argv[1:])
