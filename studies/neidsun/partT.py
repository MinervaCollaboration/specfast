"""neidsun Part T (README + amendment 1): the daily solar RV trend vs differential extinction.

usage: python partT.py SOLAR_META_DIR SPECFAST_RESULTS_DIR OUT.npz
"""
import glob
import sys

import numpy as np
from astropy.time import Time

import common as C
import de
import quality as Q


def day_slopes(jd, y, day):
    du = np.unique(day)
    out = np.empty(len(du))
    for i, d in enumerate(du):
        m = day == d
        t = (jd[m] - jd[m].mean()) * 24
        out[i] = np.polyfit(t, y[m], 1)[0]
    return du, out


def beta_fit(sm, sd, rng, label, verdict):
    A = np.c_[np.ones_like(sd), sd]
    c, b = np.linalg.lstsq(A, sm, rcond=None)[0]
    q = np.std(sm - c - b * sd) / np.std(sm)
    bs = []
    n = len(sm)
    for _ in range(2000):
        i = rng.integers(0, n, n)
        bs.append(np.linalg.lstsq(A[i], sm[i], rcond=None)[0][1])
    lo, hi = np.percentile(bs, [2.5, 97.5])
    print(f"{label}: {n} days; slope rms measured {np.std(sm):.3f}, model {np.std(sd):.3f} m/s/h; "
          f"beta {b:+.3f} [{lo:+.3f}, {hi:+.3f}], c {c:+.3f} m/s/h, q {q:.3f}")
    if verdict:
        if lo > 0 and 0.5 <= b <= 1.5 and q <= 0.7:
            res = "differential extinction explains the daily trend"
        elif lo <= 0 <= hi and hi < 0.5:
            res = "the DRP already removes it"
        else:
            res = "partly explained"
        print(f"   -> {res}")
    return b, lo, hi, q, c


def main(soldir, sfres, outp):
    S_all = C.solar(sorted(glob.glob(f"{soldir}/solar_l2_20[0-9][0-9].csv")))
    try:
        z = np.load(outp)
        assert np.array_equal(z["jd"], S_all["jd"])
        S_all["de"], S_all["alt"] = z["de"], z["alt"]
    except (OSError, AssertionError, KeyError):
        t = Time(S_all["jd"], format="jd", scale="utc")
        rv, alt = de.rv_de(t, [0.55])
        S_all["de"] = rv[:, 0]
        S_all["alt"] = alt
        np.savez(outp, jd=S_all["jd"], de=S_all["de"], alt=S_all["alt"])
    S = Q.good_days(S_all)
    rng = np.random.default_rng(0)
    du, sm = day_slopes(S["jd"], S["v"], S["day"])
    _, sd = day_slopes(S["jd"], S["de"], S["day"])
    b, lo, hi, q, c = beta_fit(sm, sd, rng, "PRIMARY T (amendment 1: days hp rms <= 1.0)", True)
    du0, sm0 = day_slopes(S_all["jd"], S_all["v"], S_all["day"])
    _, sd0 = day_slopes(S_all["jd"], S_all["de"], S_all["day"])
    beta_fit(sm0, sd0, np.random.default_rng(0), "T as registered (all 1,348 days; no verdict)", False)
    print("\nreported without verdicts:")
    yr = np.array([str(Time(d + 2400000.5, format="jd").datetime.year) for d in du])
    for y in np.unique(yr):
        m = yr == y
        if m.sum() >= 20:
            beta_fit(sm[m], sd[m], np.random.default_rng(0), f"  year {y}", False)
    # per exposure, within day
    vr, dr = S["v"].copy(), S["de"].copy()
    for d in np.unique(S["day"]):
        m = S["day"] == d
        vr[m] -= vr[m].mean()
        dr[m] -= dr[m].mean()
    bx = np.sum(vr * dr) / np.sum(dr * dr)
    print(f"  per exposure, within day: beta {bx:+.3f}; rms(v) {np.std(vr):.3f}, rms(v - beta DE) "
          f"{np.std(vr - bx * dr):.3f}, rms(v - DE) {np.std(vr - dr):.3f} m/s")
    res = sm - c - b * sd
    doy = np.array([Time(d + 2400000.5, format="jd").datetime.timetuple().tm_yday for d in du])
    print(f"  residual day slopes: rms {np.std(res):.3f} m/s/h; r with model slope {np.corrcoef(res, sd)[0, 1]:+.3f}; "
          f"with cos/sin(2 pi doy/365.25) {np.corrcoef(res, np.cos(2 * np.pi * doy / 365.25))[0, 1]:+.3f} / "
          f"{np.corrcoef(res, np.sin(2 * np.pi * doy / 365.25))[0, 1]:+.3f}")
    nexp = np.array([np.sum(S["day"] == d) for d in du])
    print(f"  r(residual slope, exposures per day) {np.corrcoef(res, nexp)[0, 1]:+.3f}")
    print(f"  measured slope rms {np.std(sm):.3f} m/s/h -> over a 6 h day, +-{3 * np.std(sm):.2f} m/s at the ends")
    # specfast's six days
    print("\n  specfast six days (slopes m/s/h): day, specfast, DRP, model")
    for lab in ("e2021_inf", "e2024_inf"):
        rows = np.genfromtxt(f"{sfres}/{lab}_exposures.csv", delimiter=",", names=True, dtype=None, encoding=None)
        tt = Time(list(rows["date_obs"]), format="isot", scale="utc")
        jd = tt.jd + 27.5 / 86400
        day = np.floor(jd - 2400000.5 + C.UTC_TO_LOCAL_DAYS).astype(int)
        m6, _ = de.rv_de(Time(jd, format="jd"), [0.55])
        for d in np.unique(day):
            k = day == d
            tt_ = (jd[k] - jd[k].mean()) * 24
            sf = np.polyfit(tt_, rows["v_bary_sf_mps"][k], 1)[0]
            dr_ = np.polyfit(tt_, rows["ccf_rv_mod_neid_mps"][k], 1)[0]
            mo = np.polyfit(tt_, m6[k, 0], 1)[0]
            print(f"   {Time(d + 2400000.5, format='jd').iso[:10]}: {sf:+.3f} {dr_:+.3f} {mo:+.3f}")


if __name__ == "__main__":
    main(*sys.argv[1:])
