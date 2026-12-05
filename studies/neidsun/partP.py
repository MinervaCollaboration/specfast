"""neidsun Part P (README): p-mode lag tests. Sun DRP (positive control), tau Ceti DRP (primary).

usage: python partP.py SOLAR_META_DIR TAUCET_META.csv SPECFAST_RESULTS_DIR A2_RUN_DIR
"""
import glob
import sys

import numpy as np
from astropy.table import Table

import common as C

KMAX = 8


def highpass(jd, v, day, half_s=900.0):
    r = np.empty_like(v)
    for d in np.unique(day):
        m = np.where(day == d)[0]
        t = jd[m] * 86400
        lo = np.searchsorted(t, t - half_s, "left")
        hi = np.searchsorted(t, t + half_s, "right")
        cs = np.concatenate([[0], np.cumsum(v[m])])
        r[m] = v[m] - (cs[hi] - cs[lo]) / (hi - lo)
    return r


def acf_sums(r, run, grp, kmax=KMAX):
    """Per-group sums (Sxy, Sxx, Syy) for lags 1..kmax within runs."""
    gu, gi = np.unique(grp, return_inverse=True)
    S = np.zeros((len(gu), kmax, 3))
    for k in range(1, kmax + 1):
        ok = run[k:] == run[:-k]
        a, b, g = r[:-k][ok], r[k:][ok], gi[:-k][ok]
        S[:, k - 1, 0] = np.bincount(g, a * b, len(gu))
        S[:, k - 1, 1] = np.bincount(g, a * a, len(gu))
        S[:, k - 1, 2] = np.bincount(g, b * b, len(gu))
    return S


def acf_of(S):
    t = S.sum(0)
    return t[:, 0] / np.sqrt(t[:, 1] * t[:, 2])


def solar_acf(label, jd, v, day, rng, verdict):
    r = highpass(jd, v, day)
    run = C.runs(jd, day, 120.0)
    S = acf_sums(r, run, day)
    a = acf_of(S)
    nd = S.shape[0]
    bs = np.array([acf_of(S[rng.integers(0, nd, nd)]) for _ in range(2000)])
    lo, hi = np.percentile(bs, [2.5, 97.5], axis=0)
    d42 = bs[:, 3] - bs[:, 1]
    cad = np.median(np.diff(jd * 86400)[np.diff(run) == 0])
    print(f"{label}: {len(v)} exposures, {nd} days, cadence {cad:.0f} s, high-passed rms {np.std(r):.3f} m/s")
    for k in range(KMAX):
        print(f"   ACF({k + 1}) ~{(k + 1) * cad:4.0f} s: {a[k]:+.3f} [{lo[k]:+.3f}, {hi[k]:+.3f}]")
    dd = a[3] - a[1]
    dlo, dhi = np.percentile(d42, [2.5, 97.5])
    print(f"   ACF(4) - ACF(2) = {dd:+.3f} [{dlo:+.3f}, {dhi:+.3f}]")
    if verdict:
        ok = a[1] < -0.1 and hi[1] < 0 and dd > 0.2 and dlo > 0
        print("   -> P1: " + ("the method detects p-modes" if ok else "method FAILS (P2 reported without verdict)"))
        return ok
    return None


def pairs_gamma(r, run):
    ok = run[1:] == run[:-1]
    return np.sum(r[:-1][ok] * r[1:][ok]) / np.sum(r**2), ok.sum()


def tau_gamma(label, jd, v, night, rng, verdict, nperm=5000):
    r = v.copy()
    for u in np.unique(night):
        m = night == u
        r[m] -= r[m].mean()
    run = C.runs(jd, night, 300.0)
    g, npair = pairs_gamma(r, run)
    idx = [np.where(night == u)[0] for u in np.unique(night)]
    null = np.empty(nperm)
    rp = r.copy()
    for i in range(nperm):
        for m in idx:
            rp[m] = r[m][rng.permutation(len(m))]
        null[i] = pairs_gamma(rp, run)[0]
    q = np.mean(null <= g)
    lo, hi = np.percentile(null, [2.5, 97.5])
    gaps = np.diff(jd * 86400)[run[1:] == run[:-1]]
    print(f"{label}: {len(v)} exposures, {len(idx)} nights, {npair} consecutive pairs (median gap {np.median(gaps):.0f} s); "
          f"within-night rms {np.std(r):.3f} m/s")
    print(f"   gamma {g:+.4f}; permutation null mean {null.mean():+.4f}, 95% [{lo:+.4f}, {hi:+.4f}]; "
          f"P(null <= gamma) {q:.4f}")
    res = "p-modes contribute" if g < lo else ("slow correlated signal (drift-like)" if g > hi else "no lag-1 signal")
    print(f"   -> {'P2: ' if verdict else '(no verdict) '}{res}")
    return g, null.mean(), lo, hi, np.median(gaps), np.std(r)


def pmode_rho(lag_s, texp_s, numax_hz, n=4001):
    """Predicted lag correlation of a p-mode signal: Gaussian envelope (sigma 0.25 numax), exposure-averaged."""
    nu = np.linspace(0.3 * numax_hz, 1.7 * numax_hz, n)
    env = np.exp(-0.5 * ((nu - numax_hz) / (0.25 * numax_hz)) ** 2) * np.sinc(nu * texp_s) ** 2
    return np.sum(env * np.cos(2 * np.pi * nu * lag_s)) / np.sum(env)


def main(soldir, taup, sfres, a2dir):
    rng = np.random.default_rng(0)
    S = C.solar(sorted(glob.glob(f"{soldir}/solar_l2_20[0-9][0-9].csv")))
    ok = solar_acf("P1 solar DRP v1.5.3", S["jd"], S["v"], S["day"], rng, True)
    print(f"   p-mode model (numax 3.1 mHz, 55 s): rho(83 s) {pmode_rho(83, 55, 3.1e-3):+.2f}, "
          f"rho(166 s) {pmode_rho(166, 55, 3.1e-3):+.2f}, rho(332 s) {pmode_rho(332, 55, 3.1e-3):+.2f}")
    T = C.taucet(taup)
    rng = np.random.default_rng(0)
    g, g0, lo, hi, gap, rms = tau_gamma("P2 tau Ceti DRP", T["jd"], T["v"], T["night"], rng, ok)
    rho = pmode_rho(gap, np.median(T["exptime"]), 4.0e-3)
    f = (g - g0) / rho
    print(f"   p-mode model (numax 4.0 mHz, {np.median(T['exptime']):.0f} s exposures): rho({gap:.0f} s) {rho:+.2f}; "
          f"implied p-mode variance fraction {f:+.2f} -> rms ~{np.sqrt(max(f, 0)) * rms:.2f} m/s of {rms:.2f} "
          f"(derived, approximate)")
    print("\nreported without verdicts:")
    rng = np.random.default_rng(0)
    for lab in ("e2021_inf", "e2024_inf"):
        rows = np.genfromtxt(f"{sfres}/{lab}_exposures.csv", delimiter=",", names=True, dtype=None, encoding=None)
        from astropy.time import Time
        jd = Time(list(rows["date_obs"]), format="isot", scale="utc").jd + 27.5 / 86400
        day = np.floor(jd - 2400000.5 + C.UTC_TO_LOCAL_DAYS).astype(int)
        o = np.lexsort((jd, day))
        solar_acf(f"specfast {lab}", jd[o], rows["v_bary_sf_mps"][o], day[o], rng, False)
        solar_acf(f"DRP same exposures {lab}", jd[o], rows["ccf_rv_mod_neid_mps"][o], day[o], rng, False)
    t = Table.read(f"{a2dir}/exposures.fits")
    t = t[t["channel"] == "SCI"]
    from astropy.time import Time
    jd = np.asarray(t["mjd_mid_utc"], float) + 2400000.5
    night = np.floor(jd - 2400000.5 + C.UTC_TO_LOCAL_DAYS - 0.5).astype(int)
    v = np.asarray(t["v"], float)
    n = np.bincount(night - night.min())
    k = n[night - night.min()] >= 3
    o = np.lexsort((jd[k], night[k]))
    tau_gamma("specfast A2 tau Ceti (exposures.fits)", jd[k][o], v[k][o], night[k][o], np.random.default_rng(0), False)


if __name__ == "__main__":
    main(*sys.argv[1:])
