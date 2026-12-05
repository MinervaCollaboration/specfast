"""neidsun Part C (README + amendments): RV vs colour.

usage: python partC.py SPECFAST_RESULTS_DIR A2_RUN_DIR PROTO_ERAS.npz TAU_EXPOSURES.csv
"""
import csv
import os
import sys

import astropy.units as u
import numpy as np
from astropy.coordinates import AltAz, SkyCoord
from astropy.table import Table
from astropy.time import Time

import common as C
import de

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "neidera2",
                                "studies", "neidera"))
import score_v2 as S  # noqa: E402

TAU_RA, TAU_DEC = 26.0093, -15.9338


def line_slope(x, Y):
    """OLS slope of each row of Y against x."""
    xc = x - x.mean()
    return (Y - Y.mean(1, keepdims=True)) @ xc / np.sum(xc**2)


def demean(y, g):
    y = y.astype(float).copy()
    for u_ in np.unique(g):
        m = g == u_
        y[m] -= y[m].mean()
    return y


def solar_c1(sfres):
    out = []
    for lab in ("e2021_inf", "e2024_inf"):
        ch = np.load(f"{sfres}/{lab}_chroma_all.npz")
        seg = np.load(f"{sfres}/{lab}_segments.npz")
        used = np.unique((seg["order_m"] * 1000 + seg["segment"])[seg["good"]])
        lam = {int(r[0]) * 1000 + int(r[1]): r[4] / 10 for r in seg["seg_meta"]}
        lam_nm = np.array([lam[s] for s in used])
        t = Time([str(x) for x in ch["date_obs"]], format="isot", scale="utc")
        t = Time(t.jd + 27.5 / 86400, format="jd")
        rv, alt = de.rv_de(t, lam_nm / 1000)
        x = 550.0 / lam_nm - 1
        kde = line_slope(x, rv)
        rows = np.genfromtxt(f"{sfres}/{lab}_exposures.csv", delimiter=",", names=True, dtype=None, encoding=None)
        assert len(rows) == len(ch["k"])
        jd = t.jd
        day = np.floor(jd - 2400000.5 + C.UTC_TO_LOCAL_DAYS).astype(int)
        de550, _ = de.rv_de(t, [0.55])
        out.append(dict(k=ch["k"], ks=ch["k_sigma"], kde=kde, jd=jd, day=day, alt=alt, de550=de550[:, 0],
                        sf=rows["v_bary_sf_mps"], drp=rows["ccf_rv_mod_neid_mps"], lam=(lam_nm.min(), lam_nm.max())))
    D = {k: np.concatenate([o[k] for o in out]) for k in out[0] if k != "lam"}
    print(f"C1 data: {len(D['k'])} exposures on {len(np.unique(D['day']))} days; segment wavelengths "
          f"{out[0]['lam'][0]:.0f}-{out[0]['lam'][1]:.0f} nm; median sigma(k) {np.median(D['ks']):.2f}")
    kd, ked = demean(D["k"], D["day"]), demean(D["kde"], D["day"])
    b = np.sum(kd * ked) / np.sum(ked**2)
    rng = np.random.default_rng(0)
    blocks = []
    for d in np.unique(D["day"]):
        m = np.where(D["day"] == d)[0]
        m = m[np.argsort(D["jd"][m])]
        blocks.append([m[i:i + 4] for i in range(0, len(m), 4)])
    bs = []
    for _ in range(2000):
        idx = np.concatenate([np.concatenate([bl[j] for j in rng.integers(0, len(bl), len(bl))]) for bl in blocks])
        bs.append(np.sum(kd[idx] * ked[idx]) / np.sum(ked[idx] ** 2))
    lo, hi = np.percentile(bs, [2.5, 97.5])
    print(f"PRIMARY C1: within-day k vs k_DE: beta_k {b:+.3f} [{lo:+.3f}, {hi:+.3f}]; rms within-day k {np.std(kd):.2f}, "
          f"k_DE {np.std(ked):.2f} (m/s per unit 550/lambda - 1)")
    res = ("colour tracks differential extinction" if (lo > 0 or hi < 0) and lo <= 1 <= hi
           else "not detected" if lo <= 0 <= hi else "chromatic, not as modelled")
    print(f"   -> {res}")
    print("  reported without verdicts:")
    for d in np.unique(D["day"]):
        m = D["day"] == d
        w = 1 / D["ks"][m] ** 2
        print(f"   {Time(d + 2400000.5, format='jd').iso[:10]}: mean k {np.average(D['k'][m], weights=w):+7.2f} "
              f"+- {1 / np.sqrt(w.sum()):.2f}; mean k_DE {D['kde'][m].mean():+.2f}; slope of k in time "
              f"{np.polyfit((D['jd'][m] - D['jd'][m].mean()) * 24, D['k'][m], 1)[0]:+.2f}/h, k_DE "
              f"{np.polyfit((D['jd'][m] - D['jd'][m].mean()) * 24, D['kde'][m], 1)[0]:+.2f}/h")
    X = 1 / np.sin(np.deg2rad(D["alt"]))
    ha = ((D["jd"] - 0.5) % 1) * 24 - (12 + 7.44)  # hours from mean local noon (equation of time ignored)
    for nm, z in (("airmass", X), ("hour angle", ha), ("DE(550)", D["de550"])):
        print(f"   within-day r(k, {nm}) {np.corrcoef(kd, demean(z, D['day']))[0, 1]:+.3f}")
    diff = demean(D["sf"] - D["drp"], D["day"])
    for nm, z in (("airmass", X), ("hour angle", ha), ("DE(550)", D["de550"])):
        print(f"   specfast - DRP (p-mode-free), within-day r with {nm}: {np.corrcoef(diff, demean(z, D['day']))[0, 1]:+.3f}")
    bd = np.sum(diff * demean(D["de550"], D["day"])) / np.sum(demean(D["de550"], D["day"]) ** 2)
    print(f"   specfast - DRP regressed on DE(550): {bd:+.3f} (specfast's bluer weighting predicts > 0); rms "
          f"{np.std(diff):.3f} m/s")


def tau_c2(a2dir, erasp, expo):
    E = np.load(erasp)
    era_of = {str(f).replace(".fits", ""): str(e) for f, e in zip(E["fname"], E["era"], strict=True)}
    with open(expo) as fh:
        night_of = {r["file_"].replace(".fits", ""): r["night"] for r in csv.DictReader(fh)}
    t = Table.read(f"{a2dir}/blocks.fits")
    t = t[t["channel"] == "SCI"]
    files = sorted(set(t["file"]))
    fi = {f: i for i, f in enumerate(files)}
    key = np.array([fi[f] for f in t["file"]])
    v, sd = np.asarray(t["v"], float), np.asarray(t["v_err"], float)
    good = np.asarray(t["converged"], bool) & np.isfinite(v) & np.isfinite(sd) & (sd > 0.01)
    lamc = (np.asarray(t["l1"], float) + np.asarray(t["l2"], float)) / 2
    x = 5500.0 / lamc - 1
    era = np.array([era_of[f] for f in files])[key]
    pid = np.char.add((np.asarray(t["order"]) * 100 + np.asarray(t["sub"])).astype(str), era)
    k, v, sd, x, pid, key = good, v[good], sd[good], x[good], pid[good], key[good]
    pu, pi = np.unique(pid, return_inverse=True)
    w = 1 / sd**2
    ne = len(files)
    o = np.zeros(len(pu))
    for _ in range(300):
        y = v - o[pi]
        Sw, Sx, Sxx = (np.bincount(key, q, ne) for q in (w, w * x, w * x * x))
        Sy, Sxy = np.bincount(key, w * y, ne), np.bincount(key, w * x * y, ne)
        det = Sw * Sxx - Sx**2
        a = (Sxx * Sy - Sx * Sxy) / det
        b = (Sw * Sxy - Sx * Sy) / det
        on = np.bincount(pi, w * (v - a[key] - b[key] * x)) / np.bincount(pi, w)
        on -= np.average(on, weights=np.bincount(pi, w))
        if np.max(np.abs(on - o)) < 1e-7:
            o = on
            break
        o = on
    kk, ks = b, np.sqrt(Sw / det)
    nights = np.array([night_of[f] for f in files])
    eras = np.array([era_of[f] for f in files])
    print(f"\nC2 data: {ne} exposures; piece wavelengths {lamc.min():.0f}-{lamc.max():.0f} A; median sigma(k) {np.median(ks):.2f}")
    d = S.sub_blocks(a2dir) if hasattr(S, "sub_blocks") else None
    if d is None:
        import importlib.util
        spec = importlib.util.spec_from_file_location(
            "score_r2", os.path.join(os.path.dirname(S.__file__), "..", "neidera2", "score_r2.py"))
        R2 = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(R2)
        d = R2.sub_blocks(a2dir)
    R = S.analyse(d, era_of, night_of)
    assert list(d["fname"]) == files
    keepn = np.unique(nights[eras != "20260130"])
    un, nm, ne_, _, _ = S.excess_subset(R, keepn)
    nk = np.array([np.average(kk[nights == u_], weights=1 / ks[nights == u_] ** 2) for u_ in un])
    # per-season offsets removed from k too (as the RV)
    seas = np.array([S.season(u_) for u_ in un])
    nk = nk - np.array([nk[seas == s_].mean() for s_ in seas])
    r = np.corrcoef(nk, nm)[0, 1]
    rng = np.random.default_rng(0)
    bs = []
    for _ in range(2000):
        i = rng.integers(0, len(un), len(un))
        bs.append(np.corrcoef(nk[i], nm[i])[0, 1])
    lo, hi = np.nanpercentile(bs, [2.5, 97.5])
    print(f"PRIMARY C2: {len(un)} nights; r(nightly k, nightly RV) {r:+.3f} [{lo:+.3f}, {hi:+.3f}]; rms nightly k "
          f"{np.std(nk):.2f}, nightly RV {np.std(nm):.3f} m/s")
    print("   -> " + ("colour tracks the night-to-night RV" if lo > 0 or hi < 0 else "no colour-RV relation detected"))
    mjd = np.array([t["mjd_mid_utc"][t["file"] == f][0] for f in files])
    tt = Time(mjd, format="mjd", scale="utc")
    aa = SkyCoord(ra=TAU_RA * u.deg, dec=TAU_DEC * u.deg).transform_to(AltAz(obstime=tt, location=de.SITE))
    X = 1 / np.sin(aa.alt.rad)
    lst = tt.sidereal_time("apparent", longitude=de.SITE.lon).hour
    ha = (lst - TAU_RA / 15 + 12) % 24 - 12
    print("  reported without verdicts:")
    for nm_, z in (("airmass", X), ("hour angle", ha)):
        rr = np.corrcoef(kk, z)[0, 1]
        rw = np.corrcoef(demean(kk, nights), demean(z, nights))[0, 1]
        print(f"   r(k, {nm_}) all exposures {rr:+.3f}; within night {rw:+.3f}")
    print(f"   airmass range {X.min():.2f}-{X.max():.2f}; k rms {np.std(kk):.2f}, within-night {np.std(demean(kk, nights)):.2f}")
    zb = np.array([t["z_bary_prov"][t["file"] == f][0] for f in files]) * 299792.458
    return dict(un=un, nk=nk, nm=nm, ne=ne_, nights=nights, zb=zb, kk=kk, ks=ks, seas=seas)


def main(sfres, a2dir, erasp, expo):
    solar_c1(sfres)
    tau_c2(a2dir, erasp, expo)


if __name__ == "__main__":
    main(*sys.argv[1:])
