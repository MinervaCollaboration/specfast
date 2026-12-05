"""chromatic1 scoring (PREREG.md sha256 5aae12f3eb1bf214bd477ed44aff6cdcb7eb48d8e845c7baed1f8d582467a33f).

usage: python score.py S2_RUN_DIR PROC_DIR
Without k: v_eb = v_e + o_(order,sub,era) (score_v2.exposure_v). With k:
v_eb = v_e + k_e (ln lambda_b - ln lambda_ref,e) + o_(order,sub,era), lambda_ref,e the per-exposure
inverse-variance centroid of ln lambda_b, solved by alternation. Formal v_err weights, sub-block rule
as neidera2 (converged, finite, v_err > 0.01). Era = the run's DRIFTREF era; night = local date
(UTC - 19 h). Gauge (implementation note, stated before scoring): the mean of k over exposures is
degenerate with offsets linear in ln lambda; it is fixed by sum_e k_e / sigma_k,e^2 = 0 per era.
Injection gate first (README of the PREREG): the gate uses injected minus uninjected exposure
velocities through the same pipeline (isolates what k absorbs from this star's own signals);
a full-data sinusoid fit is also reported.
"""
import os
import sys

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

import numpy as np  # noqa: E402
from astropy.io import fits  # noqa: E402
from astropy.table import Table  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "neidera2", "studies", "neidera"))
import score_v2 as S  # noqa: E402

P_INJ, K_INJ, KCHROM = 7.3, 1.0, 2.0


def load(run):
    t = Table.read(f"{run}/blocks.fits")
    t = t[t["channel"] == "SCI"]
    files = sorted(set(t["file"]))
    fi = {f: i for i, f in enumerate(files)}
    key = np.array([fi[f] for f in t["file"]])
    v, sd = np.asarray(t["v"], float), np.asarray(t["v_err"], float)
    good = np.asarray(t["converged"], bool) & np.isfinite(v) & np.isfinite(sd) & (sd > 0.01)
    lnl = np.log((np.asarray(t["l1"], float) + np.asarray(t["l2"], float)) / 2)
    m = np.load(f"{run}/wavelength_era_map.npz", allow_pickle=True)
    era_of = {str(f): str(e) for f, e in zip(m["frame"], m["frame_era"], strict=True)}
    era = np.array([era_of[f] for f in files])
    mjd = np.array([float(t["mjd_mid_utc"][t["file"] == f][0]) for f in files])
    zb = np.array([float(t["z_bary_prov"][t["file"] == f][0]) for f in files]) * 299792458.0
    night = np.array([str(np.datetime64("1858-11-17") + np.timedelta64(int(np.floor(x - 19 / 24)), "D"))
                      for x in mjd])
    grp = np.char.add((np.asarray(t["order"]) * 100 + np.asarray(t["sub"])).astype(str), era[key])
    return dict(files=files, key=key[good], v=v[good], sd=sd[good], lnl=lnl[good], grp=grp[good],
                era=era, mjd=mjd, zb=zb, night=night)


def fit_nok(D, v):
    ku, ve, se, _ = S.exposure_v(D["key"], v, D["sd"], np.ones(len(v), bool), D["grp"])
    assert len(ku) == len(D["files"])
    return ve, se


def fit_k(D, v, iters=500):
    key, w, ne = D["key"], 1 / D["sd"] ** 2, len(D["files"])
    gu, gi = np.unique(D["grp"], return_inverse=True)
    Sw = np.bincount(key, w, ne)
    lref = np.bincount(key, w * D["lnl"], ne) / Sw
    x = D["lnl"] - lref[key]
    Sxx = np.bincount(key, w * x * x, ne)
    era_e = D["era"]
    o = np.zeros(len(gu))
    for _ in range(iters):
        y = v - o[gi]
        ve = np.bincount(key, w * y, ne) / Sw  # x has zero weighted mean per exposure
        kk = np.bincount(key, w * x * y, ne) / Sxx
        # gauge: weighted mean k = 0 per era; move it into the offsets (o += c x_b-ish via ln lambda)
        for e in np.unique(era_e):
            m = era_e == e
            c = np.sum(kk[m] * Sxx[m]) / np.sum(Sxx[m])
            kk[m] -= c
        on = np.bincount(gi, w * (v - ve[key] - kk[key] * x), len(gu)) / np.bincount(gi, w, len(gu))
        on -= np.sum(on * np.bincount(gi, w, len(gu))) / np.sum(w)
        if np.max(np.abs(on - o)) < 1e-8:
            o = on
            break
        o = on
    y = v - o[gi]
    ve = np.bincount(key, w * y, ne) / Sw
    kk = np.bincount(key, w * x * y, ne) / Sxx
    for e in np.unique(era_e):
        m = era_e == e
        kk[m] -= np.sum(kk[m] * Sxx[m]) / np.sum(Sxx[m])
    return ve, 1 / np.sqrt(Sw), kk, 1 / np.sqrt(Sxx)


def nightly(D, ve, se, keep):
    un, nm, ne, wr, wf = S.night_stats(ve[keep], se[keep], D["night"][keep])
    return un, nm, ne, wr, wf


def sinamp(t, y, e, P=P_INJ):
    A = np.c_[np.sin(2 * np.pi * t / P), np.cos(2 * np.pi * t / P), np.ones_like(t)]
    w = 1 / e
    c = np.linalg.lstsq(A * w[:, None], y * w, rcond=None)[0]
    return np.hypot(c[0], c[1])


def main(run, proc):
    D = load(run)
    ne = len(D["files"])
    t_b = D["mjd"][D["key"]]
    print(f"{ne} exposures, {len(np.unique(D['night']))} nights, eras {dict(zip(*np.unique(D['era'], return_counts=True)))}; "
          f"{len(D['v'])} good sub-blocks")
    v0 = D["v"]
    ve0, se0 = fit_nok(D, v0)
    vk0, sk0, kk0, ks0 = fit_k(D, v0)
    print(f"formal v error median: without k {np.median(se0):.3f}, with k {np.median(sk0):.3f} m/s; "
          f"median sigma_k {np.median(ks0):.1f} m/s per unit ln lambda")
    # ---- injection gate
    inj = K_INJ * np.sin(2 * np.pi * t_b / P_INJ)
    a_n = fit_nok(D, v0 + inj)[0] - ve0
    a_k = fit_k(D, v0 + inj)[0] - vk0
    truth = K_INJ * np.sin(2 * np.pi * D["mjd"] / P_INJ)
    Kn, Kk = sinamp(D["mjd"], a_n, np.ones(ne)), sinamp(D["mjd"], a_k, np.ones(ne))
    en, ek = abs(Kn - K_INJ), abs(Kk - K_INJ)
    gate = ek <= 0.10 * K_INJ and ek <= en + 0.15 * K_INJ
    print(f"INJECTION (achromatic K = {K_INJ} m/s, P = {P_INJ} d; injected minus uninjected): K without k "
          f"{Kn:.4f}, with k {Kk:.4f}; rms(recovered - truth) without {np.std(a_n - truth):.4f}, with "
          f"{np.std(a_k - truth):.4f} -> gate {'PASSES' if gate else 'FAILS'}")
    Kfn = sinamp(D["mjd"], fit_nok(D, v0 + inj)[0], se0)
    Kfk = sinamp(D["mjd"], fit_k(D, v0 + inj)[0], sk0)
    print(f"  (reported) full-data sinusoid fit at P: K without k {Kfn:.3f}, with k {Kfk:.3f}")
    kin = KCHROM * np.sin(2 * np.pi * D["mjd"] / 5.1)
    lref = np.bincount(D["key"], D["lnl"] / D["sd"] ** 2, ne) / np.bincount(D["key"], 1 / D["sd"] ** 2, ne)
    vch = v0 + kin[D["key"]] * (D["lnl"] - lref[D["key"]])
    vkc, _, kkc, _ = fit_k(D, vch)
    vnc = fit_nok(D, vch)[0]
    kd = kin.copy()
    for e in np.unique(D["era"]):
        kd[D["era"] == e] -= kd[D["era"] == e].mean()
    print(f"  (reported) chromatic injection k = {KCHROM} sin(2 pi t/5.1 d) per unit ln lambda: recovered k vs injected "
          f"(per-era mean removed, the gauge) slope {np.polyfit(kd, kkc - kk0, 1)[0]:.3f}; v shift rms with k "
          f"{np.std(vkc - vk0):.4f}, "
          f"without k {np.std(vnc - ve0):.4f} m/s")
    if not gate:
        print("GATE FAILED: k absorbs real signal; report and do not adopt. No scoring.")
        return
    # ---- primary
    keep = np.array(["20260130" not in e for e in D["era"]])
    un, nm0, nn0, wr0, wf0 = nightly(D, ve0, se0, keep)
    un1, nm1, nn1, wr1, wf1 = nightly(D, vk0, sk0, keep)
    assert np.array_equal(un, un1)
    r0, r1 = np.std(nm0), np.std(nm1)
    rng = np.random.default_rng(0)
    bs = []
    for _ in range(2000):
        i = rng.integers(0, len(un), len(un))
        bs.append(np.std(nm1[i]) - np.std(nm0[i]))
    lo, hi = np.percentile(bs, [2.5, 97.5])
    print(f"PRIMARY: {len(un)} nights (>= 15 required: {'ok' if len(un) >= 15 else 'NOT MET'}); rms of nightly means "
          f"without k {r0:.3f} -> with k {r1:.3f} m/s; with - without {r1 - r0:+.3f} [{lo:+.3f}, {hi:+.3f}]")
    print("  -> " + ("ADOPT k as a recommended option (CI upper bound < 0)" if hi < 0 and len(un) >= 15
                     else "do not adopt (CI upper bound >= 0)"))
    # ---- secondary
    print("secondary (no verdicts):")
    print(f"  ML excess without k {S.excess_of(nm0, nn0):.3f}, with k {S.excess_of(nm1, nn1):.3f} m/s")
    print(f"  within-night rms without k {np.std(wr0):.3f} (formal {np.sqrt(np.mean(wf0**2)):.3f}), with k "
          f"{np.std(wr1):.3f} (formal {np.sqrt(np.mean(wf1**2)):.3f})")
    am, ha = [], []
    for f in D["files"]:
        h = fits.getheader(os.path.join(proc, f"{f}.proc.fits"), 0)
        am.append(float(h.get("AIRMASS1", np.nan)))
        ha.append(float(h.get("HA", np.nan)) if not isinstance(h.get("HA"), str) else np.nan)
    am, ha = np.array(am), np.array(ha)
    for nm_, z in (("airmass", am), ("HA", ha), ("BERV", D["zb"])):
        ok = np.isfinite(z)
        r = np.corrcoef(kk0[ok], z[ok])[0, 1] if ok.sum() > 3 else np.nan
        print(f"  r(k, {nm_}) {r:+.3f} ({ok.sum()} exposures)")
    nk = np.array([np.average(kk0[keep & (D["night"] == u)], weights=1 / ks0[keep & (D["night"] == u)] ** 2)
                   for u in un])
    print(f"  r(nightly k, nightly RV without k) {np.corrcoef(nk, nm0)[0, 1]:+.3f} (the C2 statistic, ln lambda abscissa)")
    if (~keep).any():
        print(f"  20260130-era exposures: {(~keep).sum()} (reported separately; none expected)")


if __name__ == "__main__":
    main(*sys.argv[1:])
