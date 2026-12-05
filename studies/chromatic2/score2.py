"""chromatic2 scoring (PREREG.md sha256 0c02feba8c75da9292114f9d5bf247d45588e9ff041b2de7141494f152a38581).

usage: python score2.py S2_RUN_DIR PROC_DIR LABEL [--secondary]
v = v_e from the chromatic1 joint fit (k, offsets, gauge, ln lambda, centroid lambda_ref), errors se;
v' = v_e - BETA k_e, errors se' = sqrt(se^2 + BETA^2 sigma_k^2). BETA fixed in beta_out.txt.
Checks first (achromatic injection gate on v', chromatic-injection bias, noise cost), then the
primary (rms of nightly means, v' minus v, paired night bootstrap), unless --secondary (no verdict).
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "chromatic1"))
import numpy as np  # noqa: E402
from astropy.io import fits  # noqa: E402

import score as C1  # noqa: E402

S = C1.S
BETA = 0.112397
P_INJ, K_INJ, KCHROM = 7.3, 1.0, 2.0


def corrected(D, v):
    ve, se, kk, ks = C1.fit_k(D, v)
    return ve, se, ve - BETA * kk, np.sqrt(se**2 + (BETA * ks) ** 2), kk, ks


def nightly(D, v, e, keep):
    return S.night_stats(v[keep], e[keep], D["night"][keep])


def compare(D, v, e, vp, ep, keep, label, verdict):
    un, nm, nn, wr, wf = nightly(D, v, e, keep)
    un2, nm2, nn2, wr2, wf2 = nightly(D, vp, ep, keep)
    assert np.array_equal(un, un2)
    r0, r1 = np.std(nm), np.std(nm2)
    rng = np.random.default_rng(0)
    bs = []
    for _ in range(2000):
        i = rng.integers(0, len(un), len(un))
        bs.append(np.std(nm2[i]) - np.std(nm[i]))
    lo, hi = np.percentile(bs, [2.5, 97.5])
    print(f"{label}: {len(un)} nights; rms nightly means v {r0:.3f} -> v' {r1:.3f} m/s; v' - v {r1 - r0:+.3f} "
          f"[{lo:+.3f}, {hi:+.3f}]")
    print(f"   ML excess v {S.excess_of(nm, nn):.3f} -> v' {S.excess_of(nm2, nn2):.3f}; within-night rms v "
          f"{np.std(wr):.3f} (formal {np.sqrt(np.mean(wf**2)):.3f}) -> v' {np.std(wr2):.3f} (formal "
          f"{np.sqrt(np.mean(wf2**2)):.3f})")
    if verdict:
        ok = hi < 0 and len(un) >= 15
        print("   -> " + ("ADOPT the fixed-pivot correction as a recommended option" if ok
                          else f"do not adopt ({'CI upper bound >= 0' if hi >= 0 else 'fewer than 15 nights'})"))
    return un, nm


def main(run, proc, label, *flags):
    secondary = "--secondary" in flags
    D = C1.load(run)
    ne = len(D["files"])
    t_b = D["mjd"][D["key"]]
    eras, cnt = np.unique(D["era"], return_counts=True)
    print(f"{label}: {ne} exposures, {len(np.unique(D['night']))} nights, eras "
          f"{dict(zip([e.split('LFCMode')[-1][:8] for e in eras], cnt.tolist()))}; {len(D['v'])} good sub-blocks; "
          f"BETA {BETA}")
    v, se, vp, sep, kk, ks = corrected(D, D["v"])
    # ---- checks
    inj = K_INJ * np.sin(2 * np.pi * t_b / P_INJ)
    _, _, vpi, _, _, _ = corrected(D, D["v"] + inj)
    d = vpi - vp
    Kp = C1.sinamp(D["mjd"], d, np.ones(ne))
    gate = abs(Kp - K_INJ) <= 0.10 * K_INJ
    truth = K_INJ * np.sin(2 * np.pi * D["mjd"] / P_INJ)
    print(f"CHECK achromatic injection (K {K_INJ}, P {P_INJ} d; differenced): v' recovers K {Kp:.4f}; rms(d - truth) "
          f"{np.std(d - truth):.4f} m/s -> gate {'PASSES' if gate else 'FAILS'}")
    kin = KCHROM * np.sin(2 * np.pi * D["mjd"] / 5.1)
    lref = np.bincount(D["key"], D["lnl"] / D["sd"] ** 2, ne) / np.bincount(D["key"], 1 / D["sd"] ** 2, ne)
    vch = D["v"] + kin[D["key"]] * (D["lnl"] - lref[D["key"]])
    _, _, vpc, _, _, _ = corrected(D, vch)
    kd = kin.copy()
    for e in eras:
        kd[D["era"] == e] -= kd[D["era"] == e].mean()
    sl = np.polyfit(kd, vpc - vp, 1)[0]
    print(f"CHECK chromatic injection (k = {KCHROM} sin(2 pi t/5.1 d)): v' bias slope vs injected k (era-demeaned) "
          f"{sl:+.4f} (expected -BETA = {-BETA:+.4f}); i.e. bias {sl * KCHROM:+.3f} m/s per {KCHROM} of k")
    nc = np.std(BETA * kk)
    print(f"CHECK noise cost: sd(BETA k_e) {nc:.3f} m/s; BETA x median sigma_k {BETA * np.median(ks):.3f}; formal v error "
          f"median {np.median(se):.3f} m/s" + ("  -> noise added exceeds the formal v error: a gain is implausible"
                                                if BETA * np.median(ks) > np.median(se) else ""))
    if not gate:
        print("GATE FAILED: no scoring.")
        return
    keep = np.array(["20260130" not in e for e in D["era"]])
    head = "SECONDARY (contaminated, no verdict)" if secondary else "PRIMARY"
    un, nm = compare(D, v, se, vp, sep, keep, f"{head}, eras pooled", not secondary)
    if len(eras) > 1:
        for e in eras:
            m = keep & (D["era"] == e)
            if m.sum():
                compare(D, v, se, vp, sep, m, f"  era {e.split('LFCMode')[-1][:8]} (no verdict)", False)
    nk = np.array([np.average(kk[keep & (D["night"] == u)], weights=1 / ks[keep & (D["night"] == u)] ** 2) for u in un])
    seas = np.array([S.season(u) for u in un])
    nk = nk - np.array([nk[seas == s].mean() for s in seas])
    print(f"  r(nightly k, nightly v) {np.corrcoef(nk, nm)[0, 1]:+.3f}")
    am = np.array([float(fits.getheader(os.path.join(proc, f"{f}.proc.fits"), 0).get("AIRMASS1", np.nan))
                   for f in D["files"]])
    for nm_, z in (("airmass", am), ("BERV", D["zb"])):
        ok = np.isfinite(z)
        print(f"  r(k, {nm_}) {np.corrcoef(kk[ok], z[ok])[0, 1]:+.3f}")


if __name__ == "__main__":
    main(*sys.argv[1:])
