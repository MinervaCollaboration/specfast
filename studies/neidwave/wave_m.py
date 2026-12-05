"""neidwave test M: O(d, s) vs NEID's own daily wavelength changes (README.md).

usage: python wave_m.py LA_CACHE_DIR FIT_G1.npz FIT_G2.npz FIT_G3.npz
Writes O.npz (the target table, reused by arm W) and prints M1, M2.
"""
import os
import sys

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

import numpy as np  # noqa: E402

C = 299792458.0
GREEN = (129, 123, 120, 117)


def zscores(key, segid, v, s):
    w = 1 / s**2
    ku, ki = np.unique(key, return_inverse=True)
    su, si = np.unique(segid, return_inverse=True)
    off = np.zeros(len(su))
    for _ in range(30):
        ve = np.bincount(ki, w * (v - off[si]), len(ku)) / np.bincount(ki, w, len(ku))
        off = np.bincount(si, w * (v - ve[ki]), len(su)) / np.bincount(si, w, len(su))
        off -= np.sum(off * np.bincount(si, w, len(su))) / np.sum(w)
    return v - ve[ki] - off[si]


def target(files):
    """O[(m, s)][day] = mean residual velocity; also segment pixel ranges."""
    O, rng_ = {}, {}
    for f in files:
        d = np.load(f)
        key, om, sg = d["key"], d["order_m"], d["segment"]
        r = zscores(key, om * 100 + sg, d["v"], d["v_sigma"])
        day = np.array([x[:10].replace("-", "") for x in d["date_obs"]])[key]
        for m, s, p0, p1, _, _ in d["seg_meta"]:
            m, s = int(m), int(s)
            rng_[(m, s)] = (int(p0), int(p1))
            k = (om == m) & (sg == s)
            O[(m, s)] = {u: float(np.mean(r[k & (day == u)])) for u in np.unique(day[k])}
    return O, rng_


def boot_days(days, fn, n=2000, seed=0):
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(n):
        out.append(fn(rng.choice(days, len(days))))
    return np.array(out)


def main(cdir, files):
    O, prange = target(files)
    segs = sorted(O)
    days = sorted(next(iter(O.values())).keys())
    # NEID per-day wavelengths
    lnl = {}
    meta = {}
    for u in days:
        z = np.load(f"{cdir}/la_{u}.npz")
        om = list(z["orders_m"])
        for m, s in segs:
            p0, p1 = prange[(m, s)]
            lnl[(m, s, u)] = np.log(z["wref"][om.index(m), p0:p1].astype(np.float64))
        meta[u] = {k: z[k][0] for k in ("wavecal", "driftref", "drift0", "zptdrift", "dq1", "dq2")}
        meta[u]["drift0_med"] = float(np.nanmedian(z["drift0"]))
    raw = {}
    for m, s in segs:
        med = np.median(np.array([lnl[(m, s, u)] for u in days]), axis=0)
        for u in days:
            raw[(m, s, u)] = C * float(np.median(lnl[(m, s, u)] - med))
    dN = {}
    for u in days:
        unif = np.median([raw[(m, s, u)] for m, s in segs])
        for m, s in segs:
            dN[(m, s, u)] = raw[(m, s, u)] - unif
    green = [k for k in segs if k[0] in GREEN]
    ctrl = [k for k in segs if k[0] not in GREEN]

    def arrays(sel, dsel):
        o, n = [], []
        for u in dsel:
            for k in sel:
                if u in O[k]:
                    o.append(O[k][u])
                    n.append(dN[(k[0], k[1], u)])
        return np.array(o), np.array(n)

    def stats(sel, dsel):
        o, n = arrays(sel, dsel)
        if np.std(n) == 0:
            return np.nan, np.nan
        return np.corrcoef(o, n)[0, 1], np.polyfit(n, o, 1)[0]

    np.savez("O.npz", segs=np.array(segs), days=np.array(days),
             O=np.array([[O[k].get(u, np.nan) for u in days] for k in segs]),
             dN=np.array([[dN[(k[0], k[1], u)] for u in days] for k in segs]),
             p0=np.array([prange[k][0] for k in segs]), p1=np.array([prange[k][1] for k in segs]))
    for name, sel in (("green", green), ("control", ctrl)):
        o, n = arrays(sel, days)
        r, b = stats(sel, days)
        bs = boot_days(np.array(days), lambda dd: stats(sel, dd))
        print(f"M1 {name}: n {len(o)}, sd(O) {np.std(o):.2f} m/s, sd(delta_NEID) {np.std(n):.3f} m/s, "
              f"r {r:+.3f} [{np.nanpercentile(bs[:, 0], 2.5):+.3f}, {np.nanpercentile(bs[:, 0], 97.5):+.3f}], "
              f"slope {b:+.2f} [{np.nanpercentile(bs[:, 1], 2.5):+.2f}, {np.nanpercentile(bs[:, 1], 97.5):+.2f}]")
        if name == "green":
            lo, hi = np.nanpercentile(bs[:, 1], [2.5, 97.5])
            if r > 0.5 and lo > 0 and lo <= 1 <= hi:
                v = "NEID's daily solution causes the offsets"
            elif abs(r) < 0.2:
                v = "not in the delivered wavelengths"
            else:
                v = "partial"
            print(f"M1 verdict: {v}")
    print("\nM2 (descriptive): day, green across-segment sd(O) [m/s], WAVECAL, DRIFTREF, drift0 median, zptdrift, dq1, dq2")
    for u in days:
        sd = np.std([O[k][u] for k in green if u in O[k]])
        mm = meta[u]
        print(f"  {u}  {sd:5.1f}  {mm['wavecal']}  {mm['driftref']}  {mm['drift0_med']:+.3f}  "
              f"{float(mm['zptdrift']):+.2f}  {mm['dq1']}  {mm['dq2']}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
