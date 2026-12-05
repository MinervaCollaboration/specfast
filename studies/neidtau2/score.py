"""neidtau2 scoring: B2 (night-to-night excess, paired), per-order split, C2, C3.

usage: python score.py ERAS.npz TAU_EXPOSURES.csv BASE_SEGMENTS.npz PART_C_LOCAL.npz
                       CACHE1 CACHE2 CACHE3 -- ST_P0.npz ST_P1.npz ST_P2.npz
Also writes static_segments.npz + static_exposures.csv for part_a.py.
"""
import csv
import os
import sys

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "1"

import numpy as np  # noqa: E402

C = 299792458.0
GREEN = (129, 123, 120, 117)


def season(n):
    y, m = int(n[:4]), int(n[5:7])
    return f"{y if m >= 7 else y - 1}B"


def exposure_v(key, sid, v, s, good, grp):
    """Joint exposure velocities and per-group segment offsets; returns (ve, se, r)."""
    w = np.where(good, 1 / s**2, 0.0)
    ku, ki = np.unique(key, return_inverse=True)
    gu, gi = np.unique(grp, return_inverse=True)
    off = np.zeros(len(gu))
    for _ in range(40):
        ve = np.bincount(ki, w * (v - off[gi]), len(ku)) / np.bincount(ki, w, len(ku))
        off = np.bincount(gi, w * (v - ve[ki]), len(gu)) / np.bincount(gi, w, len(gu))
        off -= np.sum(off * np.bincount(gi, w, len(gu))) / np.sum(w)
    se = 1 / np.sqrt(np.bincount(ki, w, len(ku)))
    return ve, se, v - ve[ki] - off[gi]


def night_stats(v, e, night):
    seas = np.array([season(n) for n in night])
    r = v.copy()
    for s_ in np.unique(seas):
        m = seas == s_
        r[m] -= np.average(r[m], weights=1 / e[m] ** 2)
    un = np.unique(night)
    nm, ne = [], []
    for u in un:
        m = night == u
        w = 1 / e[m] ** 2
        nm.append(np.sum(w * r[m]) / np.sum(w))
        ne.append(np.std(r[m], ddof=1) / np.sqrt(m.sum()) if m.sum() > 1 else np.nan)
    nm, ne = np.array(nm), np.array(ne)
    return un, nm, ne


def excess_of(nm, ne):
    return np.sqrt(max(0.0, np.std(nm) ** 2 - np.nanmean(ne**2)))


def load_parts(parts):
    P = [np.load(p) for p in parts]
    for p in P[1:]:
        assert np.array_equal(p["fname"], P[0]["fname"])
    cat = {k: np.concatenate([p[k] for p in P]) for k in ("key", "order_m", "segment", "v", "v_sigma", "good")}
    cat["fname"] = P[0]["fname"]
    cat["date_obs"] = P[0]["date_obs"]
    cat["seg_meta"] = np.concatenate([p["seg_meta"] for p in P])
    return cat


def main(eras_p, expo, base_p, cloc_p, caches, parts):
    eras = np.load(eras_p)
    epos = {f: i for i, f in enumerate(eras["fname"])}
    with open(expo) as fh:
        rows = list(csv.DictReader(fh))
    nightf = {r["file"]: r["night"] for r in rows}
    base = dict(np.load(base_p))
    st = load_parts(parts)
    # paired comparison on the common frames (the refit's frame cut kept 122 of tau_inf's 124)
    keep = set(st["fname"])
    extra = [f for f in base["fname"] if f not in keep]
    if extra:
        print(f"baseline restricted to the refit's frames: dropped {extra}")
        oldk = np.array([f in keep for f in base["fname"]])
        newidx = np.cumsum(oldk) - 1
        b = oldk[base["key"]]
        base = {**{k: base[k][b] for k in ("key", "order_m", "segment", "v", "v_sigma", "good")},
                "fname": base["fname"][oldk], "date_obs": base["date_obs"][oldk], "seg_meta": base["seg_meta"]}
        base["key"] = newidx[base["key"]]
    assert set(st["fname"]) == set(base["fname"]), "frame sets differ"
    res = {}
    for name, d, eradef in (("base_2era", base, "date"), ("base_master", base, "master"),
                            ("static_master", st, "master")):
        fn = d["fname"]
        key = d["key"]
        if eradef == "date":
            era = np.array(["A" if x < "2024-03-01" else "B" for x in d["date_obs"]])[key]
        else:
            era = np.array([str(eras["era"][epos[f]]) for f in fn])[key]
        sid = d["order_m"] * 100 + d["segment"]
        grp = np.char.add(sid.astype(str), era)
        ve, se, r = exposure_v(key, sid, d["v"], d["v_sigma"], d["good"], grp)
        ku = np.unique(key)
        night = np.array([nightf[fn[k]] for k in ku])
        un, nm, ne = night_stats(ve, se, night)
        res[name] = dict(un=un, nm=nm, ne=ne, r=r, key=key, sid=sid, om=d["order_m"], sg=d["segment"],
                         v_sigma=d["v_sigma"], good=d["good"], night=np.array([nightf[f] for f in fn])[key],
                         fn=fn, era=era)
        print(f"{name}: night-to-night excess {excess_of(nm, ne):.3f} m/s (rms nightly {np.std(nm):.3f}, "
              f"expected {np.sqrt(np.nanmean(ne ** 2)):.3f}); {len(un)} nights")
    rng = np.random.default_rng(0)
    un = res["static_master"]["un"]
    for b in ("base_2era", "base_master"):
        assert np.array_equal(res[b]["un"], un)
        d0 = excess_of(res["static_master"]["nm"], res["static_master"]["ne"]) - excess_of(res[b]["nm"], res[b]["ne"])
        bs = []
        for _ in range(2000):
            i = rng.integers(0, len(un), len(un))
            bs.append(excess_of(res["static_master"]["nm"][i], res["static_master"]["ne"][i])
                      - excess_of(res[b]["nm"][i], res[b]["ne"][i]))
        lo, hi = np.percentile(bs, [2.5, 97.5])
        tag = " (pre-registered base)" if b == "base_2era" else ""
        print(f"B2 static - {b}{tag}: {d0:+.3f} m/s [{lo:+.3f}, {hi:+.3f}] -> "
              f"{'Improves' if hi < 0 else 'no measurable change at exposure level'}")
    # per-order night-to-night segment X
    print("\nper order: X within-night / night-to-night (sigma^2), base_master -> static_master")
    xs = {}
    for name in ("base_master", "static_master"):
        R = res[name]
        z = R["r"] / R["v_sigma"]
        for m in np.unique(R["om"]):
            k = (R["om"] == m) & R["good"]
            g = np.char.add(R["sid"][k].astype(str), R["night"][k])
            gu, gi = np.unique(g, return_inverse=True)
            n = np.bincount(gi)
            mu = np.bincount(gi, z[k]) / n
            ok = n > 1
            wi = np.sum(((z[k] - mu[gi]) ** 2)[ok[gi]]) / np.sum(n[ok] - 1) - 1
            bt = np.mean(mu[ok] ** 2) - (1 + wi) / np.mean(n[ok])
            xs.setdefault(int(m), []).append((wi, bt))
    for m in sorted(xs, reverse=True):
        (a1, b1), (a2, b2) = xs[m]
        tag = " green" if m in GREEN else ""
        print(f"  m{m}{tag}: {a1:+.2f} / {b1:+.3f} -> {a2:+.2f} / {b2:+.3f}")
    # write static outputs for part_a
    S = res["static_master"]
    np.savez("static_segments.npz", key=st["key"], order_m=st["order_m"], segment=st["segment"], v=st["v"],
             v_sigma=st["v_sigma"], good=st["good"], date_obs=st["date_obs"])
    with open("static_exposures.csv", "w") as fh:
        fh.write("file,night\n")
        for k in np.unique(st["key"]):
            fh.write(f"{st['fname'][k]},{nightf[st['fname'][k]]}\n")
    # C2 and C3 (green, eras with etalon local terms)
    cl = np.load(cloc_p)
    E = {tuple(k): (e, s) for k, e, s in zip(map(tuple, cl["keys"]), cl["E"], cl["S"], strict=True)}
    # delta_NEID per (era, night, m, s): per-frame SCI wavelength vs the era static map, uniform part out
    W, fnc, om = [], [], None
    for c in caches:
        z = np.load(c)
        W.append(z["wave"])
        fnc += list(z["fname"])
        om = list(z["orders_m"])
    W = np.concatenate(W)
    seg_rng = {(int(a), int(b)): (int(p0), int(p1)) for a, b, p0, p1, _, _ in base["seg_meta"]}
    dN = {}
    for i, f in enumerate(fnc):
        if f not in nightf:
            continue
        era = str(eras["era"][epos[f]])
        lam = eras[f"lam_{era}"]
        vals = {}
        for (m, s), (p0, p1) in seg_rng.items():
            j = om.index(m)
            vals[(m, s)] = C * np.nanmedian(np.log(W[i, j, p0:p1] / lam[j, p0:p1]))
        unif = np.median(list(vals.values()))
        for (m, s), x in vals.items():
            dN.setdefault((era, nightf[f], m, s), []).append(x - unif)
    dN = {k: float(np.mean(v)) for k, v in dN.items()}
    # O_S per (era, night, m, s) from the static fit
    O_S = {}
    for i in np.where(S["good"])[0]:
        k = (str(S["era"][i]), S["night"][i], int(S["om"][i]), int(S["sg"][i]))
        O_S.setdefault(k, []).append(S["r"][i])
    O_S = {k: float(np.mean(v)) for k, v in O_S.items()}
    ks = [k for k in E if int(k[2]) in GREEN]
    kk = [(k[0], k[1], int(k[2]), int(k[3])) for k in ks]
    e_ = np.array([E[k][0] for k in ks])
    dn_ = np.array([dN.get(k2, np.nan) for k2 in kk])
    os_ = np.array([O_S.get(k2, np.nan) for k2 in kk])
    g = np.isfinite(dn_) & np.isfinite(os_)
    nights = np.array([k[1] for k in kk])[g]
    r2 = np.corrcoef(e_[g], dn_[g])[0, 1]
    ratio = np.var(os_[g] - e_[g]) / np.var(os_[g])
    bs2, bs3 = [], []
    unn = np.unique(nights)
    for _ in range(2000):
        pick = rng.choice(unn, len(unn))
        idx = np.concatenate([np.where(nights == u)[0] for u in pick])
        bs2.append(np.corrcoef(e_[g][idx], dn_[g][idx])[0, 1])
        bs3.append(np.var(os_[g][idx] - e_[g][idx]) / np.var(os_[g][idx]))
    print(f"\nC2 r(etalon local, delta_NEID), green: {r2:+.3f} [{np.nanpercentile(bs2, 2.5):+.3f}, "
          f"{np.nanpercentile(bs2, 97.5):+.3f}], n {g.sum()} (night, seg); sd delta_NEID {np.std(dn_[g]):.2f}, "
          f"sd E {np.std(e_[g]):.2f} m/s")
    lo, hi = np.percentile(bs3, [2.5, 97.5])
    print(f"C3 var(O_S - E)/var(O_S), green: {ratio:.2f} [{lo:.2f}, {hi:.2f}]; sd O_S {np.std(os_[g]):.2f} m/s -> "
          f"{'the etalon removes the remainder' if (ratio <= 0.5 and hi < 1) else 'not removed'}")


if __name__ == "__main__":
    i = sys.argv.index("--")
    a = sys.argv[1:i]
    main(a[0], a[1], a[2], a[3], a[4:], sys.argv[i + 1:])
