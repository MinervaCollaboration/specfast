"""neidera V2 (README, amendments 1-2): engine run A (delivered) vs run B (era map).

usage: python score_v2.py RUN_A_DIR RUN_B_DIR PROTO_ERAS.npz TAU_EXPOSURES.csv \
                          PROTO_BASE_SEGMENTS.npz PROTO_STATIC_P0.npz P1 P2
Exposure velocities from the engine's segment velocities (vseg, diagonal of
vseg_cov) with one offset per (order, segment, master era); night-to-night
excess as neidtau2 (score.py); paired bootstrap over nights (2,000, seed 0).
Primary: the 23 nights of the 20201216 and 20240902 eras. Segments the engine
returns with zero variance (wholly masked: vseg = block v, cov 0) are no data.
"""
import csv
import os
import sys

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "1"

import numpy as np  # noqa: E402
from astropy.table import Table  # noqa: E402

GREEN = (132, 129, 126, 123, 120, 117)
NSEG = 9


def season(n):
    y, m = int(n[:4]), int(n[5:7])
    return f"{y if m >= 7 else y - 1}B"


def exposure_v(key, v, s, good, grp):
    w = np.where(good, 1 / s**2, 0.0)
    ku, ki = np.unique(key, return_inverse=True)
    gu, gi = np.unique(grp, return_inverse=True)
    off = np.zeros(len(gu))
    v0 = np.where(good, v, 0.0)  # groups with no good segment get offset 0 (weight 0)
    wg = np.bincount(gi, w, len(gu))
    for _ in range(40):
        ve = np.bincount(ki, w * (v0 - off[gi]), len(ku)) / np.bincount(ki, w, len(ku))
        off = np.bincount(gi, w * (v0 - ve[ki]), len(gu)) / np.where(wg > 0, wg, 1.0)
        off -= np.sum(off * wg) / np.sum(w)
    se = 1 / np.sqrt(np.bincount(ki, w, len(ku)))
    return ku, ve, se, v - ve[ki] - off[gi]


def night_stats(v, e, night):
    seas = np.array([season(n) for n in night])
    r = v.copy()
    for s_ in np.unique(seas):
        m = seas == s_
        r[m] -= np.average(r[m], weights=1 / e[m] ** 2)
    un = np.unique(night)
    nm, ne, wr, wf = [], [], [], []
    for u in un:
        m = night == u
        w = 1 / e[m] ** 2
        mu = np.sum(w * r[m]) / np.sum(w)
        nm.append(mu)
        ne.append(np.std(r[m], ddof=1) / np.sqrt(m.sum()) if m.sum() > 1 else np.nan)
        wr += list(r[m] - mu)
        wf += list(e[m])
    return un, np.array(nm), np.array(ne), np.array(wr), np.array(wf)


def excess_of(nm, ne):
    return np.sqrt(max(0.0, np.std(nm) ** 2 - np.nanmean(ne**2)))


def engine_segments(d):
    t = Table.read(os.path.join(d, "blocks.fits"))
    t = t[t["channel"] == "SCI"]
    files = sorted(set(t["file"]))
    fi = {f: i for i, f in enumerate(files)}
    key, om, sg, v, s, good = [], [], [], [], [], []
    for r in t:
        vs = np.asarray(r["vseg"], float)
        cv = np.asarray(r["vseg_cov"], float).reshape(NSEG, NSEG)
        sd = np.sqrt(np.diag(cv))
        for k in range(NSEG):
            key.append(fi[r["file"]])
            om.append(173 - int(r["order"]))
            sg.append(k)
            v.append(vs[k])
            s.append(sd[k])
            good.append(bool(r["converged"]) and np.isfinite(vs[k]) and np.isfinite(sd[k]) and sd[k] > 0.01)
    s = np.array(s)
    return dict(fname=np.array(files), key=np.array(key), order_m=np.array(om), segment=np.array(sg),
                v=np.array(v), v_sigma=np.where(np.isfinite(s) & (s > 0.01), s, 1e9), good=np.array(good))


def proto_segments(paths, keep=None):
    P = [dict(np.load(p)) for p in paths]
    d = {k: np.concatenate([p[k] for p in P]) for k in ("key", "order_m", "segment", "v", "v_sigma", "good")}
    d["fname"] = np.array([str(f).replace(".fits", "") for f in P[0]["fname"]])
    if keep is not None:
        ok = np.array([f in keep for f in d["fname"]])
        new = np.cumsum(ok) - 1
        b = ok[d["key"]]
        d = {**{k: d[k][b] for k in ("key", "order_m", "segment", "v", "v_sigma", "good")},
             "fname": d["fname"][ok]}
        d["key"] = new[d["key"]]
    return d


def analyse(d, era_of, night_of):
    fn = d["fname"]
    era = np.array([era_of[f] for f in fn])[d["key"]]
    sid = d["order_m"] * 100 + d["segment"]
    grp = np.char.add(sid.astype(str), era)
    ku, ve, se, r = exposure_v(d["key"], d["v"], d["v_sigma"], d["good"], grp)
    nights = np.array([night_of[fn[k]] for k in ku])
    eras_k = np.array([era_of[fn[k]] for k in ku])
    return dict(ve=ve, se=se, nights=nights, eras=eras_k, r=r, sid=sid, om=d["order_m"],
                v_sigma=d["v_sigma"], good=d["good"], night_seg=np.array([night_of[f] for f in fn])[d["key"]])


def excess_subset(R, nights_keep):
    m = np.isin(R["nights"], nights_keep)
    un, nm, ne, wr, wf = night_stats(R["ve"][m], R["se"][m], R["nights"][m])
    return un, nm, ne, wr, wf


def paired(RA, RB, nights_keep, label, verdict, rng):
    ua, nma, nea, wra, wfa = excess_subset(RA, nights_keep)
    ub, nmb, neb, wrb, wfb = excess_subset(RB, nights_keep)
    assert np.array_equal(ua, ub)
    xa, xb = excess_of(nma, nea), excess_of(nmb, neb)
    bs = []
    for _ in range(2000):
        i = rng.integers(0, len(ua), len(ua))
        bs.append(excess_of(nmb[i], neb[i]) - excess_of(nma[i], nea[i]))
    lo, hi = np.percentile(bs, [2.5, 97.5])
    print(f"{label}: {len(ua)} nights; excess A {xa:.3f} -> B {xb:.3f} m/s; B - A {xb - xa:+.3f} "
          f"[{lo:+.3f}, {hi:+.3f}]; within-night rms A {np.std(wra):.3f} B {np.std(wrb):.3f} "
          f"(formal {np.sqrt(np.mean(wfa**2)):.3f})"
          + (f" -> {'Reproduces' if hi < 0 else 'no measurable change at exposure level'}" if verdict else ""))
    return xb - xa, lo, hi, xa, xb


def per_order_x(R):
    out = {}
    z = R["r"] / R["v_sigma"]
    for m in np.unique(R["om"]):
        k = (R["om"] == m) & R["good"]
        g = np.char.add(R["sid"][k].astype(str), R["night_seg"][k])
        gu, gi = np.unique(g, return_inverse=True)
        n = np.bincount(gi)
        mu = np.bincount(gi, z[k]) / n
        ok = n > 1
        wi = np.sum(((z[k] - mu[gi]) ** 2)[ok[gi]]) / np.sum(n[ok] - 1) - 1
        bt = np.mean(mu[ok] ** 2) - (1 + wi) / np.mean(n[ok])
        out[int(m)] = (wi, bt)
    return out


def main(da, db, erasp, expo, basep, *stp):
    E = np.load(erasp)
    era_of = {str(f).replace(".fits", ""): str(e) for f, e in zip(E["fname"], E["era"], strict=True)}
    with open(expo) as fh:
        night_of = {r["file_"].replace(".fits", ""): r["night"] for r in csv.DictReader(fh)}
    A, B = engine_segments(da), engine_segments(db)
    assert np.array_equal(A["fname"], B["fname"]), "frame sets differ"
    print(f"engine: {len(A['fname'])} frames; good segments A {A['good'].mean():.3f}, B {B['good'].mean():.3f}")
    RA, RB = analyse(A, era_of, night_of), analyse(B, era_of, night_of)
    rng = np.random.default_rng(0)
    alln = np.unique(RA["nights"])
    n_old = np.unique(RA["nights"][RA["eras"] != "20260130"])
    n_24 = np.unique(RA["nights"][RA["eras"] == "20240902"])
    prim = paired(RA, RB, n_old, "PRIMARY V2 (20201216 + 20240902 eras)", True, rng)
    allr = paired(RA, RB, alln, "all 25 nights (prototype definition; prototype -0.109 [-0.184, -0.015])", False, rng)
    e24 = paired(RA, RB, n_24, "20240902 era only", False, rng)
    for R, lab in ((RA, "A"), (RB, "B")):
        un, nm, ne, _, _ = excess_subset(R, alln)
        s = "; ".join(f"{u}: {x:+.2f} +- {y:.2f}" for u, x, y in zip(un, nm, ne, strict=True)
                      if u in set(R["nights"][R["eras"] == "20260130"]))
        print(f"20260130-era nightly means, run {lab} (all-25 season offsets): {s}")
    # per-order night-to-night X
    xa, xb = per_order_x(RA), per_order_x(RB)
    print("\nper order: X within-night / night-to-night (sigma^2), A -> B")
    for m in sorted(xa, reverse=True):
        tag = " green" if m in GREEN else ""
        print(f"  m{m}{tag}: {xa[m][0]:+.2f} / {xa[m][1]:+.3f} -> {xb[m][0]:+.2f} / {xb[m][1]:+.3f}")
    # engine vs prototype nightly means
    keep = set(A["fname"])
    base = proto_segments([basep], keep)
    stat = proto_segments(stp, keep)
    for (lab, R), (plab, P) in (((("A", RA), ("tau_inf (L1)", base))), (("B", RB), ("prototype static", stat))):
        RP = analyse(P, era_of, night_of)
        u1, m1, *_ = excess_subset(R, alln)
        u2, m2, *_ = excess_subset(RP, alln)
        assert np.array_equal(u1, u2)
        print(f"nightly means engine {lab} vs {plab}: r {np.corrcoef(m1, m2)[0, 1]:+.3f}, rms diff "
              f"{np.std(m1 - m2):.3f} m/s; prototype excess {excess_of(*excess_subset(RP, n_old)[1:3]):.3f} "
              f"(23 nights)")
    return prim, allr, e24


if __name__ == "__main__":
    main(*sys.argv[1:])
