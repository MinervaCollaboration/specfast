"""neidtau2 Part B1 (README.md): the 487-524 nm step vs the master-wavelength change.
Also writes eras.npz (per-frame era, per-era static maps, uniform scales) for B2.

usage: python part_b1.py SEGMENTS.npz L2_DIR CACHE1.npz [CACHE2.npz ...]
"""
import os
import sys

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "1"

import numpy as np  # noqa: E402
from astropy.io import fits  # noqa: E402

C = 299792458.0
OLD, NEW = "20201216", "20240902"


def era_of(path):
    return str(fits.getheader(path, 0).get("DRIFTREF")).split("LFCMode")[1][:8]


def main(seg, l2dir, caches):
    # per-frame wavelengths (all cached orders) and eras
    W, fn, om = [], [], None
    for c in caches:
        z = np.load(c)
        W.append(z["wave"])
        fn += list(z["fname"])
        om = list(z["orders_m"])
    W = np.concatenate(W)
    fn = np.array(fn)
    era = np.array([era_of(os.path.join(l2dir, f)) for f in fn])
    good = np.all(np.isfinite(W) & (W > 0), axis=(1, 2)) | True
    lam = {}
    for e in np.unique(era):
        with np.errstate(invalid="ignore", divide="ignore"):
            lam[e] = np.nanmedian(np.where(W[era == e] > 0, W[era == e], np.nan), axis=0)
    u = np.empty(len(fn))
    for i in range(len(fn)):
        L = lam[era[i]]
        ok = (W[i] > 0) & (L > 0) & np.isfinite(L)
        u[i] = np.median(np.log(W[i][ok] / L[ok]))
    np.savez("eras.npz", fname=fn, era=era, u=u, orders_m=np.array(om),
             **{f"lam_{e}": lam[e] for e in lam})
    print("frames per era:", {e: int((era == e).sum()) for e in np.unique(era)})
    # step per segment from the existing fit
    d = np.load(seg)
    key, sm, sg, v, s, gd = d["key"], d["order_m"], d["segment"], d["v"], d["v_sigma"], d["good"]
    pos = {f: i for i, f in enumerate(fn)}
    fera = np.array([era[pos[f]] for f in d["fname"]])
    w = np.where(gd, 1 / s**2, 0.0)
    sid = sm * 100 + sg
    ku, ki = np.unique(key, return_inverse=True)
    su, si = np.unique(sid, return_inverse=True)
    off = np.zeros(len(su))
    for _ in range(30):
        ve = np.bincount(ki, w * (v - off[si]), len(ku)) / np.bincount(ki, w, len(ku))
        off = np.bincount(si, w * (v - ve[ki]), len(su)) / np.bincount(si, w, len(su))
        off -= np.sum(off * np.bincount(si, w, len(su))) / np.sum(w)
    r = v - ve[ki] - off[si]
    be = fera[key]
    meta = {(int(a), int(b)): (int(p0), int(p1)) for a, b, p0, p1, _, _ in d["seg_meta"]}
    steps, deltas, labs = [], [], []
    for (m, sgi), (p0, p1) in sorted(meta.items()):
        k = (sm == m) & (sg == sgi) & gd
        a, b = k & (be == NEW), k & (be == OLD)
        if a.sum() < 5 or b.sum() < 5:
            continue
        st = np.sum(r[a] * w[a]) / np.sum(w[a]) - np.sum(r[b] * w[b]) / np.sum(w[b])
        j = om.index(m)
        dl = C * np.nanmedian(np.log(lam[NEW][j, p0:p1] / lam[OLD][j, p0:p1]))
        steps.append(st)
        deltas.append(dl)
        labs.append((m, sgi, 0.5 * (p0 + p1)))
    steps, deltas = np.array(steps), np.array(deltas)
    deltas = deltas - np.median(deltas)
    rr = np.corrcoef(steps, deltas)[0, 1]
    b = np.polyfit(deltas, steps, 1)[0]
    rng = np.random.default_rng(0)
    bs = []
    for _ in range(2000):
        i = rng.integers(0, len(steps), len(steps))
        bs.append((np.corrcoef(steps[i], deltas[i])[0, 1], np.polyfit(deltas[i], steps[i], 1)[0]))
    bs = np.array(bs)
    lo, hi = np.percentile(bs[:, 1], [2.5, 97.5])
    print(f"B1: {len(steps)} segments; sd(step) {np.std(steps):.2f} m/s; sd(Delta) {np.std(deltas):.2f} m/s; "
          f"r {rr:+.3f} [{np.percentile(bs[:, 0], 2.5):+.3f}, {np.percentile(bs[:, 0], 97.5):+.3f}]; "
          f"slope {b:+.2f} [{lo:+.2f}, {hi:+.2f}]")
    v_ = ("the master change carries the step" if (rr > 0.5 and lo > 0 and lo <= 1 <= hi)
          else "not the master" if abs(rr) < 0.2 else "partial")
    print(f"B1 verdict: {v_}")
    print("per segment: m seg  step  Delta  (m/s)")
    for (m, sgi, _), st, dl in zip(labs, steps, deltas, strict=True):
        print(f"  {m} {sgi}  {st:+6.2f}  {dl:+6.2f}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3:])
