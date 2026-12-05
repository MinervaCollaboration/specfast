"""neidtau2 Part A: split-half test of the within-night gap (README.md).

usage: python part_a.py SEGMENTS.npz EXPOSURES.csv [ERA_BREAK=2024-03-01]
SEGMENTS.npz: per-block key, order_m, segment, v, v_sigma, good, date_obs (as tau_inf).
EXPOSURES.csv: one row per key in key order, with a 'night' column.
"""
import csv
import os
import sys

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "1"

import numpy as np  # noqa: E402


def offsets_and_halves(d, brk, split):
    key, om, sg, v, s, good = d["key"], d["order_m"], d["segment"], d["v"], d["v_sigma"], d["good"]
    date = d["date_obs"]
    era = np.array(["A" if date[k] < brk else "B" for k in key])
    seg = np.char.add((om * 100 + sg).astype(str), era)
    w = np.where(good, 1 / s**2, 0.0)
    ku, ki = np.unique(key, return_inverse=True)
    su, si = np.unique(seg, return_inverse=True)
    off = np.zeros(len(su))
    for _ in range(30):
        ve = np.bincount(ki, w * (v - off[si]), len(ku)) / np.bincount(ki, w, len(ku))
        off = np.bincount(si, w * (v - ve[ki]), len(su)) / np.bincount(si, w, len(su))
        off -= np.sum(off * np.bincount(si, w, len(su))) / np.sum(w)
    vc = v - off[si]
    if split == "S":
        h = sg % 2 == 0
    else:
        orders = np.unique(om)
        rank = {o: i for i, o in enumerate(orders)}
        h = np.array([rank[o] % 2 == 0 for o in om])
    out = []
    for sel in (h, ~h):
        W = np.bincount(ki[sel], w[sel], len(ku))
        out.append((np.bincount(ki[sel], (vc * w)[sel], len(ku)) / W, 1 / np.sqrt(W)))
    W = np.bincount(ki, w, len(ku))
    full = (np.bincount(ki, vc * w, len(ku)) / W, 1 / np.sqrt(W))
    return out, full, ku


def main(seg, expo, brk="2024-03-01"):
    d = np.load(seg)
    with open(expo) as fh:
        night = np.array([r["night"] for r in csv.DictReader(fh)])
    print(f"{len(night)} exposures, {len(np.unique(night))} nights")
    for split in ("S", "O"):
        (A, sA), (B, sB), (F, sF), ku = *offsets_and_halves(d, brk, split)[0], *offsets_and_halves(d, brk, split)[1:]
        nt = night[ku]
        rA, rB, rF, dd = [], [], [], []
        for u in np.unique(nt):
            m = nt == u
            if m.sum() < 2:
                continue
            n = m.sum()
            f = np.sqrt(n / (n - 1))  # unbiased within-night residuals
            rA.append((A[m] - A[m].mean()) * f)
            rB.append((B[m] - B[m].mean()) * f)
            rF.append((F[m] - F[m].mean()) * f)
            dd.append(np.sqrt(sA[m] ** 2 + sB[m] ** 2) / 2)
        rA, rB, rF, dd = (np.concatenate(x) for x in (rA, rB, rF, dd))
        rho = np.std((rA - rB) / 2) / np.sqrt(np.mean(dd**2))
        c = np.mean(rA * rB)
        com = np.sign(c) * np.sqrt(abs(c))
        print(f"split {split}: within-night rms full {np.sqrt(np.mean(rF ** 2)):.3f} (formal {np.sqrt(np.mean(sF ** 2)):.3f}); "
              f"rho {rho:.2f}; common {com:.3f} m/s; r(A,B) {np.corrcoef(rA, rB)[0, 1]:+.2f}; n {len(rA)}")


if __name__ == "__main__":
    main(*sys.argv[1:])
