"""neidtau2 Part C (README.md + amendment): etalon lines in the CAL fibre.

usage: python part_c.py ERAS.npz L2_DIR TAU_EXPOSURES.csv TAU_SEGMENTS.npz [B2_P0.npz B2_P1.npz B2_P2.npz]
Measures etalon centroids (specfast.wavecal), fits the stable model per era (bilinear
drift, V1) and one local term per (frame, segment) (V2), and prints C1, C2, line
density and (with the B2 fits) C3.
"""
import csv
import os
import sys

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "1"

import numpy as np  # noqa: E402
from astropy.io import fits  # noqa: E402

from specfast import wavecal as wc  # noqa: E402

C = 299792458.0
GREEN = (129, 123, 120, 117)
ORDERS = (141, 135, 129, 123, 120, 117, 111, 108, 102, 99)
FLOOR = 0.003


def peaks(fl, sep=5):
    f = np.nan_to_num(fl)
    thr = 0.25 * np.percentile(f, 99)
    c = np.where((f[1:-1] > f[:-2]) & (f[1:-1] >= f[2:]) & (f[1:-1] > thr))[0] + 1
    c = c[np.argsort(-f[c])]
    taken = []
    for x in c:
        if all(abs(x - t) >= sep for t in taken):
            taken.append(x)
    return np.sort(np.array(taken, int))


def main(eras_path, l2dir, expo, segs, b2=()):
    eras = np.load(eras_path)
    with open(expo) as fh:
        rows = list(csv.DictReader(fh))
    fnames = [r["file"] for r in rows]
    night = {r["file"]: r["night"] for r in rows}
    pos = {f: i for i, f in enumerate(eras["fname"])}
    fera = {f: str(eras["era"][pos[f]]) for f in fnames}
    sd = np.load(segs)
    seg_rng = {(int(a), int(b)): (int(p0), int(p1)) for a, b, p0, p1, _, _ in sd["seg_meta"]
               if int(a) in ORDERS}
    segs_l = sorted(seg_rng)
    # read CAL fibre + SCI wavelengths once
    cal = {}
    for f in fnames:
        with fits.open(os.path.join(l2dir, f), memmap=False) as h:
            idx = [173 - m for m in ORDERS]
            cal[f] = dict(flux=h["CALFLUX"].data[idx].astype(float),
                          var=h["CALVAR"].data[idx].astype(float),
                          wave=h["CALWAVE"].data[idx].astype(float),
                          sciw=h["SCIWAVE"].data[idx].astype(float))
    gi = [ORDERS.index(m) for m in GREEN]
    out_rows = []
    density = {}
    for era in sorted(set(fera.values())):
        fr = [f for f in fnames if fera[f] == era]
        snr = []
        for f in fr:
            fl, va = cal[f]["flux"][gi], cal[f]["var"][gi]
            snr.append(np.nansum(fl) / np.sqrt(np.nansum(np.where(np.isfinite(va), va, 0))))
        ref = fr[int(np.argmax(snr))]
        lw, lo = [], []
        for j, m in enumerate(ORDERS):
            p = peaks(cal[ref]["flux"][j])
            lw += list(cal[ref]["wave"][j][p])
            lo += [m] * len(p)
        lw, lo = np.array(lw), np.array(lo)
        L, F, E, O, X, XE = [], [], [], [], [], []
        for e, f in enumerate(fr):
            for j, m in enumerate(ORDERS):
                sel = np.where(lo == m)[0]
                ids, xg = wc.identify_lines(cal[f]["wave"][j], lw[sel])
                if len(ids) == 0:
                    continue
                fl = cal[f]["flux"][j]
                va = cal[f]["var"][j]
                sig = np.where(np.isfinite(va) & (va > 0) & np.isfinite(fl), np.sqrt(np.abs(va)), np.inf)
                lf = wc.fit_lines(np.nan_to_num(fl), sig, xg)
                ok = lf.ok & np.isfinite(lf.x0) & np.isfinite(lf.x0_err)
                L += list(sel[ids][ok])
                F += [1] * ok.sum()
                E += [e] * ok.sum()
                O += [m] * ok.sum()
                X += list(lf.x0[ok])
                XE += list(lf.x0_err[ok])
        if len(X) < 100:
            print(f"era {era}: {len(X)} line measurements; untestable")
            continue
        meas = wc.LineMeasurements(np.array(L), np.array(F), np.array(E), np.array(O),
                                   np.array(X), np.array(XE))
        sc = wc.Scaling(0.0, 9215.0, float(min(ORDERS)), float(max(ORDERS)))
        try:
            model = wc.fit_stable_model(meas, lw, sc, ref_fibre=1)
        except ValueError as ex:
            print(f"era {era}: ref {ref}, {len(fr)} frames, {len(X)} measurements; untestable ({ex})")
            continue
        print(f"era {era}: ref {ref}, {len(fr)} frames, {len(lw)} candidate lines, "
              f"{len(X)} measurements, model lines {model.n_lines}, rms {model.rms_px:.4f} px")
        # V1 residuals and V2 local terms
        for e, f in enumerate(fr):
            k = meas.exposure == e
            rr = np.array([model.reference.get((int(a), int(b), 1), (np.nan, np.nan))[0]
                           for a, b in zip(meas.line[k], meas.order[k], strict=True)])
            res = meas.x[k] - rr - model.drift_px(model.drift[e], meas.x[k], meas.order[k])
            e2 = meas.x_err[k] ** 2 + FLOOR**2
            for (m, s), (p0, p1) in seg_rng.items():
                q = (meas.order[k] == m) & (meas.x[k] >= p0) & (meas.x[k] < p1) & np.isfinite(res)
                q &= np.abs(res) < 5 * np.sqrt(e2)  # V1 clip as the model's
                n = int(q.sum())
                density.setdefault((era, m, s), []).append(n)
                if n < 3:
                    continue
                w = 1 / e2[q]
                loc = float(np.sum(w * res[q]) / w.sum())
                lerr = float(1 / np.sqrt(w.sum()))
                j = ORDERS.index(m)
                sw = cal[f]["sciw"][j][p0:p1]
                dvdx = C * float(np.nanmedian(np.diff(np.log(sw))))
                out_rows.append((era, f, night[f], m, s, loc * dvdx, abs(lerr * dvdx)))
    # density table
    print("\nline density per segment (median lines per frame; era: m seg n)")
    for (era, m, s), ns in sorted(density.items()):
        if m in GREEN:
            print(f"  {era} m{m} s{s}: {np.median(ns):.0f} (min {min(ns)})")
    if not out_rows:
        return
    era_a = np.array([r[0] for r in out_rows])
    f_a = np.array([r[1] for r in out_rows])
    n_a = np.array([r[2] for r in out_rows])
    m_a = np.array([r[3] for r in out_rows])
    s_a = np.array([r[4] for r in out_rows])
    E_a = np.array([r[5] for r in out_rows])
    S_a = np.array([r[6] for r in out_rows])
    # centring: minus frame mean over segments, minus (era, segment) mean
    for f in np.unique(f_a):
        k = f_a == f
        E_a[k] -= np.mean(E_a[k])
    for era in np.unique(era_a):
        for m, s in set(zip(m_a[era_a == era], s_a[era_a == era], strict=True)):
            k = (era_a == era) & (m_a == m) & (s_a == s)
            E_a[k] -= np.mean(E_a[k])
    # night means
    tab = {}
    for i in range(len(E_a)):
        tab.setdefault((era_a[i], n_a[i], m_a[i], s_a[i]), []).append((E_a[i], S_a[i]))
    nm = {k: (np.mean([x[0] for x in v]), np.sqrt(np.sum([x[1] ** 2 for x in v])) / len(v))
          for k, v in tab.items()}
    np.savez("part_c_local.npz", keys=np.array([list(map(str, k)) for k in nm]),
             E=np.array([v[0] for v in nm.values()]), S=np.array([v[1] for v in nm.values()]))
    rng = np.random.default_rng(0)
    for name, sel in (("green", GREEN), ("control", tuple(m for m in ORDERS if m not in GREEN))):
        ks = [k for k in nm if k[2] in sel]
        if not ks:
            continue
        nights = np.unique([k[1] for k in ks])

        def q(nset):
            e = np.concatenate([[nm[k][0] for k in ks if k[1] == u] for u in nset])
            s = np.concatenate([[nm[k][1] for k in ks if k[1] == u] for u in nset])
            return np.var(e) / np.mean(s**2), np.std(e), np.sqrt(np.mean(s**2))

        q0, sde, sdf = q(nights)
        bs = np.array([q(rng.choice(nights, len(nights)))[0] for _ in range(2000)])
        lo, hi = np.percentile(bs, [2.5, 97.5])
        print(f"C1 {name}: night-segment local term sd {sde:.2f} m/s vs formal {sdf:.2f}; "
              f"Q {q0:.2f} [{lo:.2f}, {hi:.2f}], {len(ks)} (night, seg) over {len(nights)} nights")
        if name == "green":
            v = ("real local distortion present" if (q0 >= 2 and lo > 1)
                 else "none beyond noise" if lo <= 1 else "intermediate")
            print(f"C1 verdict: {v}")


if __name__ == "__main__":
    main(*sys.argv[1:5], b2=tuple(sys.argv[5:]))
