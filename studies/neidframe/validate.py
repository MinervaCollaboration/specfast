"""Check the frame discriminator on injected patterns (before the real verdict).

usage: python validate.py OUT_DIR G1.npz [G2.npz ...]
Writes copies of the fit outputs with U replaced by
  det:  a static pixel-scale detector pattern (rms 1e-3) + photon noise
  star: a stellar-frame pattern (Gaussian-smoothed, ~3 px, rms 1e-3) + photon noise
  noise: photon noise only
then runs analyze.main on each.
"""
import os
import sys

import numpy as np
from scipy.ndimage import gaussian_filter1d

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze  # noqa: E402
from specfast.conventions import measured_redshift  # noqa: E402

AMP = 1e-3


def fake(path, kind, out, rng):
    d = dict(np.load(path))
    U, W = d["U"].copy(), d["W"]
    om, sg, key, p0 = d["order_m"], d["segment"], d["key"], d["p0"]
    orders = list(d["orders"])
    seg_len = {(int(a), int(b)): int(c) - int(p) for a, b, p, c, _, _ in d["seg_meta"]}
    for sid in np.unique(om * 100 + sg):
        m, s = int(sid // 100), int(sid % 100)
        idx = np.where((om == m) & (sg == s))[0]
        n = seg_len[(m, s)]
        j = orders.index(m)
        pp0 = int(p0[idx[0]])
        dl = float(np.nanmedian(np.diff(np.log(d["wave0"][j, pp0:pp0 + n]))))
        e = key[idx]
        zm = measured_redshift(d["exp_v"][e], d["zb"][e, 173 - m])
        delta = (np.log1p(zm) - d["lnscale"][e, j]) / dl
        pat_det = rng.standard_normal(n)
        pat_det *= AMP / pat_det.std()
        fine = np.arange(-20, n + 20, 0.05)
        sraw = gaussian_filter1d(rng.standard_normal(len(fine)), 1.3 / 0.05)
        sraw *= AMP / sraw.std()
        for r, i in enumerate(idx):
            w = W[i, :n].astype(float)
            noise = np.where(w > 0, rng.standard_normal(n) / np.sqrt(np.maximum(w, 1e-30)), 0)
            if kind == "det":
                sig = pat_det
            elif kind == "star":
                sig = np.interp(np.arange(n) - delta[r], fine, sraw)
            else:
                sig = 0.0
            U[i, :n] = np.where(w > 0, sig + noise, np.nan)
    d["U"] = U
    np.savez(out, **d)


def main(outdir, files):
    os.makedirs(outdir, exist_ok=True)
    rng = np.random.default_rng(7)
    for kind in ("det", "star", "noise"):
        outs = []
        for f in files:
            o = os.path.join(outdir, f"{kind}_{os.path.basename(f)}")
            fake(f, kind, o, rng)
            outs.append(o)
        print(f"===== injected: {kind}")
        analyze.main(outs)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
