"""chromatic1 Step 0 (PREREG.md sha256 5aae12f3...): is neidsun C2's r(nightly k, nightly RV) = -0.52
consistent with noise through the exact C2 pipeline?

usage: python step0.py A2_RUN_DIR PROTO_ERAS.npz TAU_EXPOSURES.csv [NDRAW]
Pieces are redrawn from their formal v_err about the fitted ACHROMATIC model (exposure velocity +
per-(order, piece, era) offset, k = 0): "about the fitted model" without the term under test. Both C2
fits (WLS slope with its own offsets; score_v2.analyse) and the C2 nightly aggregation are rerun
per draw. Also reported: pure noise (model = 0). Decision (PREREG): |z| < 2 -> STOP.
"""
import csv
import os
import sys

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

import numpy as np  # noqa: E402
from astropy.table import Table  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "neidera2", "studies", "neidera"))
import score_v2 as S  # noqa: E402


class C2:
    def __init__(self, a2dir, erasp, expo):
        E = np.load(erasp)
        self.era_of = {str(f).replace(".fits", ""): str(e) for f, e in zip(E["fname"], E["era"], strict=True)}
        with open(expo) as fh:
            self.night_of = {r["file_"].replace(".fits", ""): r["night"] for r in csv.DictReader(fh)}
        t = Table.read(f"{a2dir}/blocks.fits")
        t = t[t["channel"] == "SCI"]
        self.files = sorted(set(t["file"]))
        fi = {f: i for i, f in enumerate(self.files)}
        key = np.array([fi[f] for f in t["file"]])
        v, sd = np.asarray(t["v"], float), np.asarray(t["v_err"], float)
        good = np.asarray(t["converged"], bool) & np.isfinite(v) & np.isfinite(sd) & (sd > 0.01)
        self.good = good
        self.v_all = v
        lamc = (np.asarray(t["l1"], float) + np.asarray(t["l2"], float)) / 2
        era = np.array([self.era_of[f] for f in self.files])[key]
        self.key_all, self.sd_all = key, sd
        self.om_all = 173 - np.asarray(t["order"], int)
        self.sub_all = np.asarray(t["sub"], int)
        pid = np.char.add((np.asarray(t["order"]) * 100 + np.asarray(t["sub"])).astype(str), era)
        self.x = (5500.0 / lamc - 1)[good]
        self.key = key[good]
        self.sd = sd[good]
        self.pu, self.pi = np.unique(pid[good], return_inverse=True)
        self.nights = np.array([self.night_of[f] for f in self.files])
        self.eras = np.array([self.era_of[f] for f in self.files])
        self.keepn = np.unique(self.nights[self.eras != "20260130"])

    def kfit(self, v):
        key, x, pi, w, ne = self.key, self.x, self.pi, 1 / self.sd**2, len(self.files)
        o = np.zeros(len(self.pu))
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
        return b, np.sqrt(Sw / det)

    def r_of(self, vgood):
        kk, ks = self.kfit(vgood)
        vall = self.v_all.copy()
        vall[self.good] = vgood
        d = dict(fname=np.array(self.files), key=self.key_all, order_m=self.om_all, segment=self.sub_all,
                 v=np.where(self.good, vall, 0.0), v_sigma=np.where(self.good, self.sd_all, 1e9), good=self.good)
        R = S.analyse(d, self.era_of, self.night_of)
        un, nm, ne_, _, _ = S.excess_subset(R, self.keepn)
        nk = np.array([np.average(kk[self.nights == u], weights=1 / ks[self.nights == u] ** 2) for u in un])
        seas = np.array([S.season(u) for u in un])
        nk = nk - np.array([nk[seas == s].mean() for s in seas])
        return np.corrcoef(nk, nm)[0, 1], R

    def achromatic_model(self, R):
        """Fitted achromatic model per good piece: exposure velocity + offset (from analyse's residual r)."""
        return self.v_all[self.good] - R["r"][self.good]


def main(a2dir, erasp, expo, ndraw=1000):
    ndraw = int(ndraw)
    c = C2(a2dir, erasp, expo)
    v0 = c.v_all[c.good]
    r_obs, R = c.r_of(v0)
    print(f"Step 0: {len(c.files)} exposures, {len(c.keepn)} nights, {c.good.sum()} pieces; observed r {r_obs:+.3f} "
          f"(neidsun C2 -0.516)")
    model = c.achromatic_model(R)
    rng = np.random.default_rng(0)
    out = {}
    for lab, base in (("about the fitted achromatic model (decision)", model), ("pure noise (reported)", 0 * model)):
        rs = np.array([c.r_of(base + rng.normal(0, c.sd))[0] for _ in range(ndraw)])
        z = (r_obs - rs.mean()) / rs.std()
        lo, hi = np.percentile(rs, [2.5, 97.5])
        print(f"  {lab}: {ndraw} draws; noise r mean {rs.mean():+.3f}, sd {rs.std():.3f}, 95% [{lo:+.3f}, {hi:+.3f}]; "
              f"z {z:+.2f}; P(r_noise <= r_obs) {np.mean(rs <= r_obs):.4f}")
        out[lab] = z
    z = out["about the fitted achromatic model (decision)"]
    print("  -> " + ("STOP: the C2 correlation is consistent with noise through the C2 pipeline; close."
                     if abs(z) < 2 else "NOT consistent with noise (|z| >= 2): proceed to the held-out star."))


if __name__ == "__main__":
    main(*sys.argv[1:])
