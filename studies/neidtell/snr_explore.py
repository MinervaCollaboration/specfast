"""Exploratory (NOT pre-registered): segment excess X vs per-segment S/N.
usage: python snr_explore.py RESULTS_DIR CACHE_DIR  (run after tell.py; reads tell_out.npz)"""
import os, sys
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "1"
import numpy as np
from scipy.stats import rankdata, spearmanr
rdir, cdir = sys.argv[1:3]
t = np.load("tell_out.npz")
segs = [tuple(x) for x in t["segs"]]
X, W, lam = t["X"], t["W"], t["lam"]
days = ["20210502", "20210529", "20240422", "20240517", "20240603"]
meta = np.load(f"{rdir}/e2021_inf_segments.npz")["seg_meta"]
rng_ = {(int(m), int(s)): (int(p0), int(p1)) for m, s, p0, p1, _, _ in meta}
sn = {k: [] for k in segs}
for dd in days:
    c = np.load(f"{cdir}/solar_{dd}.npz")
    om = list(c["orders_m"])
    for k in segs:
        p0, p1 = rng_[k]
        j = om.index(k[0])
        f, v = c["flux"][:, j, p0:p1], c["var"][:, j, p0:p1]
        sn[k].append(np.nanmedian(f / np.sqrt(v)))
SN = np.array([np.mean(sn[k]) for k in segs])
def partial(a, b, c):
    A = np.vstack([np.ones(len(c)), rankdata(c)]).T
    ra = rankdata(a) - A @ np.linalg.lstsq(A, rankdata(a), rcond=None)[0]
    rb = rankdata(b) - A @ np.linalg.lstsq(A, rankdata(b), rcond=None)[0]
    return np.corrcoef(ra, rb)[0, 1]
print(f"rho(X, SN) {spearmanr(X, SN)[0]:+.3f}; rho(SN, lambda) {spearmanr(SN, lam)[0]:+.3f}; rho(SN, W) {spearmanr(SN, W)[0]:+.3f}")
print(f"partial rho(X, SN | lambda) {partial(X, SN, lam):+.3f}; partial rho(X, lambda | SN) {partial(X, lam, SN):+.3f}")
print(f"partial rho(X, SN | W) {partial(X, SN, W):+.3f}; partial rho(X, W | SN) {partial(X, W, SN):+.3f}")
for lo, hi in ((0, 33), (33, 67), (67, 100)):
    a, b = np.percentile(SN, [lo, hi])
    m = (SN >= a) & (SN <= b)
    print(f"S/N tercile {a:5.0f}-{b:5.0f}: mean X {X[m].mean():+.3f} (n {m.sum()})")
