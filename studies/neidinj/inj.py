"""NEID injection test (README.md): split the block residual/formal excess.

usage: python inj.py --work NEID_WORK_DIR --cache DAY_CACHE.npz --out OUT_DIR
                     [--orders 99,117,123,135] [--seeds 1,2,3,4] [--v0 -640]

NEID_WORK_DIR holds the solar runner (sfrun.py: load, build, run), which
builds specfast blocks from cached NEID L1 orders exactly as the solar runs.
"""

import argparse
import copy
import dataclasses
import os
import sys
import time

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

import numpy as np  # noqa: E402

from specfast.config import TemplateConfig  # noqa: E402
from specfast.doppler.template import TemplateSolver  # noqa: E402

STAR = "star"


def cfg(**kw):
    base = dict(mode="infer", iterations=6, tol_mps=0.02, learn_observatory=False, smooth_sigma=0.01)
    base.update(kw)
    return TemplateConfig(**base)


def beta(solver, v_true=None):
    """rms of (block v - exposure v - per-segment offset)/sigma, and, if v_true
    (per key) is given, rms of (block v - v_true[key])/sigma with no offsets."""
    keys = [b.key for b in solver.blocks]
    segs = [b.order for b in solver.blocks]
    v, s = solver.block_v, solver.block_vsig
    ok = np.isfinite(s) & (s > 0)
    vexp = np.array([solver.velocities[k][0] for k in keys])
    r = v - vexp
    off = {}
    for o in set(segs):
        m = ok & np.array([x == o for x in segs])
        off[o] = np.sum(r[m] / s[m] ** 2) / np.sum(1 / s[m] ** 2)
    res = (r - np.array([off[o] for o in segs])) / s
    out = {"beta": float(np.sqrt(np.mean(res[ok] ** 2)))}
    if v_true is not None:
        t = (v - np.array([v_true[k] for k in keys])) / s
        out["beta_true"] = float(np.sqrt(np.mean(t[ok] ** 2)))
    return out


def exposure_ratio(solver, v_true):
    ks = solver.keys
    e = np.array([solver.velocities[k][0] - v_true[k] for k in ks])
    s = np.array([solver.velocities[k][1] for k in ks])
    return float(np.std(e - e.mean(), ddof=1) / np.median(s)), float(np.median(s))


def pixel_stats(solver):
    """Per-pixel normalised residuals with S/N and normalised-depth labels."""
    R, SN, DEP = [], [], []
    for b, p in zip(solver.blocks, solver.params, strict=True):
        g = np.isfinite(b.sigma) & (b.sigma > 0)
        mod = b.model.evaluate(p, b.ctx)
        cont = b.model.pixel_factor(p, b.ctx)
        R.append(((b.data - mod) / b.sigma)[g])
        SN.append((b.data / b.sigma)[g])
        DEP.append((1 - mod / cont)[g])
    return np.concatenate(R), np.concatenate(SN), np.concatenate(DEP)


def binned_rms(r, x, edges):
    idx = np.digitize(x, edges[1:-1])
    return np.array([np.sqrt(np.mean(r[idx == i] ** 2)) if np.any(idx == i) else np.nan
                     for i in range(len(edges) - 1)])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True)
    ap.add_argument("--cache", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--orders", default="99,117,123,135")
    ap.add_argument("--seeds", default="1,2,3,4")
    ap.add_argument("--v0", type=float, default=-640.0)
    a = ap.parse_args()
    sys.path.insert(0, a.work)
    import sfrun  # noqa: E402

    os.makedirs(a.out, exist_ok=True)
    logf = open(os.path.join(a.out, "inj.log"), "a")

    def log(s):
        print(s, flush=True)
        logf.write(s + "\n")
        logf.flush()

    orders = [int(x) for x in a.orders.split(",")]
    d = sfrun.load([a.cache], orders_m=orders)
    blocks, _, meta = sfrun.build(d, "infer", "mask", 0, 1, 1024, orders, a.v0)
    log(f"{len(blocks)} blocks, {len(meta)} segments, {len(d['date_obs'])} exposures")

    # ---- real fit R
    t0 = time.time()
    R, *_ = sfrun.run(blocks, {}, cfg(), log)
    vtrue = {k: R.velocities[k][0] for k in R.keys}
    bR = beta(R)
    log(f"R: beta {bR['beta']:.3f}  ({time.time() - t0:.0f}s)")
    truth_params = copy.deepcopy(R.params)
    truth_flux = copy.deepcopy(R.flux)
    truth_zp = dict(R.zero_point)
    mods = [b.model.evaluate(p, b.ctx) for b, p in zip(R.blocks, truth_params, strict=True)]
    rR, snR, depR = pixel_stats(R)
    sn_edges = np.nanpercentile(snR, np.linspace(0, 100, 11))
    dep_edges = np.array([-np.inf, 0.02, 0.1, 0.25, 0.5, np.inf])
    rows = {"R": (binned_rms(rR, snR, sn_edges), binned_rms(rR, depR, dep_edges))}
    np.savez(os.path.join(a.out, "real.npz"), block_v=R.block_v, block_vsig=R.block_vsig,
             keys=np.array([b.key for b in R.blocks]), sn_edges=sn_edges, dep_edges=dep_edges,
             sn_rms=rows["R"][0], dep_rms=rows["R"][1], beta=bR["beta"])

    results = []
    for seed in (int(x) for x in a.seeds.split(",")):
        rng = np.random.default_rng(seed)
        syn = []
        for b, m in zip(blocks, mods, strict=True):
            g = np.isfinite(b.sigma)
            dat = np.where(g, m + rng.standard_normal(m.shape) * np.where(g, b.sigma, 0), 0.0)
            syn.append(dataclasses.replace(b, data=dat))
        # (a) template fixed at truth, zero points held
        t0 = time.time()
        A = TemplateSolver(syn, {}, cfg(fit_zero_points=False), cache_operators=False)
        A.params = copy.deepcopy(truth_params)
        A.flux = copy.deepcopy(truth_flux)
        A.zero_point = dict(truth_zp)
        A._sync()
        prev = None
        for it in range(4):
            A.nuisance_step()
            v = A.block_v.copy()
            if prev is not None and np.max(np.abs(v - prev)) < 0.02:
                break
            prev = v
        bA = beta(A, vtrue)
        eA, sA = exposure_ratio(A, vtrue)
        log(f"seed {seed} (a): beta {bA['beta']:.3f} beta_true {bA['beta_true']:.3f} "
            f"exposure {eA:.3f} (formal {sA:.3f})  ({time.time() - t0:.0f}s)")
        # (b) infer from a flat start, as R
        t0 = time.time()
        B, *_ = sfrun.run(syn, {}, cfg(), log)
        bB = beta(B, vtrue)
        eB, sB = exposure_ratio(B, vtrue)
        rB, snB, depB = pixel_stats(B)
        rows[f"b{seed}"] = (binned_rms(rB, snB, sn_edges), binned_rms(rB, depB, dep_edges))
        log(f"seed {seed} (b): beta {bB['beta']:.3f} beta_true {bB['beta_true']:.3f} "
            f"exposure {eB:.3f} (formal {sB:.3f})  ({time.time() - t0:.0f}s)")
        results.append((seed, bA["beta"], bA["beta_true"], eA, bB["beta"], bB["beta_true"], eB))
        np.savez(os.path.join(a.out, f"seed{seed}.npz"), res=np.array(results[-1]),
                 a_block_v=A.block_v, a_block_vsig=A.block_vsig, b_block_v=B.block_v,
                 b_block_vsig=B.block_vsig, sn_rms=rows[f"b{seed}"][0], dep_rms=rows[f"b{seed}"][1])

    res = np.array(results)
    log("\nseed  beta_a  beta_a(true)  exp_a  beta_b  beta_b(true)  exp_b")
    for r in res:
        log(f"{int(r[0]):4d}  {r[1]:.3f}   {r[2]:.3f}        {r[3]:.3f}  {r[4]:.3f}   {r[5]:.3f}        {r[6]:.3f}")
    n = len(res)
    mu, se = res.mean(0), res.std(0, ddof=1) / np.sqrt(n) if n > 1 else np.zeros(res.shape[1])
    log("mean  " + "  ".join(f"{m:.3f}+-{s:.3f}" for m, s in zip(mu[1:], se[1:], strict=True)))
    log(f"real beta_R {bR['beta']:.3f}")
    bsn = np.nanmean([rows[k][0] for k in rows if k != "R"], axis=0)
    bdp = np.nanmean([rows[k][1] for k in rows if k != "R"], axis=0)
    log("\n(c) pixel rms by S/N decile: edges " + " ".join(f"{x:.0f}" for x in sn_edges))
    log("  real   " + " ".join(f"{x:.3f}" for x in rows["R"][0]))
    log("  synth  " + " ".join(f"{x:.3f}" for x in bsn))
    log("  ratio  " + " ".join(f"{x:.3f}" for x in rows["R"][0] / bsn))
    log("(c) pixel rms by normalised depth: edges " + " ".join(f"{x}" for x in dep_edges))
    log("  real   " + " ".join(f"{x:.3f}" for x in rows["R"][1]))
    log("  synth  " + " ".join(f"{x:.3f}" for x in bdp))
    log("  ratio  " + " ".join(f"{x:.3f}" for x in rows["R"][1] / bdp))


if __name__ == "__main__":
    main()
