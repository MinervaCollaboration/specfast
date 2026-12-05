"""neidtau2 Part B2: tau_inf's fit with static per-era wavelength maps (README.md).

usage: python fit_b2.py --work NEID_WORK_DIR --eras eras.npz --caches C1 C2 C3
                        --orders 150,147,... --part k/3 --out OUT.npz [--v0 -16600]
Without --static, wavelengths are NEID's per-frame L1 (as tau_inf). Output: as sfrun.py.
"""
import argparse
import os
import sys
import time

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

import numpy as np  # noqa: E402

from specfast.config import TemplateConfig  # noqa: E402
from specfast.conventions import C_MPS, measured_redshift  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True)
    ap.add_argument("--eras", required=True)
    ap.add_argument("--caches", nargs="+", required=True)
    ap.add_argument("--orders", required=True)
    ap.add_argument("--part", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--v0", type=float, default=-16600.0)
    ap.add_argument("--static", action="store_true")
    a = ap.parse_args()
    sys.path.insert(0, a.work)
    import sfrun  # noqa: E402

    k, n = (int(x) for x in a.part.split("/"))
    orders = [int(x) for x in a.orders.split(",")]
    logf = open(a.out.replace(".npz", ".log"), "w")

    def log(s):
        print(s, flush=True)
        logf.write(s + "\n")
        logf.flush()

    d = sfrun.load(a.caches, None, (k, n), orders, 0.8)
    eras = np.load(a.eras)
    pos = {f: i for i, f in enumerate(eras["fname"])}
    em = list(eras["orders_m"])
    fera = np.array([eras["era"][pos[f]] for f in d["fname"]])
    if a.static:
        for i, f in enumerate(d["fname"]):
            lam = eras[f"lam_{fera[i]}"]
            u = eras["u"][pos[f]]
            for j, m in enumerate(d["orders_m"]):
                d["wave"][i, j] = lam[em.index(int(m))] * np.exp(u)
    t0 = time.time()
    blocks, prior, meta = sfrun.build(d, "infer", "mask", k, n, 1024, orders, a.v0)
    for key_ in sfrun.PER_ORDER:
        d.pop(key_)
    log(f"{len(blocks)} blocks, {len(meta)} segments, {len(d['date_obs'])} exposures, static {a.static}")
    cfg = TemplateConfig(mode="infer", iterations=6, tol_mps=0.02, learn_observatory=False,
                         smooth_sigma=0.01)
    solver, report, msgs, it, conv = sfrun.run(blocks, prior, cfg, log)
    keys = np.array([b.key for b in blocks])
    zb = np.array([b.ctx.z_bary for b in blocks])
    np.savez(a.out, key=keys, order_m=np.array([b.order[0] for b in blocks]),
             segment=np.array([b.order[1] for b in blocks]), v=solver.block_v,
             v_sigma=solver.block_vsig, good=np.isfinite(solver.block_vsig),
             z_bary=zb, cz_meas=C_MPS * measured_redshift(solver.block_v, zb),
             seg_meta=np.array(meta), date_obs=d["date_obs"], fname=d["fname"], era=fera,
             iterations=it, converged=conv)
    log(f"done: {it} sweeps, converged {conv}, {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
