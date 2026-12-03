"""neidwave arm S: the neidframe fit (copied from studies/neidframe/fit.py) with each
frame's SCI wavelengths replaced by a static era map x a uniform per-frame scale
(README.md, addendum). Without --static it is identical to the neidframe fit.

usage: python fit.py --work NEID_WORK_DIR --cache-dir LA_CACHE_DIR --orders 141,135,129
                     --out OUT.npz [--v0 -640]

NEID_WORK_DIR holds the solar runner (sfrun.py: build, run, quality). The
line-atlas caches (scripts/neid_lbl_cache.py) store wavelengths as a reference
frame x a per-frame scale, the telluric model as uint16 depth, one blaze per day.
"""
import argparse
import os
import sys
import time

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

import numpy as np  # noqa: E402

from specfast.config import TemplateConfig  # noqa: E402

DAYS = ["20250213", "20250227", "20250321", "20250328", "20250413", "20250425", "20250502",
        "20250511", "20250609", "20250617", "20250715", "20250824", "20251021", "20251113",
        "20251128"]
# 20251218 dropped after the first fit, before any frame statistic was computed: its
# wavelengths are not the era master (header drift 83 m/s vs 1-4 m/s on the other days,
# reference wavelengths offset non-uniformly across orders; block z rms 13-20).
SCALARS = ("zb", "date_obs", "extsnr", "meter_cv", "wscale", "zen", "airmass")


def static_map(cache_dir):
    """Per-pixel median over the days of NEID's daily wavelengths (all cached orders)."""
    return np.median(np.array([np.load(f"{cache_dir}/la_{day}.npz")["wref"].astype(np.float64)
                               for day in DAYS]), axis=0)


def load(cache_dir, orders, static=False):
    lmed = static_map(cache_dir) if static else None
    parts = []
    for day in DAYS:
        z = np.load(f"{cache_dir}/la_{day}.npz")
        if z["wfull"].shape[0]:
            raise SystemExit(f"{day}: frames with full wavelengths; not handled")
        om = list(z["orders_m"])
        jj = [om.index(m) for m in orders]
        n = len(z["date_obs"])
        var = z["var"][:, jj].astype(np.float64)
        p = {k: z[k] for k in SCALARS}
        p["flux"] = z["flux"][:, jj].astype(np.float64)
        p["var"] = var
        p["mask"] = (~np.isfinite(var)).astype(np.uint8)
        if static:
            # per frame: lambda_e = wref_day x (1 + wscale_e) over all orders; uniform part u_e
            ok_ = (z["wref"] > 0) & (lmed > 0)
            base = np.median(np.log(z["wref"][ok_] / lmed[ok_]))
            u = base + np.log1p(z["wscale"])
            p["wave"] = lmed[jj][None] * np.exp(u)[:, None, None]
        else:
            p["wave"] = z["wref"][jj][None] * (1.0 + z["wscale"][:, None, None])
        p["blaze"] = np.broadcast_to(z["blaze"][jj].astype(np.float64), (n,) + var.shape[1:]).copy()
        p["tell"] = 1.0 - z["tell"][:, jj].astype(np.float64) / 65535.0
        # frame cut, as the solar runs (sfrun.quality, per day)
        snr, cv = p["extsnr"], p["meter_cv"]
        ok = snr >= 0.8 * np.nanpercentile(snr, 90)
        if np.any(ok & np.isfinite(cv)):
            ok &= ~(cv > 1.3 * np.nanmedian(cv[ok]))
        parts.append({k: v[ok] for k, v in p.items()})
    d = {k: np.concatenate([q[k] for q in parts]) for k in parts[0]}
    d["orders_m"] = np.array(orders)
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True)
    ap.add_argument("--cache-dir", required=True)
    ap.add_argument("--orders", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--v0", type=float, default=-640.0)
    ap.add_argument("--static", action="store_true")
    a = ap.parse_args()
    sys.path.insert(0, a.work)
    import sfrun  # noqa: E402

    orders = [int(x) for x in a.orders.split(",")]
    logf = open(a.out.replace(".npz", ".log"), "w")

    def log(s):
        print(s, flush=True)
        logf.write(s + "\n")
        logf.flush()

    d = load(a.cache_dir, orders, a.static)
    t0 = time.time()
    blocks, _, meta = sfrun.build(d, "infer", "mask", 0, 1, 1024, orders, a.v0)
    log(f"{len(blocks)} blocks, {len(meta)} segments, {len(d['date_obs'])} frames, build {time.time() - t0:.0f}s")
    cfg = TemplateConfig(mode="infer", iterations=6, tol_mps=0.02, learn_observatory=False,
                         smooth_sigma=0.01)
    solver, report, msgs, it, conv = sfrun.run(blocks, {}, cfg, log)
    log(f"separability: {report}")
    nb = len(blocks)
    npx = max(len(b.data) for b in blocks)
    U = np.full((nb, npx), np.nan, np.float32)
    Wt = np.zeros((nb, npx), np.float32)
    Z = np.full((nb, npx), np.nan, np.float32)  # normalised residual
    SN = np.full((nb, npx), np.nan, np.float32)
    for i, (b, p) in enumerate(zip(solver.blocks, solver.params, strict=True)):
        m = b.model.evaluate(p, b.ctx)
        g = np.isfinite(b.sigma) & (b.sigma > 0) & (m > 0)
        n = len(b.data)
        U[i, :n][g] = ((b.data - m) / m)[g]
        Wt[i, :n][g] = ((m / b.sigma) ** 2)[g]
        Z[i, :n][g] = ((b.data - m) / b.sigma)[g]
        SN[i, :n][g] = (b.data / b.sigma)[g]
    seg_of = {(int(mm), int(s)): (int(p0), int(p1)) for mm, s, p0, p1, _, _ in meta}
    om = np.array([b.order[0] for b in blocks])
    sg = np.array([b.order[1] for b in blocks])
    np.savez(a.out, key=np.array([b.key for b in blocks]), order_m=om, segment=sg,
             p0=np.array([seg_of[(o, s)][0] for o, s in zip(om, sg, strict=True)]),
             v=solver.block_v, v_sigma=solver.block_vsig,
             exp_v=np.array([solver.velocities[k][0] for k in range(len(d["date_obs"]))]),
             U=U, W=Wt, Z=Z, SN=SN, seg_meta=np.array(meta), date_obs=d["date_obs"],
             zb=d["zb"], wave0=d["wave"][0],
             lnscale=np.array([[np.nanmedian(np.log(d["wave"][e, j] / d["wave"][0, j]))
                                for j in range(len(orders))] for e in range(len(d["date_obs"]))]),
             orders=np.array(orders), iterations=it, converged=conv)
    log(f"done: {it} sweeps, converged {conv}, {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
