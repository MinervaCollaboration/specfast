"""neidera V1 (README): the engine's era maps and drifts vs the neidtau2 prototype.

usage: python v1.py RUN_B.yaml PROTO_ERAS.npz OUT_DIR
Builds run B's era maps with specfast.doppler.wavemap.prepare (no fits) and
compares them with the prototype's lambda_era and u_e.
"""
import os
import sys

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "1"

import numpy as np  # noqa: E402

from specfast.doppler import engine as E  # noqa: E402
from specfast.doppler import wavemap as WM  # noqa: E402
from specfast.doppler.runconfig import load_run_config  # noqa: E402
from specfast.instrument import load_instrument  # noqa: E402

C = 299792458.0


def main(cfgp, protop, out):
    cfg = load_run_config(cfgp)
    ins = load_instrument(cfg.instrument)
    log = []
    frames = E.list_frames(cfg, ins, log)
    orders = list(cfg.model.orders)
    m = WM.prepare(cfg, ins, frames, orders, log, out)
    print(f"{len(frames)} frames; log: {log[:5]}")
    P = np.load(protop)
    pom = list(P["orders_m"])
    ppos = {str(f).replace(".fits", ""): i for i, f in enumerate(P["fname"])}
    ok_all = True
    for ei, era in enumerate(m.eras):
        tag = era.split("LFCMode")[1][:8]
        lamp = P[f"lam_{tag}"]
        seg = []
        for oi, o in enumerate(orders):
            lnM = m.lnlam[ei, 0, oi]
            lp = lamp[pom.index(173 - o)]
            for s in range(9):
                sl = slice(1024 * s, 1024 * (s + 1))
                d = lnM[sl] - np.log(np.where(lp[sl] > 0, lp[sl], np.nan))
                seg.append(C * np.nanmedian(d))
        seg = np.array(seg)
        seg -= np.nanmedian(seg)
        rms = float(np.sqrt(np.nanmean(seg**2)))
        sel = [j for j, fe in enumerate(m.frame_era) if fe == era]
        de = C * m.drift[sel, 0, 0]
        dp = np.array([C * P["u"][ppos[m.frames[j]]] for j in sel])
        x = (de - np.median(de)) - (dp - np.median(dp))
        drms = float(np.sqrt(np.mean(x**2)))
        r = np.corrcoef(de, dp)[0, 1] if len(sel) > 2 else np.nan
        ok = rms <= 0.3 and drms <= 1.0
        ok_all &= ok
        print(f"era {tag}: {len(sel)} frames; map vs prototype rms {rms:.3f} m/s (max |{np.nanmax(np.abs(seg)):.3f}|)"
              f" over {np.isfinite(seg).sum()} (order, segment); drift rms diff {drms:.3f} m/s, r {r:+.3f}, "
              f"sd drift engine {np.std(de):.2f} / prototype {np.std(dp):.2f} m/s; wiggle median "
              f"{np.median(m.wiggle_mps[sel, 0]):.2f} m/s -> {'pass' if ok else 'FAIL'}")
    print(f"V1 verdict: {'implemented as prototyped' if ok_all else 'differences: to specfast core'}")


if __name__ == "__main__":
    main(*sys.argv[1:])
