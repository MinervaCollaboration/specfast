"""neidera: engine calibration inputs (README "Engine configuration").

usage: python aux.py OUT_DIR CACHE1.npz [CACHE2.npz ...]
Writes tell_min.npz (wave_vac, transmission: per-wavelength minimum over the
run's frames of NEID's telluric model), lsf_sigma.npz (SCI, 18 orders,
1.157 km/s) and template_iag.npz (IAG solar atlas renamed to the engine's
keys; infer mode starts flat). The IAG atlas (npz with lam_vac, flux) is read
from the path in the environment variable NEID_IAG_ATLAS.
"""
import os
import sys

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "1"

from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

C_KMS = 299792.458
ORDERS_M = (150, 147, 144, 141, 138, 135, 132, 129, 126, 123, 120, 117, 114, 111, 108, 102, 99, 96)
STEP_KMS = 0.2


def main(out, caches):
    out = Path(out)
    keep = {f + ".fits" for f in Path(__file__).with_name("frames.txt").read_text().split()}
    lo, hi = np.log(3950.0), np.log(6700.0)
    grid = np.arange(lo, hi, STEP_KMS / C_KMS)
    tmin = np.full(grid.size, np.inf)
    nfr = 0
    for c in caches:
        z = np.load(c)
        om = list(z["orders_m"])
        for i, f in enumerate(z["fname"]):
            if str(f) not in keep:
                continue
            nfr += 1
            for m in ORDERS_M:
                j = om.index(m)
                w, t = z["wave"][i, j], z["tell"][i, j]
                ok = (w > 0) & np.isfinite(t)
                lw = np.log(w[ok])
                sel = (grid >= lw[0]) & (grid <= lw[-1])
                tmin[sel] = np.minimum(tmin[sel], np.interp(grid[sel], lw, t[ok]))
    tmin[~np.isfinite(tmin)] = 1.0
    np.savez(out / "tell_min.npz", wave_vac=np.exp(grid), transmission=tmin)
    print(f"tell_min: {nfr} frames; fraction of covered grid below 0.99: {np.mean(tmin < 0.99):.3f}")
    idx = np.array([173 - m for m in ORDERS_M])
    np.savez(out / "lsf_sigma.npz", channel=np.array(["SCI"] * len(idx)), order=idx,
             sigma_kms=np.full(len(idx), 1.157))
    a = np.load(os.environ["NEID_IAG_ATLAS"])
    np.savez(out / "template_iag.npz", wave_vac=a["lam_vac"], flux=a["flux"])


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
