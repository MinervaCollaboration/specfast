"""chromatic1 (PREREG sha256 5aae12f3...): engine inputs for the held-out star (HD 185144).

usage: python prep.py L2_DIR FRAMES.txt WORK_DIR
Writes WORK_DIR/proc/*.proc.fits (blaze-divided, as neidera), WORK_DIR/aux/{tell_min,lsf_sigma,
template_iag}.npz (as neidera aux.py, telluric minimum over these frames' NEID TELLURIC model) and
WORK_DIR/{S1,S2}.yaml: stage 1 whole-order (round-1 run B config), stage 2 split 9 warm-started from
stage 1, segments 1 (round-2 B2 config). The IAG atlas path comes from NEID_IAG_ATLAS.
"""
import os
import sys

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import yaml  # noqa: E402
from astropy.io import fits  # noqa: E402

from specfast.converters.neid_proc import write_neid_proc  # noqa: E402

C_KMS = 299792.458
ORDERS_M = (150, 147, 144, 141, 138, 135, 132, 129, 126, 123, 120, 117, 114, 111, 108, 102, 99, 96)
IAG = os.environ.get("NEID_IAG_ATLAS", "")  # IAG atlas npz (lam_vac, flux)


def star_from_header(h):
    """Queue-header astrometry (QRA/QDEC sexagesimal, QPMRA/QPMDEC arcsec/yr, QPLX mas, QRV km/s)."""
    from astropy.coordinates import Angle
    import astropy.units as u
    return dict(name=str(h.get("OBJECT", h["QOBJECT"])).strip(), ra_deg=float(Angle(h["QRA"], unit=u.hourangle).deg),
                dec_deg=float(Angle(h["QDEC"], unit=u.deg).deg), pmra_masyr=1000 * float(h["QPMRA"]),
                pmdec_masyr=1000 * float(h["QPMDEC"]), parallax_mas=float(h["QPLX"]), rv_kms=float(h["QRV"]),
                epoch_jyear=float(h["QEPOCH"]))


def main(l2, frames, work):
    l2, w = Path(l2), Path(work)
    names = Path(frames).read_text().split()
    (w / "proc").mkdir(parents=True, exist_ok=True)
    (w / "aux").mkdir(exist_ok=True)
    lo, hi = np.log(3950.0), np.log(6700.0)
    grid = np.arange(lo, hi, 0.2 / C_KMS)
    tmin = np.full(grid.size, np.inf)
    idx = [173 - m for m in ORDERS_M]
    for i, n in enumerate(names):
        src = l2 / f"{n}.fits"
        d = w / "proc" / f"{n}.proc.fits"
        if not d.exists():
            write_neid_proc(src, d, blaze=True)
        with fits.open(src, memmap=False) as hl:
            wave = np.asarray(hl["SCIWAVE"].data, float)
            tell = np.asarray(hl["TELLURIC"].data[:, :, 0], float)
            if i == 0:
                star = star_from_header(hl[0].header)
        for j in idx:
            ok = (wave[j] > 0) & np.isfinite(tell[j])
            lw = np.log(wave[j][ok])
            sel = (grid >= lw[0]) & (grid <= lw[-1])
            tmin[sel] = np.minimum(tmin[sel], np.interp(grid[sel], lw, tell[j][ok]))
        print(i, n, flush=True)
    tmin[~np.isfinite(tmin)] = 1.0
    np.savez(w / "aux/tell_min.npz", wave_vac=np.exp(grid), transmission=tmin)
    np.savez(w / "aux/lsf_sigma.npz", channel=np.array(["SCI"] * len(idx)), order=np.array(idx),
             sigma_kms=np.full(len(idx), 1.157))
    a = np.load(IAG)
    np.savez(w / "aux/template_iag.npz", wave_vac=a["lam_vac"], flux=a["flux"])
    print(f"star {star}; tell_min below 0.99: {np.mean(tmin < 0.99):.3f}")
    base = dict(
        schema_version=1, instrument="neid", output=str(w / "S1"), star=star,
        calibrations=dict(template=str(w / "aux/template_iag.npz"), telluric_atlas=str(w / "aux/tell_min.npz"),
                          lsf_sigma=str(w / "aux/lsf_sigma.npz")),
        inputs=dict(directory=str(w / "proc"), frame_list=str(Path(frames).resolve())),
        model=dict(orders=idx, channels=["SCI"], continuum_degree=2,
                   wavelength=dict(base="era_map", fit_perturbation=False,
                                   era_map=dict(keyword="DRIFTREF", drift_order=0, min_frames=3, source="science")),
                   lsf=dict(model="gaussian", illumination="none"),
                   iodine=dict(learned_correction=False, learn=False),
                   telluric=dict(model="mask", mask_threshold=0.99), star=dict(mode="infer")),
        solver=dict(sweeps=10, tol_mps=0.05, processes=6),
        outputs=dict(segments=1),
    )
    (w / "S1.yaml").write_text(yaml.safe_dump(base, sort_keys=False))
    s2 = dict(base, output=str(w / "S2"))
    s2["model"] = dict(base["model"], blocks={"split": 9})
    s2["solver"] = dict(base["solver"], warm_start=str(w / "S1" / "state.pkl"))
    (w / "S2.yaml").write_text(yaml.safe_dump(s2, sort_keys=False))


if __name__ == "__main__":
    main(*sys.argv[1:])
