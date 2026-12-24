"""maskfallback NEID arm: engine inputs and configs (README notes 2-5).

usage: python prep.py WORK_DIR STAR_TAG META_FRAMES.csv KEEP_WINDOWS
  WORK_DIR        run directory, with l2/ holding the downloaded L2 files
  STAR_TAG        e.g. HD26965
  META_FRAMES.csv select_windows.py's <STAR>_frames.csv (window, night, l2filename)
  KEEP_WINDOWS    comma-separated window ids passing the era test

Writes WORK_DIR/proc/real (blaze-divided, as chromatic1), WORK_DIR/aux/STAR/{tell_min,lsf_sigma,template_iag}.npz
(telluric minimum over the star's kept frames), WORK_DIR/frames/STAR_w<i>.txt and STAR_union.txt, and S1/S2 configs
WORK_DIR/runs/STAR_w<i>/<A|B>_<real|null|inj>/ and WORK_DIR/runs/STAR_union/R_real/. The injected and null proc
directories (proc/inj, proc/null) are made by inject.py. The IAG atlas path comes from NEID_IAG_ATLAS.
"""
import csv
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
IDX = [173 - m for m in ORDERS_M]
IAG = os.environ.get("NEID_IAG_ATLAS", "")
PRIOR_SIGMA = 0.0372


def star_from_header(h):
    from astropy.coordinates import Angle
    import astropy.units as u
    return dict(name=str(h.get("OBJECT", h["QOBJECT"])).strip(), ra_deg=float(Angle(h["QRA"], unit=u.hourangle).deg),
                dec_deg=float(Angle(h["QDEC"], unit=u.deg).deg), pmra_masyr=1000 * float(h["QPMRA"]),
                pmdec_masyr=1000 * float(h["QPMDEC"]), parallax_mas=float(h["QPLX"]), rv_kms=float(h["QRV"]),
                epoch_jyear=float(h["QEPOCH"]))


def configs(run, proc, frames, star, aux, mode):
    base = dict(
        schema_version=1, instrument="neid", output=str(run / "S1"), star=star,
        calibrations=dict(template=str(aux / "template_iag.npz"), telluric_atlas=str(aux / "tell_min.npz"),
                          lsf_sigma=str(aux / "lsf_sigma.npz")),
        inputs=dict(directory=str(proc), frame_list=str(frames)),
        model=dict(orders=IDX, channels=["SCI"], continuum_degree=2,
                   wavelength=dict(base="era_map", fit_perturbation=False,
                                   era_map=dict(keyword="DRIFTREF", drift_order=0, min_frames=3, source="science")),
                   lsf=dict(model="gaussian", illumination="none"),
                   iodine=dict(learned_correction=False, learn=False),
                   telluric=dict(model="mask", mask_threshold=0.99),
                   star=dict(mode="infer") if mode == "infer" else dict(mode="modify", prior_sigma=PRIOR_SIGMA)),
        solver=dict(sweeps=10, tol_mps=0.05, processes=6),
        outputs=dict(segments=1),
    )
    run.mkdir(parents=True, exist_ok=True)
    (run / "S1.yaml").write_text(yaml.safe_dump(base, sort_keys=False))
    s2 = dict(base, output=str(run / "S2"))
    s2["model"] = dict(base["model"], blocks={"split": 9})
    s2["solver"] = dict(base["solver"], warm_start=str(run / "S1" / "state.pkl"))
    (run / "S2.yaml").write_text(yaml.safe_dump(s2, sort_keys=False))


def main(work, tag, meta, keep):
    w = Path(work).resolve()
    keep = [int(k) for k in keep.split(",")]
    rows = [r for r in csv.DictReader(open(meta)) if int(r["window"]) in keep]
    names = [r["l2filename"].replace(".fits", "") for r in rows]
    (w / "proc/real").mkdir(parents=True, exist_ok=True)
    aux = w / "aux" / tag
    aux.mkdir(parents=True, exist_ok=True)
    (w / "frames").mkdir(exist_ok=True)
    lo, hi = np.log(3950.0), np.log(6700.0)
    grid = np.arange(lo, hi, 0.2 / C_KMS)
    tmin = np.full(grid.size, np.inf)
    star = None
    for i, n in enumerate(names):
        src, d = w / "l2" / f"{n}.fits", w / "proc/real" / f"{n}.proc.fits"
        if not d.exists():
            write_neid_proc(src, d, blaze=True)
        with fits.open(src, memmap=False) as hl:
            wave = np.asarray(hl["SCIWAVE"].data, float)
            tell = np.asarray(hl["TELLURIC"].data[:, :, 0], float)
            if star is None:
                star = star_from_header(hl[0].header)
        for j in IDX:
            ok = (wave[j] > 0) & np.isfinite(tell[j])
            lw = np.log(wave[j][ok])
            sel = (grid >= lw[0]) & (grid <= lw[-1])
            tmin[sel] = np.minimum(tmin[sel], np.interp(grid[sel], lw, tell[j][ok]))
        print(i, n, flush=True)
    tmin[~np.isfinite(tmin)] = 1.0
    np.savez(aux / "tell_min.npz", wave_vac=np.exp(grid), transmission=tmin)
    np.savez(aux / "lsf_sigma.npz", channel=np.array(["SCI"] * len(IDX)), order=np.array(IDX),
             sigma_kms=np.full(len(IDX), 1.157))
    a = np.load(IAG)
    np.savez(aux / "template_iag.npz", wave_vac=a["lam_vac"], flux=a["flux"])
    print(f"{tag}: star {star}; tell_min below 0.99: {np.mean(tmin < 0.99):.3f}")
    for k in keep:
        fl = w / "frames" / f"{tag}_w{k}.txt"
        fl.write_text("\n".join(r["l2filename"].replace(".fits", "") for r in rows if int(r["window"]) == k) + "\n")
        for mode, lab in (("infer", "A"), ("modify", "B")):
            for var in ("real", "null", "inj"):
                configs(w / "runs" / f"{tag}_w{k}" / f"{lab}_{var}", w / "proc" / var, fl, star, aux, mode)
    fu = w / "frames" / f"{tag}_union.txt"
    fu.write_text("\n".join(names) + "\n")
    configs(w / "runs" / f"{tag}_union" / "R_real", w / "proc/real", fu, star, aux, "infer")


if __name__ == "__main__":
    main(*sys.argv[1:])
