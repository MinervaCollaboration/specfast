"""neidera: write the engine run configurations (README "Engine configuration").

usage: python configs.py WORK_DIR [CONTINUUM_DEGREE]
Writes WORK_DIR/{pilot_dN,runA,runB}.yaml. Paths are this machine's; the
configuration itself is the pre-registered one.
"""
import sys
from pathlib import Path

import yaml

ORDERS_M = (150, 147, 144, 141, 138, 135, 132, 129, 126, 123, 120, 117, 114, 111, 108, 102, 99, 96)
HERE = Path(__file__).parent


def config(work, name, era, deg, frame_list, sweeps=10):
    w = Path(work)
    return dict(
        schema_version=1,
        instrument="neid",
        output=str(w / name),
        # tau Ceti from the frames' queue header (QRA, QDEC, QEPOCH, QPMRA/QPMDEC [arcsec/yr], QPLX, QRV)
        star=dict(name="HD 10700", ra_deg=15 * (1 + 44 / 60 + 2.2327 / 3600),
                  dec_deg=-(15 + 56 / 60 + 1.6751 / 3600), pmra_masyr=-1729.726,
                  pmdec_masyr=855.493, parallax_mas=277.5162, rv_kms=-16.597, epoch_jyear=2015.5),
        calibrations=dict(template=str(w / "aux/template_iag.npz"),
                          telluric_atlas=str(w / "aux/tell_min.npz"),
                          lsf_sigma=str(w / "aux/lsf_sigma.npz")),
        inputs=dict(directory=str(w / "proc"), frame_list=str(frame_list)),
        model=dict(
            orders=[173 - m for m in ORDERS_M],
            channels=["SCI"],
            continuum_degree=deg,
            wavelength=dict(base="era_map", fit_perturbation=False, era_map=era),
            lsf=dict(model="gaussian", illumination="none"),
            iodine=dict(learned_correction=False, learn=False),
            telluric=dict(model="mask", mask_threshold=0.99),
            star=dict(mode="infer"),
        ),
        solver=dict(sweeps=sweeps, tol_mps=0.05, processes=6),
        outputs=dict(segments=9),
    )


ERA_A = dict(keyword="DATE-OBS", min_frames=1)  # every frame its own era: delivered L1 wavelengths
ERA_B = dict(keyword="DRIFTREF", drift_order=0, min_frames=3, source="science")


def main(work, deg=None):
    w = Path(work)
    frames = (HERE / "frames.txt").read_text().split()
    if deg is None:
        pl = w / "pilot_frames.txt"
        pl.write_text("\n".join(frames[:6]) + "\n")
        for d in (2, 4, 6, 8):
            c = config(w, f"pilot_d{d}", ERA_A, d, pl, sweeps=3)
            (w / f"pilot_d{d}.yaml").write_text(yaml.safe_dump(c, sort_keys=False))
        return
    for name, era in (("runA", ERA_A), ("runB", ERA_B)):
        c = config(w, name, era, int(deg), HERE / "frames.txt")
        (w / f"{name}.yaml").write_text(yaml.safe_dump(c, sort_keys=False))


if __name__ == "__main__":
    main(*sys.argv[1:])
