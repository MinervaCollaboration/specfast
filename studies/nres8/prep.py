"""nres8: build the engine inputs and run configuration (aux files, frame lists, YAML).

Usage (one line):
    python -I studies/nres8/prep.py SPLIT_CSV PROC_DIR TELLURIC_LINES_NPZ
        PHOENIX_WAVE PHOENIX_FLUX WORK_DIR [--train-only] [--buffer-angstrom=A]

- SPLIT_CSV: the held-out protocol split (sha256 in README.md). Frames: the standards
  (non-TOI names) whose .proc.fits exists in PROC_DIR (written by
  specfast.converters.nres_proc.write_proc_arrays).
- TELLURIC_LINES_NPZ: array ``w`` [A], the wavelengths where BANZAI-NRES's 50%-humidity
  telluric spectrum is < 0.98. Pixels within +-0.12 A of one are masked, as in the W
  baseline: the atlas written here has transmission 0.5 there and 1 elsewhere, and the
  engine masks below ``mask_threshold`` 0.98.
- PHOENIX_WAVE / PHOENIX_FLUX: any PHOENIX-ACES HiRes spectrum. It is only the required
  ``calibrations.template``; every target is ``mode: infer`` (cold start), which ignores it.
- ``--train-only``: frame lists hold the train rows only (the pre-lock test run).
- ``--buffer-angstrom=A``: wavelength margin dropped at each order end (default 2.0, the engine's
  default). The pre-declared edge sensitivity run uses 15 (README.md).
Writes WORK_DIR/{aux/*.npz, frames/*.txt, engine.yaml} and prints sha256 of each.
Star astrometry and start velocities: standards_simbad.csv (SIMBAD, ICRS J2000,
queried 2026-12-11).
"""

import csv
import hashlib
import sys
from pathlib import Path

import numpy as np
import yaml
from astropy.io import fits

HERE = Path(__file__).resolve().parent
ORDERS_M = list(range(78, 113))  # the full2/toi1 RV orders
IDX = [m - 52 for m in ORDERS_M]  # nres.yaml order index i <-> m = 52 + i
CHANNELS = ["fibre0", "fibre2"]  # the two science fibres; a frame's other fibre is fully masked
LSF_SIGMA_KMS = 2.3  # ThAr line width, R ~ 55k, fixed
TELL_HALF_A = 0.12


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main(split, proc, tell, ph_wave, ph_flux, work, train_only=False, buffer_angstrom=2.0):
    w = Path(work)
    (w / "aux").mkdir(parents=True, exist_ok=True)
    (w / "frames").mkdir(exist_ok=True)
    stars = {r["star"]: r for r in csv.DictReader(open(HERE / "standards_simbad.csv"))}
    rows = [r for r in csv.DictReader(open(split)) if not r["star"].upper().startswith("TOI")]
    if train_only:
        rows = [r for r in rows if r["split"] == "train"]
    have = [r for r in rows if (Path(proc) / f"{r['base']}.proc.fits").exists()]
    missing = sorted({r["base"] for r in rows} - {r["base"] for r in have})
    per = {}
    for r in have:
        per.setdefault(r["star"], []).append(r["base"])
    assert set(per) <= set(stars), set(per) - set(stars)

    # telluric mask atlas over the fitted orders
    lines = np.sort(np.load(tell)["w"])
    grid = np.arange(4100.0, 6100.0, 0.02)
    i = np.searchsorted(lines, grid)
    near = (
        np.minimum(
            np.abs(grid - lines[np.clip(i - 1, 0, lines.size - 1)]),
            np.abs(grid - lines[np.clip(i, 0, lines.size - 1)]),
        )
        <= TELL_HALF_A
    )
    np.savez(w / "aux/tell_mask.npz", wave_vac=grid, transmission=np.where(near, 0.5, 1.0))
    # fixed Gaussian LSF: every (channel, order) fitted, else a block silently gets no LSF
    ch = np.repeat(CHANNELS, len(IDX))
    np.savez(
        w / "aux/lsf_sigma.npz",
        channel=ch,
        order=np.tile(IDX, len(CHANNELS)),
        sigma_kms=np.full(ch.size, LSF_SIGMA_KMS),
    )
    lam = fits.getdata(ph_wave).astype(float)
    sel = (lam > 4000) & (lam < 6200)
    np.savez(
        w / "aux/template_placeholder.npz",
        wave_vac=lam[sel],
        flux=fits.getdata(ph_flux).astype(float)[sel],
    )

    targets = []
    for name in sorted(per):
        s = stars[name]
        fl = w / "frames" / (name.replace(" ", "_") + ".txt")
        fl.write_text("\n".join(sorted(per[name])) + "\n")
        targets.append(
            dict(
                star=dict(
                    name=name,
                    ra_deg=float(s["ra_deg"]),
                    dec_deg=float(s["dec_deg"]),
                    pmra_masyr=float(s["pmra"]),
                    pmdec_masyr=float(s["pmdec"]),
                    parallax_mas=float(s["plx"]),
                    rv_kms=float(s["rv_kms"]),
                    epoch_jyear=2000.0,
                ),
                name_contains="nrs",
                frame_list=str(fl),
                mode="infer",
            )
        )
    cfg = dict(
        schema_version=1,
        instrument="nres",
        output=str(w / "run"),
        star=targets[0]["star"],
        targets=targets,
        calibrations=dict(
            template=str(w / "aux/template_placeholder.npz"),
            telluric_atlas=str(w / "aux/tell_mask.npz"),
            lsf_sigma=str(w / "aux/lsf_sigma.npz"),
        ),
        inputs=dict(directory=str(proc)),
        model=dict(
            orders=IDX,
            channels=CHANNELS,
            buffer_angstrom=float(buffer_angstrom),
            continuum_degree=2,
            wavelength=dict(base="pipeline", pipeline_table=True, fit_perturbation=False),
            lsf=dict(model="gaussian", illumination="none"),
            iodine=dict(learned_correction=False, learn=False),
            telluric=dict(model="mask", mask_threshold=0.98),
            star=dict(mode="infer"),
        ),
        solver=dict(sweeps=10, tol_mps=0.05, processes=4),
        outputs=dict(segments=1),
    )
    (w / "engine.yaml").write_text(yaml.safe_dump(cfg, sort_keys=False))
    print(f"{len(have)} frames, {len(per)} stars; no proc file for {len(missing)}: {missing}")
    for p in sorted((w / "aux").glob("*.npz")) + [w / "engine.yaml"]:
        print(sha(p), p.relative_to(w))


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if not x.startswith("--")]
    buf = [float(x.split("=", 1)[1]) for x in sys.argv[1:] if x.startswith("--buffer-angstrom=")]
    main(*a, train_only="--train-only" in sys.argv, buffer_angstrom=buf[0] if buf else 2.0)
