"""Peak memory of a Doppler engine run on NEID-shaped synthetic products.

usage:
  python doppler_memprofile.py world DIR [--frames 80] [--file-orders 122] [--fit-orders 4]
  python doppler_memprofile.py run DIR OUT --frames N [--workers W] [--orders K]
                               [--sweeps 2] [--lsf gaussian|gh] [--split S]

``world`` writes the products: 3 channels (SCI, SKY, CAL) x ``file-orders``
orders x 9216 px per frame, as NEID's L1 (122 orders) converted to
``.proc.fits``; one wavelength era (header WAVEREF); no gas cell; the first
``fit-orders`` orders carry a stellar spectrum observed with the
provisional barycentric correction (so ``infer`` from a flat start works).

``run`` fits the first ``orders`` orders in ``infer`` mode with the era-map
wavelength base (the NEID recipe) in this process (worker processes are
its children) and samples, every 0.25 s, the RSS and the PSS summed over
the whole process tree (``psutil`` children, recursively; PSS from
``/proc/<pid>/smaps_rollup``, which counts pages shared after ``fork``
once). It prints one JSON line with the peaks. Summed RSS counts shared
pages once per process; PSS is the machine's actual share. The run is
killed if the tree's RSS passes ``--limit-gb`` or MemAvailable falls below
``--min-available-gb``.

Used for DESIGN, 'Memory' (2026-12-05).
"""

import argparse
import datetime
import json
import os
import sys
import threading
import time
from pathlib import Path
from types import SimpleNamespace

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")
import numpy as np  # noqa: E402

C_KMS = 299792.458
NPIX = 9216
PIX_KMS = 0.6
LSF_KMS = 1.15
STAR = dict(name="S", ra_deg=26.0, dec_deg=-15.9, rv_kms=0.0)
SITE = dict(latitude_deg=31.96, longitude_deg=-111.6, height_m=2091.0)


def world(a):
    from astropy.io import fits

    from specfast.doppler.engine import provisional_z_bary
    from specfast.doppler.runconfig import StarConfig

    out = Path(a.dir)
    (out / "data").mkdir(parents=True, exist_ok=True)
    (out / "cal").mkdir(exist_ok=True)
    rng = np.random.default_rng(1)
    span = NPIX * PIX_KMS / C_KMS
    lam0 = np.array([5000.0 * np.exp(1.05 * span * k) for k in range(a.file_orders)])
    ln_lo, ln_hi = np.log(lam0[0]) - 0.01, np.log(lam0[a.fit_orders - 1]) + span + 0.01
    ln = np.arange(ln_lo, ln_hi, 0.05 / C_KMS)
    nl = int((ln_hi - ln_lo) * C_KMS / 3.0)
    cen = rng.uniform(ln_lo, ln_hi, nl)
    dep = rng.uniform(0.02, 0.6, nl)
    tau = np.zeros_like(ln)
    s = 2.5 / C_KMS
    for c, d in zip(cen, dep, strict=True):
        i0, i1 = np.searchsorted(ln, [c - 6 * s, c + 6 * s])
        tau[i0:i1] += d * np.exp(-0.5 * ((ln[i0:i1] - c) / s) ** 2)
    star = np.exp(-tau)
    k = np.arange(-int(6 * LSF_KMS / 0.05), int(6 * LSF_KMS / 0.05) + 1) * 0.05
    ker = np.exp(-0.5 * (k / LSF_KMS) ** 2)
    observed = np.convolve(star, ker / ker.sum(), mode="same")
    np.savez(out / "cal" / "template.npz", wave_vac=np.exp(ln), flux=star)
    no = a.fit_orders
    np.savez(
        out / "cal" / "sigma.npz",
        channel=np.array(["SCI"] * no),
        order=np.arange(no),
        sigma_kms=np.full(no, LSF_KMS),
    )
    np.savez(
        out / "cal" / "lsfmap.npz",
        era_starts=np.array([0.0]),
        era=np.zeros(no, int),
        channel=np.array(["SCI"] * no),
        order=np.arange(no),
        s0_kms=np.full(no, LSF_KMS),
        **{key: np.zeros(no) for key in ("g", "q", "h3", "h3g", "h4")},
    )
    d0 = datetime.datetime(2024, 1, 1, 18, 0, 0)
    dates = [d0 + datetime.timedelta(days=3.1 * e) for e in range(a.frames)]
    mjd = np.array([(d - datetime.datetime(1858, 11, 17)).total_seconds() / 86400 for d in dates])
    zb = provisional_z_bary(mjd + 150.0 / 86400, StarConfig(**STAR), SimpleNamespace(**SITE))
    pix = np.arange(NPIX, dtype=float)
    for e, d in enumerate(dates):
        v = 30.0 * np.sin(2 * np.pi * e / 7.3) / 1e3  # km/s
        flux = np.full((3, a.file_orders, NPIX), 1e4, np.float32)
        ivar = np.full((3, a.file_orders, NPIX), 1e-4, np.float32)
        wave = np.empty((3, a.file_orders, NPIX))
        drift = rng.normal(0, 2e-9)
        for o in range(a.file_orders):
            lnw = np.log(lam0[o]) + pix * PIX_KMS / C_KMS
            wave[:, o] = np.exp(lnw + drift)[None, :]
            if o < a.fit_orders:
                rest = lnw - v / C_KMS + np.log1p(zb[e])
                f = 5e4 * np.interp(rest, ln, observed) * (1 + 0.1 * (pix / NPIX - 0.5))
                f = f + rng.normal(0, 1, NPIX) * np.sqrt(f)
                flux[0, o], ivar[0, o] = f, 1.0 / f
        h = fits.PrimaryHDU(flux)
        h.header["DATE-OBS"] = d.isoformat(timespec="milliseconds")
        h.header["EXPTIME"] = 300.0
        h.header["WAVEREF"] = "master_a"
        h.header["X2GAIN"] = 1.0
        fits.HDUList([h, fits.ImageHDU(ivar), fits.ImageHDU(wave)]).writeto(
            out / "data" / f"s{d:%Y%m%d}.{e:04d}.proc.fits", overwrite=True
        )
    site = ", ".join(f"{k}: {v}" for k, v in SITE.items())
    (out / "synthneid.yaml").write_text(
        f"""name: synthneid
description: NEID-shaped synthetic instrument (memory profiling)
status: provisional
gas_cell: none
site: {{name: synthetic, {site}}}
channels:
  - {{name: SCI, role: science, telescope: T}}
  - {{name: SKY, role: sky, telescope: T}}
  - {{name: CAL, role: calibration}}
arms:
  - name: main
    channels: [SCI, SKY, CAL]
    orders: {list(range(a.file_orders))}
    rv_orders: {list(range(a.fit_orders))}
    detector: {{name: d, npix_dispersion: {NPIX}, gain_e_per_adu: 1.0}}
header:
  date_obs: [DATE-OBS]
  exptime: [EXPTIME]
"""
    )


def _mem_available_gb():
    with open("/proc/meminfo") as fh:
        for line in fh:
            if line.startswith("MemAvailable"):
                return int(line.split()[1]) / 1e6
    return 0.0


def _pss(pid):
    try:
        with open(f"/proc/{pid}/smaps_rollup") as fh:
            for line in fh:
                if line.startswith("Pss:"):
                    return int(line.split()[1]) * 1024
    except OSError:
        pass
    return 0


def run(a):
    import psutil

    from specfast.doppler.engine import run as engine_run
    from specfast.doppler.runconfig import parse_run_config

    w, out = Path(a.dir).resolve(), Path(a.out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    if _mem_available_gb() < a.min_available_gb:
        sys.exit(f"MemAvailable {_mem_available_gb():.1f} GB < {a.min_available_gb} GB")
    lsf = (
        dict(model="gaussian", illumination="none")
        if a.lsf == "gaussian"
        else dict(model="gauss_hermite", illumination="none", nnode=5)
    )
    cal = dict(template=str(w / "cal" / "template.npz"), lsf_sigma=str(w / "cal" / "sigma.npz"))
    if a.lsf != "gaussian":
        cal["lsf_map"] = str(w / "cal" / "lsfmap.npz")
    cfg = dict(
        schema_version=1,
        instrument=str(w / "synthneid.yaml"),
        output=str(out / "run"),
        star=STAR,
        inputs=dict(directory=str(w / "data"), suffix=".proc.fits", limit=a.frames),
        calibrations=cal,
        model=dict(
            orders=list(range(a.orders)),
            channels=["SCI"],
            buffer_angstrom=1.0,
            wavelength=dict(
                base="era_map",
                fit_perturbation=False,
                era_map=dict(keyword="WAVEREF", min_frames=3),
            ),
            lsf=lsf,
            iodine=dict(learned_correction=False),
            telluric=dict(model="none"),
            star=dict(mode="infer"),
            blocks=dict(split=a.split),
        ),
        solver=dict(sweeps=a.sweeps, processes=a.workers),
        outputs=dict(segments=4),
    )
    root = psutil.Process()
    peak = dict(rss=0, pss=0)
    stop = threading.Event()

    def monitor():
        while not stop.is_set():
            procs = [root, *root.children(recursive=True)]
            rss = pss = 0
            for q in procs:
                try:
                    rss += q.memory_info().rss
                    pss += _pss(q.pid)
                except psutil.NoSuchProcess:
                    pass
            peak["rss"], peak["pss"] = max(peak["rss"], rss), max(peak["pss"], pss)
            if rss > a.limit_gb * 1e9 or _mem_available_gb() < a.min_available_gb:
                for q in procs[1:]:
                    try:
                        q.kill()
                    except psutil.NoSuchProcess:
                        pass
                print(json.dumps(dict(aborted=f"tree RSS {rss / 1e9:.2f} GB")), flush=True)
                os._exit(3)
            stop.wait(0.25)

    th = threading.Thread(target=monitor, daemon=True)
    t0 = time.time()
    th.start()
    with open(out / "engine.log", "w") as log:
        stdout, sys.stdout = sys.stdout, log
        try:
            engine_run(parse_run_config(cfg))
        finally:
            sys.stdout = stdout
            stop.set()
            th.join(timeout=5)
    res = dict(
        frames=a.frames,
        workers=a.workers,
        orders=a.orders,
        lsf=a.lsf,
        split=a.split,
        sweeps=a.sweeps,
        seconds=round(time.time() - t0, 1),
        peak_rss_gb=round(peak["rss"] / 1e9, 3),
        peak_pss_gb=round(peak["pss"] / 1e9, 3),
    )
    print(json.dumps(res))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    g = sub.add_parser("world")
    g.add_argument("dir")
    g.add_argument("--frames", type=int, default=80)
    g.add_argument("--file-orders", type=int, default=122)
    g.add_argument("--fit-orders", type=int, default=4)
    r = sub.add_parser("run")
    r.add_argument("dir")
    r.add_argument("out")
    r.add_argument("--frames", type=int, required=True)
    r.add_argument("--workers", type=int, default=1)
    r.add_argument("--orders", type=int, default=2)
    r.add_argument("--sweeps", type=int, default=2)
    r.add_argument("--lsf", choices=("gaussian", "gh"), default="gaussian")
    r.add_argument("--split", type=int, default=1)
    r.add_argument("--limit-gb", type=float, default=6.0)
    r.add_argument("--min-available-gb", type=float, default=8.0)
    a = ap.parse_args()
    world(a) if a.cmd == "world" else run(a)


if __name__ == "__main__":
    main()
