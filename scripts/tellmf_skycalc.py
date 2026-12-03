"""An independent telluric basis from ESO SkyCalc (LBLRTM line-by-line, HITRAN), for studies/tellmf.

    python tellmf_skycalc.py download --out-dir DIR [--pwv 0.5 1 2.5 5 10] [--wmin 495]
    python -I tellmf_skycalc.py basis --dir DIR --like basis.npz --out OUT.npz [--r-out 110000]

download: one SkyCalc transmission spectrum per PWV (airmass 1, vacuum, Paranal profile,
fixed spectral resolution 10^6 sampling, no LSF), each FITS file in its own new
subdirectory ``DIR/pwv_<value>/``. Public API, generic client name, no personal details.

basis: per pixel, tau = -ln T fitted as tau = W tau_w + tau_d over the PWV values
(least squares); tau_w per mm, tau_d at airmass 1. Smooth absorption (Rayleigh, ozone,
water continuum) is removed by subtracting a lower envelope over ``--hp-ang`` A, as the
reference basis carries lines only. Both are convolved with a Gaussian to
``--r-out`` (NEID's resolution) and put on the grid of an existing ``tellmf_basis.py``
output, with the same keys (``grid``, ``orders_m``, ``tau_w``, ``tau_d``,
``tau_w_slant``, ``tau_d_slant``), so it can replace that basis in ``tellmf_sim.py`` and
``tellmf_tmplfit.py``. At airmass 1 the zenith and slant forms coincide. Also writes a
per-order comparison with the reference basis: integrated tau_w, and the part in pixels
where tau_w x 5 mm < 0.005 (lines weaker than 0.5% at 5 mm), in each basis.
"""

from __future__ import annotations

import argparse
import json
import os
import urllib.request

import numpy as np
from scipy.ndimage import gaussian_filter1d, minimum_filter1d, uniform_filter1d

API = "https://etimecalret-002.eso.org/observing/etc/api/skycalc"
TMP = "https://etimecalret-002.eso.org/observing/etc/tmp/"
C_KMS = 299792.458
UA = {"User-Agent": "skycalc-client/1.0", "Content-Type": "application/json"}

DEFAULTS = dict(
    airmass=1.0,
    pwv_mode="pwv",
    season=0,
    time=0,
    pwv=3.5,
    msolflux=130.0,
    incl_moon="N",
    moon_sun_sep=90.0,
    moon_target_sep=45.0,
    moon_alt=45.0,
    moon_earth_dist=1.0,
    incl_starlight="N",
    incl_zodiacal="N",
    ecl_lon=135.0,
    ecl_lat=90.0,
    incl_loweratm="N",
    incl_upperatm="N",
    incl_airglow="N",
    incl_therm="N",
    therm_t1=0.0,
    therm_e1=0.0,
    therm_t2=0.0,
    therm_e2=0.0,
    therm_t3=0.0,
    therm_e3=0.0,
    vacair="vac",
    wmin=495.0,
    wmax=635.0,
    wgrid_mode="fixed_spectral_resolution",
    wdelta=0.1,
    wres=1000000,
    lsf_type="none",
    lsf_gauss_fwhm=5.0,
    lsf_boxcar_fwhm=5.0,
    observatory="paranal",
)


def download(out_dir, pwvs, wmin, wmax):
    os.makedirs(out_dir, exist_ok=True)
    for pwv in pwvs:
        sub = os.path.join(out_dir, f"pwv_{pwv:g}")
        os.makedirs(sub, exist_ok=False)
        q = dict(DEFAULTS, pwv=float(pwv), wmin=float(wmin), wmax=float(wmax))
        req = urllib.request.Request(API, data=json.dumps(q).encode(), headers=UA)
        r = json.loads(urllib.request.urlopen(req, timeout=600).read())
        if r.get("status") != "success":
            raise RuntimeError(f"SkyCalc: {r}")
        url = TMP + r["tmpdir"] + "/skytable.fits"
        data = urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=600).read()
        with open(os.path.join(sub, "skytable.fits"), "wb") as fh:
            fh.write(data)
        print("pwv", pwv, len(data), "bytes")


def basis(d, like, out, r_out, hp_ang=5.0):
    from astropy.io import fits

    subs = sorted(s for s in os.listdir(d) if s.startswith("pwv_"))
    W = np.array([float(s[4:]) for s in subs])
    taus = []
    lam = None
    for s in subs:
        t = fits.getdata(os.path.join(d, s, "skytable.fits"))
        lam_s = np.asarray(t["lam"], float) * 10.0  # nm -> A
        tr = np.clip(np.asarray(t["trans"], float), 1e-6, 1.0)
        if lam is None:
            lam = lam_s
        taus.append(np.interp(lam, lam_s, -np.log(tr)))
    taus = np.array(taus)  # (nW, npix)
    X = np.column_stack([W, np.ones_like(W)])
    coef, *_ = np.linalg.lstsq(X, taus, rcond=None)
    tw, td = coef[0], coef[1]
    # to a uniform ln grid, Gaussian to r_out (SkyCalc is unconvolved, R 1e6 sampling)
    step = 0.2 / C_KMS
    lg = np.arange(np.log(lam[0]), np.log(lam[-1]), step)
    sig = C_KMS / r_out / 2.3548 / 0.2
    twg = gaussian_filter1d(np.interp(lg, np.log(lam), tw), sig)
    tdg = gaussian_filter1d(np.interp(lg, np.log(lam), td), sig)
    if (
        hp_ang > 0
    ):  # remove smooth absorption (Rayleigh, ozone, water continuum): lines only, as the
        n = int(hp_ang / np.median(lam) * C_KMS / 0.2)  # NEID per-frame models carry no continuum
        twg = twg - uniform_filter1d(minimum_filter1d(twg, n), n)
        tdg = tdg - uniform_filter1d(minimum_filter1d(tdg, n), n)
    B = np.load(like)
    grid = B["grid"]
    TW = np.where(grid > 0, np.interp(np.log(np.where(grid > 0, grid, 1.0)), lg, twg), 0.0)
    TD = np.where(grid > 0, np.interp(np.log(np.where(grid > 0, grid, 1.0)), lg, tdg), 0.0)
    rows = []
    for k in range(grid.shape[0]):
        g = grid[k] > 0
        if g.sum() == 0:
            continue
        a, b = B["tau_w_slant"][k][g], TW[k][g]
        rows.append(
            dict(
                order_m=int(B["orders_m"][k]),
                lam=float(np.median(grid[k][g])),
                sum_tau_w_ref=float(np.clip(a, 0, None).sum()),
                sum_tau_w_skycalc=float(np.clip(b, 0, None).sum()),
                weak_ref=float(np.clip(a, 0, None)[a * 5 < 0.005].sum()),
                weak_skycalc=float(np.clip(b, 0, None)[b * 5 < 0.005].sum()),
                sum_tau_d_ref=float(np.clip(B["tau_d_slant"][k][g], 0, None).sum()),
                sum_tau_d_skycalc=float(np.clip(TD[k][g], 0, None).sum()),
            )
        )
    np.savez_compressed(
        out,
        grid=grid,
        orders_m=B["orders_m"],
        tau_w=TW,
        tau_d=TD,
        tau_w_slant=TW,
        tau_d_slant=TD,
        summary=json.dumps(
            dict(pwv=W.tolist(), r_out=r_out, hp_ang=hp_ang, source="ESO SkyCalc", per_order=rows)
        ),
    )
    print(json.dumps(rows, indent=0))


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    p.add_argument("mode", choices=("download", "basis"))
    p.add_argument("--out-dir")
    p.add_argument("--dir")
    p.add_argument("--like")
    p.add_argument("--out")
    p.add_argument("--pwv", type=float, nargs="+", default=[0.5, 1.0, 2.5, 5.0, 10.0])
    p.add_argument("--wmin", type=float, default=495.0)
    p.add_argument("--wmax", type=float, default=635.0)
    p.add_argument("--r-out", type=float, default=110000.0)
    p.add_argument(
        "--hp-ang", type=float, default=5.0, help="high-pass: lower envelope over this width"
    )
    a = p.parse_args(argv)
    if a.mode == "download":
        download(a.out_dir, a.pwv, a.wmin, a.wmax)
    else:
        basis(a.dir, a.like, a.out, a.r_out, a.hp_ang)


if __name__ == "__main__":
    main()
