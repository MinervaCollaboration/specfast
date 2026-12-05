"""Differential-extinction RV of the disk-integrated Sun (README, fixed model).

rv_de(times, lam_um) -> array (ntime, nlam), m/s, positive = redshift.
RV_DE = (I x exp(-tau X))-weighted mean line-of-sight velocity of a rotating,
limb-darkened Sun, minus the same with extinction off. No free parameters.
"""
import os

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(k, "1")

import astropy.units as u  # noqa: E402
import numpy as np  # noqa: E402
from astropy.coordinates import AltAz, EarthLocation, SkyCoord, get_sun  # noqa: E402

SITE = EarthLocation(lat=31.9583 * u.deg, lon=-111.5967 * u.deg, height=2091 * u.m)
POLE_RA, POLE_DEC = 286.13, 63.87
RSUN_KM = 695700.0
U1, U2 = 0.47, 0.23
NGRID = 60
P_HPA = 795.0


def tau(lam_um):
    lam_um = np.asarray(lam_um, float)
    return 0.0088 * (P_HPA / 1013.25) * lam_um**-4.15 + 0.05 * (lam_um / 0.55) ** -1.3


def omega(sinb):
    """Sidereal rotation rate, rad/s."""
    deg_day = 14.713 - 2.396 * sinb**2 - 1.787 * sinb**4
    return np.deg2rad(deg_day) / 86400.0


def airmass(cosz):
    zd = np.rad2deg(np.arccos(np.clip(cosz, -1, 1)))
    return 1.0 / (cosz + 0.50572 * np.clip(96.07995 - zd, 1e-3, None) ** -1.6364)


def _unit(alt, az):
    """Right-handed (North, West, Up) unit vectors. (North, East, Up) would be left-handed and
    reverse every cross product, i.e. the sense of solar rotation (neidsun amendment 2)."""
    return np.stack([np.cos(alt) * np.cos(az), -np.cos(alt) * np.sin(az), np.sin(alt)], -1)


def geometry(t):
    """Sun direction s, pole p (AltAz unit vectors) and distance (km) at Times t."""
    fr = AltAz(obstime=t, location=SITE, pressure=0 * u.hPa)
    sun = get_sun(t).transform_to(fr)
    pole = SkyCoord(ra=np.full(len(t), POLE_RA) * u.deg, dec=np.full(len(t), POLE_DEC) * u.deg,
                    frame="icrs").transform_to(fr)
    s = _unit(sun.alt.rad, sun.az.rad)
    p = _unit(pole.alt.rad, pole.az.rad)
    return s, p, sun.distance.to(u.km).value, sun.alt.deg


def _grid():
    g = (np.arange(NGRID) + 0.5) / NGRID * 2 - 1
    a, b = np.meshgrid(g, g)
    a, b = a.ravel(), b.ravel()
    k = a**2 + b**2 < 1
    return a[k], b[k]


def rv_de(t, lam_um, chunk=400, extinction=True):
    """t: astropy Time array; lam_um: wavelengths (um). Returns (rv (ntime, nlam), sun altitude deg)."""
    lam_um = np.atleast_1d(lam_um)
    ta = tau(lam_um) if extinction else np.zeros(len(lam_um))
    s_all, p_all, d_all, alt_all = geometry(t)
    a, b = _grid()
    mu = np.sqrt(1 - a**2 - b**2)
    inten = 1 - U1 * (1 - mu) - U2 * (1 - mu) ** 2
    out = np.empty((len(t), len(lam_um)))
    for i0 in range(0, len(t), chunk):
        s, p, d = s_all[i0:i0 + chunk], p_all[i0:i0 + chunk], d_all[i0:i0 + chunk]
        e1 = p - np.sum(p * s, -1, keepdims=True) * s
        e1 /= np.linalg.norm(e1, axis=-1, keepdims=True)
        e2 = np.cross(s, e1)
        # surface point (km, from Sun centre), near hemisphere faces the observer (-s)
        r = RSUN_KM * (a[None, :, None] * e1[:, None] + b[None, :, None] * e2[:, None]
                       - mu[None, :, None] * s[:, None])
        sinb = np.sum(r * p[:, None], -1) / RSUN_KM
        v = omega(sinb)[..., None] * np.cross(np.broadcast_to(p[:, None], r.shape), r)
        dirv = d[:, None, None] * s[:, None] + r
        dirv /= np.linalg.norm(dirv, axis=-1, keepdims=True)
        vlos = np.sum(v * dirv, -1) * 1000.0  # m/s
        x = airmass(dirv[..., 2])
        w0 = inten[None, :]
        base = np.sum(w0 * vlos, 1) / np.sum(w0, 1)
        for j, tj in enumerate(ta):
            w = w0 * np.exp(-tj * (x - x.min(1, keepdims=True)))
            out[i0:i0 + chunk, j] = np.sum(w * vlos, 1) / np.sum(w, 1) - base
    return out, alt_all
