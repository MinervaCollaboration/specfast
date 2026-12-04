"""NEID L1/L2 file -> ``.proc.fits`` for the Doppler engine.

The engine (:mod:`specfast.doppler.engine`) reads only the ``.proc.fits``
layout of :func:`specfast.converters.kiwispec_proc.read_proc`::

    HDU0  flux, (channel, order, pixel), float32  + the NEID primary header
    HDU1  inverse variance, float32
    HDU2  wavelength [Angstrom, vacuum], float64 (float32 would be ~20 m/s)
    HDU3  mask, uint8 (1 = good, 0 = bad)

Flux and variance are :func:`~specfast.converters.neid.read_neid`'s (DRP
electrons), so the file says ``X2GAIN = 1``. The NEID primary header is
copied, so header keywords such as ``DRIFTREF`` (the calibration master,
the era key of ``wavelength.base: era_map``) reach the engine; ``AIRMASS``
is also written as ``AIRMASS1`` (the engine reads it per channel). Orders
the DRP leaves without wavelengths keep wavelength 0 and mask 0.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
from astropy.io import fits

from specfast.converters.neid import read_neid

__all__ = ["write_neid_proc"]

#: Primary-header cards not copied (structure, or rewritten here).
_SKIP = ("SIMPLE", "BITPIX", "NAXIS", "EXTEND", "BSCALE", "BZERO", "X2GAIN", "AIRMASS1")


def write_neid_proc(src: str | Path, dest: str | Path, overwrite: bool = False) -> Path:
    """Write NEID file ``src`` (L1 or L2) as ``dest`` (``*.proc.fits``),
    with all three channels (SCI, SKY, CAL) of all 122 orders."""
    src, dest = Path(src), Path(dest)
    spec, _ = read_neid(src, hash_input=False)
    a = spec.arms[0]
    good = (a.mask == 0) & np.isfinite(a.variance) & (a.variance > 0)
    with np.errstate(divide="ignore"):
        ivar = np.where(good, 1.0 / np.where(good, a.variance, 1.0), 0.0)
    flux = np.where(good, a.flux, 0.0)
    wave = np.where(np.isfinite(a.wavelength), a.wavelength, 0.0)
    prim = fits.getheader(src, 0)
    hdr = fits.Header()
    for card in prim.cards:
        k = card.keyword
        if not k or k.startswith("NAXIS") or k in _SKIP or k in ("COMMENT", "HISTORY"):
            continue
        try:
            hdr.append(card)
        except (ValueError, fits.VerifyError):
            continue
    hdr["X2GAIN"] = (1.0, "flux already in DRP electrons (specfast neid_proc)")
    am = prim.get("AIRMASS")
    try:
        hdr["AIRMASS1"] = (float(am), "AIRMASS of the SCI fibre")
    except (TypeError, ValueError):
        pass
    hdr["X2SRC"] = (src.name, "NEID file converted by specfast.converters.neid_proc")
    hl = fits.HDUList(
        [
            fits.PrimaryHDU(flux.astype(np.float32), header=hdr),
            fits.ImageHDU(ivar.astype(np.float32), name="IVAR"),
            fits.ImageHDU(wave.astype(np.float64), name="WAVE"),
            fits.ImageHDU(good.astype(np.uint8), name="MASK"),
        ]
    )
    dest.parent.mkdir(parents=True, exist_ok=True)
    hl.writeto(dest, overwrite=overwrite, output_verify="silentfix")
    return dest
