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
is also written as ``AIRMASS1`` (the engine reads it per channel), and the
flux-weighted midpoint as ``X2MIDSEC`` [s after shutter open] with its
source ``X2MIDSRC`` (:func:`~specfast.converters.neid.flux_weighted_midpoint`;
absent when NEID records none, e.g. an L1 solar-feed file). Orders
the DRP leaves without wavelengths keep wavelength 0 and mask 0.

``blaze=True`` (L2 files: ``SCIBLAZE``, ``SKYBLAZE``, ``CALBLAZE``) divides
flux by the DRP blaze and variance by its square, and masks pixels where the
blaze is below ``blaze_floor`` of its order maximum. NEID's L1 flux keeps the
blaze shape (a factor ~50 along an order), which the engine's low-order
continuum over a whole 9216-px order cannot follow. Header ``X2BLAZE``
records it.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
from astropy.io import fits

from specfast.converters.neid import flux_weighted_midpoint, read_neid

__all__ = ["write_neid_proc"]

#: Primary-header cards not copied (structure, or rewritten here).
_SKIP = (
    "SIMPLE",
    "BITPIX",
    "NAXIS",
    "EXTEND",
    "BSCALE",
    "BZERO",
    "X2GAIN",
    "AIRMASS1",
    "X2MIDSEC",
    "X2MIDSRC",
)


def write_neid_proc(
    src: str | Path,
    dest: str | Path,
    overwrite: bool = False,
    blaze: bool = False,
    blaze_floor: float = 0.15,
) -> Path:
    """Write NEID file ``src`` (L1 or L2) as ``dest`` (``*.proc.fits``),
    with all three channels (SCI, SKY, CAL) of all 122 orders; with
    ``blaze``, divided by the DRP blaze (see the module docstring)."""
    src, dest = Path(src), Path(dest)
    spec, _ = read_neid(src, hash_input=False)
    a = spec.arms[0]
    good = (a.mask == 0) & np.isfinite(a.variance) & (a.variance > 0)
    fl, va = a.flux, a.variance
    if blaze:
        with fits.open(src, memmap=False) as hl:
            bz = np.stack([np.asarray(hl[f"{c}BLAZE"].data, np.float64) for c in a.channels])
        peak = np.nanmax(np.where(np.isfinite(bz), bz, -np.inf), axis=-1, keepdims=True)
        good &= np.isfinite(bz) & (bz > 0) & (bz >= blaze_floor * peak)
        bz = np.where(good, bz, 1.0)
        fl, va = fl / bz, va / bz**2
    with np.errstate(divide="ignore"):
        ivar = np.where(good, 1.0 / np.where(good, va, 1.0), 0.0)
    flux = np.where(good, fl, 0.0)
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
    with fits.open(src, memmap=False) as hl:
        mid, msrc = flux_weighted_midpoint(hl)
    if mid is not None:
        hdr["X2MIDSEC"] = (mid, "flux-weighted midpoint [s after shutter open]")
        hdr["X2MIDSRC"] = (msrc, "source of X2MIDSEC")
    hdr["X2BLAZE"] = (
        f"DRP blaze divided, floor {blaze_floor}" if blaze else "none",
        "blaze handling (specfast neid_proc)",
    )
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
