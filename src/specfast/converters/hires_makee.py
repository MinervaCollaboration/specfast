"""Keck HIRES MAKEE level-1 extraction (KOA) -> ``.proc.fits`` for the Doppler
engine.

KOA serves, per exposure and CCD (1 blue, 2 green, 3 red), MAKEE's
``<KOAID>_<ccd>_Flux.fits.gz`` (orders x columns, flat-fielded counts),
``_Err`` (1-sigma, same units; ``_Var`` is its square) and ``_Flat``.
Wavelengths are per-order polynomials in the 0-based column x,
``lambda = sum_i c_i x^i``, with the coefficients split over the header
cards ``WV_0_<row>`` and ``WV_4_<row>`` (row 1-based). They are vacuum
(header ``VACUUM``) and heliocentric (``HELIOCNT``): MAKEE scales them by
``1 + HELIOVEL / c``. The engine models the iodine cell at rest in the
observatory frame, so this converter divides that factor out.

Output layout (as :func:`specfast.converters.kiwispec_proc.read_proc`)::

    HDU0  flux, (1, order, pixel), float32  + the MAKEE header
    HDU1  inverse variance, float32
    HDU2  wavelength [Angstrom, vacuum, observatory frame], float64
    HDU3  mask, uint8 (1 = good, 0 = bad)

Rows absent from a frame (the 18th green row is not always extracted) are
written with wavelength 0 and mask 0, so every frame has ``norders``
orders. Header cards written for the engine (``instruments/hires.yaml``):
``DATE-OBS`` (shutter open, ISO, from ``DATE_BEG``; MAKEE's own
``DATE-OBS`` is only the date and is kept as ``X2DATE``), ``X2I2CELL``
(``in``/``out`` from ``IODIN``), ``X2MIDSEC`` (exposure-meter flux-weighted
midpoint ``EXM0FWMP`` [s after open] when it lies within the exposure,
else ``EXPTIME / 2``; ``X2MIDSRC`` says which), ``AIRMASS1``, ``X2GAIN = 1``
(the Err array is in the flux's units), ``X2HELIO`` (the removed
heliocentric velocity, km/s).
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
from astropy.io import fits

__all__ = ["makee_wavelengths", "write_hires_proc"]

C_KMS = 299792.458

#: Primary-header cards not copied (structure, or rewritten here).
_SKIP = ("SIMPLE", "BITPIX", "NAXIS", "EXTEND", "BSCALE", "BZERO", "DATE-OBS", "X2GAIN", "AIRMASS1")


def _true(v) -> bool:
    return str(v).strip().upper() in ("T", "TRUE", "1", "IN", "YES")


def makee_wavelengths(hdr: fits.Header, nrow: int, ncol: int) -> np.ndarray:
    """(nrow, ncol) MAKEE wavelengths [A] as stored (vacuum, heliocentric);
    rows without coefficients are 0."""
    x = np.arange(ncol, dtype=np.float64)
    out = np.zeros((nrow, ncol))
    for i in range(nrow):
        k0, k4 = f"WV_0_{i + 1:02d}", f"WV_4_{i + 1:02d}"
        if k0 not in hdr:
            continue
        c = [float(v) for v in (str(hdr[k0]) + " " + str(hdr.get(k4, ""))).split()]
        out[i] = np.polynomial.polynomial.polyval(x, c)
    return out


def _sibling(flux_path: Path, kind: str) -> Path:
    return flux_path.with_name(flux_path.name.replace("_Flux", f"_{kind}"))


def write_hires_proc(
    flux_path: str | Path,
    dest: str | Path,
    norders: int = 18,
    overwrite: bool = False,
) -> Path:
    """Convert one MAKEE ``*_Flux.fits[.gz]`` (with its ``_Err`` or ``_Var``
    sibling) to ``dest`` (``*.proc.fits``), one channel, ``norders`` orders
    (product order index = MAKEE row - 1)."""
    flux_path, dest = Path(flux_path), Path(dest)
    with fits.open(flux_path, memmap=False) as hl:
        prim = hl[0].header.copy()
        flux = np.asarray(hl[0].data, np.float64)
    nrow, ncol = flux.shape
    if nrow > norders:
        raise ValueError(f"{flux_path.name}: {nrow} rows > norders {norders}")
    errp, varp = _sibling(flux_path, "Err"), _sibling(flux_path, "Var")
    if errp.exists():
        err = np.asarray(fits.getdata(errp), np.float64)
    elif varp.exists():
        v = np.asarray(fits.getdata(varp), np.float64)
        err = np.sqrt(np.where(v > 0, v, np.nan))
    else:
        raise FileNotFoundError(f"{flux_path.name}: no _Err or _Var file")
    wave = makee_wavelengths(prim, nrow, ncol)
    helio = 0.0
    if "HELIOCNT" in prim and "HELIOVEL" in prim:
        helio = float(prim["HELIOVEL"])
        wave = wave / (1.0 + helio / C_KMS)
    good = np.isfinite(flux) & np.isfinite(err) & (err > 0) & (wave > 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        ivar = np.where(good, 1.0 / np.where(good, err, 1.0) ** 2, 0.0)
    shape = (1, norders, ncol)
    F, IV, W, M = np.zeros(shape), np.zeros(shape), np.zeros(shape), np.zeros(shape, np.uint8)
    F[0, :nrow] = np.where(good, flux, 0.0)
    IV[0, :nrow] = ivar
    W[0, :nrow] = np.where(wave > 0, wave, 0.0)
    M[0, :nrow] = good

    hdr = fits.Header()
    for card in prim.cards:
        k = card.keyword
        if not k or k.startswith("NAXIS") or k in _SKIP or k in ("COMMENT", "HISTORY"):
            continue
        try:
            hdr.append(card)
        except (ValueError, fits.VerifyError):
            continue
    dbeg = str(prim.get("DATE_BEG") or "").strip()
    dobs = str(prim.get("DATE-OBS") or "").strip()
    if "T" not in dbeg:
        ut = str(prim.get("UTC") or prim.get("UT") or "").strip()
        dbeg = f"{dobs[:10]}T{ut}" if ut else dobs
    hdr["DATE-OBS"] = (dbeg, "shutter open UTC (from DATE_BEG)")
    hdr["X2DATE"] = (dobs, "MAKEE DATE-OBS as delivered")
    hdr["X2I2CELL"] = ("in" if _true(prim.get("IODIN")) else "out", "iodine cell (from IODIN)")
    exptime = float(prim.get("EXPTIME") or 0.0)
    mid, src = 0.5 * exptime, "EXPTIME/2"
    try:
        fw = float(prim.get("EXM0FWMP"))
        if 0.0 < fw <= exptime:
            mid, src = fw, "EXM0FWMP"
    except (TypeError, ValueError):
        pass
    hdr["X2MIDSEC"] = (mid, "midpoint [s after shutter open]")
    hdr["X2MIDSRC"] = (src, "source of X2MIDSEC")
    try:
        hdr["AIRMASS1"] = (float(prim.get("AIRMASS")), "AIRMASS")
    except (TypeError, ValueError):
        pass
    hdr["X2GAIN"] = (1.0, "Err in flux units")
    hdr["X2HELIO"] = (helio, "heliocentric v divided out [km/s]")
    hdr["X2WAVE"] = ("makee", "wavelength source")
    hdr["X2SRC"] = (flux_path.name, "MAKEE file (specfast hires_makee)")
    out = fits.HDUList(
        [
            fits.PrimaryHDU(F.astype(np.float32), header=hdr),
            fits.ImageHDU(IV.astype(np.float32), name="IVAR"),
            fits.ImageHDU(W, name="WAVE"),
            fits.ImageHDU(M, name="MASK"),
        ]
    )
    dest.parent.mkdir(parents=True, exist_ok=True)
    out.writeto(dest, overwrite=overwrite, output_verify="silentfix")
    return dest
