"""NRES (BANZAI-NRES ``e92-1d``) -> ``.proc.fits`` for the Doppler engine.

The engine (:mod:`specfast.doppler.engine`) reads only the ``.proc.fits``
layout of :func:`specfast.converters.kiwispec_proc.read_proc`::

    HDU0  flux, (channel, order, pixel) = (3, 68, 4096), float32 + header
    HDU1  inverse variance, float32
    HDU2  wavelength [Angstrom, vacuum], float64
    HDU3  mask, uint8 (1 = good, 0 = bad)

Channel index c is BANZAI fibre c (``fibre0``, ``fibre1`` = simultaneous
ThAr, ``fibre2``); order index i is echelle order m = 52 + i, as in
``instruments/nres.yaml`` and :func:`specfast.converters.nres.read_banzai_1d`.
Flux and variance are BANZAI's optimally extracted electrons, so the file
says ``X2GAIN = 1``.

Two entry points:

- :func:`write_nres_proc` converts one ``e92-1d`` file. ``wavelength``
  (shape (3, 68, 4096)) replaces BANZAI's wavelengths, e.g. with a drift-
  corrected solution; ``science_only`` masks every channel but the frame's
  science fibre (header ``SCIFIBER``).
- :func:`write_proc_arrays` writes already-read arrays (any subset of
  orders of one fibre) into the full layout, for products that keep only
  the science fibre.

``blaze=True`` divides flux by the lamp-flat blaze (``SPECTRUM.blaze``) and
variance by its square, and masks pixels where the blaze is below
``blaze_floor`` of its order maximum; the engine's low-order continuum
cannot follow NRES's full blaze shape across 4096 pixels. ``X2BLAZE``
records the choice. ``blaze_smooth`` (odd pixel count, default none) divides by
a Savitzky-Golay-smoothed blaze (cubic over that window) instead of the raw one:
the lamp flat's own pixel-scale structure (about 0.5% rms in the red, several
percent in the blue NRES orders) is otherwise stamped into every frame as a
fixed detector-frame pattern, which a data-learned template partly absorbs and
which then pulls velocities toward the observed frame. ``AIRMASS`` is also
written as ``AIRMASS<c+1>`` for the science fibre c (header ``SCIFIBER``, or the
fibre given to ``write_proc_arrays``): the engine reads airmass per channel.

BANZAI-NRES ``e92-1d`` headers carry ``SITEID`` but not the observatory's
position, which the engine reads per frame (``LATITUDE``, ``LONGITUD``,
``HEIGHT``). Where they are missing they are added from :data:`SITES`, the
values in the raw (``e00``) frame headers of each site. The 1-m telescopes
of a site are tens of metres apart, far below what matters for a
barycentric correction.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
from astropy.io import fits

from specfast.converters.nres import CHANNELS, NPIX, ORDERS, read_banzai_1d, read_banzai_blaze

__all__ = ["SITES", "write_nres_proc", "write_proc_arrays"]

#: Header cards not copied (structure, or rewritten here).
_SKIP = (
    "SIMPLE", "BITPIX", "NAXIS", "EXTEND", "BSCALE", "BZERO", "X2GAIN",
    "AIRMASS1", "AIRMASS2", "AIRMASS3",
)  # fmt: skip
SHAPE = (len(CHANNELS), len(ORDERS), NPIX)
#: SITEID -> (latitude [deg], east longitude [deg], height [m]), from the raw
#: NRES frame headers (LATITUDE, LONGITUD, HEIGHT).
SITES = {
    "lsc": (-30.1673305556, -70.8046611111, 2201.0),
    "elp": (30.679833, -104.015173, 2030.0),
    "cpt": (-32.34734167, 20.81003889, 1760.0),
    "tlv": (30.595833, 34.763333, 861.4),
}


def smooth_blaze(bz, window):
    """Savitzky-Golay (cubic) smoothing of each blaze row over ``window`` pixels;
    non-finite or non-positive pixels are bridged by linear interpolation first
    and stay non-finite in the result."""
    from scipy.signal import savgol_filter

    bz = np.array(bz, np.float64, copy=True)
    out = np.full_like(bz, np.nan)
    rows = bz.reshape(-1, bz.shape[-1])
    res = out.reshape(-1, bz.shape[-1])
    x = np.arange(bz.shape[-1])
    for i, b in enumerate(rows):
        ok = np.isfinite(b) & (b > 0)
        if ok.sum() < window:
            continue
        filled = np.interp(x, x[ok], b[ok])
        sm = savgol_filter(filled, window, 3, mode="interp")
        res[i] = np.where(ok, sm, np.nan)
    return out


def _divide_blaze(flux, var, good, bz, floor, smooth=None):
    if smooth:
        bz = smooth_blaze(bz, smooth)
    peak = np.nanmax(np.where(np.isfinite(bz), bz, -np.inf), axis=-1, keepdims=True)
    good = good & np.isfinite(bz) & (bz > 0) & (bz >= floor * peak)
    bz = np.where(good, bz, 1.0)
    return flux / bz, var / bz**2, good


def _blaze_note(floor, smooth):
    sm = f", SG-smoothed {smooth} px" if smooth else ""
    return f"lamp-flat blaze divided, floor {floor}{sm}"


def complete_wavelength(wave, n_edge=200):
    """Fill every non-finite or non-positive pixel of each trace's wavelength row
    so that a trace with valid wavelengths has a complete, increasing row (the
    engine windows a trace by its first and last wavelength). Valid pixels are
    unchanged. Interior gaps: linear interpolation between valid neighbours.
    Leading/trailing gaps: a quadratic in pixel fitted to the ``n_edge`` valid
    pixels nearest that end, shifted to equal the end pixel exactly, so the row
    is continuous there. Masked pixels keep their MASK flag; rows with fewer than
    ``n_edge`` valid pixels stay 0."""
    wave = np.array(wave, dtype=np.float64, copy=True)
    flat = wave.reshape(-1, wave.shape[-1])
    x = np.arange(flat.shape[-1], dtype=float)
    for row in flat:
        ok = np.isfinite(row) & (row > 0)
        if ok.all():
            continue
        if ok.sum() < n_edge:
            row[:] = 0.0
            continue
        xi, yi = x[ok], row[ok]
        f, last = int(xi[0]), int(xi[-1])
        inner = ~ok & (x > f) & (x < last)
        row[inner] = np.interp(x[inner], xi, yi)
        for sl, xe, ye, x0 in (
            (slice(0, f), xi[:n_edge], yi[:n_edge], f),
            (slice(last + 1, None), xi[-n_edge:], yi[-n_edge:], last),
        ):
            if x[sl].size:
                c = np.polynomial.polynomial.polyfit(xe - x0, ye, 2)
                row[sl] = row[x0] + np.polynomial.polynomial.polyval(x[sl] - x0, c) - c[0]
    return wave


def _write(dest, flux, var, wave, good, header, overwrite, note, science_fibre=None):
    with np.errstate(divide="ignore", invalid="ignore"):
        ivar = np.where(good, 1.0 / np.where(good, var, 1.0), 0.0)
    hdr = fits.Header()
    for card in header.cards if isinstance(header, fits.Header) else []:
        k = card.keyword
        if not k or k.startswith("NAXIS") or k in _SKIP or k in ("COMMENT", "HISTORY"):
            continue
        try:
            hdr.append(card)
        except (ValueError, fits.VerifyError):
            continue
    if isinstance(header, dict):
        for k, v in header.items():
            if v is None or k in _SKIP or not isinstance(v, bool | int | float | str):
                continue
            try:
                hdr[k[:8]] = v
            except (ValueError, fits.VerifyError):
                continue
    site = str(hdr.get("SITEID", "")).strip().lower()
    if site in SITES and not all(k in hdr for k in ("LATITUDE", "LONGITUD", "HEIGHT")):
        lat, lon, hgt = SITES[site]
        hdr["LATITUDE"] = (lat, "[deg] site latitude (specfast nres_proc SITES)")
        hdr["LONGITUD"] = (lon, "[deg] site east longitude (nres_proc SITES)")
        hdr["HEIGHT"] = (hgt, "[m] site height (specfast nres_proc SITES)")
        hdr["X2SITE"] = ("nres_proc.SITES", "LATITUDE/LONGITUD/HEIGHT filled in from")
        hdr.add_history(f"specfast nres_proc: site position filled in from SITES[{site!r}]")
    hdr["X2GAIN"] = (1.0, "flux already in electrons (specfast nres_proc)")
    # the engine reads airmass per channel (AIRMASS<c+1> for fibre c): write it
    # for the science fibre, which is fibre 2 for half the two-telescope sites
    try:
        am = float(hdr.get("AIRMASS"))
    except (TypeError, ValueError):
        am = None
    if am is not None:
        sci = science_fibre if science_fibre is not None else hdr.get("SCIFIBER")
        if sci in CHANNELS:
            hdr[f"AIRMASS{int(sci) + 1}"] = (am, f"AIRMASS of science fibre {int(sci)}")
    for k, (v, c) in note.items():
        hdr[k] = (v, c)
    hl = fits.HDUList(
        [
            fits.PrimaryHDU(np.where(good, flux, 0.0).astype(np.float32), header=hdr),
            fits.ImageHDU(ivar.astype(np.float32), name="IVAR"),
            fits.ImageHDU(complete_wavelength(wave), name="WAVE"),
            fits.ImageHDU(good.astype(np.uint8), name="MASK"),
        ]
    )
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    hl.writeto(dest, overwrite=overwrite, output_verify="silentfix")
    return dest


def write_nres_proc(
    src: str | Path,
    dest: str | Path,
    overwrite: bool = False,
    blaze: bool = True,
    blaze_floor: float = 0.15,
    blaze_smooth: int | None = None,
    wavelength: np.ndarray | None = None,
    wavelength_source: str | None = None,
    science_only: bool = False,
) -> Path:
    """Write BANZAI-NRES ``e92-1d`` file ``src`` as ``dest`` (``*.proc.fits``)."""
    src = Path(src)
    spec, audit = read_banzai_1d(src, wavelength=wavelength, wavelength_source=wavelength_source)
    a = spec.arms[0]
    good = (a.mask == 0) & np.isfinite(a.variance) & (a.variance > 0) & np.isfinite(a.wavelength)
    fl, va = a.flux, a.variance
    if blaze:
        fl, va, good = _divide_blaze(
            fl, va, good, read_banzai_blaze(src), blaze_floor, blaze_smooth
        )
    prim = fits.getheader(src, 0)
    if science_only:
        sci = prim.get("SCIFIBER")
        if sci not in CHANNELS:
            raise ValueError(f"{src.name}: SCIFIBER {sci!r} is not a science fibre")
        keep = np.zeros(len(CHANNELS), bool)
        keep[int(sci)] = True
        good &= keep[:, None, None]
    note = {
        "X2BLAZE": (_blaze_note(blaze_floor, blaze_smooth) if blaze else "none", "blaze"),
        "X2WAVE": ((wavelength_source or a.wavelength_source)[:68], "wavelength source"),
        "X2SRC": (src.name[:68], "converted by specfast.converters.nres_proc"),
    }
    return _write(dest, fl, va, a.wavelength, good, prim, overwrite, note)


def write_proc_arrays(
    dest: str | Path,
    fibre: int,
    echelle_orders,
    flux: np.ndarray,
    variance: np.ndarray,
    wavelength: np.ndarray,
    good: np.ndarray,
    header: dict | fits.Header,
    blaze_array: np.ndarray | None = None,
    blaze_floor: float = 0.15,
    blaze_smooth: int | None = None,
    wavelength_source: str = "",
    source_name: str = "",
    overwrite: bool = False,
) -> Path:
    """Write one fibre's orders (``echelle_orders``; arrays shaped
    (len(echelle_orders), 4096)) into the full (3, 68, 4096) layout; every
    other (channel, order) is masked."""
    if fibre not in CHANNELS:
        raise ValueError(f"fibre {fibre} is not one of {sorted(CHANNELS)}")
    m = [int(x) for x in echelle_orders]
    if any(x not in ORDERS for x in m):
        raise ValueError(f"echelle orders outside {ORDERS[0]}..{ORDERS[-1]}: {m}")
    fl = np.zeros(SHAPE)
    va = np.ones(SHAPE)
    wv = np.zeros(SHAPE)
    gd = np.zeros(SHAPE, bool)
    idx = [x - ORDERS[0] for x in m]
    f, v, w = (np.asarray(x, np.float64) for x in (flux, variance, wavelength))
    g = (
        np.asarray(good, bool)
        & np.isfinite(f)
        & np.isfinite(v)
        & (v > 0)
        & np.isfinite(w)
        & (w > 0)
    )
    if blaze_array is not None:
        f, v, g = _divide_blaze(
            f, v, g, np.asarray(blaze_array, np.float64), blaze_floor, blaze_smooth
        )
    fl[fibre, idx], va[fibre, idx], wv[fibre, idx], gd[fibre, idx] = f, v, w, g
    note = {
        "X2BLAZE": (
            _blaze_note(blaze_floor, blaze_smooth) if blaze_array is not None else "none",
            "blaze",
        ),
        "X2WAVE": (wavelength_source[:68], "wavelength source"),
        "X2SRC": (source_name[:68], "converted by specfast.converters.nres_proc"),
    }
    return _write(dest, fl, va, wv, gd, header, overwrite, note, science_fibre=fibre)
