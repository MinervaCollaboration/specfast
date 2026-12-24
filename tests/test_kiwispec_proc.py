"""KiwiSpec .proc.fits reader (specfast.converters.kiwispec_proc)."""

from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from specfast.converters.kiwispec_proc import read_proc
from specfast.instrument import load_instrument

INS = Path(__file__).resolve().parents[1] / "src/specfast/instruments/kiwispec.yaml"


def _write(path, nchan, norder, npix=64):
    flux = np.full((nchan, norder, npix), 100.0, np.float32)
    h = fits.PrimaryHDU(flux)
    h.header["DATE-OBS"] = "2019-01-01T00:00:00.000"
    h.header["EXPTIME"] = 300.0
    fits.HDUList([h, fits.ImageHDU(np.ones_like(flux))]).writeto(path)


def test_read_proc_refuses_an_order_count_the_instrument_does_not_have(tmp_path):
    """Renumbering orders from 0 would silently attach order-dependent
    calibrations to the wrong orders; a mismatch must raise."""
    ins = load_instrument(INS)
    a = ins.arms[0]
    p = tmp_path / "n20190101.S.0001.proc.fits"
    _write(p, len(a.channels), len(a.orders) - 3)
    with pytest.raises(ValueError, match="orders"):
        read_proc(p, ins)
    q = tmp_path / "n20190101.S.0002.proc.fits"
    _write(q, len(a.channels), len(a.orders))
    spec = read_proc(q, ins)
    assert spec.arms[0].orders == tuple(a.orders)
