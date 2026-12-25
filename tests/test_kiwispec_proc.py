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


def test_kiwispec_fluxmid_is_the_midpoint():
    # robofast frames: FLUXMID (JD, UTC) where a flux record exists, UNKNOWN
    # otherwise; older frames have no FLUXMID
    from astropy.time import Time

    from specfast.doppler.engine import flux_midpoint_s

    hk = load_instrument("kiwispec").header
    assert hk.midpoint_jd_utc == ("FLUXMID",)
    t0 = Time("2026-12-11T12:56:50.898", scale="utc")
    h = fits.Header({"DATE-OBS": t0.isot, "EXPTIME": 1800.0, "FLUXSRC": "fau"})
    h["FLUXMID"] = float(t0.jd) + 876.0 / 86400.0
    assert flux_midpoint_s(h, hk, float(t0.mjd), 1800.0) == pytest.approx(876.0, abs=0.01)
    h["FLUXMID"] = "UNKNOWN"
    assert flux_midpoint_s(h, hk, float(t0.mjd), 1800.0) is None
    del h["FLUXMID"]
    assert flux_midpoint_s(h, hk, float(t0.mjd), 1800.0) is None
