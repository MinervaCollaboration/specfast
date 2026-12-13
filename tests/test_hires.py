"""Keck HIRES: instrument description and the MAKEE level-1 converter
(synthetic MAKEE-like files; no archive data needed)."""

import numpy as np
import pytest
from astropy.io import fits

from specfast.converters.hires_makee import C_KMS, makee_wavelengths, write_hires_proc
from specfast.converters.kiwispec_proc import read_proc
from specfast.doppler.engine import list_frames
from specfast.doppler.runconfig import parse_run_config
from specfast.instrument import load_instrument

NCOL = 400


def _coeffs(row):
    # lambda = c0 + c1 x + c2 x^2 (MAKEE stores up to 8; split over two cards)
    lam0 = 4909.0 * (72.0 / (72 - (row - 1)))
    return [lam0, 0.0215, -2.0e-7]


def _makee(
    tmp_path,
    nrow=17,
    helio=-4.5,
    fwmp=180.0,
    exptime=384.0,
    iodin=True,
    err=True,
    name="HI.20220402.44016",
):
    d = tmp_path / "ccd2"
    d.mkdir(exist_ok=True)
    rng = np.random.default_rng(1)
    flux = 1e4 + rng.normal(0, 50, (nrow, NCOL))
    e = np.full((nrow, NCOL), 100.0)
    e[2, 10] = 0.0  # a bad pixel
    h = fits.Header()
    h["DATE-OBS"] = "2022-04-02"
    h["DATE_BEG"] = "2022-04-02T12:13:36"
    h["UTC"] = "12:13:36.58"
    h["EXPTIME"] = exptime
    h["EXM0FWMP"] = fwmp
    h["IODIN"] = iodin
    h["AIRMASS"] = "1.55"
    h["RA"] = "17:07:21.83"
    h["DEC"] = "+62:28:44.4"
    h["VACUUM"] = "Air to vacuum correction applied."
    h["HELIOCNT"] = "Heliocentric correction applied."
    h["HELIOVEL"] = helio
    for r in range(1, nrow + 1):
        c = _coeffs(r)
        h[f"WV_0_{r:02d}"] = " ".join(f"{v:.10e}" for v in c[:2])
        h[f"WV_4_{r:02d}"] = " ".join(f"{v:.10e}" for v in c[2:])
    fp = d / f"{name}_2_Flux.fits.gz"
    fits.PrimaryHDU(flux.astype(np.float32), header=h).writeto(fp)
    if err:
        fits.PrimaryHDU(e.astype(np.float32)).writeto(d / f"{name}_2_Err.fits.gz")
    else:
        fits.PrimaryHDU((e**2).astype(np.float32)).writeto(d / f"{name}_2_Var.fits.gz")
    return fp, flux, e, h


def test_instrument_description():
    ins = load_instrument("hires")
    assert ins.gas_cell == "iodine"
    a = ins.arms[0]
    assert len(a.orders) == 18 and len(a.echelle_orders) == 18
    assert a.echelle_orders[0] == 72 and a.echelle_orders[-1] == 55
    assert set(a.rv_orders) <= set(a.orders)
    assert ins.header.midpoint_offset_s == ("X2MIDSEC",)
    assert ins.header.gas_cell_in_value == "in"


def test_wavelength_polynomial_and_helio(tmp_path):
    fp, flux, e, h = _makee(tmp_path)
    w = makee_wavelengths(h, 17, NCOL)
    x = np.arange(NCOL)
    c = _coeffs(5)
    assert np.allclose(w[4], c[0] + c[1] * x + c[2] * x * x)
    out = write_hires_proc(fp, tmp_path / "a.proc.fits")
    with fits.open(out) as hl:
        W = hl[2].data
        M = hl[3].data
        hdr = hl[0].header
        assert hl[0].data.shape == (1, 18, NCOL)
    # heliocentric scaling divided out: lambda_obs = lambda_helio / (1 + v/c)
    assert np.allclose(W[0, :17], w / (1 + (-4.5) / C_KMS), rtol=1e-12)
    # the absent 18th row: no wavelength, masked
    assert np.all(W[0, 17] == 0) and np.all(M[0, 17] == 0)
    assert M[0, 2, 10] == 0 and M[0, 2, 11] == 1
    assert hdr["DATE-OBS"] == "2022-04-02T12:13:36" and hdr["X2DATE"] == "2022-04-02"
    assert hdr["X2I2CELL"] == "in" and hdr["X2MIDSEC"] == 180.0 and hdr["X2MIDSRC"] == "EXM0FWMP"
    assert hdr["X2HELIO"] == -4.5 and hdr["AIRMASS1"] == 1.55


def test_read_back_and_fallbacks(tmp_path):
    # Var instead of Err, exposure meter outside the exposure, cell out
    fp, flux, e, _ = _makee(tmp_path, fwmp=900.0, iodin=False, err=False)
    out = write_hires_proc(fp, tmp_path / "b.proc.fits")
    hdr = fits.getheader(out)
    assert hdr["X2MIDSRC"] == "EXPTIME/2" and hdr["X2MIDSEC"] == 192.0
    assert hdr["X2I2CELL"] == "out"
    s = read_proc(out, load_instrument("hires"))
    a = s.arms[0]
    assert a.flux.shape == (1, 18, NCOL)
    ok = a.mask[0, 3] == 0
    assert np.allclose(a.variance[0, 3][ok], e[3][ok] ** 2, rtol=1e-5)
    assert not s.header.gas_cell_in
    assert s.header.date_obs_utc.startswith("2022-04-02T12:13:36")


def test_too_many_rows(tmp_path):
    fp, *_ = _makee(tmp_path, nrow=19)
    with pytest.raises(ValueError):
        write_hires_proc(fp, tmp_path / "c.proc.fits")


def test_engine_uses_the_flux_weighted_midpoint(tmp_path):
    fp, *_ = _makee(tmp_path, fwmp=100.0, exptime=400.0)
    proc = tmp_path / "proc"
    write_hires_proc(fp, proc / "HI.20220402.44016.proc.fits")
    fp2, *_ = _makee(tmp_path, fwmp=900.0, exptime=400.0, name="HI.20220402.50000")
    write_hires_proc(fp2, proc / "HI.20220402.50000.proc.fits")
    cfg = parse_run_config(
        dict(
            schema_version=1,
            instrument="hires",
            output=str(tmp_path / "out"),
            star=dict(name="TOI-4633", ra_deg=256.84, dec_deg=62.479),
            calibrations=dict(template=str(tmp_path / "none.npz")),
            inputs=dict(directory=str(proc)),
        )
    )
    log = []
    fr = {f.name: f for f in list_frames(cfg, load_instrument("hires"), log)}
    t0 = 59671.0 + (12 * 3600 + 13 * 60 + 36) / 86400.0
    a, b = fr["HI.20220402.44016"], fr["HI.20220402.50000"]
    assert a.mjd_mid == pytest.approx(t0 + 100.0 / 86400.0, abs=1e-9)
    # exposure meter outside the exposure: the converter wrote EXPTIME / 2
    assert b.mjd_mid == pytest.approx(t0 + 200.0 / 86400.0, abs=1e-9)
