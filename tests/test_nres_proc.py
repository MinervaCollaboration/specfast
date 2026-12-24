"""NRES -> .proc.fits for the Doppler engine (synthetic BANZAI-NRES files only)."""

import numpy as np
import pytest
from astropy.io import fits

from specfast.converters.kiwispec_proc import read_proc
from specfast.converters.nres import NPIX, ORDERS
from specfast.converters.nres_proc import SHAPE, SITES, write_nres_proc, write_proc_arrays
from specfast.instrument import load_instrument
from tests.test_nres import make_e92


@pytest.mark.parametrize("sci", [0, 2])
def test_write_nres_proc_round_trip(tmp_path, sci):
    src = tmp_path / "x-e92-1d.fits"
    rows = make_e92(src, sci_fibre=sci)
    dest = write_nres_proc(src, tmp_path / "x.proc.fits", blaze=True)
    with fits.open(dest) as hl:
        assert hl[0].data.shape == SHAPE
        assert hl[0].header["X2GAIN"] == 1.0
        assert hl[0].header["SCIFIBER"] == sci
        assert hl[2].data.dtype.kind == "f" and hl[2].data.dtype.itemsize == 8
    spec = read_proc(dest, load_instrument("nres"))
    a = spec.arms[0]
    _, m, f, w, flux, unc, bz, mask = rows[1]  # first science-fibre row
    i = m - ORDERS[0]
    good = (mask == 0) & (w > 0)
    np.testing.assert_allclose(a.flux[f, i][good], (flux / bz)[good], rtol=1e-6)
    np.testing.assert_allclose(a.variance[f, i][good], (unc**2 / bz**2)[good], rtol=1e-5)
    np.testing.assert_allclose(a.wavelength[f, i][good], w[good], rtol=0, atol=1e-9)
    assert not np.isfinite(a.variance[f, i][~good]).any()
    # orders with no trace stay masked
    assert not np.isfinite(a.variance[f, 0]).any()


def test_science_only_masks_other_fibres(tmp_path):
    src = tmp_path / "x-e92-1d.fits"
    make_e92(src, sci_fibre=2)
    dest = write_nres_proc(src, tmp_path / "x.proc.fits", science_only=True)
    with fits.open(dest) as hl:
        good = hl["MASK"].data.astype(bool)
    assert good[2].any() and not good[0].any() and not good[1].any()


def test_write_proc_arrays_places_one_fibre(tmp_path):
    orders = [80, 81]
    w = np.vstack([np.linspace(5000, 5050, NPIX), np.linspace(5050, 5100, NPIX)])
    f = np.full((2, NPIX), 100.0)
    v = np.full((2, NPIX), 4.0)
    g = np.ones((2, NPIX), bool)
    g[0, 5] = False
    bz = np.full((2, NPIX), 2.0)
    dest = write_proc_arrays(
        tmp_path / "y.proc.fits",
        0,
        orders,
        f,
        v,
        w,
        g,
        {"DATE-OBS": "2021-01-01T00:00:00", "EXPTIME": 600.0, "AIRMASS": 1.2, "SITEID": "lsc"},
        blaze_array=bz,
    )
    with fits.open(dest) as hl:
        fl, iv, wv, mk = (hl[k].data for k in range(4))
        h = hl[0].header
        assert h["AIRMASS1"] == 1.2 and h["SITEID"] == "lsc"
        assert (h["LATITUDE"], h["LONGITUD"], h["HEIGHT"]) == SITES["lsc"]
        assert h["X2SITE"] == "nres_proc.SITES" and "SITES['lsc']" in str(h["HISTORY"])
    i = 80 - ORDERS[0]
    assert fl[0, i, 0] == pytest.approx(50.0) and iv[0, i, 0] == pytest.approx(1.0)
    assert mk[0, i, 5] == 0 and mk[0, i, 6] == 1
    assert mk.sum() == 2 * NPIX - 1
    np.testing.assert_allclose(wv[0, i + 1], w[1])
    with pytest.raises(ValueError):
        write_proc_arrays(tmp_path / "z.proc.fits", 1 + 5, orders, f, v, w, g, {})


def test_engine_takes_each_nres_frame_site_from_its_header(tmp_path):
    from specfast.doppler.engine import frame_site

    inst = load_instrument("nres")
    assert inst.site is None  # four units, no instrument-wide site
    w = np.linspace(5000, 5050, NPIX)[None]
    one = np.ones((1, NPIX))
    for code in ("lsc", "tlv"):
        dest = write_proc_arrays(
            tmp_path / f"{code}.proc.fits",
            0,
            [80],
            100 * one,
            one,
            w,
            one.astype(bool),
            {"DATE-OBS": "2021-01-01T00:00:00", "EXPTIME": 600.0, "SITEID": code},
        )
        s = frame_site(fits.getheader(dest), inst)
        assert s is not None and s.name == code
        assert (s.latitude_deg, s.longitude_deg, s.height_m) == SITES[code]


def test_wavelength_rows_are_complete_where_flux_is_masked(tmp_path):
    # the engine windows a trace by its first and last wavelength, so masked
    # edges (and pixels without a source wavelength) must still carry one
    x = np.arange(NPIX)
    w = 5000 + 0.0125 * x + 1e-7 * x**2
    src_w = np.where((x < 300) | (x > 3900), np.nan, w)[None]
    good = np.isfinite(src_w)
    one = np.ones((1, NPIX))
    dest = write_proc_arrays(
        tmp_path / "z.proc.fits",
        2,
        [86],
        100 * one,
        one,
        src_w,
        good,
        {"DATE-OBS": "2021-01-01T00:00:00", "EXPTIME": 600.0, "SITEID": "elp"},
    )
    a = read_proc(dest, load_instrument("nres")).arms[0]
    row = a.wavelength[2, a.orders.index(86 - ORDERS[0])]
    assert np.all(np.isfinite(row)) and np.all(np.diff(row) > 0)
    np.testing.assert_allclose(row[good[0]], w[good[0]], rtol=0, atol=1e-9)
    np.testing.assert_allclose(row, w, rtol=0, atol=1e-6)  # smooth source: extrapolation exact
    assert not np.isfinite(a.variance[2, 86 - ORDERS[0]][~good[0]]).any()
    # a trace with no wavelength stays empty
    assert np.all(a.wavelength[0, 0] == 0)


def test_complete_wavelength_is_continuous_for_a_non_polynomial_row():
    # a real solution is not a low-order polynomial over the order; the fill
    # must not leave a step where the valid pixels end
    from specfast.converters.nres_proc import complete_wavelength

    x = np.arange(NPIX)
    w = 5000 + 0.0125 * x + 1e-7 * x**2 + 0.02 * np.sin(x / 90.0)
    src = np.where((x < 500) | (x > 4020), np.nan, w)
    src[2000:2010] = 0.0  # an interior gap
    row = complete_wavelength(src[None])[0]
    ok = np.isfinite(src) & (src > 0)
    assert np.all(np.diff(row) > 0)
    np.testing.assert_array_equal(row[ok], w[ok])


def test_smoothed_blaze_keeps_the_flat_pixel_pattern_out_of_the_spectrum(tmp_path):
    # the science frame sees the smooth blaze; the lamp flat adds its own pixel-scale structure
    x = np.arange(NPIX)
    smooth = 1.0 - ((x - NPIX / 2) / NPIX) ** 2
    rng = np.random.default_rng(1)
    flat = smooth * (1 + 0.03 * rng.standard_normal(NPIX))
    w = np.linspace(4200, 4250, NPIX)[None]
    f = (100.0 * smooth)[None]
    args = (np.ones((1, NPIX)), w, np.ones((1, NPIX), bool), {"SITEID": "lsc"})
    hdr = {}
    for name, sm in (("raw", None), ("sg", 201)):
        dest = write_proc_arrays(
            tmp_path / f"{name}.proc.fits",
            0,
            [110],
            f,
            *args,
            blaze_array=flat[None],
            blaze_smooth=sm,
        )
        with fits.open(dest) as hl:
            fl, mk = hl[0].data[0, 110 - ORDERS[0]], hl[3].data[0, 110 - ORDERS[0]]
            hdr[name] = hl[0].header["X2BLAZE"]
        inner = (mk == 1) & (x > 300) & (x < NPIX - 300)
        hdr[name + "_rms"] = np.std(fl[inner] / 100.0 - 1)
    assert hdr["raw_rms"] > 0.02  # the flat's pattern, stamped in
    assert hdr["sg_rms"] < 0.004  # gone, apart from the smoothing's own noise
    assert "SG-smoothed 201 px" in hdr["sg"] and "SG" not in hdr["raw"]


def test_airmass_card_follows_the_science_fibre(tmp_path):
    """A fibre-2 frame's airmass lands in AIRMASS3, where the engine reads
    fibre2's airmass (review finding: it was always AIRMASS1, so fibre2
    frames got 1.0)."""
    from specfast.doppler.engine import _frame_airmass

    orders = [80]
    w = np.linspace(5000.0, 5010.0, NPIX)[None]
    one = np.ones((1, NPIX))
    hdr = {"DATE-OBS": "2021-01-01T00:00:00", "EXPTIME": 600.0, "AIRMASS": 1.8, "SITEID": "lsc"}
    dest = write_proc_arrays(tmp_path / "f2.proc.fits", 2, orders, one, one, w, one > 0, hdr)
    h = fits.getheader(dest)
    assert h["AIRMASS3"] == 1.8 and "AIRMASS1" not in h
    am, missing = _frame_airmass(h, ("fibre0", "fibre1", "fibre2"))
    assert am[2] == 1.8 and missing == []


def test_engine_airmass_falls_back_and_reports_missing():
    from specfast.doppler.engine import _frame_airmass

    chans = ("fibre0", "fibre1", "fibre2")
    am, missing = _frame_airmass(fits.Header({"AIRMASS": 1.4}), chans)
    assert am[:3] == (1.4, 1.4, 1.4) and missing == []
    am, missing = _frame_airmass(fits.Header({"AIRMASS1": 1.3}), chans)
    assert am[:3] == (1.3, 1.0, 1.0) and missing == ["fibre1", "fibre2"]
