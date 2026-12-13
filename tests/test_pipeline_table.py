"""``wavelength.base: pipeline``: the stored wavelengths are the base curve,
tabulated, not a low-degree polynomial fitted across the window. On a full
echelle order a quadratic misplaces pixels by several px; with a learned
template that static error becomes a barycentric-dependent velocity error
(alpha = -1000 d(dx)/dx m/s per km/s)."""

from types import SimpleNamespace

import numpy as np

from specfast.doppler.engine import OrderWorker
from specfast.doppler.library import OpticsWavelength
from specfast.doppler.runconfig import parse_run_config

NPIX = 4096


def _cfg(**w):
    return parse_run_config(
        dict(
            schema_version=1,
            instrument="x",
            output="o",
            star=dict(name="S", ra_deg=0.0, dec_deg=0.0),
            calibrations=dict(template="t.npz"),
            inputs=dict(directory="d"),
            model=dict(wavelength=dict(base="pipeline", fit_perturbation=False, **w)),
        )
    )


def _row():
    """An echelle-like order: 4096 px, a cubic and a quartic term."""
    t = (np.arange(NPIX) - 2047.5) / 2047.5
    return 5000.0 + 30.0 * t - 1.5 * t**2 + 0.08 * t**3 + 0.03 * t**4


def _init(cfg, row):
    worker = SimpleNamespace(cfg=cfg, cal=SimpleNamespace(distortion=None), log=[])
    return OrderWorker._initial_wavelength(worker, None, "A", 1, row, NPIX)


def test_pipeline_base_is_the_stored_table():
    row = _row()
    coeffs, _, _, D, lam, table = _init(_cfg(), row)
    assert coeffs is None and D is None and table is not None
    assert np.array_equal(lam, row) and np.array_equal(table, row)
    wave = OpticsWavelength(degree=2, x_center=2047.5, x_scale=2047.5, base_table=table)
    pix = np.arange(NPIX, dtype=float)
    got = wave.evaluate({"coeffs": np.zeros(3)}, pix, None)
    assert np.max(np.abs(got - row)) < 1e-9


def test_polynomial_base_misplaces_a_full_order():
    """The old behaviour (pipeline_table false) is kept, and is visibly
    wrong on a full order: the misfit is many pixels."""
    row = _row()
    *_, table = _init(_cfg(pipeline_table=False), row)
    assert table is None
    t = (np.arange(NPIX) - 2047.5) / 2047.5
    fit = np.polynomial.polynomial.polyval(t, np.polynomial.polynomial.polyfit(t, row, 2))
    miss_px = np.max(np.abs((fit - row) / np.gradient(row)))
    assert miss_px > 1.0
