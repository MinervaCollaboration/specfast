"""Multi-star mode, phase 1: two fixed templates blended in one spectrum
(DESIGN, "Several stars in one spectrum")."""

import dataclasses

import numpy as np
import pytest
from synth import make_scene

from specfast.config import ConfigError
from specfast.doppler import ExposureContext, StarBlend, StarTemplate
from specfast.doppler.fastfit import fit_block_fast
from specfast.doppler.runconfig import parse_run_config

FREE = [("star", "v"), ("wavelength", "coeffs"), ("iodine", "k"), ("continuum", "coeffs")]


def _blend_scene(f=0.3):
    sc = make_scene(seed=3)
    a = sc.model.factor("star")
    b = make_scene(seed=8).model.factor("star")  # another star's lines
    blend = StarBlend(lnlam=a.lnlam, flux=a.flux, lnlam2=b.lnlam, flux2=b.flux)
    factors = tuple(blend if c.name == "star" else c for c in sc.model.factors)
    model = dataclasses.replace(sc.model, factors=factors)
    truth = {c: dict(d) for c, d in sc.truth.items()}
    truth["star"] = {"v": np.array([1234.5]), "v2": np.array([-8000.0]), "f": np.array([f])}
    return model, truth


def test_blend_with_no_companion_light_is_the_star_template():
    sc = make_scene(seed=3)
    a = sc.model.factor("star")
    blend = StarBlend(lnlam=a.lnlam, flux=a.flux, lnlam2=a.lnlam, flux2=0.5 * a.flux)
    ctx = ExposureContext(z_bary=7e-5)
    x = sc.model.grid.lnlam
    p = {"v": np.array([321.0]), "v2": np.array([-5e3]), "f": np.array([0.0])}
    one = StarTemplate(lnlam=a.lnlam, flux=a.flux).evaluate({"v": p["v"]}, x, ctx)
    np.testing.assert_array_equal(blend.evaluate(p, x, ctx), one)


@pytest.mark.parametrize("static", [False, True])
def test_block_fit_recovers_both_stars(static):
    model, truth = _blend_scene()
    ctx = ExposureContext(z_bary=5e-5)
    data = model.evaluate(truth, ctx)
    sigma = np.sqrt(np.abs(data))
    rng = np.random.default_rng(4)
    noisy = data + rng.normal(0, 1, data.size) * sigma
    start = {c: dict(d) for c, d in truth.items()}
    start["star"] = dict(truth["star"], v=np.array([900.0]))
    if not static:
        start["star"]["v2"] = np.array([-8300.0])
    start["iodine"] = {"k": np.array([1.05])}
    start["continuum"] = {"coeffs": truth["continuum"]["coeffs"] * 1.03}
    free = FREE + ([] if static else [("star", "v2")])
    sol = fit_block_fast(model, noisy, sigma, ctx, start, free)
    assert sol.converged
    v, sv = sol.value_sigma("star", "v")
    assert abs(v - 1234.5) < 4 * sv
    if not static:
        v2, sv2 = sol.value_sigma("star", "v2")
        assert abs(v2 + 8000.0) < 4 * sv2
        assert sv2 > sv  # the fainter star is measured less well
    else:
        assert float(sol.params["star"]["v2"][0]) == -8000.0
    sol0 = fit_block_fast(model, data, sigma, ctx, start, free + [("star", "f")])
    assert abs(sol0.value_sigma("star", "v")[0] - 1234.5) < 1e-3
    assert abs(float(sol0.params["star"]["f"][0]) - 0.3) < 1e-6


def _cfg(mode="fixed", fraction=0.3):
    return {
        "schema_version": 1,
        "instrument": "hires",
        "output": "out",
        "star": {"name": "x", "ra_deg": 0.0, "dec_deg": 0.0},
        "targets": [
            {
                "star": {"name": "A", "ra_deg": 1.0, "dec_deg": 2.0},
                "template": "a.npz",
                "mode": mode,
                "companion": {"template": "b.npz", "fraction": fraction, "rv_kms": -8.0},
            }
        ],
        "calibrations": {"template": "a.npz"},
        "inputs": {"directory": "."},
    }


def test_companion_config_parses_and_is_validated():
    cfg = parse_run_config(_cfg())
    c = cfg.targets[0].companion
    assert (c.template, c.fraction, c.rv_kms, c.static, c.fit_fraction) == (
        "b.npz", 0.3, -8.0, False, False
    )  # fmt: skip
    with pytest.raises(ConfigError, match="companion needs mode fixed"):
        parse_run_config(_cfg(mode="modify"))
    with pytest.raises(ConfigError, match="fraction"):
        parse_run_config(_cfg(fraction=1.0))
    bad = _cfg()
    bad["targets"][0]["companion"]["v_range_kms"] = 0.0
    with pytest.raises(ConfigError, match="v_range_kms"):
        parse_run_config(bad)
