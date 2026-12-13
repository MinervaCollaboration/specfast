"""The learned observed-frame factor (``ObservedCorrection``).

A static pattern in the observed frame (flat-field residuals, unmodelled
shallow tellurics) on an instrument without an iodine cell: an inferred
template without the term takes the pattern into the stellar frame, and
each exposure's velocity then depends on its barycentric correction. With
the term the pattern stays in the observed frame.
"""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest
from template_synth import GAMMA, PIX_KMS, build_model, ctx_of, make_blocks, make_scene, true_params
from test_engine import _multi_world

from specfast.config import TemplateConfig
from specfast.conventions import C_KMS
from specfast.doppler import LnGrid, ObservedCorrection
from specfast.doppler.components import ExposureContext
from specfast.doppler.engine import run
from specfast.doppler.grid import cubic_interpolate
from specfast.doppler.runconfig import ConfigError, parse_run_config
from specfast.doppler.template import infer_template


def test_component():
    grid = LnGrid.covering(5000.0, 5010.0, step_kms=1.0, margin_kms=0.0)
    oc = ObservedCorrection(correction=grid)
    dtau = 0.01 * np.sin(np.arange(grid.n))
    coords = np.linspace(grid.lnlam[2], grid.lnlam[-3], 50)
    ctx = ExposureContext(z_bary=1e-4, airmass=1.3)
    got = oc.evaluate({"dtau": dtau}, coords, ctx)
    assert np.allclose(got, np.exp(-cubic_interpolate(dtau, grid, coords)))
    assert oc.learned_terms({}, ctx) == (("dtau", grid, 1.0),)
    (spec,) = oc.parameters()
    assert spec.name == "dtau" and spec.fixed and spec.size == grid.n


def _case(learn, seed=3, gauge="none"):
    sc = make_scene(n_orders=1, npix=300, n_exp=16, gas_cell=False, seed=seed)
    o = sc.orders[0]
    lam = np.exp(o.grid.lnlam[[0, -1]])
    corr = LnGrid.covering(lam[0], lam[1], step_kms=PIX_KMS, margin_kms=0.0)
    rng = np.random.default_rng(seed + 7)
    truth = rng.normal(0.0, 0.01, corr.n)
    base = build_model(sc, o)
    obs = ObservedCorrection(correction=corr)
    truth_model = dataclasses.replace(base, factors=(*base.factors, obs))
    data = {}
    for e in range(len(sc.v)):
        p = true_params(sc, o, e, truth_model)
        p["observed"] = {"dtau": truth}
        clean = truth_model.evaluate(p, ctx_of(sc, e))
        data[(e, 0)] = (clean, np.sqrt(clean))
    model = truth_model if learn else base
    blocks = make_blocks(sc, data, [model], np.full(len(sc.v), GAMMA))
    if learn:
        for b in blocks:
            b.start["observed"] = {"dtau": np.zeros(corr.n)}
    cfg = TemplateConfig(
        mode="infer",
        iterations=6,
        learn_observatory=learn,
        observatory_terms=(("observed", 0.05, 0.05, gauge, 30.0),),
    )
    res = infer_template(blocks, {0: np.ones(o.tgrid.n)}, cfg)
    v, _ = res.velocity_array(range(len(sc.v)))
    err = v - sc.v
    err = err - err.mean()
    berv = sc.zb * C_KMS
    slope = np.polyfit(berv, err, 1)[0]
    return np.std(err), slope, res


def test_observed_term_keeps_the_pattern_out_of_the_template():
    rms0, slope0, _ = _case(learn=False)
    rms1, slope1, res = _case(learn=True)
    print(
        f"\nobserved-frame pattern 1%/pixel: without the term RV rms {rms0:.3g} m/s, "
        f"BERV slope {slope0:.3g} m/s per km/s; with it {rms1:.3g}, {slope1:.3g}"
    )
    assert ("observed", "dtau") in res.templates[0].observatory
    assert rms0 > 1.0
    assert rms1 < 0.2 * rms0


def test_engine_learns_the_term(tmp_path):
    # wiring: model.observed builds the factor, the template step learns it
    # beside the iodine correction under its own priors, and it is written
    cfg, _, _ = _multi_world(tmp_path, n_exp=4)
    base = dict(cfg, solver=dict(cfg["solver"], sweeps=2, tol_mps=0.0))
    obs = {"enabled": True, "node_kms": 1.2, "prior_sigma": 0.02}
    c = dict(base, output=str(tmp_path / "obs"))
    c["model"] = dict(base["model"], observed=obs)
    rc = parse_run_config(c)
    assert rc.model.observed.enabled and rc.model.observed.node_kms == 1.2
    z = np.load(run(rc) / "templates.npz")
    assert "o0_obs_observed.dtau" in z.files and "o0_obs_iodine.dtau" in z.files
    d = np.asarray(z["o0_obs_observed.dtau"], float)
    assert np.all(np.isfinite(d)) and np.any(d != 0.0)
    for bad in ({"enabled": True, "prior_sigma": 0.0}, {"enabled": True, "node_kms": -1}):
        c["model"] = dict(base["model"], observed=bad)
        with pytest.raises(ConfigError, match="model.observed"):
            parse_run_config(c)


def test_simulate_and_refit(tmp_path):
    # solver.simulate writes each block's model at a constant velocity per
    # target from a warm state; inputs.simulated_flux refits those data: the
    # velocity signal is gone and every block is rebuilt from the file
    from astropy.table import Table

    cfg, truth, _ = _multi_world(tmp_path, n_exp=4)
    base = dict(cfg, solver=dict(cfg["solver"], sweeps=2, tol_mps=0.0))
    first = run(parse_run_config(dict(base, output=str(tmp_path / "first"))))
    warm = dict(base["solver"], warm_start=str(first / "state.pkl"))
    sim = run(
        parse_run_config(
            dict(
                base,
                output=str(tmp_path / "sim"),
                solver=dict(warm, simulate=True, simulate_noise=False),
            )
        )
    )
    z = np.load(sim / "simulated.npz")
    rz = np.load(sim / "residuals.npz")
    dz = np.load(sim / "data.npz")
    assert sorted(dz.files) == sorted(z.files)
    assert sorted(rz.files) == sorted(z.files)
    r0 = rz[rz.files[0]]
    assert r0.shape == z[z.files[0]].shape and np.nanstd(r0) < 0.5
    nblocks = len(Table.read(first / "blocks.fits"))
    assert len(z.files) == nblocks
    refit = run(
        parse_run_config(
            dict(
                base,
                output=str(tmp_path / "refit"),
                inputs=dict(base["inputs"], simulated_flux=str(sim / "simulated.npz")),
                solver=warm,
            )
        )
    )
    assert len(Table.read(refit / "blocks.fits")) == nblocks
    e = Table.read(refit / "exposures.fits")
    for name in ("S", "T"):
        sel = [f".{name}." in str(f) for f in e["file"]]
        v = np.asarray(e[sel]["v"], float)
        assert np.std(v) < 0.1 * np.std(truth[name]), (name, v, truth[name])
    with pytest.raises(ConfigError, match="warm_start"):
        parse_run_config(dict(base, solver=dict(base["solver"], simulate=True)))


def test_fixed_templates_learn_the_term(tmp_path):
    # every target fixed and no learned iodine correction: the template step
    # still runs for the observed term (it used to be skipped: dtau stayed 0)
    cfg, _, _ = _multi_world(tmp_path, n_exp=4)
    tg = [dict(t, mode="fixed") for t in cfg["targets"][:1]]
    c = dict(
        cfg,
        targets=tg,
        output=str(tmp_path / "fx"),
        solver=dict(cfg["solver"], sweeps=3, tol_mps=0.0),
    )
    c["model"] = dict(
        cfg["model"], iodine={"learned_correction": False}, observed={"enabled": True}
    )
    z = np.load(run(parse_run_config(c)) / "templates.npz")
    d = np.asarray(z["o0_obs_observed.dtau"], float)
    assert np.any(d != 0.0) and "o0_flux" not in z.files
