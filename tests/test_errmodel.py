"""Fitted excess-variance model (specfast.errmodel): synthetic recovery."""

import json

import numpy as np
import pytest

from specfast import errmodel as EM
from specfast.config import ConfigError

# Truth of log s^2 [ln m^2/s^2]: intercept, cells T2 and T3 relative to T1,
# wavelength (per 100 nm about 550 nm), hour angle and its square (per
# hour), log(S/N / 100).
TRUE = {
    "intercept": np.log(4.0),
    "cell[T2]": 0.8,
    "cell[T3]": -0.7,
    "wavelength": -0.6,
    "ha^1": 0.15,
    "ha^2": 0.25,
    "snr": -0.8,
}
COVS = [
    "cell",
    {"name": "wavelength", "degree": 1, "center": 550.0, "scale": 100.0},
    {"name": "ha", "center": 0.0, "scale": 1.0},
    {"name": "snr", "center": float(np.log(100.0)), "scale": 1.0},
]


def simulate(
    seed=0,
    nights=40,
    exp_per_night=4,
    cells=("T1", "T2", "T3"),
    orders=12,
    K=30.0,
    period=17.3,
    scale=1.3,
    true=TRUE,
):
    """Blocks of a star with a sinusoidal RV: per (exposure, cell, order),
    v = RV(t) + offset(cell, order) + N(0, a sigma^2 + s^2(z))."""
    rng = np.random.default_rng(seed)
    lam = np.linspace(420.0, 680.0, orders)
    off = rng.normal(0.0, 40.0, (len(cells), orders))
    photon = rng.uniform(0.6, 1.6, orders)  # order-dependent photon content
    names = "file target channel cell order sub mjd_mid_utc v v_err wavelength ha snr rv_true"
    rows = {k: [] for k in names.split()}
    for n in range(nights):
        mjd0 = 60000.0 + 2.3 * n + rng.uniform(0, 0.3)
        for e in range(exp_per_night):
            mjd = mjd0 + 0.03 * e
            ha = rng.uniform(-4, 4)
            rv = K * np.sin(2 * np.pi * mjd / period)
            for ci, c in enumerate(cells):
                snr0 = rng.uniform(50, 200)
                for o in range(orders):
                    snr = snr0 * photon[o] * rng.uniform(0.8, 1.2)
                    sig = 250.0 / snr * rng.uniform(0.7, 1.4)
                    ls2 = (
                        true["intercept"]
                        + true.get(f"cell[{c}]", 0.0)
                        + true["wavelength"] * (lam[o] - 550.0) / 100.0
                        + true["ha^1"] * ha
                        + true["ha^2"] * ha * ha
                        + true["snr"] * np.log(snr / 100.0)
                    )
                    sd = np.sqrt(scale * sig * sig + np.exp(ls2))
                    vals = dict(
                        file=f"f{n:03d}_{e}",
                        target="star",
                        channel=c,
                        cell=c,
                        order=o,
                        sub=0,
                        mjd_mid_utc=mjd,
                        v=rv + off[ci, o] + rng.normal(0.0, sd),
                        v_err=sig,
                        wavelength=lam[o],
                        ha=ha,
                        snr=snr,
                        rv_true=rv,
                    )
                    for k, x in vals.items():
                        rows[k].append(x)
    return {k: np.asarray(v) for k, v in rows.items()}


def _z(model, name):
    i = model.names.index(f"log_s2:{name}")
    return (model.theta[i] - TRUE[name]) / model.stderr[i]


def test_recovers_joint_coefficients_without_absorbing_the_star():
    t = simulate()
    m = EM.fit(t, COVS, fit_on="within_exposure", offsets=["channel", "order"])
    assert m.stats["converged"] and m.stats["covariance_ok"]
    zs = {k: _z(m, k) for k in TRUE}
    assert max(abs(z) for z in zs.values()) < 3.5, zs
    za = (m.scale - 1.3) / (m.scale * m.stderr[0])
    assert abs(za) < 3.5
    # the same data without the stellar signal: the same fit (the signal
    # lives in the exposure velocities, not in the scatter)
    t0 = dict(t)
    t0["v"] = t["v"] - t["rv_true"]
    m0 = EM.fit(t0, COVS, fit_on="within_exposure", offsets=["channel", "order"])
    np.testing.assert_allclose(m.theta, m0.theta, atol=1e-6)


def test_within_night_fit_keeps_stellar_signal_out():
    # 4 exposures 43 min apart per night: a 17-day K = 30 m/s orbit moves
    # <1 m/s within a night, well under the ~5-10 m/s block scatter
    t = simulate(seed=3)
    m = EM.fit(t, COVS, fit_on="within_night", offsets=["channel", "order"])
    zs = {k: _z(m, k) for k in TRUE}
    assert max(abs(z) for z in zs.values()) < 3.5, zs
    # a fit on the whole data set about ONE unit absorbs the orbit into s^2
    t["one"] = np.zeros(t["v"].size, int)
    mb = EM.fit(t, COVS, fit_on="one", offsets=["channel", "order"])
    i = mb.names.index("log_s2:intercept")
    assert mb.theta[i] - TRUE["intercept"] > 10 * mb.stderr[i]


def test_reml_gets_the_scale_right_with_few_blocks_per_exposure():
    rng = np.random.default_rng(5)
    ne, nb = 3000, 3  # 3 blocks per exposure, one offset per block
    sig = rng.uniform(0.5, 3.0, (ne, nb))
    a_true, s_true = 1.5, 1.0
    v = (
        rng.normal(0, 10, (ne, 1))
        + rng.normal(0, 1, nb) * 30
        + rng.normal(0.0, np.sqrt(a_true * sig**2 + s_true**2))
    )
    t = dict(
        file=np.repeat(np.arange(ne), nb).astype(str),
        order=np.tile(np.arange(nb), ne),
        v=v.ravel(),
        v_err=sig.ravel(),
    )
    reml = EM.fit(t, [], clip=None)
    ml = EM.fit(t, [], clip=None, method="ml")
    for m in (reml, ml):
        assert m.names == ["log_a", "log_s2:intercept"]
    za = (reml.scale - a_true) / (reml.scale * reml.stderr[0])
    zs = (reml.coef[0] - np.log(s_true**2)) / reml.stderr[1]
    assert abs(za) < 3.5 and abs(zs) < 3.5, (reml.summary(), za, zs)
    # ML ignores the 1 + 2/3000 dof per exposure: variance low by ~2/3
    ratio = np.mean(ml.predict(t) / reml.predict(t))
    assert ratio == pytest.approx(2.0 / 3.0, abs=0.04)
    assert reml.stats["dof"] == ne * nb - ne - (nb - 1)


def test_train_mask_fit_and_apply_to_test():
    t = simulate(seed=7, nights=60)
    nights = np.floor(t["mjd_mid_utc"] - 0.5).astype(int)
    un = np.unique(nights)
    test_n = set(np.random.default_rng(1).choice(un, un.size // 2, replace=False).tolist())
    train = ~np.isin(nights, list(test_n))
    m = EM.fit(t, COVS, mask=train, fit_on="within_exposure", offsets=["channel", "order"])
    sub = {k: v[train] for k, v in t.items()}
    ms = EM.fit(sub, COVS, fit_on="within_exposure", offsets=["channel", "order"])
    np.testing.assert_allclose(m.theta, ms.theta, rtol=1e-6, atol=1e-8)
    assert m.stats["n_train_mask"] == int(train.sum())
    var = m.predict(t)
    assert var.shape == t["v"].shape and np.all(np.isfinite(var))
    # calibrated on the held-out nights, per cell; the formal errors are not
    cal = EM.calibration(t, m, "cell", mask=~train)
    for r in cal:
        assert 0.85 < r["chi2r_model"] < 1.15, cal
        assert r["chi2r_formal"] > 1.3
    cal_ha = EM.calibration(t, m, "ha", mask=~train, bins=[-2.0, 2.0])
    assert all(0.85 < r["chi2r_model"] < 1.15 for r in cal_ha), cal_ha


def test_weights_improve_combined_rv_scatter():
    true = dict(TRUE, **{"cell[T2]": 2.5, "cell[T3]": -1.0, "wavelength": -1.5})
    t = simulate(seed=11, true=true, scale=1.0)
    m = EM.fit(t, COVS, fit_on="within_exposure", offsets=["channel", "order"])
    by = ["file"]
    e_mod, _ = EM.combine_exposures(t, m, by=by, config=m.config)
    e_for, _ = EM.combine_exposures(t, variance=t["v_err"] ** 2, by=by, config=m.config)
    truth = {f: r for f, r in zip(t["file"], t["rv_true"], strict=True)}

    def rms(e):
        d = e["rv"] - np.array([truth[f] for f in e["file"]])
        return float(np.std(d - d.mean()))

    assert rms(e_mod) < 0.8 * rms(e_for), (rms(e_mod), rms(e_for))
    # errors calibrated: the RV residuals scatter as their errors say
    d = e_mod["rv"] - np.array([truth[f] for f in e_mod["file"]])
    pull = (d - np.average(d, weights=e_mod["rv_err"] ** -2)) / e_mod["rv_err"]
    assert 0.85 < np.std(pull) < 1.15
    assert np.nanmedian(e_mod["chi2r"]) == pytest.approx(1.0, abs=0.15)


def test_serialization_round_trip_and_provenance(tmp_path):
    t = simulate(seed=2, nights=10, orders=6)
    m = EM.fit(t, ["order", "cell", {"name": "snr"}])
    v = m.predict(t)
    for ext in (".json", ".npz"):
        m2 = EM.load(m.save(tmp_path / f"m{ext}"))
        np.testing.assert_allclose(m2.predict(t), v, rtol=1e-12)
        np.testing.assert_allclose(m2.covariance, m.covariance)
        assert m2.config == m.config and m2.names == m.names
    d = json.loads((tmp_path / "m.json").read_text())
    assert d["provenance"]["stage"] == "errmodel"
    assert len(d["provenance"]["train_data_sha256"]) == 64
    rows = m.summary()
    assert rows[0]["parameter"] == "log_a" and rows[1]["parameter"] == "a"
    assert "log_s2:order[1]" in EM.format_rows(rows)
    with pytest.raises(ValueError, match="not in the fit"):
        bad = dict(t, cell=np.full(t["v"].size, "T9"))
        m.predict(bad)


def test_config_parsing():
    cfg = EM.parse_config(
        {"covariates": ["order", "cell", "teff_bin", "ha", "snr"], "fit_on": "within_night"}
    )
    kinds = {c.name: (c.kind, c.degree, c.transform) for c in cfg.covariates}
    assert kinds["order"][0] == "categorical"
    assert kinds["ha"] == ("continuous", 2, "none")
    assert kinds["snr"] == ("continuous", 1, "log")
    c = EM.parse_config({"covariates": [{"name": "cell", "column": ["channel", "era"]}]})
    assert c.covariates[0].column == ("channel", "era")
    for bad in (
        {"covariates": ["nope"]},
        {"scale": "maybe"},
        {"bogus": 1},
        {"covariates": [{"name": "x"}]},
    ):
        with pytest.raises(ConfigError):
            EM.parse_config(bad)


def test_hour_angle():
    # RA = local sidereal time gives HA 0; 15 deg less RA gives +1 h
    mjd = 60000.25
    jd = mjd + 2400000.5
    lst = (280.46061837 + 360.98564736629 * (jd - 2451545.0) - 70.0) % 360.0
    assert EM.hour_angle_hours(mjd, lst, -70.0) == pytest.approx(0.0, abs=1e-9)
    assert EM.hour_angle_hours(mjd, lst - 15.0, -70.0) == pytest.approx(1.0, abs=1e-9)


def test_cli_fit_apply_with_split(tmp_path):
    from astropy.table import Table

    from specfast.errmodel_cli import main

    t = simulate(seed=4, nights=16, orders=6)
    cov = {k: t[k] for k in ("file", "channel", "order", "cell", "snr", "wavelength")}
    blk = {k: t[k] for k in t if k not in ("cell", "snr", "wavelength", "ha", "rv_true")}
    blk["converged"] = np.ones(t["v"].size, bool)
    Table(blk).write(tmp_path / "blocks.fits")
    Table(cov).write(tmp_path / "cov.csv", format="ascii.csv")
    files = np.unique(t["file"])
    split = np.where(np.arange(files.size) % 2 == 0, "train", "test")
    Table(dict(file=files, split=split)).write(tmp_path / "split.csv", format="ascii.csv")
    (tmp_path / "em.yaml").write_text(
        "error_model: {covariates: [order, cell, ha, snr], fit_on: within_night}\n"
    )
    common = ["--covariates", str(tmp_path / "cov.csv"), "--ra-deg", "150.0"]
    common += ["--longitude-deg", "-110.9"]
    assert (
        main(
            ["fit", str(tmp_path / "blocks.fits"), "--config", str(tmp_path / "em.yaml")]
            + ["--train", str(tmp_path / "split.csv"), "-o", str(tmp_path / "m.json")]
            + common
        )
        == 0
    )
    m = EM.load(tmp_path / "m.json")
    assert m.stats["n_train_mask"] == t["v"].size // 2
    assert {f["role"] for f in m.provenance["inputs"]} >= {"blocks", "train_split", "config"}
    out = tmp_path / "exp.fits"
    assert (
        main(
            ["apply", str(tmp_path / "blocks.fits"), "--model", str(tmp_path / "m.json")]
            + ["-o", str(out), "--blocks-out", str(tmp_path / "bw.fits")]
            + common
        )
        == 0
    )
    e = Table.read(out)
    assert len(e) == files.size * 3 and np.all(np.isfinite(e["rv"]))
    assert (
        main(
            ["summary", str(tmp_path / "m.json"), "--calibrate", str(tmp_path / "blocks.fits")]
            + ["--by", "cell", "--test", str(tmp_path / "split.csv")]
            + common
        )
        == 0
    )


def test_engine_hook_writes_reweighted_exposures(tmp_path):
    from astropy.table import Table

    from specfast.doppler.runconfig import ErrorModelRunConfig

    t = simulate(seed=9, nights=8, orders=5)
    blk = {k: t[k] for k in t if k not in ("rv_true",)}
    Table(blk).write(tmp_path / "blocks.fits")
    t["era"] = np.full(t["v"].size, "e0")  # not in blocks.fits: the engine labels it
    m = EM.fit(t, ["order", "cell"], era="era", offsets=["channel", "order"])
    # an era column the model needs, labelled by the engine's callback
    assert m.config.era == "era"
    m.save(tmp_path / "m.npz")
    hook = ErrorModelRunConfig(file=str(tmp_path / "m.npz"))
    msg = EM.apply_to_run(tmp_path, hook.file, era_of=lambda f, c: "e0")
    assert "exposures_errmodel.fits" in msg
    e = Table.read(tmp_path / "exposures_errmodel.fits")
    assert set(e.colnames) >= {"file", "channel", "rv", "rv_err", "nblocks", "chi2r"}
    assert (tmp_path / "blocks_errmodel.fits").exists()


def test_schur_solver_matches_dense_gls():
    rng = np.random.default_rng(8)
    nu, ng, n = 7, 4, 40
    ui = rng.integers(0, nu, n)
    gi = rng.integers(0, ng, n)
    ui[:nu], gi[:ng] = np.arange(nu), np.arange(ng)
    y, var = rng.normal(0, 3, n), rng.uniform(0.5, 4, n)
    lin = EM._Linear(ui.astype(str), gi.astype(str))
    sol = lin.solve(y, var, leverage=True, unit_var=True)
    # dense: [units | offsets], gauge = weighted mean offset zero
    D = np.zeros((n, nu + ng))
    D[np.arange(n), lin.ui] = 1.0
    D[np.arange(n), nu + lin.gi] = 1.0
    W = np.diag(1 / var)
    wg = np.bincount(lin.gi, 1 / var, ng)
    g = np.r_[np.zeros(nu), wg / wg.sum()]
    K = np.block([[D.T @ W @ D, g[:, None]], [g[None, :], np.zeros((1, 1))]])
    Kinv = np.linalg.inv(K)
    th = (Kinv @ np.r_[D.T @ W @ y, 0.0])[:-1]
    cov = Kinv[:-1, :-1]
    np.testing.assert_allclose(sol["mu"], th[:nu], atol=1e-9)
    np.testing.assert_allclose(sol["r"], y - D @ th, atol=1e-9)
    np.testing.assert_allclose(sol["unit_var"], np.diag(cov)[:nu], rtol=1e-8)
    np.testing.assert_allclose(sol["h"], np.einsum("ij,jk,ik->i", D, cov, D) / var, atol=1e-10)


@pytest.mark.slow
def test_coefficient_errors_are_calibrated_over_seeds():
    z = []
    for seed in range(10, 22):
        m = EM.fit(simulate(seed=seed), COVS, offsets=["channel", "order"])
        z.append([_z(m, k) for k in TRUE])
    z = np.array(z)
    assert np.all(np.abs(z.mean(axis=0)) < 0.7)
    assert np.all((z.std(axis=0) > 0.6) & (z.std(axis=0) < 1.4))


def test_engine_run_with_error_model(tmp_path):
    """The run configuration's ``error_model`` writes re-weighted exposure
    velocities after the fit (fast pipeline variant of the engine test)."""
    from astropy.table import Table
    from test_engine import _world

    from specfast.doppler.engine import run
    from specfast.doppler.runconfig import parse_run_config

    rng = np.random.default_rng(0)
    n = 400
    tr = dict(
        file=np.repeat(np.arange(n // 2), 2).astype(str),
        channel=np.tile(["A", "B"], n // 2),
        v=rng.normal(0, 2, n),
        v_err=np.full(n, 1.0),
    )
    m = EM.fit(tr, ["channel"], offsets=["channel"])
    m.save(tmp_path / "em.json")
    cfg, v_true, _ = _world(tmp_path)
    cfg["model"].update(lsf=dict(model="gaussian", illumination="none"), star=dict(mode="fixed"))
    cfg["model"]["wavelength"]["base"] = "pipeline"
    cfg["solver"]["sweeps"] = 1
    cfg["error_model"] = dict(file=str(tmp_path / "em.json"))
    out = run(parse_run_config(cfg))
    e = Table.read(out / "exposures_errmodel.fits")
    assert len(e) == 2 * len(v_true) and np.all(np.isfinite(e["rv"]))
    assert "error model em.json" in (out / "progress.log").read_text()
    prov = json.loads((out / "provenance.json").read_text())
    roles = {f["role"] for f in prov["provenance"]["inputs"]}
    assert "error_model" in roles


def test_unset_error_model_keeps_the_run_config_hash():
    import dataclasses
    import hashlib

    from specfast.doppler.engine import run_config_hash
    from specfast.doppler.runconfig import parse_run_config

    base = dict(
        schema_version=1,
        instrument="ins.yaml",
        output="out",
        star=dict(name="S", ra_deg=10.0, dec_deg=-20.0),
        calibrations=dict(template="t.npz"),
        inputs=dict(directory="data"),
    )
    cfg = parse_run_config(base)
    d = dataclasses.asdict(cfg)
    del d["error_model"]
    del d["model"]["exclude_nm"]  # likewise left out while empty
    del d["inputs"]["midpoint"]  # and the default (flux-weighted) midpoint
    text = json.dumps(d, sort_keys=True, separators=(",", ":"), default=str)
    assert run_config_hash(cfg) == hashlib.sha256(text.encode()).hexdigest()
    with_em = parse_run_config(dict(base, error_model={"file": "m.json"}))
    assert with_em.error_model.file == "m.json"
    assert run_config_hash(with_em) != run_config_hash(cfg)
    with_band = parse_run_config(dict(base, model={"exclude_nm": [[579.7, 595.8]]}))
    assert run_config_hash(with_band) != run_config_hash(cfg)
    geo = parse_run_config(dict(base, inputs=dict(directory="data", midpoint="geometric")))
    assert run_config_hash(geo) != run_config_hash(cfg)


def test_split_join_matches_int_and_float_nights():
    t = simulate(seed=3, nights=6, exp_per_night=2, orders=3)
    t["night"] = np.floor(t["mjd_mid_utc"] - 0.5).astype(int)
    files = np.unique(t["file"])
    nights = {f: t["night"][t["file"] == f][0] for f in files}
    split = {
        "file": files,
        "night": np.array([float(nights[f]) for f in files]),  # float, table has int
        "split": np.where(np.arange(files.size) % 2 == 0, "train", "test"),
    }
    m = EM.train_mask_from_split(t, split)
    want = np.isin(t["file"], files[::2])
    np.testing.assert_array_equal(m, want)
    # and string nights stored as "20261212.0"
    split["night"] = np.array([f"{nights[f]}.0" for f in files])
    np.testing.assert_array_equal(EM.train_mask_from_split(t, split), want)


def test_unseen_level_fallbacks():
    t = simulate(seed=5, nights=30, cells=("T1", "T2", "T3"), orders=6)
    train = t["cell"] != "T3"
    covs = [{"name": "cell", "unseen": "mean"}, *COVS[1:]]
    m = EM.fit(t, covs, mask=train, fit_on="within_exposure", offsets=["channel", "order"])
    t3 = ~train
    with pytest.warns(UserWarning, match="mean fallback"):
        var = m.predict(t)
    assert np.all(np.isfinite(var))
    # the mean of the fitted levels' offsets: half of cell[T2] for two levels
    with pytest.warns(UserWarning):
        X = m.design(t)
    np.testing.assert_allclose(X[t3, m.names.index("log_s2:cell[T2]") - 1], 0.5)
    # reference: no offset
    covs[0] = {"name": "cell", "unseen": "reference"}
    mr = EM.fit(t, covs, mask=train, fit_on="within_exposure", offsets=["channel", "order"])
    with pytest.warns(UserWarning, match="reference fallback"):
        Xr = mr.design(t)
    assert np.all(Xr[t3, mr.names.index("log_s2:cell[T2]") - 1] == 0.0)
    # default nan: strict raises, non-strict gives NaN; the setting round-trips
    m0 = EM.fit(t, COVS, mask=train, fit_on="within_exposure", offsets=["channel", "order"])
    with pytest.raises(ValueError, match="not in the fit"):
        m0.predict(t)
    assert np.all(np.isnan(m0.predict(t, strict=False)[t3]))
    m2 = EM.ErrorModel.from_dict(json.loads(json.dumps(m.to_dict(), default=EM._jsonable)))
    assert m2.config.covariates[0].unseen == "mean"
    with pytest.raises(ConfigError, match="unseen"):
        EM.parse_config({"covariates": [{"name": "cell", "unseen": "pool"}]})


def test_s2_floor_bounds_a_sparse_level():
    # cell T3 has almost no excess scatter: without a floor its log s^2
    # runs toward the boundary; with one its excess stays >= the floor
    true = {**TRUE, "cell[T3]": -12.0}
    t = simulate(seed=11, nights=25, orders=6, true=true)
    m = EM.fit(t, COVS, fit_on="within_exposure", offsets=["channel", "order"], s2_floor=0.25)
    ex = m.excess_variance(t)
    assert ex.min() >= 0.25
    assert m.stats["converged"]
    d = json.loads(json.dumps(m.to_dict(), default=EM._jsonable))
    assert EM.ErrorModel.from_dict(d).config.s2_floor == 0.25
    with pytest.raises(ConfigError, match="s2_floor"):
        EM.parse_config({"s2_floor": -1.0})


def _clip_sim(seed, n_out, amp, ne=40, nb=30, s=10.0):
    """40 exposures x 30 blocks at 10 m/s with per-block offsets; ``n_out``
    outliers of ``amp`` sigma in exposure e00 (its rows come first)."""
    rng = np.random.default_rng(seed)
    rv = rng.normal(0, 20, ne)
    off = rng.normal(0, 50, nb)
    f = np.repeat(np.arange(ne), nb)
    o = np.tile(np.arange(nb), ne)
    v = rv[f] + off[o] + rng.normal(0, s, f.size)
    bad = np.zeros(f.size, bool)
    bad[rng.choice(nb, n_out, replace=False)] = True
    v[bad] += amp * s
    t = dict(file=np.array([f"e{i:02d}" for i in f]), order=o, v=v, v_err=np.full(f.size, s))
    return t, rv, bad


@pytest.mark.parametrize("n_out,amp", [(1, 160.0), (3, 60.0), (1, 1000.0)])
def test_combine_clip_keeps_the_good_blocks_beside_an_outlier(n_out, amp):
    """One gross outlier drags its exposure's mean, pushing the good blocks
    beside it past the cut too; clipping must remove only the outlier (the
    old all-at-once clip kept ~10 of 29 good blocks at 160 sigma, and lost
    the whole exposure at 1000 sigma)."""
    cfg = EM.ErrorModelConfig(offsets=("order",))
    for seed in range(5):
        t, rv, bad = _clip_sim(seed, n_out, amp)
        e, b = EM.combine_exposures(t, variance=t["v_err"] ** 2, by=["file"], config=cfg)
        assert "e00" in set(e["file"])
        assert np.array_equal(b["used"], ~bad)
        d = e["rv"] - rv[[int(x[1:]) for x in e["file"]]]
        d -= np.median(d)
        i = list(e["file"]).index("e00")
        assert abs(d[i]) < 4 * e["rv_err"][i]
        assert e["nblocks"][i] == 30 - n_out


def test_fit_clip_is_not_dragged_by_a_gross_outlier():
    """Two 100-sigma blocks in one exposure: the fitted variance model must
    stay close to the clean fit (the all-at-once clip moved it by ~0.2 in
    log s^2 by also clipping the good blocks beside them)."""
    t = simulate(seed=3, nights=12, orders=8)
    clean = EM.fit(t, ["cell"], offsets=["channel", "order"], clip=5.0)
    v = t["v"].copy()
    rows = np.where(t["file"] == t["file"][0])[0][:2]
    v[rows] += 100.0 * t["v_err"][rows]
    m = EM.fit(dict(t, v=v), ["cell"], offsets=["channel", "order"], clip=5.0)
    np.testing.assert_allclose(m.theta, clean.theta, atol=0.1)


def test_load_config_rejects_duplicate_keys(tmp_path):
    """A repeated key must not silently replace the first (strict YAML,
    as for run configs)."""
    p = tmp_path / "em.yaml"
    p.write_text("error_model:\n  clip: 4.0\n  clip: 9.0\n")
    with pytest.raises(ConfigError, match="duplicate key 'clip'"):
        EM.load_config(p)
    p.write_text("error_model:\n  clip: 4.0\n")
    assert EM.load_config(p).clip == 4.0


@pytest.mark.parametrize(
    "shape", [dict(nights=10, orders=10), dict(nights=12, orders=8)], ids=["40x30", "48x24"]
)
@pytest.mark.parametrize(
    "n_out, amp",
    [(1, 50.0), (1, 160.0), (1, 300.0), (1, 1000.0), (3, 160.0), (3, 300.0), (3, 1000.0)],
)
def test_fit_survives_gross_outliers(shape, n_out, amp):
    """40 exposures of 30 blocks (and 48 of 24); ``n_out`` blocks of one exposure pushed
    ``amp`` sigma off. Gross outliers used to drive the first fit to a
    saturated corner (a cell's s^2 at e^60): the reference offset group
    then carried no weight, the normal matrix was singular to rounding and
    cho_factor raised, or the warm-started refits stayed in that corner and
    clipped good rows. The fit must now clip the outliers and agree with a
    fit that never saw them."""
    t = simulate(seed=3, exp_per_night=4, **shape)
    rows = np.where(t["file"] == t["file"][0])[0][:n_out]
    v = t["v"].copy()
    v[rows] += amp * t["v_err"][rows]
    kw = dict(offsets=["channel", "order"], clip=5.0)
    m = EM.fit(dict(t, v=v), ["cell"], **kw)
    mask = np.ones(len(v), bool)
    mask[rows] = False
    ref = EM.fit(t, ["cell"], mask=mask, **kw)
    assert m.stats["converged"]
    np.testing.assert_allclose(m.theta, ref.theta, atol=0.02)
    assert m.stats["n_clipped"] == ref.stats["n_clipped"] + n_out
