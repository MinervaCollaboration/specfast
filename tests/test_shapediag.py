"""Per-exposure line-shape diagnostic (specfast.doppler.shapediag): recovery
of injected LSF width and skew changes, velocity/shape leakage, flags of
unidentifiable terms, visit grouping and the per-visit regression."""

import numpy as np
import pytest
from synth import LSF_SIGMA_MPS, make_scene

from specfast.doppler import ExposureContext
from specfast.doppler.fastfit import fit_block_fast
from specfast.doppler.library import GaussHermiteLSF
from specfast.doppler.shapediag import (
    DIAG_TERMS,
    FLAG_DEGENERATE,
    FLAG_NOT_MODELLED,
    FLAG_OK,
    STAR_LSF_TWINS,
    group_visits,
    project_shape,
    regress,
    shape_table,
    table_vectors,
    visit_means,
)

MAP = np.array([LSF_SIGMA_MPS, 0.05, 0.02, 0.01, 0.005, -0.02])
CTX = ExposureContext(z_bary=1e-5, airmass=1.2)
SNR_BOOST = 10.0  # errors sqrt(flux) / 10: S/N ~ 1000 per pixel


def _block(seed, gas_cell=True, gh=True):
    """A synth order (own line lists per seed) with a Gauss-Hermite LSF
    varying along the order (or the scene's Gaussian LSF)."""
    sc = make_scene(seed=seed, gas_cell=gas_cell)
    m = sc.model
    p = sc.params()
    if gh:
        lsf = GaussHermiteLSF.for_grid(
            m.grid,
            LSF_SIGMA_MPS * 1.3,
            pixel_lo=0.0,
            pixel_hi=m.pixels.size - 1.0,
            illumination="none",
        )
        m = type(m)(
            wavelength=m.wavelength,
            continuum=m.continuum,
            lsf=lsf,
            factors=m.factors,
            grid=m.grid,
            pixels=m.pixels,
        )
        p["lsf"] = {"map": MAP.copy()}
    return m, p


def _free(p, wave=True):
    f = [("star", "v"), ("continuum", "coeffs")]
    if wave:
        f.insert(1, ("wavelength", "coeffs"))
    if "iodine" in p:
        f.append(("iodine", "k"))
    return f


def _inject(p, v, dw=0.0, dh3=0.0):
    q = {c: dict(d) for c, d in p.items()}
    q["star"] = {"v": np.array([v])}
    if "map" in q.get("lsf", {}):
        mp = q["lsf"]["map"].copy()
        mp[0] *= 1 + dw
        mp[3] += dh3
        q["lsf"] = {"map": mp}
    return q


def _observe(blocks, v, dw, dh3, rng=None, wave=True, refit=True, v_start=None):
    """Per-block records of one exposure: data with the injected velocity and
    LSF change, the engine's block fit (no shape terms) and the diagnostic
    projection at its solution."""
    recs = []
    for k, (m, p) in enumerate(blocks):
        data = m.evaluate(_inject(p, v, dw, dh3), CTX)
        sig = np.sqrt(np.abs(data)) / SNR_BOOST
        if rng is not None:
            data = data + rng.normal(0, 1, data.size) * sig
        free = _free(p, wave)
        start = _inject(p, v if v_start is None else v_start)
        prm = fit_block_fast(m, data, sig, CTX, start, free).params if refit else start
        pr = project_shape(m, prm, CTX, data, sig, free)
        recs.append(
            dict(
                file="e",
                channel="A",
                target="S",
                order=k,
                v_block=float(prm["star"]["v"][0]),
                proj=pr,
            )
        )
    return recs


@pytest.fixture(scope="module")
def blocks():
    return [_block(s) for s in (11, 12, 13, 14)]


def test_recovers_injected_lsf_width_and_skew(blocks):
    """Per-exposure LSF width and h3 changes are recovered within their
    errors (noisy) and to < 3% (noise-free) from the combined blocks."""
    rng = np.random.default_rng(1)
    inj = [(0.012, -0.008), (-0.010, 0.011), (0.004, 0.0), (0.0, -0.012), (-0.006, 0.006)]
    recs = []
    for e, (dw, dh3) in enumerate(inj):
        for r in _observe(blocks, 250.0, dw, dh3, rng=rng):
            r["file"] = f"e{e}"
            r["mjd_mid_utc"] = 60000.0 + 0.01 * e
            recs.append(r)
    t = shape_table(recs)
    assert len(t) == len(inj) and set(t["nblocks"]) == {4}
    pulls = []
    for row, (dw, dh3) in zip(t, inj, strict=True):
        assert row["lsf_width_flag"] == FLAG_OK and row["lsf_h3_flag"] == FLAG_OK
        pulls += [
            (row["lsf_width"] - dw) / row["lsf_width_err"],
            (row["lsf_h3"] - dh3) / row["lsf_h3_err"],
        ]
        # the injections are large against the errors
        assert row["lsf_width_err"] < 0.15 * 0.01 and row["lsf_h3_err"] < 0.3 * 0.01
        # the block estimates agree with a common shape change
        assert row["chi2"] < row["dof"] + 5 * np.sqrt(2 * row["dof"])
        # star-frame terms and the joint velocity are consistent with zero
        for term in ("star_broad", "star_depth"):
            assert abs(row[term] / row[f"{term}_err"]) < 4
    pulls = np.array(pulls)
    print("width/h3 pulls", np.round(pulls, 2))
    assert np.all(np.abs(pulls) < 4) and np.mean(pulls**2) < 3
    # covariance: symmetric, positive definite on the identified terms
    x, C = table_vectors(t, ("lsf_width", "lsf_h3"), with_dv=True)
    assert x.shape == (len(inj), 3)
    for c in C:
        assert np.allclose(c, c.T) and np.all(np.linalg.eigvalsh(c) > 0)
    # per-visit means of the moments (one visit: exposures 0.01 d apart)
    lab = group_visits(t["mjd_mid_utc"], t["target"], gap=0.1)
    assert set(lab) == {0}
    vm = visit_means(lab, x, cov=C)
    assert vm["n"][0] == len(inj) and np.all(
        vm["err"][0] < np.min(np.sqrt(C[:, [0, 1, 2], [0, 1, 2]]), axis=0)
    )
    # noise-free: linear-regime accuracy
    t0 = shape_table(_observe(blocks, 250.0, 0.012, -0.008))
    assert abs(t0["lsf_width"][0] - 0.012) < 0.03 * 0.012
    assert abs(t0["lsf_h3"][0] + 0.008) < 0.03 * 0.008


def test_velocity_and_shape_do_not_leak(blocks):
    """A pure velocity shift (no refit) is taken up by dv and leaves the
    moments at zero; a pure shape change leaves the joint velocity at the
    truth while the engine velocity (no shape terms) moves by leak . shape."""
    v, dv_inj = 250.0, 40.0
    t = shape_table(_observe(blocks, v + dv_inj, 0.0, 0.0, refit=False, v_start=v))[0]
    assert abs(t["dv"] - dv_inj) < 0.01 * dv_inj
    leak_v = {
        term: t[term] / t[f"{term}_err"] for term in DIAG_TERMS if t[f"{term}_flag"] == FLAG_OK
    }
    print("moment / sigma per 40 m/s velocity shift:", leak_v)
    assert all(abs(z) < 0.05 for z in leak_v.values())
    # shape only: the engine block fits move, the joint velocity does not
    dw, dh3 = 0.01, 0.01
    recs = _observe(blocks, v, dw, dh3)
    t = shape_table(recs)[0]
    vb = np.array([r["v_block"] for r in recs])
    dvb = np.array([r["proj"]["vseg"][0] - r["v_block"] for r in recs])
    sb = np.array([np.sqrt(r["proj"]["vseg_cov"][0, 0]) for r in recs])
    wb = np.array([1.0 / r["proj"]["vseg_cov"][0, 0] for r in recs])
    v_engine = np.sum(wb * vb) / np.sum(wb)
    pred = t["leak_lsf_width"] * dw + t["leak_lsf_h3"] * dh3
    print(
        f"shape -> velocity: engine {v_engine - v:+.2f} m/s, predicted {pred:+.2f}, "
        f"engine + dv {v_engine + t['dv'] - v:+.3f} +- {t['dv_err']:.2f}; "
        f"per block joint - truth {np.round(vb + dvb - v, 4)} (sigma {np.round(sb, 2)})"
    )
    # per block the joint velocity is the truth to second order in the
    # shape change (the projection is linear about the engine's solution);
    # per exposure, engine + dv
    assert np.all(np.abs(vb + dvb - v) < 0.03 * np.abs(vb - v))
    assert np.all(np.abs(vb + dvb - v) < 0.15 * sb)
    assert abs(v_engine + t["dv"] - v) < 0.03 * abs(v_engine - v)
    assert abs(v_engine - v) > 1.0  # the injection does move the engine velocity
    assert abs((v_engine - v) - pred) < 0.1 * abs(v_engine - v)


def test_unidentifiable_terms_are_nan_and_flagged():
    """Terms the LSF model lacks are flag 1; terms degenerate with the
    velocity or the wavelength solution are NaN with flag 2 and never cost
    the block its velocity; an LSF centroid shift is identifiable only with
    the gas cell and a fixed wavelength solution."""
    # Gaussian LSF: no h3 / h4 freedom
    m, p = _block(21, gh=False)
    data = m.evaluate(p, CTX)
    sig = np.sqrt(data) / SNR_BOOST
    t = shape_table(
        [dict(file="g", channel="A", proj=project_shape(m, p, CTX, data, sig, _free(p)))]
    )[0]
    for term in ("lsf_h3", "lsf_h4"):
        assert t[f"{term}_flag"] == FLAG_NOT_MODELLED and np.isnan(t[term])
    assert t["lsf_width_flag"] == FLAG_OK
    # centroid shift vs (free wavelength | fixed wavelength) x (cell | none)
    res = {}
    for cell in (True, False):
        m, p = _block(22, gas_cell=cell)
        data = m.evaluate(p, CTX)
        sig = np.sqrt(data) / SNR_BOOST
        for wave in (True, False):
            pr = project_shape(m, p, CTX, data, sig, _free(p, wave))
            row = shape_table([dict(file="x", channel="A", proj=pr)])[0]
            res[(cell, wave)] = row
            assert np.isfinite(row["dv"]) and row["dv_err"] > 0
            cov = np.asarray(row["cov"]).reshape(len(DIAG_TERMS) + 1, -1)
            i = 1 + DIAG_TERMS.index("lsf_shift")
            if row["lsf_shift_flag"] != FLAG_OK:
                assert np.isnan(row["lsf_shift"]) and np.isnan(row["lsf_shift_err"])
                assert np.isnan(cov[i]).all() and np.isnan(cov[:, i]).all()
    print({k: (int(r["lsf_shift_flag"]), float(r["lsf_shift_err"])) for k, r in res.items()})
    # without a gas cell the star-frame broadening and skew are the LSF
    # width and h3 again: not fitted, NaN, flag 2; with it, both measured
    for wave in (True, False):
        for term in STAR_LSF_TWINS:
            assert res[(False, wave)][f"{term}_flag"] == FLAG_DEGENERATE
            assert np.isnan(res[(False, wave)][term])
            assert res[(True, wave)][f"{term}_flag"] == FLAG_OK
        assert res[(False, wave)]["lsf_width_flag"] == FLAG_OK
        assert res[(False, wave)]["star_depth_flag"] == FLAG_OK
    assert res[(True, True)]["lsf_shift_flag"] == FLAG_DEGENERATE  # wavelength absorbs it
    assert res[(False, True)]["lsf_shift_flag"] == FLAG_DEGENERATE
    assert res[(False, False)]["lsf_shift_flag"] == FLAG_DEGENERATE  # = the velocity
    assert res[(True, False)]["lsf_shift_flag"] == FLAG_OK  # the cell anchors it
    # a block without a projection, an exposure without blocks
    t = shape_table([dict(file="n", channel="A", proj=None)])[0]
    assert (
        t["nblocks"] == 0
        and np.isnan(t["dv"])
        and set(int(t[f"{x}_flag"]) for x in DIAG_TERMS) == {3}
    )


def test_group_visits_and_means():
    t = np.array([0.0, 0.01, 0.02, 0.5, 0.51, 1.0, 1.01, 1.02, 1.03])
    tg = ["a", "a", "a", "a", "a", "b", "b", "a", "a"]
    lab = group_visits(t, tg, gap=0.1)
    assert list(lab) == [0, 0, 0, 1, 1, 2, 2, 3, 3]
    # permutation invariant
    perm = np.random.default_rng(0).permutation(t.size)
    lab2 = group_visits(t[perm], np.array(tg)[perm], gap=0.1)
    assert np.array_equal(lab2, lab[perm])
    # GLS means: scalar with errors, vector with covariance and NaNs
    x = np.array([1.0, 3.0, 2.0, 2.0, np.nan])
    vm = visit_means([0, 0, 1, 1, 1], x, err=[1.0, 1.0, 0.5, 0.5, 1.0])
    assert np.allclose(vm["mean"], [2.0, 2.0]) and np.allclose(
        vm["err"], [1 / np.sqrt(2), 0.5 / np.sqrt(2)]
    )
    assert np.isclose(vm["chi2"][0], 2.0) and vm["dof"][0] == 1
    C = np.array([[1.0, 0.5], [0.5, 1.0]])
    xs = np.array([[1.0, 2.0], [1.0, 2.0], [3.0, np.nan]])
    vm = visit_means([0, 0, 1], xs, cov=np.array([C, C, C]))
    assert np.allclose(vm["mean"][0], [1.0, 2.0])
    assert np.allclose(vm["cov"][0], C / 2)
    assert np.isclose(vm["mean"][1, 0], 3.0) and np.isnan(vm["mean"][1, 1])


def _visits(rng, n, slope, tau=3.0, sx=0.4, sy=2.0):
    x_true = rng.normal(0, 1.0, n)
    ex = np.full(n, sx) * rng.uniform(0.7, 1.3, n)
    ey = np.full(n, sy) * rng.uniform(0.7, 1.3, n)
    x = x_true + rng.normal(0, 1, n) * ex
    y = 1.5 + slope * x_true + rng.normal(0, tau, n) + rng.normal(0, 1, n) * ey
    return y, ey, x, ex


def test_regression_recovers_slope_with_errors_in_moments():
    rng = np.random.default_rng(3)
    y, ey, x, ex = _visits(rng, 400, slope=5.0)
    fit = regress(y, ey, x, X_cov=ex**2, names=["lsf_width"])
    i = fit["names"].index("lsf_width")
    print("slope", fit["coef"][i], "+-", fit["err"][i], "tau", fit["tau"])
    assert abs(fit["coef"][i] - 5.0) < 3 * fit["err"][i]
    assert abs(fit["tau"] - 3.0) < 0.6
    assert abs(fit["chi2"] - fit["dof"]) < 1e-6 * fit["dof"]
    # ignoring the moments' errors attenuates the slope (by ~1 / (1 + 0.16))
    naive = regress(y, ey, x)
    assert naive["coef"][1] < fit["coef"][1] - 2 * fit["err"][1]
    # two moments, NaN rows dropped
    x2 = np.column_stack([x, rng.normal(0, 1, x.size)])
    x2[0, 1] = np.nan
    f2 = regress(y, ey, x2, X_cov=np.column_stack([ex**2, np.full(x.size, 0.01)]))
    assert f2["n"] == x.size - 1 and abs(f2["coef"][2]) < 3 * f2["err"][2]
    # fixed tau (a pre-registered value)
    f3 = regress(y, ey, x, X_cov=ex**2, tau=3.0)
    assert f3["tau"] == 3.0 and abs(f3["coef"][1] - 5.0) < 3 * f3["err"][1]


def test_regression_null_has_zero_slope_and_calibrated_errors():
    rng = np.random.default_rng(4)
    z = []
    for _ in range(200):
        y, ey, x, ex = _visits(rng, 60, slope=0.0)
        f = regress(y, ey, x, X_cov=ex**2)
        z.append(f["z"][1])
    z = np.array(z)
    print("null z: mean", z.mean(), "sd", z.std(), "frac |z|>2", np.mean(np.abs(z) > 2))
    assert abs(z.mean()) < 0.25
    assert 0.8 < z.std() < 1.25
    assert np.mean(np.abs(z) > 2) < 0.1
