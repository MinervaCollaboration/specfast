"""Joint offset / error-model combination (specfast.combine)."""

import numpy as np
import pytest

from specfast.combine import (
    SegmentVelocities,
    combine,
    era_steps,
    era_zero_points,
    format_era_steps,
)


def test_combine_recovers_rvs_offsets_and_error_model():
    rng = np.random.default_rng(1)
    ne, ng = 40, 12
    rv = rng.normal(0, 5, ne)
    rv -= rv.mean()
    off = rng.normal(0, 50, (ng, 2))
    rows = []
    for e in range(ne):
        era = int(e >= ne // 2)
        for g in range(ng):
            sig = rng.uniform(5, 15)
            v = rv[e] + off[g, era] + rng.normal(0, np.hypot(0.8 * sig, 3.0))
            rows.append((e, f"g{g}", era, v, sig))
    e, g, era, v, s = (np.array(x) for x in zip(*rows, strict=True))
    v[7] += 500.0  # an outlier
    res = combine(SegmentVelocities(e, g, era, v, s))
    assert not res.keep[7]
    # a constant per era is degenerate with that era's offsets: compare
    # within eras
    d = res.rv - rv
    half = ne // 2
    d = np.r_[d[:half] - d[:half].mean(), d[half:] - d[half:].mean()]
    assert np.std(d) < 4.0  # ~9 m/s per value over 12 groups
    assert 0.6 < res.beta < 1.0 and 1.5 < res.jitter < 4.5
    assert res.covariance.shape == (ne, ne)


def _era_step_data(rng, step=20.0, ne=30, ng=8, sig=4.0):
    """Two eras split the exposures; era 1 carries a +step in the RVs. The
    true offsets have zero mean per era (equal weights), so the era gauge
    recovers the RVs including the step."""
    rv = rng.normal(0, 5, ne) + step * (np.arange(ne) >= ne // 2)
    off = rng.normal(0, 50, (ng, 2))
    off -= off.mean(axis=0)
    rows = []
    for e in range(ne):
        era = int(e >= ne // 2)
        for g in range(ng):
            rows.append((e, f"g{g}", era, rv[e] + off[g, era] + rng.normal(0, sig), sig))
    e, g, era, v, s = (np.array(x) for x in zip(*rows, strict=True))
    return SegmentVelocities(e, g, era, v, s), rv


def test_era_gauge_recovers_a_known_era_step():
    rng = np.random.default_rng(5)
    seg, rv = _era_step_data(rng)
    res = combine(seg, fit_error_model=False, gauge="era")
    half = rv.size // 2
    step = res.rv[half:].mean() - res.rv[:half].mean()
    assert abs(step - (rv[half:].mean() - rv[:half].mean())) < 1.0
    assert np.std(res.rv - rv) < 2.0  # sigma 4 over 8 groups: ~1.4 per RV
    assert abs(np.mean(res.rv - rv)) < 1.0
    # the fit is gauge invariant: same residuals and keep mask as gauge rv
    ref = combine(seg, fit_error_model=False, gauge="rv")
    assert np.array_equal(ref.keep, res.keep)
    assert np.allclose(ref.residual, res.residual, atol=1e-8)
    # the pseudo-inverse split of the step is not the era gauge's
    assert not np.allclose(ref.rv, res.rv, atol=1.0)


def test_era_gauge_with_a_shared_exposure_has_one_constraint():
    """An exposure measured in both eras (a per-channel break) links them:
    one degeneracy, one gauge row; the fit equals gauge rv's."""
    rng = np.random.default_rng(6)
    seg, _ = _era_step_data(rng, ne=12, ng=4)
    era = seg.era.copy()
    era[seg.exposure == 0] = np.where(np.arange((seg.exposure == 0).sum()) % 2, 1, 0)
    seg = SegmentVelocities(seg.exposure, seg.group, era, seg.velocity, seg.sigma)
    a = combine(seg, fit_error_model=False)
    b = combine(seg, fit_error_model=False, gauge="rv")
    assert np.unique(a.component).size == 1 and np.all(np.isfinite(a.covariance))
    assert np.allclose(a.residual, b.residual, atol=1e-8)
    assert np.allclose(a.rv - a.rv.mean(), b.rv - b.rv.mean(), atol=1e-6)


def test_step_between_unlinked_eras_is_reported_unmeasured():
    """Eras that share no offsets: their relative level is not measured.
    The default gauge keeps each era's level in its RVs and the result says
    so (two components, NaN covariance between them, a warning); gauge rv
    used to return a 100 m/s step as ~49 +- 0.07 m/s with no sign of it."""
    rng = np.random.default_rng(8)
    seg, rv = _era_step_data(rng, step=100.0)
    with pytest.warns(UserWarning, match="not\\s+measured"):
        res = combine(seg, fit_error_model=False)
    half = rv.size // 2
    assert np.unique(res.component).size == 2
    assert np.all(res.component[:half] != res.component[half:][0])
    assert np.isnan(res.covariance[0, -1]) and np.isfinite(res.covariance[0, 1])
    with pytest.warns(UserWarning):
        ref = combine(seg, fit_error_model=False, gauge="rv")
    assert np.isnan(ref.covariance[0, -1])


def test_rv_is_solved_on_the_returned_keep_mask():
    """The last clipping pass must not change ``keep`` after the solve:
    the RVs returned must be the solution on exactly the kept rows."""
    rng = np.random.default_rng(9)
    seg, _ = _era_step_data(rng, ne=20, ng=10)
    v = seg.velocity.copy()
    m0 = seg.exposure == 3
    v[np.where(m0)[0][:3]] += [400.0, 60.0, 35.0]
    seg = SegmentVelocities(seg.exposure, seg.group, seg.era, v, seg.sigma)
    with pytest.warns(UserWarning):
        res = combine(seg, fit_error_model=False, max_clip_iter=1)
    k = res.keep
    sub = SegmentVelocities(seg.exposure[k], seg.group[k], seg.era[k], v[k], seg.sigma[k])
    with pytest.warns(UserWarning):
        ref = combine(sub, fit_error_model=False, clip=np.inf)
    np.testing.assert_allclose(res.rv, ref.rv, atol=1e-8)


def test_combine_rejects_an_unknown_gauge():
    rng = np.random.default_rng(7)
    seg, _ = _era_step_data(rng, ne=6, ng=3)
    try:
        combine(seg, gauge="star")
    except ValueError as e:
        assert "gauge" in str(e)
    else:
        raise AssertionError("no error")


def test_era_zero_points():
    mjd = np.arange(10.0)
    rv = np.r_[np.zeros(5), np.full(5, 7.0)]
    out, zp = era_zero_points(mjd, rv, np.ones(10), [4.5])
    assert np.allclose(out, 0) and np.allclose(zp, [0, 7])


def _two_stars(rng, step_b):
    """A well-observed star (A, 140 exposures on 70 nights) and a sparse one
    (B, 8 exposures on 8 nights) on one channel over two eras; era 1 has a
    common +20 m/s zero point and B an extra star-dependent step."""
    star, era, rv, night = [], [], [], []
    for s, n_night, per in (("A", 70, 2), ("B", 8, 1)):
        for k in range(n_night):
            e = int(k >= n_night // 2)
            nightly = rng.normal(0, 1.5)  # common within a night
            for _ in range(per):
                star.append(s)
                era.append(f"e{e}")
                night.append(f"{s}{k}")
                rv.append(20.0 * e + (step_b * e if s == "B" else 0.0) + nightly + rng.normal(0, 1))
    # errors inflated (x4) as in a chain whose error scale absorbs jitter
    return np.array(star), np.array(era), np.array(rv), np.full(len(rv), 8.0), np.array(night)


def test_era_steps_flags_a_star_dependent_step():
    rng = np.random.default_rng(3)
    star, era, rv, sig, night = _two_stars(rng, step_b=9.0)
    srows, prows = era_steps(star, era, rv, sig, night=night)
    st = {(r["star"], r["era"]): r for r in srows}
    assert st[("A", "e0")]["ref_era"] == "e0" and st[("A", "e0")]["step"] == 0.0
    assert abs(st[("A", "e1")]["step"] - 20.0) < 1.0
    assert abs(st[("B", "e1")]["step"] - 29.0) < 3.0
    (p,) = prows
    assert (p["star_a"], p["star_b"], p["era"]) == ("A", "B", "e1")
    assert abs(p["diff"] + 9.0) < 3.0
    # errors from the scatter (~1.1 m/s), not the inflated formal ones (~4)
    assert p["err"] < 2.0 and st[("B", "e1")]["err_formal"] > 3.5
    assert p["flag"] and abs(p["z"]) > 3
    txt = format_era_steps(srows, prows)
    assert txt.splitlines()[0].split("\t")[:3] == ["kind", "group", "era"]
    assert sum(ln.startswith("pair") for ln in txt.splitlines()) == 1
    # a common era zero point only: no flag
    star, era, rv, sig, night = _two_stars(np.random.default_rng(4), step_b=0.0)
    _, prows = era_steps(star, era, rv, sig, night=night)
    assert not prows[0]["flag"] and abs(prows[0]["diff"]) < 3.0


def test_era_steps_counts_gated_measurements():
    star, era, rv, sig, night = _two_stars(np.random.default_rng(3), step_b=9.0)
    ref_s, ref_p = era_steps(star, era, rv, sig, night=night)
    # gate a bogus outlier in star A, era e1: excluded from the mean, counted
    star2 = np.append(star, "A")
    era2, night2 = np.append(era, "e1"), np.append(night, "Ax")
    rv2, sig2 = np.append(rv, 1e4), np.append(sig, 8.0)
    gt = np.zeros(rv2.size, bool)
    gt[-1] = True
    srows, prows = era_steps(star2, era2, rv2, sig2, night=night2, gated=gt)
    st = {(r["star"], r["era"]): r for r in srows}
    assert st[("A", "e1")]["n_gated"] == 1 and st[("B", "e1")]["n_gated"] == 0
    assert st[("A", "e1")]["n_used"] == int(np.sum((star == "A") & (era == "e1")))
    assert np.isclose(prows[0]["diff"], ref_p[0]["diff"])
    # every measurement of B in e1 gated: B keeps an empty row, no pair
    gt = (star == "B") & (era == "e1")
    srows, prows = era_steps(star, era, rv, sig, night=night, gated=gt)
    st = {(r["star"], r["era"]): r for r in srows}
    assert st[("B", "e1")]["n"] == 0 and st[("B", "e1")]["n_gated"] == int(gt.sum())
    assert np.isnan(st[("B", "e1")]["step"]) and not prows
    txt = format_era_steps(srows, prows)
    hdr = txt.splitlines()[0].split("\t")
    assert "n_gated" in hdr and len(ref_s) == len(srows)
