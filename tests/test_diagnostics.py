import numpy as np
import pytest

from specfast.diagnostics import block_response, pattern_velocity, split_half


def test_split_half_recovers_common_part():
    rng = np.random.default_rng(0)
    n = 20000
    common = rng.normal(0, 20, n)
    a = common + rng.normal(0, 10, n)
    b = common + rng.normal(0, 5, n)
    s = split_half(a, b)
    assert s["sigma_common"] == pytest.approx(20, rel=0.03)
    assert s["rms_halfdiff"] == pytest.approx(np.sqrt(10**2 + 5**2) / 2, rel=0.03)
    assert s["corr"] == pytest.approx(400 / np.sqrt(500 * 425), rel=0.03)


def test_split_half_independent_halves_have_no_common_part():
    rng = np.random.default_rng(1)
    s = split_half(rng.normal(0, 10, 20000), rng.normal(0, 10, 20000))
    assert abs(s["sigma_common"]) < 1.5
    with pytest.raises(ValueError):
        split_half([1.0, np.nan], [1.0, 2.0])


def test_block_response_slopes():
    rng = np.random.default_rng(2)
    nexp, beta = 400, {0: 1.0, 1: 2.0, 2: 0.5}
    r = rng.normal(0, 20, nexp)
    blk = np.repeat(list(beta), nexp)
    rr = np.tile(r, len(beta))
    y = np.array([beta[k] for k in blk]) * rr + rng.normal(0, 5, blk.size)
    out = block_response(blk, y, rr, np.full(blk.size, 5.0))
    for k, v in beta.items():
        assert out[k] == pytest.approx(v, abs=0.03)


def test_pattern_velocity_separates_shape_from_shift():
    rng = np.random.default_rng(3)
    beta = rng.uniform(0.3, 2.5, 136)
    sig = np.full(136, 10.0)
    y = 7.0 + 30.0 * (beta - 1) + rng.normal(0, 10, 136)
    y[5] += 500.0  # outlier, clipped
    v, a = pattern_velocity(y, sig, beta)
    assert v == pytest.approx(7.0, abs=3.0)
    assert a == pytest.approx(30.0, abs=4.0)
    with pytest.raises(ValueError):
        pattern_velocity(y, sig, np.ones(136))
