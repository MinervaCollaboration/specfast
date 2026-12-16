"""The mask CCF (specfast.doppler.maskccf) on synthetic spectra, and its
barycentric correction against the engine's."""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest

from specfast.conventions import C_KMS, C_MPS
from specfast.doppler.engine import provisional_z_bary
from specfast.doppler.maskccf import (
    DEFAULT_MASK,
    CCFResult,
    LineMask,
    OrderCCF,
    barycentric_z,
    ccf_order,
    combine_series,
    excluded_bands_nm,
    load_mask,
    measure,
    topocentric_guess_kms,
)
from specfast.doppler.runconfig import StarConfig
from specfast.instrument import ConfigError, load_instrument


@pytest.fixture(scope="module")
def mask():
    return load_mask()


def _spectrum(mask, v_kms, *, nord=2, npix=3000, lo=5000.0, seed=None, noise=False):
    """Orders of Gaussian lines (sigma 3 km/s) at the mask wavelengths
    shifted by ``v_kms``, on a blaze, with Poisson-like variance."""
    rng = np.random.default_rng(seed)
    w_all, f_all, v_all = [], [], []
    for o in range(nord):
        lnw = np.log(lo * (1 + 0.016 * o)) + np.arange(npix) * 5e-6  # 1.5 km/s pixels
        # integrated over each pixel (10 sub-samples), as a detector does
        sub = (lnw[:, None] + (np.arange(10) - 4.5)[None, :] * 5e-7).ravel()
        sel = (mask.wave_A > np.exp(lnw[0]) * 0.999) & (mask.wave_A < np.exp(lnw[-1]) * 1.001)
        x = (sub[:, None] - np.log(mask.wave_A[sel])[None, :] - np.log1p(v_kms / C_KMS)) * C_KMS
        prof = 1 - np.clip((mask.weight[sel] * np.exp(-0.5 * (x / 3.0) ** 2)).sum(1), None, 0.95)
        prof = prof.reshape(npix, 10).mean(1)
        blaze = 1e4 * (1 - ((np.arange(npix) - npix / 2) / npix) ** 2)
        f = prof * blaze
        var = f.copy()
        if noise:
            f = f + rng.normal(0, np.sqrt(var))
        w_all.append(np.exp(lnw))
        f_all.append(f)
        v_all.append(var)
    return np.array(w_all), np.array(f_all), np.array(v_all)


def test_mask_is_clean_sorted_and_merged(mask):
    d = np.genfromtxt(DEFAULT_MASK, delimiter=",", names=True)
    clean = d["clean"] == 1
    assert mask.wave_A.size < clean.sum()  # overlap duplicates merged
    assert np.all(np.diff(np.log(mask.wave_A)) * C_KMS > 0.5)
    assert np.all((mask.weight > 0) & (mask.weight <= 1))
    deep = load_mask(min_depth=0.5)
    assert 0 < deep.wave_A.size < mask.wave_A.size


def test_ccf_equals_a_brute_force_overlap_sum():
    rng = np.random.default_rng(1)
    wave = 5000 * np.exp(np.cumsum(rng.uniform(4e-6, 6e-6, 400)))
    flux = rng.uniform(0.5, 1.5, wave.size)
    var = rng.uniform(0.01, 0.02, wave.size)
    m = LineMask(np.array([wave[100], wave[250]]), np.array([0.3, 0.8]))
    vg = np.array([-3.0, 0.0, 2.2])
    hole = 2.0
    oc = ccf_order(wave, flux, var, m, vg, hole_kms=hole)
    # brute force: 2000 sub-pixels per pixel
    lnw = np.log(wave)
    mid = 0.5 * (lnw[1:] + lnw[:-1])
    edges = np.concatenate([[2 * lnw[0] - mid[0]], mid, [2 * lnw[-1] - mid[-1]]])
    k = 2000
    sub = edges[:-1, None] + (np.arange(k) + 0.5)[None, :] / k * np.diff(edges)[:, None]
    for i, v in enumerate(vg):
        tot = 0.0
        for lam, wt in zip(m.wave_A, m.weight, strict=True):
            c = np.log(lam) + np.log1p(v / C_KMS)
            inside = np.abs(sub - c) < 0.5 * hole / C_KMS
            tot += wt * np.sum(flux * inside.mean(1))
        assert oc.ccf[i] == pytest.approx(tot, rel=2e-3)


def test_recovers_velocity_and_a_1_mps_shift(mask):
    # one line set for the whole "time series" (fixed line_range_kms): the
    # zero point (a few m/s here, from blends) then stays put across +-30 km/s
    zp = []
    for v in (-30.0, -17.4, 0.0, 12.3456, 30.0):
        r = measure(*_spectrum(mask, v), v_center_kms=v + 1.0, mask=mask, line_range_kms=(-55, 55))
        assert r.n_orders == 2
        zp.append(r.v_mps - v * 1e3)
    assert abs(zp[0]) < 5.0
    assert np.ptp(zp) < 0.6, zp
    a = measure(*_spectrum(mask, 5.0), v_center_kms=5.0, mask=mask)
    b = measure(*_spectrum(mask, 5.001), v_center_kms=5.0, mask=mask)
    assert b.v_mps - a.v_mps == pytest.approx(1.0, abs=0.02)
    assert r.barycentric_mps(0.0) == pytest.approx(r.v_mps)


def test_formal_error_matches_photon_noise_scatter(mask):
    vs, ss = [], []
    for s in range(60):
        r = measure(*_spectrum(mask, 5.0, seed=s, noise=True), v_center_kms=5.0, mask=mask)
        vs.append(r.v_mps)
        ss.append(r.sigma_mps)
    ratio = np.std(vs, ddof=1) / np.median(ss)
    assert 0.75 < ratio < 1.25, ratio


def test_bad_pixels_drop_their_lines(mask):
    w, f, v = _spectrum(mask, 0.0, nord=1)
    full = ccf_order(w[0], f[0], v[0], mask, np.arange(-5, 5.1, 0.25))
    good = np.ones(f.shape[1], dtype=bool)
    good[1000:1100] = False
    cut = ccf_order(w[0], f[0], v[0], mask, np.arange(-5, 5.1, 0.25), good=good)
    assert 0 < cut.n_lines < full.n_lines
    # reversed wavelength order gives the same CCF
    rev = ccf_order(w[0][::-1], f[0][::-1], v[0][::-1], mask, np.arange(-5, 5.1, 0.25))
    np.testing.assert_allclose(rev.ccf, full.ccf)


def test_outlier_order_is_clipped(mask):
    w, f, v = _spectrum(mask, 0.0, nord=4)
    w[2] = w[2] * (1 + 3.0 / C_KMS)  # a 3 km/s wavelength error in one order
    r = measure(w, f, v, v_center_kms=0.0, mask=mask, orders=[90, 91, 92, 93], clip=5.0)
    assert r.n_orders == 3
    assert r.orders[2].order == 92 and r.orders[2].flag.startswith("clipped")
    assert abs(r.v_mps) < 3.0


def test_iodine_band_is_excluded_on_gas_cell_instruments(mask):
    kiwi = load_instrument("kiwispec")
    bands = excluded_bands_nm(kiwi)
    assert bands == ((499.5, 650.0),)
    assert excluded_bands_nm(load_instrument("hires")) == bands
    assert excluded_bands_nm(load_instrument("neid")) == ()
    assert excluded_bands_nm(load_instrument("nres")) == ()
    left = mask.without(bands)
    assert not np.any((left.wave_A >= 4995) & (left.wave_A <= 6500))
    assert left.wave_A.size < mask.wave_A.size
    with pytest.raises(ValueError, match="gas_cell_band_nm"):
        excluded_bands_nm(dataclasses.replace(kiwi, gas_cell_band_nm=None))
    with pytest.raises(ConfigError, match="gas_cell_band_nm"):
        dataclasses.replace(kiwi, gas_cell_band_nm=(650.0, 499.5))


def test_barycentric_correction_agrees_with_the_engine():
    site = load_instrument("neid").site
    t = np.linspace(59000, 59730, 200)
    still = StarConfig("still", 210.0, 45.0)
    d = (barycentric_z(t, still, site) - provisional_z_bary(t, still, site)) * C_MPS
    assert np.max(np.abs(d)) < 0.002  # m/s
    # tau Ceti: fast proper motion, 3.65 pc. The engine drops the parallax
    # of the line of sight (a few cm/s); this module keeps it.
    tau = StarConfig("tau", 26.0170, -15.9375, -1729.7, 855.3, 273.8, -16.7, 2016.0)
    d = (barycentric_z(t, tau, site) - provisional_z_bary(t, tau, site)) * C_MPS
    assert np.max(np.abs(d)) < 0.05
    # annual amplitude ~ 2 x 29.8 km/s x cos(ecliptic latitude), and
    # positive (blueshift removed) when Earth moves toward the star
    import astropy.units as u
    from astropy.coordinates import GeocentricTrueEcliptic, SkyCoord

    lat = SkyCoord(210.0 * u.deg, 45.0 * u.deg).transform_to(GeocentricTrueEcliptic()).lat
    amp = 2 * 29.8 * np.cos(lat.radian)
    zb = barycentric_z(np.linspace(59000, 59365, 400), still, site) * C_KMS
    assert np.ptp(zb) == pytest.approx(amp, rel=0.05)


def test_topocentric_guess_inverts_the_correction():
    zb = np.array([1e-4, -5e-5])
    v = topocentric_guess_kms(20.0, zb)
    back = C_KMS * ((1 + v / C_KMS) * (1 + zb) - 1)
    np.testing.assert_allclose(back, 20.0, atol=1e-9)


def _series(rng, signal, zps, sig, missing=()):
    """CCFResults of frames whose orders see ``signal`` plus fixed order
    zero points; (frame, order) pairs in ``missing`` failed their fit."""
    out = []
    for i, x in enumerate(signal):
        orders = []
        for j, (zp, sg) in enumerate(zip(zps, sig, strict=True)):
            oc = OrderCCF(j, np.zeros(1), np.zeros(1), np.zeros(1), 50, 1.0)
            if (i, j) in missing:
                oc.flag = "no dip"
            else:
                oc.v_mps, oc.sigma_mps = x + zp + rng.normal(0, sg), sg
            orders.append(oc)
        out.append(CCFResult(np.nan, np.nan, np.nan, 0, orders))
    return out


def test_series_combination_is_stable_when_offset_orders_come_and_go():
    """NEID tau Ceti: two orders ~150 m/s below the rest, missing from some
    frames. Per-frame means jump by m/s; the series combination with order
    zero points does not, and clips only on residuals."""
    rng = np.random.default_rng(5)
    nf = 40
    signal = 3.0 * np.sin(np.arange(nf) / 4.0)
    zps = np.concatenate([rng.normal(0, 60, 16), [-150.0, -160.0]])
    sig = np.full(18, 2.0)
    missing = {(i, 16) for i in range(0, nf, 3)} | {(i, 17) for i in range(1, nf, 2)}
    res = _series(rng, signal, zps, sig, missing)
    # per-frame weighted means: the order set changes, the zero point jumps
    naive = []
    for r in res:
        v = np.array([o.v_mps for o in r.orders if not o.flag])
        naive.append(v.mean())
    naive = np.array(naive) - np.mean(naive)
    assert np.std(naive - (signal - signal.mean())) > 3.0
    sr = combine_series(res)
    d = sr.v_mps - signal
    assert np.std(d) < 1.0  # ~ 2 / sqrt(17) per frame
    assert np.allclose(sr.sigma_mps, 2.0 / np.sqrt(sr.n_orders))
    assert not sr.clipped.any()
    # zero points recovered up to the gauge
    zp_true = zps - np.mean(zps)
    np.testing.assert_allclose(sr.zero_points_mps - sr.zero_points_mps.mean(), zp_true, atol=2.0)
    # a gross outlier entry is clipped, the rest untouched
    res[7].orders[3].v_mps += 80.0
    sr2 = combine_series(res)
    assert sr2.clipped[7, 3] and sr2.clipped.sum() == 1
    assert abs(sr2.v_mps[7] - sr.v_mps[7]) < 1.0  # same gauge: mean zero point 0


def test_series_drops_rare_orders_and_measure_does_not_clip_by_default(mask):
    rng = np.random.default_rng(6)
    res = _series(rng, np.zeros(10), [0.0, 50.0, 90.0], [2.0, 2.0, 2.0],
                  missing={(i, 2) for i in range(7)})  # fmt: skip
    sr = combine_series(res, min_fraction=0.5)
    assert list(sr.orders) == [0, 1]
    w, f, v = _spectrum(mask, 0.0, nord=4)
    w[2] = w[2] * (1 + 3.0 / C_KMS)
    r = measure(w, f, v, v_center_kms=0.0, mask=mask)
    assert r.n_orders == 4 and not any(o.flag for o in r.orders)


def test_barycentric_z_accepts_mappings():
    site = load_instrument("neid").site
    t = np.array([59100.3])
    star = dict(ra_deg=26.0170, dec_deg=-15.9375)
    s = dict(latitude_deg=site.latitude_deg, longitude_deg=site.longitude_deg,
             height_m=site.height_m)  # fmt: skip
    a = barycentric_z(t, star, s)
    b = barycentric_z(t, StarConfig("x", 26.0170, -15.9375), site)
    np.testing.assert_array_equal(a, b)
