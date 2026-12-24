"""Static per-era wavelength map plus per-frame drift (``wavelength.base:
era_map``), on synthetic delivered maps: a static map, per-frame drifts and
per-day local wiggles injected; the map and the drifts recovered and the
wiggles removed."""

import datetime

import numpy as np
import pytest

from specfast.config import ConfigError
from specfast.conventions import C_MPS
from specfast.doppler import wavemap as WM
from specfast.doppler.runconfig import EraMapConfig, parse_run_config

NORD, NPIX = 6, 1500
MPS = 1.0 / C_MPS  # ln lambda per m/s


def _static_map():
    """ln lambda (order, column) of a smooth echelle-like solution."""
    p = np.arange(NPIX)
    lam = np.array(
        [5000.0 + 60.0 * o + 0.03 * (p - 750) - 2e-6 * (p - 750) ** 2 for o in range(NORD)]
    )
    return np.log(lam)


def _world(drift_order=0, ndays=10, per_day=3, wiggle_mps=6.0, seed=1):
    """Delivered ln lambda (frame, order, column) = static + drift + wiggle of
    the frame's day + 0.05 m/s noise. Each day's wiggle is a bump of
    ``wiggle_mps`` over ~200 px at its own place (so a pixel is disturbed on
    at most a few days)."""
    rng = np.random.default_rng(seed)
    M = _static_map()
    B = WM.drift_basis(NPIX, NORD, drift_order)
    n = ndays * per_day
    C = np.zeros((n, B.shape[-1]))
    C[:, 0] = rng.normal(0, 20.0, n) * MPS
    if drift_order:
        C[:, 1:] = rng.normal(0, 3.0, (n, B.shape[-1] - 1)) * MPS
    p = np.arange(NPIX)
    wig = np.zeros((ndays, NORD, NPIX))
    for d in range(ndays):
        o = d % NORD
        c = rng.uniform(200, NPIX - 200)
        wig[d, o] = wiggle_mps * MPS * np.exp(-0.5 * ((p - c) / 60.0) ** 2)
    day = np.repeat(np.arange(ndays), per_day)
    true = M[None] + np.einsum("opk,ek->eop", B, C)
    deliv = true + wig[day] + rng.normal(0, 0.05 * MPS, (n, NORD, NPIX))
    deliv[3, 2, :40] = np.nan  # a gap
    return M, C, true, deliv, B


def _gauge(M_rec, M, C_rec, C, B):
    """Recovered map and drifts in the true gauge: the median-drift shift
    moved back from the map into the drifts."""
    g = np.median(C, axis=0)
    return M_rec - B @ g, C_rec + g


@pytest.mark.parametrize("drift_order", [0, 1])
def test_era_map_recovers_static_map_and_drifts(drift_order):
    M, C, true, deliv, B = _world(drift_order)
    M_rec, C_rec = WM.build_era_map(deliv, drift_order, iterations=4)
    assert np.allclose(np.median(C_rec, axis=0), 0.0, atol=1e-14)  # the gauge
    M_g, C_g = _gauge(M_rec, M, C_rec, C, B)
    # static map to < 0.3 m/s everywhere (the wiggles are not in it)
    assert np.max(np.abs(M_g - M)) / MPS < 0.3
    # drifts to < 0.2 m/s
    assert np.max(np.abs(C_g - C)) / MPS < 0.2
    # era map + drift reproduces the wiggle-free truth; the delivered maps
    # do not (the wiggles are removed)
    model = M_rec[None] + np.einsum("opk,ek->eop", B, C_rec)
    assert np.nanmax(np.abs(model - true)) / MPS < 0.4
    assert np.nanmax(np.abs(deliv - true)) / MPS > 5.0


def test_drift_fit_ignores_local_wiggles():
    """A uniform drift from a delivered map whose one segment is off by
    30 m/s: the median ignores it, the clipped least squares too."""
    M = _static_map()
    r = np.full((NORD, NPIX), 7.0 * MPS)
    r[1, 300:600] += 30 * MPS
    B0 = WM.drift_basis(NPIX, NORD, 0)
    assert abs(WM.fit_drift(r, B0)[0] / MPS - 7.0) < 1e-9
    B1 = WM.drift_basis(NPIX, NORD, 1)
    c = WM.fit_drift(r, B1)
    assert abs(c[0] / MPS - 7.0) < 0.01 and np.all(np.abs(c[1:]) / MPS < 0.01)
    assert M.shape == r.shape


def test_drift_terms_and_basis():
    assert WM.drift_terms(0) == [(0, 0)]
    assert WM.drift_terms(1) == [(0, 0), (1, 0), (0, 1)]
    assert len(WM.drift_terms(2)) == 6
    B = WM.drift_basis(11, 3, 1)
    assert B.shape == (3, 11, 3)
    assert np.allclose(B[..., 0], 1.0)
    assert np.allclose(B[1, :, 2], 0.0)  # middle order: y = 0
    assert np.allclose(WM.drift_basis(11, 3, 1, 2)[0], B[2])


def test_frame_era():
    d = datetime.date(2024, 9, 10)
    h = {"DRIFTREF": "master_20240902_v001 ", "E_VER": "1.5.2"}
    assert WM.frame_era(h, d, EraMapConfig()) == "all"
    assert WM.frame_era(h, d, EraMapConfig(keyword="DRIFTREF")) == "DRIFTREF=master_20240902_v001"
    assert WM.frame_era({}, d, EraMapConfig(keyword="DRIFTREF")) is None
    br = (datetime.date(2024, 1, 1), datetime.date(2024, 9, 2))
    assert WM.frame_era(h, d, EraMapConfig(breaks=br)) == "from 2024-09-02"
    assert WM.frame_era(h, datetime.date(2023, 5, 1), EraMapConfig(breaks=br)) == (
        "before first break"
    )
    both = WM.frame_era(h, d, EraMapConfig(keyword="DRIFTREF", breaks=br))
    assert both == "DRIFTREF=master_20240902_v001 | from 2024-09-02"


def test_era_maps_file_round_trip_and_wavelength(tmp_path):
    M, C, true, deliv, B = _world(1, ndays=4)
    maps = WM.EraMaps(
        eras=("e1",),
        channels=("A",),
        orders=tuple(range(10, 10 + NORD)),
        drift_order=1,
        lnlam=M[None, None],
        nframes=np.array([12]),
        provenance={"source": "test"},
        frames=("f0", "f1"),
        frame_era=("e1", "e1"),
        drift=C[:2, None, :],
        wiggle_mps=np.zeros((2, 1)),
    )
    path = maps.save(tmp_path / "m.npz")
    back = WM.EraMaps.load(path)
    assert back.eras == ("e1",) and back.orders == maps.orders and back.drift_order == 1
    assert np.array_equal(back.lnlam, maps.lnlam)
    assert back.provenance == {"source": "test"}
    lam = maps.wavelength("f1", "A", 12)
    assert np.allclose(np.log(lam), true[1, 2], atol=1e-13)
    assert maps.wavelength("f9", "A", 12) is None
    assert maps.wavelength("f1", "B", 12) is None
    z = np.load(path)
    assert np.allclose(z["drift_mps"], C_MPS * C[:2, None, 0])


def test_calibration_hook_is_an_explicit_stub():
    with pytest.raises(NotImplementedError, match="era_map.file"):
        WM.fit_era_map_from_calibrations([], None, ["A"], [0])


def test_identity():
    def cfg(**w):
        return parse_run_config(
            dict(
                schema_version=1,
                instrument="x",
                output="o",
                star=dict(name="S", ra_deg=0.0, dec_deg=0.0),
                calibrations=dict(template="t.npz"),
                inputs=dict(directory="d"),
                model=dict(wavelength=w),
            )
        )

    a = WM.wavelength_identity(cfg())
    b = WM.wavelength_identity(cfg(base="pipeline"))
    c = WM.wavelength_identity(cfg(base="era_map", era_map=dict(keyword="DRIFTREF")))
    d = WM.wavelength_identity(cfg(base="era_map", era_map=dict(keyword="WAVEREF")))
    assert WM.identity_mismatch(a, a) == []
    assert WM.identity_mismatch(a, b) == ["base"]
    assert "era_map" in WM.identity_mismatch(c, d)
    assert WM.identity_mismatch(None, a) == []
    # legacy states: base inferred from the coefficients
    st = {5: dict(params=[dict(wavelength=dict(coeffs=np.array([5000.0, 3.0, 0.1])))])}
    assert WM.legacy_identity(st) == dict(base="pipeline", degree=2)
    st = {5: dict(params=[dict(wavelength=dict(coeffs=np.array([0.001, 0.0, 0.0])))])}
    assert WM.legacy_identity(st) == dict(base="optics", degree=2)
    with pytest.raises(ConfigError, match="static_table"):
        cfg(base="era_map", static_table=True)
    # pipeline: tabulated base by default; a state from the fitted polynomial
    # (saved before the flag, or inferred) must not warm-start it
    assert b["pipeline_table"] is True
    old_poly = {k: v for k, v in b.items() if k != "pipeline_table"}
    assert WM.identity_mismatch(old_poly, b) == ["pipeline_table"]
    assert WM.identity_mismatch(dict(base="pipeline", degree=2), b) == ["pipeline_table"]
    e = WM.wavelength_identity(cfg(base="pipeline", pipeline_table=False))
    assert WM.identity_mismatch(old_poly, e) == []
    with pytest.raises(ConfigError, match="static_table"):
        cfg(base="pipeline", static_table=True)
    cfg(base="pipeline", static_table=True, pipeline_table=False)
    with pytest.raises(ConfigError, match="increasing"):
        cfg(base="era_map", era_map=dict(breaks=["2024-09-02", "2024-01-01"]))
    with pytest.raises(ConfigError, match="calibration_frames"):
        cfg(base="era_map", era_map=dict(source="calibration"))


def test_night_of():
    from specfast.instrument import Site

    # local noon to noon: at longitude -90 local noon is 18h UT
    w = Site(name="w", latitude_deg=0.0, longitude_deg=-90.0, height_m=0.0)
    assert WM.night_of(60000.70, w) == WM.night_of(60001.70, w) - 1
    assert WM.night_of(60000.80, w) == WM.night_of(60001.20, w)  # same night
    assert WM.night_of(60000.70, w) != WM.night_of(60000.80, w)  # across local noon
    assert WM.night_of(60000.9) == 60000


def test_warm_start_identity_compares_era_maps_by_content():
    """Two different era maps under the default file name are not the same
    wavelength model (review finding: compared by file name only). A rebuilt
    but identical map matches; a state saved before map hashes compares as
    then, by name."""
    from types import SimpleNamespace as NS

    from specfast.doppler.wavemap import EraMaps, identity_mismatch, wavelength_identity

    e = NS(keyword="K", breaks=[], drift_order=1, source="science", file="x/wavelength_era_map.npz")
    cfg = NS(model=NS(wavelength=NS(base="era_map", degree=2, era_map=e)))

    def maps(shift, built):
        lnlam = np.log(np.linspace(5000.0, 5010.0, 16))[None, None, None] + shift
        m = EraMaps(("e0",), ("A",), (0,), 1, lnlam, np.array([3]))
        m.provenance = dict(built=built)
        return m

    a = wavelength_identity(cfg, maps(0.0, "t1"))
    assert identity_mismatch(a, wavelength_identity(cfg, maps(0.0, "t2"))) == []
    assert identity_mismatch(a, wavelength_identity(cfg, maps(1e-6, "t1"))) == ["era_map"]
    legacy = wavelength_identity(cfg)
    assert "map_sha256" not in legacy["era_map"]
    assert identity_mismatch(legacy, wavelength_identity(cfg, maps(1e-6, "t1"))) == []
