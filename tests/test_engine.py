"""End-to-end Doppler engine on synthetic extracted products.

Synthetic ``.proc.fits`` files (two channels, one order) are made with the
forward model itself, read back by the reader, fitted by the engine (worker
processes, sweeps, shared parameters, template) and the injected
velocities recovered.
"""

import datetime
import json

import numpy as np
import pytest
import yaml
from astropy.io import fits
from astropy.table import Table
from synth import LAM0, line_spectrum

from specfast.conventions import C_KMS, C_MPS, measured_redshift
from specfast.doppler import ExposureContext, ForwardModel, LnGrid
from specfast.doppler.engine import provisional_z_bary, run
from specfast.doppler.library import (
    GaussHermiteLSF,
    IodineCell,
    OpticsWavelength,
    PolynomialContinuum,
    StarBlend,
    StarTemplate,
)
from specfast.doppler.runconfig import ConfigError, parse_run_config
from specfast.instrument import load_instrument
from specfast.provenance import sha256_file

NPIX = 700
GAIN = 1.0

INSTRUMENT = (
    """
name: synth
description: synthetic two-channel test instrument
status: provisional
gas_cell: iodine
site: {name: test, latitude_deg: 31.68, longitude_deg: -110.88, height_m: 2316.0}
channels:
  - {name: A, role: science, telescope: A}
  - {name: B, role: science, telescope: B}
arms:
  - name: main
    channels: [A, B]
    orders: [0]
    rv_orders: [0]
    detector: {name: d, npix_dispersion: NPIXVAL, gain_e_per_adu: 1.0}
header:
  date_obs: [DATE-OBS]
  exptime: [EXPTIME]
  gas_cell_state: [I2POSAS]
  gas_cell_state_assumed: [I2FIXED]
  gas_cell_in_value: in
"""
).replace("NPIXVAL", str(NPIX))

STAR = dict(name="S", ra_deg=26.0, dec_deg=-15.9, rv_kms=-10.0)


def _world(tmp_path, n_exp=8, seed=4, true_wave=False, iodine_k=None, cards=None, companion=None):
    """Synthetic products; ``true_wave``: the stored wavelengths are the
    true ones (with each frame's drift), else the drift-free base.
    ``iodine_k``: per-exposure iodine strength (default 1); ``cards``:
    per-exposure header cards replacing ``I2POSAS = in``. ``companion``:
    (light share f, velocity offset [m/s], amplitude [m/s]) of a second star
    blended in, written as ``companion.npz``; its true velocities are then
    returned too."""
    rng = np.random.default_rng(seed)
    disp = LAM0 * 1.2 / C_KMS
    half = 0.5 * (NPIX - 1)
    base = np.array([LAM0, disp * half, -0.2])
    lam_lo, lam_hi = LAM0 - disp * half - 2, LAM0 + disp * half + 2
    ln = np.arange(np.log(lam_lo) - 200 / C_KMS, np.log(lam_hi) + 200 / C_KMS, 0.05 / C_KMS)
    nst = int(2.0 * (lam_hi - lam_lo))
    star = 1 - line_spectrum(ln, rng.uniform(ln[0], ln[-1], nst), rng.uniform(0.05, 0.6, nst), 3.0)
    star = np.clip(star, 0.05, None)
    ni = int(8 * (lam_hi - lam_lo))
    tau = line_spectrum(ln, rng.uniform(ln[0], ln[-1], ni), rng.uniform(0.02, 0.5, ni), 0.8)
    cal = tmp_path / "cal"
    cal.mkdir()
    np.savez(cal / "iodine.npz", wave_vac=np.exp(ln), transmission=np.exp(-tau))
    np.savez(cal / "template.npz", wave_vac=np.exp(ln), flux=star)
    if companion is not None:
        nc = int(1.5 * (lam_hi - lam_lo))
        star2 = 1 - line_spectrum(
            ln, rng.uniform(ln[0], ln[-1], nc), rng.uniform(0.05, 0.6, nc), 3.0
        )
        star2 = np.clip(star2, 0.05, None)
        np.savez(cal / "companion.npz", wave_vac=np.exp(ln), flux=star2)
    np.savez(
        cal / "sigma.npz",
        channel=np.array(["A", "B"]),
        order=np.array([0, 0]),
        sigma_kms=np.array([1.5, 1.6]),
    )
    np.savez(
        cal / "lsfmap.npz",
        era_starts=np.array([0.0]),
        era=np.array([0, 0]),
        channel=np.array(["A", "B"]),
        order=np.array([0, 0]),
        s0_kms=np.array([1.5, 1.6]),
        g=np.array([0.03, 0.0]),
        q=np.zeros(2),
        h3=np.array([0.01, 0.0]),
        h3g=np.zeros(2),
        h4=np.zeros(2),
    )
    np.savez(
        cal / "optics.npz",
        era_starts=np.array([0.0]),
        era=np.array([0, 0]),
        channel=np.array(["A", "B"]),
        order=np.array([0, 0]),
        coeffs=np.array([base, base]),
        x_center=np.array([half]),
        x_scale=np.array([half]),
    )
    ins_path = tmp_path / "synth.yaml"
    ins_path.write_text(INSTRUMENT)
    ins = load_instrument(ins_path)
    # exposures over a year (BERV spread), injected orbit
    d0 = datetime.datetime(2019, 1, 1, 6, 0, 0)
    dates = [d0 + datetime.timedelta(days=float(x)) for x in np.linspace(0, 330, n_exp)]
    mjd = np.array([(d - datetime.datetime(1858, 11, 17)).total_seconds() / 86400 for d in dates])
    from specfast.doppler.runconfig import StarConfig

    sc = StarConfig(**STAR)
    zb = provisional_z_bary(mjd + 150.0 / 86400, sc, ins.site)
    v_true = STAR["rv_kms"] * 1e3 + 30.0 * np.sin(2 * np.pi * np.arange(n_exp) / 3.7)
    if companion is not None:
        fc, dvc, kc = companion
        v2_true = v_true[0] + dvc - kc * np.sin(2 * np.pi * np.arange(n_exp) / 3.7)
    grid = LnGrid.covering(lam_lo - 1, lam_hi + 1, 0.25, 60.0)
    data_dir = tmp_path / "data"
    data_dir.mkdir()
    pix = np.arange(NPIX, dtype=float)
    for e, d in enumerate(dates):
        flux = np.zeros((2, 1, NPIX))
        ivar = np.zeros((2, 1, NPIX))
        wave = np.zeros((2, 1, NPIX))
        for c, s0 in enumerate((1500.0, 1600.0)):
            lsf = GaussHermiteLSF.for_grid(
                grid, 2500.0, pixel_lo=0.0, pixel_hi=NPIX - 1.0, illumination="none"
            )
            m = ForwardModel(
                wavelength=OpticsWavelength(degree=2, x_center=half, x_scale=half),
                continuum=PolynomialContinuum.for_pixels(2, NPIX),
                lsf=lsf,
                factors=(
                    StarTemplate(lnlam=ln, flux=star)
                    if companion is None
                    else StarBlend(lnlam=ln, flux=star, lnlam2=ln, flux2=star2),
                    IodineCell(lnlam=ln, tau=tau),
                ),
                grid=grid,
                pixels=pix,
            )
            drift = rng.normal(0, 0.003)
            p = {
                "wavelength": {"coeffs": base + np.array([drift, 0, 0])},
                "continuum": {"coeffs": np.array([2e5, 1e4, -3e4])},
                "lsf": {
                    "map": np.array([s0, 0.03 if c == 0 else 0, 0, 0.01 if c == 0 else 0, 0, 0])
                },
                "star": {"v": np.array([v_true[e]])}
                if companion is None
                else {
                    "v": np.array([v_true[e]]),
                    "v2": np.array([v2_true[e]]),
                    "f": np.array([fc]),
                },
                "iodine": {"k": np.array([1.0 if iodine_k is None else iodine_k[e]])},
            }
            f = m.evaluate(p, ExposureContext(z_bary=zb[e]))
            f = f + rng.normal(0, 1, NPIX) * np.sqrt(f)
            flux[c, 0], ivar[c, 0] = f / GAIN, GAIN**2 / f
            wb = base + np.array([drift, 0, 0]) if true_wave else base
            wave[c, 0] = np.polynomial.polynomial.polyval((pix - half) / half, wb)
        h = fits.PrimaryHDU(flux.astype(np.float32))
        h.header["DATE-OBS"] = d.isoformat(timespec="milliseconds")
        h.header["EXPTIME"] = 300.0
        for kw, val in ({"I2POSAS": "in"} if cards is None else cards[e]).items():
            h.header[kw] = val
        h.header["OBJECT1"] = "S"
        fits.HDUList(
            [
                h,
                fits.ImageHDU(ivar.astype(np.float32)),
                fits.ImageHDU(wave),
                fits.ImageHDU(np.ones_like(flux, dtype=np.float32)),
            ]
        ).writeto(data_dir / f"n{d:%Y%m%d}.S.{e:04d}.proc.fits")
    cfg = dict(
        schema_version=1,
        instrument=str(ins_path),
        output=str(tmp_path / "out"),
        star=STAR,
        inputs=dict(directory=str(data_dir), suffix=".proc.fits"),
        calibrations=dict(
            template=str(cal / "template.npz"),
            iodine_atlas=str(cal / "iodine.npz"),
            lsf_sigma=str(cal / "sigma.npz"),
            lsf_map=str(cal / "lsfmap.npz"),
            optics=str(cal / "optics.npz"),
        ),
        model=dict(
            buffer_angstrom=1.0,
            wavelength=dict(distortion=False, search_px=5.0),
            lsf=dict(model="gauss_hermite", illumination="gh", tau_init=[0.02, 0.01]),
            iodine=dict(learned_correction=False),
            telluric=dict(model="none"),
            star=dict(mode="modify"),
        ),
        solver=dict(sweeps=3, processes=2),
        outputs=dict(segments=2),
    )
    if companion is not None:
        return cfg, v_true, zb, v2_true
    return cfg, v_true, zb


@pytest.mark.parametrize("variant", ["joint", "fixed_gaussian_pipeline", "detector_cti"])
def test_engine_recovers_injected_velocities(tmp_path, variant):
    cfg, v_true, zb = _world(tmp_path)
    if variant != "joint":
        cfg["model"].update(
            lsf=dict(model="gaussian", illumination="none"), star=dict(mode="fixed")
        )
        cfg["model"]["wavelength"]["base"] = "pipeline"
        cfg["solver"]["sweeps"] = 1
    if variant == "detector_cti":
        # hooks on (identity map; CTI of the synthetic data is zero, so a
        # small CTI only perturbs the fit slightly)
        cfg["model"]["detector_map"] = True
        cfg["model"]["cti"] = dict(enabled=True)
    with open(tmp_path / "run.yaml", "w") as fh:
        yaml.safe_dump(cfg, fh)
    out = run(parse_run_config(cfg))
    t = Table.read(out / "blocks.fits")
    assert len(t) == 2 * len(v_true)
    for ch in ("A", "B"):
        s = t[t["channel"] == ch]
        s.sort("file")
        v = np.asarray(s["v"], float)
        err = np.asarray(s["v_err"], float)
        resid = v - v_true - np.mean(v - v_true)
        # photon-limited recovery (8 exposures, S/N ~ 450 per pixel)
        assert np.std(resid) < 2.0 * np.median(err), (ch, resid, np.median(err))
        # raw redshift is the total measured redshift
        cz = C_MPS * measured_redshift(v, np.asarray(s["z_bary_prov"], float))
        assert np.allclose(cz, s["cz"])
    assert (out / "convergence.json").exists() and (out / "provenance.json").exists()
    # every input frame's bytes are in the provenance
    fsha = json.loads((out / "provenance.json").read_text())["frames_sha256"]
    files = sorted((tmp_path / "data").glob("*.proc.fits"))
    assert fsha == {p.name: sha256_file(p) for p in files}
    assert np.all(np.isfinite(np.asarray(t["vseg"], float)))
    _assert_recomputed(out, cfg)


def test_engine_infers_the_template_from_cold(tmp_path):
    """``infer`` from a flat start: the engine stacks the data at the start
    velocities into a first template before fitting velocities (a flat
    template carries no velocity information: every block would return the
    start velocity with a zero error and fail the gates)."""
    cfg, v_true, zb = _world(tmp_path)
    cfg["model"]["star"] = dict(mode="infer")
    cfg["solver"]["sweeps"] = 8
    out = run(parse_run_config(cfg))
    log = (out / "progress.log").read_text()
    assert "cold start: 1 infer template(s)" in log
    # the separability check runs on the engine path: one row per order of
    # the learned template, and a warning exactly when it is degenerate
    sep = Table.read(out / "separability.tsv", format="ascii.tab")
    assert len(sep) >= 1 and set(sep["star"]) == {cfg["star"]["name"]}
    assert ("WARNING template degenerate" in log) == bool(np.any(sep["degenerate"]))
    t = Table.read(out / "blocks.fits")
    assert len(t) == 2 * len(v_true)
    for ch in ("A", "B"):
        s = t[t["channel"] == ch]
        s.sort("file")
        v = np.asarray(s["v"], float)
        err = np.asarray(s["v_err"], float)
        # infer mode: only relative velocities mean anything
        resid = v - v_true - np.mean(v - v_true)
        assert np.std(resid) < 2.0 * np.median(err), (ch, resid, np.median(err))
        assert np.std(resid) < 0.5 * np.std(v_true)  # the orbit is recovered


def test_gate_failure_names_the_reasons():
    from specfast.doppler.engine import _gate_failure

    bl = dict(
        v=np.array([1.0, 1.0, np.nan, 2.0]),
        sv=np.array([0.0, 0.0, np.inf, 5.0]),
        conv=np.array([True, True, False, True]),
        frac=np.array([0.01, 0.01, np.nan, 0.5]),
    )
    msg = _gate_failure(bl, 0.15)
    assert "4 blocks" in msg and "non-finite v: 1" in msg and "sv <= 0: 2" in msg
    assert "failed (unconverged) fits: 1" in msg and "frac_rms > 0.15: 2" in msg


def test_static_positions_loader(tmp_path):
    from specfast.doppler.calib import StaticPositions

    S = np.zeros((2, 10))
    S[1, 3] = np.nan
    S[1, 4] = 0.02
    np.savez(
        tmp_path / "s.npz",
        era_starts=np.array([0.0, 100.0]),
        era=np.array([0, 1]),
        channel=np.array(["A", "A"]),
        order=np.array([0, 0]),
        S=S,
    )
    sp = StaticPositions(tmp_path / "s.npz")
    assert np.all(sp.get(50.0, "A", 0) == 0)
    row = sp.get(150.0, "A", 0)
    assert row[3] == 0.0 and row[4] == 0.02
    assert sp.get(150.0, "B", 0) is None


def test_engine_warm_start_with_new_frames(tmp_path):
    cfg, v_true, zb = _world(tmp_path)
    first = dict(cfg, output=str(tmp_path / "first"))
    first["inputs"] = dict(cfg["inputs"], limit=5)
    run(parse_run_config(first))
    second = dict(cfg, output=str(tmp_path / "second"))
    second["solver"] = dict(cfg["solver"], warm_start=str(tmp_path / "first" / "state.pkl"))
    state_sha = sha256_file(tmp_path / "first" / "state.pkl")
    out = run(parse_run_config(second))
    assert json.loads((out / "provenance.json").read_text())["warm_start_sha256"] == state_sha
    t = Table.read(out / "blocks.fits")
    assert len(t) == 2 * len(v_true)
    log = (out / "progress.log").read_text()
    assert "warm start: 6 blocks without saved state" in log
    for ch in ("A", "B"):
        s = t[t["channel"] == ch]
        s.sort("file")
        resid = np.asarray(s["v"], float) - v_true
        resid -= resid.mean()
        assert np.std(resid) < 2.0 * np.median(np.asarray(s["v_err"], float))


def _degrade_stored_wavelengths(data_dir, wiggle_mps=40.0):
    """Give the stored wavelengths of every product a frame-to-frame local
    wiggle (a 40 m/s bump, at its own place in each frame of an era, as a
    pipeline's per-day solution would) and a header era keyword WAVEREF
    (two eras of four frames). Returns the frame stems in date order."""
    paths = sorted(data_dir.glob("*.proc.fits"))
    pix = np.arange(NPIX, dtype=float)
    for e, path in enumerate(paths):
        with fits.open(path, mode="update") as h:
            w = np.array(h[2].data, float)
            c = 100.0 + 150.0 * (e % 4)
            bump = wiggle_mps / C_MPS * np.exp(-0.5 * ((pix - c) / 15.0) ** 2)
            w *= np.exp(bump)[None, None, :]
            h[2].data = w
            h[0].header["WAVEREF"] = "master_a" if e < 4 else "master_b"
    return [p.name.split(".proc")[0] for p in paths]


def test_engine_era_map_holds_wavelengths_without_the_wiggles(tmp_path):
    """Stored wavelengths = truth + frame-to-frame local wiggles. The era-map
    base with the perturbation held recovers the velocities (photon
    limited), the drifts it records follow the true per-frame drifts, and
    the map file carries its provenance."""
    cfg, v_true, zb = _world(tmp_path, true_wave=True)
    paths = sorted((tmp_path / "data").glob("*.proc.fits"))
    truth = {p.name.split(".proc")[0]: fits.getdata(p, 2).astype(float) for p in paths}
    _degrade_stored_wavelengths(tmp_path / "data")
    cfg["model"]["wavelength"] = dict(
        base="era_map",
        fit_perturbation=False,
        # drift_order 1: the synthetic drifts are additive in Angstrom, so
        # not quite uniform in ln lambda
        era_map=dict(keyword="WAVEREF", min_frames=3, drift_order=1),
    )
    cfg["model"]["lsf"] = dict(model="gaussian", illumination="none")
    cfg["model"]["star"] = dict(mode="fixed")
    cfg["solver"]["sweeps"] = 1
    out = run(parse_run_config(cfg))
    t = Table.read(out / "blocks.fits")
    assert len(t) == 2 * len(v_true)
    for ch in ("A", "B"):
        s = t[t["channel"] == ch]
        s.sort("file")
        resid = np.asarray(s["v"], float) - v_true
        resid -= resid.mean()
        assert np.std(resid) < 2.0 * np.median(np.asarray(s["v_err"], float)), resid
    z = np.load(out / "wavelength_era_map.npz")
    assert sorted(z["eras"]) == ["WAVEREF=master_a", "WAVEREF=master_b"]
    assert list(z["nframes"]) == [4, 4]
    import json

    prov = json.loads(str(z["provenance"]))
    assert prov["era_definition"]["keyword"] == "WAVEREF"
    assert sum(len(v) for v in prov["map_frames"].values()) == 8
    # era map x drift reproduces the true wavelengths; the stored ones are
    # 40 m/s off at their bumps
    from specfast.doppler.wavemap import EraMaps

    maps = EraMaps.load(out / "wavelength_era_map.npz")
    for name, w in truth.items():
        stored = fits.getdata(tmp_path / "data" / f"{name}.proc.fits", 2)
        for ci, ch in enumerate(("A", "B")):
            lam = maps.wavelength(name, ch, 0)
            assert np.max(np.abs(np.log(lam / w[ci, 0]))) * C_MPS < 1.0
            assert np.max(np.abs(np.log(stored[ci, 0] / w[ci, 0]))) * C_MPS > 30.0
    assert "era maps: 2 era(s)" in (out / "progress.log").read_text()
    # 4 nights per era < min_nights 5: kept, with a warning
    assert prov["n_nights"] == {"WAVEREF=master_a": 4, "WAVEREF=master_b": 4}
    prog = (out / "progress.log").read_text()
    assert prog.count("WARNING era WAVEREF=master_") == 2
    assert "from 4 night(s) < min_nights 5" in prog
    assert (out / "log.tsv").read_text().count("era_map_few_nights") == 2


def test_warm_start_across_a_wavelength_model_change(tmp_path):
    """A state saved with base optics, warm-started with base pipeline: the
    per-block wavelength coefficients are dropped (logged) and the run
    converges; ``error`` refuses; states without a stored identity get one
    inferred from their coefficients."""
    import pickle

    cfg, v_true, zb = _world(tmp_path)
    cfg["solver"]["sweeps"] = 2
    first = dict(cfg, output=str(tmp_path / "first"))
    run(parse_run_config(first))
    state = tmp_path / "first" / "state.pkl"
    with open(state, "rb") as fh:
        st = pickle.load(fh)
    assert st["wavelength_model"]["base"] == "optics"
    second = dict(cfg, output=str(tmp_path / "second"))
    second["model"] = dict(cfg["model"], wavelength=dict(distortion=False, base="pipeline"))
    second["solver"] = dict(cfg["solver"], warm_start=str(state), warm_start_wavelength="error")
    with pytest.raises(ValueError, match="wavelength model"):
        run(parse_run_config(second))
    second["solver"]["warm_start_wavelength"] = "reset"
    out = run(parse_run_config(second))
    prog = (out / "progress.log").read_text()
    assert "WARNING warm start: the state's wavelength model (saved: base='optics')" in prog
    assert "warm_start_wavelength_reset" in (out / "log.tsv").read_text()
    t = Table.read(out / "blocks.fits")
    for ch in ("A", "B"):
        s = t[t["channel"] == ch]
        s.sort("file")
        resid = np.asarray(s["v"], float) - v_true
        resid -= resid.mean()
        assert np.std(resid) < 2.0 * np.median(np.asarray(s["v_err"], float))
    # an older state (no identity): inferred from its coefficients
    del st["wavelength_model"]
    legacy = tmp_path / "legacy.pkl"
    with open(legacy, "wb") as fh:
        pickle.dump(st, fh)
    third = dict(second, output=str(tmp_path / "third"))
    third["solver"] = dict(second["solver"], warm_start=str(legacy))
    out = run(parse_run_config(third))
    assert "inferred (older state)" in (out / "progress.log").read_text()


# ---------------------------------------------------------------------------
# several stars sharing the observed-frame terms
# ---------------------------------------------------------------------------
MULTI = (
    dict(name="S", ra_deg=26.0, dec_deg=-15.9, rv_kms=-10.0, kind="lines", seed=11),
    dict(name="T", ra_deg=280.0, dec_deg=40.0, rv_kms=20.0, kind="lines", seed=12),
    dict(name="B", ra_deg=150.0, dec_deg=10.0, rv_kms=5.0, kind="flat", seed=13),
)


def _multi_world(tmp_path, n_exp=8, err_scale=0.08, seed=7):
    """Stars with their own spectra and BERV curves observed through one
    iodine cell whose true optical depth differs from the atlas by a
    line-like error (what the learned correction must find)."""
    rng = np.random.default_rng(seed)
    disp = LAM0 * 1.2 / C_KMS
    half = 0.5 * (NPIX - 1)
    base = np.array([LAM0, disp * half, -0.2])
    lam_lo, lam_hi = LAM0 - disp * half - 2, LAM0 + disp * half + 2
    ln = np.arange(np.log(lam_lo) - 200 / C_KMS, np.log(lam_hi) + 200 / C_KMS, 0.05 / C_KMS)
    ni = int(8 * (lam_hi - lam_lo))
    tau = line_spectrum(ln, rng.uniform(ln[0], ln[-1], ni), rng.uniform(0.02, 0.5, ni), 0.8)
    ne = int(4 * (lam_hi - lam_lo))
    err = err_scale * line_spectrum(
        ln, rng.uniform(ln[0], ln[-1], ne), rng.uniform(0.2, 1.0, ne), 0.8
    )
    cal = tmp_path / "cal"
    cal.mkdir()
    np.savez(cal / "iodine.npz", wave_vac=np.exp(ln), transmission=np.exp(-tau))
    np.savez(
        cal / "lsfmap.npz",
        era_starts=np.array([0.0]),
        era=np.array([0, 0]),
        channel=np.array(["A", "B"]),
        order=np.array([0, 0]),
        s0_kms=np.array([1.5, 1.6]),
        g=np.zeros(2),
        q=np.zeros(2),
        h3=np.zeros(2),
        h3g=np.zeros(2),
        h4=np.zeros(2),
    )
    np.savez(
        cal / "optics.npz",
        era_starts=np.array([0.0]),
        era=np.array([0, 0]),
        channel=np.array(["A", "B"]),
        order=np.array([0, 0]),
        coeffs=np.array([base, base]),
        x_center=np.array([half]),
        x_scale=np.array([half]),
    )
    ins_path = tmp_path / "synth.yaml"
    ins_path.write_text(INSTRUMENT)
    ins = load_instrument(ins_path)
    from specfast.doppler.runconfig import StarConfig

    grid = LnGrid.covering(lam_lo - 1, lam_hi + 1, 0.25, 60.0)
    data_dir = tmp_path / "data"
    data_dir.mkdir()
    pix = np.arange(NPIX, dtype=float)
    targets, truth = [], {}
    for st in MULTI:
        srng = np.random.default_rng(st["seed"])
        if st["kind"] == "lines":
            nst = int(2.0 * (lam_hi - lam_lo))
            star = 1 - line_spectrum(
                ln, srng.uniform(ln[0], ln[-1], nst), srng.uniform(0.05, 0.6, nst), 3.0
            )
            star = np.clip(star, 0.05, None)
        else:
            star = np.ones_like(ln)
        tpath = cal / f"template_{st['name']}.npz"
        np.savez(tpath, wave_vac=np.exp(ln), flux=star)
        sd = {k: st[k] for k in ("name", "ra_deg", "dec_deg", "rv_kms")}
        d0 = datetime.datetime(2019, 1, 1, 6, 0, 0)
        dates = [d0 + datetime.timedelta(days=float(x)) for x in np.linspace(0, 330, n_exp)]
        mjd = np.array(
            [(d - datetime.datetime(1858, 11, 17)).total_seconds() / 86400 for d in dates]
        )
        zb = provisional_z_bary(mjd + 150.0 / 86400, StarConfig(**sd), ins.site)
        v_true = st["rv_kms"] * 1e3 + 30.0 * np.sin(2 * np.pi * np.arange(n_exp) / 3.7)
        for e, d in enumerate(dates):
            flux = np.zeros((2, 1, NPIX))
            ivar = np.zeros((2, 1, NPIX))
            wave = np.zeros((2, 1, NPIX))
            for c, s0 in enumerate((1500.0, 1600.0)):
                lsf = GaussHermiteLSF.for_grid(
                    grid, 2500.0, pixel_lo=0.0, pixel_hi=NPIX - 1.0, illumination="none"
                )
                m = ForwardModel(
                    wavelength=OpticsWavelength(degree=2, x_center=half, x_scale=half),
                    continuum=PolynomialContinuum.for_pixels(2, NPIX),
                    lsf=lsf,
                    factors=(
                        StarTemplate(lnlam=ln, flux=star),
                        IodineCell(lnlam=ln, tau=tau + err),
                    ),
                    grid=grid,
                    pixels=pix,
                )
                p = {
                    "wavelength": {"coeffs": base + np.array([rng.normal(0, 0.003), 0, 0])},
                    "continuum": {"coeffs": np.array([2e5, 1e4, -3e4])},
                    "lsf": {"map": np.array([s0, 0, 0, 0, 0, 0])},
                    "star": {"v": np.array([v_true[e]])},
                    "iodine": {"k": np.array([1.0])},
                }
                f = m.evaluate(p, ExposureContext(z_bary=zb[e]))
                f = f + rng.normal(0, 1, NPIX) * np.sqrt(f)
                flux[c, 0], ivar[c, 0] = f / GAIN, GAIN**2 / f
            wave[c, 0] = np.polynomial.polynomial.polyval((pix - half) / half, base)
            h = fits.PrimaryHDU(flux.astype(np.float32))
            h.header["DATE-OBS"] = d.isoformat(timespec="milliseconds")
            h.header["EXPTIME"] = 300.0
            h.header["I2POSAS"] = "in"
            fits.HDUList(
                [
                    h,
                    fits.ImageHDU(ivar.astype(np.float32)),
                    fits.ImageHDU(wave),
                    fits.ImageHDU(np.ones_like(flux, dtype=np.float32)),
                ]
            ).writeto(data_dir / f"n{d:%Y%m%d}.{st['name']}.{e:04d}.proc.fits")
        targets.append(
            dict(
                star=sd,
                name_contains=f".{st['name']}.",
                template=str(tpath) if st["kind"] == "lines" else None,
                mode="modify" if st["kind"] == "lines" else "flat",
            )
        )
        truth[st["name"]] = v_true
    cfg = dict(
        schema_version=1,
        instrument=str(ins_path),
        output=str(tmp_path / "out"),
        star={k: MULTI[0][k] for k in ("name", "ra_deg", "dec_deg", "rv_kms")},
        inputs=dict(directory=str(data_dir), suffix=".proc.fits"),
        calibrations=dict(
            template=str(cal / "template_S.npz"),
            iodine_atlas=str(cal / "iodine.npz"),
            lsf_map=str(cal / "lsfmap.npz"),
            optics=str(cal / "optics.npz"),
        ),
        model=dict(
            buffer_angstrom=1.0,
            wavelength=dict(distortion=False, search_px=5.0),
            lsf=dict(model="gauss_hermite", illumination="none"),
            iodine=dict(learned_correction=True),
            telluric=dict(model="none"),
            star=dict(mode="modify"),
        ),
        solver=dict(sweeps=8, processes=1, tol_mps=0.05),
        outputs=dict(segments=2, projection=False),
        targets=targets,
    )
    return cfg, truth, (ln, err)


def _learned_vs_truth(out, ln, err):
    z = np.load(out / "templates.npz")
    g0, gs, gn = z["o0_obsgrid_iodine.dtau"]
    nodes = g0 + gs * np.arange(int(gn))
    d = np.asarray(z["o0_obs_iodine.dtau"], float)
    e = np.interp(nodes, ln, err)
    inner = slice(int(0.1 * gn), int(0.9 * gn))
    return float(np.corrcoef(d[inner], e[inner])[0, 1])


def test_multi_star_shares_the_learned_iodine_correction(tmp_path):
    # the iodine atlas is wrong by a line-like optical-depth error; learned
    # from one star it partly trades off with that star's template, learned
    # from two stars with different BERV curves plus a featureless B star it
    # is recovered, and every star's velocities are photon-limited
    cfg, truth, (ln, err) = _multi_world(tmp_path)
    one = dict(cfg, output=str(tmp_path / "one"), targets=cfg["targets"][:1])
    r_one = _learned_vs_truth(run(parse_run_config(one)), ln, err)
    out = run(parse_run_config(cfg))
    r_all = _learned_vs_truth(out, ln, err)
    t = Table.read(out / "blocks.fits")
    assert set(t["target"]) == {"S", "T", "B"}
    assert np.all(~np.isfinite(np.asarray(t[t["target"] == "B"]["v"], float)))
    e = Table.read(out / "exposures.fits")
    lines = []
    for name in ("S", "T"):
        for ch in ("A", "B"):
            s = e[
                [
                    (f".{name}." in str(f)) and c == ch
                    for f, c in zip(e["file"], e["channel"], strict=True)
                ]
            ]
            s.sort("file")
            resid = np.asarray(s["v"], float) - truth[name]
            resid -= resid.mean()
            sig = np.median(np.asarray(s["v_err"], float))
            lines.append(f"{name}{ch}: rms {np.std(resid):.2f} m/s, sigma {sig:.2f}")
            assert np.std(resid) < 2.5 * sig, (name, ch, resid, sig)
    conv = (out / "convergence.json").read_text()
    print(
        f"\nlearned vs true iodine error: r one star {r_one:.3f}, all {r_all:.3f}; "
        + "; ".join(lines)
    )
    assert "obs_share" in conv
    assert r_all > 0.5 and r_all > r_one - 0.05
    _assert_recomputed(out, cfg)


def test_engine_writes_the_shape_diagnostic(tmp_path):
    """``outputs.shape_diagnostic``: shape.fits with one row per (exposure,
    channel), the moments, their covariance with the velocity, the block
    consistency chi2 and flags; blocks.fits is unchanged by the option."""
    cfg, v_true, _ = _world(tmp_path, n_exp=4)
    cfg["solver"]["sweeps"] = 1
    cfg["outputs"]["shape_diagnostic"] = True
    terms = ["lsf_width", "lsf_h3", "lsf_shift", "star_broad", "star_skew", "star_depth"]
    cfg["outputs"]["shape_terms"] = terms
    bad = {**cfg, "outputs": {**cfg["outputs"], "shape_terms": ["lsf_width", "nonsense"]}}
    with pytest.raises(ConfigError, match="shape_terms"):
        parse_run_config(bad)
    out = run(parse_run_config(cfg))
    t = Table.read(out / "shape.fits", mask_invalid=False)
    assert len(t) == 2 * len(v_true)
    assert set(t["channel"]) == {"A", "B"}
    assert t.meta["TERMS"].split(",") == terms
    assert t.meta["COVORDER"].split(",") == ["dv", *terms]
    for col in ("dv", "dv_err", "lsf_width", "lsf_width_err", "lsf_h3", "leak_lsf_width"):
        assert col in t.colnames
    assert np.all(t["nblocks"] == 1)
    assert np.all(np.isfinite(np.asarray(t["v"], float)))
    assert np.all(t["lsf_width_flag"] == 0) and np.all(np.isfinite(t["lsf_width_err"]))
    # the wavelength solution is free: the LSF centroid shift is degenerate
    assert np.all(t["lsf_shift_flag"] == 2) and np.all(np.isnan(t["lsf_shift"]))
    k = len(terms) + 1
    cov = np.asarray(t["cov"], float).reshape(len(t), k, k)
    assert np.all(np.isfinite(cov[:, 0, 1]))
    assert np.allclose(cov, cov.transpose(0, 2, 1), equal_nan=True)
    # one block per exposure: no dof for the consistency chi2
    assert np.all(t["dof"] == 0)


def test_separability_warning_names_the_degenerate_star(tmp_path):
    from specfast.doppler.engine import _check_separability

    cfg, _, _ = _world(tmp_path)
    pc = parse_run_config(cfg)
    row = dict(
        order=0, target=0, berv_std_kms=2.6, berv_range_kms=9.4, resolution_kms=3.75,
        separability=0.39, separable_scale_kms=3.09, berv_range_px=4.0,
        degenerate=True, detector_degenerate=False, observatory_degenerate=False,
    )  # fmt: skip
    _check_separability(pc, tmp_path, [row, dict(row, order=1, degenerate=False, separability=0.6)])
    log = (tmp_path / "progress.log").read_text()
    name = cfg["star"]["name"]
    assert f"WARNING template degenerate for {name} in 1/2 orders/groups" in log
    assert "separability 0.390" in log
    sep = Table.read(tmp_path / "separability.tsv", format="ascii.tab")
    assert list(sep["degenerate"]) == [1, 0]
    assert "iodine.learned_correction: true and iodine.learn: false" in log
    # with the correction already fixed from a file, the warning says so
    io = dict(cfg.get("model", {}).get("iodine", {}), correction_file="x.npz", learn=False)
    io["learned_correction"] = True
    pc2 = parse_run_config(dict(cfg, model=dict(cfg.get("model", {}), iodine=io)))
    (tmp_path / "progress.log").unlink()
    _check_separability(pc2, tmp_path, [row])
    assert "already fixed from iodine.correction_file" in (tmp_path / "progress.log").read_text()


def test_sweep_change_faint_star_and_empty():
    from specfast.doppler.engine import _sweep_change

    # bright: only the velocities under 20 m/s count
    prev = {(f"f{i}", "S"): (0.0, 5.0) for i in range(12)}
    vel = {k: (0.1 * i, 5.0) for i, k in enumerate(sorted(prev))}
    vel[("f0", "S")] = (100.0, 50.0)
    r = _sweep_change(prev, vel, {}, {})
    assert r["n_dv"] == 11 and r["dv_threshold_mps"] == 20.0 and r["dv_max"] < 1.0
    # faint: no velocity under 20 m/s -> the better half by error
    vel = {k: (0.0, 40.0 + i) for i, k in enumerate(sorted(prev))}
    r = _sweep_change(prev, vel, {}, {})
    assert r["n_dv"] == 6 and r["dv_threshold_mps"] > 20.0 and r["dv_p95"] == 0.0
    # nothing comparable: no statistics, so no convergence
    r = _sweep_change(prev, vel, {k: "gated" for k in prev}, {})
    assert r == {"n_dv": 0, "dv_threshold_mps": 20.0}
    nan = {k: (np.nan, np.nan) for k in prev}
    assert "dv_p95" not in _sweep_change(prev, nan, {}, {})


def test_per_frame_site_from_the_header(tmp_path):
    # an instrument with units at several sites: no instrument-wide site,
    # the observatory position read per frame from the header. Each frame's
    # provisional barycentric correction uses its own site, and frames with
    # no position are logged and left out
    from specfast.doppler.engine import list_frames

    cfg, _, _ = _world(tmp_path, n_exp=6)
    ins_path = tmp_path / "synth.yaml"
    text = ins_path.read_text()
    site_line = next(ln for ln in text.splitlines() if ln.startswith("site:"))
    text = text.replace(site_line, "site: null").replace(
        "header:\n",
        "header:\n  site_latitude: [LATITUDE]\n  site_longitude: [LONGITUD]\n"
        "  site_height: [HEIGHT]\n  site_name: [SITEID]\n",
    )
    ins_path.write_text(text)
    ins = load_instrument(ins_path)
    assert ins.site is None
    sites = [("north", 31.68, -110.88, 2316.0), ("south", -30.17, -70.80, 2198.0)]
    files = sorted((tmp_path / "data").glob("*.proc.fits"))
    for i, p in enumerate(files):
        with fits.open(p, mode="update") as hl:
            if i == len(files) - 1:
                continue  # no position: left out
            name, lat, lon, hgt = sites[i % 2]
            hl[0].header.update(SITEID=name, LATITUDE=lat, LONGITUD=lon, HEIGHT=hgt)
    log: list = []
    frames = list_frames(parse_run_config(cfg), ins, log)
    assert len(frames) == len(files) - 1
    assert any(r[3] == "no_site" for r in log)
    from specfast.doppler.runconfig import StarConfig
    from specfast.instrument import Site

    sc = StarConfig(**STAR)
    for f in frames:
        name, lat, lon, hgt = next(s for s in sites if s[0] == f.site.name)
        want = provisional_z_bary(np.array([f.mjd_mid]), sc, Site(name, lat, lon, hgt))[0]
        assert f.z_bary == pytest.approx(want, abs=1e-12)
    # the two sites' corrections differ (diurnal term), so the site matters
    f0 = frames[0]
    other = Site(*sites[1]) if f0.site.name == "north" else Site(*sites[0])
    alt = provisional_z_bary(np.array([f0.mjd_mid]), sc, other)[0]
    assert abs(alt - f0.z_bary) * C_MPS > 50.0


def test_zero_blocks_names_the_build_reasons(tmp_path):
    # a run whose every trace is skipped at build time stops there, saying
    # why (counts per build-log reason), instead of failing later at the fit
    # gates with a misleading message
    cfg, _, _ = _world(tmp_path, n_exp=3)
    files = sorted((tmp_path / "data").glob("*.proc.fits"))
    for p in files:
        with fits.open(p, mode="update") as hl:
            hl[0].data = np.zeros_like(hl[0].data)  # no signal anywhere
    with pytest.raises(RuntimeError, match=r"built 0 blocks; build log: no_signal \d+"):
        run(parse_run_config(cfg))
    prog = (tmp_path / "out" / "progress.log").read_text()
    assert "built 0 blocks" in prog and "no_signal" in prog
    # log.tsv survives the failure, with the skip reasons and the error
    rows = [r.split("\t") for r in (tmp_path / "out" / "log.tsv").read_text().splitlines()[1:]]
    assert any(r[3] == "no_signal" for r in rows)
    assert rows[-1][3] == "run_failed" and "built 0 blocks" in rows[-1][4]


def _assert_recomputed(out, cfg):
    """``recompute_exposure_velocities`` from the saved blocks reproduces
    exposures.fits exactly (one code path with the run)."""
    from specfast.doppler.engine import recompute_exposure_velocities

    rc = cfg if not isinstance(cfg, dict) else parse_run_config(cfg)
    ev = recompute_exposure_velocities(out, rc)
    e = Table.read(out / "exposures.fits", mask_invalid=False)
    assert len(e) == len(ev.vel)
    for r in e:
        key = (str(r["file"]), str(r["channel"]))
        assert ev.vel[key] == (r["v"], r["v_err"]), key
        assert ev.formal[key][1] == r["v_err_formal"]
        assert ev.scatter[key][0] == r["nblocks"]
        assert ev.scatter[key][1] == r["chi2r_blocks"] or (
            np.isnan(ev.scatter[key][1]) and np.isnan(r["chi2r_blocks"])
        )
        assert (key in ev.gated) == bool(r["gated"])
    return ev


def _fast(cfg):
    cfg["model"].update(lsf=dict(model="gaussian", illumination="none"), star=dict(mode="fixed"))
    cfg["model"]["wavelength"]["base"] = "pipeline"
    cfg["solver"]["sweeps"] = 1
    return cfg


def test_recompute_exposure_velocities_with_other_gates(tmp_path):
    import dataclasses

    from specfast.doppler.engine import recompute_exposure_velocities

    cfg, _, _ = _world(tmp_path, n_exp=4)
    cfg = _fast(cfg)
    out = run(parse_run_config(cfg))
    rc = parse_run_config(cfg)
    ev = _assert_recomputed(out, rc)
    assert not ev.gated
    # a tight error gate (any velocity above 0.5 x median error) gates some
    tight = dataclasses.replace(
        rc, solver=dataclasses.replace(rc.solver, channel_max_err_factor=0.5)
    )
    ev2 = recompute_exposure_velocities(out, tight)
    assert ev2.gated and all("error" in why for why in ev2.gated.values())
    assert ev2.vel == ev.vel
    # a frac_rms cut that no block passes fails like the run would
    none = dataclasses.replace(rc, solver=dataclasses.replace(rc.solver, template_max_frac_rms=0.0))
    with pytest.raises(RuntimeError):
        recompute_exposure_velocities(out, none)


def test_exclude_nm_masks_pixels_and_drops_covered_blocks(tmp_path):
    cfg, _, _ = _world(tmp_path, n_exp=3)
    cfg = _fast(cfg)
    ref = run(parse_run_config(dict(cfg, output=str(tmp_path / "ref"))))
    band = dict(cfg, output=str(tmp_path / "band"))
    band["model"] = dict(cfg["model"], exclude_nm=[[549.8, 550.2]])
    out = run(parse_run_config(band))
    a, b = Table.read(ref / "blocks.fits"), Table.read(out / "blocks.fits")
    assert len(a) == len(b) == 6
    # a 0.4 nm band near the order centre: fewer data points in every block
    assert np.all(np.asarray(b["ndata"]) < np.asarray(a["ndata"]))
    assert np.all(np.asarray(a["ndata"]) - np.asarray(b["ndata"]) < 0.5 * np.asarray(a["ndata"]))
    # a band over the whole order leaves no block, and says so
    cover = dict(cfg, output=str(tmp_path / "cover"))
    cover["model"] = dict(cfg["model"], exclude_nm=[[500.0, 600.0]])
    with pytest.raises(RuntimeError, match=r"built 0 blocks; build log: excluded_band \d+"):
        run(parse_run_config(cover))
    for bad in ([[595.8, 579.7]], [[579.7]], [[0.0, 10.0]]):
        c = dict(cfg, model=dict(cfg["model"], exclude_nm=bad))
        with pytest.raises(ConfigError, match="exclude_nm"):
            parse_run_config(c)


def test_runaway_block_is_not_converged():
    # the fitter reports "converged" when no step lowers chi2, also for a
    # velocity that has left the template grid (model flat in v, error zero
    # or enormous); the engine does not count such a block as converged
    from specfast.doppler.engine import _velocity_informative

    assert _velocity_informative(-12_345.0, 3.2)
    assert not _velocity_informative(1.3e16, 0.0)  # off the grid, no information
    assert not _velocity_informative(1.7e8, 6e14)  # error beyond c
    assert not _velocity_informative(-5e4, 6e13)  # sane v, but degenerate
    assert not _velocity_informative(float("nan"), 1.0)
    assert not _velocity_informative(10.0, float("inf"))


def test_fit_map_calibrates_the_lsf_from_featureless_targets(tmp_path):
    from specfast.doppler.calib import LsfMap, lsf_map_from_blocks

    cfg, _, _ = _multi_world(tmp_path, n_exp=4, err_scale=0.0)
    # start from a map 13% too wide; the true widths are 1.5 / 1.6 km/s
    wrong = tmp_path / "cal" / "lsfmap_wrong.npz"
    z = dict(np.load(tmp_path / "cal" / "lsfmap.npz"))
    z["s0_kms"] = np.array([1.7, 1.8])
    np.savez(wrong, **z)
    cfg["calibrations"] = dict(cfg["calibrations"], lsf_map=str(wrong))
    cfg["model"] = dict(
        cfg["model"],
        lsf=dict(model="gauss_hermite", illumination="none", fit_map=True),
        iodine=dict(learned_correction=False),
    )
    cfg["solver"] = dict(cfg["solver"], sweeps=2)
    out = run(parse_run_config(cfg))
    t = Table.read(out / "blocks.fits")
    s0 = np.asarray(t["lsf_params"], float)[:, 0]
    flat = np.asarray(t["target"]) == "B"
    for ch, truth, start in (("A", 1500.0, 1700.0), ("B", 1600.0, 1800.0)):
        c = np.asarray(t["channel"]) == ch
        # featureless blocks: fitted to the truth; stellar blocks: held
        # (not recorded)
        assert np.all(np.abs(s0[flat & c] / truth - 1) < 0.02), s0[flat & c]
        assert np.all(np.isnan(s0[~flat & c]))
        assert start > truth
    res = lsf_map_from_blocks(out / "blocks.fits", tmp_path / "lsfmap_fit.npz")
    m = LsfMap(tmp_path / "lsfmap_fit.npz")
    assert m.get(60000.0, "A", 0)[0] == pytest.approx(1500.0, rel=0.02)
    assert m.get(60000.0, "B", 0)[0] == pytest.approx(1600.0, rel=0.02)
    assert all(n > 0 for _, n in res.values())
    # the featureless target has no template: no separability rows
    sep = Table.read(out / "separability.tsv", format="ascii.tab")
    assert "B" not in set(np.asarray(sep["star"]).astype(str))


def test_illumination_init_sets_start_and_cycles():
    from specfast.doppler.engine import _illum_init
    from specfast.doppler.runconfig import LsfModel

    assert np.array_equal(_illum_init(LsfModel(), 3), np.zeros(3))
    m = LsfModel(illumination="hermite", illumination_init=(0.1, -0.2))
    assert np.allclose(_illum_init(m, 5), [0.1, -0.2, 0.1, -0.2, 0.1])


def test_illumination_hold_keeps_held_coefficients_at_init():
    from types import SimpleNamespace

    from specfast.doppler.engine import _shared_update
    from specfast.doppler.runconfig import LsfModel

    lsf = LsfModel(
        illumination="hermite",
        hierarchical=False,
        illumination_init=(0.0, 0.02, 0.0),
        illumination_hold=(1,),
        illumination_max_step=1.0,
    )
    cfg = SimpleNamespace(model=SimpleNamespace(lsf=lsf))
    shared = {"illum": {}}
    H = np.diag([4.0, 4.0, 4.0]) + 0.5
    schur = {"illum": {("f1", 0): (H, np.array([1.0, 1.0, 1.0]))}}
    _shared_update(cfg, shared, schur, {"f1": 0}, {})
    phi = shared["illum"][("f1", 0)]
    assert phi[1] == 0.02
    A = H[np.ix_([0, 2], [0, 2])]
    assert np.allclose(phi[[0, 2]], np.linalg.solve(A, [1.0, 1.0]))


def _per_order_case(tau_order, per_order=(0, 2)):
    from types import SimpleNamespace

    from specfast.doppler.runconfig import LsfModel

    lsf = LsfModel(
        illumination="hermite",
        hierarchical=False,
        illumination_per_order=per_order,
        tau_order_init=tau_order,
        illumination_max_step=10.0,
    )
    cfg = SimpleNamespace(model=SimpleNamespace(lsf=lsf))
    rng = np.random.default_rng(3)
    Ho, go = [], []
    for _ in range(3):
        a = rng.normal(size=(3, 3))
        Ho.append(a @ a.T + 3 * np.eye(3))
        go.append(rng.normal(size=3))
    schur = {
        "illum": {("f1", 0): (sum(Ho), sum(go))},
        "illum_o": {("f1", 0, o): (Ho[o], go[o]) for o in range(3)},
    }
    return cfg, schur, Ho, go


def test_illumination_per_order_joint_step_matches_direct_solve():
    from specfast.doppler.engine import _shared_update

    cfg, schur, Ho, go = _per_order_case(0.5)
    shared = {"illum": {}}
    _shared_update(cfg, shared, schur, {"f1": 0}, {})
    phi = shared["illum"][("f1", 0)]
    dl = np.array([shared["illum_order"][("f1", 0, o)] for o in range(3)])
    assert np.all(dl[:, 1] == 0.0)
    # direct: minimise sum_o chi2_o(phi + delta_o) + |delta_o[S]|^2 / tau^2
    S = [0, 2]
    n, m = 3, 2
    N = n + 3 * m
    A, b = np.zeros((N, N)), np.zeros(N)
    for o in range(3):
        E = np.zeros((n, N))
        E[:, :n] = np.eye(n)
        for j, s in enumerate(S):
            E[s, n + o * m + j] = 1.0
        A += E.T @ Ho[o] @ E
        b += E.T @ go[o]
    A[n:, n:] += np.eye(3 * m) / 0.5**2
    x = np.linalg.solve(A, b)
    assert np.allclose(phi, x[:n])
    assert np.allclose(dl[:, S].ravel(), x[n:])


def test_illumination_per_order_tight_prior_reduces_to_common_kernel():
    from specfast.doppler.engine import _shared_update

    cfg, schur, Ho, go = _per_order_case(1e-6)
    shared = {"illum": {}}
    _shared_update(cfg, shared, schur, {"f1": 0}, {})
    assert np.allclose(shared["illum"][("f1", 0)], np.linalg.solve(sum(Ho), sum(go)), atol=1e-6)
    assert max(np.abs(v).max() for v in shared["illum_order"].values()) < 1e-5


def test_illumination_order_em_centres_means_over_orders():
    from specfast.doppler.engine import _illum_order_em
    from specfast.doppler.runconfig import LsfModel

    lsf = LsfModel(illumination="hermite", illumination_per_order=(0,))
    store = {
        (f, 0, o): np.array([0.1 * o + 0.01 * k, 0.0])
        for k, f in enumerate(["a", "b", "c"])
        for o in range(4)
    }
    oh = {}
    tau = _illum_order_em({"illum_order": store}, oh, lsf)
    nu = np.array([oh["nu"][(0, o)][0] for o in range(4)])
    assert abs(nu.sum()) < 1e-12
    assert np.allclose(np.diff(nu), 0.1)
    assert tau[0] > 0.1


def test_engine_chunks_with_local_wavelength_recover_velocities(tmp_path):
    """Chunk mode (``blocks.local_wavelength``): sub-blocks each fit their
    own wavelength offset and dispersion against the gas cell; the
    exposure velocities stay close to the photon limit."""
    cfg, v_true, zb = _world(tmp_path)
    cfg["model"]["blocks"] = dict(split=3, local_wavelength=True)
    cfg["model"]["wavelength"].update(degree=1, fit_perturbation=True)
    out = run(parse_run_config(cfg))
    t = Table.read(out / "blocks.fits")
    assert len(t) == 2 * 3 * len(v_true)
    e = Table.read(out / "exposures.fits")
    for ch in ("A", "B"):
        s = e[e["channel"] == ch]
        s.sort("file")
        v = np.asarray(s["v"], float)
        err = np.asarray(s["v_err"], float)
        resid = v - v_true - np.mean(v - v_true)
        assert np.std(resid) < 2.5 * np.median(err), (ch, resid, np.median(err))
    _assert_recomputed(out, cfg)


def test_local_wavelength_needs_a_low_degree(tmp_path):
    from specfast.config import ConfigError

    cfg, _, _ = _world(tmp_path)
    cfg["model"]["blocks"] = dict(split=3, local_wavelength=True)
    cfg["model"]["wavelength"].update(degree=4, fit_perturbation=True)
    with pytest.raises(ConfigError, match="degree <= 2"):
        parse_run_config(cfg)


def test_name_filter_warns_on_near_misses(tmp_path):
    """A name filter that misses differently punctuated names of the same
    target (e.g. "HD_217014" for "HD217014") warns, and a filter that
    matches nothing warns; the frames returned are the literal matches."""
    import types
    import warnings as W

    from specfast.doppler.engine import _frame_names

    for n in ("HD217014.0001", "HD217014.0002", "HD_217014.0003", "hd-217014.0004", "HD9407.0005"):
        (tmp_path / f"{n}.proc.fits").write_text("")
    inp = types.SimpleNamespace(manifest=None, directory=str(tmp_path), suffix=".proc.fits")
    cfg = types.SimpleNamespace(inputs=inp)
    star = types.SimpleNamespace(name="51 Peg")
    tg = types.SimpleNamespace(name_contains="HD217014", frame_list=None, star=star)
    log: list = []
    with W.catch_warnings(record=True) as rec:
        W.simplefilter("always")
        out = _frame_names(cfg, log, tg)
    assert [n for n, _ in out] == ["HD217014.0001", "HD217014.0002"]
    assert any("misses 2 frame(s)" in str(r.message) for r in rec)
    assert ("", "", "", "name_near_miss", "51 Peg: 2") in log
    # literal filter matching everything it should: no warning
    tg2 = types.SimpleNamespace(name_contains="HD9407", frame_list=None, star=star)
    with W.catch_warnings(record=True) as rec:
        W.simplefilter("always")
        assert len(_frame_names(cfg, [], tg2)) == 1
    assert not rec


def test_frames_match_targets_by_header_coordinates():
    """Frames go to the target their header points at (proper motion
    applied), per telescope channel; names only narrow the candidates."""
    import types

    from astropy.io import fits

    from specfast.doppler.engine import _match_target
    from specfast.doppler.runconfig import StarConfig

    tau = StarConfig(
        name="HD 10700",
        ra_deg=26.017014,
        dec_deg=-15.937479,
        pmra_masyr=-1729.726,
        pmdec_masyr=855.493,
        epoch_jyear=2015.5,
    )
    other = StarConfig(name="HD 9407", ra_deg=23.6, dec_deg=68.7)
    targets = [types.SimpleNamespace(star=tau), types.SimpleNamespace(star=other)]
    # single-keyword (HIRES-style) pointing, 2019: tau Ceti has moved ~7"
    hk1 = types.SimpleNamespace(target_ra=("RA",), target_dec=("DEC",))
    h = fits.Header({"RA": "01:44:01.34", "DEC": "-15:55:56.7"})
    log: list = []
    assert _match_target(h, hk1, ("S",), targets, [0, 1], 2019.9, 60.0, "f1", log) == (0, ())
    # pointing far from every target: no frame
    h2 = fits.Header({"RA": "05:00:00", "DEC": "+10:00:00"})
    assert _match_target(h2, hk1, ("S",), targets, [0, 1], 2019.9, 60.0, "f2", log)[0] is None
    assert log[-1][3] == "no_target"
    # per-telescope keywords: T2 on another target is skipped
    hk4 = types.SimpleNamespace(target_ra=("TARGRA{t}",), target_dec=("TARGDEC{t}",))
    h4 = fits.Header(
        {
            "TARGRA1": "01:44:04.1",
            "TARGDEC1": "-15:56:15",
            "TARGRA2": "01:34:24",
            "TARGDEC2": "+68:42:00",
            "TARGRA3": "01:44:04.1",
            "TARGDEC3": "-15:56:15",
        }
    )
    ti, skip = _match_target(
        h4, hk4, ("T1", "T2", "T3", "T4"), targets, [0, 1], 2017.0, 60.0, "f3", log
    )
    assert (ti, skip) == (0, ("T2",))
    # no header coordinates: the one eligible target by name, else none
    h5 = fits.Header({})
    assert _match_target(h5, hk1, ("S",), targets, [1], 2019.9, 60.0, "f4", log) == (1, ())
    assert _match_target(h5, hk1, ("S",), targets, [0, 1], 2019.9, 60.0, "f5", log)[0] is None


def test_object_name_fallback_and_pointing_offsets():
    """Without header coordinates the object name decides (punctuation and
    case ignored; a bare catalogue number names its star); a frame named for
    a target but pointed elsewhere is left out and logged."""
    import types

    from astropy.io import fits

    from specfast.doppler.engine import _match_target
    from specfast.doppler.runconfig import StarConfig

    tau = StarConfig(name="HD 10700", ra_deg=26.017014, dec_deg=-15.937479)
    eps = StarConfig(name="HD 22049", ra_deg=53.2327, dec_deg=-9.4583)
    tg = [types.SimpleNamespace(star=tau), types.SimpleNamespace(star=eps)]
    hk = types.SimpleNamespace(target_ra=("RA",), target_dec=("DEC",))
    log: list = []
    h = fits.Header({"OBJECT": "HD_10700"})
    assert _match_target(h, hk, ("S",), tg, [0, 1], 2026.9, 60.0, "a", log) == (0, ())
    h = fits.Header({"TARGNAME": "22049"})
    assert _match_target(h, hk, ("S",), tg, [0, 1], 2026.9, 60.0, "b", log) == (1, ())
    h = fits.Header({"OBJECT": "HD 10700", "RA": "01:44:10.0", "DEC": "-15:56:14.9"})
    assert _match_target(h, hk, ("S",), tg, [0, 1], 2000.0, 60.0, "c", log)[0] is None
    assert log[-1][3:] == ("pointing_offset", "HD 10700")


def test_warm_illumination_of_another_shape_is_dropped(tmp_path):
    # a warm state saved with another illumination kernel (e.g. a trend
    # toggled: 2 -> 4 coefficients) or with per-order offsets that this run
    # no longer fits: the misfitting terms are dropped and logged, not
    # broadcast into the new kernel
    from types import SimpleNamespace

    from specfast.doppler.engine import _check_warm_illumination

    def cfg(per_order):
        return SimpleNamespace(
            model=SimpleNamespace(lsf=SimpleNamespace(illumination_per_order=per_order))
        )

    def state():
        shared = {
            "illum": {("a", "S"): np.zeros(2), ("b", "S"): np.zeros(4)},
            "illum_var": {("a", "S"): np.ones(2)},
            "illum_order": {("a", "S", 3): np.zeros(2)},
            "illum_order_var": {("a", "S", 3): np.ones(2)},
        }
        hyper = {("S", 0): (np.zeros(2), np.ones(2)), "_order": {"nu": {}, "tau": {}}}
        return shared, hyper

    (tmp_path / "out").mkdir()
    out, log = tmp_path / "out", []
    shared, hyper = state()
    n = _check_warm_illumination(cfg([3]), shared, hyper, {0, 4}, out, log)
    assert list(shared["illum"]) == [("b", "S")]
    assert not shared["illum_var"] and not shared["illum_order"]
    assert set(hyper) == {"_order"} and n == 5
    assert log[-1][3] == "warm_start_illum_reset"
    # per-order offsets switched off: all of them go, kernels of the right size stay
    shared, hyper = state()
    n = _check_warm_illumination(cfg(None), shared, hyper, {2}, out, log)
    assert "illum_order" not in shared and "illum_order_var" not in shared
    assert "_order" not in hyper and len(shared["illum"]) == 1 and n == 4
    # nothing to drop: no message
    shared, hyper = state()
    log.clear()
    shared["illum"].pop(("b", "S"))
    assert _check_warm_illumination(cfg([3]), shared, hyper, {2}, out, log) == 0 and not log


def test_coordinate_match_is_opt_in_and_fails_loudly(tmp_path):
    # inputs.match defaults to name (the behaviour before coordinate
    # matching); with coordinates and every pointing far from the target
    # (e.g. header coordinates of date, not J2000), the run stops with the
    # reasons instead of fitting nothing
    from specfast.doppler.engine import list_frames

    cfg, _, _ = _world(tmp_path, n_exp=4)
    rc = parse_run_config(cfg)
    assert rc.inputs.match == "name"
    ins_path = tmp_path / "synth.yaml"
    ins_path.write_text(
        ins_path.read_text().replace(
            "header:\n", "header:\n  target_ra: [RA]\n  target_dec: [DEC]\n"
        )
    )
    for p in sorted((tmp_path / "data").glob("*.proc.fits")):
        with fits.open(p, mode="update") as hl:
            hl[0].header.update(RA="05:00:00", DEC="+10:00:00")
    ins = load_instrument(ins_path)
    assert len(list_frames(rc, ins, [])) == 4  # by name: unaffected
    cfg["inputs"] = {**cfg.get("inputs", {}), "match": "coordinates"}
    with pytest.raises(ValueError, match="no frame points within 60 arcsec.*no_target 4"):
        list_frames(parse_run_config(cfg), ins, [])


def test_chunk_outliers_leave_one_out():
    # a chunk's zero point is compared with its group's median: one astray
    # chunk out of four (or three) is cut, its neighbours are not; two
    # chunks that disagree are both kept (no way to tell which is off)
    from specfast.doppler.engine import _chunk_outliers

    off = {1000: (0.0, 1.0), 1001: (1.0, 1.0), 1002: (-1.0, 1.0), 1003: (400.0, 1.0)}
    assert _chunk_outliers(off, 100.0) == {1003}
    assert _chunk_outliers({2000: (0.0, 1.0), 2001: (400.0, 1.0)}, 100.0) == set()
    assert _chunk_outliers({**off, 2000: (5.0, 1.0)}, 100.0) == {1003}
    three = {1000: (0.0, 1.0), 1001: (1.0, 1.0), 1003: (400.0, 1.0)}
    assert _chunk_outliers(three, 100.0) == {1003}


def _chunked(cfg, split, out):
    c = dict(cfg, output=str(out))
    c["model"] = dict(cfg["model"], blocks=dict(split=split, local_wavelength=True))
    c["model"]["wavelength"] = dict(cfg["model"]["wavelength"], degree=1, fit_perturbation=True)
    return c


def test_warm_start_across_a_chunk_geometry_change(tmp_path):
    # a state saved at split 3 and read at split 2: keys (frame, ch, 0..1)
    # exist in both but name other pixel ranges; those blocks start cold
    # (searched) instead of taking another range's coefficients
    cfg, v_true, _ = _world(tmp_path, n_exp=4)
    cfg["solver"] = dict(cfg["solver"], sweeps=2)
    first = run(parse_run_config(_chunked(cfg, 3, tmp_path / "s3")))
    second = _chunked(cfg, 2, tmp_path / "s2")
    second["solver"] = dict(cfg["solver"], warm_start=str(first / "state.pkl"))
    out = run(parse_run_config(second))
    log = (out / "progress.log").read_text()
    assert "16 blocks' saved state covers another pixel range" in log
    assert "warm start: 16 blocks without saved state" in log
    # the same geometry warm-starts as before
    third = _chunked(cfg, 3, tmp_path / "s3b")
    third["solver"] = dict(cfg["solver"], warm_start=str(first / "state.pkl"))
    log = (run(parse_run_config(third)) / "progress.log").read_text()
    assert "another pixel range" not in log and "warm start: 0 blocks" in log


def test_simulated_flux_of_another_block_length_is_dropped(tmp_path):
    # simulated.npz written for whole traces, refit in chunks: sub-block 0
    # shares the trace's first pixel (same key) but not its length, so it
    # is dropped with a reason rather than fitted with whole-trace data
    cfg, _, _ = _world(tmp_path, n_exp=3)
    cfg["solver"] = dict(cfg["solver"], sweeps=1)
    first = run(parse_run_config(dict(cfg, output=str(tmp_path / "first"))))
    warm = dict(cfg["solver"], warm_start=str(first / "state.pkl"))
    sim = run(
        parse_run_config(
            dict(
                cfg,
                output=str(tmp_path / "sim"),
                solver=dict(warm, simulate=True, simulate_noise=False),
            )
        )
    )
    refit = _chunked(cfg, 2, tmp_path / "refit")
    refit["inputs"] = dict(cfg["inputs"], simulated_flux=str(sim / "simulated.npz"))
    with pytest.raises(RuntimeError, match="built 0 blocks.*simulated_flux_length 6"):
        run(parse_run_config(refit))


def test_chunks_from_a_trace_state_of_another_buffer(tmp_path):
    # a whole-trace state fitted with a pipeline polynomial (absolute
    # coefficients in the coordinate of the trace's window), read in chunks
    # by a run with a wider buffer: the chunk starts must evaluate the
    # trace's coefficients in the window they were fitted in (its saved
    # span; for a state saved before spans, warm_start_buffer_angstrom),
    # not in this run's narrower one
    import pickle

    cfg, _, _ = _world(tmp_path, n_exp=4, true_wave=True)
    cfg["model"]["wavelength"] = dict(
        cfg["model"]["wavelength"], base="pipeline", pipeline_table=False, degree=3
    )
    cfg["solver"] = dict(cfg["solver"], sweeps=2)
    first = run(parse_run_config(dict(cfg, output=str(tmp_path / "trace"))))
    st = pickle.loads((first / "state.pkl").read_bytes())
    legacy = {**st, "workers": {o: {k: v for k, v in d.items() if k != "spans"}
                                for o, d in st["workers"].items()}}  # fmt: skip
    (tmp_path / "legacy.pkl").write_bytes(pickle.dumps(legacy))

    def chunked(name, warm, **solver):
        c = _chunked(cfg, 2, tmp_path / name)
        c["model"]["wavelength"] = dict(cfg["model"]["wavelength"], degree=1, fit_perturbation=True)
        c["model"]["buffer_angstrom"] = 3.0
        c["solver"] = dict(
            cfg["solver"], warm_start=str(warm), warm_start_wavelength="keep", sweeps=1, **solver
        )
        try:
            run(parse_run_config(c))
        except RuntimeError as exc:
            assert "no block passed the fit gates" in str(exc)
            return None, (tmp_path / name / "progress.log").read_text()
        e = Table.read(tmp_path / name / "exposures.fits")
        return np.asarray(e["v"], float), (tmp_path / name / "progress.log").read_text()

    v_span, log_span = chunked("span", first / "state.pkl")
    v_knob, log_knob = chunked("knob", tmp_path / "legacy.pkl", warm_start_buffer_angstrom=1.0)
    v_leg, log_leg = chunked("legacy", tmp_path / "legacy.pkl")
    assert "without trace windows" not in log_span + log_knob
    # the saved span and the stated buffer give the same windows, hence the
    # same starts and fits, and the fit holds (the old window fails the gates)
    assert v_span is not None and np.all(np.isfinite(v_span))
    assert np.allclose(v_span, v_knob, rtol=0, atol=1e-6)
    # neither: this run's window is assumed, which is wrong here (the old
    # behaviour), and the run says so
    assert "start from a state saved without trace windows" in log_leg
    assert "set solver.warm_start_buffer_angstrom" in log_leg


def test_warm_keep_resets_across_a_change_of_base_curve(tmp_path):
    """``keep`` reuses the coefficients only when the degree differs: a
    pipeline state saved before the stored-table base (inferred
    pipeline_table false, an absolute polynomial) must not be applied as a
    perturbation of the table."""
    from specfast.doppler.engine import _check_warm_wavelength

    cfg, _, _ = _world(tmp_path)
    cfg["model"] = dict(cfg["model"], wavelength=dict(distortion=False, base="pipeline"))
    cfg["solver"] = dict(cfg["solver"], warm_start_wavelength="keep")
    rc = parse_run_config(cfg)
    assert rc.model.wavelength.pipeline_table
    old = dict(base="pipeline", degree=2, distortion=False, static_table=False)
    log = []
    assert _check_warm_wavelength(rc, {"wavelength_model": old}, tmp_path, log)
    assert "keep is unsafe across pipeline_table" in (tmp_path / "progress.log").read_text()
    assert log and log[0][3] == "warm_start_wavelength_reset"
    # a degree change alone is kept
    log = []
    deg = dict(old, degree=3, pipeline_table=True)
    assert not _check_warm_wavelength(rc, {"wavelength_model": deg}, tmp_path, log)
    assert not log
    # distortion shifts the pixel coordinate under the coefficients: reset
    dis = dict(old, distortion=True, pipeline_table=True)
    assert _check_warm_wavelength(rc, {"wavelength_model": dis}, tmp_path, log)
    assert "keep is unsafe across distortion" in (tmp_path / "progress.log").read_text()


def test_assumed_gas_cell_state_is_checked_against_the_spectrum(tmp_path):
    """A frame whose cell state is only assumed (``I2FIXED`` with ``I2POSAS``
    unknown, as robofast writes while the stage is not driven) is fitted, and
    its channels are gated when the fitted iodine strength says the cell was
    out; measured states are untouched, and a measured "out" still drops the
    frame."""
    n = 8
    cards = [{"I2POSAS": "in"} for _ in range(n)]
    for e in (2, 5):
        cards[e] = {"I2POSAS": "UNKNOWN", "I2FIXED": "in"}  # assumed, cell really in
    # assumed in, but the spectrum's iodine is weak (a cell out of the beam
    # fits k ~ 0 or not at all; 0.2 keeps the fit converging, so the check
    # itself is what gates it)
    cards[6] = {"I2POSAS": "UNKNOWN", "I2FIXED": "in"}
    cards[7] = {"I2POSAS": "out"}  # measured out: never fitted
    k = np.ones(n)
    k[6] = 0.2
    cfg, v_true, zb = _world(tmp_path, n_exp=n, iodine_k=k, cards=cards)
    cfg["model"].update(lsf=dict(model="gaussian", illumination="none"), star=dict(mode="fixed"))
    cfg["model"]["wavelength"]["base"] = "pipeline"
    cfg["solver"]["sweeps"] = 1
    out = run(parse_run_config(cfg))
    log = (out / "progress.log").read_text()
    assert "WARNING 3 frame(s) with an assumed" in log
    t = Table.read(out / "exposures.fits")
    files = sorted(set(t["file"]))
    assert len(files) == n - 1  # the measured "out" frame is not fitted
    assumed = {str(f) for f in t["file"][np.asarray(t["gas_cell_assumed"], bool)]}
    assert len(assumed) == 3
    gated = {str(f) for f in t["file"][np.asarray(t["gated"], bool)]}
    out_frame = files[6]
    assert out_frame in assumed and out_frame in gated
    assert not (gated & (assumed - {out_frame}))
    conv = json.loads((out / "convergence.json").read_text())
    assert conv["sweeps"][-1]["iodine_check_gated"] == 2  # both channels
    ev = _assert_recomputed(out, cfg)
    assert {k[0] for k in ev.iodine_gated} == {out_frame}


def test_gas_cell_state_prefers_measured_keywords():
    from specfast.converters.kiwispec_proc import gas_cell_state
    from specfast.instrument import HeaderKeywords

    hk = HeaderKeywords(gas_cell_state=("I2POSAS",), gas_cell_state_assumed=("I2FIXED",))
    assert gas_cell_state({"I2POSAS": "out", "I2FIXED": "in"}, hk) == ("out", False)
    assert gas_cell_state({"I2POSAS": "UNKNOWN", "I2FIXED": "in"}, hk) == ("in", True)
    assert gas_cell_state({"I2POSAS": "UNKNOWN"}, hk) == (None, False)
    assert gas_cell_state({}, HeaderKeywords(gas_cell_state=("I2POSAS",))) == (None, False)


def test_iodine_check_gates_only_assumed_frames_with_weak_iodine():
    from specfast.doppler.engine import iodine_check

    key = [("a", "A"), ("a", "A"), ("b", "A"), ("c", "A"), ("d", "A")]
    bl = {"key": key, "k": np.array([0.1, 0.2, 0.1, 1.0, np.nan])}
    ok = np.ones(5, bool)
    bad = iodine_check(bl, ok, {"a", "c", "d"}, 0.5)
    assert set(bad) == {("a", "A"), ("d", "A")}  # "b" is measured, "c" passes
    assert "0.15 < 0.5" in bad[("a", "A")]
    assert iodine_check(bl, ok, {"a"}, 0.0) == {}
    assert iodine_check(bl, ok, set(), 0.5) == {}


@pytest.mark.parametrize("static", [False, True])
def test_engine_measures_a_blended_companion(tmp_path, static):
    """Multi-star phase 1: star A and a companion carrying 30% of the light,
    8 km/s apart and moving in anti-phase. ``v`` stays A's velocity; ``v2``
    is the companion's. A static companion is held at its start value."""
    k2 = 0.0 if static else 60.0
    cfg, v_true, zb, v2_true = _world(tmp_path, companion=(0.3, -8000.0, k2))
    cal = tmp_path / "cal"
    cfg["model"].update(lsf=dict(model="gaussian", illumination="none"))
    cfg["model"]["wavelength"]["base"] = "pipeline"
    cfg["model"].pop("star")
    cfg["solver"]["sweeps"] = 1
    comp = dict(
        template=str(cal / "companion.npz"),
        fraction=0.3,
        rv_kms=float(v2_true[0]) / 1e3,
        static=static,
    )
    cfg["targets"] = [
        dict(star=STAR, template=str(cal / "template.npz"), mode="fixed", companion=comp)
    ]
    out = run(parse_run_config(cfg))
    roles = {
        r["role"]: r["sha256"]
        for r in json.loads((out / "provenance.json").read_text())["provenance"]["inputs"]
    }
    assert roles["companion_template_S"] == sha256_file(cal / "companion.npz")
    t = Table.read(out / "blocks.fits")
    e = Table.read(out / "exposures.fits")
    assert {"v2", "v2_err", "f", "f_err"} <= set(t.colnames)
    assert {"v2", "v2_err", "f"} <= set(e.colnames)
    for ch in ("A", "B"):
        s = t[t["channel"] == ch]
        s.sort("file")
        v, err = np.asarray(s["v"], float), np.asarray(s["v_err"], float)
        resid = v - v_true - np.mean(v - v_true)
        assert np.std(resid) < 2.5 * np.median(err), (ch, resid, np.median(err))
        v2, err2 = np.asarray(s["v2"], float), np.asarray(s["v2_err"], float)
        if static:
            assert np.all(v2 == v2_true[0]) and np.all(err2 == 0)
        else:
            # fixed templates: no zero-point freedom, so v2 is absolute
            assert np.all(np.abs(v2 - v2_true) < 4 * err2 + 5.0), (ch, v2 - v2_true, err2)
            assert np.median(err2) > np.median(err)
        assert np.allclose(s["f"], 0.3)


def test_companion_leaving_its_velocity_range_is_flagged(tmp_path):
    """A companion velocity that reaches ``v_range_kms`` (where its cut
    template would turn flat) marks the block not converged and is logged."""
    cfg, v_true, zb, v2_true = _world(tmp_path, companion=(0.3, -8000.0, 60.0))
    cal = tmp_path / "cal"
    cfg["model"].update(lsf=dict(model="gaussian", illumination="none"))
    cfg["model"]["wavelength"]["base"] = "pipeline"
    cfg["model"].pop("star")
    cfg["solver"]["sweeps"] = 1
    v0 = float(v2_true[0])
    comp = dict(
        template=str(cal / "companion.npz"), fraction=0.3, rv_kms=v0 / 1e3, v_range_kms=0.03
    )
    cfg["targets"] = [
        dict(star=STAR, template=str(cal / "template.npz"), mode="fixed", companion=comp)
    ]
    out = run(parse_run_config(cfg))
    t = Table.read(out / "blocks.fits")
    t.sort(["channel", "file"])
    off = np.abs(np.tile(v2_true, 2) - v0)
    conv = np.asarray(t["converged"], bool)
    assert not conv[off > 45.0].any()  # well outside the 30 m/s range
    assert conv[off < 15.0].all()  # well inside
    log = (out / "log.tsv").read_text()
    assert log.count("companion_v_range") >= int(np.sum(off > 45.0))


def _midpoint_world(tmp_path):
    """Four synthetic frames on an instrument that names a seconds-after-open
    midpoint (MIDSEC) and a JD (UTC) one (FLUXMID): one of each, one out of
    the exposure, one UNKNOWN."""
    from astropy.time import Time

    cfg, _, _ = _world(tmp_path, n_exp=4)
    ins_path = tmp_path / "synth.yaml"
    ins_path.write_text(
        ins_path.read_text().replace(
            "header:\n",
            "header:\n  midpoint_offset_s: [MIDSEC]\n  midpoint_jd_utc: [FLUXMID]\n",
        )
    )
    files = sorted((tmp_path / "data").glob("*.proc.fits"))
    opens = []
    for i, p in enumerate(files):
        with fits.open(p, mode="update") as hl:
            h = hl[0].header
            t0 = Time(h["DATE-OBS"], scale="utc")
            opens.append(float(t0.mjd))
            if i == 0:
                h["MIDSEC"] = 10.0
            elif i == 1:
                h["FLUXMID"] = float(t0.jd) + 20.0 / 86400.0
            elif i == 2:
                h["FLUXMID"] = float(t0.jd) + (h["EXPTIME"] + 100.0) / 86400.0
            else:
                h["FLUXMID"] = "UNKNOWN"
    return cfg, load_instrument(ins_path), opens


def test_flux_weighted_midpoint_from_the_header(tmp_path):
    # the default takes the header's flux-weighted midpoint where it lies in
    # the exposure, falls back to the geometric one (counted in the log), and
    # the provisional barycentric correction follows the time used
    from specfast.doppler.engine import list_frames

    cfg, ins, opens = _midpoint_world(tmp_path)
    log: list = []
    fr = list_frames(parse_run_config(cfg), ins, log)
    assert [f.t_source for f in fr] == ["flux_weighted", "flux_weighted", "geometric", "geometric"]
    for f, t0, mid in zip(fr, opens, (10.0, 20.0, 150.0, 150.0), strict=True):
        assert f.mjd_mid == pytest.approx(t0 + mid / 86400.0, abs=2e-9)
    row = [r for r in log if r[3] == "midpoint_geometric"]
    assert len(row) == 1 and row[0][4].startswith("2 of 4 frames")
    from specfast.doppler.runconfig import StarConfig

    want = provisional_z_bary(np.array([f.mjd_mid for f in fr]), StarConfig(**STAR), ins.site)
    assert [f.z_bary for f in fr] == pytest.approx(list(want), abs=1e-15)
    # geometric: every frame at shutter open + exptime / 2, nothing logged
    cfg["inputs"]["midpoint"] = "geometric"
    log = []
    fr = list_frames(parse_run_config(cfg), ins, log)
    assert {f.t_source for f in fr} == {"geometric"}
    for f, t0 in zip(fr, opens, strict=True):
        assert f.mjd_mid == pytest.approx(t0 + 150.0 / 86400.0, abs=2e-9)
    assert not [r for r in log if r[3] == "midpoint_geometric"]


def test_midpoint_source_is_written_and_geometric_mode_matches(tmp_path):
    # without any midpoint keyword both modes give identical velocities, and
    # exposures.fits / blocks.fits record where each mid-time came from
    cfg, _, _ = _world(tmp_path, n_exp=4)
    cfg = _fast(cfg)
    out = run(parse_run_config(cfg))
    cfg2 = dict(cfg, output=str(tmp_path / "out_geo"))
    cfg2["inputs"] = dict(cfg["inputs"], midpoint="geometric")
    out2 = run(parse_run_config(cfg2))
    for name in ("exposures.fits", "blocks.fits"):
        a = Table.read(out / name, mask_invalid=False)
        b = Table.read(out2 / name, mask_invalid=False)
        assert set(a["t_source"]) == {"geometric"}
        assert a.colnames == b.colnames
        for c in a.colnames:
            x, y = np.asarray(a[c]), np.asarray(b[c])
            nan = x.dtype.kind == "f"
            assert np.array_equal(x, y, equal_nan=nan), (name, c)
