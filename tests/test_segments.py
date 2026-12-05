"""Segment velocities under segment-scale continuum structure.

A single low-order continuum per block cannot follow continuum shape on the
scale of a projection segment. When that shape changes from exposure to
exposure, the projection's segment velocities absorb it and scatter beyond
their errors, while the whole-block velocity averages most of it away.
Two remedies (DESIGN.md, "Sub-order blocks and segment continua"):

- ``model.blocks.split``: cut each trace into sub-blocks, each with its own
  continuum (and a smaller fine grid);
- ``outputs.segment_continuum``: per-segment continuum terms among the
  projection's nuisances.

The synthetic world here has no gas cell (the wavelength solution is held,
as for a comb-calibrated instrument), the true template held fixed, and a
per-exposure continuum wiggle on the segment scale.
"""

import datetime

import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table
from synth import LAM0, line_spectrum

from specfast.conventions import C_KMS
from specfast.doppler import ExposureContext, ForwardModel, LnGrid
from specfast.doppler.engine import provisional_z_bary, run
from specfast.doppler.library import (
    GaussianLSF,
    OpticsWavelength,
    PolynomialContinuum,
    StarTemplate,
)
from specfast.doppler.runconfig import StarConfig, parse_run_config
from specfast.instrument import load_instrument

INSTRUMENT = """
name: synth_nocell
description: synthetic two-channel test instrument without a gas cell
status: provisional
gas_cell: none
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
"""

STAR = dict(name="S", ra_deg=26.0, dec_deg=-15.9, rv_kms=-10.0)


def wiggle_world(tmp_path, npix=1200, n_exp=24, nseg=4, amp=0.02, period_seg=1.5, seed=21):
    """Synthetic products whose continuum carries, on top of a smooth
    quadratic, a per-exposure wiggle ``amp * sin(2 pi x / P + phi_e)`` with
    period P = ``period_seg`` segment lengths and a random phase per
    exposure (and channel). Returns (run config dict, true velocities)."""
    rng = np.random.default_rng(seed)
    disp = LAM0 * 1.2 / C_KMS
    half = 0.5 * (npix - 1)
    base = np.array([LAM0, disp * half, -0.2])
    lam_lo, lam_hi = LAM0 - disp * half - 2, LAM0 + disp * half + 2
    ln = np.arange(np.log(lam_lo) - 200 / C_KMS, np.log(lam_hi) + 200 / C_KMS, 0.05 / C_KMS)
    nst = int(2.0 * (lam_hi - lam_lo))
    star = 1 - line_spectrum(ln, rng.uniform(ln[0], ln[-1], nst), rng.uniform(0.05, 0.6, nst), 3.0)
    star = np.clip(star, 0.05, None)
    cal = tmp_path / "cal"
    cal.mkdir()
    np.savez(cal / "template.npz", wave_vac=np.exp(ln), flux=star)
    np.savez(
        cal / "sigma.npz",
        channel=np.array(["A", "B"]),
        order=np.array([0, 0]),
        sigma_kms=np.array([1.5, 1.6]),
    )
    ins_path = tmp_path / "synth.yaml"
    ins_path.write_text(INSTRUMENT.replace("NPIXVAL", str(npix)))
    ins = load_instrument(ins_path)
    d0 = datetime.datetime(2019, 1, 1, 6, 0, 0)
    dates = [d0 + datetime.timedelta(days=float(x)) for x in np.linspace(0, 330, n_exp)]
    mjd = np.array([(d - datetime.datetime(1858, 11, 17)).total_seconds() / 86400 for d in dates])
    zb = provisional_z_bary(mjd + 150.0 / 86400, StarConfig(**STAR), ins.site)
    v_true = STAR["rv_kms"] * 1e3 + 30.0 * np.sin(2 * np.pi * np.arange(n_exp) / 3.7)
    grid = LnGrid.covering(lam_lo - 1, lam_hi + 1, 0.25, 60.0)
    data_dir = tmp_path / "data"
    data_dir.mkdir()
    pix = np.arange(npix, dtype=float)
    period = period_seg * npix / nseg
    for e, d in enumerate(dates):
        flux = np.zeros((2, 1, npix))
        ivar = np.zeros((2, 1, npix))
        wave = np.zeros((2, 1, npix))
        for c, s0 in enumerate((1500.0, 1600.0)):
            m = ForwardModel(
                wavelength=OpticsWavelength(degree=2, x_center=half, x_scale=half),
                continuum=PolynomialContinuum.for_pixels(2, npix),
                lsf=GaussianLSF.for_grid(grid, 2500.0),
                factors=(StarTemplate(lnlam=ln, flux=star),),
                grid=grid,
                pixels=pix,
            )
            drift = rng.normal(0, 0.003)
            p = {
                "wavelength": {"coeffs": base + np.array([drift, 0, 0])},
                "continuum": {"coeffs": np.array([2e5, 1e4, -3e4])},
                "lsf": {"sigma": np.array([s0])},
                "star": {"v": np.array([v_true[e]])},
            }
            f = m.evaluate(p, ExposureContext(z_bary=zb[e]))
            f = f * (1.0 + amp * np.sin(2 * np.pi * pix / period + rng.uniform(0, 2 * np.pi)))
            f = f + rng.normal(0, 1, npix) * np.sqrt(f)
            flux[c, 0], ivar[c, 0] = f, 1.0 / f
            wb = base + np.array([drift, 0, 0])
            wave[c, 0] = np.polynomial.polynomial.polyval((pix - half) / half, wb)
        h = fits.PrimaryHDU(flux.astype(np.float32))
        h.header["DATE-OBS"] = d.isoformat(timespec="milliseconds")
        h.header["EXPTIME"] = 300.0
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
        calibrations=dict(template=str(cal / "template.npz"), lsf_sigma=str(cal / "sigma.npz")),
        model=dict(
            buffer_angstrom=1.0,
            wavelength=dict(base="pipeline", fit_perturbation=False, distortion=False),
            lsf=dict(model="gaussian", illumination="none"),
            telluric=dict(model="none"),
            star=dict(mode="fixed"),
        ),
        solver=dict(sweeps=1, processes=2),
        outputs=dict(segments=nseg),
    )
    return cfg, v_true


def segment_scatter(out, v_true, nseg):
    """Per (channel, pixel segment): the reduced chi2 of the segment
    velocities about the truth (a constant offset per segment removed) and
    the excess scatter beyond the errors [m/s]. Works for one block with
    ``nseg`` segments and for ``nseg`` sub-blocks with one segment each.
    Returns (chi2r (nch * nseg,), excess (nch * nseg,), block chi2r)."""
    t = Table.read(out / "blocks.fits")
    nsub = int(t.meta.get("NSUB", 1))
    files = sorted(set(t["file"]))
    chi, exc = [], []
    for ch in sorted(set(t["channel"])):
        s = t[t["channel"] == ch]
        for j in range(nseg):
            if nsub == 1:
                rows = [s[s["file"] == f][0] for f in files]
                v = np.array([r["vseg"][j] for r in rows], float)
                var = np.array([r["vseg_cov"][j * nseg + j] for r in rows], float)
            else:
                k, jj = divmod(j, nseg // nsub)
                m = nseg // nsub
                rows = [s[(s["file"] == f) & (s["sub"] == k)][0] for f in files]
                v = np.array([r["vseg"][jj] for r in rows], float)
                var = np.array([r["vseg_cov"][jj * m + jj] for r in rows], float)
            r = v - v_true
            w = 1 / var
            r = r - np.sum(w * r) / np.sum(w)
            chi.append(float(np.sum(r * r * w) / (len(r) - 1)))
            exc.append(float(np.sqrt(max(np.var(r, ddof=1) - np.mean(var), 0.0))))
    # whole-trace velocities: the exposure velocities
    e = Table.read(out / "exposures.fits")
    cb = []
    for ch in sorted(set(e["channel"])):
        s = e[e["channel"] == ch]
        s.sort("file")
        r = np.asarray(s["v"], float) - v_true
        w = 1 / np.asarray(s["v_err"], float) ** 2
        r = r - np.sum(w * r) / np.sum(w)
        cb.append(float(np.sum(r * r * w) / (len(r) - 1)))
    return np.array(chi), np.array(exc), float(np.mean(cb))


@pytest.fixture(scope="module")
def world(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("wiggle")
    cfg, v_true = wiggle_world(tmp)
    return tmp, cfg, v_true


def _run(world, name, **kw):
    tmp, cfg, v_true = world
    c = dict(cfg, output=str(tmp / name))
    c["model"] = dict(cfg["model"], **kw.get("model", {}))
    c["outputs"] = dict(cfg["outputs"], **kw.get("outputs", {}))
    return run(parse_run_config(c))


def test_default_segments_carry_the_continuum_wiggle(world):
    tmp, cfg, v_true = world
    out = _run(world, "default")
    t = Table.read(out / "blocks.fits")
    assert np.all(np.asarray(t["vseg_flag"]) == 0) and "VSEGFLAG" in t.meta
    chi, exc, cb = segment_scatter(out, v_true, 4)
    assert np.median(chi) > 2.5, chi
    assert cb < np.median(chi)


def test_sub_blocks_remove_the_segment_excess(world):
    tmp, cfg, v_true = world
    out = _run(world, "split", model=dict(blocks=dict(split=4)), outputs=dict(segments=1))
    t = Table.read(out / "blocks.fits")
    assert t.meta["NSUB"] == 4 and len(t) == 4 * 2 * len(v_true)
    assert sorted(set(t["sub"])) == [0, 1, 2, 3]
    chi, exc, cb = segment_scatter(out, v_true, 4)
    assert np.median(chi) < 1.8, chi
    # the exposure velocities combine the sub-blocks
    assert cb < 2.5


def test_segment_continuum_removes_the_segment_excess(world):
    tmp, cfg, v_true = world
    out = _run(world, "segcont", outputs=dict(segment_continuum=2))
    chi, exc, cb = segment_scatter(out, v_true, 4)
    assert np.median(chi) < 1.8, chi


def test_sub_block_config_needs_a_held_wavelength(world):
    from specfast.config import ConfigError

    tmp, cfg, v_true = world
    c = dict(cfg)
    c["model"] = dict(
        cfg["model"],
        blocks=dict(split=2),
        wavelength=dict(base="pipeline", fit_perturbation=True),
    )
    with pytest.raises(ConfigError, match="fit_perturbation"):
        parse_run_config(c)
    c["model"] = dict(cfg["model"], blocks=dict(split=2, max_pixels=500))
    with pytest.raises(ConfigError, match="not both"):
        parse_run_config(c)


def test_sub_blocks_in_infer_mode_from_a_whole_order_state(world):
    """``infer`` with sub-blocks, warm-started from a converged whole-order
    infer run (its template; every sub-block starts cold): the segment
    excess goes and the exposure velocities stay photon limited. A cold
    infer start with sub-blocks converges very slowly (the template's
    shape trades against the sub-block continua) and is warned about."""
    tmp, cfg, v_true = world

    def infer(name, split, sweeps, warm=None):
        c = dict(cfg, output=str(tmp / name))
        c["model"] = dict(cfg["model"], blocks=dict(split=split), star=dict(mode="infer"))
        c["outputs"] = dict(cfg["outputs"], segments=4 // split)
        c["solver"] = dict(cfg["solver"], sweeps=sweeps, warm_start=warm)
        return run(parse_run_config(c))

    whole = infer("infer_whole", 1, 8)
    chi0, _, cb0 = segment_scatter(whole, v_true, 4)
    out = infer("infer_split", 4, 4, warm=str(whole / "state.pkl"))
    prog = (out / "progress.log").read_text()
    assert f"warm start: {8 * len(v_true)} blocks without saved state" in prog
    assert "WARNING infer from a cold start" not in prog
    z = np.load(out / "templates.npz")
    assert len([k for k in z.files if k.endswith("_flux")]) == 1
    chi, _, cb = segment_scatter(out, v_true, 4)
    assert np.median(chi0) > 2.5 and np.median(chi) < 1.8, (chi0, chi)
    assert cb < 1.5 and cb < cb0, (cb, cb0)
    cold = infer("infer_cold", 4, 1)
    assert "WARNING infer from a cold start" in (cold / "progress.log").read_text()
