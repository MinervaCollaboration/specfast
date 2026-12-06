"""Learned terms per group of exposures (``iodine.correction_groups``,
``star.template_groups``) on synthetic products.

Two eras whose true LSFs differ in skew (h3 = 0 in the first, h3 > 0 in
the second, the later and larger one) and an LSF calibration that misses
the second era's skew (it carries h3 = 0 in both): the part of the LSF
asymmetry a calibration does not capture. A correction and templates
learned from all exposures absorb the second era's skew and carry it into
the first, whose LSF is symmetric, biasing its velocities by a different
amount for each star (line content, barycentric curve): a star-differential
era step. Learned per era the first era's terms stay unbiased and the step
goes away.
"""

import datetime

import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table
from synth import LAM0, line_spectrum

from specfast.config import ConfigError
from specfast.conventions import C_KMS
from specfast.doppler import ExposureContext, ForwardModel, LnGrid
from specfast.doppler.engine import exposure_group, provisional_z_bary, run
from specfast.doppler.library import (
    GaussHermiteLSF,
    IodineCell,
    OpticsWavelength,
    PolynomialContinuum,
    StarTemplate,
)
from specfast.doppler.runconfig import StarConfig, parse_run_config
from specfast.instrument import load_instrument

NPIX = 700
BREAK = datetime.date(2019, 4, 20)

INSTRUMENT = (
    (
        """
name: synth
description: synthetic two-channel test instrument with two eras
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
eras:
  - {name: e1, start: 2018-12-01}
  - {name: e2, start: BREAKVAL}
header:
  date_obs: [DATE-OBS]
  exptime: [EXPTIME]
  gas_cell_state: [I2POSAS]
  gas_cell_in_value: in
"""
    )
    .replace("NPIXVAL", str(NPIX))
    .replace("BREAKVAL", BREAK.isoformat())
)

#: Two stars with different line content and barycentric curves.
STARS = (
    dict(name="S", ra_deg=26.0, dec_deg=-15.9, rv_kms=-10.0, seed=11, width=2.5, depth=0.6),
    dict(name="T", ra_deg=280.0, dec_deg=40.0, rv_kms=20.0, seed=12, width=5.0, depth=0.35),
)


def _mjd(d):
    return (d - datetime.datetime(1858, 11, 17)).total_seconds() / 86400


def _era_world(tmp_path, h3_late=0.08, h3_map_late=0.0, n_exp=14, seed=7, stars=STARS):
    rng = np.random.default_rng(seed)
    disp = LAM0 * 1.2 / C_KMS
    half = 0.5 * (NPIX - 1)
    base = np.array([LAM0, disp * half, -0.2])
    lam_lo, lam_hi = LAM0 - disp * half - 2, LAM0 + disp * half + 2
    ln = np.arange(np.log(lam_lo) - 200 / C_KMS, np.log(lam_hi) + 200 / C_KMS, 0.05 / C_KMS)
    ni = int(8 * (lam_hi - lam_lo))
    tau = line_spectrum(ln, rng.uniform(ln[0], ln[-1], ni), rng.uniform(0.02, 0.5, ni), 0.8)
    cal = tmp_path / "cal"
    cal.mkdir()
    np.savez(cal / "iodine.npz", wave_vac=np.exp(ln), transmission=np.exp(-tau))
    mjd_break = _mjd(datetime.datetime.combine(BREAK, datetime.time()))
    # the calibration: two LSF eras at the era break, both symmetric
    np.savez(
        cal / "lsfmap.npz",
        era_starts=np.array([0.0, mjd_break]),
        era=np.array([0, 0, 1, 1]),
        channel=np.array(["A", "B", "A", "B"]),
        order=np.zeros(4, int),
        s0_kms=np.array([1.5, 1.6, 1.5, 1.6]),
        g=np.zeros(4),
        q=np.zeros(4),
        h3=np.array([0.0, 0.0, h3_map_late, h3_map_late]),
        h3g=np.zeros(4),
        h4=np.zeros(4),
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
    grid = LnGrid.covering(lam_lo - 1, lam_hi + 1, 0.25, 60.0)
    data_dir = tmp_path / "data"
    data_dir.mkdir()
    pix = np.arange(NPIX, dtype=float)
    targets = []
    for st in stars:
        srng = np.random.default_rng(st["seed"])
        nst = int(2.0 * (lam_hi - lam_lo))
        star = 1 - line_spectrum(
            ln, srng.uniform(ln[0], ln[-1], nst), srng.uniform(0.05, st["depth"], nst), st["width"]
        )
        star = np.clip(star, 0.05, None)
        tpath = cal / f"template_{st['name']}.npz"
        np.savez(tpath, wave_vac=np.exp(ln), flux=star)
        sd = {k: st[k] for k in ("name", "ra_deg", "dec_deg", "rv_kms")}
        d0 = datetime.datetime(2019, 1, 1, 6, 0, 0)
        if "n_early" in st:
            # exposures per era (the break is on day 109)
            days = np.r_[np.linspace(0, 100, st["n_early"]), np.linspace(118, 340, st["n_late"])]
        else:
            days = np.linspace(0, 340, n_exp)
        dates = [d0 + datetime.timedelta(days=float(x)) for x in days]
        mjd = np.array([_mjd(d) for d in dates])
        zb = provisional_z_bary(mjd + 150.0 / 86400, StarConfig(**sd), ins.site)
        for e, d in enumerate(dates):
            h3 = h3_late if d.date() >= BREAK else 0.0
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
                    factors=(StarTemplate(lnlam=ln, flux=star), IodineCell(lnlam=ln, tau=tau)),
                    grid=grid,
                    pixels=pix,
                )
                p = {
                    "wavelength": {"coeffs": base + np.array([rng.normal(0, 0.003), 0, 0])},
                    "continuum": {"coeffs": np.array([2e5, 1e4, -3e4])},
                    "lsf": {"map": np.array([s0, 0, 0, h3, 0, 0])},
                    "star": {"v": np.array([st["rv_kms"] * 1e3])},
                    "iodine": {"k": np.array([1.0])},
                }
                f = m.evaluate(p, ExposureContext(z_bary=zb[e]))
                f = f + rng.normal(0, 1, NPIX) * np.sqrt(f)
                flux[c, 0], ivar[c, 0] = f, 1.0 / f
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
            dict(star=sd, name_contains=f".{st['name']}.", template=str(tpath), mode="modify")
        )
    return dict(
        schema_version=1,
        instrument=str(ins_path),
        output=str(tmp_path / "out"),
        star={k: stars[0][k] for k in ("name", "ra_deg", "dec_deg", "rv_kms")},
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


def _era_table(out):
    """``era_steps.tsv`` rows: {(kind, channel, era, star): row}."""
    lines = (out / "era_steps.tsv").read_text().splitlines()
    hdr = lines[0].split("\t")
    rows = [dict(zip(hdr, s.split("\t"), strict=True)) for s in lines[1:]]
    return {(r["kind"], r["group"], r["era"][:2], r["star"]): r for r in rows}


def _first_era_bias(out):
    """Per (channel, star): the first era's night-averaged mean velocity
    minus the truth, and its error, from the star rows of ``era_steps.tsv``."""
    truth = {s["name"]: s["rv_kms"] * 1e3 for s in STARS}
    return {
        (ch, st): (float(r["mean"]) - truth[st], float(r["err"]))
        for (kind, ch, era, st), r in _era_table(out).items()
        if kind == "star" and era == "e1"
    }


@pytest.mark.parametrize("spec", ["era", "lsf_era", [BREAK.isoformat()]])
def test_group_labels_follow_the_era_breaks(tmp_path, spec):
    cfg = _era_world_config_only(tmp_path)
    cfg["model"]["iodine"]["correction_groups"] = spec
    rc = parse_run_config(cfg)
    ins = load_instrument(rc.instrument)
    from specfast.doppler import calib as CB

    lsf = CB.LsfMap(rc.calibrations.lsf_map)
    before, after = datetime.date(2019, 2, 1), datetime.date(2019, 6, 1)
    labels = [
        exposure_group(rc, ins, lsf, rc.model.iodine.correction_groups, d, _mjd(
            datetime.datetime.combine(d, datetime.time(6))), "A")
        for d in (before, after)
    ]  # fmt: skip
    assert labels[0] != labels[1]
    assert exposure_group(rc, ins, lsf, "none", before, 0.0, "A") == "all"


def _era_world_config_only(tmp_path):
    """A config with the world's instrument and LSF map but no products."""
    cal = tmp_path / "cal"
    cal.mkdir()
    mjd_break = _mjd(datetime.datetime.combine(BREAK, datetime.time()))
    np.savez(
        cal / "lsfmap.npz",
        era_starts=np.array([0.0, mjd_break]),
        era=np.array([0, 1]),
        channel=np.array(["A", "A"]),
        order=np.zeros(2, int),
        s0_kms=np.array([1.5, 1.5]),
        g=np.zeros(2),
        q=np.zeros(2),
        h3=np.zeros(2),
        h3g=np.zeros(2),
        h4=np.zeros(2),
    )
    (tmp_path / "synth.yaml").write_text(INSTRUMENT)
    return dict(
        schema_version=1,
        instrument=str(tmp_path / "synth.yaml"),
        output=str(tmp_path / "out"),
        star=dict(name="S", ra_deg=0.0, dec_deg=0.0),
        inputs=dict(directory=str(tmp_path)),
        calibrations=dict(template="t.npz", lsf_map=str(cal / "lsfmap.npz")),
        model=dict(iodine=dict(learned_correction=True)),
    )


@pytest.mark.parametrize(
    "mutate, msg",
    [
        (lambda m: m["iodine"].update(correction_groups="eras"), "fits none"),
        (lambda m: m["iodine"].update(correction_groups=["2019-05-01", "2019-01-01"]), "increas"),
        (lambda m: m["iodine"].update(correction_groups="era", learned_correction=False), "learn"),
        (lambda m: m["star"].update(template_groups="era", mode="fixed"), "no modify or infer"),
        (lambda m: m["star"].update(group_min_exposures=0), "group_min_exposures"),
    ],
)
def test_group_config_validation(tmp_path, mutate, msg):
    cfg = _era_world_config_only(tmp_path)
    cfg["model"].setdefault("star", {})
    mutate(cfg["model"])
    with pytest.raises(ConfigError, match=msg):
        parse_run_config(cfg)


def test_lsf_era_groups_need_an_lsf_map(tmp_path):
    cfg = _era_world_config_only(tmp_path)
    del cfg["calibrations"]["lsf_map"]
    cfg["model"]["iodine"]["correction_groups"] = "lsf_era"
    with pytest.raises(ConfigError, match="lsf_map"):
        parse_run_config(cfg)


def _per_era(cfg, out, min_exposures=6):
    c = dict(cfg, output=str(out))
    c["model"] = dict(
        cfg["model"],
        iodine=dict(cfg["model"]["iodine"], correction_groups="era"),
        star=dict(cfg["model"]["star"], template_groups="era", group_min_exposures=min_exposures),
    )
    return c


def test_per_era_learning_keeps_the_later_eras_skew_out_of_the_first_era(tmp_path):
    """The later era's skew is missing from the LSF calibration. Learned
    from all exposures, the correction and templates absorb it and bias
    both stars' first-era velocities (whose LSF is symmetric and calibrated
    right); learned per era, the first era is unbiased. (The later era's
    own velocities stay biased either way: an LSF error no learned term can
    tell from a velocity.)"""
    cfg = _era_world(tmp_path)
    out_g = run(parse_run_config(dict(cfg, output=str(tmp_path / "global"))))
    out_p = run(parse_run_config(_per_era(cfg, tmp_path / "per_era")))
    bg, bp = _first_era_bias(out_g), _first_era_bias(out_p)
    print(
        "\nfirst-era velocity - truth (era_steps.tsv star rows) [m/s]: "
        + "; ".join(
            f"{st}{ch}: global {bg[k][0]:+.2f} +- {bg[k][1]:.2f}, "
            f"per era {bp[k][0]:+.2f} +- {bp[k][1]:.2f}"
            for k in sorted(bg)
            for ch, st in [k]
        )
    )
    assert len(bg) == 4
    for k in bg:
        assert bg[k][0] > 3.0 * bg[k][1], (k, bg[k])  # contaminated
        assert abs(bp[k][0]) < 3.0 * bp[k][1] + 1.0, (k, bp[k])  # clean
        assert abs(bp[k][0]) < 0.35 * bg[k][0], (k, bg[k], bp[k])
    # the group assignment is recorded
    t = Table.read(out_p / "blocks.fits")
    assert set(t["template_group"]) == {"e1/b0", "e2/b0"}
    assert set(t["correction_group"]) == {"e1/b0", "e2/b0"}
    first = np.array([str(f)[1:9] < BREAK.strftime("%Y%m%d") for f in t["file"]])
    assert set(t["correction_group"][first]) == {"e1/b0"}
    assert set(Table.read(out_g / "blocks.fits")["correction_group"]) == {"all"}
    assert set(Table.read(out_p / "exposures.fits")["template_group"]) == {"e1/b0", "e2/b0"}
    z = np.load(out_p / "templates.npz")
    assert list(z["correction_group_labels"]) == ["e1/b0", "e2/b0"]
    assert list(z["template_group_labels"]) == ["e1/b0", "e2/b0"]
    for k in ("o0_c0_obs_iodine.dtau", "o0_c1_obs_iodine.dtau", "o0_t0_flux", "o1_t1_flux"):
        assert k in z.files
    assert "o0_flux" not in z.files and "o0_flux" in np.load(out_g / "templates.npz").files
    groups = (out_p / "groups.tsv").read_text()
    assert "template\tS\te1/b0" in groups and "correction\tT\te2/b0" in groups
    assert not (out_g / "groups.tsv").exists()
    # 5 first-era exposures < group_min_exposures 6: warned, not refused
    prog = (out_p / "progress.log").read_text()
    assert prog.count("WARNING template group e1/b0") == 2


def test_per_era_learning_adds_no_era_step_when_the_lsf_is_calibrated(tmp_path):
    """Both eras' skews calibrated: learned per era, the group templates'
    zero points are tied by the shift gauge to the common prior, so no
    star-differential era step appears and the velocities stay unbiased.
    (``infer`` targets fail this test: DESIGN, "Per-era learned terms".)"""
    cfg = _era_world(tmp_path, h3_map_late=0.08)
    out = run(parse_run_config(_per_era(cfg, tmp_path / "per_era", min_exposures=4)))
    tab = _era_table(out)
    pairs = [r for (kind, *_), r in tab.items() if kind == "pair"]
    print("\ncalibrated, per era: S - T era step " + "; ".join(
        f"{r['group']}: {float(r['diff']):+.2f} +- {float(r['err']):.2f}" for r in pairs
    ))  # fmt: skip
    assert len(pairs) == 2
    for r in pairs:
        assert abs(float(r["z"])) < 3.0, r
    for k, (d, e) in _first_era_bias(out).items():
        assert abs(d) < 3.0 * e + 1.0, (k, d, e)
    assert "WARNING" not in (out / "progress.log").read_text()


def test_templates_npz_keys_and_correction_transfer_per_group(tmp_path):
    """Per-group keys in ``templates.npz`` and ``iodine.correction_file``
    transfer by group label (falling back to the ungrouped correction)."""
    from types import SimpleNamespace

    from specfast.doppler.engine import OrderWorker, _template_arrays

    grid = np.array([0.0, 1.0, 5.0])
    obs = lambda v: dict(  # noqa: E731
        observatory={"iodine.dtau": np.full(5, v)}, observatory_grid={"iodine.dtau": grid}
    )
    tmpl = dict(grid=(0.0, 1.0, 3), flux=np.ones(3), sigma=np.ones(3), prior=np.ones(3))
    tmpl.update(zero_point=0.0, zero_point_sigma=1.0)
    temps = {
        (0, "e1", "e1"): dict(tmpl, **obs(1.0)),
        (0, "e2", "e2"): dict(tmpl, **obs(2.0)),
    }
    arr = _template_arrays(temps)
    assert list(arr["correction_group_labels"]) == ["e1", "e2"]
    assert {"o0_t0_flux", "o0_t1_flux", "o0_c0_obs_iodine.dtau", "o0_c1_obs_iodine.dtau"} <= set(
        arr
    )
    # ungrouped: the keys of a run without groups
    assert set(_template_arrays({0: dict(tmpl, **obs(3.0))})) >= {"o0_flux", "o0_obs_iodine.dtau"}
    path = tmp_path / "templates.npz"
    np.savez(path, **arr, **{"o0_obs_iodine.dtau": np.full(5, 3.0), "o0_obsgrid_iodine.dtau": grid})
    log = []
    me = SimpleNamespace(
        cfg=SimpleNamespace(
            model=SimpleNamespace(iodine=SimpleNamespace(correction_file=str(path)))
        ),
        log=log,
    )
    target = SimpleNamespace(lnlam=np.arange(5.0))
    for cg, want in (("e2", 2.0), ("e1", 1.0), ("e9", 3.0), ("all", 3.0)):
        sol = SimpleNamespace(learned={0: {}}, _sync=lambda: None)
        OrderWorker._load_correction(me, 0, sol, target, cg)
        assert np.allclose(sol.learned[0][("iodine", "dtau")], want), cg
    assert any(r[3] == "correction_group_not_in_file" for r in log)
