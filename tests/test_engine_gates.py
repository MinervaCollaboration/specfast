"""Engine fixes from the first real-data validation run:

- the (exposure, channel) velocity error reflects the block-to-block
  scatter, and inconsistent channels are kept out of the convergence metric
  and the template step;
- a learned (or transferred) iodine correction works with a fixed template;
- the star-differential era-step table is written with the outputs.
"""

import numpy as np
from astropy.table import Table
from test_engine import _learned_vs_truth, _multi_world

from specfast.doppler.engine import channel_gate, run
from specfast.doppler.runconfig import SolverConfig, parse_run_config
from specfast.doppler.template import combine_velocities, scatter_inflated, velocity_scatter


def _blocks(rng, n_exp=12, channels=("A", "B", "C", "D"), n_ord=8, sv=5.0):
    """Block velocities of healthy channels (per-channel offsets, per-order
    template zero points, photon noise) as long arrays."""
    v, s, keys, orders = [], [], [], []
    ch_off = {c: 30.0 * i for i, c in enumerate(channels)}
    o_off = rng.normal(0, 50.0, n_ord)
    for e in range(n_exp):
        rv = rng.normal(0, 3.0)
        for c in channels:
            for o in range(n_ord):
                v.append(rv + ch_off[c] + o_off[o] + rng.normal(0, sv))
                s.append(sv)
                keys.append((f"f{e:02d}", c))
                orders.append(o)
    return np.array(v), np.array(s), keys, np.array(orders)


def test_channel_error_reflects_block_scatter_and_gate():
    # a starved fibre in one exposure: blocks scatter by ~1 km/s about
    # +700 m/s with formal errors of a few tens of m/s. The formal combined
    # error (~13 m/s) passed the old < 20 m/s convergence filter and the
    # 1000 m/s template gate; the inflated error does not
    rng = np.random.default_rng(1)
    v, s, keys, orders = _blocks(rng)
    bad = [i for i, k in enumerate(keys) if k == ("f03", "D")]
    v[bad] = 700.0 + 90.0 + rng.normal(0, 1000.0, len(bad))
    s[bad] = 37.0
    vel, off = combine_velocities(v, s, keys, orders)
    scat = velocity_scatter(v, s, keys, orders, vel, off)
    infl = scatter_inflated(vel, scat)
    k = ("f03", "D")
    assert vel[k][1] < 20.0  # the old behaviour
    n, c2 = scat[k]
    assert n == 8 and c2 > 100
    assert infl[k][1] > 200.0
    assert infl[k][0] == vel[k][0]  # values unchanged
    # healthy channels: block scatter consistent with the formal errors, so
    # the errors stay (within the chi2 noise of 7 dof) at the formal ones
    good = [kk for kk in vel if kk != k]
    ratio = np.array([infl[kk][1] / vel[kk][1] for kk in good])
    assert np.all(ratio >= 1.0) and np.median(ratio) < 1.3
    gated = channel_gate(infl, SolverConfig())
    assert k in gated and "error" in gated[k]
    assert len(gated) <= 2, gated
    # switched off: nothing gated
    assert channel_gate(infl, SolverConfig(channel_max_err_factor=0, channel_max_dev_sigma=0)) == {}


def test_channel_gate_catches_a_single_block_outlier():
    # one block only (no scatter to inflate by): the exposure-differential
    # test catches a channel 700 m/s away from the exposure's other channels
    rng = np.random.default_rng(2)
    vel = {}
    for e in range(10):
        rv = rng.normal(0, 3.0)
        for i, c in enumerate("ABCD"):
            vel[(f"f{e}", c)] = (rv + 30.0 * i + rng.normal(0, 2.0), 2.0)
    vel[("f4", "D")] = (vel[("f4", "D")][0] + 700.0, 13.0)
    gated = channel_gate(vel, SolverConfig())
    assert set(gated) == {("f4", "D")}
    assert "differential" in gated[("f4", "D")]


def test_fixed_template_learns_and_applies_the_iodine_correction(tmp_path):
    # the atlas is wrong by a line-like optical-depth error. With the true
    # stellar template fixed, the learned correction finds it (no template
    # to trade off with); before the fix, learned_correction: true with
    # star mode fixed built no correction grid and was ignored
    cfg, truth, (ln, err) = _multi_world(tmp_path, n_exp=6)
    tg = dict(cfg["targets"][0], mode="fixed")
    base = dict(cfg, targets=[tg], solver=dict(cfg["solver"], sweeps=4, tol_mps=0.0))

    def go(name, **iodine):
        c = dict(base, output=str(tmp_path / name))
        c["model"] = dict(base["model"], iodine=iodine)
        return run(parse_run_config(c))

    off = go("off", learned_correction=False)
    dflt = go("default")
    on = go("on", learned_correction=True)
    chi2 = {}
    for name, out in (("off", off), ("default", dflt), ("on", on)):
        t = Table.read(out / "blocks.fits")
        chi2[name] = float(np.nansum(np.asarray(t["chi2"], float)))
    # default for an all-fixed run: off (unchanged behaviour)
    assert chi2["default"] == chi2["off"]
    assert not (off / "templates.npz").exists()
    # on: the correction is learned and fits the pixels better
    r = _learned_vs_truth(on, ln, err)
    print(f"\nfixed template: learned vs true iodine error r {r:.3f}; chi2 {chi2}")
    assert r > 0.7, r
    assert chi2["on"] < 0.5 * chi2["off"], chi2
    z = np.load(on / "templates.npz")
    assert "o0_obs_iodine.dtau" in z.files and "o0_flux" not in z.files
    # ... and an earlier run's correction is applied (not learned) to a
    # fixed-template run
    xfer = go(
        "xfer",
        learned_correction=True,
        learn=False,
        correction_file=str(on / "templates.npz"),
    )
    zx = np.load(xfer / "templates.npz")
    assert np.allclose(zx["o0_obs_iodine.dtau"], z["o0_obs_iodine.dtau"])
    # ... also when warm-started from a state with ANOTHER learned
    # correction: the file wins (the warm state's dtau used to override it)
    zero = go("zero", learned_correction=True, learn=False)  # correction stays 0
    assert np.allclose(np.load(zero / "templates.npz")["o0_obs_iodine.dtau"], 0.0)
    c = dict(base, output=str(tmp_path / "xwarm"))
    c["model"] = dict(
        base["model"],
        iodine=dict(
            learned_correction=True, learn=False, correction_file=str(on / "templates.npz")
        ),
    )
    c["solver"] = dict(base["solver"], warm_start=str(zero / "state.pkl"))
    xw = run(parse_run_config(c))
    assert np.allclose(np.load(xw / "templates.npz")["o0_obs_iodine.dtau"], z["o0_obs_iodine.dtau"])
    assert "correction comes from iodine.correction_file" in (xw / "progress.log").read_text()
    t = Table.read(xfer / "blocks.fits")
    assert float(np.nansum(np.asarray(t["chi2"], float))) < 0.5 * chi2["off"]
    # without learned_correction an all-fixed run ignores the file: say so
    ign = go("ign", learn=False, correction_file=str(on / "templates.npz"))
    assert "WARNING iodine.correction_file is ignored" in (ign / "progress.log").read_text()
    t = Table.read(ign / "blocks.fits")
    assert float(np.nansum(np.asarray(t["chi2"], float))) == chi2["off"]
    # outputs of the channel and era diagnostics
    e = Table.read(on / "exposures.fits")
    for col in ("v_err_formal", "nblocks", "chi2r_blocks", "gated"):
        assert col in e.colnames
    assert np.all(np.asarray(e["v_err"]) >= np.asarray(e["v_err_formal"]))
    assert (on / "era_steps.tsv").read_text().startswith("kind\tgroup\tera")


def test_channel_gate_catches_a_shared_single_block_failure():
    # every channel of one exposure rests on a single block and is equally
    # far off: the differential test cannot see it and the one-block error
    # is not inflated, so only the block-count gate catches it
    rng = np.random.default_rng(3)
    vel, nb = {}, {}
    for e in range(10):
        rv = rng.normal(0, 3.0)
        for c in "ABCD":
            vel[(f"f{e}", c)] = (rv + rng.normal(0, 2.0), 2.0)
            nb[(f"f{e}", c)] = 18
    for c in "ABCD":
        vel[("f4", c)] = (45700.0, 2.0)
        nb[("f4", c)] = 1
    assert channel_gate(vel, SolverConfig()) == {}
    gated = channel_gate(vel, SolverConfig(), nb)
    assert set(gated) == {("f4", c) for c in "ABCD"}
    assert all("blocks" in why for why in gated.values())
    assert channel_gate(vel, SolverConfig(channel_min_block_frac=0), nb) == {}
