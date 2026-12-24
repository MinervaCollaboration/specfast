import dataclasses

import pytest
import yaml

from specfast.config import ConfigError, load_config, parse_config

GOOD = {
    "schema_version": 1,
    "instrument": "kiwispec",
    "paths": {"output": "out", "raw": "raw"},
    "doppler": {"wavelength": {"degree": 4}, "reference": {"model": "none"}, "orders": [1, 2, 3]},
}


def test_load_resolves_relative_paths(tmp_path):
    f = tmp_path / "run.yaml"
    f.write_text(yaml.safe_dump(GOOD))
    cfg = load_config(f)
    assert cfg.paths.output == str((tmp_path / "out").resolve())
    assert cfg.doppler.wavelength.degree == 4
    assert cfg.doppler.orders == (1, 2, 3)
    assert cfg.doppler.reference.model == "none"
    assert cfg.doppler.grid.step_kms == 0.25  # default
    with pytest.raises(dataclasses.FrozenInstanceError):
        cfg.instrument = "x"


@pytest.mark.parametrize(
    "mutate, msg",
    [
        (lambda d: d.update(bogus=1), "unknown key"),
        (lambda d: d["doppler"].update(segmnets_per_order=2), "unknown key"),
        (lambda d: d.pop("paths"), "required key missing"),
        (lambda d: d["doppler"]["reference"].update(model="thorium"), "not one of"),
        (lambda d: d["doppler"]["wavelength"].update(degree="3"), "expected an integer"),
        (lambda d: d["doppler"]["wavelength"].update(degree=0), "must be >= 1"),
        (lambda d: d.update(schema_version=2), "schema_version"),
    ],
)
def test_rejects_bad_config(mutate, msg):
    d = yaml.safe_load(yaml.safe_dump(GOOD))
    mutate(d)
    with pytest.raises(ConfigError, match=msg):
        parse_config(d)


def test_no_environment_expansion(monkeypatch):
    monkeypatch.setenv("SPECFAST_DATA", "/somewhere")
    d = yaml.safe_load(yaml.safe_dump(GOOD))
    d["paths"]["output"] = "$SPECFAST_DATA/out"
    assert parse_config(d).paths.output == "$SPECFAST_DATA/out"


def test_hash_tracks_content_not_formatting():
    a = parse_config(GOOD)
    b = parse_config(yaml.safe_load(yaml.safe_dump(GOOD, sort_keys=True)))
    assert a.sha256() == b.sha256()
    d = yaml.safe_load(yaml.safe_dump(GOOD))
    d["doppler"]["segments_per_order"] = 3
    assert parse_config(d).sha256() != a.sha256()


def test_duplicate_yaml_keys_are_rejected(tmp_path):
    """A second ``solver:`` block silently replaced the first (review
    finding: sweeps 3 became the default 10)."""
    from specfast.config import ConfigError, strict_yaml_load
    from specfast.doppler.runconfig import load_run_config

    with pytest.raises(ConfigError, match=r"duplicate key 'solver' \(line 3\)"):
        strict_yaml_load("solver:\n  sweeps: 3\nsolver:\n  tol_mps: 0.1\n")
    with pytest.raises(ConfigError, match="duplicate key 'sweeps'"):
        strict_yaml_load("solver:\n  sweeps: 3\n  sweeps: 4\n")
    p = tmp_path / "run.yaml"
    p.write_text("instrument: kiwispec\nsolver:\n  sweeps: 3\nsolver:\n  tol_mps: 0.1\n")
    with pytest.raises(ConfigError, match="duplicate key"):
        load_run_config(p)
    assert strict_yaml_load("a: 1\nb: {a: 2}\n") == {"a": 1, "b": {"a": 2}}


def test_fixed_length_tuples_check_their_length():
    from specfast.config import ConfigError, _build

    tp = tuple[int, int]
    assert _build(tp, [2, 8], "x") == (2, 8)
    for bad in ([2], [2, 8, 9]):
        with pytest.raises(ConfigError, match="expected 2 values"):
            _build(tp, bad, "x")
    mixed = tuple[str, float]
    assert _build(mixed, ["a", 1], "y") == ("a", 1.0)
    with pytest.raises(ConfigError, match=r"y\[1\]: expected a number"):
        _build(mixed, ["a", "b"], "y")
    assert _build(tuple[int, ...], [1, 2, 3], "z") == (1, 2, 3)
