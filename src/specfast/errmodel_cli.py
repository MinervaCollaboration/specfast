"""``specfast-errmodel``: fit and apply the block error model
(:mod:`specfast.errmodel`) on an engine ``blocks.fits``.

    specfast-errmodel fit blocks.fits --config errmodel.yaml \\
        [--covariates extra.csv] [--train split.csv] -o model.json
    specfast-errmodel apply blocks.fits --model model.json \\
        [--covariates extra.csv] -o exposures_errmodel.fits [--blocks-out b.fits]
    specfast-errmodel summary model.json [--calibrate blocks.fits --by cell --test split.csv]

``--covariates``: a CSV/FITS table joined to the blocks on the shared key
columns (file, target, channel, order, sub), carrying e.g. ``cell``,
``teff_bin``, ``snr``, ``wavelength`` or ``ha``. ``--train``: a split table
(join keys plus a ``split`` column, ``train`` rows used) -- the model is
fitted on those rows only and applies to all. ``--ra-deg`` and
``--longitude-deg`` derive ``ha`` from ``mjd_mid_utc`` when it is missing.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

from specfast import errmodel as EM


def _table(a):
    return EM.prepare_table(a.blocks, a.covariates, a.ra_deg, a.longitude_deg)


def _split(cols, path, value):
    from astropy.table import Table

    return EM.train_mask_from_split(
        cols,
        Table.read(path, format="ascii.csv") if str(path).endswith(".csv") else Table.read(path),
        value,
    )


def _fit(a) -> int:
    cfg = EM.load_config(a.config) if a.config else EM.parse_config({})
    over = {}
    if a.fit_on:
        over["fit_on"] = a.fit_on
    if a.covariate:
        over["covariates"] = tuple(EM._spec(c) for c in a.covariate)
    if over:
        import dataclasses

        cfg = dataclasses.replace(cfg, **over)
    cols = _table(a)
    mask = _split(cols, a.train, a.train_value) if a.train else None
    inputs = {"blocks": a.blocks}
    for role, p in (("config", a.config), ("covariates", a.covariates), ("train_split", a.train)):
        if p:
            inputs[role] = p
    model = EM.fit(cols, mask=mask, config=cfg, inputs=inputs)
    model.save(a.output)
    sys.stdout.write(model.format_summary())
    print(f"model written to {a.output}")
    return 0


def _apply(a) -> int:
    model = EM.load(a.model)
    cols = _table(a)
    exp, bl = EM.combine_exposures(cols, model)
    meta = dict(ERRMODEL=Path(a.model).name)
    EM.write_table(exp, a.output, meta)
    if a.blocks_out:
        keys = {k: cols[k] for k in EM.JOIN_KEYS if k in cols}
        EM.write_table({**keys, **bl}, a.blocks_out, meta)
    print(f"{int(np.sum(bl['used']))} blocks -> {len(exp['rv'])} exposure velocities in {a.output}")
    return 0


def _summary(a) -> int:
    model = EM.load(a.model)
    sys.stdout.write(model.format_summary())
    if a.calibrate:
        a.blocks = a.calibrate
        cols = _table(a)
        mask = _split(cols, a.test, a.test_value) if a.test else None
        rows = EM.calibration(cols, model, a.by, mask=mask)
        sys.stdout.write(f"# calibration by {a.by}\n" + EM.format_rows(rows))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        prog="specfast-errmodel",
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    sub = ap.add_subparsers(dest="cmd", required=True)

    def common(p):
        p.add_argument("--covariates", help="side table of covariate columns (CSV/FITS)")
        p.add_argument("--ra-deg", type=float, help="right ascension for a derived ha column")
        p.add_argument("--longitude-deg", type=float, help="site longitude [deg east] for ha")

    p = sub.add_parser("fit", help="fit the model")
    p.add_argument("blocks")
    p.add_argument("--config", help="YAML with an error_model mapping")
    p.add_argument("--covariate", action="append", help="covariate name (repeatable)")
    p.add_argument("--fit-on", help="within_exposure, within_night, within_day or a column")
    p.add_argument("--train", help="split table; only its train rows are fitted")
    p.add_argument("--train-value", default="train")
    p.add_argument("-o", "--output", required=True, help="model file (.json or .npz)")
    common(p)
    p.set_defaults(func=_fit)

    p = sub.add_parser("apply", help="re-weight block velocities into exposure RVs")
    p.add_argument("blocks")
    p.add_argument("--model", required=True)
    p.add_argument("-o", "--output", required=True, help="exposure table (.fits or .csv)")
    p.add_argument("--blocks-out", help="per-block var_model / weight table")
    common(p)
    p.set_defaults(func=_apply)

    p = sub.add_parser("summary", help="print the parameters (and a calibration table)")
    p.add_argument("model")
    p.add_argument("--calibrate", metavar="BLOCKS", help="blocks table to check calibration on")
    p.add_argument("--by", default="order", help="column to tabulate the calibration by")
    p.add_argument("--test", help="split table; only its test rows are checked")
    p.add_argument("--test-value", default="test")
    common(p)
    p.set_defaults(func=_summary)

    a = ap.parse_args(argv)
    return a.func(a)


if __name__ == "__main__":
    raise SystemExit(main())
