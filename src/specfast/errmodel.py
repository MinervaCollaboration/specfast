"""Fitted excess-variance (error-inflation) model for block velocities.

DESIGN.md, "Error model". One joint model for the variance of every block
velocity (one row of the engine's ``blocks.fits``):

    var_b = a * sigma_b^2 + s^2(z_b),      log s^2(z) = c . x(z),

with ``sigma_b`` the formal error, ``a`` a scale (fitted, or fixed at 1)
and ``x(z)`` the design row of the chosen covariates: an intercept, a
one-hot (treatment-coded) block per categorical covariate (order, cell,
Teff bin, ...) and a low-order polynomial per continuous one (wavelength,
hour angle, S/N, ...). Spectral type, hour angle and telescope are terms of
this ONE model, never separate fits.

Fitting is by restricted maximum likelihood (REML) on scatter that holds no
stellar signal: block velocities about a combined velocity per unit (an
exposure, a night or a day: ``fit_on``) with per-(block, era) offsets,

    v_b = mu_(unit b) + O_(group b) + e_b,     e_b ~ N(0, var_b),

the same linear model and REML criterion as :func:`specfast.combine.
combine`. The unit velocities and offsets are profiled out and the REML
term ``log det(D^T W D)`` accounts for the degrees of freedom they remove,
so the variance comes out right with a few blocks per unit (plain maximum
likelihood would shrink it by about (n - 1) / n). The gauge (a constant
moving between the unit velocities and the offsets) is fixed by one
reference offset group per connected component.

A fit can use a subset of the rows (``mask``: e.g. the train half of a
locked split) and the model then predicts ``var_b`` for every row.
:func:`combine_exposures` re-combines block velocities into exposure
velocities with weights ``1 / var_b``. The model serializes to JSON or NPZ
with its provenance.
"""

from __future__ import annotations

import dataclasses
import hashlib
import json
import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
from scipy import sparse
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize
from scipy.sparse.csgraph import connected_components

from specfast.config import ConfigError, strict_yaml_load

__all__ = [
    "CovariateSpec",
    "ErrorModel",
    "ErrorModelConfig",
    "apply_to_run",
    "calibration",
    "combine_exposures",
    "fit",
    "format_rows",
    "hour_angle_hours",
    "join_columns",
    "load",
    "load_config",
    "parse_config",
    "train_mask_from_split",
    "unit_labels",
]

#: Built-in covariates (a name in ``covariates`` takes these settings; a
#: mapping overrides any of them or defines a new covariate).
DEFAULT_COVARIATES: dict[str, dict] = {
    "order": dict(kind="categorical", column=("order",)),
    "cell": dict(kind="categorical", column=("cell",)),
    "channel": dict(kind="categorical", column=("channel",)),
    "teff_bin": dict(kind="categorical", column=("teff_bin",)),
    "era": dict(kind="categorical", column=("era",)),
    "wavelength": dict(kind="continuous", column=("wavelength",), degree=2),
    "ha": dict(kind="continuous", column=("ha",), degree=2),
    "airmass": dict(kind="continuous", column=("airmass",), degree=1),
    "snr": dict(kind="continuous", column=("snr",), degree=1, transform="log"),
}

#: Columns that identify a block row when joining side tables (split files,
#: covariate tables): every one present in both tables is a join key.
JOIN_KEYS = ("file", "target", "channel", "order", "sub")

FIT_ON = ("within_exposure", "within_night", "within_day")


# ---------------------------------------------------------------------------
# configuration
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class CovariateSpec:
    """One covariate of ``log s^2``."""

    name: str
    #: ``categorical`` (one-hot, first level the reference) or
    #: ``continuous`` (polynomial of degree ``degree`` in the standardized
    #: value ``(t(x) - center) / scale``).
    kind: str
    #: Column(s) of the block table; several categorical columns make one
    #: combined label (e.g. a cell = channel and era).
    column: tuple[str, ...]
    degree: int = 1
    #: ``none``, ``log`` (e.g. S/N) or ``abs`` (e.g. |hour angle|).
    transform: str = "none"
    #: Fixed standardization (default: the training rows' median and
    #: standard deviation, stored with the model).
    center: float | None = None
    scale: float | None = None
    #: Categorical only: what a level absent from the training rows gets
    #: when the model is applied. ``nan`` (default: no prediction, or an
    #: error with ``strict``), ``reference`` (the reference level, i.e. no
    #: offset) or ``mean`` (the mean ``log s^2`` offset over the fitted
    #: levels). A fallback warns with the count of rows it filled.
    unseen: str = "nan"


@dataclass(frozen=True)
class ErrorModelConfig:
    """What to fit (YAML: an ``error_model`` mapping, keys as below)."""

    covariates: tuple[CovariateSpec, ...] = ()
    #: Scatter the model is fitted on: ``within_exposure`` (unit = file),
    #: ``within_night`` (noon-to-noon local nights), ``within_day`` (local
    #: calendar days, e.g. the Sun), or the name of a unit column. Units are
    #: per target when a ``target`` column exists.
    fit_on: str = "within_exposure"
    #: The scale ``a``: ``fit`` or ``fixed`` (a = 1).
    scale: str = "fit"
    #: Columns whose combination is one offset group (default: those of
    #: target, channel, order, sub present), plus ``era`` when given.
    offsets: tuple[str, ...] | None = None
    era: str | None = None
    #: Velocity and formal-error columns [m/s]. Use a barycentric velocity
    #: (``v``): within a night the raw ``cz`` moves with the BERV.
    velocity: str = "v"
    sigma: str = "v_err"
    #: Site longitude [deg east] for the night / day boundaries.
    longitude_deg: float = 0.0
    #: Iterative clipping of standardized residuals (None: no clipping).
    clip: float | None = 5.0
    #: ``reml`` (default) or ``ml`` (biased low; for comparison only).
    method: str = "reml"
    #: Floor on the excess variance [m^2/s^2]: ``s^2 = floor + exp(X c)``.
    #: Keeps a sparse level from running to the zero-variance boundary
    #: (and so from taking unbounded weight). 0: no floor.
    s2_floor: float = 0.0
    #: Columns that define one combined exposure velocity in
    #: :func:`combine_exposures` (default: file and channel if present).
    combine_by: tuple[str, ...] | None = None


def _spec(item: Any) -> CovariateSpec:
    if isinstance(item, str):
        if item not in DEFAULT_COVARIATES:
            raise ConfigError(
                f"error_model.covariates: unknown covariate {item!r}; built-in "
                f"{sorted(DEFAULT_COVARIATES)}, or give a mapping with kind and column"
            )
        d = dict(name=item, **DEFAULT_COVARIATES[item])
    elif isinstance(item, dict):
        if "name" not in item:
            raise ConfigError("error_model.covariates: a mapping needs a name")
        d = dict(name=item["name"], **DEFAULT_COVARIATES.get(item["name"], {}))
        unknown = set(item) - {f.name for f in dataclasses.fields(CovariateSpec)}
        if unknown:
            raise ConfigError(f"error_model.covariates: unknown key(s) {sorted(unknown)}")
        d.update(item)
        d.setdefault("column", (d["name"],))
    elif isinstance(item, CovariateSpec):
        return item
    else:
        raise ConfigError(f"error_model.covariates: expected a name or mapping, got {item!r}")
    if "kind" not in d:
        raise ConfigError(f"error_model.covariates: {d['name']}: kind is required")
    col = d["column"]
    d["column"] = (col,) if isinstance(col, str) else tuple(col)
    s = CovariateSpec(**d)
    if s.kind not in ("categorical", "continuous"):
        raise ConfigError(f"error_model.covariates: {s.name}: kind {s.kind!r}")
    if s.unseen not in ("nan", "reference", "mean"):
        raise ConfigError(
            f"error_model.covariates: {s.name}: unseen nan, reference or mean, got {s.unseen!r}"
        )
    if s.unseen != "nan" and s.kind != "categorical":
        raise ConfigError(f"error_model.covariates: {s.name}: unseen is for categorical only")
    if s.transform not in ("none", "log", "abs"):
        raise ConfigError(f"error_model.covariates: {s.name}: transform {s.transform!r}")
    if s.kind == "continuous" and not (1 <= s.degree <= 4 and len(s.column) == 1):
        raise ConfigError(
            f"error_model.covariates: {s.name}: continuous needs one column, degree 1..4"
        )
    return s


def parse_config(data: dict | None = None, **overrides) -> ErrorModelConfig:
    """Validate an ``error_model`` mapping (keys of :class:`ErrorModelConfig`)."""
    d = dict(data or {})
    d.update(overrides)
    known = {f.name for f in dataclasses.fields(ErrorModelConfig)}
    unknown = sorted(set(d) - known)
    if unknown:
        raise ConfigError(f"error_model: unknown key(s) {unknown}")
    if "covariates" in d:
        d["covariates"] = tuple(_spec(c) for c in d["covariates"] or ())
    for k in ("offsets", "combine_by"):
        if d.get(k) is not None:
            d[k] = (d[k],) if isinstance(d[k], str) else tuple(d[k])
    cfg = ErrorModelConfig(**d)
    if cfg.scale not in ("fit", "fixed"):
        raise ConfigError(f"error_model.scale: fit or fixed, got {cfg.scale!r}")
    if cfg.method not in ("reml", "ml"):
        raise ConfigError(f"error_model.method: reml or ml, got {cfg.method!r}")
    if not isinstance(cfg.fit_on, str) or not cfg.fit_on:
        raise ConfigError("error_model.fit_on: a mode or a column name")
    if not (np.isfinite(cfg.s2_floor) and cfg.s2_floor >= 0):
        raise ConfigError("error_model.s2_floor must be >= 0")
    if cfg.clip is not None and cfg.clip <= 0:
        raise ConfigError("error_model.clip must be > 0 (or null)")
    names = [c.name for c in cfg.covariates]
    if len(set(names)) != len(names):
        raise ConfigError("error_model.covariates: names must be unique")
    return cfg


def load_config(path: str | Path) -> ErrorModelConfig:
    """Read a YAML file holding an ``error_model`` mapping (top level or
    under an ``error_model`` key). Parsed strictly: a duplicate key is a
    :class:`ConfigError`, as for run configs."""
    data = strict_yaml_load(Path(path).read_text()) or {}
    if isinstance(data, dict) and "error_model" in data:
        data = data["error_model"]
    return parse_config(data)


def _config_to_dict(cfg: ErrorModelConfig) -> dict:
    return dataclasses.asdict(cfg)


def _config_from_dict(d: dict) -> ErrorModelConfig:
    d = dict(d)
    d["covariates"] = tuple(
        CovariateSpec(**{**c, "column": tuple(c["column"])}) for c in d["covariates"]
    )
    for k in ("offsets", "combine_by"):
        if d.get(k) is not None:
            d[k] = tuple(d[k])
    return ErrorModelConfig(**d)


# ---------------------------------------------------------------------------
# tables
# ---------------------------------------------------------------------------
def _columns(table) -> dict[str, np.ndarray]:
    """Any table (astropy Table, mapping of arrays, structured array, pandas
    DataFrame) as {name: 1-D array}; multi-dimensional columns dropped."""
    if isinstance(table, dict):
        names = list(table)
    elif hasattr(table, "colnames"):
        names = list(table.colnames)
    elif hasattr(table, "columns") and hasattr(table, "to_numpy"):
        names = list(table.columns)
    elif getattr(getattr(table, "dtype", None), "names", None):
        names = list(table.dtype.names)
    else:
        raise TypeError(f"unsupported table type {type(table).__name__}")
    out = {}
    for n in names:
        a = table[n]
        if hasattr(a, "filled"):  # masked columns: NaN / empty
            a = a.filled(np.nan) if np.asarray(a).dtype.kind == "f" else a.filled()
        a = np.asarray(a)
        if a.ndim == 1:
            out[str(n)] = a
    return out


def _labels(cols: dict, names, where: str) -> np.ndarray:
    missing = [c for c in names if c not in cols]
    if missing:
        raise KeyError(f"{where}: column(s) {missing} not in the table")
    if not names:
        n = len(next(iter(cols.values())))
        return np.zeros(n, dtype="U1")
    parts = [np.char.strip(np.asarray(cols[c]).astype(str)) for c in names]
    lab = parts[0]
    for p in parts[1:]:
        lab = np.char.add(np.char.add(lab, "|"), p)
    return lab


def unit_labels(table, fit_on: str = "within_exposure", longitude_deg: float = 0.0) -> np.ndarray:
    """The combination unit of each row: an exposure (``file``), a
    noon-to-noon local night or a local calendar day (from a ``night`` /
    ``day`` column, else ``mjd_mid_utc`` and the longitude), or any column;
    prefixed by the ``target`` when there is one."""
    cols = table if isinstance(table, dict) else _columns(table)
    if fit_on == "within_exposure":
        lab = _labels(cols, ["file"], "fit_on within_exposure")
    elif fit_on in ("within_night", "within_day"):
        key = "night" if fit_on == "within_night" else "day"
        if key in cols:
            lab = np.asarray(cols[key]).astype(str)
        else:
            if "mjd_mid_utc" not in cols:
                raise KeyError(f"fit_on {fit_on}: needs a {key} or mjd_mid_utc column")
            shift = longitude_deg / 360.0 - (0.5 if key == "night" else 0.0)
            lab = np.floor(np.asarray(cols["mjd_mid_utc"], float) + shift).astype(int).astype(str)
    else:
        lab = _labels(cols, [fit_on], f"fit_on {fit_on}")
    if "target" in cols:
        lab = np.char.add(np.char.add(np.asarray(cols["target"]).astype(str), "|"), lab)
    return lab


def _offset_columns(cfg: ErrorModelConfig, cols: dict) -> list[str]:
    if cfg.offsets is not None:
        names = list(cfg.offsets)
    else:
        names = [c for c in ("target", "channel", "order", "sub") if c in cols]
    if cfg.era and cfg.era not in names:
        names.append(cfg.era)
    return names


def _key_labels(cols: dict, names) -> np.ndarray:
    """Join-key labels that agree across dtypes: integral numbers print as
    integers (a night stored as 20261212 and as 20261212.0 match), other
    floats with ``repr``, strings stripped."""
    missing = [c for c in names if c not in cols]
    if missing:
        raise KeyError(f"join: column(s) {missing} not in the table")
    parts = []
    for c in names:
        a = np.asarray(cols[c])
        if a.dtype.kind == "f":
            fin = np.isfinite(a)
            integral = fin & (a == np.round(a))
            out = np.where(fin, a.astype(str), "nan").astype(object)
            out[integral] = [str(int(v)) for v in a[integral]]
            parts.append(out.astype(str))
        elif a.dtype.kind in "iub":
            parts.append(a.astype(np.int64).astype(str))
        else:
            t = np.char.strip(a.astype(str))
            # numeric-looking strings: normalise "20261212.0" -> "20261212"
            norm = []
            for v in t.tolist():
                try:
                    f = float(v)
                    norm.append(str(int(f)) if np.isfinite(f) and f == round(f) else v)
                except ValueError:
                    norm.append(v)
            parts.append(np.asarray(norm, dtype=str))
    lab = parts[0]
    for p in parts[1:]:
        lab = np.char.add(np.char.add(lab, "|"), p)
    return lab


def join_columns(table, extra, keys=None, columns=None) -> dict[str, np.ndarray]:
    """Columns of ``extra`` (another table: per exposure, per block, ...)
    attached to the rows of ``table`` by the join keys present in both
    (default: :data:`JOIN_KEYS`). Rows without a match get NaN (float) or
    an empty string. Returns the joined {name: array} of ``table``."""
    cols = _columns(table)
    ext = _columns(extra)
    keys = [k for k in (keys or JOIN_KEYS) if k in cols and k in ext]
    if not keys:
        raise KeyError(f"join: no shared key column among {list(keys or JOIN_KEYS)}")
    kt = _key_labels(cols, keys)
    ke = _key_labels(ext, keys)
    pos = {k: i for i, k in enumerate(ke)}
    if len(pos) != ke.size:
        raise ValueError(f"join: keys {keys} are not unique in the side table")
    idx = np.array([pos.get(k, -1) for k in kt], dtype=int)
    hit = idx >= 0
    for name in columns or [c for c in ext if c not in keys]:
        a = ext[name]
        if a.dtype.kind in "fiub":
            out = np.full(kt.size, np.nan)
            out[hit] = a[idx[hit]].astype(float)
        else:
            out = np.full(kt.size, "", dtype=object)
            out[hit] = a[idx[hit]].astype(str)
            out = out.astype(str)
        cols[name] = out
    return cols


def train_mask_from_split(table, split, value: str = "train") -> np.ndarray:
    """Training rows from a split table: rows of ``split`` (joined on the
    shared key columns among :data:`JOIN_KEYS`, ``night`` and ``day``) whose
    ``split`` column equals ``value`` (case-insensitive) or whose ``train``
    column is true. Rows of ``table`` not in the split are not training."""
    cols = table if isinstance(table, dict) else _columns(table)
    sp = _columns(split)
    keys = [k for k in (*JOIN_KEYS, "night", "day") if k in cols and k in sp]
    if "split" in sp:
        flag = np.char.lower(np.char.strip(sp["split"].astype(str))) == value.lower()
    elif "train" in sp:
        t = sp["train"]
        flag = (
            np.isin(np.char.lower(t.astype(str)), ["1", "true", "t", "yes", "y"])
            if t.dtype.kind in "USO"
            else t.astype(bool)
        )
    else:
        raise KeyError("split table: needs a split or a train column")
    sp = {**sp, "_flag": flag.astype(float)}
    j = join_columns(cols, sp, keys=keys, columns=["_flag"])
    return np.nan_to_num(j["_flag"], nan=0.0) > 0.5


def hour_angle_hours(mjd_utc, ra_deg, longitude_deg) -> np.ndarray:
    """Hour angle [h, in -12..12] from UTC MJD, right ascension and the site
    longitude [deg east] (mean sidereal time; ~1 s accuracy, ample for a
    covariate)."""
    jd = np.asarray(mjd_utc, float) + 2400000.5
    gmst = 280.46061837 + 360.98564736629 * (jd - 2451545.0)
    ha = (gmst + float(longitude_deg) - np.asarray(ra_deg, float)) % 360.0
    return np.where(ha >= 180.0, ha - 360.0, ha) / 15.0


# ---------------------------------------------------------------------------
# design
# ---------------------------------------------------------------------------
def _raw(spec: CovariateSpec, cols: dict) -> np.ndarray:
    if spec.kind == "categorical":
        return _labels(cols, list(spec.column), f"covariate {spec.name}")
    c = spec.column[0]
    if c not in cols:
        raise KeyError(f"covariate {spec.name}: column {c!r} not in the table")
    x = np.asarray(cols[c], float)
    if spec.transform == "log":
        with np.errstate(divide="ignore", invalid="ignore"):
            x = np.where(x > 0, np.log(x), np.nan)
    elif spec.transform == "abs":
        x = np.abs(x)
    return x


def _encode(cfg: ErrorModelConfig, cols: dict, rows: np.ndarray) -> list[dict]:
    """Per covariate the fitted encoding (levels, or center and scale) from
    the training rows."""
    enc = []
    for s in cfg.covariates:
        x = _raw(s, cols)[rows]
        if s.kind == "categorical":
            enc.append(dict(name=s.name, levels=sorted(set(x.tolist()))))
        else:
            x = x[np.isfinite(x)]
            c = float(np.median(x)) if s.center is None else float(s.center)
            sc = float(np.std(x)) if s.scale is None else float(s.scale)
            enc.append(dict(name=s.name, center=c, scale=sc if sc > 0 else 1.0))
    return enc


def _design(
    cfg: ErrorModelConfig, enc: list[dict], cols: dict, strict: bool = True, warn: bool = True
):
    """Design matrix of ``log s^2`` (intercept first) and its column names.
    Rows with a non-finite continuous covariate get NaN; an unseen
    categorical level takes the covariate's ``unseen`` fallback, else raises
    (``strict``) or gives NaN."""
    n = len(next(iter(cols.values())))
    blocks, names = [np.ones((n, 1))], ["intercept"]
    for s, e in zip(cfg.covariates, enc, strict=True):
        x = _raw(s, cols)
        if s.kind == "categorical":
            lv = e["levels"]
            pos = {v: i for i, v in enumerate(lv)}
            ix = np.array([pos.get(v, -1) for v in x.tolist()], dtype=int)
            unseen = getattr(s, "unseen", "nan")
            miss = ix < 0
            if miss.any() and unseen == "nan" and strict:
                bad = sorted(set(x[miss].tolist()))[:10]
                raise ValueError(f"covariate {s.name}: level(s) {bad} not in the fit ({lv})")
            m = np.zeros((n, max(len(lv) - 1, 0)))
            ok = ix > 0
            m[np.where(ok)[0], ix[ok] - 1] = 1.0
            if miss.any():
                if unseen == "nan":
                    m[miss] = np.nan
                else:
                    if unseen == "mean" and len(lv) > 0:
                        m[miss] = 1.0 / len(lv)
                    if warn:
                        bad = sorted(set(x[miss].tolist()))
                        warnings.warn(
                            f"covariate {s.name}: {int(miss.sum())} row(s) at level(s) "
                            f"{bad[:10]} not in the fit take the {unseen} fallback",
                            stacklevel=3,
                        )
            blocks.append(m)
            names += [f"{s.name}[{v}]" for v in lv[1:]]
        else:
            z = (x - e["center"]) / e["scale"]
            blocks.append(np.column_stack([z**k for k in range(1, s.degree + 1)]))
            names += [s.name if s.degree == 1 else f"{s.name}^{k}" for k in range(1, s.degree + 1)]
    return np.hstack(blocks), names


# ---------------------------------------------------------------------------
# the linear model: unit velocities and offsets, profiled out
# ---------------------------------------------------------------------------
def _worst_outliers(z, ui, gi, nu, ng, clip):
    """Rows to clip in one pass: beyond ``clip`` AND the largest |z| of
    their unit AND of their offset group. One gross outlier drags its
    unit's solution (and its group's offset), so the good rows beside it
    also exceed the cut; removing every failing row at once throws those
    good rows away (or the whole unit). Only the row that is worst on both
    axes is certainly bad; the rest are re-judged next pass. Each pass
    removes at least the global worst, so clipping always progresses."""
    a = np.abs(z)
    umax = np.zeros(nu)
    gmax = np.zeros(ng)
    np.maximum.at(umax, ui, a)
    np.maximum.at(gmax, gi, a)
    return (a > clip) & (a >= umax[ui]) & (a >= gmax[gi])


def _minimize_reml(theta0, args):
    return minimize(
        _objective,
        theta0,
        args=args,
        jac=True,
        method="L-BFGS-B",
        options=dict(maxiter=2000, ftol=1e-12, gtol=1e-7),
    )


def _clip_rows(ok, y, var, units, groups, clip, max_pass: int = 1000):
    """The rows kept after iterative clipping of all ``ok`` rows under fixed
    variances ``var``: each pass re-solves and removes the rows that
    :func:`_worst_outliers` names, until none is beyond ``clip``."""
    keep = ok.copy()
    for _ in range(max_pass):
        idx = np.where(keep)[0]
        lin = _Linear(units[idx], groups[idx])
        sol = lin.solve(y[idx], var[idx], leverage=True)
        h = sol["h"]
        with np.errstate(divide="ignore", invalid="ignore"):
            z = np.where(h < 1 - 1e-9, sol["r"] / np.sqrt(var[idx] * (1 - h)), 0.0)
        bad = _worst_outliers(z, lin.ui, lin.gi, lin.nu, lin.ng, clip)
        if not bad.any():
            break
        keep[idx[bad]] = False
    return keep


def _warn_dropped_units(all_units, kept_units, what):
    lost = np.setdiff1d(np.unique(all_units), np.unique(kept_units))
    if lost.size:
        warnings.warn(
            f"{what}: {lost.size} unit(s) lost every row to clipping: "
            + ", ".join(map(str, lost[:10]))
            + (" ..." if lost.size > 10 else ""),
            stacklevel=3,
        )


class _Linear:
    """GLS of ``v = mu_unit + O_group`` with fixed per-row variances; one
    reference group per connected component carries O = 0 (the gauge).

    Gives the residuals, the leverages ``h_b = w_b d_b^T (D^T W D)^-1 d_b``,
    ``log det(D^T W D)`` and the marginal unit-velocity variances, through
    the Schur complement onto the (few) offsets; the unit block is diagonal.
    """

    def __init__(self, units: np.ndarray, groups: np.ndarray):
        self.uu, self.ui = np.unique(units, return_inverse=True)
        self.ug, self.gi = np.unique(groups, return_inverse=True)
        nu, ng = self.uu.size, self.ug.size
        self.nu, self.ng = nu, ng
        graph = sparse.coo_matrix(
            (np.ones(self.ui.size), (self.ui, nu + self.gi)), shape=(nu + ng, nu + ng)
        )
        ncomp, lab = connected_components(graph, directed=False)
        self.comp_u = lab[:nu]
        comp_g = lab[nu:]
        self.comp_g = comp_g
        self.ncomp = ncomp
        self._comp_groups = [np.where(comp_g == c)[0] for c in range(ncomp)]
        self.nf = ng - sum(1 for gs in self._comp_groups if gs.size)
        self._set_gauge(np.bincount(self.gi, minlength=ng).astype(float))

    def _set_gauge(self, size: np.ndarray) -> None:
        """Pin (O = 0) the group of largest ``size`` in each component.

        The choice is a reparametrization: residuals, leverages, ``log
        det(D^T W D)`` and the re-gauged unit velocities do not depend on
        it. Numerically it matters: pinned on a group whose rows all have a
        negligible weight, the other offsets and the unit means share a
        common mode fixed only by those rows, and the normal matrix is
        singular to rounding. :meth:`solve` therefore pins by weight.
        """
        free = np.ones(self.ng, bool)
        for gs in self._comp_groups:
            if gs.size:
                free[gs[np.argmax(size[gs])]] = False
        self.free = np.full(self.ng, -1)
        self.free[free] = np.arange(free.sum())
        self.fr = self.free[self.gi]
        self.m = self.fr >= 0

    def solve(self, y, var, leverage=True, unit_var=False):
        w = 1.0 / var
        self._set_gauge(np.bincount(self.gi, w, self.ng))
        ui, fr, m, nu, nf = self.ui, self.fr, self.m, self.nu, self.nf
        De = np.bincount(ui, w, nu)
        be = np.bincount(ui, w * y, nu)
        out = {}
        logdet = float(np.sum(np.log(De)))
        if nf:
            C = sparse.csr_matrix((w[m], (ui[m], fr[m])), shape=(nu, nf))
            CtD = sparse.csr_matrix(C.T.multiply(1.0 / De))
            Do = np.bincount(fr[m], w[m], nf)
            bo = np.bincount(fr[m], (w * y)[m], nf)
            S = np.diag(Do) - (CtD @ C).toarray()
            # Factor the diagonally scaled S: a group whose rows all carry
            # a huge variance (a trial step of the optimizer can push a
            # cell's s^2 up by e^60) has a diagonal many orders below the
            # others, and an unscaled Cholesky then fails on rounding at
            # the scale of the largest entry. Scaling is exact algebra.
            dS = np.sqrt(np.diag(S))
            L = cho_factor(S / np.outer(dS, dS))

            def s_solve(b):  # S^-1 b through the scaled factor
                return cho_solve(L, b / (dS if b.ndim == 1 else dS[:, None])) / (
                    dS if b.ndim == 1 else dS[:, None]
                )

            off = s_solve(bo - CtD @ be)
            mu = (be - C @ off) / De
            logdet += 2.0 * float(np.sum(np.log(np.diag(L[0])))) + 2.0 * float(np.sum(np.log(dS)))
            Of = np.zeros(self.ng)
            Of[self.free >= 0] = off
        else:
            mu = be / De
            Of = np.zeros(self.ng)
        r = y - mu[ui] - Of[self.gi]
        out.update(r=r, mu=mu, offsets=Of, logdet=logdet, De=De)
        if leverage or unit_var:
            dmd_u = 1.0 / De
            if nf:
                Q = s_solve(CtD.toarray())  # S^-1 C^T De^-1, (nf, nu)
                Sinv = s_solve(np.eye(nf))
                cq = np.asarray(C.multiply(Q.T).sum(axis=1)).ravel()
                dmd_u = dmd_u + cq / De
            dmd = dmd_u[ui].copy()
            if nf:
                dmd[m] += -2.0 * Q[fr[m], ui[m]] + np.diag(Sinv)[fr[m]]
            out["h"] = np.clip(w * dmd, 0.0, 1.0)
            if unit_var:
                # gauge change: weighted mean of the offsets of each
                # component (reference group included, at 0) set to zero
                vu = dmd_u.copy()
                if nf:
                    wg = np.bincount(self.gi, w, self.ng)
                    Wc = np.zeros((self.ncomp, nf))
                    for c in range(self.ncomp):
                        gs = np.where(self.comp_g == c)[0]
                        om = wg[gs] / wg[gs].sum()
                        f = self.free[gs]
                        Wc[c, f[f >= 0]] = om[f >= 0]
                        shift = float(om @ Of[gs])
                        mu[self.comp_u == c] += shift
                        Of[gs] -= shift
                    WQ = Wc @ Q
                    vu += -2.0 * WQ[self.comp_u, np.arange(nu)]
                    vu += np.einsum("ij,jk,ik->i", Wc, Sinv, Wc)[self.comp_u]
                out["unit_var"] = vu
                out["r"] = y - mu[ui] - Of[self.gi]
        return out


def _variance(theta, sig2, X, fit_scale, floor=0.0):
    """Total variance, ``a`` and the free part ``exp(X c)`` of ``s^2``."""
    if fit_scale:
        a, c = np.exp(theta[0]), theta[1:]
    else:
        a, c = 1.0, theta
    s2 = np.exp(np.clip(X @ c, -60.0, 60.0))
    return a * sig2 + floor + s2, a, s2


def _objective(theta, y, sig2, X, lin, fit_scale, reml, floor=0.0):
    var, a, s2 = _variance(theta, sig2, X, fit_scale, floor)
    sol = lin.solve(y, var, leverage=True)
    r, h = sol["r"], sol["h"]
    nll = 0.5 * (np.sum(np.log(var)) + np.sum(r * r / var) + (sol["logdet"] if reml else 0.0))
    g = 0.5 * (((1.0 - h) if reml else 1.0) / var - r * r / var**2)
    grad = X.T @ (g * s2)
    if fit_scale:
        grad = np.r_[np.sum(g * a * sig2), grad]
    return float(nll), grad, sol, var


# ---------------------------------------------------------------------------
# the model
# ---------------------------------------------------------------------------
@dataclass
class ErrorModel:
    """A fitted error model (:func:`fit`)."""

    config: ErrorModelConfig
    #: Per covariate: categorical levels, or continuous center and scale.
    encodings: list[dict]
    #: Parameter names and values: ``log_a`` first when the scale is fitted,
    #: then the ``log s^2`` coefficients (intercept first).
    names: list[str]
    theta: np.ndarray
    #: Covariance of ``theta`` (inverse Hessian of the REML criterion).
    covariance: np.ndarray
    #: Fit statistics (rows, units, groups, clipped, criterion, ...).
    stats: dict = field(default_factory=dict)
    #: Provenance record (:class:`specfast.provenance.Provenance` as a dict)
    #: plus the hash of the training data.
    provenance: dict = field(default_factory=dict)

    # -- parameters ------------------------------------------------------
    @property
    def fit_scale(self) -> bool:
        return self.config.scale == "fit"

    @property
    def scale(self) -> float:
        """The fitted (or fixed) ``a``."""
        return float(np.exp(self.theta[0])) if self.fit_scale else 1.0

    @property
    def coef(self) -> np.ndarray:
        """``log s^2`` coefficients (intercept first)."""
        return self.theta[1:] if self.fit_scale else self.theta

    @property
    def stderr(self) -> np.ndarray:
        return np.sqrt(np.clip(np.diag(self.covariance), 0.0, None))

    # -- prediction ------------------------------------------------------
    def design(self, table, strict: bool = True) -> np.ndarray:
        cols = table if isinstance(table, dict) else _columns(table)
        return _design(self.config, self.encodings, cols, strict)[0]

    def excess_variance(self, table, strict: bool = True) -> np.ndarray:
        """``s^2(z_b)`` [m^2/s^2] per row."""
        floor = getattr(self.config, "s2_floor", 0.0)
        return floor + np.exp(np.clip(self.design(table, strict) @ self.coef, -60.0, 60.0))

    def predict(self, table, strict: bool = True) -> np.ndarray:
        """``var_b = a sigma_b^2 + s^2(z_b)`` [m^2/s^2] for every row (NaN
        where a covariate or the formal error is missing)."""
        cols = table if isinstance(table, dict) else _columns(table)
        sig = np.asarray(cols[self.config.sigma], float)
        return self.scale * sig * sig + self.excess_variance(cols, strict)

    def predict_sigma(self, table, strict: bool = True) -> np.ndarray:
        return np.sqrt(self.predict(table, strict))

    # -- tables ----------------------------------------------------------
    def summary(self) -> list[dict]:
        """One row per parameter: name, estimate, standard error, and for the
        scale ``a`` itself; ``log s^2`` terms in natural log of m^2/s^2."""
        rows = []
        se = self.stderr
        for n, t, e in zip(self.names, self.theta, se, strict=True):
            rows.append(dict(parameter=n, estimate=float(t), stderr=float(e)))
        if self.fit_scale:
            rows.insert(
                1, dict(parameter="a", estimate=self.scale, stderr=float(self.scale * se[0]))
            )
        return rows

    def format_summary(self) -> str:
        head = (
            f"# error model: var = a sigma^2 + s^2(z); fit_on {self.config.fit_on}, "
            f"{self.config.method}, {self.stats.get('n_rows', 0)} rows in "
            f"{self.stats.get('n_units', 0)} units, {self.stats.get('n_groups', 0)} offset "
            f"groups, {self.stats.get('n_clipped', 0)} clipped\n"
        )
        return head + format_rows(self.summary())

    # -- serialization ---------------------------------------------------
    def to_dict(self) -> dict:
        return dict(
            kind="specfast.errmodel",
            version=1,
            config=_config_to_dict(self.config),
            encodings=self.encodings,
            names=list(self.names),
            theta=[float(x) for x in self.theta],
            covariance=np.asarray(self.covariance, float).tolist(),
            stats=self.stats,
            provenance=self.provenance,
        )

    @classmethod
    def from_dict(cls, d: dict) -> ErrorModel:
        if d.get("kind") != "specfast.errmodel":
            raise ValueError("not a specfast error model")
        return cls(
            config=_config_from_dict(d["config"]),
            encodings=d["encodings"],
            names=list(d["names"]),
            theta=np.asarray(d["theta"], float),
            covariance=np.asarray(d["covariance"], float).reshape(len(d["theta"]), -1),
            stats=d.get("stats", {}),
            provenance=d.get("provenance", {}),
        )

    def save(self, path: str | Path) -> Path:
        """JSON (``.json``) or NPZ (``.npz``: arrays plus the JSON record)."""
        path = Path(path)
        d = self.to_dict()
        if path.suffix == ".npz":
            np.savez(
                path,
                theta=self.theta,
                covariance=self.covariance,
                names=np.array(self.names),
                record=np.array(json.dumps(d, default=_jsonable)),
            )
        else:
            path.write_text(json.dumps(d, indent=1, default=_jsonable) + "\n")
        return path


def _jsonable(x):
    if isinstance(x, np.generic):
        return x.item()
    if isinstance(x, np.ndarray):
        return x.tolist()
    return str(x)


def load(path: str | Path) -> ErrorModel:
    """Read a model written by :meth:`ErrorModel.save`."""
    path = Path(path)
    if path.suffix == ".npz":
        with np.load(path, allow_pickle=False) as z:
            return ErrorModel.from_dict(json.loads(str(z["record"])))
    return ErrorModel.from_dict(json.loads(path.read_text()))


def _usable(cols: dict, cfg: ErrorModelConfig) -> np.ndarray:
    v = np.asarray(cols[cfg.velocity], float)
    s = np.asarray(cols[cfg.sigma], float)
    ok = np.isfinite(v) & np.isfinite(s) & (s > 0)
    if "converged" in cols:
        ok &= np.asarray(cols["converged"]).astype(bool)
    return ok


def _data_hash(*arrays) -> str:
    h = hashlib.sha256()
    for a in arrays:
        a = np.ascontiguousarray(a)
        h.update(str(a.dtype).encode() + str(a.shape).encode())
        h.update(a.tobytes() if a.dtype.kind != "O" else "\x00".join(map(str, a)).encode())
    return h.hexdigest()


def fit(
    table,
    covariates=None,
    mask=None,
    config: ErrorModelConfig | dict | None = None,
    inputs: dict | None = None,
    **overrides,
) -> ErrorModel:
    """Fit the error model by REML on within-unit scatter.

    ``table``: block rows (``blocks.fits`` or any table with the velocity,
    formal-error, unit, offset and covariate columns). ``covariates``: a
    list of names or mappings (overrides the config's). ``mask``: the
    training rows (default all); the model applies to every row afterwards.
    ``config``: an :class:`ErrorModelConfig` or ``error_model`` mapping;
    keyword overrides (``fit_on=``, ``scale=``, ...) win. ``inputs``: role
    -> file path, hashed into the provenance.
    """
    if isinstance(config, ErrorModelConfig):
        cfg = dataclasses.replace(config, **overrides) if overrides else config
        if covariates is not None:
            cfg = dataclasses.replace(cfg, covariates=tuple(_spec(c) for c in covariates))
    else:
        d = dict(config or {})
        if covariates is not None:
            d["covariates"] = covariates
        cfg = parse_config(d, **overrides)
    cols = table if isinstance(table, dict) else _columns(table)
    n = len(cols[cfg.velocity])
    train = np.ones(n, bool) if mask is None else np.asarray(mask, bool).copy()
    if train.shape != (n,):
        raise ValueError(f"mask: expected {n} booleans, got shape {train.shape}")
    ok = train & _usable(cols, cfg)
    enc = _encode(cfg, cols, ok)
    X, names_c = _design(cfg, enc, cols, strict=False, warn=False)
    ok &= np.all(np.isfinite(X), axis=1)
    units = unit_labels(cols, cfg.fit_on, cfg.longitude_deg)
    groups = _labels(cols, _offset_columns(cfg, cols), "offsets")
    y_all = np.asarray(cols[cfg.velocity], float)
    s2_all = np.asarray(cols[cfg.sigma], float) ** 2
    fit_scale = cfg.scale == "fit"
    reml = cfg.method == "reml"
    names = (["log_a"] if fit_scale else []) + [f"log_s2:{x}" for x in names_c]
    keep = ok.copy()
    # Clipping alternates a fit of the variance model with a fresh choice
    # of the clipped rows, made from ALL usable rows under the latest
    # model, so rows clipped under an earlier, contaminated model come back.
    # Refits start warm (fast), but once the clipped set settles the fit is
    # repeated from the cold start: a gross outlier can drive the first fit
    # to a saturated corner (one cell's s^2 near e^60, others near e^-60)
    # where the gradient of the log-variance coefficients vanishes, and
    # warm starts from there never return to the clean optimum. The lower
    # criterion wins; if it moves the clipped set, the alternation goes on.
    n_pass = 11
    warm = None
    cold_checked = False
    for it in range(n_pass):
        idx = np.where(keep)[0]
        lin = _Linear(units[idx], groups[idx])
        y, sig2, Xk = y_all[idx], s2_all[idx], X[idx]
        args = (y, sig2, Xk, lin, fit_scale, reml, cfg.s2_floor)
        # cold start: s^2 ~ a quarter of the median formal variance
        c0 = np.zeros(Xk.shape[1])
        c0[0] = np.log(0.25 * np.median(sig2))
        cold = np.r_[0.0, c0] if fit_scale else c0
        res = _minimize_reml(cold if warm is None else warm, args)
        if cfg.clip is None:
            break
        new = _clip_rows(
            ok,
            y_all,
            _variance(res.x, s2_all, X, fit_scale, cfg.s2_floor)[0],
            units,
            groups,
            cfg.clip,
        )
        if np.array_equal(new, keep) and warm is not None and not cold_checked:
            cold_checked = True
            res_c = _minimize_reml(cold, args)
            if res_c.fun < res.fun - 1e-9 * max(1.0, abs(res.fun)):
                res = res_c
                new = _clip_rows(
                    ok,
                    y_all,
                    _variance(res.x, s2_all, X, fit_scale, cfg.s2_floor)[0],
                    units,
                    groups,
                    cfg.clip,
                )
        if np.array_equal(new, keep):
            break
        if it == n_pass - 1:
            warnings.warn(
                f"errmodel.fit: the clipped set had not settled after {n_pass} fits",
                stacklevel=2,
            )
            break
        keep = new
        warm = res.x
    theta = res.x
    nll, _, sol, var = _objective(theta, *args)
    n_clip_total = int(np.sum(ok & ~keep))
    H = _hessian(theta, (y, sig2, Xk, lin, fit_scale, reml, cfg.s2_floor))
    try:
        cov = np.linalg.inv(H)
        if not np.all(np.isfinite(cov)) or np.any(np.diag(cov) < 0):
            raise np.linalg.LinAlgError
        cov_ok = True
    except np.linalg.LinAlgError:
        cov, cov_ok = np.linalg.pinv(H), False
    dof = int(idx.size - lin.nu - lin.nf)
    stats = dict(
        n_rows=int(idx.size),
        n_train_mask=int(train.sum()),
        n_units=int(lin.nu),
        n_groups=int(lin.ng),
        n_components=int(lin.ncomp),
        dof=dof,
        n_clipped=n_clip_total,
        criterion=float(nll),
        converged=bool(res.success),
        message=str(res.message),
        covariance_ok=cov_ok,
        chi2r=float(np.sum(sol["r"] ** 2 / var) / max(dof, 1)),
    )
    from specfast.provenance import Provenance

    cfg_json = json.dumps(_config_to_dict(cfg), sort_keys=True, default=_jsonable)
    prov = Provenance.create(
        "errmodel",
        config_sha256=hashlib.sha256(cfg_json.encode()).hexdigest(),
        inputs=inputs,
    )
    provd = json.loads(prov.to_json())
    provd["train_data_sha256"] = _data_hash(y, sig2, Xk, units[idx], groups[idx])
    return ErrorModel(
        config=cfg,
        encodings=enc,
        names=names,
        theta=np.asarray(theta, float),
        covariance=np.asarray(cov, float),
        stats=stats,
        provenance=provd,
    )


def _hessian(theta, args, step: float = 1e-4) -> np.ndarray:
    p = theta.size
    H = np.zeros((p, p))
    for k in range(p):
        d = np.zeros(p)
        d[k] = step
        gp = _objective(theta + d, *args)[1]
        gm = _objective(theta - d, *args)[1]
        H[:, k] = (gp - gm) / (2 * step)
    return 0.5 * (H + H.T)


# ---------------------------------------------------------------------------
# applying it
# ---------------------------------------------------------------------------
def _variance_of(model, cols, variance):
    if variance is not None:
        return np.asarray(variance, float)
    return model.predict(cols, strict=False)


def combine_exposures(
    table,
    model: ErrorModel | None = None,
    variance=None,
    by=None,
    mask=None,
    config: ErrorModelConfig | None = None,
    clip: float | None = 5.0,
    max_clip_iter: int = 20,
):
    """Combine block velocities into exposure velocities with weights
    ``1 / var_b``: the joint GLS of ``v_b = RV_(exposure) + O_(group)``
    (offset groups as in the fit), iteratively clipping standardized
    residuals beyond ``clip``.

    ``variance``: per-row variances (default: ``model.predict``). ``by``:
    the exposure columns (default ``config.combine_by``, else file and
    channel if present). ``mask``: rows allowed in (default all usable).
    Clipping removes, per pass, only rows that are the worst of both their
    exposure and their offset group (see ``_worst_outliers``), for at most
    ``max_clip_iter`` passes; an exposure that loses every row is warned
    about.

    Returns (exposures, blocks): {name: array} tables. Exposures: the
    ``by`` columns, ``target`` and ``mjd_mid_utc`` when present, ``rv``,
    ``rv_err`` (marginal, offsets estimated; gauge: weighted mean offset
    zero per connected set), ``nblocks`` and ``chi2r`` (reduced chi2 of
    its blocks about the solution under ``var_b``; ~1 if the model is
    calibrated). Blocks: ``var_model``, ``weight``, ``used`` and
    ``residual`` per input row.
    """
    cfg = config or (model.config if model is not None else ErrorModelConfig())
    cols = table if isinstance(table, dict) else _columns(table)
    var = _variance_of(model, cols, variance)
    if by is None:
        by = cfg.combine_by or tuple(c for c in ("file", "channel") if c in cols)
    by = list(by)
    ok = _usable(cols, cfg) & np.isfinite(var) & (var > 0)
    if mask is not None:
        ok &= np.asarray(mask, bool)
    units = _labels(cols, by, "combine_by")
    groups = _labels(cols, _offset_columns(cfg, cols), "offsets")
    y_all = np.asarray(cols[cfg.velocity], float)
    keep = ok.copy()
    for it in range(max_clip_iter + 1):
        idx = np.where(keep)[0]
        if idx.size == 0:
            raise ValueError("combine_exposures: no usable rows")
        lin = _Linear(units[idx], groups[idx])
        sol = lin.solve(y_all[idx], var[idx], leverage=True, unit_var=True)
        if clip is None:
            break
        h = sol["h"]
        with np.errstate(divide="ignore", invalid="ignore"):
            z = np.where(h < 1 - 1e-9, sol["r"] / np.sqrt(var[idx] * (1 - h)), 0.0)
        bad = _worst_outliers(z, lin.ui, lin.gi, lin.nu, lin.ng, clip)
        if not bad.any():
            break
        if it == max_clip_iter:
            # the solution returned is for the rows in ``used``: never clip
            # after the last solve
            warnings.warn(
                f"combine_exposures: {int(bad.sum())} row(s) still beyond the "
                f"clip after {max_clip_iter} passes (kept)",
                stacklevel=2,
            )
            break
        keep[idx[bad]] = False
    _warn_dropped_units(units[ok], units[idx], "combine_exposures")
    r = sol["r"]
    nb = np.bincount(lin.ui, minlength=lin.nu)
    c2 = np.bincount(lin.ui, r * r / var[idx], lin.nu)
    dof_u = np.bincount(lin.ui, 1.0 - sol["h"], lin.nu)
    first = np.full(lin.nu, -1)
    first[lin.ui[::-1]] = idx[::-1]
    exp = {c: np.asarray(cols[c])[first] for c in by}
    if "target" in cols and "target" not in by:
        exp["target"] = np.asarray(cols["target"])[first]
    if "mjd_mid_utc" in cols:
        exp["mjd_mid_utc"] = np.asarray(cols["mjd_mid_utc"], float)[first]
    exp["rv"] = sol["mu"]
    exp["rv_err"] = np.sqrt(sol["unit_var"])
    exp["nblocks"] = nb
    with np.errstate(divide="ignore", invalid="ignore"):
        exp["chi2r"] = np.where(dof_u > 0.5, c2 / dof_u, np.nan)
    resid = np.full(var.size, np.nan)
    resid[idx] = r
    with np.errstate(divide="ignore", invalid="ignore"):
        blocks = dict(var_model=var, weight=np.where(ok, 1.0 / var, 0.0), used=keep, residual=resid)
    return exp, blocks


def calibration(table, model: ErrorModel, by: str, mask=None, bins=None) -> list[dict]:
    """Calibration of the model on a set of rows (e.g. the held-out test
    rows): the within-unit scatter (the model's ``fit_on``, offsets
    re-solved on these rows) of the standardized residuals
    ``r_b / sqrt(var_b (1 - h_b))`` per level of column ``by`` (continuous
    columns binned at ``bins`` edges). Per level: rows, ``chi2r_model``
    (mean squared standardized residual: ~1 if calibrated),
    ``chi2r_formal`` (the same with the formal errors alone: the
    residual/formal variance ratio), median formal and modelled sigma."""
    cfg = model.config
    cols = table if isinstance(table, dict) else _columns(table)
    var = model.predict(cols, strict=False)
    ok = _usable(cols, cfg) & np.isfinite(var)
    if mask is not None:
        ok &= np.asarray(mask, bool)
    idx = np.where(ok)[0]
    units = unit_labels(cols, cfg.fit_on, cfg.longitude_deg)[idx]
    groups = _labels(cols, _offset_columns(cfg, cols), "offsets")[idx]
    lin = _Linear(units, groups)
    y = np.asarray(cols[cfg.velocity], float)[idx]
    sig2 = np.asarray(cols[cfg.sigma], float)[idx] ** 2
    out = {}
    for name, vv in (("model", var[idx]), ("formal", sig2)):
        sol = lin.solve(y, vv, leverage=True)
        with np.errstate(divide="ignore", invalid="ignore"):
            out[name] = np.where(sol["h"] < 1 - 1e-9, sol["r"] ** 2 / (vv * (1 - sol["h"])), np.nan)
    x = np.asarray(cols[by])[idx]
    if bins is not None:
        b = np.digitize(np.asarray(x, float), np.asarray(bins, float))
        edges = np.r_[-np.inf, np.asarray(bins, float), np.inf]
        x = np.array([f"[{edges[i]:.4g},{edges[i + 1]:.4g})" for i in b])
    rows = []
    for lv in sorted(set(x.tolist()), key=str):
        m = (x == lv) & np.isfinite(out["model"])
        rows.append(
            dict(
                level=str(lv),
                n=int(m.sum()),
                chi2r_model=float(np.mean(out["model"][m])) if m.any() else np.nan,
                chi2r_formal=float(np.mean(out["formal"][m])) if m.any() else np.nan,
                sigma_formal=float(np.median(np.sqrt(sig2[m]))) if m.any() else np.nan,
                sigma_model=float(np.median(np.sqrt(var[idx][m]))) if m.any() else np.nan,
            )
        )
    return rows


def format_rows(rows: list[dict]) -> str:
    """List of dicts as tab-separated text (header from the first row)."""
    if not rows:
        return ""
    cols = list(rows[0])

    def f(x):
        if isinstance(x, float | np.floating):
            return f"{x:.6g}" if np.isfinite(x) else "nan"
        return str(x)

    return (
        "\n".join(["\t".join(cols)] + ["\t".join(f(r.get(c, "")) for c in cols) for r in rows])
        + "\n"
    )


def write_table(cols: dict, path: str | Path, meta: dict | None = None) -> None:
    """A {name: array} table to FITS (``.fits``) or CSV."""
    from astropy.table import Table

    t = Table({k: np.asarray(v) for k, v in cols.items()})
    t.meta.update(meta or {})
    path = Path(path)
    if path.suffix in (".fits", ".fit"):
        t.write(path, overwrite=True)
    else:
        t.write(path, format="ascii.csv", overwrite=True)


def prepare_table(
    blocks,
    covariates_table=None,
    ra_deg: dict | float | None = None,
    longitude_deg: float | None = None,
) -> dict[str, np.ndarray]:
    """Block table as {name: array}, with the columns of an optional
    covariate table joined (:func:`join_columns`) and an ``ha`` column [h]
    derived from ``mjd_mid_utc`` when missing and ``ra_deg`` (one value or
    per target) and ``longitude_deg`` are given."""
    from astropy.table import Table

    if isinstance(blocks, str | Path):
        blocks = Table.read(blocks)
    cols = _columns(blocks)
    if covariates_table is not None:
        ext = (
            Table.read(covariates_table)
            if isinstance(covariates_table, str | Path)
            else covariates_table
        )
        cols = join_columns(cols, ext)
    if "ha" not in cols and ra_deg is not None and longitude_deg is not None:
        if "mjd_mid_utc" in cols:
            if isinstance(ra_deg, dict):
                ra = np.array([ra_deg.get(t, np.nan) for t in cols["target"].astype(str)])
            else:
                ra = np.full(len(cols["mjd_mid_utc"]), float(ra_deg))
            cols["ha"] = hour_angle_hours(cols["mjd_mid_utc"], ra, longitude_deg)
    return cols


def apply_to_run(
    out_dir: str | Path,
    model_file: str | Path,
    covariates_table: str | Path | None = None,
    ra_deg: dict | float | None = None,
    longitude_deg: float | None = None,
    era_of=None,
) -> str:
    """Engine hook (run configuration ``error_model``): read the run's
    ``blocks.fits``, predict ``var_b`` and write ``exposures_errmodel.fits``
    (exposure velocities combined with weights ``1 / var_b``) and
    ``blocks_errmodel.fits`` (per block ``var_model``, ``weight``, ``used``).
    ``era_of(file, channel)`` labels an ``era`` column when the model's
    config names one and the table lacks it. Returns a one-line summary."""
    out = Path(out_dir)
    model = load(model_file)
    cols = prepare_table(out / "blocks.fits", covariates_table, ra_deg, longitude_deg)
    era = model.config.era
    if era and era not in cols and era_of is not None:
        cols[era] = np.array(
            [era_of(f, c) for f, c in zip(cols["file"], cols["channel"], strict=True)]
        )
    exp, bl = combine_exposures(cols, model)
    meta = dict(
        ERRMODEL=str(Path(model_file).name),
        VERR="marginal error under var_b = a sigma^2 + s^2(z) (specfast.errmodel)",
    )
    write_table(exp, out / "exposures_errmodel.fits", meta)
    keys = {k: cols[k] for k in JOIN_KEYS if k in cols}
    write_table({**keys, **bl}, out / "blocks_errmodel.fits", meta)
    return (
        f"error model {Path(model_file).name}: {int(np.sum(bl['used']))} blocks re-weighted "
        f"into {len(exp['rv'])} exposure velocities (exposures_errmodel.fits)"
    )
