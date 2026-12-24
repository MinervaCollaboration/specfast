"""Calibration inputs of a Doppler run, in plain documented formats.

All are ``.npz`` files (NumPy archives) except the correction tables (CSV).
Wavelengths are vacuum Angstrom; MJD are UTC; channel names are the
instrument's (e.g. ``T1``); order indices are the product's.

=====================  ======================================================
file                   arrays
=====================  ======================================================
iodine atlas           ``wave_vac``, ``transmission``
telluric atlas         ``wave_vac``, ``transmission`` (treated as water), and
                       optionally ``transmission_dry`` (scaled by airmass)
stellar template       ``wave_vac`` (stellar rest frame), ``flux`` (normalized)
LSF map (GH, per era)  ``era_starts`` (MJD; era i from era_starts[i]),
                       ``era``, ``channel``, ``order``, ``s0_kms``, ``g``,
                       ``q``, ``h3``, ``h3g``, ``h4`` (one row per era,
                       channel, order)
LSF sigma (Gaussian)   ``channel``, ``order``, ``sigma_kms``
LSF change basis       ``x_kms`` (kernel velocity grid), ``group_last_order``
                       (last order index of each order group), ``P<g>``
                       (nk, len(x_kms)) zero-sum kernel perturbations per
                       group (one unit = one standard deviation)
optics curves          ``era_starts``, ``era``, ``channel``, ``order``,
                       ``coeffs`` (n, ncoef; polynomial in
                       (p - x_center) / x_scale, lowest first),
                       ``x_center``, ``x_scale``
distortion D(p)        ``era_starts``, ``D`` (n_era, n_columns) [px]
static positions S(p)  ``era_starts``, ``era``, ``channel``, ``order``, ``S``
                       (n, n_columns) [px]: per-(era, channel, order)
                       pixel-position table on top of D (position =
                       p + D(p) + S(p)); NaN = no measurement (taken as 0)
detector map           ``channel``, ``order``, ``dx`` (n, npix + 1),
                       ``response`` (n, npix)
=====================  ======================================================

An era index is the last ``era_starts`` entry at or before the MJD (0
before the first).
"""

from __future__ import annotations

import csv
import warnings
from dataclasses import dataclass
from pathlib import Path

import numpy as np

__all__ = [
    "Atlas",
    "Corrections",
    "Distortion",
    "LsfBasis",
    "LsfMap",
    "LsfSigma",
    "OpticsCurves",
    "StaticPositions",
    "era_index",
    "load_atlas",
]


def era_index(starts: np.ndarray, mjd: float) -> int:
    return max(int(np.searchsorted(np.asarray(starts, float), mjd, side="right")) - 1, 0)


def _str(a) -> np.ndarray:
    return np.asarray(a).astype(str)


@dataclass(frozen=True)
class Atlas:
    lnlam: np.ndarray
    transmission: np.ndarray
    transmission_dry: np.ndarray | None = None


def load_atlas(path: str | Path) -> Atlas:
    z = np.load(path)
    w = np.asarray(z["wave_vac"], float)
    t = np.asarray(z["transmission"], float)
    o = np.argsort(w)
    dry = np.asarray(z["transmission_dry"], float)[o] if "transmission_dry" in z.files else None
    return Atlas(lnlam=np.log(w[o]), transmission=t[o], transmission_dry=dry)


class LsfMap:
    def __init__(self, path):
        z = np.load(path)
        self.starts = np.asarray(z["era_starts"], float)
        self.rows = {}
        for i in range(len(z["era"])):
            key = (int(z["era"][i]), str(_str(z["channel"])[i]), int(z["order"][i]))
            self.rows[key] = np.array(
                [
                    float(z["s0_kms"][i]) * 1e3,
                    float(z["g"][i]),
                    float(z["q"][i]),
                    float(z["h3"][i]),
                    float(z["h3g"][i]),
                    float(z["h4"][i]),
                ]
            )

    def era(self, mjd: float) -> int:
        return era_index(self.starts, mjd)

    def get(self, mjd: float, channel: str, order: int) -> np.ndarray | None:
        return self.rows.get((self.era(mjd), channel, order))


def lsf_map_from_blocks(
    blocks_path: str | Path,
    out_path: str | Path,
    era_starts: tuple[float, ...] = (0.0,),
    max_chi2r: float = np.inf,
) -> dict:
    """Build an LSF map file (``calibrations.lsf_map``) from a calibration
    run with ``lsf.fit_map`` and ``gauss_hermite``: per (era, channel,
    order), the median of the converged blocks' fitted map rows
    (``lsf_params``: s0 [m/s], g, q, h3, h3g, h4) whose reduced chi2 is at
    most ``max_chi2r``. Eras by ``era_starts`` (MJD, ascending; the first
    era also takes earlier frames). Also writes ``n_blocks``. Returns
    {(era, channel, order): (row, n_blocks)}."""
    from astropy.table import Table

    t = Table.read(blocks_path)
    p = np.asarray(t["lsf_params"], float)
    if p.ndim != 2 or p.shape[1] < 6:
        raise ValueError(f"{blocks_path}: no gauss_hermite lsf_params (run with lsf.fit_map)")
    nfree = np.sum(np.isfinite(np.asarray(t["wave_coeffs"], float)), axis=1) + p.shape[1]
    chi2r = np.asarray(t["chi2"], float) / np.maximum(np.asarray(t["ndata"], float) - nfree, 1)
    ok = np.asarray(t["converged"], bool) & np.all(np.isfinite(p[:, :6]), axis=1)
    ok &= chi2r <= max_chi2r
    starts = np.asarray(era_starts, float)
    era = np.array([era_index(starts, m) for m in np.asarray(t["mjd_mid_utc"], float)])
    chan = np.asarray(t["channel"]).astype(str)
    order = np.asarray(t["order"], int)
    res, keys = {}, {k: [] for k in ("era", "channel", "order", "n_blocks")}
    cols = {k: [] for k in ("s0_kms", "g", "q", "h3", "h3g", "h4")}
    for key in sorted({(int(e), str(c), int(o)) for e, c, o in zip(era, chan, order, strict=True)}):
        sel = ok & (era == key[0]) & (chan == key[1]) & (order == key[2])
        if not np.any(sel):
            continue
        row = np.median(p[sel, :6], axis=0)
        n = int(sel.sum())
        res[key] = (row, n)
        for k, v in zip(keys, (*key, n), strict=True):
            keys[k].append(v)
        for k, v in zip(cols, (row[0] / 1e3, *row[1:]), strict=True):
            cols[k].append(float(v))
    np.savez(
        out_path,
        era_starts=starts,
        era=np.array(keys["era"], int),
        channel=np.array(keys["channel"]),
        order=np.array(keys["order"], int),
        n_blocks=np.array(keys["n_blocks"], int),
        **{k: np.array(v) for k, v in cols.items()},
    )
    return res


class LsfSigma:
    def __init__(self, path):
        z = np.load(path)
        self.rows = {
            (str(c), int(o)): float(s) * 1e3
            for c, o, s in zip(_str(z["channel"]), z["order"], z["sigma_kms"], strict=True)
        }

    def get(self, channel: str, order: int) -> float | None:
        return self.rows.get((channel, order))


class LsfBasis:
    def __init__(self, path):
        z = np.load(path)
        self.x_kms = np.asarray(z["x_kms"], float)
        self.last = np.asarray(z["group_last_order"], int)
        self.P = [np.asarray(z[f"P{g}"], float) for g in range(len(self.last))]

    @property
    def step_mps(self) -> float:
        return float(self.x_kms[1] - self.x_kms[0]) * 1e3

    @property
    def nk(self) -> int:
        return int(self.P[0].shape[0])

    def for_order(self, order: int) -> np.ndarray:
        g = int(np.searchsorted(self.last, order, side="left"))
        return self.P[min(g, len(self.P) - 1)]


class OpticsCurves:
    def __init__(self, path):
        z = np.load(path)
        self.starts = np.asarray(z["era_starts"], float)
        self.rows = {}
        for i in range(len(z["era"])):
            key = (int(z["era"][i]), str(_str(z["channel"])[i]), int(z["order"][i]))
            self.rows[key] = (
                np.asarray(z["coeffs"][i], float),
                float(
                    np.asarray(z["x_center"]).reshape(-1)[i if np.size(z["x_center"]) > 1 else 0]
                ),
                float(np.asarray(z["x_scale"]).reshape(-1)[i if np.size(z["x_scale"]) > 1 else 0]),
            )

    def era(self, mjd: float) -> int:
        return era_index(self.starts, mjd)

    def get(self, mjd: float, channel: str, order: int):
        return self.rows.get((self.era(mjd), channel, order))


class Distortion:
    def __init__(self, path):
        z = np.load(path)
        self.starts = np.asarray(z["era_starts"], float)
        self.D = np.asarray(z["D"], float)

    def get(self, mjd: float) -> np.ndarray:
        return self.D[min(era_index(self.starts, mjd), len(self.D) - 1)]


class StaticPositions:
    def __init__(self, path):
        z = np.load(path)
        self.starts = np.asarray(z["era_starts"], float)
        self.rows = {
            (int(e), str(c), int(o)): np.nan_to_num(np.asarray(sv, float))
            for e, c, o, sv in zip(z["era"], _str(z["channel"]), z["order"], z["S"], strict=True)
        }

    def get(self, mjd: float, channel: str, order: int) -> np.ndarray | None:
        return self.rows.get((era_index(self.starts, mjd), channel, order))


class Corrections:
    """{(frame name stem, channel index): value} from a CSV correction table.

    A (frame, channel) not in the table reads as NaN, not 0: the value is
    only recorded (``corr_<name>`` columns), and a recorded 0 would claim a
    correction of zero was measured. The first miss per table warns; every
    miss is kept in ``missing``."""

    def __init__(self, path, column: str, channels: tuple[str, ...]):
        self.path = str(path)
        self.column = column
        self.missing: set[tuple[str, int]] = set()
        self.values = {}
        with open(path, newline="") as fh:
            for row in csv.DictReader(fh):
                if "tel" in row and row["tel"] != "":
                    ch = int(float(row["tel"]))
                else:
                    ch = channels.index(row["channel"])
                try:
                    v = float(row[column])
                except (TypeError, ValueError):
                    continue
                if np.isfinite(v):
                    self.values[(stem(row["file"]), ch)] = v

    def get(self, name: str, ch: int) -> float:
        key = (stem(name), ch)
        if key in self.values:
            return self.values[key]
        if not self.missing:
            warnings.warn(
                f"correction table {Path(self.path).name} ({self.column}): frame "
                f"{key[0]} channel {ch} is not in the table; recorded as NaN "
                "(further misses from this table are not warned)",
                stacklevel=2,
            )
        self.missing.add(key)
        return float("nan")


def stem(name: str) -> str:
    """Frame stem: the raw frame name without product suffixes."""
    n = Path(str(name).strip()).name
    for suf in (".x2.proc.fits", ".proc.fits", ".fits", ".x2"):
        if n.endswith(suf):
            n = n[: -len(suf)]
    return n
