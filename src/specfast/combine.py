"""Combination: per-segment (or per-order) velocities -> per-exposure RVs.

DESIGN.md, "Combination": a joint solve of

    v_(e, s) = RV_e + O_(group, era) + noise,
    sigma^2  = beta^2 sigma_i^2 + s^2      (beta < 1 allowed),

with the offsets O solved jointly with the RVs (generalized least squares;
their uncertainty propagated into the RV covariance through the joint
inverse), beta and s by maximum likelihood (REML over the linear
parameters), and iterative clipping of outliers. Groups are e.g. (channel,
order); eras come from the instrument description (instrument-wide eras and
per-channel breaks) or the run configuration, as one label per measurement.

:func:`era_zero_points` then removes a per-era common mode from the exposure
RVs of one star (its weighted mean per era relative to the reference era); a
joint multi-star common-mode fit belongs to the caller.

:func:`era_steps` is the diagnostic for such a shared fit: per era, each
star's weighted mean relative to a reference era, and the pairwise star
differences of those steps with errors from the scatter. When several stars
share era zero-points, the star with most exposures sets them and a
star-dependent step lands on the others; a pairwise difference beyond
3 sigma flags it.

Gauge. With offsets per (group, era), a constant per era moves freely
between that era's RVs and its offsets: one star alone cannot tell an era
step from an offset change. ``combine(..., gauge="era")`` (the default)
fixes it per connected set of measurements (exposures linked through
shared offsets; one per era when eras split the exposures): the weighted
mean offset is zero, so each era's level stays in its RVs, where
:func:`era_zero_points` or a multi-star fit can remove it (DESIGN.md,
"Combination"). ``gauge="rv"`` fixes only the overall constant (sum of
RVs = 0) and takes the minimum-norm solution of the rest, so how an era
step splits between the RVs and the offsets is an artefact of the
pseudo-inverse. Either way the step between sets is not measured: the
result labels each exposure's set (``component``), sets the covariance
between sets to NaN, and warns when there is more than one set.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass

import numpy as np
from scipy.optimize import minimize

__all__ = [
    "CombinedVelocities",
    "SegmentVelocities",
    "combine",
    "era_steps",
    "era_zero_points",
    "format_era_steps",
]


@dataclass(frozen=True)
class SegmentVelocities:
    """Every segment velocity of a set of exposures, long format."""

    #: Exposure index per measurement.
    exposure: np.ndarray
    #: Offset-group label per measurement (e.g. "T2/o07/s1").
    group: np.ndarray
    #: Era label per measurement.
    era: np.ndarray
    #: Velocity [m/s] and formal uncertainty [m/s].
    velocity: np.ndarray
    sigma: np.ndarray


@dataclass(frozen=True)
class CombinedVelocities:
    """Per-exposure RVs [m/s] with their full covariance [m^2/s^2]."""

    rv: np.ndarray
    covariance: np.ndarray
    #: Fitted error-model scale and jitter [m/s].
    beta: float
    jitter: float
    #: Exposure labels of ``rv`` (exposures with at least one kept value).
    exposures: np.ndarray | None = None
    #: Per-measurement residual and keep mask (after clipping); ``rv`` is
    #: the solution on exactly the kept measurements.
    residual: np.ndarray | None = None
    keep: np.ndarray | None = None
    #: Connected set per exposure of ``rv`` (exposures linked through shared
    #: offsets). RV differences between sets are not measured: they are set
    #: by the gauge, so their covariance entries are NaN.
    component: np.ndarray | None = None


def _components(exp_i, off_i, n_exp, n_off):
    """Connected-component label per offset of the exposure-offset graph."""
    parent = list(range(n_exp + n_off))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for e, o in zip(exp_i, off_i, strict=True):
        ra, rb = find(int(e)), find(n_exp + int(o))
        if ra != rb:
            parent[rb] = ra
    roots = [find(n_exp + k) for k in range(n_off)]
    _, lab = np.unique(roots, return_inverse=True)
    return lab


def _solve(exp_i, off_i, n_exp, n_off, y, var, gauge="rv"):
    """GLS for [RV | offsets]. Gauge ``rv``: sum of RVs = 0 (a constant
    moves between RVs and offsets), solved by pseudo-inverse; ``era``: per
    connected component, the weighted mean offset is zero (module
    docstring)."""
    if gauge == "era":
        return _solve_era(exp_i, off_i, n_exp, n_off, y, var)
    n = n_exp + n_off
    w = 1.0 / var
    A = np.zeros((n, n))
    np.add.at(A, (exp_i, exp_i), w)
    np.add.at(A, (n_exp + off_i, n_exp + off_i), w)
    np.add.at(A, (exp_i, n_exp + off_i), w)
    np.add.at(A, (n_exp + off_i, exp_i), w)
    b = np.zeros(n)
    np.add.at(b, exp_i, w * y)
    np.add.at(b, n_exp + off_i, w * y)
    g = np.zeros(n)
    g[:n_exp] = 1.0
    K = np.zeros((n + 1, n + 1))
    K[:n, :n] = A
    K[:n, n] = g
    K[n, :n] = g
    Kinv = np.linalg.pinv(K)
    theta = (Kinv @ np.r_[b, 0.0])[:n]
    return theta, Kinv[:n, :n], A


def _normal(exp_i, off_i, n_exp, n_off, y, var):
    n = n_exp + n_off
    w = 1.0 / var
    A = np.zeros((n, n))
    np.add.at(A, (exp_i, exp_i), w)
    np.add.at(A, (n_exp + off_i, n_exp + off_i), w)
    np.add.at(A, (exp_i, n_exp + off_i), w)
    np.add.at(A, (n_exp + off_i, exp_i), w)
    b = np.zeros(n)
    np.add.at(b, exp_i, w * y)
    np.add.at(b, n_exp + off_i, w * y)
    return A, b, w


def _solve_era(exp_i, off_i, n_exp, n_off, y, var):
    """GLS with one gauge row per connected component: the offsets'
    weighted mean (weights: their summed measurement weights) is zero.
    Exactly the null space of the normal matrix, so the solve is unique and
    the fit is the same as with any other gauge."""
    n = n_exp + n_off
    A, b, w = _normal(exp_i, off_i, n_exp, n_off, y, var)
    comp = _components(exp_i, off_i, n_exp, n_off)
    nc = int(comp.max()) + 1 if n_off else 0
    wo = np.bincount(off_i, w, n_off)
    G = np.zeros((nc, n))
    G[comp, n_exp + np.arange(n_off)] = wo
    K = np.zeros((n + nc, n + nc))
    K[:n, :n] = A
    K[:n, n:] = G.T
    K[n:, :n] = G
    try:
        Kinv = np.linalg.inv(K)
    except np.linalg.LinAlgError:
        Kinv = np.linalg.pinv(K)
    theta = (Kinv @ np.r_[b, np.zeros(nc)])[:n]
    return theta, Kinv[:n, :n], A


def combine(
    segments: SegmentVelocities,
    clip: float = 5.0,
    max_clip_iter: int = 5,
    fit_error_model: bool = True,
    gauge: str = "era",
) -> CombinedVelocities:
    """Joint offset / error-model solve (see the module docstring).

    ``gauge``: ``era`` (default; weighted mean offset zero per connected
    set, so the RVs carry each era's level) or ``rv`` (sum of RVs = 0,
    minimum-norm otherwise). At most ``max_clip_iter`` clipping passes; the
    returned solution is always re-solved on the returned ``keep``."""
    if gauge not in ("rv", "era"):
        raise ValueError(f"gauge must be 'rv' or 'era', got {gauge!r}")
    v = np.asarray(segments.velocity, dtype=np.float64)
    s = np.asarray(segments.sigma, dtype=np.float64)
    ok = np.isfinite(v) & np.isfinite(s) & (s > 0)
    exp_lab = np.asarray(segments.exposure)
    grp = np.array([f"{g}|{e}" for g, e in zip(segments.group, segments.era, strict=True)])
    keep = ok.copy()
    beta, jit = 1.0, 0.0
    resid_all = np.full(v.size, np.nan)
    for it in range(max_clip_iter + 1):
        ue, ei = np.unique(exp_lab[keep], return_inverse=True)
        ug, gi = np.unique(grp[keep], return_inverse=True)
        y, si = v[keep], s[keep]

        def nll(q, ei=ei, gi=gi, ne=ue.size, ng=ug.size, y=y, si=si):
            bb, jj = np.exp(q)
            var = bb * bb * si * si + jj * jj
            theta, _, A = _solve(ei, gi, ne, ng, y, var, gauge)
            r = y - theta[ei] - theta[ne + gi]
            ev = np.linalg.eigvalsh(A)
            logdet = np.sum(np.log(ev[ev > 1e-12 * ev.max()]))
            return 0.5 * (np.sum(r * r / var) + np.sum(np.log(var)) + logdet)

        if fit_error_model:
            res = minimize(
                nll,
                np.log([max(beta, 0.05), max(jit, 0.1)]),
                method="Nelder-Mead",
                options=dict(xatol=1e-3, fatol=1e-3, maxiter=400),
            )
            beta, jit = (float(x) for x in np.exp(res.x))
        var = beta * beta * si * si + jit * jit
        theta, cov, _ = _solve(ei, gi, ue.size, ug.size, y, var, gauge)
        epos = {e: k for k, e in enumerate(ue)}
        gpos = {g: k for k, g in enumerate(ug)}
        resid_all = np.full(v.size, np.nan)
        for i in np.where(ok)[0]:
            if exp_lab[i] in epos and grp[i] in gpos:
                resid_all[i] = v[i] - theta[epos[exp_lab[i]]] - theta[ue.size + gpos[grp[i]]]
        if it == max_clip_iter:
            break  # never clip after the last solve: rv matches keep
        z = resid_all / np.sqrt(beta * beta * s * s + jit * jit)
        new = ok & np.isfinite(z) & (np.abs(z) < clip)
        if np.array_equal(new, keep):
            break
        keep = new
    comp_g = _components(ei, gi, ue.size, ug.size)
    comp = np.zeros(ue.size, int)
    comp[ei] = comp_g[gi]
    rcov = np.array(cov[: ue.size, : ue.size], float)
    ncomp = int(np.unique(comp).size)
    if ncomp > 1:
        rcov[comp[:, None] != comp[None, :]] = np.nan
        warnings.warn(
            f"combine: {ncomp} disconnected sets of exposures (no shared "
            "offsets); RV differences between them are set by the gauge, not "
            "measured (covariance NaN)",
            stacklevel=2,
        )
    return CombinedVelocities(
        rv=theta[: ue.size],
        covariance=rcov,
        beta=beta,
        jitter=jit,
        exposures=ue,
        residual=resid_all,
        keep=keep,
        component=comp,
    )


def era_zero_points(
    mjd: np.ndarray, rv: np.ndarray, sigma: np.ndarray, breaks, ref_era: int = 0
) -> tuple[np.ndarray, np.ndarray]:
    """Remove the weighted mean RV of each era (eras start at ``breaks``,
    MJD) relative to the reference era. Returns (corrected RVs, per-era zero
    points)."""
    era = np.searchsorted(np.asarray(breaks, float), np.asarray(mjd, float), side="right")
    w = 1.0 / np.asarray(sigma, float) ** 2
    zp = np.zeros(len(breaks) + 1)
    for e in np.unique(era):
        m = era == e
        zp[e] = np.sum(w[m] * rv[m]) / np.sum(w[m])
    zp = zp - zp[ref_era]
    return rv - zp[era], zp


def _wmean_scatter(y, w):
    """Weighted mean, its formal error and its error from the scatter
    (``sqrt(sum w (y - m)^2 / ((n - 1) sum w))``; NaN below 3 points, where
    the scatter is not an error estimate)."""
    sw = float(np.sum(w))
    m = float(np.sum(w * y) / sw)
    n = y.size
    formal = float(1.0 / np.sqrt(sw))
    scatter = float(np.sqrt(np.sum(w * (y - m) ** 2) / ((n - 1) * sw))) if n >= 3 else np.nan
    return m, formal, scatter


def era_steps(
    star,
    era,
    rv,
    sigma,
    group=None,
    night=None,
    ref_era=None,
    nsigma: float = 3.0,
    gated=None,
) -> tuple[list[dict], list[dict]]:
    """Star-differential era-step table.

    Per offset group (e.g. channel; default one group) and era, each star's
    weighted mean RV relative to its weighted mean in the reference era
    (``step``), and for every pair of stars present in both eras the
    difference of their steps. A common era zero-point cancels in the
    difference; a star-dependent step does not. Errors are from the scatter
    of the points about each weighted mean (the formal errors are carried
    too): an error scale inflated to absorb jitter cannot hide a step, and
    one that is too small cannot create one. With ``night`` labels the RVs
    are first averaged per (star, era, night), so correlated noise within a
    night does not shrink the errors. A pair is ``flag``-ged when its
    difference exceeds ``nsigma`` errors.

    ``ref_era``: the reference era (default per group: the era with the most
    stars, then the most points). Inputs are per measurement (exposure or
    exposure and channel); non-finite values and errors are skipped.

    ``gated``: optional boolean per measurement; gated measurements are left
    out of every mean but counted, so each star row reports ``n_used``
    (measurements entering the mean; ``n`` counts nights when ``night`` is
    given) and ``n_gated``. A (star, era) whose measurements are all gated
    still gets a row (``n = 0``, no mean or step), so a star that the gates
    removed from an era is visible rather than silently absent.

    Returns (star rows, pair rows), lists of dicts with keys
    ``group, era, ref_era, star, n, n_used, n_gated, mean, err, err_formal,
    step, step_err``
    and ``group, era, ref_era, star_a, star_b, diff, err, z, flag``.
    """
    star = np.asarray(star).astype(str)
    era = np.asarray(era).astype(str)
    rv = np.asarray(rv, float)
    sigma = np.asarray(sigma, float)
    group = np.full(rv.size, "all") if group is None else np.asarray(group).astype(str)
    nt = None if night is None else np.asarray(night)
    gt = np.zeros(rv.size, bool) if gated is None else np.asarray(gated, bool)
    fin = np.isfinite(rv) & np.isfinite(sigma) & (sigma > 0)
    ok = fin & ~gt
    srows, prows = [], []
    for g in dict.fromkeys(group[fin | gt]):
        sel = ok & (group == g)
        gsel = gt & (group == g)
        ngated = {}
        for s, e in zip(star[gsel], era[gsel], strict=True):
            ngated[(s, e)] = ngated.get((s, e), 0) + 1
        stats = {}
        for s in sorted(set(star[sel])):
            for e in sorted(set(era[sel & (star == s)])):
                m = sel & (star == s) & (era == e)
                y, w = rv[m], 1.0 / sigma[m] ** 2
                if nt is not None:
                    ns, ni = np.unique(nt[m], return_inverse=True)
                    wn = np.bincount(ni, w, ns.size)
                    y, w = np.bincount(ni, w * y, ns.size) / wn, wn
                mean, formal, scatter = _wmean_scatter(y, w)
                stats[(s, e)] = (int(y.size), mean, scatter, formal, int(m.sum()))
        if not stats:
            for (s, e), k in sorted(ngated.items(), key=lambda x: x[0][::-1]):
                srows.append(_gated_row(g, e, "", s, k))
            continue
        eras = sorted({e for _, e in stats})
        if ref_era is not None and str(ref_era) in eras:
            ref = str(ref_era)
        else:
            ref = max(
                eras,
                key=lambda e: (
                    sum(1 for (_, ee) in stats if ee == e),
                    sum(v[0] for (_, ee), v in stats.items() if ee == e),
                ),
            )
        stars = sorted({s for s, _ in stats})
        step = {}
        for (s, e), (n, mean, err, formal, nu) in sorted(stats.items(), key=lambda x: x[0][::-1]):
            row = dict(group=g, era=e, ref_era=ref, star=s, n=n, mean=mean, err=err)
            row.update(n_used=nu, n_gated=ngated.get((s, e), 0), err_formal=formal)
            if (s, ref) in stats:
                r = stats[(s, ref)]
                st = mean - r[1]
                se = 0.0 if e == ref else float(np.hypot(err, r[2]))
                step[(s, e)] = (st, se)
                row.update(step=st, step_err=se)
            else:
                row.update(step=np.nan, step_err=np.nan)
            srows.append(row)
        for (s, e), k in sorted(ngated.items(), key=lambda x: x[0][::-1]):
            if (s, e) not in stats:
                srows.append(_gated_row(g, e, ref, s, k))
        for e in eras:
            if e == ref:
                continue
            for i, a in enumerate(stars):
                for b in stars[i + 1 :]:
                    if (a, e) not in step or (b, e) not in step:
                        continue
                    d = step[(a, e)][0] - step[(b, e)][0]
                    err = float(np.hypot(step[(a, e)][1], step[(b, e)][1]))
                    z = d / err if np.isfinite(err) and err > 0 else np.nan
                    prows.append(
                        dict(
                            group=g,
                            era=e,
                            ref_era=ref,
                            star_a=a,
                            star_b=b,
                            diff=d,
                            err=err,
                            z=z,
                            flag=bool(np.isfinite(z) and abs(z) > nsigma),
                        )
                    )
    return srows, prows


def _gated_row(g, e, ref, s, k):
    nan = float("nan")
    return dict(
        group=g,
        era=e,
        ref_era=ref,
        star=s,
        n=0,
        n_used=0,
        n_gated=k,
        mean=nan,
        err=nan,
        err_formal=nan,
        step=nan,
        step_err=nan,
    )


def format_era_steps(srows, prows) -> str:
    """The :func:`era_steps` table as tab-separated text: one ``star`` row
    per (group, era, star), then one ``pair`` row per (group, era, pair);
    velocities in the input unit (m/s)."""
    cols = (
        "kind group era ref_era star star_b n n_used n_gated mean err err_formal"
        " step step_err diff z flag"
    ).split()
    out = ["\t".join(cols)]

    def f(x):
        if isinstance(x, bool | np.bool_):
            return str(int(x))
        if isinstance(x, float):
            return f"{x:.7g}" if np.isfinite(x) else "nan"
        return str(x)

    for r in srows:
        d = dict(kind="star", **r)
        out.append("\t".join(f(d.get(c, "")) for c in cols))
    for r in prows:
        d = dict(kind="pair", star=r["star_a"], **{k: v for k, v in r.items() if k != "star_a"})
        d["step_err"] = ""
        out.append("\t".join(f(d.get(c, "")) for c in cols))
    return "\n".join(out) + "\n"
