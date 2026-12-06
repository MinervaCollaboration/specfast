"""Per-exposure line-shape (illumination-moment) diagnostic (DESIGN,
"Line-shape diagnostic").

For each (exposure, channel) the block residuals are projected jointly on
the block velocity, the block's local nuisances and a set of shape terms
(:func:`specfast.doppler.fastfit.project_block`, one velocity per block, the
column-scaled SVD solve), and the per-block estimates are combined into one
vector of moments with its full covariance:

- ``dv``: the change of the exposure velocity when the shape terms are fitted
  with it (relative to the engine's block velocities, which are fitted
  without them) [m/s];
- instrument-frame LSF terms acting on star x iodine: ``lsf_width``
  (fractional width change), ``lsf_h3`` and ``lsf_h4`` (Gauss-Hermite
  coefficient changes), ``lsf_shift`` (LSF centroid shift, m/s; NaN with
  flag 2 when it is degenerate with the wavelength solution or the
  velocity, which is the usual case);
- star-frame terms acting on the template only: ``star_broad``
  (d(sigma^2 / 2), (km/s)^2), ``star_skew`` ((km/s)^3), ``star_depth``
  (line-depth scaling).

With the covariance comes a consistency statistic (chi2 of the per-block
estimates about the combined one) and the leakage coefficients
``leak_<term>`` = d v_engine / d term: the velocity a true change of one unit
of the term puts into the engine velocity, which fits no shape terms. Under
the linear model the engine velocity's noise is uncorrelated with the
moments' (it is the joint estimate conditioned on zero shape change), so it
is the natural dependent variable of a regression on them, and ``leak`` is
the slope the model itself predicts.

Generic helpers for the per-visit use: :func:`group_visits` (consecutive
exposures of one target within a gap), :func:`visit_means` (generalized
least-squares means with covariance) and :func:`regress` (per-visit RV
residuals on chosen moments, with errors in both and an extra scatter
term). No instrument constants live here.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence

import numpy as np

from specfast.doppler.fastfit import _lstsq, project_block

__all__ = [
    "DIAG_TERMS",
    "FLAG_DEGENERATE",
    "FLAG_NOT_MODELLED",
    "FLAG_NO_DATA",
    "FLAG_OK",
    "STAR_LSF_TWINS",
    "block_vector",
    "combine_blocks",
    "group_visits",
    "has_reference_lines",
    "project_shape",
    "regress",
    "shape_table",
    "table_vectors",
    "visit_means",
]

#: Terms of the diagnostic, in output order.
DIAG_TERMS = (
    "lsf_width",
    "lsf_h3",
    "lsf_h4",
    "lsf_shift",
    "star_broad",
    "star_skew",
    "star_depth",
)
UNITS = {
    "dv": "m/s",
    "lsf_width": "fraction",
    "lsf_h3": "",
    "lsf_h4": "",
    "lsf_shift": "m/s",
    "star_broad": "(km/s)^2",
    "star_skew": "(km/s)^3",
    "star_depth": "fraction",
}
#: Per-term flags.
FLAG_OK = 0
#: The LSF model has no such freedom (h3, h4, shift... of a Gaussian LSF) in
#: any block.
FLAG_NOT_MODELLED = 1
#: Modelled, but not identifiable: degenerate with the velocity or the
#: nuisances (variance inflation above the threshold) in every block, or in
#: their combination.
FLAG_DEGENERATE = 2
#: No usable block.
FLAG_NO_DATA = 3
FLAG_DOC = "0 ok, 1 not modelled by the LSF, 2 not identifiable (degenerate), 3 no blocks"


#: Star-frame terms that, without a gas cell, are degenerate with the LSF
#: terms of the same parity within an exposure: every line is stellar, so
#: broadening the template and widening the LSF (or skewing either) change
#: every line alike. Only lines that are not the star's (a gas cell; telluric
#: lines are too few) separate them.
STAR_LSF_TWINS = ("star_broad", "star_skew")


def has_reference_lines(model) -> bool:
    """True if the block's model has a gas-cell spectrum (lines that are
    not the star's, imprinted before the LSF)."""
    from specfast.doppler.library import IodineCell

    return any(isinstance(f, IodineCell) for f in model.factors)


def project_shape(
    model,
    params: Mapping,
    ctx,
    data: np.ndarray,
    sigma: np.ndarray,
    local: Sequence[tuple[str, str]],
    terms: Sequence[str] = DIAG_TERMS,
    max_vif: float = 1e4,
    star: str = "star",
    segment_continuum: int | None = None,
) -> dict:
    """The block projection of the diagnostic: :func:`project_block` with
    one velocity per block, the diagnostic's terms and shape-term screening
    (a term whose variance inflation factor exceeds ``max_vif`` is NaN with
    flag 2 and never costs the block its velocity). Without a gas cell the
    star-frame broadening and skew (:data:`STAR_LSF_TWINS`) are not fitted
    (NaN, flag 2): the LSF width and h3 then measure the total line-width and
    skew change, whatever its frame."""
    terms = tuple(terms)
    twins = () if has_reference_lines(model) else tuple(t for t in terms if t in STAR_LSF_TWINS)
    pr = project_block(
        model,
        params,
        ctx,
        data,
        sigma,
        local,
        nseg=1,
        star=star,
        shape_terms=tuple(t for t in terms if t not in twins),
        segment_continuum=segment_continuum,
        min_good_fraction=0.0,
        max_vif=np.inf,
        shape_max_vif=max_vif,
    )
    if twins:
        m0, k = len(pr["shape_names"]), len(twins)
        pad = np.full((m0 + k, m0 + k), np.nan)
        pad[:m0, :m0] = pr["shape_cov"]
        pr["shape_cov"] = pad
        pr["shape_v_cov"] = np.concatenate([pr["shape_v_cov"], np.full((k, 1), np.nan)])
        pr["shape_names"] = [*pr["shape_names"], *twins]
        for t in twins:
            pr["shape"][t] = np.nan
            pr["shape_flag"][t] = FLAG_DEGENERATE
    return pr


def block_vector(proj: Mapping, terms: Sequence[str] = DIAG_TERMS):
    """(x, C, flags) of one block from a one-segment :func:`project_block`
    result: x = [dv, terms...] (NaN where not estimated), C its joint
    covariance, flags per term (0 ok, 1 not modelled, 2 degenerate)."""
    if len(proj["vseg"]) != 1:
        raise ValueError("block_vector needs a one-segment projection (nseg=1)")
    m = len(terms)
    x = np.full(m + 1, np.nan)
    C = np.full((m + 1, m + 1), np.nan)
    flags = np.full(m, FLAG_NOT_MODELLED, np.int16)
    x[0] = float(proj["vseg"][0]) - float(proj["v_block"])
    C[0, 0] = float(np.asarray(proj["vseg_cov"])[0, 0])
    names = list(proj["shape_names"])
    sflag = proj.get("shape_flag", {})
    pos = [names.index(t) if t in names else -1 for t in terms]
    for a, ia in enumerate(pos):
        if ia < 0:
            continue
        flags[a] = sflag.get(terms[a], FLAG_OK if np.isfinite(proj["shape"][terms[a]]) else 2)
        x[a + 1] = proj["shape"][terms[a]]
        C[a + 1, 0] = C[0, a + 1] = np.asarray(proj["shape_v_cov"])[ia, 0]
        for b, ib in enumerate(pos):
            if ib >= 0:
                C[a + 1, b + 1] = np.asarray(proj["shape_cov"])[ia, ib]
    return x, C, flags


def _whiten(x, C, rtol=1e-12):
    """Rows (W, W x) with W^T W the (pseudo-)inverse of C on the finite
    components of x; also the selected component indices."""
    s = np.where(np.isfinite(x) & np.isfinite(np.diag(C)) & (np.diag(C) > 0))[0]
    if s.size == 0:
        return np.zeros((0, x.size)), np.zeros(0), s
    Cs = C[np.ix_(s, s)]
    if not np.all(np.isfinite(Cs)):
        return np.zeros((0, x.size)), np.zeros(0), s
    lam, V = np.linalg.eigh(0.5 * (Cs + Cs.T))
    keep = lam > rtol * max(lam.max(), 0.0)
    if not keep.any():
        return np.zeros((0, x.size)), np.zeros(0), s
    Ws = (V[:, keep] / np.sqrt(lam[keep])).T
    W = np.zeros((Ws.shape[0], x.size))
    W[:, s] = Ws
    return W, Ws @ x[s], s


def _gls_mean(xs, Cs):
    """Generalized least-squares common mean of vectors ``xs`` (n, k) with
    covariances ``Cs`` (n, k, k); NaN components are skipped. Returns (mean,
    cov, identifiable, chi2, dof)."""
    k = xs.shape[1]
    rows, rhs = [], []
    for x, C in zip(xs, Cs, strict=True):
        W, r, _ = _whiten(np.asarray(x, float), np.asarray(C, float))
        if W.shape[0]:
            rows.append(W)
            rhs.append(r)
    if not rows:
        return np.full(k, np.nan), np.full((k, k), np.nan), np.zeros(k, bool), np.nan, 0
    X = np.concatenate(rows)
    r = np.concatenate(rhs)
    coef, cov, ident, _ = _lstsq(X, r)
    res = r - X @ np.nan_to_num(coef)
    dof = int(X.shape[0] - ident.sum())
    return coef, cov, ident, float(res @ res), dof


def _leak(cov, ident):
    """d v_restricted / d term = -C_vs C_ss^-1 on the identifiable terms."""
    m = cov.shape[0] - 1
    out = np.full(m, np.nan)
    s = np.where(ident[1:])[0]
    if not ident[0] or s.size == 0:
        return out
    Css = cov[np.ix_(s + 1, s + 1)]
    Cvs = cov[0, s + 1]
    try:
        out[s] = -np.linalg.solve(Css, Cvs)
    except np.linalg.LinAlgError:
        out[s] = -np.linalg.pinv(Css) @ Cvs
    return out


def combine_blocks(blocks: Sequence[tuple], terms: Sequence[str] = DIAG_TERMS) -> dict:
    """Combine per-block (x, C, flags) of one (exposure, channel) into one
    vector: the generalized least-squares common value of [dv, terms...]
    over blocks. Returns {"x", "cov", "flags", "leak", "chi2", "dof",
    "nblocks"}; chi2 is that of the block estimates about the combination
    (dof = rows used minus identified parameters), the consistency check of
    a common shape change across the blocks."""
    m = len(terms)
    if not blocks:
        return dict(
            x=np.full(m + 1, np.nan),
            cov=np.full((m + 1, m + 1), np.nan),
            flags=np.full(m, FLAG_NO_DATA, np.int16),
            leak=np.full(m, np.nan),
            chi2=np.nan,
            dof=0,
            nblocks=0,
        )
    xs = np.array([b[0] for b in blocks], float)
    Cs = np.array([b[1] for b in blocks], float)
    fl = np.array([b[2] for b in blocks], np.int16)
    x, cov, ident, chi2, dof = _gls_mean(xs, Cs)
    flags = np.where(np.all(fl == FLAG_NOT_MODELLED, axis=0), FLAG_NOT_MODELLED, FLAG_OK)
    flags = np.where((flags == FLAG_OK) & ~ident[1:], FLAG_DEGENERATE, flags).astype(np.int16)
    x = np.where(ident, x, np.nan)
    return dict(
        x=x,
        cov=cov,
        flags=flags,
        leak=_leak(cov, ident),
        chi2=chi2,
        dof=dof,
        nblocks=len(blocks),
    )


def shape_table(records: Iterable[Mapping], terms: Sequence[str] = DIAG_TERMS):
    """One row per (exposure, channel) from per-block records.

    Each record: ``file``, ``channel``, ``proj`` (a one-segment projection,
    :func:`project_shape`; None for a block without one) and optionally
    ``target``, ``mjd_mid_utc``, ``v``, ``v_err`` (copied from the first
    block of the exposure). Columns: file, channel, target, mjd_mid_utc, v,
    v_err, nblocks (with a projection), dv, dv_err, then per term ``<t>``,
    ``<t>_err``, ``<t>_flag``, ``leak_<t>``, then ``cov`` (flattened (1 + m)^2
    covariance in the order of meta COVORDER), chi2, dof, chi2r. Returns an
    astropy Table."""
    from astropy.table import Table

    groups: dict = {}
    info: dict = {}
    for rec in records:
        key = (str(rec["file"]), str(rec["channel"]))
        groups.setdefault(key, [])
        info.setdefault(key, rec)
        if rec.get("proj") is not None:
            groups[key].append(block_vector(rec["proj"], terms))
    rows = []
    for key in sorted(groups):
        c = combine_blocks(groups[key], terms)
        rec = info[key]
        err = np.sqrt(np.clip(np.diag(c["cov"]), 0, None))
        err = np.where(np.isfinite(c["x"]), err, np.nan)
        r = dict(
            file=key[0],
            channel=key[1],
            target=str(rec.get("target", "")),
            mjd_mid_utc=float(rec.get("mjd_mid_utc", np.nan)),
            v=float(rec.get("v", np.nan)),
            v_err=float(rec.get("v_err", np.nan)),
            nblocks=int(c["nblocks"]),
            dv=float(c["x"][0]),
            dv_err=float(err[0]),
        )
        for a, t in enumerate(terms):
            r[t] = float(c["x"][a + 1])
            r[f"{t}_err"] = float(err[a + 1])
            r[f"{t}_flag"] = int(c["flags"][a])
            r[f"leak_{t}"] = float(c["leak"][a])
        r["cov"] = np.asarray(c["cov"], float).ravel()
        r["chi2"] = float(c["chi2"])
        r["dof"] = int(c["dof"])
        r["chi2r"] = float(c["chi2"] / c["dof"]) if c["dof"] > 0 else np.nan
        rows.append(r)
    m = len(terms)
    if rows:
        t = Table(rows=rows)
    else:
        t = Table(names=("file", "channel"), dtype=(str, str))
    t.meta["TERMS"] = ",".join(terms)
    t.meta["COVORDER"] = ",".join(("dv", *terms))
    t.meta["NCOV"] = m + 1
    t.meta["FLAGS"] = FLAG_DOC
    t.meta["UNITS"] = ",".join(f"{k}={UNITS.get(k, '')}" for k in ("dv", *terms))
    t.meta["DV"] = "velocity change when the shape terms are fitted too [m/s]"
    t.meta["LEAK"] = "d v_engine / d term: velocity a unit term change puts in v"
    t.meta["CHI2"] = "block estimates about the exposure combination"
    return t


def table_vectors(table, terms: Sequence[str], with_dv: bool = False):
    """(x (n, k), cov (n, k, k)) of chosen terms (and dv first if
    ``with_dv``) from a :func:`shape_table` table."""
    order = str(table.meta["COVORDER"]).split(",")
    names = (["dv"] if with_dv else []) + list(terms)
    idx = [order.index(n) for n in names]
    k = len(order)

    def col(n):  # masked (NaN read back from FITS) -> NaN
        return np.ma.filled(np.ma.asarray(table[n], dtype=float), np.nan)

    full = col("cov").reshape(len(table), k, k)
    x = np.column_stack([col(n) for n in names])
    return x, full[:, idx][:, :, idx]


# ------------------------------------------------------------------ visits
def group_visits(time: np.ndarray, target: Sequence, gap: float) -> np.ndarray:
    """Visit labels (0, 1, ... in time order) for exposures at ``time``
    (any unit; ``gap`` in the same unit): a new visit starts when the
    target differs from the previous exposure's (in time order, over all
    targets) or the time since it exceeds ``gap``. Exposures at the same
    time of the same target (e.g. several channels) share a visit."""
    t = np.asarray(time, float)
    tg = np.asarray([str(x) for x in target])
    order = np.lexsort((tg, t))
    lab = np.zeros(t.size, int)
    v = -1
    prev_t, prev_g = None, None
    for i in order:
        if prev_t is None or tg[i] != prev_g or t[i] - prev_t > gap:
            v += 1
        lab[i] = v
        prev_t, prev_g = t[i], tg[i]
    return lab


def visit_means(groups: Sequence, x: np.ndarray, cov=None, err=None) -> dict:
    """Generalized least-squares mean per group of vectors ``x`` (n, k) (or
    values (n,)) with covariances ``cov`` (n, k, k) or independent errors
    ``err`` (n, k). NaN components are skipped. Returns {"groups" (unique
    labels, sorted), "mean" (g, k), "cov" (g, k, k), "err" (g, k), "n" (g,),
    "chi2" (g,), "dof" (g,)}: chi2 of the members about their mean (dof =
    values used minus identified components), to compare with the scatter
    a visit-level excess would add."""
    x = np.asarray(x, float)
    scalar = x.ndim == 1
    if scalar:
        x = x[:, None]
    n, k = x.shape
    if cov is None:
        if err is None:
            raise ValueError("visit_means needs cov or err")
        e = np.asarray(err, float).reshape(n, k)
        cov = np.zeros((n, k, k))
        cov[:, np.arange(k), np.arange(k)] = e**2
    cov = np.asarray(cov, float).reshape(n, k, k)
    g = np.asarray(groups)
    keys = np.unique(g)
    out = dict(
        groups=keys,
        mean=np.full((keys.size, k), np.nan),
        cov=np.full((keys.size, k, k), np.nan),
        err=np.full((keys.size, k), np.nan),
        n=np.zeros(keys.size, int),
        chi2=np.full(keys.size, np.nan),
        dof=np.zeros(keys.size, int),
    )
    for j, key in enumerate(keys):
        s = g == key
        mu, C, ident, chi2, dof = _gls_mean(x[s], cov[s])
        out["mean"][j] = np.where(ident, mu, np.nan)
        out["cov"][j] = C
        out["err"][j] = np.where(ident, np.sqrt(np.clip(np.diag(C), 0, None)), np.nan)
        out["n"][j] = int(s.sum())
        out["chi2"][j], out["dof"][j] = chi2, dof
    if scalar:
        out["mean"], out["err"] = out["mean"][:, 0], out["err"][:, 0]
    return out


# -------------------------------------------------------------- regression
def regress(
    y: np.ndarray,
    y_err: np.ndarray,
    X: np.ndarray,
    X_cov: np.ndarray | None = None,
    xy_cov: np.ndarray | None = None,
    names: Sequence[str] | None = None,
    intercept: bool = True,
    tau: float | str = "chi2",
    errors: str = "model",
    max_iter: int = 200,
) -> dict:
    """Regression of ``y`` (e.g. per-visit RV residuals, (n,)) on chosen
    moments ``X`` ((n, p) or (n,)), with errors in both:

        y_i = a + x_i . beta + e_i,   X_i = x_i + d_i (measured moments),
        var(e_i) = y_err_i^2 + tau^2,  cov(d_i) = X_cov_i,
        cov(d_i, y noise) = xy_cov_i.

    ``X_cov`` (n, p, p), or (n, p) / (n,) variances, is the moments' error
    covariance; ``xy_cov`` (n, p) the covariance of the y error with the
    moments' (zero for the engine velocity, see the module doc). The
    estimator is weighted least squares corrected for the moments' noise
    (the normal matrix minus sum w_i X_cov_i, the right-hand side minus sum
    w_i xy_cov_i), with weights 1 / (y_err^2 + tau^2 + beta^T X_cov beta -
    2 beta . xy_cov) iterated to convergence; it is unbiased where plain
    least squares would attenuate the slope. ``tau``: the extra scatter of y,
    fixed (a number, same unit as y; e.g. a pre-registered value), or
    ``"chi2"``: the value making the reduced chi2 1 (0 if it is already
    below 1). ``errors``: ``"model"`` (B^-1 (A^T W A) B^-1, B the corrected
    normal matrix) or ``"sandwich"`` (heteroscedasticity-robust, scaled by
    n / (n - q)). Rows with a non-finite value are dropped.

    Returns {"names", "coef", "cov", "err", "z", "tau", "chi2", "dof", "n",
    "used", "converged"}; coef = [a, beta...] (intercept first, named
    "intercept") or beta. Raises ValueError when the corrected normal matrix
    is not positive definite (moment noise comparable to the moments'
    spread: the slope is not identifiable)."""
    from scipy.optimize import brentq

    if errors not in ("model", "sandwich"):
        raise ValueError(f"errors must be model or sandwich, got {errors!r}")
    y = np.asarray(y, float)
    e = np.asarray(y_err, float)
    X = np.asarray(X, float)
    if X.ndim == 1:
        X = X[:, None]
    n, p = X.shape
    if X_cov is None:
        Cx = np.zeros((n, p, p))
    else:
        Cx = np.asarray(X_cov, float)
        if Cx.ndim < 3:  # variances, (n,) or (n, p)
            d = np.zeros((n, p, p))
            d[:, np.arange(p), np.arange(p)] = Cx.reshape(n, p)
            Cx = d
        Cx = Cx.reshape(n, p, p)
    cxy = np.zeros((n, p)) if xy_cov is None else np.asarray(xy_cov, float).reshape(n, p)
    used = (
        np.isfinite(y)
        & np.isfinite(e)
        & (e >= 0)
        & np.all(np.isfinite(X), axis=1)
        & np.all(np.isfinite(Cx.reshape(n, -1)), axis=1)
        & np.all(np.isfinite(cxy), axis=1)
    )
    y, e, X, Cx, cxy = y[used], e[used], X[used], Cx[used], cxy[used]
    nu = y.size
    o = 1 if intercept else 0
    A = np.column_stack([np.ones(nu), X]) if intercept else X
    q = A.shape[1]
    labels = (["intercept"] if intercept else []) + list(
        names if names is not None else [f"x{j}" for j in range(p)]
    )
    if nu <= q:
        raise ValueError(f"regress: {nu} usable rows for {q} coefficients")
    dof = nu - q

    def solve(t2):
        beta = np.zeros(p)
        ok = False
        for _ in range(max_iter):
            v = e**2 + t2 + np.einsum("i,nij,j->n", beta, Cx, beta) - 2 * cxy @ beta
            w = 1.0 / np.maximum(v, 1e-300)
            W = (A * w[:, None]).T @ A
            B = W.copy()
            B[o:, o:] -= np.einsum("n,nij->ij", w, Cx)
            g = (A * w[:, None]).T @ y
            g[o:] -= w @ cxy
            if np.any(np.linalg.eigvalsh(0.5 * (B + B.T)) <= 0):
                raise ValueError("regress: corrected normal matrix not positive definite")
            c = np.linalg.solve(B, g)
            step = c[o:] - beta
            beta = c[o:]
            if np.all(np.abs(step) <= 1e-10 * (1 + np.abs(beta))):
                ok = True
                break
        r = y - A @ c
        return c, B, W, w, r, float(np.sum(w * r * r)), ok

    if tau == "chi2":
        t2 = 0.0
        if solve(0.0)[5] > dof:
            hi = max(float(np.var(y)), float(np.max(e**2)), 1e-30)
            while solve(hi)[5] > dof:
                hi *= 4
            t2 = brentq(lambda s: solve(s)[5] - dof, 0.0, hi, xtol=1e-12 * hi, rtol=1e-10)
    else:
        t2 = float(tau) ** 2
    c, B, W, w, r, chi2, ok = solve(t2)
    Bi = np.linalg.inv(B)
    if errors == "model":
        cov = Bi @ W @ Bi
    else:
        psi = w[:, None] * A * r[:, None]
        psi[:, o:] += w[:, None] * (np.einsum("nij,j->ni", Cx, c[o:]) - cxy)
        cov = Bi @ (psi.T @ psi) @ Bi * nu / dof
    cov = 0.5 * (cov + cov.T)
    err = np.sqrt(np.clip(np.diag(cov), 0, None))
    return dict(
        names=labels,
        coef=c,
        cov=cov,
        err=err,
        z=c / np.where(err > 0, err, np.nan),
        tau=float(np.sqrt(t2)),
        chi2=chi2,
        dof=dof,
        n=nu,
        used=used,
        converged=ok,
    )
