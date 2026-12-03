"""Surface-component mixture vs a single temperature shift for NEID solar activity RVs.

    python neid_spotmix.py --solar E1.npz:pre E2.npz:post ... --lines lines_ext.npz
        --ref-template t_ref.npz --sunspots SN_d_tot_V2.0.csv --phoenix DIR
        --srs DIR --out-dir DIR [--n-boot 2000] [--n-splits 20]

Inputs: the weak-line study's ``neid_lbl.py measure --depth`` outputs (per
template era), its extended line list and reference coadd, the SILSO daily
sunspot number, PHOENIX-ACES HiRes spectra (Husser et al. 2013; 4000, 4300,
4600, 5400, 5700, 5800, 5900 K, log g 4.5, [Fe/H] 0) and NOAA/SWPC daily
Solar Region Summaries (``srs_YYYY-MM-DD.txt``, one per issue date).

Per day, the lines' depth changes are fitted as a linear mixture of
component depth responses (umbra, penumbra, two-temperature spot, an
empirical CaHK-learnt activity spectrum, or the single PHOENIX dT); the
daily RV is then regressed on the fitted covering fractions, cross-fitted
between day halves. Tests and decision rules: ``studies/spotmix/README.md``.
Writes ``results.json`` and ``series.npz``.
"""

from __future__ import annotations

import argparse
import datetime
import glob
import json
import os
import re

import numpy as np
from neid_lineatlas import MAX_SIG, MIN_FWHM, TELL_MAX, sunspots, zero_and_clip
from neid_weaklines import (
    broaden,
    centred,
    ci,
    daily,
    day_attributes,
    load,
    pearson,
    theory_coeffs,
)
from scipy.ndimage import maximum_filter1d, uniform_filter1d

from specfast.conventions import C_MPS
from specfast.linestats import excess_ml, group_means

T_Q = 5800  # quiet photosphere model (closest PHOENIX grid point to 5772 K)
PEN_PER_UMB = 4.0  # penumbra / umbra area ratio of the two-temperature spot
SPOT_CONTRAST = 0.32  # 1 - (spot flux / quiet flux), area-weighted U + P at 5500 A
LD_U = 0.6  # linear limb darkening (visible)
V_EQ = 2.0e3  # m/s, solar equatorial rotation (sidereal)
MIXTURES = {
    "E": ["E"],
    "S": ["S"],
    "U": ["U"],
    "S+E": ["S", "E"],
    "T+U": ["T", "U"],
    "U+P+E": ["U", "P", "E"],
}
PRIOR = {"U": 1e-2, "P": 4e-2, "S": 5e-2, "T": 20.0}  # ridge widths (10x plausible daily range)


# ----------------------------------------------------------------------------- bases
def _phx(phx_dir, t):
    from astropy.io import fits

    return fits.getdata(
        os.path.join(phx_dir, f"lte0{t}-4.50-0.0.PHOENIX-ACES-AGSS-COND-2011-HiRes.fits")
    ).astype(float)


def component_bases(ll, tref, phx_dir, temps, sig_kms=2.5, voff=None):
    """Per line: depth response D (per unit disk fraction) and velocity leakage A
    (m/s per unit disk fraction) of replacing quiet photosphere (5800 K) by a
    component at temperature T; plus the linear d/dT basis ('T', per K)."""
    from astropy.io import fits

    w = fits.getdata(os.path.join(phx_dir, "WAVE_PHOENIX-ACES-AGSS-COND-2011.fits")).astype(float)
    sel = (w > 3750) & (w < 8100)
    w = w[sel]
    raw = {t: _phx(phx_dir, t)[sel] for t in set(temps) | {5700, T_Q, 5900}}
    dl = np.median(np.diff(np.log(w)))
    nwin = int(60e3 / C_MPS / dl)
    norm, cont = {}, {}
    for t, f in raw.items():
        env = np.maximum(uniform_filter1d(maximum_filter1d(f, nwin), nwin), f)
        g, fb = broaden(w, f / env, sig_kms)
        norm[t] = fb
        # continuum level smoothed over ~600 km/s
        cont[t] = uniform_filter1d(np.interp(g, np.log(w), env), int(600e3 / 200.0))
    if voff is None:
        vs = np.arange(-2000, 2001, 50.0)
        cc = np.zeros(vs.size)
        for oi in range(20, 60, 5):
            gr, tm = tref["grid"][oi], tref["tmpl"][oi]
            ok = np.isfinite(tm)
            for k, v in enumerate(vs):
                cc[k] += np.corrcoef(np.interp(np.log(gr[ok]) - v / C_MPS, g, norm[T_Q]), tm[ok])[
                    0, 1
                ]
        voff = float(vs[np.argmax(cc)])
    q = np.clip(norm[T_Q], 1e-3, None)
    delta = {}
    for t in temps:
        delta[t] = (cont[t] / cont[T_Q]) * (norm[t] / q - 1.0)
    delta["T"] = (
        np.log(np.clip(norm[5900], 1e-3, None)) - np.log(np.clip(norm[5700], 1e-3, None))
    ) / 200.0
    keys = list(delta)
    D = {k: np.full(ll["center"].size, np.nan) for k in keys}
    A = {k: np.full(ll["center"].size, np.nan) for k in keys}
    om = ll["order_m"]
    for oi, m in enumerate(tref["orders_m"]):
        sl = np.where(om == m)[0]
        if sl.size == 0:
            continue
        gr, tm = tref["grid"][oi], tref["tmpl"][oi]
        ok = np.isfinite(tm)
        tp = np.gradient(np.where(ok, tm, 1.0), gr)
        gg = np.where(ok, -(gr / C_MPS) * tp, 0.0)
        wgt = np.where(ok & (tm > 0), 1.0 / np.where(ok & (tm > 0), tm, 1.0), 0.0)
        x = np.log(gr) - voff / C_MPS
        dF = {k: np.where(ok, tm * np.interp(x, g, delta[k]), 0.0) for k in keys}
        for i in sl:
            j = (gr >= ll["lo"][i]) & (gr < ll["hi"][i]) & ok
            if j.sum() < 3:
                continue
            h = tm[j] - tm[j].max()
            hh = np.sum(wgt[j] * h**2)
            den = np.sum(wgt[j] * gg[j] ** 2)
            for k in keys:
                if hh > 0:
                    D[k][i] = np.sum(wgt[j] * h * dF[k][j]) / hh
                A[k][i] = np.sum(wgt[j] * gg[j] * dF[k][j]) / den
    cont_ratio = {
        t: float(np.median((cont[t] / cont[T_Q])[(g > np.log(5400)) & (g < np.log(5600))]))
        for t in temps
    }
    return D, A, dict(voff_ms=voff, broadening_kms=sig_kms, cont_ratio_5500=cont_ratio)


# ----------------------------------------------------------------------------- fits
def day_fit(Y, E, idx, cols, prior, clip=5.0, n_iter=3):
    """Per day robust weighted LS of the line depth changes on [1, cols...] with
    a Gaussian ridge prior (width per column, inf = none) on the non-intercept
    coefficients. Returns coef (nd, p), err (nd, p), median coefficient
    correlation matrix."""
    nd = Y.shape[0]
    X = np.column_stack([np.ones(idx.size)] + [c[idx] for c in cols])
    p = X.shape[1]
    pr = np.array([np.inf] + list(prior))
    R = np.diag(np.where(np.isfinite(pr), 1.0 / pr, 0.0))[1:]
    coef = np.full((nd, p), np.nan)
    err = np.full((nd, p), np.nan)
    corr = []
    good = np.all(np.isfinite(X), axis=1)
    for d in range(nd):
        y, e = Y[d, idx], E[d, idx]
        ok = good & np.isfinite(y) & np.isfinite(e) & (e > 0)
        use = ok.copy()
        for _ in range(n_iter + 1):
            sw = 1.0 / e[use]
            Aa = np.vstack([X[use] * sw[:, None], R])
            b = np.concatenate([y[use] * sw, np.zeros(p - 1)])
            c, *_ = np.linalg.lstsq(Aa, b, rcond=None)
            z = np.where(ok, (y - X @ c) / e, np.nan)
            mad = 1.4826 * np.nanmedian(np.abs(z))
            use = ok & (np.abs(np.nan_to_num(z, nan=np.inf)) < clip * max(mad, 1.0))
        cov = np.linalg.pinv(Aa.T @ Aa) * max(mad, 1.0) ** 2
        coef[d] = c
        err[d] = np.sqrt(np.diag(cov))
        s = np.sqrt(np.diag(cov))
        corr.append(cov / np.outer(s, s))
    return coef, err, np.median(np.array(corr), axis=0)


def ols_slopes(X, y):
    ok = np.all(np.isfinite(X), axis=1) & np.isfinite(y)
    b, *_ = np.linalg.lstsq(X[ok], y[ok], rcond=None)
    return b


def loo_rms(X, y):
    ok = np.all(np.isfinite(X), axis=1) & np.isfinite(y)
    X, y = X[ok], y[ok]
    res = []
    for i in range(y.size):
        m = np.arange(y.size) != i
        b, *_ = np.linalg.lstsq(X[m], y[m], rcond=None)
        res.append(y[i] - X[i] @ b)
    return float(np.sqrt(np.mean(np.square(res))))


def rms(x):
    return float(np.sqrt(np.nanmean(np.square(x))))


# ----------------------------------------------------------------------------- SRS
def parse_srs(path):
    """Regions with sunspots: list of (lat_deg, cmd_deg, area_msh); valid date."""
    txt = open(path, errors="replace").read()
    m = re.search(r"Issued:\s*(\d{4}) (\w{3}) (\d{2})", txt)
    if not m:
        return None, []
    issued = datetime.datetime.strptime(" ".join(m.groups()), "%Y %b %d").date()
    sec = txt.split("I.  Regions with Sunspots", 1)
    if len(sec) < 2:
        return issued, []
    body = sec[1].split("IA.", 1)[0]
    regs = []
    for line in body.splitlines():
        mm = re.match(r"\s*\d{4,5}\s+([NS])(\d{2})([EW])(\d{2})\s+\d+\s+(\d{4})", line)
        if mm:
            ns, lat, ew, cmd, area = mm.groups()
            regs.append(
                (
                    float(lat) * (1 if ns == "N" else -1),
                    float(cmd) * (1 if ew == "W" else -1),
                    float(area),
                )
            )
    return issued, regs


def b0_deg(date):
    doy = date.timetuple().tm_yday
    return 7.25 * np.sin(2 * np.pi * (doy - 158) / 365.25)


def srs_series(srs_dir, ud):
    """Per observing day: total corrected area (MSH), projected limb-darkened
    disk fraction of spots, and the predicted rotational spot RV (m/s)."""
    files = {}
    for f in glob.glob(os.path.join(srs_dir, "srs_*.txt")):
        iss, regs = parse_srs(f)
        if iss is not None:
            files[iss] = regs
    area = np.full(ud.size, np.nan)
    fproj = np.full(ud.size, np.nan)
    rv = np.full(ud.size, np.nan)
    ldmean = 1 - LD_U / 3
    for i, d in enumerate(ud):
        day = datetime.date.fromisoformat(str(d))
        iss = day + datetime.timedelta(days=1)  # valid at 2400 UT of the observing day
        if iss not in files:
            continue
        b0 = np.radians(b0_deg(day))
        a = fp = v = 0.0
        for lat, cmd, ar in files[iss]:
            la, ph = np.radians(lat), np.radians(cmd)
            mu = np.sin(b0) * np.sin(la) + np.cos(b0) * np.cos(la) * np.cos(ph)
            a += ar
            if mu <= 0:
                continue
            w = 2e-6 * ar * mu * (1 - LD_U * (1 - mu)) / ldmean
            omega = (
                1 - 0.16 * np.sin(la) ** 2 - 0.12 * np.sin(la) ** 4
            )  # relative differential rotation
            vlos = V_EQ * omega * np.cos(la) * np.sin(ph) * np.cos(b0)
            fp += w
            v += -SPOT_CONTRAST * w * vlos
        area[i], fproj[i], rv[i] = a, fp, v
    return dict(area=area, fproj=fproj, rv=rv)


# ----------------------------------------------------------------------------- main
def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    p.add_argument("--solar", nargs="+", required=True)
    p.add_argument("--lines", required=True)
    p.add_argument("--ref-template", required=True)
    p.add_argument("--sunspots", required=True)
    p.add_argument("--phoenix", required=True)
    p.add_argument("--srs", required=True)
    p.add_argument("--out-dir", required=True)
    p.add_argument("--n-boot", type=int, default=2000)
    p.add_argument("--n-splits", type=int, default=20)
    a = p.parse_args(argv)
    os.makedirs(a.out_dir, exist_ok=True)
    rng = np.random.default_rng(20261129)
    res, series = {}, {}

    llx = np.load(a.lines)
    sol, _ = load(a.solar, llx)
    ll = {k: llx[k][sol["cols"]] for k in llx.files}
    day = sol["date"]
    A = day_attributes(sol, sunspots(a.sunspots))
    ud, zp = A["ud"], A["zp"]
    nd = ud.size
    r = zero_and_clip(sol["vel"], sol["sig"], sol["zp_era"])
    sig = sol["sig"]
    frac = np.isfinite(r).mean(axis=0)
    sig_med = np.nanmedian(sig, axis=0)
    depth = ll["depth"]
    base = (sol["tell_max"] < TELL_MAX) & (frac >= 0.9) & (ll["fwhm"] >= MIN_FWHM)
    clean = base & (depth >= 0.03) & (sig_med <= MAX_SIG)
    clean_idx = np.where(clean)[0]
    Dc, Ec = daily(r, sig, day, clean_idx)
    rv = centred(Dc, Ec, zp)
    res["n_days"] = int(nd)
    res["n_frames"] = int(day.size)
    res["n_clean"] = int(clean.sum())
    res["rv_rms_none"] = rms(rv)
    del sol["vel"], sol["vel2"], sol["sig2"]
    rd = zero_and_clip(sol["dep"], sol["dep_sig"], sol["zp_era"])
    _, Yd, Ed = group_means(day, rd, sol["dep_sig"])
    del rd, sol["dep"]
    print("loaded", nd, "days", flush=True)

    tref = np.load(a.ref_template)
    temps = [4000, 4300, 4600, 5400]
    Dk, Ak, info = component_bases(ll, tref, a.phoenix, temps)
    res["phoenix"] = info
    # T: exactly the weak-line study's PHOENIX dT depth response and leakage
    aT_wl, dT_wl, info_wl, _ = theory_coeffs(None, ll, tref, a.phoenix, sig_kms=2.5)
    res["phoenix_T"] = info_wl
    res["basis_T_vs_weaklines_corr"] = pearson(Dk["T"], dT_wl)
    Dk["T"], Ak["T"] = dT_wl, aT_wl
    Dk["U"], Ak["U"] = Dk[4300], Ak[4300]
    Dk["P"], Ak["P"] = Dk[5400], Ak[5400]
    fu = 1 / (1 + PEN_PER_UMB)
    Dk["S"] = fu * Dk["U"] + (1 - fu) * Dk["P"]
    Ak["S"] = fu * Ak["U"] + (1 - fu) * Ak["P"]
    sets = {
        "depthfit_all": np.where(base & np.isfinite(Dk["T"]) & np.isfinite(Dk[4000]))[0],
        "depthfit_clean": np.where(clean & np.isfinite(Dk["T"]) & np.isfinite(Dk[4000]))[0],
    }
    res["n_depthfit"] = {k: int(v.size) for k, v in sets.items()}
    wv = 1 / sig_med[clean_idx] ** 2
    res["basis_summary"] = {
        str(k): dict(
            D_median=float(np.nanmedian(Dk[k][sets["depthfit_all"]])),
            D_p90_abs=float(np.nanpercentile(np.abs(Dk[k][sets["depthfit_all"]]), 90)),
            A_wmean_ms=float(
                np.nansum(wv * Ak[k][clean_idx]) / np.nansum(wv[np.isfinite(Ak[k][clean_idx])])
            ),
        )
        for k in ("U", "P", "S", "T", 4000, 4600)
    }
    # cosine similarity of bases over the depth-fit lines (inverse-variance weighted)
    ii = sets["depthfit_all"]
    wd = 1 / np.nanmedian(Ed[:, ii], axis=0) ** 2

    def cos(x, y):
        return float(np.nansum(wd * x * y) / np.sqrt(np.nansum(wd * x * x) * np.nansum(wd * y * y)))

    res["basis_cosine"] = {
        f"{x}|{y}": cos(Dk[x][ii], Dk[y][ii])
        for x, y in (("U", "P"), ("U", "T"), ("P", "T"), ("S", "T"))
    }

    halves = A["halves"]
    hk = A["hk_c"]
    ssn = centred(A["act"], None, zp)

    def e_basis(train, idx):
        x = hk[train]
        y = Yd[train][:, idx]
        e = Ed[train][:, idx]
        ok = np.isfinite(y) & np.isfinite(e) & np.isfinite(x)[:, None]
        w = np.where(ok, 1 / np.where(ok, e, 1) ** 2, 0)
        xx = x[:, None]
        return np.where(
            np.sum(w * xx**2, axis=0) > 0,
            np.sum(w * np.nan_to_num(xx * y), axis=0)
            / np.maximum(np.sum(w * xx**2, axis=0), 1e-300),
            np.nan,
        )

    def fit_mixture(comps, idx, Ebas_full=None):
        cols, prior = [], []
        for c in comps:
            if c == "E":
                cols.append(Ebas_full)
                prior.append(30 * np.nanstd(hk))
            else:
                cols.append(Dk[c])
                prior.append(PRIOR.get(c, 5e-2))
        cf, er, corr = day_fit(Yd, Ed, idx, cols, prior)
        f = np.column_stack([centred(cf[:, k], er[:, k], zp) for k in range(1, cf.shape[1])])
        return f, er[:, 1:], corr

    def crossfit(regs_of_half, hv):
        """regs_of_half[h] = (nd, p) regressors built with training half h;
        returns pooled out-of-sample residual RV."""
        pooled = np.full(nd, np.nan)
        for h in (0, 1):
            tr = hv == h
            X = regs_of_half[h]
            b = ols_slopes(X[tr], rv[tr])
            ev = ~tr
            pooled[ev] = rv[ev] - np.nan_to_num(X[ev]) @ b
        return pooled

    def run_split(hv, idx, keep=False):
        out = {}
        regs = {}
        regs["CaHK"] = [hk[:, None]] * 2
        regs["SSN"] = [ssn[:, None]] * 2
        fT, eT, _ = fit_mixture(["T"], idx)
        regs["T"] = [fT] * 2
        extra = {"T": dict(f=fT, err=eT)}
        Eb = [e_basis(hv == h, np.arange(Yd.shape[1])) for h in (0, 1)]
        for name, comps in MIXTURES.items():
            if "E" in comps:
                fs = [fit_mixture(comps, idx, Eb[h]) for h in (0, 1)]
                regs[name] = [fs[0][0], fs[1][0]]
                extra[name] = dict(f=fs, corr=[fs[0][2], fs[1][2]])
            else:
                f, e, corr = fit_mixture(comps, idx)
                regs[name] = [f, f]
                extra[name] = dict(f=f, err=e, corr=corr)
        pooled = {k: crossfit(v, hv) for k, v in regs.items()}
        pooled["none"] = rv.copy()
        # best mixture chosen on the training half (LOO rms within it)
        best = np.full(nd, np.nan)
        chosen = []
        for h in (0, 1):
            tr = hv == h
            sc = {m: loo_rms(regs[m][h][tr], rv[tr]) for m in MIXTURES}
            m = min(sc, key=sc.get)
            chosen.append(m)
            X = regs[m][h]
            b = ols_slopes(X[tr], rv[tr])
            best[~tr] = rv[~tr] - np.nan_to_num(X[~tr]) @ b
        pooled["best_mixture"] = best
        out["pooled"] = pooled
        out["chosen"] = chosen
        if keep:
            out["regs"] = regs
            out["extra"] = extra
        return out

    def boot(pooled, ref, groups):
        d = []
        for _ in range(a.n_boot):
            ug = np.unique(groups)
            pick = rng.choice(ug, ug.size)
            i = np.concatenate([np.where(groups == g)[0] for g in pick])
            d.append(rms(pooled[i]) - rms(ref[i]))
        return ci(d)

    dayid = np.arange(nd)
    for setname, idx in sets.items():
        main_run = run_split(halves, idx, keep=(setname == "depthfit_all"))
        P = main_run["pooled"]
        tab = {}
        for k, v in P.items():
            tab[k] = dict(
                rms=rms(v),
                ml_excess=float(excess_ml(v, Ec)),
                diff_vs_none=rms(v) - rms(P["none"]),
                diff_vs_none_ci_day=boot(v, P["none"], dayid),
                diff_vs_T=rms(v) - rms(P["T"]),
                diff_vs_T_ci_day=boot(v, P["T"], dayid),
                diff_vs_T_ci_week=boot(v, P["T"], A["blocks"]),
                diff_vs_CaHK_ci_day=boot(v, P["CaHK"], dayid),
            )
        res[setname] = dict(table=tab, chosen=main_run["chosen"])
        print(setname, json.dumps({k: round(v["rms"], 3) for k, v in tab.items()}), flush=True)
        if setname == "depthfit_all":
            M = main_run
            for k, v in P.items():
                series[f"resid_{k}"] = v
    # robustness: random half-splits within eras
    rs = {k: [] for k in list(MIXTURES) + ["best_mixture", "CaHK"]}
    for s in range(a.n_splits):
        hv = np.zeros(nd, int)
        for e in np.unique(zp):
            ix = np.where(zp == e)[0]
            pick = rng.permutation(ix)[: ix.size // 2]
            hv[pick] = 1
        o = run_split(hv, sets["depthfit_all"])
        for k in rs:
            rs[k].append(rms(o["pooled"][k]) - rms(o["pooled"]["T"]))
        print("split", s, flush=True)
    res["random_splits_diff_vs_T"] = {
        k: dict(
            median=float(np.median(v)),
            min=float(np.min(v)),
            max=float(np.max(v)),
            frac_neg=float(np.mean(np.array(v) < 0)),
        )
        for k, v in rs.items()
    }

    # identifiability and validation (main split, depth-fit set 'all')
    ex = M["extra"]
    srs = srs_series(a.srs, ud)
    srs_c = {k: centred(v, None, zp) for k, v in srs.items()}
    res["srs"] = dict(
        n_days=int(np.isfinite(srs["area"]).sum()),
        area_msh_median=float(np.nanmedian(srs["area"])),
        fproj_median=float(np.nanmedian(srs["fproj"])),
        fproj_rms_c=rms(srs_c["fproj"]),
        rv_spot_rms=rms(srs_c["rv"]),
        r_area_ssn=pearson(srs_c["area"], ssn),
        r_area_hk=pearson(srs_c["area"], hk),
    )
    ext = {"srs_area": srs_c["area"], "srs_fproj": srs_c["fproj"], "ssn": ssn, "CaHK": hk, "rv": rv}

    def rboot(x, y):
        bb = []
        for _ in range(a.n_boot):
            i = rng.integers(0, nd, nd)
            bb.append(pearson(x[i], y[i]))
        return [pearson(x, y)] + ci(bb)

    val = {}
    comp_series = {"T": ex["T"]["f"][:, 0]}
    for name in ("U", "S", "T+U"):
        f = ex[name]["f"]
        for j, c in enumerate(MIXTURES[name]):
            comp_series[f"{name}:{c}"] = f[:, j]
        val[f"{name}_err_median"] = np.nanmedian(ex[name]["err"], axis=0).tolist()
        val[f"{name}_coef_corr"] = np.asarray(ex[name]["corr"]).tolist()
    for name in ("S+E", "U+P+E"):
        # evaluation-half values from the fit whose E basis excludes those days
        f = np.full((nd, len(MIXTURES[name])), np.nan)
        for h in (0, 1):
            ev = halves != h
            f[ev] = ex[name]["f"][h][0][ev]
        for j, c in enumerate(MIXTURES[name]):
            comp_series[f"{name}:{c}"] = f[:, j]
        val[f"{name}_err_median"] = np.nanmedian(ex[name]["f"][0][1], axis=0).tolist()
        val[f"{name}_coef_corr"] = np.asarray(ex[name]["corr"][0]).tolist()
    f = np.full(nd, np.nan)
    for h in (0, 1):
        ev = halves != h
        f[ev] = ex["E"]["f"][h][0][ev, 0]
    comp_series["E:E"] = f
    val["err_T_median"] = float(np.nanmedian(ex["T"]["err"]))
    corr_tab = {}
    for k, x in comp_series.items():
        corr_tab[k] = {
            "rms": rms(x),
            **{e: rboot(x, y) for e, y in ext.items()},
        }
        series[f"f_{k}"] = x
    val["correlations"] = corr_tab
    # amplitude: slope of fitted spot fraction on the SRS projected spot fraction
    for k in ("S:S", "U:U", "S+E:S", "T+U:U"):
        x, y = srs_c["fproj"], comp_series[k]
        ok = np.isfinite(x) & np.isfinite(y)
        val[f"slope_{k}_on_srs_fproj"] = float(np.sum(x[ok] * y[ok]) / np.sum(x[ok] ** 2))
    res["validation"] = val
    # external rotational spot RV
    rvs = srs_c["rv"]
    ok = np.isfinite(rvs)
    regs_ext = {
        "srs_spot_rv_fixed": None,
        "srs_spot_rv_fit": [rvs[:, None]] * 2,
        "T+srs_spot_rv": [np.column_stack([ex["T"]["f"][:, 0], rvs])] * 2,
    }
    ox = {"r_rv_srs_spot_rv": rboot(rv, rvs)}
    for k, v in regs_ext.items():
        if v is None:
            pooled = rv - np.nan_to_num(rvs)
        else:
            pooled = np.full(nd, np.nan)
            for h in (0, 1):
                tr = (halves == h) & ok
                b = ols_slopes(v[h][tr], rv[tr])
                ev = halves != h
                pooled[ev] = rv[ev] - np.nan_to_num(v[h][ev]) @ b
        ox[k] = dict(
            rms=rms(pooled),
            diff_vs_none_ci=boot(pooled, rv, dayid),
            diff_vs_T=rms(pooled) - rms(M["pooled"]["T"]),
        )
    res["srs_rv"] = ox
    # theory velocity leakage of each component's line-shape change (absorbed by the regression)
    leak = {}
    for name in ("U", "S", "T"):
        f = ex[name]["f"][:, 0]
        leak[name] = rms(f * res["basis_summary"][name]["A_wmean_ms"])
    res["leakage_rms_ms"] = leak
    # post hoc (not pre-registered): umbra-only features and what drives df_U
    ph = {}
    good = base & np.isfinite(Dk["U"]) & np.isfinite(Dk["T"])
    sDT = np.abs(Dk["T"]) * 400.0  # depth response to a 400 K change, for scale
    for thr in (3.0, 10.0):
        mol = np.where(good & (Dk["U"] >= thr) & (Dk["U"] > 5 * sDT))[0]
        if mol.size < 20:
            ph[f"umbra_only_DU{thr:g}"] = dict(n=int(mol.size))
            continue
        w = np.where(np.isfinite(Yd[:, mol]) & np.isfinite(Ed[:, mol]), 1 / Ed[:, mol] ** 2, 0)
        # per day: weighted LS of delta on D_U (umbral fraction from these features only)
        num = np.sum(w * np.nan_to_num(Yd[:, mol]) * Dk["U"][mol], axis=1)
        den = np.sum(w * Dk["U"][mol] ** 2, axis=1)
        fu_mol = centred(num / den, 1 / np.sqrt(den), zp)
        ph[f"umbra_only_DU{thr:g}"] = dict(
            n=int(mol.size),
            err_median=float(np.median(1 / np.sqrt(den))),
            rms=rms(fu_mol),
            ml_excess=float(excess_ml(fu_mol, 1 / np.sqrt(den))),
            r_srs_fproj=rboot(fu_mol, srs_c["fproj"]),
            r_hk=rboot(fu_mol, hk),
            slope_on_umbral_fproj=float(
                np.nansum(fu_mol * fu * srs_c["fproj"]) / np.nansum((fu * srs_c["fproj"]) ** 2)
            ),
        )
        series[f"fU_mol{thr:g}"] = fu_mol
    ph["expected_umbral_fraction_rms"] = rms(fu * srs_c["fproj"])
    snr_c = centred(A["snr"], None, zp)
    for k in ("U:U", "T+U:U", "S:S"):
        ph[f"r_{k}_snr"] = pearson(comp_series[k], snr_c)
    res["posthoc"] = ph
    series["days"] = ud
    series["rv"] = rv
    series["srs_area"] = srs["area"]
    series["srs_fproj"] = srs["fproj"]
    series["srs_rv"] = srs["rv"]
    with open(os.path.join(a.out_dir, "results.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=float)
    np.savez(os.path.join(a.out_dir, "series.npz"), **series)
    print(json.dumps(res, indent=1, default=float)[:30000])


if __name__ == "__main__":
    main()
