"""Weak lines: coherent group shifts, microlines, variable blending, a temperature nuisance.

    python neid_weaklines.py --solar E1.npz:pre E2.npz:post ... --lines lines_ext.npz
        --templates DIR --sunspots SN_d_tot_V2.0.csv --flares-metrics LBL_metrics.csv
        --phoenix DIR --caches DIR --out-dir DIR [--n-boot 2000] [--quick]

Inputs: ``neid_lbl.py measure --depth`` outputs per template era (``:pre`` /
``:post`` = side of NEID's 2022 fire) measured with the extended line list
(the 2021 reference template searched to depth 0.002; the windows with depth
>= 0.03 are exactly the line atlas's), the era templates (t_*.npz, for the
independent-coadd check of microlines), public references (SILSO daily
sunspot number; the FLARES per-line table, Pandey et al. 2026, Zenodo
10.5281/zenodo.20937741, CC BY 4.0; PHOENIX-ACES HiRes spectra, Husser et al.
2013) and the compact L2 caches (Ca II H).

The tests and decision rules are pre-registered in
``studies/weaklines/README.md``; this script computes them and writes
``results.json`` plus ``series.npz`` (daily series for plots).
"""

from __future__ import annotations

import argparse
import glob
import json
import os

import numpy as np
from neid_lineatlas import (
    CLIP,
    MAX_SIG,
    MIN_FWHM,
    TELL_MAX,
    ZP_BREAK,
    center_rows,
    center_series,
    era_centered,
    line_stats,
    quality,
    slope_c,
    split_days,
    sunspots,
    zero_and_clip,
)
from scipy.ndimage import gaussian_filter1d, maximum_filter1d, uniform_filter1d
from scipy.stats import spearmanr

from specfast.conventions import C_MPS
from specfast.doppler.lbl import find_lines
from specfast.linestats import combine_lines, excess_ml, group_means

GRAV_Z_MS = 633.0  # solar gravitational redshift seen from Earth (m/s)
ARR = ("vel", "sig", "dep", "dep_sig", "vel2", "sig2")


# ----------------------------------------------------------------------------- loading
def load(specs, ll):
    """Concatenate eras; keep the frames passing the atlas cuts and the columns
    that any test can use (resolved; telluric-free or atlas depth)."""
    metas = []
    for spec in specs:
        path, side = spec.rsplit(":", 1)
        d = np.load(path)
        n = d["vel"].shape[0]
        dates = np.array([str(x)[:10] for x in d["meta_date_obs"]])
        metas.append(
            dict(
                date=dates,
                zp_era=np.array(
                    [f"{os.path.basename(path)}|{'b' if x >= ZP_BREAK else 'a'}" for x in dates]
                ),
                side=np.array([side] * n),
                act=d["meta_act"],
                ccf=d["meta_ccf_mod"],
                fname=d["meta_fname"],
                snr=d["meta_extsnr"],
                meter_cv=d["meta_meter_cv"],
                tell_max=d["tell_max"],
                kappa=d["kappa"],
                rho2=d["rho2"],
                path=path,
            )
        )
    sol = {
        k: np.concatenate([m[k] for m in metas])
        for k in ("date", "zp_era", "side", "act", "ccf", "fname", "snr", "meter_cv")
    }
    tell = np.max([m["tell_max"] for m in metas], axis=0)
    kappa = np.nanmedian([m["kappa"] for m in metas], axis=0)
    rho2 = np.nanmedian([m["rho2"] for m in metas], axis=0)
    log = {}
    keep = quality(sol, "ccf", log)
    cols = np.where((ll["fwhm"] >= MIN_FWHM) & ((ll["depth"] >= 0.03) | (tell < TELL_MAX)))[0]
    arrs = {k: [] for k in ARR}
    i0 = 0
    for m in metas:
        d = np.load(m["path"])
        n = d["vel"].shape[0]
        kk = keep[i0 : i0 + n]
        i0 += n
        for k in ARR:
            arrs[k].append(d[k][kk][:, cols])
    out = {k: np.concatenate(v).astype(np.float64) for k, v in arrs.items()}
    for k in sol:
        out[k] = sol[k][keep]
    out["tell_max"] = tell[cols]
    out["kappa"] = kappa[cols]
    out["rho2"] = rho2[cols]
    out["cols"] = cols
    return out, log


def day_attributes(sol, sn):
    day = sol["date"]
    ud = np.unique(day)
    zp_of_day = np.array([sol["zp_era"][day == d][0] for d in ud])
    side_of_day = np.array([sol["side"][day == d][0] for d in ud])
    sn_day = np.array([sn.get(d, np.nan) for d in ud])
    hk = sol["act"][:, 0]
    _, hk_day, _ = group_means(day, hk, np.ones_like(hk))
    hk_c = era_centered(ud, hk_day, zp_of_day)
    ok = np.isfinite(sn_day) & np.isfinite(hk_c)
    p = np.polyfit(hk_c[ok], sn_day[ok], 1)
    act_day = np.where(np.isfinite(sn_day), sn_day, np.polyval(p, hk_c))
    low = act_day <= np.nanmedian(act_day)
    subsets = {"pre": side_of_day == "pre", "post": side_of_day == "post", "low": low, "high": ~low}
    # 7-day calendar blocks for block bootstraps
    t = np.array([np.datetime64(d).astype("datetime64[D]").astype(int) for d in ud])
    blocks = (t - t.min()) // 7
    _, snr_day, _ = group_means(day, sol["snr"], np.ones(day.size))
    return dict(
        snr=snr_day,
        ud=ud,
        zp=zp_of_day,
        act=act_day,
        sn=sn_day,
        hk_c=hk_c,
        subsets=subsets,
        blocks=blocks,
        halves=split_days(ud, zp_of_day),
    )


# ----------------------------------------------------------------------------- helpers
def daily(r, sig, day, idx):
    v, e = combine_lines(r[:, idx], sig[:, idx], clip=CLIP)
    _, D, E = group_means(day, v, e)
    return D, E


def centred(x, e, zp):
    return center_series(x, np.ones(x.size, bool), zp, e)


def exv(dc, e):
    return float(np.nanmean(dc**2 - e**2))


def boot_idx(rng, groups):
    """Resample groups (array of group ids per day) -> day indices."""
    ug = np.unique(groups)
    pick = rng.choice(ug, ug.size)
    return np.concatenate([np.where(groups == g)[0] for g in pick])


def ci(x):
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    if x.size == 0:
        return [np.nan, np.nan]
    return [float(q) for q in np.percentile(x, [2.5, 97.5])]


def pearson(x, y):
    ok = np.isfinite(x) & np.isfinite(y)
    return float(np.corrcoef(x[ok], y[ok])[0, 1]) if ok.sum() > 5 else np.nan


def spear(x, y):
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 10:
        return [np.nan, np.nan, int(ok.sum())]
    r, p = spearmanr(x[ok], y[ok])
    return [float(r), float(p), int(ok.sum())]


# ----------------------------------------------------------------------------- Test 1 core
def group_test(G, bin_idx, ref_idx, n_boot, rng, ntest=True, n_sub=20, n_boot_n=200):
    """Difference series (bin - reference): ML excess with day / 7-day CIs,
    correlations, weight share and the N test (coherent c)."""
    r, sig, day, A = G["r"], G["sig"], G["day"], G["A"]
    zp = A["zp"]
    Db, Eb = daily(r, sig, day, bin_idx)
    Dr, Er = G["ref_cache"].get(tuple(ref_idx[:5]) + (ref_idx.size,), (None, None))
    if Dr is None:
        Dr, Er = daily(r, sig, day, ref_idx)
    d = Db - Dr
    e = np.hypot(Eb, Er)
    dc = centred(d, e, zp)
    tau = excess_ml(dc, e)
    nd = dc.size
    tb_day, tb_wk = [], []
    for _ in range(n_boot):
        i = rng.integers(0, nd, nd)
        tb_day.append(excess_ml(dc[i], e[i]))
        j = boot_idx(rng, A["blocks"])
        tb_wk.append(excess_ml(dc[j], e[j]))
    w = 1.0 / G["sig_med"] ** 2
    share = float(w[bin_idx].sum() / w[G["clean_idx"]].sum())
    out = dict(
        n=int(bin_idx.size),
        tau=float(tau),
        tau_ci_day=ci(tb_day),
        tau_ci_7d=ci(tb_wk),
        noise_med=float(np.nanmedian(e)),
        r_act=pearson(dc, centred(A["act"], None, zp)),
        r_common=pearson(dc, G["common_c"]),
        r_snr=pearson(dc, centred(A["snr"], None, zp)),
        r_hk=pearson(dc, A["hk_c"]),
        weight_share=share,
        rv_contribution=float(share * tau),
        median_sig_frame=float(np.nanmedian(G["sig_med"][bin_idx])),
        median_depth=float(np.nanmedian(G["depth"][bin_idx])),
    )
    # bootstrap CIs of the correlations
    rb = []
    for _ in range(min(n_boot, 500)):
        i = rng.integers(0, nd, nd)
        rb.append(pearson(dc[i], centred(A["act"], None, zp)[i]))
    out["r_act_ci"] = ci(rb)
    if ntest and bin_idx.size >= 16:
        out.update(n_test(G, bin_idx, Dr, Er, rng, n_sub, n_boot_n))
    return out, dc, e


def n_test(G, bin_idx, Dr, Er, rng, n_sub, n_boot_n):
    """tau^2(N) = c^2 + s^2 / N over random subsets of the bin."""
    r, sig, day, zp = G["r"], G["sig"], G["day"], G["A"]["zp"]
    n = bin_idx.size
    sizes = sorted({int(n // f) for f in (32, 16, 8, 4, 2) if n // f >= 8} | {n})
    S, Es, Ns = [], [], []
    for N in sizes:
        reps = 1 if N == n else n_sub
        for _ in range(reps):
            sub = bin_idx if N == n else rng.choice(bin_idx, N, replace=False)
            Ds, Ess = daily(r, sig, day, sub)
            e = np.hypot(Ess, Er)
            S.append(centred(Ds - Dr, e, zp))
            Es.append(e)
            Ns.append(N)
    S, Es, Ns = np.array(S), np.array(Es), np.array(Ns, dtype=float)

    def fit(cols):
        y = np.nanmean(S[:, cols] ** 2 - Es[:, cols] ** 2, axis=1)
        X = np.column_stack([np.ones_like(Ns), 1.0 / Ns])
        # weight by subset size (the variance of y falls with N)
        wt = np.sqrt(Ns / Ns.max())
        coef, *_ = np.linalg.lstsq(X * wt[:, None], y * wt, rcond=None)
        return coef

    c2, s2 = fit(np.arange(S.shape[1]))
    bc = []
    nd = S.shape[1]
    for _ in range(n_boot_n):
        bc.append(fit(rng.integers(0, nd, nd))[0])
    return dict(
        c2=float(c2),
        c=float(np.sign(c2) * np.sqrt(abs(c2))),
        c2_ci=ci(bc),
        s2=float(s2),
        s_per_line=float(np.sign(s2) * np.sqrt(abs(s2))),
        sizes=[int(x) for x in sizes],
    )


def shuffle_null(G, pool, size, n_shuf, rng):
    taus = []
    for _ in range(n_shuf):
        perm = rng.permutation(pool)
        b, rf = np.sort(perm[:size]), np.sort(perm[size:])
        Db, Eb = daily(G["r"], G["sig"], G["day"], b)
        Dr, Er = daily(G["r"], G["sig"], G["day"], rf)
        e = np.hypot(Eb, Er)
        taus.append(excess_ml(centred(Db - Dr, e, G["A"]["zp"]), e))
    return np.array(taus)


def property_bins(G, extra, tell_pool):
    depth = G["depth"]
    props = {
        "depth": (depth, [0.03, 0.06, 0.1, 0.2, 0.4, 0.6, 1.0]),
        "sigma": (
            G["sig_med"],
            list(np.nanquantile(G["sig_med"][G["clean_idx"]], np.linspace(0, 1, 6))),
        ),
        "exc_eV": (extra["exc_eV"], [0, 1, 2, 3, 4, 5, 10]),
        "lande_g": (extra["lande_g"], [-1, 0.75, 1.0, 1.25, 1.5, 4]),
        "blend": (G["blend"], [0, 0.02, 0.05, 0.15, 0.4, 1.0]),
    }
    props["sigma"][1][-1] *= 1.0001
    out = {}
    clean = np.zeros(depth.size, bool)
    clean[G["clean_idx"]] = True
    for name, (x, edges) in props.items():
        bins = []
        for lo, hi in zip(edges[:-1], edges[1:], strict=True):
            b = np.where(clean & np.isfinite(x) & (x >= lo) & (x < hi))[0]
            rf = np.where(clean & ~(np.isfinite(x) & (x >= lo) & (x < hi)))[0]
            bins.append((float(lo), float(hi), b, rf))
        out[name] = bins
    # telluric proximity: resolved, well measured lines without the telluric cut
    tm = G["tell_max"]
    edges = [0, 1e-4, 1e-3, 1e-2, 0.05, 1.0001]
    tb = []
    for lo, hi in zip(edges[:-1], edges[1:], strict=True):
        b = tell_pool[(tm[tell_pool] >= lo) & (tm[tell_pool] < hi)]
        rf = tell_pool[(tm[tell_pool] < 1e-4) & ~np.isin(tell_pool, b)]
        if rf.size == 0:  # the telluric-free bin: against the lightly affected lines
            rf = tell_pool[(tm[tell_pool] >= 1e-4) & (tm[tell_pool] < 1e-3)]
        tb.append((float(lo), float(hi), b, rf))
    out["tell_max"] = tb
    return out


# ----------------------------------------------------------------------------- Test I
def test_instrumental(G, stats, ll_sel, wref_px):
    clean = G["clean_idx"]
    sig2 = G["sig_med"] ** 2
    rel = stats["exvar_all"] / sig2
    relw = stats["exvar_within"] / sig2
    lam = ll_sel["center"]
    bands = [3800, 4500, 5000, 5500, 6000, 6500, 7000, 8000]
    tf = G["tell_max"] < 1e-12
    rows = []
    for lo, hi in zip(bands[:-1], bands[1:], strict=True):
        s = np.zeros(lam.size, bool)
        s[clean] = True
        s &= (lam >= lo) & (lam < hi) & tf
        rows.append(
            [
                lo,
                hi,
                int(s.sum()),
                float(np.nanmedian(rel[s])) if s.any() else np.nan,
                float(np.nanmedian(relw[s])) if s.any() else np.nan,
                float(np.nanmedian(G["sig_med"][s])) if s.any() else np.nan,
            ]
        )
    out = {
        "rel_by_band_tellfree": {
            "columns": ["lo", "hi", "n", "median_rel_daily", "median_rel_within", "median_sig"],
            "rows": rows,
        },
        "spearman_rel_vs_wave": spear(lam[clean], rel[clean]),
        "spearman_relwithin_vs_wave": spear(lam[clean], relw[clean]),
    }
    # pixel column and order
    px = wref_px
    pb = []
    for k in range(18):
        s = np.zeros(lam.size, bool)
        s[clean] = True
        s &= (px >= 512 * k) & (px < 512 * (k + 1))
        pb.append([512 * k, int(s.sum()), float(np.nanmedian(rel[s])) if s.sum() > 5 else np.nan])
    out["rel_by_pixel"] = {"columns": ["px_lo", "n", "median_rel"], "rows": pb}
    om = ll_sel["order_m"]
    orows = []
    for m in np.unique(om):
        s = np.zeros(lam.size, bool)
        s[clean] = True
        s &= om == m
        if s.sum() < 5:
            continue
        orows.append(
            [
                int(m),
                float(np.median(lam[s])),
                int(s.sum()),
                float(np.nanmedian(rel[s])),
                float(np.nanmedian(relw[s])),
            ]
        )
    out["rel_by_order"] = {
        "columns": ["order_m", "wave", "n", "median_rel", "median_rel_within"],
        "rows": orows,
    }
    return out, rel, relw


def order_offsets(r, sig, om, clean_idx):
    """Per frame and order: robust mean of the order's clean lines minus the
    frame's all-clean-line mean (the order-coherent offset)."""
    vall, _ = combine_lines(r[:, clean_idx], sig[:, clean_idx], clip=CLIP)
    off = np.zeros((r.shape[0], r.shape[1]))
    per = {}
    for m in np.unique(om):
        ci_ = clean_idx[om[clean_idx] == m]
        if ci_.size < 5:
            continue
        vm, em = combine_lines(r[:, ci_], sig[:, ci_], clip=CLIP)
        o = np.nan_to_num(vm - vall)
        off[:, om == m] = o[:, None]
        per[int(m)] = (vm - vall, em)
    return off, per


# ----------------------------------------------------------------------------- Test A3: Ca II H
def ca_h(caches, fnames_keep, day_of_frame, tmpl_path_of_frame=None):
    """Ca II H (3969.59 A vac) in cached order m = 154: core flux index,
    core centroid, H2V/H2R and wing velocity, per frame."""
    lam0 = 3969.588
    keep = {str(f): i for i, f in enumerate(fnames_keep)}
    rows = {}
    for c in sorted(glob.glob(os.path.join(caches, "*.npz"))):
        z = np.load(c)
        names = [str(x) for x in z["fname"]]
        hit = [j for j, n in enumerate(names) if n in keep]
        if not hit:
            continue
        fl = z["flux"]
        va = z["var"]
        b = z["blaze"][0].astype(float)
        wref = z["wref"][0]
        wfi = list(z["wfull_idx"])
        for j in hit:
            lam = z["wfull"][wfi.index(j)][0] if j in wfi else wref * (1 + z["wscale"][j])
            lam = lam * (1 + z["zb"][j][173 - 154])
            f = fl[j][0] / np.where(b > 0, b, np.nan)
            v = va[j][0] / np.where(b > 0, b, np.nan) ** 2
            good = np.isfinite(f) & np.isfinite(v) & (lam > 0)
            # pseudo-continuum: 99th percentile in 3990-4010 A
            cs = good & (lam > 3990) & (lam < 4010)
            if cs.sum() < 50:
                continue
            cont = np.percentile(f[cs], 99)
            fn = f / cont
            x = (lam / lam0 - 1) * C_MPS / 1e3  # km/s from the H core
            dl = lam - lam0
            tri = np.clip(1 - np.abs(dl) / 1.09, 0, None) * good
            core_idx = float(np.sum(tri * np.nan_to_num(fn)) / np.sum(tri))
            cw = good & (np.abs(dl) < 0.6)
            cen = float(np.sum(x[cw] * fn[cw]) / np.sum(fn[cw]) * 1e3)  # m/s, flux-weighted
            vw = good & (dl > -0.35) & (dl < -0.05)
            rw = good & (dl > 0.05) & (dl < 0.35)
            h2 = float(np.max(fn[vw]) / np.max(fn[rw])) if vw.any() and rw.any() else np.nan
            rows[keep[names[j]]] = (core_idx, cen, h2, lam, fn, v / cont**2, good)
    return rows


# ----------------------------------------------------------------------------- Test B: theory a_k
def phoenix_dlnf(phx_dir, temps, z="-0.0"):
    from astropy.io import fits

    w = fits.getdata(os.path.join(phx_dir, "WAVE_PHOENIX-ACES-AGSS-COND-2011.fits")).astype(float)
    sel = (w > 3800) & (w < 8000)
    fl = []
    for t in temps:
        f = fits.getdata(
            os.path.join(phx_dir, f"lte0{t}-4.50{z}.PHOENIX-ACES-AGSS-COND-2011-HiRes.fits")
        ).astype(float)
        fl.append(f[sel])
    return w[sel], np.array(fl)


def normalise_model(w, f, width_kms=60.0):
    """Continuum-normalise a model spectrum by a running upper envelope."""
    dl = np.median(np.diff(np.log(w)))
    n = int(width_kms * 1e3 / C_MPS / dl)
    env = uniform_filter1d(maximum_filter1d(f, n), n)
    env = np.maximum(env, f)
    return f / env


def broaden(w, f, sigma_kms):
    """Gaussian broadening of a (near-)uniform-in-ln-lambda-locally spectrum."""
    lnw = np.log(w)
    g = np.arange(lnw[0], lnw[-1], 0.2e3 / C_MPS)
    fg = np.interp(g, lnw, f)
    fg = gaussian_filter1d(fg, sigma_kms / 0.2)
    return g, fg


def theory_coeffs(G, ll_sel, tref, phx_dir, sig_kms=None):
    """Per line: PHOENIX d(flux)/dTeff projected on the window's velocity basis
    (a_T, m/s per K) and on its depth basis (ddepth/dT, per K); the template
    is multiplied by the model's d ln F / dT (applied to the observed lines)."""
    w, fl = phoenix_dlnf(phx_dir, (5700, 5800, 5900))
    fn = np.array([normalise_model(w, f) for f in fl])
    out_a = np.full(ll_sel["center"].size, np.nan)
    out_d = np.full(ll_sel["center"].size, np.nan)
    # broadening and offset fitted once against the template (orders 5000-6000 A)
    best = None
    for s in (2.0, 2.5, 3.0, 3.5, 4.0) if sig_kms is None else (sig_kms,):
        g, f5 = broaden(w, fn[1], s)
        cc = 0.0
        for oi in range(20, 60, 5):
            gr, tm = tref["grid"][oi], tref["tmpl"][oi]
            ok = np.isfinite(tm)
            m = np.interp(np.log(gr[ok]), g, f5)
            cc += np.corrcoef(m, tm[ok])[0, 1]
        if best is None or cc > best[1]:
            best = (s, cc)
    s = best[0]
    g, fb = zip(*[broaden(w, fn[k], s) for k in range(3)], strict=True)
    g = g[0]
    fb = np.array(fb)
    dlnf = (np.log(np.clip(fb[2], 1e-3, None)) - np.log(np.clip(fb[0], 1e-3, None))) / 200.0
    # velocity offset of the model against the template (global)
    vs = np.arange(-2000, 2001, 50.0)
    ccv = np.zeros(vs.size)
    for oi in range(20, 60, 5):
        gr, tm = tref["grid"][oi], tref["tmpl"][oi]
        ok = np.isfinite(tm)
        for k, v in enumerate(vs):
            m = np.interp(np.log(gr[ok]) - v / C_MPS, g, fb[1])
            ccv[k] += np.corrcoef(m, tm[ok])[0, 1]
    voff = float(vs[np.argmax(ccv)])
    om = ll_sel["order_m"]
    for oi, m in enumerate(tref["orders_m"]):
        sel = np.where(om == m)[0]
        if sel.size == 0:
            continue
        gr, tm = tref["grid"][oi], tref["tmpl"][oi]
        ok = np.isfinite(tm)
        dl = np.interp(np.log(gr) - voff / C_MPS, g, dlnf)
        dF = np.where(ok, tm * dl, 0.0)
        tp = np.gradient(np.where(ok, tm, 1.0), gr)
        gg = np.where(ok, -(gr / C_MPS) * tp, 0.0)
        wgt = np.where(ok & (tm > 0), 1.0 / np.where(ok & (tm > 0), tm, 1.0), 0.0)
        for k in sel:
            j = (gr >= ll_sel["lo"][k]) & (gr < ll_sel["hi"][k]) & ok
            if j.sum() < 3:
                continue
            h = tm[j] - tm[j].max()
            den = np.sum(wgt[j] * gg[j] ** 2)
            out_a[k] = np.sum(wgt[j] * gg[j] * dF[j]) / den
            hh = np.sum(wgt[j] * h**2)
            out_d[k] = np.sum(wgt[j] * h * dF[j]) / hh if hh > 0 else np.nan
    return out_a, out_d, dict(broadening_kms=s, offset_ms=voff), (g, fb[1])


def cb_phoenix(ll_sel, g, fmod, search_kms=4.0):
    """Line-core velocity of each template line against the nearest PHOENIX
    (1D, no convective shifts) model minimum within +/- search_kms, minus the
    gravitational redshift: an estimate of each line's convective shift."""
    lnc = np.log(ll_sel["center"])
    step = g[1] - g[0]
    out = np.full(lnc.size, np.nan)
    n = int(search_kms * 1e3 / C_MPS / step)
    for k, x in enumerate(lnc):
        i0 = int(round((x - g[0]) / step))
        if i0 - n - 1 < 0 or i0 + n + 1 >= g.size:
            continue
        seg = fmod[i0 - n : i0 + n + 1]
        j = int(np.argmin(seg))
        if j == 0 or j == seg.size - 1:
            continue
        y0, y1, y2 = seg[j - 1], seg[j], seg[j + 1]
        den = y0 - 2 * y1 + y2
        off = 0.5 * (y0 - y2) / den if den > 0 else 0.0
        lnm = g[i0 - n + j] + off * step
        out[k] = (x - lnm) * C_MPS - GRAV_Z_MS
    return out


def cb_curve(G, ll_sel, extra_lambda, phx=None):
    """Convective blueshift against depth: template line centres against
    reference wavelengths (FLARES lambda), minus the gravitational redshift."""
    lam_ref = extra_lambda
    ok = np.isfinite(lam_ref)
    v = (ll_sel["center"] / lam_ref - 1) * C_MPS - GRAV_Z_MS
    clean = np.zeros(v.size, bool)
    clean[G["clean_idx"]] = True
    s = ok & clean & (np.abs(v) < 3000)
    edges = np.array([0.03, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 1.0])
    xs, ys, ns = [], [], []
    for lo, hi in zip(edges[:-1], edges[1:], strict=True):
        b = s & (G["depth"] >= lo) & (G["depth"] < hi)
        if b.sum() < 10:
            continue
        xs.append(float(np.median(G["depth"][b])))
        ys.append(float(np.median(v[b])))
        ns.append(int(b.sum()))
    return np.array(xs), np.array(ys), ns, v


def daily_fit(Dl, El, idx, design, clip=5.0, n_iter=3):
    """Per day: robust weighted LS of the lines' daily means on [1, a, ...].
    Returns intercept (v_c) and coefficients per day, and their errors."""
    nd = Dl.shape[0]
    X = np.column_stack([np.ones(idx.size)] + [d[idx] for d in design])
    p = X.shape[1]
    coef = np.full((nd, p), np.nan)
    err = np.full((nd, p), np.nan)
    for dd in range(nd):
        y, e = Dl[dd, idx], El[dd, idx]
        ok = np.isfinite(y) & np.isfinite(e) & (e > 0) & np.all(np.isfinite(X), axis=1)
        use = ok.copy()
        for _ in range(n_iter + 1):
            w = 1 / e[use] ** 2
            A = X[use] * np.sqrt(w)[:, None]
            b = y[use] * np.sqrt(w)
            c, *_ = np.linalg.lstsq(A, b, rcond=None)
            z = np.where(ok, (y - X @ c) / e, np.nan)
            mad = 1.4826 * np.nanmedian(np.abs(z))
            use = ok & (np.abs(np.nan_to_num(z, nan=np.inf)) < clip * max(mad, 1.0))
        cov = np.linalg.pinv(A.T @ A)
        coef[dd] = c
        err[dd] = np.sqrt(np.diag(cov))
    return coef, err


# ----------------------------------------------------------------------------- main
def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    p.add_argument("--solar", nargs="+", required=True)
    p.add_argument("--lines", required=True)
    p.add_argument("--templates", required=True)
    p.add_argument("--ref-template", required=True)
    p.add_argument("--sunspots", required=True)
    p.add_argument("--flares-metrics", required=True)
    p.add_argument("--phoenix", required=True)
    p.add_argument("--caches", required=True)
    p.add_argument("--out-dir", required=True)
    p.add_argument("--n-boot", type=int, default=2000)
    p.add_argument("--n-shuffle", type=int, default=100)
    p.add_argument("--quick", action="store_true")
    p.add_argument("--only", default="I,1,2,A,B")
    p.add_argument(
        "--props", default="depth,sigma,exc_eV,lande_g,blend,tell_max", help="Test 1 properties"
    )
    a = p.parse_args(argv)
    os.makedirs(a.out_dir, exist_ok=True)
    only = set(a.only.split(","))
    rng = np.random.default_rng(20261128)
    res = {}
    series = {}

    llx = np.load(a.lines)
    sol, qlog = load(a.solar, llx)
    cols = sol["cols"]
    ll = {k: llx[k][cols] for k in llx.files}
    res["qc"] = {k: v for k, v in qlog.items() if k != "qc_days_dropped"}
    day = sol["date"]
    A = day_attributes(sol, sunspots(a.sunspots))
    ud = A["ud"]
    print("loaded", sol["vel"].shape, flush=True)

    r = zero_and_clip(sol["vel"], sol["sig"], sol["zp_era"])
    sig = sol["sig"]
    frac = np.isfinite(r).mean(axis=0)
    sig_med = np.nanmedian(sig, axis=0)
    depth = ll["depth"]
    base = (sol["tell_max"] < TELL_MAX) & (frac >= 0.9) & (ll["fwhm"] >= MIN_FWHM)
    clean = base & (depth >= 0.03) & (sig_med <= MAX_SIG)
    clean_idx = np.where(clean)[0]
    tell_pool = np.where((frac >= 0.9) & (depth >= 0.03) & (sig_med <= MAX_SIG))[0]
    res["n_clean"] = int(clean.sum())
    print("clean", clean.sum(), flush=True)

    # FLARES atomic data and wavelengths, matched within 1 km/s
    import csv

    lamF, colsF = [], []
    with open(a.flares_metrics) as fh:
        for row in csv.DictReader(fh):
            lamF.append(float(row["lambda"]))
            colsF.append(
                [
                    float(row[k]) if row[k] not in ("", "NaN") else np.nan
                    for k in ("excitation_energy", "oscillator_strength", "lande_factor")
                ]
            )
    lamF, colsF = np.array(lamF), np.array(colsF)
    o = np.argsort(lamF)
    lamF, colsF = lamF[o], colsF[o]
    c = ll["center"]
    j = np.clip(np.searchsorted(lamF, c), 1, lamF.size - 1)
    jj = np.where(np.abs(lamF[j] - c) < np.abs(lamF[j - 1] - c), j, j - 1)
    okF = np.abs(lamF[jj] / c - 1) * C_MPS / 1e3 < 1.0
    extra = {k: np.full(c.size, np.nan) for k in ("exc_eV", "loggf", "lande_g", "lam_flares")}
    for i, k in enumerate(("exc_eV", "loggf", "lande_g")):
        extra[k][okF] = colsF[jj[okF], i]
    extra["lam_flares"][okF] = lamF[jj[okF]]

    # common daily RV (all clean lines) and per-line daily means
    Dc_all, Ec_all = daily(r, sig, day, clean_idx)
    common_c = centred(Dc_all, Ec_all, A["zp"])
    res["sun_daily_rms_all_clean"] = float(np.sqrt(np.nanmean(common_c**2)))
    _, Dl, El = group_means(day, r, sig)
    stats = line_stats(
        r, sig, day, ud, Dl, El, A["subsets"], Dc_all, A["act"], np.ones(ud.size, bool), A["zp"]
    )
    series["days"] = ud
    series["common"] = common_c
    series["act"] = A["act"]

    # pixel column of each line in its order (reference wavelengths of the first cache)
    zc = np.load(sorted(glob.glob(os.path.join(a.caches, "*.npz")))[0])
    wref, om_c = zc["wref"], zc["orders_m"]
    px = np.full(c.size, np.nan)
    for oi, m in enumerate(om_c):
        s = ll["order_m"] == m
        ww = wref[oi]
        px[s] = np.interp(c[s], ww[ww > 0], np.arange(ww.size)[ww > 0])

    G = dict(
        r=r,
        sig=sig,
        day=day,
        A=A,
        sig_med=sig_med,
        clean_idx=clean_idx,
        common_c=common_c,
        depth=depth,
        blend=ll["blend"],
        tell_max=sol["tell_max"],
        ref_cache={},
    )

    # ------------------------------------------------------------- Test I
    if "I" in only:
        ti, rel, relw = test_instrumental(G, stats, ll, px)
        off, per = order_offsets(r, sig, ll["order_m"], clean_idx)
        # share of per-line excess variance carried by order-coherent offsets
        r_det = r - off
        _, Dd, Ed = group_means(day, r_det, sig)
        st_det = line_stats(
            r_det,
            sig,
            day,
            ud,
            Dd,
            Ed,
            A["subsets"],
            Dc_all,
            A["act"],
            np.ones(ud.size, bool),
            A["zp"],
        )
        ex0 = stats["exvar_all"][clean_idx]
        ex1 = st_det["exvar_all"][clean_idx]
        w = 1 / sig_med[clean_idx] ** 4
        ok = np.isfinite(ex0) & np.isfinite(ex1)
        ti["exvar_wmean_raw"] = float(np.sum(w[ok] * ex0[ok]) / np.sum(w[ok]))
        ti["exvar_wmean_detrended"] = float(np.sum(w[ok] * ex1[ok]) / np.sum(w[ok]))
        ti["exvar_median_raw"] = float(np.nanmedian(ex0))
        ti["exvar_median_detrended"] = float(np.nanmedian(ex1))
        ti["order_share_of_exvar_weighted"] = (
            1 - ti["exvar_wmean_detrended"] / ti["exvar_wmean_raw"]
        )
        ti["order_share_of_exvar_median"] = (
            1 - ti["exvar_median_detrended"] / ti["exvar_median_raw"]
        )
        ti["rel_median_raw"] = float(np.nanmedian(rel[clean_idx]))
        ti["rel_median_detrended"] = float(
            np.nanmedian((st_det["exvar_all"] / sig_med**2)[clean_idx])
        )
        ti["spearman_reldet_vs_wave"] = spear(
            c[clean_idx], (st_det["exvar_all"] / sig_med**2)[clean_idx]
        )
        # rel by band after detrending
        rows = []
        for row in ti["rel_by_band_tellfree"]["rows"]:
            lo, hi = row[0], row[1]
            s = clean & (c >= lo) & (c < hi) & (sol["tell_max"] < 1e-12)
            rows.append(
                row
                + [
                    float(np.nanmedian((st_det["exvar_all"] / sig_med**2)[s]))
                    if s.any()
                    else np.nan
                ]
            )
        ti["rel_by_band_tellfree"]["rows"] = rows
        ti["rel_by_band_tellfree"]["columns"].append("median_rel_detrended")
        # per-order daily offsets: ML excess (m/s) and the order's coherent c (N test)
        orow = []
        for m, (vm, em) in sorted(per.items()):
            _, Dm, Em = group_means(day, vm, em)
            dcm = centred(Dm, Em, A["zp"])
            s = clean_idx[ll["order_m"][clean_idx] == m]
            orow.append(
                [
                    m,
                    float(np.median(c[s])),
                    int(s.size),
                    float(excess_ml(dcm, Em)),
                    float(np.nanmedian(Em)),
                    pearson(dcm, centred(A["act"], None, A["zp"])),
                ]
            )
        ti["order_offsets"] = {
            "columns": ["order_m", "wave", "n_clean", "ml_excess_daily", "noise_daily", "r_act"],
            "rows": orow,
        }
        # N test on a few orders (coherent within the order?)
        ntests = {}
        for m in list(per)[:: max(1, len(per) // 8)]:
            s = clean_idx[ll["order_m"][clean_idx] == m]
            rf = clean_idx[ll["order_m"][clean_idx] != m]
            o1, _, _ = group_test(G, s, rf, 200, rng, ntest=True, n_sub=10, n_boot_n=100)
            ntests[int(m)] = o1
        ti["order_ntests"] = ntests
        # does the order-offset detrending change the daily RV? (it should not: the
        # offsets are relative to the all-line mean)
        Dd_all, Ed_all = daily(r_det, sig, day, clean_idx)
        ti["daily_rms_detrended"] = float(
            np.sqrt(np.nanmean(centred(Dd_all, Ed_all, A["zp"]) ** 2))
        )
        # sub-order segments (order x 1/4 of the detector): local calibration errors?
        segid = ll["order_m"] * 10 + np.clip((np.nan_to_num(px, nan=0.0) // 2304).astype(int), 0, 3)
        offs, _ = order_offsets(r, sig, segid, clean_idx)
        _, Ds, Es = group_means(day, r - offs, sig)
        st_s = line_stats(
            r - offs,
            sig,
            day,
            ud,
            Ds,
            Es,
            A["subsets"],
            Dc_all,
            A["act"],
            np.ones(ud.size, bool),
            A["zp"],
        )
        ex2 = st_s["exvar_all"][clean_idx]
        ok2 = ok & np.isfinite(ex2)
        ti["segment_share_of_exvar_weighted"] = 1 - float(
            np.sum(w[ok2] * ex2[ok2]) / np.sum(w[ok2] * ex0[ok2])
        )
        ti["segment_share_of_exvar_median"] = 1 - float(np.nanmedian(ex2) / np.nanmedian(ex0))
        # blue vs red of the order 133/134 boundary: day-to-day vs within-day relative excess
        blue = clean & (ll["order_m"] >= 134)
        red = clean & (ll["order_m"] <= 133) & (ll["order_m"] >= 104)
        ti["step_134_133"] = dict(
            blue_rel=float(np.nanmedian(rel[blue])),
            red_rel=float(np.nanmedian(rel[red])),
            blue_rel_within=float(np.nanmedian(relw[blue])),
            red_rel_within=float(np.nanmedian(relw[red])),
            blue_sig=float(np.nanmedian(sig_med[blue])),
            red_sig=float(np.nanmedian(sig_med[red])),
        )
        res["I"] = ti
        series["order_offsets_m"] = np.array(list(per))
        print(
            "I done",
            json.dumps({k: ti[k] for k in ti if "share" in k or "median" in k}),
            flush=True,
        )
        G["r_det"] = r_det
        G["off"] = off
    else:
        G["r_det"] = r

    # ------------------------------------------------------------- Test 1
    if "1" in only:
        nb = 200 if a.quick else a.n_boot
        out1 = {}
        for variant, rr in (("raw", r), ("detrended", G["r_det"])):
            G["r"] = rr
            bins = property_bins(G, extra, tell_pool)
            out1[variant] = {}
            for name, bl in bins.items():
                if name not in a.props.split(","):
                    continue
                if variant == "detrended" and name not in ("depth", "sigma"):
                    continue
                rows = []
                for lo, hi, b, rf in bl:
                    if b.size < 10:
                        rows.append(dict(lo=lo, hi=hi, n=int(b.size)))
                        continue
                    o1, dc, e = group_test(G, b, rf, nb, rng, ntest=True)
                    o1.update(lo=lo, hi=hi)
                    if variant == "raw" and a.n_shuffle > 0:
                        pool = clean_idx if name != "tell_max" else tell_pool
                        nul = shuffle_null(
                            G,
                            pool,
                            b.size,
                            a.n_shuffle if name == "depth" else max(20, a.n_shuffle // 4),
                            rng,
                        )
                        o1["shuffle_tau_median"] = float(np.nanmedian(nul))
                        o1["shuffle_tau_95"] = float(np.nanpercentile(nul, 95))
                        o1["shuffle_p"] = float((np.sum(nul >= o1["tau"]) + 1) / (nul.size + 1))
                    rows.append(o1)
                    if name == "depth":
                        series[f"{variant}_depth_{lo}_{hi}"] = dc
                    print(
                        variant, name, lo, hi, b.size, round(o1["tau"], 3), o1.get("c"), flush=True
                    )
                out1[variant][name] = rows
        G["r"] = r
        res["1"] = out1

    # ------------------------------------------------------------- Test 2 microlines
    if "2" in only:
        ldep = depth
        cand = (ldep >= 0.002) & (ldep < 0.03) & base
        # independent coadds: 2024 and 2026 era templates
        indep = np.zeros(c.size, bool)
        nin = {}
        for tp in sorted(glob.glob(os.path.join(a.templates, "t_post_202*.npz"))):
            t2 = np.load(tp)
            cen2, dep2, ord2 = [], [], []
            for oi, m in enumerate(t2["orders_m"]):
                l2 = find_lines(t2["grid"][oi], t2["tmpl"][oi], min_depth=0.001)
                cen2 += list(l2.center)
                dep2 += list(l2.depth)
                ord2 += [m] * len(l2)
            cen2, dep2 = np.array(cen2), np.array(dep2)
            o2 = np.argsort(cen2)
            cen2, dep2 = cen2[o2], dep2[o2]
            jj2 = np.clip(np.searchsorted(cen2, c), 1, cen2.size - 1)
            jn = np.where(np.abs(cen2[jj2] - c) < np.abs(cen2[jj2 - 1] - c), jj2, jj2 - 1)
            near = np.abs(cen2[jn] / c - 1) * C_MPS < 1500.0
            ratio = dep2[jn] / ldep
            hit = near & (ratio > 0.5) & (ratio < 2.0)
            nin[os.path.basename(tp)] = int((hit & cand).sum())
            indep |= hit
        micro = cand & indep
        snr_frame = 1.0 / np.nanmedian(sol["dep_sig"], axis=0)
        sub = micro & (snr_frame < 3)
        o2 = dict(
            n_candidates=int(cand.sum()),
            n_confirmed_independent=int(micro.sum()),
            confirmed_by_template=nin,
            n_subthreshold_frame=int(sub.sum()),
            median_depth=float(np.nanmedian(ldep[micro])),
            median_frame_depth_snr=float(np.nanmedian(snr_frame[micro])),
            median_sig_frame=float(np.nanmedian(sig_med[micro])),
            depth_quantiles=[float(q) for q in np.nanquantile(ldep[micro], [0.1, 0.5, 0.9])],
        )
        allfeat = np.where(clean | micro)[0]
        wfeat = 1 / sig_med**2
        for variant, rr in (("raw", r), ("detrended", G["r_det"])):
            G["r"] = rr
            for name, msk in (("micro", micro), ("micro_subthreshold", sub)):
                idx = np.where(msk)[0]
                if idx.size < 16:
                    continue
                g1, dc, e = group_test(G, idx, clean_idx, 200 if a.quick else a.n_boot, rng)
                g1["weight_share_of_all_features"] = float(wfeat[idx].sum() / wfeat[allfeat].sum())
                g1["rv_contribution_all_features"] = g1["weight_share_of_all_features"] * g1["tau"]
                o2[f"{variant}_{name}"] = g1
                series[f"{variant}_{name}"] = dc
                print("micro", variant, name, idx.size, g1["tau"], g1.get("c"), flush=True)
        # does adding microlines to the RV change the daily rms?
        G["r"] = r
        D1, E1 = daily(r, sig, day, allfeat)
        o2["daily_rms_clean_plus_micro"] = float(np.sqrt(np.nanmean(centred(D1, E1, A["zp"]) ** 2)))
        res["2"] = o2

    # ------------------------------------------------------------- Test A
    if "A" in only:
        oA = {}
        rd = zero_and_clip(sol["dep"], sol["dep_sig"], sol["zp_era"])
        _, Ddep, Edep = group_means(day, rd, sol["dep_sig"])
        rows_all = np.ones(ud.size, bool)
        ac = center_series(A["act"] / 100.0, rows_all, A["zp"])
        Dc_, Ee_ = center_rows(Ddep, Edep, rows_all, A["zp"])
        dslope, dslope_err = slope_c(Dc_, Ee_, ac)
        vslope, vslope_err = stats["act_slope"], stats["act_slope_err"]
        kap = sol["kappa"]
        pred = kap * dslope
        s = clean.copy() & np.isfinite(pred) & np.isfinite(vslope) & np.isfinite(vslope_err)
        wv = 1 / vslope_err[s] ** 2
        X, Y = pred[s], vslope[s]
        bfit = float(np.sum(wv * X * Y) / np.sum(wv * X**2))
        bb = []
        for _ in range(500):
            i = rng.integers(0, X.size, X.size)
            bb.append(np.sum(wv[i] * X[i] * Y[i]) / np.sum(wv[i] * X[i] ** 2))
        # noise-corrected variances of the slopes
        var_meas = float(
            np.sum(wv * (Y - np.sum(wv * Y) / np.sum(wv)) ** 2) / np.sum(wv)
            - np.sum(wv * vslope_err[s] ** 2) / np.sum(wv)
        )
        perr = np.abs(kap[s]) * dslope_err[s]
        var_pred = float(
            np.sum(wv * (X - np.sum(wv * X) / np.sum(wv)) ** 2) / np.sum(wv)
            - np.sum(wv * perr**2) / np.sum(wv)
        )
        # halves: repeatability of the depth slope
        hs = []
        for h in (0, 1):
            rows = A["halves"] == h
            Dh, Eh = center_rows(Ddep, Edep, rows, A["zp"])
            ach = center_series(A["act"] / 100.0, rows, A["zp"])
            hs.append(slope_c(Dh, Eh, ach)[0])
        oA["A1"] = dict(
            n=int(s.sum()),
            regression_meas_on_pred=bfit,
            regression_ci=ci(bb),
            spearman_meas_vs_pred=spear(X, Y),
            var_measured_slopes_excess=var_meas,
            var_predicted_slopes_excess=var_pred,
            depth_slope_median_per100SN=float(np.nanmedian(dslope[clean])),
            depth_slope_wmean_per100SN=float(
                np.nansum(dslope[clean] / dslope_err[clean] ** 2)
                / np.nansum(1 / dslope_err[clean] ** 2)
            ),
            depth_slope_snr_median=float(np.nanmedian(np.abs(dslope[clean] / dslope_err[clean]))),
            depth_slope_halves_spearman=spear(hs[0][clean], hs[1][clean]),
            kappa_abs_median_ms=float(np.nanmedian(np.abs(kap[clean]))),
            kappa_quantiles=[
                float(q) for q in np.nanquantile(np.abs(kap[clean]), [0.5, 0.9, 0.99])
            ],
            vslope_snr_median=float(np.nanmedian(np.abs(vslope[clean] / vslope_err[clean]))),
        )
        # per-line variance from depth leakage vs per-line excess
        lk = kap[None, :] * Dc_
        lk_ex = np.nanmean(lk**2 - (kap[None, :] * Ee_) ** 2, axis=0)
        ratio = lk_ex[clean] / stats["exvar_all"][clean]
        oA["A1"]["leak_exvar_median"] = float(np.nanmedian(lk_ex[clean]))
        oA["A1"]["leak_over_exvar_median"] = float(np.nanmedian(ratio))
        oA["A1"]["leak_over_exvar_wmean"] = float(
            np.nansum(lk_ex[clean] / sig_med[clean] ** 4)
            / np.nansum(stats["exvar_all"][clean] / sig_med[clean] ** 4)
        )
        # common RV from the depth leakage of all clean lines: the w-weighted mean of kappa*delta
        wcl = 1 / sig_med[clean_idx] ** 2
        leak_daily = np.nansum(np.nan_to_num(lk[:, clean_idx]) * wcl, axis=1) / np.sum(wcl)
        oA["A1"]["leak_common_rms"] = float(
            np.sqrt(np.nanmean(centred(leak_daily, None, A["zp"]) ** 2))
        )
        oA["A1"]["leak_common_r_act"] = pearson(centred(leak_daily, None, A["zp"]), ac)
        series["leak_daily"] = leak_daily
        # A2: joint (velocity, depth) velocities
        r2 = zero_and_clip(sol["vel2"], sol["sig2"], sol["zp_era"])
        D2, E2 = daily(r2, sol["sig2"], day, clean_idx)
        c2 = centred(D2, E2, A["zp"])
        rms1 = float(np.sqrt(np.nanmean(common_c**2)))
        rms2 = float(np.sqrt(np.nanmean(c2**2)))
        bd = []
        nd = ud.size
        for _ in range(a.n_boot):
            i = rng.integers(0, nd, nd)
            bd.append(np.sqrt(np.nanmean(c2[i] ** 2)) - np.sqrt(np.nanmean(common_c[i] ** 2)))
        _, D2l, E2l = group_means(day, r2, sol["sig2"])
        st2 = line_stats(
            r2, sol["sig2"], day, ud, D2l, E2l, A["subsets"], D2, A["act"], rows_all, A["zp"]
        )
        rel1 = stats["exvar_all"] / sig_med**2
        rel2 = st2["exvar_all"] / np.nanmedian(sol["sig2"], axis=0) ** 2
        rows = []
        for lo, hi in zip([0.03, 0.1, 0.2, 0.4, 0.6], [0.1, 0.2, 0.4, 0.6, 1.0], strict=True):
            b = clean & (depth >= lo) & (depth < hi)
            rows.append(
                [
                    lo,
                    hi,
                    int(b.sum()),
                    float(np.nanmedian(rel1[b])),
                    float(np.nanmedian(rel2[b])),
                    float(np.nanmedian(stats["exvar_all"][b])),
                    float(np.nanmedian(st2["exvar_all"][b])),
                ]
            )
        oA["A2"] = dict(
            daily_rms_vel=rms1,
            daily_rms_vel2=rms2,
            diff=rms2 - rms1,
            diff_ci=ci(bd),
            r_vel_vel2=pearson(common_c, c2),
            rel_by_depth={
                "columns": ["lo", "hi", "n", "rel_vel", "rel_vel2", "exvar_vel", "exvar_vel2"],
                "rows": rows,
            },
        )
        # theory scale w d s: typical blend separation and weight from the template structure
        oA["theory_wds"] = dict(
            note="w*d*s with d = rms daily depth change of clean lines, s = 3 km/s, w = blend",
            rms_daily_depth_change=float(
                np.nanmedian(np.sqrt(np.clip(np.nanmean(Dc_**2 - Ee_**2, axis=0), 0, None))[clean])
            ),
            median_blend=float(np.nanmedian(ll["blend"][clean])),
        )
        oA["theory_wds"]["per_line_ms"] = (
            oA["theory_wds"]["rms_daily_depth_change"] * oA["theory_wds"]["median_blend"] * 3000.0
        )
        oA["theory_wds"]["sqrtN_common_ms"] = oA["theory_wds"]["per_line_ms"] / np.sqrt(
            clean.sum() * 0.2
        )
        # A3: Ca II H
        rowsH = ca_h(a.caches, sol["fname"], day)
        if rowsH:
            ii = np.array(sorted(rowsH))
            core = np.array([rowsH[i][0] for i in ii])
            cen = np.array([rowsH[i][1] for i in ii])
            h2 = np.array([rowsH[i][2] for i in ii])
            dd = day[ii]
            _, core_d, _ = group_means(dd, core, np.ones_like(core))
            _, cen_d, _ = group_means(dd, cen, np.ones_like(cen))
            _, h2_d, _ = group_means(dd, h2, np.ones_like(h2))
            udH = np.unique(dd)
            zpH = np.array([A["zp"][np.searchsorted(ud, x)] for x in udH])
            corec = era_centered(udH, core_d, zpH)
            cenc = era_centered(udH, cen_d, zpH)
            h2c = era_centered(udH, h2_d, zpH)
            commonH = common_c[np.searchsorted(ud, udH)]
            ok = np.isfinite(corec) & np.isfinite(cenc)
            pcen = np.polyfit(corec[ok], cenc[ok], 1)
            # centroid corrected for the common RV (the Sun's own daily RV is in it)
            cen_rel = cenc - commonH
            pcen2 = np.polyfit(corec[ok], cen_rel[ok], 1)
            oA["A3"] = dict(
                n_frames=int(ii.size),
                n_days=int(udH.size),
                core_index_rms=float(np.nanstd(corec)),
                centroid_vs_core_ms_per_unit=float(pcen[0]),
                centroid_minus_rv_vs_core=float(pcen2[0]),
                r_centroid_core=pearson(cenc, corec),
                r_centroid_h2vr=pearson(cenc, h2c),
                r_core_h2vr=pearson(corec, h2c),
                r_core_act=pearson(
                    corec, centred(A["act"], None, A["zp"])[np.searchsorted(ud, udH)]
                ),
                r_core_neid_hk=pearson(corec, A["hk_c"][np.searchsorted(ud, udH)]),
                centroid_rms_ms=float(np.nanstd(cenc)),
                predicted_centroid_shift_rms=float(abs(pcen[0]) * np.nanstd(corec)),
            )
            # residual centroid after the core-shape regression on H2V/R
            okk = ok & np.isfinite(h2c)
            Xh = np.column_stack([np.ones(okk.sum()), corec[okk], h2c[okk]])
            ch, *_ = np.linalg.lstsq(Xh, cenc[okk], rcond=None)
            oA["A3"]["centroid_fit_core_h2"] = [float(x) for x in ch]
            oA["A3"]["centroid_rms_after_core_h2"] = float(np.std(cenc[okk] - Xh @ ch))
            series["caH_days"] = udH
            series["caH_core"] = corec
            series["caH_centroid"] = cenc
            series["caH_h2"] = h2c
        res["A"] = oA
        print("A done", json.dumps(oA["A1"]), flush=True)

    # ------------------------------------------------------------- Test B
    if "B" in only:
        oB = {}
        tref = np.load(a.ref_template)
        aT, dT_depth, info, (gmod, fmod) = theory_coeffs(G, ll, tref, a.phoenix)
        oB["phoenix"] = info
        oB["aT_ms_per_K"] = dict(
            median=float(np.nanmedian(aT[clean])),
            abs_median=float(np.nanmedian(np.abs(aT[clean]))),
            wmean=float(
                np.nansum(aT[clean] / sig_med[clean] ** 2) / np.nansum(1 / sig_med[clean] ** 2)
            ),
        )
        oB["phoenix_depth_per_K_median"] = float(np.nanmedian(dT_depth[clean]))
        # does the PHOENIX depth response predict the measured activity depth slopes?
        if "A" in only:
            oB["spearman_depthslope_vs_phoenix_depth_per_K"] = spear(dslope[clean], dT_depth[clean])
            oB["spearman_vslope_vs_aT"] = spear(vslope[clean], aT[clean])
        xs, ys, ns, vabs = cb_curve(G, ll, extra["lam_flares"])
        oB["cb_curve"] = dict(depth=xs.tolist(), v_ms=ys.tolist(), n=ns)
        # FLARES lambda vs template centre scatter (are they lab wavelengths?)
        okv = np.isfinite(vabs) & clean
        oB["flares_lambda_minus_template_ms"] = dict(
            median=float(np.nanmedian(vabs[okv] + GRAV_Z_MS)),
            mad=float(1.4826 * np.nanmedian(np.abs(vabs[okv] - np.nanmedian(vabs[okv])))),
            spearman_vs_depth=spear(depth[okv], vabs[okv]),
        )
        # FLARES lambda turned out to be a measured (not laboratory) position (see
        # flares_lambda_minus_template_ms); the convective shifts come from PHOENIX
        vcb = cb_phoenix(ll, gmod, fmod)
        xs, ys, ns = [], [], []
        for lo, hi in zip(
            [0.03, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8],
            [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 1.0],
            strict=True,
        ):
            b = clean & (depth >= lo) & (depth < hi) & np.isfinite(vcb) & (np.abs(vcb) < 2500)
            if b.sum() < 20:
                continue
            xs.append(float(np.median(depth[b])))
            ys.append(float(np.median(vcb[b])))
            ns.append(int(b.sum()))
        xs, ys = np.array(xs), np.array(ys)
        oB["cb_curve_phoenix"] = dict(depth=xs.tolist(), v_ms=ys.tolist(), n=ns)
        cbk = np.interp(depth, xs, ys)
        # plage suppresses the blueshift: a redshift proportional to |CB|; zero at the
        # deepest lines (the reference velocity of the corrected RV)
        a_cb = -(cbk - ys[-1])
        variants = {
            "none": [],
            "cb": [a_cb],
            "phoenix": [aT],
            "cb+phoenix": [a_cb, aT],
            "depth_linear": [depth],
        }
        idx = clean_idx
        fits = {}
        for name, des in variants.items():
            for vname, rr in (("raw", r), ("detrended", G["r_det"])):
                _, Dlv, Elv = group_means(day, rr, sig)
                cf, er = daily_fit(Dlv, Elv, idx, des)
                vc = centred(cf[:, 0], er[:, 0], A["zp"])
                fits[(name, vname)] = (vc, cf, er)
        out = {}
        for vname in ("raw", "detrended"):
            base_vc = fits[("none", vname)][0]
            out[vname] = {}
            for name in variants:
                vc, cf, er = fits[(name, vname)]
                d = {}
                d["daily_rms"] = float(np.sqrt(np.nanmean(vc**2)))
                bd = []
                nd = ud.size
                for _ in range(a.n_boot):
                    i = rng.integers(0, nd, nd)
                    bd.append(
                        np.sqrt(np.nanmean(vc[i] ** 2)) - np.sqrt(np.nanmean(base_vc[i] ** 2))
                    )
                d["diff_vs_none"] = d["daily_rms"] - float(np.sqrt(np.nanmean(base_vc**2)))
                d["diff_ci"] = ci(bd)
                if cf.shape[1] > 1:
                    for k in range(1, cf.shape[1]):
                        xk = centred(cf[:, k], er[:, k], A["zp"])
                        d[f"x{k}_rms"] = float(np.sqrt(np.nanmean(xk**2)))
                        d[f"x{k}_err_med"] = float(np.nanmedian(er[:, k]))
                        d[f"x{k}_ml_excess"] = float(excess_ml(xk, er[:, k]))
                        d[f"x{k}_r_act"] = pearson(xk, centred(A["act"], None, A["zp"]))
                        d[f"x{k}_r_hk"] = pearson(xk, A["hk_c"])
                        d[f"x{k}_r_common"] = pearson(xk, base_vc)
                        series[f"B_{vname}_{name}_x{k}"] = xk
                out[vname][name] = d
            # cross-fit: choose the variant on one half, evaluate on the other
            pooled = np.full(ud.size, np.nan)
            chosen = []
            for h in (0, 1):
                sel = A["halves"] == h
                ev = ~sel
                best = min(
                    variants, key=lambda n: np.sqrt(np.nanmean(fits[(n, vname)][0][sel] ** 2))
                )
                chosen.append(best)
                pooled[ev] = fits[(best, vname)][0][ev]
            bd = []
            for _ in range(a.n_boot):
                i = rng.integers(0, ud.size, ud.size)
                bd.append(
                    np.sqrt(np.nanmean(pooled[i] ** 2)) - np.sqrt(np.nanmean(base_vc[i] ** 2))
                )
            out[vname]["crossfit"] = dict(
                chosen=chosen,
                rms=float(np.sqrt(np.nanmean(pooled**2))),
                rms_none=float(np.sqrt(np.nanmean(base_vc**2))),
                diff_ci=ci(bd),
            )
        oB["fits"] = out
        # dT from the depth changes (the spectral "dTemp" route): per day, the
        # clean lines' daily depth changes regressed on PHOENIX's depth response per K
        rd = zero_and_clip(sol["dep"], sol["dep_sig"], sol["zp_era"])
        _, Ddep, Edep = group_means(day, rd, sol["dep_sig"])
        okd = clean & np.isfinite(dT_depth)
        idd = np.where(okd)[0]
        cfd, erd = daily_fit(Ddep, Edep, idd, [dT_depth])
        xT = centred(cfd[:, 1], erd[:, 1], A["zp"])
        rv_pred = oB["aT_ms_per_K"]["wmean"] * xT
        oB["dT_from_depths"] = dict(
            rms_K=float(np.sqrt(np.nanmean(xT**2))),
            err_med_K=float(np.nanmedian(erd[:, 1])),
            ml_excess_K=float(excess_ml(xT, erd[:, 1])),
            r_act=pearson(xT, centred(A["act"], None, A["zp"])),
            r_hk=pearson(xT, A["hk_c"]),
            r_common=pearson(xT, common_c),
            rv_bias_rms_ms=float(np.sqrt(np.nanmean(rv_pred**2))),
            depth_intercept_rms=float(
                np.sqrt(np.nanmean(centred(cfd[:, 0], erd[:, 0], A["zp"]) ** 2))
            ),
        )
        series["dT_depth"] = xT
        # dT as an activity regressor of the daily RV (slope fitted on one day half,
        # applied to the other, both ways), against CaHK and the sunspot number
        regs = {
            "dT_depth": xT,
            "neid_cahk": A["hk_c"],
            "sunspots": centred(A["act"], None, A["zp"]),
        }
        dec = {}
        for nm, xr in regs.items():
            pooled = np.full(ud.size, np.nan)
            for h in (0, 1):
                sel = (A["halves"] == h) & np.isfinite(xr) & np.isfinite(common_c)
                bslope = np.sum(xr[sel] * common_c[sel]) / np.sum(xr[sel] ** 2)
                ev = A["halves"] != h
                pooled[ev] = common_c[ev] - bslope * np.nan_to_num(xr[ev])
            bd = []
            for _ in range(a.n_boot):
                i = rng.integers(0, ud.size, ud.size)
                bd.append(
                    np.sqrt(np.nanmean(pooled[i] ** 2)) - np.sqrt(np.nanmean(common_c[i] ** 2))
                )
            dec[nm] = dict(
                rms=float(np.sqrt(np.nanmean(pooled**2))),
                rms_none=float(np.sqrt(np.nanmean(common_c**2))),
                diff_ci=ci(bd),
                r=pearson(xr, common_c),
            )
        oB["decorrelation_crossfit"] = dec
        # Lande g (matched lines only) with PHOENIX
        mg = clean & np.isfinite(extra["lande_g"]) & np.isfinite(aT)
        idg = np.where(mg)[0]
        cf0, er0 = daily_fit(Dl, El, idg, [])
        cf1, er1 = daily_fit(Dl, El, idg, [aT, extra["lande_g"]])
        v0 = centred(cf0[:, 0], er0[:, 0], A["zp"])
        v1 = centred(cf1[:, 0], er1[:, 0], A["zp"])
        bd = []
        for _ in range(a.n_boot):
            i = rng.integers(0, ud.size, ud.size)
            bd.append(np.sqrt(np.nanmean(v1[i] ** 2)) - np.sqrt(np.nanmean(v0[i] ** 2)))
        xB = centred(cf1[:, 2], er1[:, 2], A["zp"])
        oB["lande"] = dict(
            n_lines=int(idg.size),
            rms_none=float(np.sqrt(np.nanmean(v0**2))),
            rms_phoenix_lande=float(np.sqrt(np.nanmean(v1**2))),
            diff_ci=ci(bd),
            B_r_act=pearson(xB, centred(A["act"], None, A["zp"])),
            B_ml_excess=float(excess_ml(xB, er1[:, 2])),
        )
        # coefficient tables for Test C
        np.savez(
            os.path.join(a.out_dir, "theory_coeffs.npz"),
            cols=cols,
            aT=aT,
            dT_depth=dT_depth,
            a_cb=a_cb,
            clean=clean,
            sig_med=sig_med,
            center=c,
            depth=depth,
            order_m=ll["order_m"],
            lo=ll["lo"],
            hi=ll["hi"],
            kappa=sol["kappa"],
            vcb=vcb,
        )
        res["B"] = oB
        print("B done", flush=True)

    with open(os.path.join(a.out_dir, "results.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=float)
    np.savez(os.path.join(a.out_dir, "series.npz"), **series)
    print(json.dumps(res, indent=1, default=float)[:20000])


if __name__ == "__main__":
    main()
