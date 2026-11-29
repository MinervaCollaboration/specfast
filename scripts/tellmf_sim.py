"""Per-exposure RV error from unmodelled tellurics, KiwiSpec orders fitted as whole units.

    python tellmf_sim.py --template t_tau.npz --iodine I2.npy --basis basis.npz
        --orders orders.npz --exposures exposures.csv --out pred.npz
        [--vsys -16600] [--form slant] [--nproc 2] [--check 4]
        [--tmpl-tell DV_KMS KW KD [WEIGHT]] ...

The prediction behind the telluric matched-filter test (studies/tellmf).

Truth: a NEID coadd of the star (rest frame; ``--vsys`` m/s) times the iodine
cell times the telluric transmission

    T = exp(-(W_slant * tau_w + X * tau_d)),

fixed in the observed frame, all convolved with a Gaussian LSF that brings the
NEID coadd to R ~ 80,000 (sigma 1.10 km/s added, as ``weaklines_sim.py``).
``tau_w`` (per mm of line-of-sight water) and ``tau_d`` (per airmass) come
from ``tellmf_basis.py``; ``--form slant`` (default) uses its slant-form
basis, ``zenith`` its zenith form (then W_slant is replaced by X * W_zenith,
which is the same thing for that basis).

Fitting model: star times iodine without tellurics, the same template (so the
telluric absorption is the only mismatch), one unit per echelle order as in
production: the order's pixel wavelengths (``orders.npz``: ``lam``, already
trimmed as production trims them), quadratic wavelength, 3-term continuum,
iodine strength and velocity free; LSF fixed. Photon weights from the
order's per-pixel S/N profile (``snr``, scaled to ``--snr`` at its median);
pixels with ``mask == False`` (production's static telluric mask) carry no
weight.

Exposures (``exposures.csv``: ``id,berv_kms,airmass,pwv_zenith_mm``): for
each exposure and order, the linearised velocity bias (m/s; Jacobian of the
fitting model at the truth, photon weights) for

- ``b_w``: tau_w at 1 mm line-of-sight water (unit water, linear part);
- ``b_d``: tau_d at airmass 1 (dry, linear part);
- ``b_full``: the full absorption at the exposure's water and airmass;
- ``b_full_nomask``: the same without the mask (reference).

Template tellurics (``--tmpl-tell``, repeatable; addendum 2 of studies/tellmf): an
observed stellar template carries telluric lines from its own epoch(s). They move
with the star. Each epoch is given as the shift ``DV_KMS`` of its telluric lines in
the star's rest frame (the template's frame), its line-of-sight water ``KW`` (mm,
basis units) and airmass ``KD``; several epochs are combined as their weighted
mean optical depth. Then, per exposure and order,

- ``b_tmpl``: the bias from that star-frame absorption, exp(-tau_K), applied to the
  data (the template carries it, the data do not, so it enters with a minus sign);
- ``b_net = b_full - b_tmpl``: the error with the template's own tellurics.

The Jacobian depends on BERV only; it is cached on a 0.05 km/s BERV grid.
``--check N`` compares linearised and full non-linear fits (``fit_block``)
for the full absorption on N (exposure, order) pairs, with the absorption
scaled up 10x so that the comparison is not limited by solver tolerance.
"""

from __future__ import annotations

import argparse
import csv
import json
from multiprocessing import Pool

import numpy as np
from scipy.ndimage import maximum_filter1d, uniform_filter1d

from specfast.conventions import C_KMS
from specfast.doppler import (
    ExposureContext,
    ForwardModel,
    GaussianLSF,
    IodineCell,
    LnGrid,
    PolynomialContinuum,
    PolynomialWavelength,
    StarTemplate,
)
from specfast.doppler.fit import fit_block
from specfast.doppler.library import Telluric
from specfast.doppler.model import ParameterLayout

LSF_SIGMA_MPS = 1100.0
BERV_STEP = 0.05  # km/s, Jacobian cache


def envelope_norm(lam, f, width_kms=40.0):
    dl = np.median(np.diff(np.log(lam)))
    n = max(3, int(width_kms / C_KMS / dl))
    env = uniform_filter1d(maximum_filter1d(f, n), n)
    return f / np.maximum(env, f)


def stitch(grids, values, lo, hi):
    """One increasing (lam, value) series over [lo, hi] from overlapping echelle orders:
    each wavelength is taken from the order in which it lies farthest from the edges."""
    pieces = []
    spans = []
    for g, v in zip(grids, values, strict=True):
        ok = np.isfinite(v) & (g > 0)
        if ok.sum() < 10:
            continue
        g, v = g[ok], v[ok]
        if g[-1] < lo or g[0] > hi:
            continue
        spans.append((g[0], g[-1]))
        pieces.append((g, v))
    if not pieces:
        raise ValueError(f"no order covers {lo:.1f}-{hi:.1f}")
    o = np.argsort([s[0] for s in spans])
    pieces = [pieces[k] for k in o]
    spans = [spans[k] for k in o]
    out_l, out_v = [], []
    for k, (g, v) in enumerate(pieces):
        a = (
            spans[k][0]
            if k == 0
            else 0.5 * (max(spans[k][0], spans[k - 1][0]) + min(spans[k][1], spans[k - 1][1]))
        )
        if k > 0 and spans[k][0] > spans[k - 1][1]:  # gap: no overlap
            a = spans[k][0]
        b = spans[k][1]
        if k + 1 < len(pieces):
            nb = spans[k + 1]
            if nb[0] <= spans[k][1]:
                b = 0.5 * (max(spans[k][0], nb[0]) + min(spans[k][1], nb[1]))
        s = (g >= a) & (g < b)
        out_l.append(g[s])
        out_v.append(v[s])
    lam = np.concatenate(out_l)
    val = np.concatenate(out_v)
    o = np.argsort(lam)
    lam, val = lam[o], val[o]
    keep = np.concatenate([[True], np.diff(lam) > 0])
    return lam[keep], val[keep]


class Order:
    """One production order as one fitting unit."""

    def __init__(self, lam_pix, snr_pix, mask, star, iodine, tell, vsys, tmpl_tell=None):
        self.npix = lam_pix.size
        x = np.arange(self.npix, dtype=float)
        wl = PolynomialWavelength.for_pixels(2, self.npix)
        c = np.polynomial.polynomial.polyfit(wl.scaled(x), lam_pix, 2)
        self.wave_coeffs = c
        grid = LnGrid.covering(
            lam_pix.min() - 1.0, lam_pix.max() + 1.0, step_kms=0.2, margin_kms=60.0
        )
        lsf = GaussianLSF.for_grid(grid, max_sigma_mps=LSF_SIGMA_MPS)
        sl, sf = star
        j = (sl > grid.lnlam[0] - 2e-3) & (sl < grid.lnlam[-1] + 2e-3)
        st = StarTemplate(lnlam=sl[j], flux=sf[j])
        j = (iodine.lnlam > grid.lnlam[0] - 1e-3) & (iodine.lnlam < grid.lnlam[-1] + 1e-3)
        i2 = IodineCell(lnlam=iodine.lnlam[j], tau=iodine.tau[j])
        tl, tw, td = tell
        j = (tl > grid.lnlam[0] - 1e-3) & (tl < grid.lnlam[-1] + 1e-3)
        self.tell_parts = (tl[j], tw[j], td[j])
        common = dict(
            wavelength=wl,
            continuum=PolynomialContinuum.for_pixels(2, self.npix),
            lsf=lsf,
            grid=grid,
            pixels=x,
        )
        self.model = ForwardModel(factors=(st, i2), **common)
        self.model_K = None
        if tmpl_tell:
            tauK = np.zeros_like(st.lnlam)
            wsum = 0.0
            for dv, kw, kd, wt in tmpl_tell:  # telluric lines shifted into the star's rest frame
                x = st.lnlam - np.log1p(dv / C_KMS)
                tauK += wt * (
                    kw * np.interp(x, tl, np.clip(tw, 0, None))
                    + kd * np.interp(x, tl, np.clip(td, 0, None))
                )
                wsum += wt
            stK = StarTemplate(lnlam=st.lnlam, flux=st.flux * np.exp(-tauK / wsum))
            self.model_K = ForwardModel(factors=(stK, i2), **common)
        self._common = common
        self._st, self._i2 = st, i2
        self.truth = {
            "wavelength": {"coeffs": c.copy()},
            "continuum": {"coeffs": np.array([1.0e4, 0.0, 0.0])},
            "lsf": {"sigma": np.array([LSF_SIGMA_MPS])},
            "star": {"v": np.array([float(vsys)])},
            "iodine": {"k": np.array([1.0])},
        }
        self.layout = ParameterLayout.free(self.model)
        sc = {
            "star": 500.0,
            "iodine": 1e-2,
            "wavelength": 1e-3,
            "continuum": 1.0,
        }  # steps = 0.1 x: 50 m/s for v
        self.scales = np.concatenate([np.full(n, sc[cname]) for cname, _, n in self.layout.entries])
        off = 0
        for cname, q, n in self.layout.entries:
            if (cname, q) == ("star", "v"):
                self.iv = off
            off += n
        self.snr_pix = snr_pix
        self.mask = mask.astype(float)
        self._cache = {}

    def tell_model(self, tau_w, tau_d):
        tl = Telluric(lnlam=self.tell_parts[0], tau_dry=tau_d, tau_water=tau_w)
        return ForwardModel(factors=(self._st, self._i2, tl), **self._common)

    def setup(self, berv):
        key = int(round(berv / BERV_STEP))
        if key in self._cache:
            return self._cache[key]
        ctx = ExposureContext(z_bary=key * BERV_STEP / C_KMS)
        p0 = self.layout.pack(self.truth)
        f0 = self.model.evaluate(self.truth, ctx)
        J = np.empty((f0.size, p0.size))
        for k in range(p0.size):
            h = np.zeros_like(p0)
            h[k] = self.scales[k] * 0.1
            fp = self.model.evaluate(self.layout.unpack(p0 + h, self.truth), ctx)
            fm = self.model.evaluate(self.layout.unpack(p0 - h, self.truth), ctx)
            J[:, k] = (fp - fm) / (2 * h[k])
        var = f0 * self.truth["continuum"]["coeffs"][0] / self.snr_pix**2
        w = 1.0 / var
        # unit tellurics at this BERV (they do not move; the star does)
        tw, td = self.tell_parts[1], self.tell_parts[2]
        z = np.zeros_like(tw)
        tr = dict(self.truth)
        tr["telluric"] = {"water": np.array([1.0])}
        ctx1 = ExposureContext(z_bary=ctx.z_bary, airmass=1.0)
        d_w = self.tell_model(tw, z).evaluate(tr, ctx1) - f0
        d_d = self.tell_model(z, td).evaluate(tr, ctx1) - f0
        out = dict(ctx=ctx, f0=f0, J=J, w=w, d_w=d_w, d_d=d_d)
        if self.model_K is not None:
            out["d_K"] = self.model_K.evaluate(self.truth, ctx) - f0
        self._cache[key] = out
        return out

    def bias(self, s, delta, masked=True):
        w = s["w"] * self.mask if masked else s["w"]
        J = s["J"]
        A = J.T @ (J * w[:, None])
        dp = np.linalg.solve(A, J.T @ (w * delta))
        return float(dp[self.iv]), float(np.sqrt(np.linalg.pinv(A)[self.iv, self.iv]))

    def delta_full(self, s, wslant, airmass, scale=1.0):
        tr = dict(self.truth)
        tr["telluric"] = {"water": np.array([wslant * scale])}
        ctx = ExposureContext(z_bary=s["ctx"].z_bary, airmass=airmass * scale)
        m = self.tell_model(self.tell_parts[1], self.tell_parts[2])
        return m.evaluate(tr, ctx) - s["f0"], m, tr, ctx

    def full_fit_dv(self, s, wslant, airmass, scale):
        d, _, _, _ = self.delta_full(s, wslant, airmass, scale)
        data = s["f0"] + d
        sig = np.where(self.mask > 0, np.sqrt(1 / s["w"]), np.inf)
        start = {c: dict(v) for c, v in self.truth.items()}
        fit = fit_block(self.model, data, sig, s["ctx"], start, solver="gn")
        return float(fit.params["star"]["v"][0]) - float(self.truth["star"]["v"][0])


_G = {}


def _work(k):
    o = _G["orders"][k]
    E = _G["exp"]
    n = len(E["id"])
    res = {
        nm: np.full(n, np.nan)
        for nm in (
            "b_w",
            "b_d",
            "b_full",
            "b_full_nomask",
            "sigma_v",
            "b_w_nomask",
            "b_d_nomask",
            "sigma_v_nomask",
            "b_tmpl",
            "b_tmpl_nomask",
            "b_net",
            "b_net_nomask",
        )
    }
    for i in range(n):
        s = o.setup(E["berv"][i])
        X, W = E["airmass"][i], E["pwv"][i]
        res["b_w"][i], res["sigma_v"][i] = o.bias(s, s["d_w"])
        res["b_d"][i], _ = o.bias(s, s["d_d"])
        res["b_w_nomask"][i], _ = o.bias(s, s["d_w"], masked=False)
        res["b_d_nomask"][i], res["sigma_v_nomask"][i] = o.bias(s, s["d_d"], masked=False)
        if "d_K" in s:
            res["b_tmpl"][i], _ = o.bias(s, s["d_K"])
            res["b_tmpl_nomask"][i], _ = o.bias(s, s["d_K"], masked=False)
        if np.isfinite(W) and np.isfinite(X):
            d, _, _, _ = o.delta_full(s, W * X, X)
            res["b_full"][i], _ = o.bias(s, d)
            res["b_full_nomask"][i], _ = o.bias(s, d, masked=False)
            if "d_K" in s:
                res["b_net"][i] = res["b_full"][i] - res["b_tmpl"][i]
                res["b_net_nomask"][i] = res["b_full_nomask"][i] - res["b_tmpl_nomask"][i]
    checks = []
    nchk = _G["check"]
    if nchk > 0:
        rng = np.random.default_rng(k)
        good = np.where(np.isfinite(E["pwv"]))[0]
        for i in rng.choice(good, min(nchk, good.size), replace=False):
            s = o.setup(E["berv"][i])
            X, W = E["airmass"][i], E["pwv"][i]
            d, _, _, _ = o.delta_full(s, W * X, X, scale=10.0)
            lin, _ = o.bias(s, d)
            full = o.full_fit_dv(s, W * X, X, 10.0)
            checks.append([int(i), lin, full])
    print("order", k, "done; cached BERV nodes", len(o._cache), flush=True)
    o._cache.clear()
    return k, res, checks


def load_inputs(a, tmpl_tell=None):
    """Orders (``Order`` per production order) and exposures from the parsed arguments."""
    t = np.load(a.template)
    b = np.load(a.basis)
    tw_key, td_key = ("tau_w_slant", "tau_d_slant") if a.form == "slant" else ("tau_w", "tau_d")
    i2 = np.load(a.iodine, allow_pickle=False)
    lam_i2 = i2[0] * 10.0
    iodine = IodineCell.from_transmission(np.log(lam_i2), envelope_norm(lam_i2, i2[1]))
    orders_in = np.load(a.orders)
    rows = list(csv.DictReader(open(a.exposures)))
    E = dict(
        id=[r["id"] for r in rows],
        berv=np.array([float(r["berv_kms"]) for r in rows]),
        airmass=np.array([float(r["airmass"]) for r in rows]),
        pwv=np.array(
            [
                float(r["pwv_zenith_mm"]) if r["pwv_zenith_mm"] not in ("", "nan") else np.nan
                for r in rows
            ]
        ),
    )
    orders = {}
    sel = (
        range(len(orders_in["ordi"]))
        if a.only_orders is None
        else [k for k, oi in enumerate(orders_in["ordi"]) if int(oi) in a.only_orders]
    )
    for k in sel:
        lam = orders_in["lam"][k]
        ok = np.isfinite(lam) & (lam > 0)
        lam, snr, mask = lam[ok], orders_in["snr"][k][ok], orders_in["mask"][k][ok]
        lo, hi = lam.min() - 3.0, lam.max() + 3.0
        # star: NEID orders stitched, each normalised as weaklines_sim does
        sg, sv = [], []
        for oi in range(len(t["orders_m"])):
            g, f = t["grid"][oi], t["tmpl"][oi]
            okf = np.isfinite(f) & (g > 0)
            if okf.sum() < 100 or g[okf][-1] < lo or g[okf][0] > hi:
                continue
            ff = np.full(f.shape, np.nan)
            ff[okf] = np.clip(f[okf] / np.percentile(f[okf], 99), 0.0, 1.05)
            sg.append(g)
            sv.append(ff)
        sl, sf = stitch(sg, sv, lo - 5, hi + 5)
        bl, bw = stitch(list(b["grid"]), list(b[tw_key]), lo - 5, hi + 5)
        bl2, bd = stitch(list(b["grid"]), list(b[td_key]), lo - 5, hi + 5)
        bd = np.interp(bl, bl2, bd)
        bd_used = bd if getattr(a, "signed_dry", False) else np.clip(bd, 0, None)
        snr_pix = a.snr * snr / np.median(snr[snr > 0])
        snr_pix = np.clip(snr_pix, 1e-3, None)
        orders[k] = Order(
            lam,
            snr_pix,
            mask,
            (np.log(sl), sf),
            iodine,
            (np.log(bl), np.clip(bw, 0, None), bd_used),
            a.vsys,
            tmpl_tell,
        )
    return orders, E, orders_in


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    p.add_argument("--template", required=True)
    p.add_argument("--iodine", required=True)
    p.add_argument("--basis", required=True)
    p.add_argument("--orders", required=True)
    p.add_argument("--exposures", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--vsys", type=float, default=0.0)
    p.add_argument("--snr", type=float, default=150.0)
    p.add_argument("--form", choices=("slant", "zenith"), default="slant")
    p.add_argument("--nproc", type=int, default=1)
    p.add_argument("--check", type=int, default=0, help="non-linear checks per order")
    p.add_argument("--only-orders", type=int, nargs="*", default=None)
    p.add_argument(
        "--signed-dry",
        action="store_true",
        help="keep negative values of the dry basis (an arbitrary signed observer-frame optical "
        "depth, e.g. an iodine-atlas difference; combo study)",
    )
    p.add_argument(
        "--tmpl-tell",
        type=float,
        nargs="+",
        action="append",
        default=None,
        metavar="DV_KMS KW KD [WEIGHT]",
        help="template telluric epoch (repeatable)",
    )
    a = p.parse_args(argv)
    tmpl_tell = None
    if a.tmpl_tell:
        tmpl_tell = []
        for q in a.tmpl_tell:
            if len(q) not in (3, 4):
                p.error("--tmpl-tell takes DV_KMS KW KD [WEIGHT]")
            tmpl_tell.append((q[0], q[1], q[2], q[3] if len(q) == 4 else 1.0))

    orders, E, orders_in = load_inputs(a, tmpl_tell)
    _G.update(orders=orders, exp=E, check=a.check)
    keys = sorted(orders)
    if a.nproc > 1:
        with Pool(a.nproc) as pool:
            out = pool.map(_work, keys, chunksize=1)
    else:
        out = [_work(k) for k in keys]
    nexp, nord = len(E["id"]), len(keys)
    arrs = {nm: np.full((nexp, nord), np.nan) for nm in out[0][1]}
    checks = []
    for j, (k, res, chk) in enumerate(sorted(out, key=lambda r: r[0])):
        for nm, v in res.items():
            arrs[nm][:, j] = v
        checks += [[int(orders_in["ordi"][k])] + c for c in chk]
    summ = dict(
        form=a.form,
        vsys=a.vsys,
        snr=a.snr,
        n_exp=nexp,
        n_ord=nord,
        tmpl_tell=tmpl_tell,
        frac_masked={int(orders_in["ordi"][k]): float(1 - orders[k].mask.mean()) for k in keys},
        checks_ordi_exp_lin_full_x10=checks,
    )
    np.savez_compressed(
        a.out,
        ids=np.array(E["id"]),
        ordi=np.array([int(orders_in["ordi"][k]) for k in keys]),
        berv=E["berv"],
        airmass=E["airmass"],
        pwv=E["pwv"],
        summary=json.dumps(summ),
        **arrs,
    )
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    main()
