"""Weak-line RV biases simulated with specfast's forward model (KiwiSpec iodine chunks, NEID).

    python weaklines_sim.py --template t_ref.npz --lines lines_ext.npz --iodine I2.npy
        --coeffs theory_coeffs.npz --tellcache CACHE.npz --out sim.json
        [--chunks-per-order 8] [--snr 150]

Truth: the NEID solar coadd (all its weak lines, rest frame, NEID resolution),
used as the stellar spectrum. KiwiSpec: Gaussian LSF bringing the coadd to
R ~ 80,000 (sigma 1.10 km/s added to NEID's ~1.16), 1.3 km/s pixels, 128-pixel
chunks, iodine cell (the legacy 0.1 nm atlas, continuum-normalised); free per
chunk: velocity, quadratic wavelength, linear continuum, iodine strength.
NEID: no cell, wavelength known (simultaneous calibration), 0.6 km/s pixels,
free per chunk: velocity and linear continuum.

Biases are linearised: for a mismatch Delta between the true spectrum and the
model the fit assumes, the parameter change is (J^T W J)^-1 J^T W Delta, with
J the model Jacobian at the truth (central differences of the forward model)
and W the photon weights; checked against full non-linear fits
(``fit_block``) on a few chunks. Chunk velocities combine with their photon
weights. Scenarios (each a mismatch, evaluated over barycentric velocities
-28..+28 km/s):

- ``S1_cut{d}``: the template lacks every line window shallower than d (window
  replaced by a straight line between its edges); truth has them;
- ``S1_noise``: the template carries white noise at S/N 300 per NEID pixel
  (a DSST-like template's noise; one realisation);
- ``S2_cb``: truth lines shifted by the convective-blueshift suppression
  pattern a_k (per unit suppression), template unshifted;
- ``S2_weak{d}``: truth lines shallower than d shifted by 1 m/s (unit
  response of a coherent weak-line shift);
- ``S2_T``: truth lines shifted by the PHOENIX temperature leakage a_T (per K);
- ``S3_tell``: unmodelled telluric absorption from NEID's telluric model of
  one solar frame, fixed in the observer frame, pixels deeper than 1% masked.
"""

from __future__ import annotations

import argparse
import json

import numpy as np
from scipy.ndimage import maximum_filter1d, uniform_filter1d

from specfast.conventions import C_KMS, C_MPS
from specfast.doppler import (
    ExposureContext,
    ForwardModel,
    GaussianLSF,
    IodineCell,
    LnGrid,
    NoGasCell,
    PolynomialContinuum,
    PolynomialWavelength,
    StarTemplate,
)
from specfast.doppler.fit import fit_block
from specfast.doppler.lbl import find_lines
from specfast.doppler.model import ParameterLayout

BERV = np.linspace(-28, 28, 15)  # km/s
NPIX = 128


def envelope_norm(lam, f, width_kms=40.0):
    dl = np.median(np.diff(np.log(lam)))
    n = max(3, int(width_kms / C_KMS / dl))
    env = uniform_filter1d(maximum_filter1d(f, n), n)
    return f / np.maximum(env, f)


def flatten_windows(grid, tmpl, lo, hi):
    """Template with the given windows replaced by straight lines between edges."""
    t = tmpl.copy()
    for a, b in zip(lo, hi, strict=True):
        j = np.where((grid >= a) & (grid <= b))[0]
        if j.size < 3:
            continue
        t[j] = np.interp(grid[j], [grid[j[0]], grid[j[-1]]], [tmpl[j[0]], tmpl[j[-1]]])
    return t


def shift_windows(grid, tmpl, lo, hi, v):
    """Template with each window k shifted by v[k] m/s (spline-free: linear interp)."""
    t = tmpl.copy()
    for a, b, vk in zip(lo, hi, v, strict=True):
        if not np.isfinite(vk) or vk == 0:
            continue
        j = np.where((grid >= a) & (grid <= b))[0]
        if j.size < 3:
            continue
        t[j] = np.interp(grid[j] / (1 + vk / C_MPS), grid, tmpl)
    return t


class Chunk:
    def __init__(self, lam_c, star_ln, star_f, iodine, kind, snr, vsys=0.0):
        self.kind = kind
        pix_kms = 1.3 if kind == "kiwispec" else 0.6
        disp = lam_c * pix_kms / C_KMS
        half = 0.5 * (NPIX - 1) if kind == "kiwispec" else 0.5 * (2 * NPIX - 1)
        npix = NPIX if kind == "kiwispec" else 2 * NPIX
        self.npix = npix
        lam_lo, lam_hi = lam_c - disp * half - 0.5, lam_c + disp * half + 0.5
        grid = LnGrid.covering(lam_lo, lam_hi, step_kms=0.2, margin_kms=60.0)
        self.lsf_sigma = 1100.0 if kind == "kiwispec" else 200.0
        self.star_ln = star_ln
        factors = [StarTemplate(lnlam=star_ln, flux=star_f)]
        if kind == "kiwispec":
            # the atlas cut to the chunk (np.interp over the full 4M-point atlas is slow)
            j = (iodine.lnlam > grid.lnlam[0] - 1e-3) & (iodine.lnlam < grid.lnlam[-1] + 1e-3)
            factors.append(IodineCell(lnlam=iodine.lnlam[j], tau=iodine.tau[j]))
        else:
            factors.append(NoGasCell())
        self.model = ForwardModel(
            wavelength=PolynomialWavelength.for_pixels(2, npix),
            continuum=PolynomialContinuum.for_pixels(1, npix),
            lsf=GaussianLSF.for_grid(grid, max_sigma_mps=max(self.lsf_sigma, 300.0)),
            factors=tuple(factors),
            grid=grid,
            pixels=np.arange(npix, dtype=float),
        )
        self.truth = {
            "wavelength": {"coeffs": np.array([lam_c, disp * half, 0.0])},
            "continuum": {"coeffs": np.array([1.0e4, 0.0])},
            "lsf": {"sigma": np.array([self.lsf_sigma])},
            "star": {"v": np.array([float(vsys)])},
        }
        if kind == "kiwispec":
            self.truth["iodine"] = {"k": np.array([1.0])}
        self.exclude = () if kind == "kiwispec" else (("wavelength", "coeffs"),)
        self.layout = ParameterLayout.free(self.model, exclude=self.exclude)
        self.snr = snr
        self.scales = []
        for c, _, n in self.layout.entries:
            sc = {"star": 10.0, "iodine": 1e-3, "wavelength": 1e-4, "continuum": 1.0}[c]
            self.scales.append(np.full(n, sc))
        self.scales = np.concatenate(self.scales)

    def with_star(self, flux):
        f = list(self.model.factors)
        f[0] = StarTemplate(lnlam=self.star_ln, flux=flux)
        return ForwardModel(
            wavelength=self.model.wavelength,
            continuum=self.model.continuum,
            lsf=self.model.lsf,
            factors=tuple(f),
            grid=self.model.grid,
            pixels=self.model.pixels,
        )

    def setup(self, zb):
        """Jacobian and weights at the truth for barycentric z."""
        ctx = ExposureContext(z_bary=zb)
        p0 = self.layout.pack(self.truth)
        f0 = self.model.evaluate(self.truth, ctx)
        J = np.empty((f0.size, p0.size))
        for k in range(p0.size):
            h = np.zeros_like(p0)
            h[k] = self.scales[k] * 0.1
            fp = self.model.evaluate(self.layout.unpack(p0 + h, self.truth), ctx)
            fm = self.model.evaluate(self.layout.unpack(p0 - h, self.truth), ctx)
            J[:, k] = (fp - fm) / (2 * h[k])
        # photon weights: variance = F * (cont / snr^2)
        var = f0 * self.truth["continuum"]["coeffs"][0] / self.snr**2
        w = 1.0 / var
        self.ctx, self.f0, self.J, self.w = ctx, f0, J, w
        A = J.T @ (J * w[:, None])
        self.cov = np.linalg.pinv(A)
        off = 0
        for c, q, n in self.layout.entries:
            if (c, q) == ("star", "v"):
                self.iv = off
            off += n
        return self

    def bias(self, delta, mask=None):
        w = self.w if mask is None else self.w * mask
        A = self.J.T @ (self.J * w[:, None])
        dp = np.linalg.solve(A, self.J.T @ (w * delta))
        return float(dp[self.iv]), float(np.sqrt(np.linalg.pinv(A)[self.iv, self.iv]))

    def eval_star(self, flux, extra=None):
        m = self.with_star(flux)
        f = m.evaluate(self.truth, self.ctx)
        if extra is not None:
            f = f * extra
        return f

    def full_fit_v(self, model, data):
        start = {c: dict(d) for c, d in self.truth.items()}
        fit = fit_block(
            model,
            data,
            np.sqrt(1 / self.w),
            self.ctx,
            start,
            exclude=self.exclude,
            solver="gn",
        )
        return float(fit.params["star"]["v"][0])


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    p.add_argument("--template", required=True)
    p.add_argument("--lines", required=True)
    p.add_argument("--iodine", required=True)
    p.add_argument("--coeffs", required=True)
    p.add_argument("--tellcache", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--chunks-per-order", type=int, default=8)
    p.add_argument("--snr", type=float, default=150.0)
    p.add_argument("--lam-range", type=float, nargs=2, default=(5000.0, 6200.0))
    p.add_argument("--check", type=int, default=4, help="chunks checked with full fits")
    p.add_argument("--vsys", type=float, default=0.0, help="star velocity (m/s), e.g. tau Cet")
    p.add_argument(
        "--own-lines",
        action="store_true",
        help="line windows from the template itself (another star); the convective "
        "pattern from depth via the solar a_cb(depth) relation; no temperature term",
    )
    a = p.parse_args(argv)
    rng = np.random.default_rng(5)

    t = np.load(a.template)
    co = np.load(a.coeffs)
    if a.own_lines:
        rows = {k: [] for k in ("order_m", "center", "lo", "hi", "depth")}
        for oi, m in enumerate(t["orders_m"]):
            lw = find_lines(t["grid"][oi], t["tmpl"][oi], min_depth=0.002)
            rows["order_m"] += [int(m)] * len(lw)
            for k in ("center", "lo", "hi", "depth"):
                rows[k] += list(getattr(lw, k))
        ll = {k: np.array(v) for k, v in rows.items()}
        o = np.argsort(co["depth"])
        a_cb_full = np.interp(ll["depth"], co["depth"][o], co["a_cb"][o])
        a_T_full = np.zeros(ll["center"].size)
    else:
        ll = np.load(a.lines)
        a_cb_full = np.full(ll["center"].size, np.nan)
        a_T_full = np.full(ll["center"].size, np.nan)
        a_cb_full[co["cols"]] = co["a_cb"]
        a_T_full[co["cols"]] = co["aT"]
    i2 = np.load(a.iodine, allow_pickle=False)
    lam_i2 = i2[0] * 10.0
    trans = envelope_norm(lam_i2, i2[1])
    iodine = IodineCell.from_transmission(np.log(lam_i2), trans)
    tc = np.load(a.tellcache)
    # the frame with the median PWV among the cache's frames
    pw = tc["pwv"]
    jt = int(np.argsort(pw)[len(pw) // 2])
    tell_lam_obs = tc["wref"] * (1 + tc["wscale"][jt])
    tell_dep = tc["tell"][jt] / 65535.0
    pwv_ref = float(pw[jt])

    scen = {}
    res_chunks = []
    orders = [
        oi
        for oi in range(len(t["orders_m"]))
        if np.nanmedian(t["grid"][oi]) > a.lam_range[0]
        and np.nanmedian(t["grid"][oi]) < a.lam_range[1]
    ]
    for oi in orders:
        m = int(t["orders_m"][oi])
        grid, tm = t["grid"][oi], t["tmpl"][oi]
        ok = np.isfinite(tm)
        g, f = grid[ok], tm[ok]
        f = f / np.percentile(f, 99)
        f = np.clip(f, 0.0, 1.05)
        sel = ll["order_m"] == m
        lo, hi, dep = ll["lo"][sel], ll["hi"][sel], ll["depth"][sel]
        variants = {"truth": f}
        for d in (0.01, 0.02, 0.03, 0.05):
            s = dep < d
            variants[f"S1_cut{d}"] = flatten_windows(g, f, lo[s], hi[s])
        # DSST-like noise: S/N 300 per NEID pixel
        variants["S1_noise"] = f + rng.normal(0, 1 / 300.0, f.size) * np.sqrt(
            np.clip(f, 0.05, None)
        )
        shifted = {
            "S2_cb": shift_windows(g, f, lo, hi, a_cb_full[sel]),
            "S2_T": shift_windows(g, f, lo, hi, a_T_full[sel] * 10.0),  # 10 K, scaled below
        }
        for d in (0.03, 0.1):
            v = np.where(dep < d, 100.0, 0.0)  # 100 m/s, scaled to 1 m/s below
            shifted[f"S2_weak{d}"] = shift_windows(g, f, lo, hi, v)
        # unit responses per depth bin (the Test 1 bins, plus the microlines)
        dbins = [0.002, 0.03, 0.06, 0.1, 0.2, 0.4, 0.6, 1.01]
        for d0, d1 in zip(dbins[:-1], dbins[1:], strict=True):
            v = np.where((dep >= d0) & (dep < d1), 100.0, 0.0)
            shifted[f"S2_bin{d0}_{d1}"] = shift_windows(g, f, lo, hi, v)
        v = np.full(lo.size, 100.0)
        shifted["S2_all"] = shift_windows(g, f, lo, hi, v)
        scale = {k: 0.01 for k in shifted}
        scale.update({"S2_cb": 1.0, "S2_T": 0.1})
        lng = np.log(g)
        # chunk centres spread over the order's inner 80%
        edge = 0.1 * (g[-1] - g[0])
        cents = np.linspace(g[0] + edge, g[-1] - edge, a.chunks_per_order)
        for lc in cents:
            if lc < a.lam_range[0] or lc > a.lam_range[1]:
                continue
            for kind in ("kiwispec", "neid"):
                ch = Chunk(lc, lng, f, iodine, kind, a.snr, a.vsys)
                for bv in BERV:
                    zb = bv / C_KMS
                    ch.setup(zb)
                    f_true = ch.f0
                    row = dict(order=m, lam=float(lc), kind=kind, berv=float(bv))
                    _, row["sigma_v"] = ch.bias(np.zeros_like(f_true))
                    for name in (
                        "S1_cut0.01",
                        "S1_cut0.02",
                        "S1_cut0.03",
                        "S1_cut0.05",
                        "S1_noise",
                    ):
                        # truth = full spectrum, fit model = defective template
                        row[name], _ = ch.bias(f_true - ch.eval_star(variants[name]))
                    for name, ff in shifted.items():
                        row[name] = ch.bias(ch.eval_star(ff) - f_true)[0] * scale[name]
                    # S3: tellurics in the observed frame (this chunk's observed wavelengths)
                    lam_pix = ch.model.wavelength.evaluate(
                        ch.truth["wavelength"], ch.model.pixels, ch.ctx
                    )
                    lam_obs_star = lam_pix  # observed frame
                    tl = np.interp(
                        lam_obs_star,
                        tell_lam_obs[oi][tell_lam_obs[oi] > 0],
                        tell_dep[oi][tell_lam_obs[oi] > 0],
                    )
                    mask = (tl < 0.01).astype(float)
                    row["S3_tell"], _ = ch.bias(f_true * (1 - tl) - f_true, mask)
                    row["S3_tell_nomask"], _ = ch.bias(f_true * (1 - tl) - f_true)
                    row["S3_tell_mask2pct"], _ = ch.bias(
                        f_true * (1 - tl) - f_true, (tl < 0.02).astype(float)
                    )
                    row["tell_max_chunk"] = float(tl.max())
                    res_chunks.append(row)
                # full non-linear check on a few chunks
                if a.check > 0 and kind == "kiwispec":
                    ch.setup(0.0)
                    vfull = ch.full_fit_v(ch.with_star(variants["S1_cut0.03"]), ch.f0) - a.vsys
                    vlin, _ = ch.bias(ch.f0 - ch.eval_star(variants["S1_cut0.03"]))
                    scen.setdefault("check_S1_cut0.03", []).append([vlin, vfull])
                    a.check -= 1
        print("order", m, len(res_chunks), flush=True)

    # combine chunks per (kind, BERV) with photon weights
    out = {"n_chunk_rows": len(res_chunks), "snr": a.snr, "pwv_ref_mm": pwv_ref}
    keys = [k for k in res_chunks[0] if k.startswith("S")]
    for kind in ("kiwispec", "neid"):
        rows = [r for r in res_chunks if r["kind"] == kind]
        o = {}
        per_berv = {k: [] for k in keys}
        sig_tot = []
        for bv in BERV:
            rr = [r for r in rows if r["berv"] == bv]
            w = np.array([1 / r["sigma_v"] ** 2 for r in rr])
            sig_tot.append(1 / np.sqrt(w.sum()))
            for k in keys:
                x = np.array([r[k] for r in rr])
                per_berv[k].append(float(np.sum(w * x) / np.sum(w)))
        o["sigma_v_exposure_photon"] = float(np.median(sig_tot))
        o["n_chunks"] = len(rows) // len(BERV)
        for k in keys:
            x = np.array(per_berv[k])
            o[k] = dict(
                mean=float(x.mean()),
                std_over_berv=float(x.std()),
                ptp=float(x.max() - x.min()),
                per_berv=[float(v) for v in x],
            )
            # chunk-level scatter (before combination)
            cx = np.array([r[k] for r in rows])
            o[k]["chunk_rms"] = float(np.sqrt(np.mean((cx - cx.mean()) ** 2)))
        out[kind] = o
    out["check_linear_vs_full"] = scen.get("check_S1_cut0.03", [])
    out["berv_kms"] = BERV.tolist()
    with open(a.out, "w") as fh:
        json.dump(out, fh, indent=1)
    np.save(
        a.out.replace(".json", "_chunks.npy"), np.array(res_chunks, dtype=object), allow_pickle=True
    )
    for kind in ("kiwispec", "neid"):
        for k in keys:
            o = out[kind][k]
            print(kind, k, round(o["mean"], 4), round(o["std_over_berv"], 4), round(o["ptp"], 4))
    print("check", out["check_linear_vs_full"])


if __name__ == "__main__":
    main()
