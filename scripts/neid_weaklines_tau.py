"""tau Ceti through the weak-line study's temperature route (NEID L2).

    python neid_weaklines_tau.py --lbl lbl_tau.npz --coeffs theory_coeffs.npz --out tau.json

``lbl_tau.npz``: ``neid_lbl.py measure --depth`` of tau Ceti with the solar
extended line list and the tau Ceti template; ``theory_coeffs.npz`` from
``neid_weaklines.py`` (solar PHOENIX coefficients; tau Ceti is cooler and
metal-poor, so dT here is a solar-PHOENIX-equivalent index, good for the
size of the signal, not for an absolute temperature). Zero points per
NEID drift reference (as the atlas's tau Ceti test). Per night: the clean
lines' depth changes regressed on the depth response per K (dT), the
nightly RV (robust combination of clean lines), NEID's CaIIHK index; and the
velocity leakage a_T x dT.
"""

from __future__ import annotations

import argparse
import json

import numpy as np
from neid_lineatlas import CLIP, MAX_SIG, TELL_MAX, era_centered, zero_and_clip
from neid_weaklines import daily_fit, pearson

from specfast.linestats import combine_lines, excess_ml, group_means


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    p.add_argument("--lbl", required=True)
    p.add_argument("--coeffs", required=True)
    p.add_argument("--out", required=True)
    a = p.parse_args(argv)
    d = np.load(a.lbl)
    co = np.load(a.coeffs)
    cols = co["cols"]
    vel, sig = d["vel"][:, cols].astype(float), d["sig"][:, cols].astype(float)
    dep, dsig = d["dep"][:, cols].astype(float), d["dep_sig"][:, cols].astype(float)
    night = np.array([str(x)[:10] for x in d["meta_date_obs"]])
    era = np.array([str(x) for x in d["meta_driftref"]])
    r = zero_and_clip(vel, sig, era)
    rd = zero_and_clip(dep, dsig, era)
    frac = np.isfinite(r).mean(axis=0)
    sig_med = np.nanmedian(sig, axis=0)
    clean = (
        co["clean"]
        & (d["tell_max"][cols] < TELL_MAX)
        & (frac >= 0.9)
        & (sig_med <= MAX_SIG * 3)
        & np.isfinite(co["dT_depth"])
    )
    idx = np.where(clean)[0]
    un = np.unique(night)
    era_n = np.array([era[night == x][0] for x in un])
    v, e = combine_lines(r[:, idx], sig[:, idx], clip=CLIP)
    _, Dv, Ev = group_means(night, v, e)
    rv = era_centered(un, Dv, era_n)
    _, Dd, Ed = group_means(night, rd, dsig)
    cf, er = daily_fit(Dd, Ed, idx, [co["dT_depth"]])
    dT = era_centered(un, cf[:, 1], era_n)
    hk = d["meta_act"][:, 0]
    _, hkn, _ = group_means(night, hk, np.ones_like(hk))
    hkc = era_centered(un, hkn, era_n)
    aT_w = float(np.nansum(co["aT"][idx] / sig_med[idx] ** 2) / np.nansum(1 / sig_med[idx] ** 2))
    out = dict(
        n_frames=int(night.size),
        n_nights=int(un.size),
        n_lines=int(idx.size),
        rv_rms_nightly=float(np.sqrt(np.nanmean(rv**2))),
        rv_ml_excess=float(excess_ml(rv, Ev)),
        dT_rms_K=float(np.sqrt(np.nanmean(dT**2))),
        dT_err_med_K=float(np.nanmedian(er[:, 1])),
        dT_ml_excess_K=float(excess_ml(dT, er[:, 1])),
        r_dT_hk=pearson(dT, hkc),
        r_dT_rv=pearson(dT, rv),
        r_hk_rv=pearson(hkc, rv),
        hk_rms=float(np.nanstd(hkc)),
        aT_wmean_ms_per_K=aT_w,
        leak_rms_ms=float(abs(aT_w) * np.sqrt(np.nanmean(dT**2))),
    )
    # dT as a regressor of the nightly RV (leave-one-night-out slope)
    res = np.full(un.size, np.nan)
    ok = np.isfinite(dT) & np.isfinite(rv)
    for i in np.where(ok)[0]:
        s = ok.copy()
        s[i] = False
        b = np.sum(dT[s] * rv[s]) / np.sum(dT[s] ** 2)
        res[i] = rv[i] - b * dT[i]
    out["rv_rms_after_dT_loo"] = float(np.sqrt(np.nanmean(res**2)))
    with open(a.out, "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
