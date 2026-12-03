"""Spectral placebos for the telluric matched filter: the same prediction as
``tellmf_sim.py`` with the telluric spectrum moved, and the static mask moved with it.

    python tellmf_placebo.py --template t.npz --iodine I2.npy --basis basis.npz --orders orders.npz
        --exposures exposures.csv --vsys -16600 --out placebo.npz
        [--shifts -100 ... 100] [--shuffles 60] [--block-a 1.0] [--seed 0]

Placebo kinds (studies/tellmf, addendum 3b):

- shift: the telluric optical depths and the mask are moved by ``dv`` km/s in the observed frame
  (a line at lambda goes to lambda (1 + dv/c); a pixel is masked if the unshifted mask covered
  lambda / (1 + dv/c)).
- shuffle: the order's wavelength range is cut into blocks of ``--block-a`` Angstrom and the
  blocks are permuted at random; optical depths and mask move with their block, so line
  strengths and the
  masked fraction are kept and line positions are not.

For each placebo, exposure and order, the linearised velocity bias of the full absorption at the
exposure's water and airmass (``b_full`` of tellmf_sim, masked) is stored: ``b`` (n_placebo, n_exp,
n_ord). The real prediction (no move) is placebo 0, as a check against tellmf_sim's ``b_full``.
"""

from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tellmf_sim as TS  # noqa: E402

from specfast.conventions import C_KMS  # noqa: E402
from specfast.doppler import ExposureContext  # noqa: E402


def mapping(kind, val, lnlo, lnhi, rng=None, block_a=1.0):
    """g(x): the original ln-lambda whose content lands at x after the move."""
    if kind == "none":
        return lambda x: x
    if kind == "shift":
        d = np.log1p(val / C_KMS)
        return lambda x: x - d
    # shuffle: equal blocks in ln lambda over [lnlo, lnhi]
    width = block_a / np.exp(0.5 * (lnlo + lnhi))
    nb = max(2, int((lnhi - lnlo) / width))
    edges = np.linspace(lnlo, lnhi, nb + 1)
    perm = rng.permutation(nb)

    def g(x):
        x = np.asarray(x, float)
        k = np.clip(np.searchsorted(edges, x, side="right") - 1, 0, nb - 1)
        inside = (x >= lnlo) & (x < lnhi)
        y = edges[perm[k]] + (x - edges[k])
        return np.where(inside, y, x)

    return g


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    for k in ("--template", "--iodine", "--basis", "--orders", "--exposures", "--out"):
        p.add_argument(k, required=True)
    p.add_argument("--vsys", type=float, default=0.0)
    p.add_argument("--snr", type=float, default=150.0)
    p.add_argument("--form", choices=("slant", "zenith"), default="slant")
    p.add_argument("--shifts", type=float, nargs="*", default=[])
    p.add_argument("--shuffles", type=int, default=0)
    p.add_argument("--block-a", type=float, default=1.0)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--only-orders", type=int, nargs="*", default=None)
    p.add_argument(
        "--min-tau",
        type=float,
        default=1e-4,
        help="orders whose max optical depth at 10 mm slant is below this are set to 0",
    )
    a = p.parse_args(argv)
    a.check = 0
    orders, E, orders_in = TS.load_inputs(a, None)
    kinds = (
        [("none", 0.0)]
        + [("shift", v) for v in a.shifts]
        + [("shuffle", k) for k in range(a.shuffles)]
    )
    keys = sorted(orders)
    nexp = len(E["id"])
    B = np.zeros((len(kinds), nexp, len(keys)), np.float32)
    for jo, k in enumerate(keys):
        o = orders[k]
        tl, tw, td = o.tell_parts
        if np.max(10 * tw + td) < a.min_tau:
            print("order", int(orders_in["ordi"][k]), "skipped (no tellurics)", flush=True)
            continue
        lam = orders_in["lam"][k]
        ok = np.isfinite(lam) & (lam > 0)
        lnpix = np.log(lam[ok])
        mask0 = o.mask.copy()
        lnlo, lnhi = lnpix[0] - 1e-4, lnpix[-1] + 1e-4
        variants = []
        for kind, val in kinds:
            rng = (
                np.random.default_rng(a.seed * 100003 + int(val) * 7919 + jo)
                if kind == "shuffle"
                else None
            )
            g = mapping(kind, val, lnlo, lnhi, rng, a.block_a)
            gx = g(tl)
            tw2 = np.interp(gx, tl, tw, left=0.0, right=0.0)
            td2 = np.interp(gx, tl, td, left=0.0, right=0.0)
            gp = g(lnpix)
            idx = np.clip(
                np.round(np.interp(gp, lnpix, np.arange(lnpix.size))).astype(int), 0, lnpix.size - 1
            )
            outside = (gp < lnpix[0]) | (gp > lnpix[-1])
            m2 = np.where(outside, 1.0, mask0[idx])
            variants.append((o.tell_model(tw2, td2), m2))
        for i in range(nexp):
            X, W = E["airmass"][i], E["pwv"][i]
            if not (np.isfinite(X) and np.isfinite(W)):
                B[:, i, jo] = np.nan
                continue
            s = o.setup(E["berv"][i])
            tr = dict(o.truth)
            tr["telluric"] = {"water": np.array([W * X])}
            ctx = ExposureContext(z_bary=s["ctx"].z_bary, airmass=X)
            for kk, (mdl, m2) in enumerate(variants):
                d = mdl.evaluate(tr, ctx) - s["f0"]
                o.mask = m2
                B[kk, i, jo] = o.bias(s, d)[0]
            o.mask = mask0
        o._cache.clear()
        print("order", int(orders_in["ordi"][k]), "done", flush=True)
    summ = dict(
        kinds=[[k, v] for k, v in kinds], block_a=a.block_a, seed=a.seed, form=a.form, vsys=a.vsys
    )
    np.savez_compressed(
        a.out,
        b=B,
        ids=np.array(E["id"]),
        ordi=np.array([int(orders_in["ordi"][k]) for k in keys]),
        kind=np.array([k for k, _ in kinds]),
        val=np.array([v for _, v in kinds], float),
        summary=json.dumps(summ),
    )
    print(json.dumps(summ)[:300])


if __name__ == "__main__":
    main()
