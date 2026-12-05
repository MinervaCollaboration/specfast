"""chromatic2: fix beta on the burned tau Ceti B2 set (README clarification 1).

usage: python beta.py TAU_B2_RUN_DIR
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "chromatic1"))
import numpy as np  # noqa: E402

import score as C1  # noqa: E402

S = C1.S


def nightly_vk(D, ve, se, kk, ks, keep):
    un, nm, ne, _, _ = S.night_stats(ve[keep], se[keep], D["night"][keep])
    nk = np.array([np.average(kk[keep & (D["night"] == u)], weights=1 / ks[keep & (D["night"] == u)] ** 2)
                   for u in un])
    seas = np.array([S.season(u) for u in un])
    nk = nk - np.array([nk[seas == s].mean() for s in seas])
    return un, nm, nk


def main(run):
    D = C1.load(run)
    ve0, se0 = C1.fit_nok(D, D["v"])
    _, _, kk, ks = C1.fit_k(D, D["v"])
    keep = np.array(["20260130" not in e for e in D["era"]])
    un, nm, nk = nightly_vk(D, ve0, se0, kk, ks, keep)
    b = np.polyfit(nk, nm, 1)[0]
    rng = np.random.default_rng(0)
    bs = []
    for _ in range(2000):
        i = rng.integers(0, len(un), len(un))
        bs.append(np.polyfit(nk[i], nm[i], 1)[0])
    lo, hi = np.percentile(bs, [2.5, 97.5])
    print(f"beta (tau Ceti B2, {len(un)} nights, OLS): {b:+.5f} [{lo:+.5f}, {hi:+.5f}] (units of ln lambda; "
          f"v' = v - beta k)")
    print(f"BETA = {b:.6f}")


if __name__ == "__main__":
    main(*sys.argv[1:])
