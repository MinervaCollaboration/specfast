"""neidsun Part C2 POST HOC (after the registered C2 result; no verdicts).

usage: python partC_posthoc.py A2_RUN_DIR PROTO_ERAS.npz TAU_EXPOSURES.csv
(1) Nightly k and nightly RV against nightly BERV (tellurics move with BERV in the stellar frame).
(2) Night-to-night excess of the RV before and after regressing out nightly k (one term added after
    looking; an upper bound on what a colour correction could do, not a method).
"""
import contextlib
import io
import sys

import numpy as np

import partC as PC


def main(a2dir, erasp, expo):
    with contextlib.redirect_stdout(io.StringIO()):
        D = PC.tau_c2(a2dir, erasp, expo)
    un, nk, nm, ne = D["un"], D["nk"], D["nm"], D["ne"]
    berv = np.array([D["zb"][D["nights"] == u].mean() for u in un])
    seas = D["seas"]
    bervd = berv - np.array([berv[seas == s].mean() for s in seas])
    rng = np.random.default_rng(0)

    def rci(a, b):
        r = np.corrcoef(a, b)[0, 1]
        bs = [np.corrcoef(a[i], b[i])[0, 1] for i in (rng.integers(0, len(a), len(a)) for _ in range(2000))]
        lo, hi = np.nanpercentile(bs, [2.5, 97.5])
        return f"{r:+.3f} [{lo:+.3f}, {hi:+.3f}]"

    print(f"POST HOC, {len(un)} nights (season means removed from all three):")
    print(f"  r(nightly k, BERV) {rci(nk, bervd)}; r(nightly RV, BERV) {rci(nm, bervd)}; "
          f"BERV rms within season {np.std(bervd):.1f} km/s")
    print(f"  r(nightly k, BERV) raw BERV (no season removal) {rci(nk, berv)}")
    b = np.polyfit(nk, nm, 1)
    res = nm - np.polyval(b, nk)
    x0 = PC.S.excess_of(nm, ne)
    x1 = PC.S.excess_of(res, ne)
    print(f"  nightly RV = {b[1]:+.3f} + {b[0]:+.4f} k; night-to-night excess {x0:.3f} -> {x1:.3f} m/s after removing "
          f"the k term (post hoc; one fitted term, 23 nights)")


if __name__ == "__main__":
    main(*sys.argv[1:])
