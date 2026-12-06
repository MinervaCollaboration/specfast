"""neidsun Part P POST HOC (amendment 1 quality cuts); rules read as descriptions, no verdicts.

usage: python partP_posthoc.py SOLAR_META_DIR TAUCET_META.csv
"""
import glob
import sys

import numpy as np

import common as C
import partP as P
import quality as Q


def main(soldir, taup):
    S = Q.good_days(C.solar(sorted(glob.glob(f"{soldir}/solar_l2_20[0-9][0-9].csv"))))
    ok = P.solar_acf("POST HOC P1 solar DRP, days hp rms <= 1.0", S["jd"], S["v"], S["day"],
                     np.random.default_rng(0), True)
    T = Q.good_nights(C.taucet(taup))
    g, g0, lo, hi, gap, rms = P.tau_gamma("POST HOC P2 tau Ceti DRP, nights rms <= 1.0", T["jd"], T["v"], T["night"],
                                          np.random.default_rng(0), True)
    rho = P.pmode_rho(gap, np.median(T["exptime"]), 4.0e-3)
    f = (g - g0) / rho
    print(f"   p-mode model (4.0 mHz, {np.median(T['exptime']):.0f} s): rho({gap:.0f} s) {rho:+.2f}; implied p-mode "
          f"variance fraction {f:+.2f} -> rms ~{np.sqrt(max(f, 0)) * rms:.2f} m/s of {rms:.2f} (derived, approximate)")
    print(f"   (P1 rule {'met' if ok else 'not met'} on the cut data; all of this is post hoc)")


if __name__ == "__main__":
    main(*sys.argv[1:])
