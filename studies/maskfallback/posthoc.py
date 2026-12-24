"""maskfallback NEID arm, POST HOC (after the locked result was seen; no verdict).

usage: python posthoc.py WORK_DIR WINDOWS

1. Median per-pixel SNR (flux x sqrt(ivar), 18 orders, good pixels) per exposure of every window.
2. Leave-one-night-out: pooled s and D_A, D_B (same bootstrap as score.py) with each night dropped in turn.
3. Timing re-score (README note 8): A and B moved from the engine's geometric midpoint to C's flux-weighted
   midpoint, v += v_corr(t_fw) - v_corr(t_geo), astropy barycentric correction at WIYN for the queue-header
   position; then the locked statistic.
"""
import os
import sys

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

from pathlib import Path  # noqa: E402

import astropy.units as u  # noqa: E402
import numpy as np  # noqa: E402
from astropy.coordinates import EarthLocation, SkyCoord  # noqa: E402
from astropy.io import fits  # noqa: E402
from astropy.time import Time  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import score as S  # noqa: E402
from regress_drp import IDX18, star_from_header  # noqa: E402

METHODS = ("A", "B", "C")


def nightly_table(w, tags, ser):
    """ser[(m, tag)] -> {frame: (v, s, mjd)}; returns nightly means per method, window tags, night keys."""
    nm = {m: [] for m in METHODS}
    win, keys = [], []
    for tag in tags:
        names = S.frames_of(w, tag)
        mjd_of = {n: ser[("A", tag)][n][2] for n in names}
        per = {m: S.nightly(ser[(m, tag)], names, mjd_of) for m in METHODS}
        for k in sorted(per["A"]):
            for m in METHODS:
                nm[m].append(per[m][k])
            win.append(tag)
            keys.append(k)
    return {m: np.array(v) for m, v in nm.items()}, np.array(win), np.array(keys)


def stat(nm, win, keep=None):
    if keep is not None:
        nm = {m: v[keep] for m, v in nm.items()}
        win = win[keep]
    s = {m: S.pooled_rms(nm[m], win) for m in METHODS}
    rng = np.random.default_rng(S.SEED)
    groups = [np.flatnonzero(win == q) for q in np.unique(win)]
    bA, bB = np.empty(S.NBOOT), np.empty(S.NBOOT)
    for i in range(S.NBOOT):
        idx = np.concatenate([rng.choice(g, g.size, replace=True) for g in groups])
        sc = S.pooled_rms(nm["C"], win, idx)
        bA[i] = sc - S.pooled_rms(nm["A"], win, idx)
        bB[i] = sc - S.pooled_rms(nm["B"], win, idx)
    return s, np.percentile(bA, [2.5, 97.5]), np.percentile(bB, [2.5, 97.5]), len(win)


def show(lab, r):
    s, ia, ib, n = r
    print(f"  {lab}: {n} nights; s_A {s['A']:.3f}, s_B {s['B']:.3f}, s_C {s['C']:.3f}; "
          f"D_A {s['C'] - s['A']:+.3f} [{ia[0]:+.3f}, {ia[1]:+.3f}], D_B {s['C'] - s['B']:+.3f} [{ib[0]:+.3f}, {ib[1]:+.3f}]")


def main(work, tags):
    w = Path(work).resolve()
    tags = tags.split(",")
    full = S.load(w, tags)
    ser = {(m, t): full[(m, t, "real")] for m in METHODS for t in tags}
    print("POST HOC. 1. Median per-pixel SNR per exposure (18 orders):")
    for t in tags:
        out = []
        for n in S.frames_of(w, t):
            with fits.open(w / "proc" / "real" / f"{n}.proc.fits", memmap=False) as hl:
                f, iv, g = hl[0].data[0][IDX18], hl["IVAR"].data[0][IDX18], hl["MASK"].data[0][IDX18] == 1
            out.append(np.median((f * np.sqrt(np.clip(iv, 0, None)))[g & (iv > 0)]))
        out = np.array(out)
        lo = np.argmin(out)
        print(f"  {t}: median {np.median(out):.0f}, min {out[lo]:.0f} ({S.frames_of(w, t)[lo]})")
    nm, win, keys = nightly_table(w, tags, ser)
    print("\n2. Leave-one-night-out (locked statistic; nights whose removal moves either upper bound below 0 marked):")
    show("all nights (locked)", stat(nm, win))
    for i in range(len(win)):
        keep = np.arange(len(win)) != i
        r = stat(nm, win, keep)
        night = Time(keys[i] + 19 / 24, format="mjd").iso[:10]
        mark = "  <- both upper bounds < 0" if (r[1][1] < 0 and r[2][1] < 0) else ""
        if mark or abs((r[0]["C"] - r[0]["A"]) - (S.pooled_rms(nm["C"], win) - S.pooled_rms(nm["A"], win))) > 0.1:
            show(f"drop {win[i]} {night}", r)
            print(mark) if mark else None
    print("\n3. Timing re-score: A and B at C's flux-weighted midpoint:")
    loc = EarthLocation.from_geodetic(lon=-111.6003 * u.deg, lat=31.9583 * u.deg, height=2091.0 * u.m)
    ser2 = dict(ser)
    offs = []
    for t in tags:
        c = np.load(w / "ccf" / f"{t}_real_18.npz")
        tfw = {str(f): float(m) for f, m in zip(c["frame"], c["mjd"], strict=True)}
        names = S.frames_of(w, t)
        h = fits.getheader(w / "proc" / "real" / f"{names[0]}.proc.fits")
        st = star_from_header(h)
        sc = SkyCoord(ra=st["ra_deg"] * u.deg, dec=st["dec_deg"] * u.deg)
        tg = np.array([ser[("A", t)][n][2] for n in names])
        tf = np.array([tfw[n] for n in names])
        vc = lambda m: sc.radial_velocity_correction(kind="barycentric", obstime=Time(m, format="mjd", scale="utc"),  # noqa: E731
                                                     location=loc).to(u.m / u.s).value
        dv = vc(tf) - vc(tg)
        offs.append(((tf - tg) * 86400, dv))
        for m in ("A", "B"):
            ser2[(m, t)] = {n: (ser[(m, t)][n][0] + dv[i], ser[(m, t)][n][1], ser[(m, t)][n][2])
                            for i, n in enumerate(names)}
    dt = np.concatenate([o[0] for o in offs])
    dv = np.concatenate([o[1] for o in offs])
    print(f"  flux-weighted - geometric midpoint: median {np.median(dt):+.1f} s, range [{dt.min():+.1f}, {dt.max():+.1f}] s; "
          f"velocity change rms {np.sqrt(np.mean(dv**2)):.3f} m/s, max |{np.max(np.abs(dv)):.3f}| m/s")
    nm2, win2, _ = nightly_table(w, tags, ser2)
    show("re-timed", stat(nm2, win2))


if __name__ == "__main__":
    main(*sys.argv[1:])
