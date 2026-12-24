"""maskfallback NEID arm: entry condition, method C, injection check and the locked statistic.

usage:
  (ccf2 / score2: the same for the secondary stars, real frames only, no injection check, no verdict)
  python score.py entry WORK_DIR WINDOWS              # step 5: method A's separability.tsv, before any velocity
  python score.py ccf   WORK_DIR WINDOWS [all]        # method C per window and variant -> WORK_DIR/ccf/*.npz
  python score.py score WORK_DIR WINDOWS              # injection check, statistic, decision, reported items

WINDOWS: comma-separated window tags, e.g. HD26965_w16,HD10476_w0. Runs are WORK_DIR/runs/<tag>/<A|B>_<variant>/S2
(variant real, null, inj); R is WORK_DIR/runs/<star>_union/R_real/S2. Frame lists are WORK_DIR/frames/<tag>.txt.
"""
import os
import sys

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

from pathlib import Path  # noqa: E402

import astropy.units as u  # noqa: E402
import numpy as np  # noqa: E402
from astropy.coordinates import EarthLocation  # noqa: E402
from astropy.io import fits  # noqa: E402
from astropy.table import Table  # noqa: E402

from specfast.conventions import barycentric_velocity  # noqa: E402
from specfast.doppler import maskccf  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from inject import P_D, T0  # noqa: E402
from regress_drp import IDX18, mid_time, star_from_header  # noqa: E402

C_MPS = 299792458.0
VARIANTS = ("real", "null", "inj")
NBOOT, SEED, MIN_NIGHTS, ENTRY_MIN = 2000, 0, 20, 9


def frames_of(w, tag):
    return (w / "frames" / f"{tag}.txt").read_text().split()


# ---------------------------------------------------------------- step 5
def entry(w, tags):
    ok = []
    for tag in tags:
        t = Table.read(w / "runs" / tag / "A_real" / "S1" / "separability.tsv", format="ascii.tab")
        t = t[np.isin(t["order"], IDX18)]
        n = int(np.sum(np.asarray(t["degenerate"], int) == 1))
        sep = np.asarray(t["separability"], float)
        flag = n >= ENTRY_MIN
        ok.append(tag) if flag else None
        print(f"{tag}: BERV range {float(t['berv_range_kms'][0]):.2f} km/s, separability {np.median(sep):.3f}; "
              f"degenerate in {n}/{len(t)} orders -> {'ENTERS' if flag else 'DROPPED (no warning)'}")
    print("windows entering:", ",".join(ok))


# ---------------------------------------------------------------- method C
def ccf(w, tags, which="18"):
    out = w / "ccf"
    out.mkdir(exist_ok=True)
    for tag in tags:
        names = frames_of(w, tag)
        for var in VARIANTS:
            dest = out / f"{tag}_{var}_{which}.npz"
            if dest.exists():
                continue
            results, mjd, zbs, bjd, offs = [], [], [], [], []
            lr = None
            for n in names:
                with fits.open(w / "proc" / var / f"{n}.proc.fits", memmap=False) as hl:
                    h = hl[0].header
                    flux, ivar = hl[0].data[0].astype(float), hl["IVAR"].data[0].astype(float)
                    wave, good = hl["WAVE"].data[0].astype(float), hl["MASK"].data[0].astype(bool)
                star = star_from_header(h)
                loc = EarthLocation(lat=float(h["OBSLAT"]) * u.deg, lon=float(h["OBSLON"]) * u.deg,
                                    height=float(h["OBSALT"]) * u.m)
                site = dict(latitude_deg=float(h["OBSLAT"]), longitude_deg=float(h["OBSLON"]),
                            height_m=float(h["OBSALT"]))
                if lr is None:
                    lr = (star["rv_kms"] - 35.0, star["rv_kms"] + 35.0)
                t, off = mid_time(h, star, loc)
                zb = float(np.atleast_1d(maskccf.barycentric_z(t, star, site))[0])
                idx = IDX18 if which == "18" else list(range(flux.shape[0]))
                v = np.where(ivar > 0, 1.0 / np.where(ivar > 0, ivar, 1.0), np.inf)
                g = good & (ivar > 0) & np.isfinite(flux) & (wave > 0)
                vc = float(np.atleast_1d(maskccf.topocentric_guess_kms(star["rv_kms"], zb))[0])
                results.append(maskccf.measure(wave[idx], flux[idx], v[idx], v_center_kms=vc, orders=idx,
                                               good=g[idx], exclude_nm=(), line_range_kms=lr))
                mjd.append(t.mjd)
                zbs.append(zb)
                bjd.append(float(h["SSBJD100"]))
                offs.append(off)
            ser = maskccf.combine_series(results)
            vb = np.array([barycentric_velocity(ser.v_mps[i] / C_MPS, zbs[i]) for i in range(len(names))])
            np.savez(dest, frame=np.array(names), v=vb, v_err=np.asarray(ser.sigma_mps, float), mjd=np.array(mjd),
                     bjd=np.array(bjd), off_s=np.array(offs), n_orders=np.asarray(ser.n_orders),
                     n_fixed=len(ser.orders), clipped=int(np.sum(ser.clipped)))
            print(f"{tag} {var} ({which}): {len(names)} frames, {len(ser.orders)} orders fixed, "
                  f"{int(np.sum(ser.clipped))} clipped", flush=True)


# ---------------------------------------------------------------- loading
def engine_series(run):
    t = Table.read(run / "S2" / "exposures.fits")
    t = t[t["channel"] == "SCI"]
    return {str(f).replace(".fits", ""): (float(v), float(s), float(m))
            for f, v, s, m in zip(t["file"], t["v"], t["v_err"], t["mjd_mid_utc"], strict=True)}


def ccf_series(path):
    d = np.load(path)
    return {str(f): (float(v), float(s), float(m)) for f, v, s, m in zip(d["frame"], d["v"], d["v_err"], d["mjd"],
                                                                          strict=True)}


def good(x):
    return x is not None and np.isfinite(x[0]) and np.isfinite(x[1]) and x[1] > 0


def load(w, tags):
    S = {}
    for tag in tags:
        for var in VARIANTS:
            S[("A", tag, var)] = engine_series(w / "runs" / tag / f"A_{var}")
            S[("B", tag, var)] = engine_series(w / "runs" / tag / f"B_{var}")
            S[("C", tag, var)] = ccf_series(w / "ccf" / f"{tag}_{var}_18.npz")
        star = tag.split("_w")[0]
        S[("R", tag, "real")] = engine_series(w / "runs" / f"{star}_union" / "R_real")
        p = w / "ccf" / f"{tag}_real_all.npz"
        if p.exists():
            S[("Call", tag, "real")] = ccf_series(p)
    return S


# ---------------------------------------------------------------- injection check (README note 5)
def bjd_of(w, n):
    return float(fits.getheader(w / "proc" / "real" / f"{n}.proc.fits")["SSBJD100"])


def wls_k(y, s, ph, win):
    wu = np.unique(win)
    X = np.column_stack([np.sin(ph)] + [(win == q).astype(float) for q in wu])
    W = 1 / s**2
    A = X.T @ (X * W[:, None])
    beta = np.linalg.solve(A, X.T @ (W * y))
    r = y - X @ beta
    chi2r = float(np.sum(W * r**2) / max(1, y.size - X.shape[1]))
    return beta[0], float(np.sqrt(np.linalg.inv(A)[0, 0] * chi2r))


def injection(w, tags, S):
    res = {}
    print("Injection check (K = 1 m/s, P = 7.3 d; pass iff |K_hat - 1| <= 3 x rms_null):")
    for m in ("A", "B", "C"):
        y, yn, s, ph, win = [], [], [], [], []
        for tag in tags:
            for n in frames_of(w, tag):
                r, nu, ij = (S[(m, tag, v)].get(n) for v in VARIANTS)
                if not (good(r) and good(nu) and good(ij)):
                    continue
                y.append(ij[0] - nu[0])
                yn.append(nu[0] - r[0])
                s.append(nu[1])
                ph.append(2 * np.pi * (bjd_of(w, n) - T0) / P_D)
                win.append(tag)
        y, yn, s, ph, win = map(np.asarray, (y, yn, s, ph, win))
        k, sk = wls_k(y, s, ph, win)
        e = yn - np.array([yn[win == q].mean() for q in win])
        rms0 = float(np.sqrt(np.mean(e**2)))
        knull, _ = wls_k(yn, s, ph, win)
        z = (k - 1.0) / sk if sk > 0 else np.inf
        ok = abs(k - 1.0) <= 3 * rms0
        res[m] = ok
        print(f"  {m}: {len(y)} frames; K_hat {k:+.4f} m/s; null: rms {rms0:.4f} m/s, K_null {knull:+.4f}; "
              f"tolerance {3 * rms0:.4f} -> {'PASS' if ok else 'FAIL (excluded from the decision)'}; "
              f"supplementary (no verdict): sigma_K {sk:.4f}, z {z:+.2f}{'  FLAG |z| > 3' if abs(z) > 3 else ''}")
    return res


# ---------------------------------------------------------------- statistic
def nightly(series, names, mjd_of):
    """Inverse-variance nightly means; night = UTC - 19 h."""
    per = {}
    for n in names:
        v, s, _ = series[n]
        per.setdefault(int(np.floor(mjd_of[n] - 19 / 24)), []).append((v, s))
    out = {}
    for k, lst in per.items():
        a = np.array(lst)
        wt = 1 / a[:, 1] ** 2
        out[k] = float(np.sum(wt * a[:, 0]) / np.sum(wt))
    return out


def pooled_rms(nm, win, idx=None):
    """rms over nights of nightly means minus their window's mean (one free offset per window)."""
    if idx is not None:
        nm, win = nm[idx], win[idx]
    r = np.empty_like(nm)
    for q in np.unique(win):
        m = win == q
        r[m] = nm[m] - nm[m].mean()
    return float(np.sqrt(np.mean(r**2)))


def score(w, tags, secondary=False):
    S = load(w, tags)
    if secondary:
        print("SECONDARY STARS (disclosed partly contaminated): real frames only, no injection check, NO VERDICT")
        inj = {m: True for m in ("A", "B", "C")}
    else:
        inj = injection(w, tags, S)
    methods = ("A", "B", "C")
    rows = {m: [] for m in methods + ("R", "Call")}
    win_of, keys = [], []
    for tag in tags:
        names = frames_of(w, tag)
        common = [n for n in names if all(good(S[(m, tag, "real")].get(n)) for m in methods)]
        drop = {m: sum(1 for n in names if not good(S[(m, tag, "real")].get(n))) for m in methods}
        print(f"{tag}: {len(names)} frames, {len(common)} common; failing per method {drop}")
        mjd_of = {n: S[("A", tag, "real")][n][2] for n in common}
        nms = {m: nightly(S[(m, tag, "real")], common, mjd_of) for m in methods}
        rc = [n for n in common if good(S[("R", tag, "real")].get(n))]
        nmr = nightly(S[("R", tag, "real")], rc, mjd_of) if len(rc) == len(common) else None
        nmc = None
        if ("Call", tag, "real") in S:
            ca = [n for n in common if good(S[("Call", tag, "real")].get(n))]
            nmc = nightly(S[("Call", tag, "real")], ca, mjd_of) if len(ca) == len(common) else None
        for k in sorted(nms["A"]):
            for m in methods:
                rows[m].append(nms[m][k])
            rows["R"].append(nmr[k] if nmr else np.nan)
            rows["Call"].append(nmc[k] if nmc else np.nan)
            win_of.append(tag)
            keys.append(k)
    win = np.array(win_of)
    nm = {m: np.array(v) for m, v in rows.items()}
    N = len(win)
    s = {m: pooled_rms(nm[m], win) for m in methods}
    dA, dB = s["C"] - s["A"], s["C"] - s["B"]
    rng = np.random.default_rng(SEED)
    groups = [np.flatnonzero(win == q) for q in np.unique(win)]
    bA, bB = np.empty(NBOOT), np.empty(NBOOT)
    for i in range(NBOOT):
        idx = np.concatenate([rng.choice(g, g.size, replace=True) for g in groups])
        sc = pooled_rms(nm["C"], win, idx)
        bA[i] = sc - pooled_rms(nm["A"], win, idx)
        bB[i] = sc - pooled_rms(nm["B"], win, idx)
    loA, hiA = np.percentile(bA, [2.5, 97.5])
    loB, hiB = np.percentile(bB, [2.5, 97.5])
    print(f"\nPooled over {N} nights in {len(groups)} windows: s_A {s['A']:.3f}, s_B {s['B']:.3f}, s_C {s['C']:.3f} m/s")
    print(f"  D_A = s_C - s_A = {dA:+.3f} m/s, 95% [{loA:+.3f}, {hiA:+.3f}]")
    print(f"  D_B = s_C - s_B = {dB:+.3f} m/s, 95% [{loB:+.3f}, {hiB:+.3f}]")
    excluded = [m for m in methods if not inj[m]]
    if "C" in excluded:
        verdict = "FAIL: C failed the injection check; no adoption"
    elif N < MIN_NIGHTS:
        verdict = f"FAIL: {N} < {MIN_NIGHTS} scored nights"
    else:
        need = [(lab, hi) for lab, hi, m in (("D_A", hiA, "A"), ("D_B", hiB, "B")) if m not in excluded]
        verdict = ("PASS" if all(hi < 0 for _, hi in need) else "FAIL") + \
            f" (upper bounds {', '.join(f'{lab} {hi:+.3f}' for lab, hi in need)}; excluded {excluded or 'none'})"
    print("(secondary: no verdict)" if secondary else f"DECISION: {verdict}")
    print("\nReported without verdicts:")
    for q in np.unique(win):
        m = win == q
        sq = {k: pooled_rms(nm[k][m], win[m]) for k in methods}
        print(f"  {q}: {m.sum()} nights; s_A {sq['A']:.3f}, s_B {sq['B']:.3f}, s_C {sq['C']:.3f}; "
              f"D_A {sq['C'] - sq['A']:+.3f}, D_B {sq['C'] - sq['B']:+.3f} m/s")
    if np.all(np.isfinite(nm["R"])):
        sr = pooled_rms(nm["R"], win)
        print(f"  s_R {sr:.3f} m/s; s_A - s_R {s['A'] - sr:+.3f} m/s")
    if np.all(np.isfinite(nm["Call"])):
        print(f"  C on all usable orders: s {pooled_rms(nm['Call'], win):.3f} m/s")
    for q in np.unique(win):
        c = S[("C", q, "real")]
        d = np.array([c[n][0] - 1e3 * float(fits.getheader(w / "l2" / f"{n}.fits", "CCFS")["CCFRVMOD"])
                      for n in frames_of(w, q) if good(c.get(n))])
        print(f"  {q}: C - DRP CCFRVMOD per exposure: {d.size} frames, mean {d.mean():+.2f}, "
              f"rms about the mean {np.std(d):.3f} m/s")


if __name__ == "__main__":
    cmd, work, tags = sys.argv[1], Path(sys.argv[2]).resolve(), sys.argv[3].split(",")
    if cmd.endswith("2"):  # secondary stars: real frames only (ccf2, score2)
        VARIANTS = ("real",)
    {"entry": lambda: entry(work, tags), "ccf": lambda: ccf(work, tags, *sys.argv[4:]),
     "score": lambda: score(work, tags), "ccf2": lambda: ccf(work, tags, *sys.argv[4:]),
     "score2": lambda: score(work, tags, secondary=True)}[cmd]()
