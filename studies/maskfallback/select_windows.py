"""maskfallback NEID arm, steps 1-3 of the locked PREREG's window rule, from archive metadata only.

usage: python select_windows.py META.csv [OUT_PREFIX]

META.csv is the archive's L2 metadata for one star with every rv/ccf column dropped at download.
1. Qualifying nights (chromatic1's rule): >= 2 Sci exposures of >= 60 s, DRP v1.5.x, before 2026-01-30.
2. Nightly BERV: mean over the night's qualifying exposures of astropy's barycentric correction from the
   queue-header coordinates (qra, qdec) at the exposure mid-time (date_obs + exptime/2), at WIYN.
3. Within each season, sort nights by BERV and greedily form windows [b, b + 5 km/s) from the lowest
   unassigned night. Windows with >= 8 nights are candidates.
Step 4's era test (one DRIFTREF era) needs the frame headers and is applied afterwards; the 15-night cap
(the 15 most recent) is applied after the era test. Night = UTC - 19 h; season as neidera score_v2.
"""
import csv
import os
import sys
from datetime import datetime, timedelta

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

import astropy.units as u  # noqa: E402
import numpy as np  # noqa: E402
from astropy.coordinates import EarthLocation, SkyCoord  # noqa: E402
from astropy.time import Time  # noqa: E402

WIYN = EarthLocation.from_geodetic(lon=-111.6003 * u.deg, lat=31.9583 * u.deg, height=2091.0 * u.m)
WIDTH_KMS, MIN_NIGHTS = 5.0, 8


def season(n):
    y, m = int(n[:4]), int(n[5:7])
    return f"{y if m >= 7 else y - 1}B"


def main(meta, prefix="windows"):
    per = {}
    for r in csv.DictReader(open(meta)):
        assert not any(d in k.lower() for k in r for d in ("rv", "ccf")), "rv/ccf column present"
        try:
            ex = float(r["exptime"])
        except ValueError:
            continue
        if r["obstype"].lower() != "sci" or ex < 60 or not r["swversion"].startswith("v1.5"):
            continue
        t = datetime.fromisoformat(r["date_obs"].replace(" ", "T"))
        if t >= datetime(2026, 1, 30):
            continue
        night = (t - timedelta(hours=19)).date().isoformat()
        per.setdefault(night, []).append((r["l2filename"], t + timedelta(seconds=ex / 2), r["qra"], r["qdec"]))
    nights = sorted(n for n, v in per.items() if len(v) >= 2)
    berv = {}
    for n in nights:
        fr = per[n]
        c = SkyCoord([f[2] for f in fr], [f[3] for f in fr], unit=(u.hourangle, u.deg))
        t = Time([f[1].isoformat() for f in fr], scale="utc")
        berv[n] = float(np.mean(c.radial_velocity_correction(kind="barycentric", obstime=t, location=WIYN).to(u.km / u.s).value))
    print(f"{meta}: {len(nights)} qualifying nights, {sum(len(per[n]) for n in nights)} frames")
    wins = []
    for s in sorted({season(n) for n in nights}):
        todo = sorted((n for n in nights if season(n) == s), key=lambda n: berv[n])
        while todo:
            b = berv[todo[0]]
            w = [n for n in todo if berv[n] < b + WIDTH_KMS]
            todo = [n for n in todo if n not in w]
            wins.append((s, b, sorted(w)))
    with open(f"{prefix}_nights.csv", "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(["window", "season", "night", "berv_kms", "n_frames", "candidate"])
        for i, (s, b, w) in enumerate(wins):
            for n in w:
                wr.writerow([i, s, n, f"{berv[n]:.3f}", len(per[n]), int(len(w) >= MIN_NIGHTS)])
    with open(f"{prefix}_frames.csv", "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(["window", "night", "l2filename"])
        for i, (s, b, w) in enumerate(wins):
            if len(w) >= MIN_NIGHTS:
                for n in w:
                    for f in per[n]:
                        wr.writerow([i, n, f[0]])
    print("window season  BERV range (km/s)   nights frames  first..last  candidate(>=8 nights)")
    for i, (s, b, w) in enumerate(wins):
        print(f"  {i:3d} {s}  [{b:+7.2f}, {b + WIDTH_KMS:+7.2f})  {len(w):4d} {sum(len(per[n]) for n in w):5d}  "
              f"{w[0]}..{w[-1]}  {'yes' if len(w) >= MIN_NIGHTS else 'no'}")


if __name__ == "__main__":
    main(*sys.argv[1:])
