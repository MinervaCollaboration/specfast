"""neidsun data loading (README "Data"): DRP header RVs for the Sun and tau Ceti."""
import csv
import os

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(k, "1")

import numpy as np  # noqa: E402
from astropy.time import Time  # noqa: E402

UTC_TO_LOCAL_DAYS = -7 / 24  # site is UTC-7 (no DST)


def _rows(paths):
    seen = set()
    for p in paths:
        with open(p) as fh:
            for r in csv.DictReader(fh):
                f = r["l2filename"]
                if f in seen:
                    continue
                seen.add(f)
                yield r


def solar(paths, version="v1.5.3"):
    """Selected solar DRP exposures: dict of arrays (jd_mid, v [m/s], day, file), days per README."""
    f, jd, v, dayl = [], [], [], []
    for r in _rows(paths):
        try:
            ex, rv = float(r["exptime"]), float(r["ccfrvmod"])
        except ValueError:
            continue
        if r["swversion"] != version or ex < 50 or not np.isfinite(rv) or rv < -90:
            continue
        f.append(r["l2filename"])
        jd.append(r["date_obs"].replace(" ", "T"))
        v.append(rv * 1000.0)
        dayl.append(ex)
    t = Time(jd, format="isot", scale="utc")
    jdm = t.jd + np.array(dayl) / 2 / 86400
    day = np.floor(jdm - 2400000.5 + UTC_TO_LOCAL_DAYS).astype(int)
    v = np.array(v)
    keep = np.zeros(len(v), bool)
    for d in np.unique(day):
        m = np.where(day == d)[0]
        med = np.median(v[m])
        mm = m[np.abs(v[m] - med) <= 20.0]
        if len(mm) >= 100 and (jdm[mm].max() - jdm[mm].min()) * 24 >= 4:
            keep[mm] = True
    o = np.lexsort((jdm[keep], day[keep]))
    return dict(jd=jdm[keep][o], v=v[keep][o], day=day[keep][o], file=np.array(f)[keep][o])


def taucet(path):
    """tau Ceti DRP exposures with exptime >= 60 s on nights with >= 3 of them."""
    f, iso, v, ex = [], [], [], []
    for r in _rows([path]):
        try:
            e, rv = float(r["exptime"]), float(r["ccfrvmod"])
        except ValueError:
            continue
        if e < 60 or not np.isfinite(rv) or rv < -90:
            continue
        f.append(r["l2filename"])
        iso.append(r["date_obs"].replace(" ", "T"))
        v.append(rv * 1000.0)
        ex.append(e)
    t = Time(iso, format="isot", scale="utc")
    jdm = t.jd + np.array(ex) / 2 / 86400
    night = np.floor(jdm - 2400000.5 + UTC_TO_LOCAL_DAYS - 0.5).astype(int)
    v = np.array(v)
    n = np.bincount(night - night.min())
    keep = n[night - night.min()] >= 3
    o = np.lexsort((jdm[keep], night[keep]))
    return dict(jd=jdm[keep][o], v=v[keep][o], night=night[keep][o], file=np.array(f)[keep][o],
                exptime=np.array(ex)[keep][o])


def runs(jd, grp, gap_s):
    """Run id per exposure: consecutive exposures (sorted by grp, jd) within gap_s and the same grp."""
    new = np.ones(len(jd), bool)
    new[1:] = (grp[1:] != grp[:-1]) | ((jd[1:] - jd[:-1]) * 86400 > gap_s)
    return np.cumsum(new) - 1
