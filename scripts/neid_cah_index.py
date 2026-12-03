"""Ca II H core index of NEID L2 spectra (any star), for activity scaling.

    python -I neid_cah_index.py OUT.csv FILE [FILE ...]

Same definition as the weak-line study's solar Ca II H (``neid_weaklines.ca_h``):
order m = 154 SCIFLUX / SCIBLAZE, rest frame (SSBZ of the order and the
frame's CCF velocity CCFRVMOD), normalised by the 99th percentile of
3990-4010 A, integrated with a 1.09 A FWHM triangle centred on 3969.59 A
(vacuum). Writes date, file, index and NEID's own CaIIHK index per frame.
"""

import csv
import os
import sys

import numpy as np
from astropy.io import fits

C = 299792458.0
LAM0 = 3969.588
IDX = 173 - 154


def main(out, files):
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["date", "file", "core_index", "neid_caiihk"])
        for f in files:
            try:
                h = fits.open(f, memmap=True)
            except Exception:  # noqa: BLE001
                continue
            with h:
                p = h[0].header
                lam = np.asarray(h["SCIWAVE"].data[IDX], float)
                fl = np.asarray(h["SCIFLUX"].data[IDX], float)
                bl = np.asarray(h["SCIBLAZE"].data[IDX], float)
                zb = float(p.get(f"SSBZ{154:03d}", 0.0))
                vrv = float(h["CCFS"].header.get("CCFRVMOD", 0.0)) * 1e3 if "CCFS" in h else 0.0
                lam = lam * (1 + zb) / (1 + vrv / C)
                fn = fl / np.where(bl > 0, bl, np.nan)
                good = np.isfinite(fn) & (lam > 0)
                cs = good & (lam > 3990) & (lam < 4010)
                if cs.sum() < 50:
                    continue
                fn = fn / np.percentile(fn[cs], 99)
                tri = np.clip(1 - np.abs(lam - LAM0) / 1.09, 0, None) * good
                core = float(np.sum(tri * np.nan_to_num(fn)) / np.sum(tri))
                hk = np.nan
                if "ACTIVITY" in h:
                    d = h["ACTIVITY"].data
                    names = [str(x).strip() for x in d["INDEX"]]
                    if "CaIIHK" in names:
                        hk = float(d["VALUE"][names.index("CaIIHK")])
                w.writerow([str(p.get("DATE-OBS", ""))[:10], os.path.basename(f), core, hk])


if __name__ == "__main__":
    main(sys.argv[1], sorted(sys.argv[2:]))
