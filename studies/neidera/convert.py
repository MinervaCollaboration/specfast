"""neidera: write the tau Ceti frames (frames.txt) as .proc.fits for the engine.

usage: python convert.py L2_DIR OUT_DIR
"""
import os
import sys

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

from pathlib import Path  # noqa: E402

from specfast.converters.neid_proc import write_neid_proc  # noqa: E402

l2, out = Path(sys.argv[1]), Path(sys.argv[2])
names = Path(__file__).with_name("frames.txt").read_text().split()
for i, n in enumerate(names):
    d = out / f"{n}.proc.fits"
    if not d.exists():
        write_neid_proc(l2 / f"{n}.fits", d, blaze=True)
    print(i, n, flush=True)
