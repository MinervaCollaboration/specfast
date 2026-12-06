"""neidera2: scale of the night-to-night segment structure in round 1's run A (README "Choice of N").

usage: python ndiag.py RUN_A_DIR PROTO_ERAS.npz TAU_EXPOSURES.csv
"""
import csv
import sys

import numpy as np

sys.path.insert(0, str(__import__("pathlib").Path(__file__).parents[1] / "neidera"))
import score_v2 as S  # noqa: E402


def main(da, erasp, expo):
    E = np.load(erasp)
    era_of = {str(f).replace(".fits", ""): str(e) for f, e in zip(E["fname"], E["era"], strict=True)}
    with open(expo) as fh:
        night_of = {r["file_"].replace(".fits", ""): r["night"] for r in csv.DictReader(fh)}
    A = S.engine_segments(da)
    R = S.analyse(A, era_of, night_of)
    seg = A["segment"]
    tab = {}
    for i in np.where(R["good"])[0]:
        tab.setdefault((int(R["om"][i]), R["night_seg"][i], int(seg[i])), []).append(R["r"][i])
    nm = {k: np.mean(v) for k, v in tab.items()}
    for L in (1, 2, 3, 4):
        x, y = [], []
        for (m, n, s), v in nm.items():
            k2 = (m, n, s + L)
            if k2 in nm:
                x.append(v)
                y.append(nm[k2])
        print(f"lag {L}: r = {np.corrcoef(x, y)[0, 1]:+.3f} over {len(x)} (order, night) pairs")
    print("rule: lag-1 r < 0.1 -> structure finer than a segment (neither remedy expected to help)")


if __name__ == "__main__":
    main(*sys.argv[1:])
