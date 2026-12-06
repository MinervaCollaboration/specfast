"""neidera3: run configurations from round 1's (README "Runs").

usage: python configs3.py ROUND1_WORK_DIR WORK_DIR
"""
import sys
from pathlib import Path

import yaml


def main(r1, work):
    r1, w = Path(r1), Path(work)
    w.mkdir(parents=True, exist_ok=True)
    for base, ad, ac in (("runA", "Ad3", "Ac3"), ("runB", "Bd3", "Bc3")):
        c = yaml.safe_load((r1 / f"{base}.yaml").read_text())
        for name, extra in ((ad, {}), (ac, {"segment_continuum": 2})):
            p = dict(c, output=str(w / name))
            p["solver"] = dict(c["solver"], warm_start=str(r1 / base / "state.pkl"))
            p["outputs"] = dict(c["outputs"], segments=9, **extra)
            (w / f"{name}.yaml").write_text(yaml.safe_dump(p, sort_keys=False))


if __name__ == "__main__":
    main(*sys.argv[1:])
