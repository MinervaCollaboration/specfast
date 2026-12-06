"""neidera2: round-2 run configurations from round 1's (README "Runs").

usage: python configs2.py ROUND1_WORK_DIR WORK_DIR
"""
import sys
from pathlib import Path

import yaml


def main(r1, work):
    r1, w = Path(r1), Path(work)
    w.mkdir(parents=True, exist_ok=True)
    for base, a2, ac in (("runA", "A2", "Ac"), ("runB", "B2", "Bc")):
        c = yaml.safe_load((r1 / f"{base}.yaml").read_text())
        s = dict(c, output=str(w / a2))
        s["model"] = dict(c["model"], blocks={"split": 9})
        s["solver"] = dict(c["solver"], warm_start=str(r1 / base / "state.pkl"))
        s["outputs"] = dict(c["outputs"], segments=1)
        (w / f"{a2}.yaml").write_text(yaml.safe_dump(s, sort_keys=False))
        p = dict(c, output=str(w / ac))
        p["solver"] = dict(c["solver"], warm_start=str(r1 / base / "state.pkl"))
        p["outputs"] = dict(c["outputs"], segments=9, segment_continuum=2)
        (w / f"{ac}.yaml").write_text(yaml.safe_dump(p, sort_keys=False))


if __name__ == "__main__":
    main(*sys.argv[1:])
