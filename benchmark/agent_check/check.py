"""Re-mesh the meshDicts the agents wrote (benchmark/agent_check/<case>/meshDict.json) and check
them against the criteria of AGENTS.md.

    python benchmark/agent_check/check.py [CASE ...]

Each meshDict is meshed as the agent left it, in a temporary folder with the STL of its case
(the showcase STLs come from benchmark/make_synthetic.py: run it first).  Criteria: exit code 0,
no warnings, no negative volumes, maxNonOrth < 70, maxSkewness < 4, no leak line, meshQuality
in the meshDict and passed.  Exit code 1 if a case fails."""
import json
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
# case: the input files given to the agent
INPUTS = {
    "stirred_tank_mrf": ["examples/stirred_tank/tank.stl"],
    "heated_duct_cht": ["examples/heated_duct/duct.stl"],
    "buildings_wind": ["examples/buildings/buildings.stl"],
    "pipe_elbow": ["benchmark/data/synthetic/pipe_elbow.stl"],
    "pin_fins": ["benchmark/data/synthetic/pin_fins.stl"],
}


def check(case):
    with open(os.path.join(HERE, case, "meshDict.json"), encoding="utf-8") as f:
        md = json.load(f)
    problems = []
    if not md.get("meshQuality"):
        problems.append("no meshQuality in the meshDict")
    with tempfile.TemporaryDirectory() as d:
        for p in INPUTS[case]:
            shutil.copy(os.path.join(ROOT, p), d)
        shutil.copy(os.path.join(HERE, case, "meshDict.json"), d)
        env = dict(os.environ, PYTHONPATH=ROOT + os.pathsep + os.environ.get("PYTHONPATH", ""))
        r = subprocess.run([sys.executable, "-m", "cutmesh", "mesh", "meshDict.json", "--json", "--no-report"],
                           cwd=d, env=env, capture_output=True, text=True)
        try:
            rep = json.loads(r.stdout)
        except json.JSONDecodeError:
            return {"case": case, "ok": False, "problems": [f"no report (exit {r.returncode}): {r.stderr[-500:]}"]}
    q = rep.get("quality") or {}
    leak = (rep.get("checks") or {}).get("leak", {}).get("lines")
    if r.returncode != 0:
        problems.append(f"exit code {r.returncode}")
    if rep["warnings"]:
        problems.append("warnings " + ", ".join(w["code"] for w in rep["warnings"]))
    if q.get("nNegVol", 1) != 0:
        problems.append(f"nNegVol {q.get('nNegVol')}")
    if not q.get("maxNonOrth", 90) < 70:
        problems.append(f"maxNonOrth {q.get('maxNonOrth')}")
    if not q.get("maxSkewness", 99) < 4:
        problems.append(f"maxSkewness {q.get('maxSkewness')}")
    if leak:
        problems.append(f"{leak} leak lines")
    crit = q.get("criteria")
    if crit is not None and not crit.get("passed"):
        problems.append("meshQuality not passed")
    return {"case": case, "ok": not problems, "problems": problems, "cells": rep.get("mesh", {}).get("cells"),
            "maxNonOrth": round(q.get("maxNonOrth", 0), 1), "maxSkewness": round(q.get("maxSkewness", 0), 2),
            "seconds": rep.get("seconds")}


def main(argv):
    cases = argv or sorted(INPUTS)
    bad = 0
    for c in cases:
        res = check(c)
        bad += not res["ok"]
        print(json.dumps(res))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
