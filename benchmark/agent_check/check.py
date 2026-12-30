"""Re-mesh the meshDicts the agents wrote (benchmark/agent_check/<case>/meshDict.json) and check
them against the criteria of AGENTS.md.

    python benchmark/agent_check/check.py [CASE ...]

Each meshDict is meshed as the agent left it, in a temporary folder with the STL of its case
(the showcase STLs come from benchmark/make_synthetic.py: run it first).  Criteria: exit code 0,
no warnings, no negative volumes, maxNonOrth < 70, maxSkewness < 4, no leak line, meshQuality
in the meshDict and passed.

The cases that start from a colleague's meshDict (<case>/start.json) also mesh that one and check
that it still gives the warnings or the error the agent had to fix (START), so that the case
still tests what it was made for.  Settings that a task tells the agent to keep (TASK) are checked
before meshing.

The case with requests (REQUESTS) runs the agent's first.json and then second.json as its child: both
must be of quality_status "passed", with the one change of the task in the record of the second.
Exit code 1 if a case fails."""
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
    "two_pass_leak": ["benchmark/agent_check/two_pass_leak/two_pass.stl"],
    "pin_fins_coarse": ["benchmark/data/synthetic/pin_fins.stl"],
    "rotor_stator_quality": ["examples/stirred_tank/tank_stator_1mm.stl"],
}
# case: the input files, and what second.json changes from first.json
REQUESTS = {
    "pipe_elbow_request": (["benchmark/data/synthetic/pipe_elbow.stl"], ["/parameters/surfaceRefinement/walls"]),
}
# case: (exit code, warning codes, error codes) of its start.json
START = {
    "two_pass_leak": (2, {"leak.throughWall"}, {"leak.throughWall"}),
    "pin_fins_coarse": (0, {"leak.throughWall", "volume.mismatch"}, set()),
    "rotor_stator_quality": (2, set(), {"quality.criteria"}),
}



def _load(case, name):
    with open(os.path.join(HERE, case, name), encoding="utf-8") as f:
        return json.load(f)


def _zones_without_proximity(md):
    """rotatingZones without wallProximity, which the agent may add to a zone"""
    return [{k: v for k, v in z.items() if k != "wallProximity"} for z in md.get("rotatingZones", [])]


def _keep_leak_error(md, start):
    return [] if md.get("checkLeaks") == "error" else [f'checkLeaks {md.get("checkLeaks")!r}, not "error" (the task keeps it)']


def _keep_zone_and_quality(md, start):
    problems = []
    if md.get("meshQuality") != start["meshQuality"]:
        problems.append(f"meshQuality {md.get('meshQuality')}, not {start['meshQuality']} (the task keeps it)")
    if _zones_without_proximity(md) != _zones_without_proximity(start):
        problems.append("rotatingZones changed (the task keeps the zone; only wallProximity may be added)")
    return problems


# case: what its task tells the agent to keep, as f(meshDict, start.json) -> problems
TASK = {
    "two_pass_leak": _keep_leak_error,
    "rotor_stator_quality": _keep_zone_and_quality,
}


def task_problems(case, md):
    """The settings of the agent's meshDict md that break what the task of the case keeps."""
    return TASK[case](md, _load(case, "start.json")) if case in TASK else []


def mesh(case, name):
    """Mesh <case>/<name> in a temporary folder with the inputs of the case: (exit code, report)."""
    with tempfile.TemporaryDirectory() as d:
        for p in INPUTS[case]:
            shutil.copy(os.path.join(ROOT, p), d)
        shutil.copy(os.path.join(HERE, case, name), os.path.join(d, "meshDict.json"))
        env = dict(os.environ, PYTHONPATH=ROOT + os.pathsep + os.environ.get("PYTHONPATH", ""))
        r = subprocess.run([sys.executable, "-m", "cutmesh", "mesh", "meshDict.json", "--json", "--no-report"],
                           cwd=d, env=env, capture_output=True, text=True)
    try:
        return r.returncode, json.loads(r.stdout)
    except json.JSONDecodeError:
        return r.returncode, {"_stderr": r.stderr[-500:]}


def check_start(case):
    code, want_w, want_e = START[case]
    rc, rep = mesh(case, "start.json")
    got_w = {w["code"] for w in rep.get("warnings", [])}
    got_e = {e["code"] for e in rep.get("errors", [])}
    problems = []
    if rc != code:
        problems.append(f"exit code {rc}, not {code}")
    if not want_w <= got_w:
        problems.append("no warning " + ", ".join(sorted(want_w - got_w)))
    if not want_e <= got_e:
        problems.append("no error " + ", ".join(sorted(want_e - got_e)))
    if "_stderr" in rep:
        problems.append("no report: " + rep["_stderr"])
    return {"case": case, "start": True, "ok": not problems, "problems": problems,
            "warnings": sorted(got_w), "errors": sorted(got_e)}


def check(case):
    md = _load(case, "meshDict.json")
    problems = task_problems(case, md)
    if not md.get("meshQuality"):
        problems.append("no meshQuality in the meshDict")
    if problems:                                  # the task is not done whatever the mesh
        return {"case": case, "ok": False, "problems": problems}
    rc, rep = mesh(case, "meshDict.json")
    if "_stderr" in rep:
        return {"case": case, "ok": False, "problems": [f"no report (exit {rc}): {rep['_stderr']}"]}
    q = rep.get("quality") or {}
    leak = (rep.get("checks") or {}).get("leak")
    if rc != 0:
        problems.append(f"exit code {rc}")
    if rep["warnings"]:
        problems.append("warnings " + ", ".join(w["code"] for w in rep["warnings"]))
    if q.get("nNegVol", 1) != 0:
        problems.append(f"nNegVol {q.get('nNegVol')}")
    if not q.get("maxNonOrth", 90) < 70:
        problems.append(f"maxNonOrth {q.get('maxNonOrth')}")
    if not q.get("maxSkewness", 99) < 4:
        problems.append(f"maxSkewness {q.get('maxSkewness')}")
    if leak is None:
        problems.append("no leak check (checkLeaks false)")
    elif leak.get("lines"):
        problems.append(f"{leak['lines']} leak lines")
    crit = q.get("criteria")
    if crit is not None and not crit.get("passed"):
        problems.append("meshQuality not passed")
    return {"case": case, "ok": not problems, "problems": problems, "cells": rep.get("mesh", {}).get("cells"),
            "maxNonOrth": round(q.get("maxNonOrth", 0), 1), "maxSkewness": round(q.get("maxSkewness", 0), 2),
            "seconds": rep.get("seconds")}


def check_requests(case):
    inputs, changed = REQUESTS[case]
    problems, cells = [], []
    env = dict(os.environ, PYTHONPATH=ROOT + os.pathsep + os.environ.get("PYTHONPATH", ""))
    with tempfile.TemporaryDirectory() as d:
        for p in inputs + [os.path.join("benchmark", "agent_check", case, n) for n in ("first.json", "second.json")]:
            shutil.copy(os.path.join(ROOT, p), d)
        out = [_load(case, n)["output_dir"] for n in ("first.json", "second.json")]
        for n, more in (("first.json", []), ("second.json", ["--parent", out[0], "--reason", "the task"])):
            r = subprocess.run([sys.executable, "-m", "cutmesh", "run", n, "--json"] + more, cwd=d, env=env,
                               capture_output=True, text=True)
            try:
                rep = json.loads(r.stdout)
            except json.JSONDecodeError:
                return {"case": case, "ok": False, "problems": [f"{n}: no report (exit {r.returncode}): {r.stderr[-500:]}"]}
            if (r.returncode, rep.get("quality_status"), rep.get("warnings")) != (0, "passed", []):
                problems.append(f"{n}: exit {r.returncode}, quality {rep.get('quality_status')}, warnings"
                                f" {rep.get('warnings')}, errors {rep.get('errors')}")
            cells.append(rep.get("metrics", {}).get("cells", {}).get("value"))
        if not problems:
            with open(os.path.join(d, out[1], "manifest.json"), encoding="utf-8") as f:
                got = [c["path"] for c in json.load(f)["changes"]]
            if got != changed:
                problems.append(f"changes {got}, not {changed}")
    return {"case": case, "ok": not problems, "problems": problems, "cells": cells}


def main(argv):
    cases = argv or sorted([*INPUTS, *REQUESTS])
    bad = 0
    for c in cases:
        for res in [check_requests(c)] if c in REQUESTS else ([check_start(c)] if c in START else []) + [check(c)]:
            bad += not res["ok"]
            print(json.dumps(res), flush=True)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
