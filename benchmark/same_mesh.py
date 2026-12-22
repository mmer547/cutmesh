"""Do two versions of cutmesh write the same meshes?  Meshes the same inputs with the code
of two checkouts on this machine and compares the polyMesh files byte by byte.

    python benchmark/same_mesh.py BASE_TREE HEAD_TREE [--out DIR] [--only NAME ...]

BASE_TREE / HEAD_TREE are checkouts of the repository (each with its Rust extension built,
if any).  Meshed: the examples/stirred_tank meshDicts listed in TANK_CASES (HEAD_TREE's
inputs for both), and the benchmark showcase suite (each tree with its own run_bench.py and
the STLs of its own make_synthetic.py).  Exit code 1 if any mesh differs or fails.

Mesh hashes depend on the machine (see mesh_hash.py), so this builds both meshes here
instead of comparing against stored hashes: that is what the CI job does for a pull
request (the base branch and the pull request on the same runner).

It also compares the time and memory of each mesh (cutmesh_report.json: seconds, cells,
memory.peakGB and the stages of timings) and writes the table to OUT/timings.md.  A case much
slower or bigger in head (SLOW_RATIO and SLOW_MIN seconds, MEM_RATIO and MEM_MIN GB, a stage
STAGE_RATIO and STAGE_MIN seconds) is meshed again in the other order (head first) and keeps
the flag only if it shows again (each side's faster run counts).  Flags are warnings only: the
exit code is that of the mesh comparison, since times on a shared runner vary.
"""
import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from mesh_hash import mesh_hash  # noqa: E402

# the stirred-tank examples (rotating zone, AMI interface, cylindrical base, boundary
# layers, a coarse rotor, an STL rotor, rotor-stator gaps of 1 mm and 0.5 mm: every change
# is checked on both rotor-stator cases)
TANK_CASES = ["meshDict.json", "meshDict_ami.json", "meshDict_cylindrical.json", "meshDict_layers.json",
              "meshDict_coarseRotor.json", "meshDict_stlRotor.json", "meshDict_stator_1mm.json",
              "meshDict_stator.json"]


# a case is flagged when head takes more than both RATIO times and MIN more than base
SLOW_RATIO, SLOW_MIN = 1.25, 2.0          # whole mesh, seconds
STAGE_RATIO, STAGE_MIN = 1.5, 1.0         # one stage of timings, seconds
MEM_RATIO, MEM_MIN = 1.2, 0.1             # peak resident memory, GB


def run(cmd, cwd, env=None, log=None):
    t0 = time.time()
    p = subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, text=True)
    if log:
        with open(log, "w", encoding="utf-8") as f:
            f.write(p.stdout + p.stderr)
    return p.returncode, time.time() - t0


def _tank_name(md):
    return "tank_" + md[len("meshDict"):-len(".json")].strip("_") if md != "meshDict.json" else "tank"


def tank(tree, inputs, out, names):
    """mesh the tank examples of the inputs tree with the code of tree -> {name: case dir}"""
    env = dict(os.environ, PYTHONPATH=os.path.abspath(tree))
    src = os.path.join(inputs, "examples", "stirred_tank")
    res = {}
    for md in names:
        name = _tank_name(md)
        case = os.path.join(out, name)
        rc, t = run([sys.executable, "-m", "cutmesh", md, "-noCheck", "-case", case], src, env, case + ".log")
        print(f"  {name:28s} {'ok' if rc == 0 else 'FAILED'} {t:6.1f} s", flush=True)
        res[name] = case if rc == 0 else None
    return res


def showcase(tree, out, only, make_stls=True):
    """the showcase suite meshed by tree's own run_bench, on the STLs made by tree's own
    make_synthetic.py (run_bench looks for them in its own tree) -> {name: case dir}"""
    if make_stls:
        rc, _ = run([sys.executable, os.path.join(tree, "benchmark", "make_synthetic.py")], tree)
        if rc:
            sys.exit(f"make_synthetic.py failed in {tree}")
    suite = os.path.join(tree, "benchmark", "suites", "showcase.json")
    with open(suite, encoding="utf-8") as f:
        names = [c["name"] for c in json.load(f)["cases"]]
    names = [n for n in names if not only or n in only]
    if not names:
        return {}
    cmd = [sys.executable, os.path.join(tree, "benchmark", "run_bench.py"), suite,
           "--keep", "--no-images", "--out", out]
    for n in names:
        cmd += ["--only", n]
    rc, t = run(cmd, tree, log=out + ".log")
    print(f"  showcase ({len(names)} cases) exit {rc} {t:6.1f} s", flush=True)
    # a case whose run failed (an error after the mesh was written, a crash, a timeout)
    # counts as failed even when its files match: only PASS / WARN are compared
    status = {}
    try:
        with open(os.path.join(out, "results.json"), encoding="utf-8") as f:
            status = {r["name"]: r.get("status") for r in json.load(f)["results"]}
    except (OSError, ValueError, KeyError):
        pass
    res = {}
    for n in names:
        ok = status.get(n) in ("PASS", "WARN")
        if not ok:
            print(f"  {n}: {status.get(n, 'no result')}", flush=True)
        res[n] = os.path.join(out, "cases", n, "case") if ok else None
    return res


def stage_name(name):
    """a stage of timings without its counts: 'octree (147272 leaves)' -> 'octree'"""
    return re.sub(r"\s*\([^()]*\)", "", name).strip()


def perf(case):
    """{seconds, cells, peakGB, timings: {stage: s}} of a case's cutmesh_report.json; None
    without one (a failed run).  A value the report lacks is None."""
    try:
        with open(os.path.join(case, "cutmesh_report.json"), encoding="utf-8") as f:
            r = json.load(f)
    except (OSError, ValueError, TypeError):
        return None
    timings = {}
    for k, v in (r.get("timings") or {}).items():
        timings[stage_name(k)] = timings.get(stage_name(k), 0.0) + v
    return {"seconds": r.get("seconds"), "cells": (r.get("mesh") or {}).get("cells"),
            "peakGB": (r.get("memory") or {}).get("peakGB"), "timings": timings}


def _worse(a, b, ratio, least):
    return a is not None and b is not None and a > 0 and b > a * ratio and b - a >= least


def perf_flags(b, h):
    """what head does much worse than base: ["slower", "memory", "stage NAME"]"""
    if not b or not h:
        return []
    out = []
    if _worse(b["seconds"], h["seconds"], SLOW_RATIO, SLOW_MIN):
        out.append("slower")
    if _worse(b["peakGB"], h["peakGB"], MEM_RATIO, MEM_MIN):
        out.append("memory")
    for k, th in h["timings"].items():
        if _worse(b["timings"].get(k), th, STAGE_RATIO, STAGE_MIN):
            out.append("stage " + k)
    return out


def faster_of(p, q):
    """each value the lower of two runs of one side (a run that failed is left out)"""
    if not p or not q:
        return p or q

    def low(x, y):
        return y if x is None else x if y is None else min(x, y)
    return {"seconds": low(p["seconds"], q["seconds"]), "cells": p["cells"],
            "peakGB": low(p["peakGB"], q["peakGB"]),
            "timings": {k: low(v, q["timings"].get(k)) for k, v in p["timings"].items()}}


def _num(x, fmt):
    return "-" if x is None else format(x, fmt)


def _ratio(a, b):
    return f"{b / a:.2f}" if a and b is not None else "-"


def perf_table(rows):
    """Markdown of rows [(name, base perf, head perf, flags, note)]: the cases, then the stages
    that changed by more than 20 % and 0.5 s (or are in one side only)"""
    md = ["| case | cells base / head | seconds base / head | ratio | peak GB base / head | ratio | flags |",
          "|---|---|---|---:|---|---:|---|"]
    stages = []
    for name, b, h, flags, note in rows:
        if not b or not h:
            md.append(f"| {name} | | | | | | failed in {'both' if not b and not h else 'base' if not b else 'head'} |")
            continue
        cells = f"{_num(b['cells'], 'd')} / {_num(h['cells'], 'd')}" + (" (differ)" if b["cells"] != h["cells"] else "")
        md.append(f"| {name} | {cells} | {_num(b['seconds'], '.1f')} / {_num(h['seconds'], '.1f')} | "
                  f"{_ratio(b['seconds'], h['seconds'])} | {_num(b['peakGB'], '.2f')} / {_num(h['peakGB'], '.2f')} | "
                  f"{_ratio(b['peakGB'], h['peakGB'])} | {', '.join(flags + ([note] if note else []))} |")
        for k in list(b["timings"]) + [k for k in h["timings"] if k not in b["timings"]]:
            tb, th = b["timings"].get(k), h["timings"].get(k)
            if tb is None or th is None or (abs(th - tb) >= 0.5 and max(th, tb) > 1.2 * min(th, tb)):
                stages.append(f"| {name} | {k} | {_num(tb, '.2f')} | {_num(th, '.2f')} | {_ratio(tb, th)} |")
    if stages:
        md += ["", "Stages that changed by more than 20 % and 0.5 s:", "",
               "| case | stage | base s | head s | ratio |", "|---|---|---:|---:|---:|"] + stages
    return "\n".join(md) + "\n"


def perf_report(a, got, tank_names):
    """the time and memory table of the meshes in got ({"base"|"head": {name: case dir}}),
    the flagged cases meshed again head first; OUT/timings.md and ::warning:: lines in the CI"""
    perfs = {label: {n: perf(c) if c else None for n, c in got[label].items()} for label in got}
    flagged = [n for n in got["head"] if perf_flags(perfs["base"].get(n), perfs["head"][n])]
    if flagged:
        print(f"\nmuch slower or bigger: {', '.join(flagged)}; meshing them again, head first", flush=True)
        for label, tree in (("head", a.head), ("base", a.base)):
            out = os.path.join(a.out, label + "_again")
            shutil.rmtree(out, ignore_errors=True)
            os.makedirs(out)
            again = tank(tree, a.head, out, [m for m in tank_names if _tank_name(m) in flagged])
            names = [n for n in flagged if n not in again]
            if names:
                again.update(showcase(tree, os.path.join(out, "showcase"), names, make_stls=False))
            for n, c in again.items():
                perfs[label][n] = faster_of(perfs[label].get(n), perf(c) if c else None)
    rows = []
    for n in got["head"]:
        b, h = perfs["base"].get(n), perfs["head"][n]
        rows.append((n, b, h, perf_flags(b, h), "measured twice" if n in flagged else ""))
    table = perf_table(rows)
    with open(os.path.join(a.out, "timings.md"), "w", encoding="utf-8") as f:
        f.write("### Time and memory, base / head (same runner)\n\n" + table)
    print("\n" + table, flush=True)
    for n, _, _, flags, _ in rows:
        if flags and os.environ.get("GITHUB_ACTIONS"):
            print(f"::warning::{n}: {', '.join(flags)} (see the time table of the same-mesh job)")
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("base")
    ap.add_argument("head")
    ap.add_argument("--out", default="same_mesh_out")
    ap.add_argument("--only", action="append", help="case names (tank, tank_ami, pipe_elbow, ...)")
    a = ap.parse_args(argv)
    # absolute: the subprocesses run in other directories (the trees, the examples)
    a.base, a.head, a.out = (os.path.abspath(x) for x in (a.base, a.head, a.out))
    os.makedirs(a.out, exist_ok=True)
    tank_names = [m for m in TANK_CASES if not a.only or _tank_name(m) in a.only]
    got = {}
    for label, tree in (("base", a.base), ("head", a.head)):
        print(f"{label}: {tree}", flush=True)
        out = os.path.join(a.out, label)
        shutil.rmtree(out, ignore_errors=True)
        os.makedirs(out)
        got[label] = tank(tree, a.head, out, tank_names)
        got[label].update(showcase(tree, os.path.join(out, "showcase"), a.only))
    perf_report(a, got, tank_names)
    bad = 0
    print(f"\n{'case':28s} result")
    for name in got["head"]:
        b, h = got["base"].get(name), got["head"].get(name)
        try:
            same = b is not None and h is not None and mesh_hash(b)["digest"] == mesh_hash(h)["digest"]
            msg = "same mesh" if same else "MESH DIFFERS"
        except FileNotFoundError:
            same, msg = False, "FAILED (no polyMesh)"
        bad += not same
        print(f"{name:28s} {msg}")
    print(f"\n{len(got['head']) - bad} of {len(got['head'])} meshes the same")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
