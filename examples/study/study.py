"""A small parameter study with cutmesh requests: every combination of the values in study.json.

    python study.py [--out DIR] [study.json]      # DIR (default runs) must be new or empty

The first combination is the parent of the others.  Each run is made with `cutmesh request` and
`cutmesh run`, so DIR/rNNN holds its record and what it changed; DIR/summary.json has one row per
case.  Only the variables of study.json change, within their ranges, and the study stops at its
limits: the number of cases, the time, and the retries of a run (only of an error that says it is
retryable).  A mesh that is not of quality_status "passed" is marked as not usable.  The meshes
are not ranked: that needs a simulation.
"""
import argparse
import itertools
import json
import math
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
CUTMESH = [sys.executable, "-m", "cutmesh"]


def cutmesh(*args, timeout=None):
    """(exit code, the JSON of stdout); (None, None) without an answer to trust: killed at the time
    limit, or an exit code that is not that of the report"""
    try:
        p = subprocess.run(CUTMESH + list(args) + ["--json"], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                           timeout=timeout)
        doc = json.loads(p.stdout)
    except (subprocess.TimeoutExpired, ValueError):
        return None, None
    return (p.returncode, doc) if doc.get("exit_code", p.returncode) == p.returncode else (None, None)


def combinations(variables):
    """(their number, {key: value} one by one), checked against the ranges before anything is run"""
    for key, v in variables.items():
        bad = [x for x in v["values"] if not v["min"] <= x <= v["max"]]
        if bad:
            sys.exit(f"{key}: {bad} outside {v['min']} to {v['max']} {v['unit']}")
    values = [v["values"] for v in variables.values()]
    return math.prod(len(v) for v in values), (dict(zip(variables, c)) for c in itertools.product(*values))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("study", nargs="?", default=os.path.join(HERE, "study.json"))
    ap.add_argument("--out", default="runs")
    a = ap.parse_args()
    with open(a.study, encoding="utf-8") as f:
        study = json.load(f)
    limits = study["limits"]
    planned, cases = combinations(study["variables"])
    out = os.path.abspath(a.out)
    if os.path.isdir(out) and os.listdir(out):
        sys.exit(f"{out} is not empty")
    os.makedirs(out, exist_ok=True)
    source = os.path.join(os.path.dirname(os.path.abspath(a.study)), study["meshDict"])
    end = time.time() + limits["max_seconds"]
    rows, stopped, n, parent = [], None, 0, None
    for i, values in enumerate(cases):
        if i >= limits["max_cases"]:
            stopped = f"max_cases {limits['max_cases']}"
            break
        code, doc, started = None, None, False
        for attempt in range(1 + limits["max_retries"]):
            left = end - time.time()
            if left <= 0:
                stopped = f"max_seconds {limits['max_seconds']}"
                break
            n, started = n + 1, True
            run, request = f"r{n:03d}", os.path.join(out, f"r{n:03d}.json")
            code, doc = cutmesh("request", source, "--case-id", f"case{i + 1:02d}", "--run-id", run, "--output-dir", run,
                                "-o", request, *(x for k, v in values.items() for x in ("--set", f"{k}={json.dumps(v)}")),
                                timeout=left)
            left = end - time.time()
            if left <= 0:
                code, doc = None, None                   # (no time to run it)
            elif code == 0:
                more = [] if parent is None else ["--parent", parent, "--reason",
                                                  "study: " + ", ".join(f"{k} {v}" for k, v in values.items())]
                code, doc = cutmesh("run", request, *more, timeout=left)
            if code is None and time.time() >= end:      # killed at the time limit
                stopped = f"max_seconds {limits['max_seconds']}"
                break
            if not (code and any(e["retryable"] for e in doc.get("errors", ()))):
                break
        if not started:
            break
        metrics = (doc or {}).get("metrics", {})
        rows.append({"case_id": f"case{i + 1:02d}", "run_id": run, "values": values, "exit_code": code,
                     "quality_status": (doc or {}).get("quality_status", "not_evaluated"),
                     "usable": code == 0 and doc["quality_status"] == "passed",
                     **{k: metrics.get(k, {}).get("value") for k in ("cells", "max_non_orthogonality", "max_skewness")}})
        r = rows[-1]
        print(f"{r['case_id']} {run} {values}: exit {code}, quality {r['quality_status']}, {r['cells']} cells", flush=True)
        if stopped:
            break
        if parent is None:
            if code not in (0, 2):
                stopped = "the first case failed: there is nothing to compare with"
                break
            parent = os.path.join(out, run)
    summary = {"study": study, "cases_planned": planned, "stopped": stopped, "cases": rows}
    with open(os.path.join(out, "summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=1)
    print(f"{sum(r['usable'] for r in rows)} of {planned} cases usable" + (f"; stopped: {stopped}" if stopped else "")
          + f"; {os.path.join(out, 'summary.json')}")
    return 0 if rows and not stopped else 1


if __name__ == "__main__":
    sys.exit(main())
