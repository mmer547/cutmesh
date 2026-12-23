"""Does the mesh stay good at other resolutions?  Runs a suite (default: the synthetic shapes)
at several cellsAcross values with run_bench.py and fails on any finding that is not allowed.

    python benchmark/resolutions.py [SUITE] [--cells-across 12 17 24 ...] [-j N]
                                    [--known FILE] [--out DIR]

A finding of a case at one resolution is a warning code of the log (cutmesh.report), a quality
flag (faces with non-orthogonality over 70 or skewness over 4: OpenFOAM's checkMesh limits), a
broken mesh (non-positive volumes, bad pyramids, open cell edges, not upper-triangular), a
volume off the STL's (run_bench --vol-tol) or a failed run (ERROR, CRASH, TIMEOUT).  Allowed:
- the case's "allow" list in the suite (what the shape is made to give at every resolution,
  e.g. fluid.separateRegions for two disjoint spheres);
- the entries of --known (default benchmark/resolutions_known.json), {"CASE@N": {"findings":
  [...], "reason": ...}}: problems known at that resolution, with the issue that fixes them.
The suite's cases are findings themselves (#148): each must have one result at each
resolution, not skipped; a case's "statuses" lists the statuses it may end with (a strict
input that must stop: ERROR); a case to reject (expect "reject") must not pass.
Any other finding is a regression: exit code 1.  A known finding that no longer shows is
listed as fixed (remove it from the known list); it does not fail the run, since a finding at
one resolution can come and go with the machine's rounding.

The default resolutions bracket the suites' 24 cells across: the problems of #144 were found
by sweeping it.  The CI (.github/workflows/resolutions.yml) runs them in groups.
"""
import argparse
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)

DEFAULT_RESOLUTIONS = [12, 15, 17, 20, 24, 27, 30, 33, 36, 39, 42, 48]
FAILED = ("ERROR", "CRASH", "TIMEOUT")


def findings(r, vol_tol=0.01):
    """the sorted findings of one run_bench result"""
    from cutmesh.report import classify
    out = set()
    if r.get("status") in FAILED:
        out.add(r["status"])
    for w in r.get("warnings", []):
        code, _ = classify(w)
        if code == "quality.checkMeshLimits":      # the same faces as nonOrth70 / skewness4 below
            continue
        out.add(code if code != "other" else "other: " + w.replace("WARNING: ", "")[:60])
    q = r.get("quality") or {}
    for key, name in (("nNonOrth70", "nonOrth70"), ("nSkew4", "skewness4"), ("nNegVol", "negVol"),
                      ("nBadPyramids", "badPyramids"), ("openCellEdges", "openCellEdges")):
        if q.get(key, 0):
            out.add(name)
    if q and not q.get("upperTriangular", True):
        out.add("notUpperTriangular")
    ve = r.get("volErr")
    if ve is not None and abs(ve) > vol_tol:
        out.add("volume")
    return sorted(out)


def load_known(path):
    if not path or not os.path.exists(path):
        return {}
    with open(path, encoding="utf-8") as f:
        return {k: v for k, v in json.load(f).items() if not k.startswith("_")}


def case_findings(case, r):
    """what the suite asks of the case and its result does not give (#148): the run is missing
    or skipped, its status is not one of the case's "statuses", or a case to reject (expect
    "reject") passed"""
    if r is None:
        return ["missing"]
    st = r.get("status")
    if st == "SKIP":
        return ["SKIP"]
    out = []
    if case.get("statuses") and st not in case["statuses"]:
        out.append(f"status {st}")
    if case.get("expect") == "reject" and st == "PASS":
        out.append("PASS of a case to reject")
    return out


def judge(cases, results, known):
    """rows (case, n, findings, unexpected, fixed, reason) of one sweep.
    cases: {name: suite case}; results: {n: [run_bench result]}.  Every case of the suite
    has one result at each resolution (a missing, duplicated or skipped one is a finding)."""
    rows = []
    for n, rs in sorted(results.items()):
        by = {}
        for r in rs:
            by.setdefault(r["name"], []).append(r)
        for name in list(cases) + sorted(set(by) - set(cases)):
            got_r = by.get(name, [])
            r = got_r[0] if got_r else None
            got = case_findings(cases.get(name, {}), r)
            if len(got_r) > 1:
                got.append("duplicated")
            if r is not None and r.get("status") != "SKIP":
                got = sorted(set(got) | set(findings(r)))
            k = known.get(f"{name}@{n}", {})
            allowed = set(cases.get(name, {}).get("allow", [])) | set(k.get("findings", []))
            unexpected = [x for x in got if x not in allowed]
            fixed = [x for x in k.get("findings", []) if x not in got]
            rows.append((name, n, got, unexpected, fixed, k.get("reason", "")))
    return rows


def stale_known(known, results):
    """known entries for a case or resolution this sweep ran, that matched no result"""
    seen = {f"{r['name']}@{n}" for n, rs in results.items() for r in rs}
    ran = set(results)
    out = []
    for key in known:
        name, _, n = key.rpartition("@")
        if n.isdigit() and int(n) in ran and key not in seen:
            out.append(key)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("suite", nargs="?", default=os.path.join(HERE, "suites", "synthetic.json"))
    ap.add_argument("--cells-across", type=int, nargs="+", default=DEFAULT_RESOLUTIONS)
    ap.add_argument("-j", "--jobs", type=int, default=2)
    ap.add_argument("--known", default=os.path.join(HERE, "resolutions_known.json"))
    ap.add_argument("--out", default=os.path.join(HERE, "results", "resolutions-" + time.strftime("%Y%m%d-%H%M%S")))
    ap.add_argument("--timeout", type=float, default=900)
    a = ap.parse_args(argv)
    sys.path.insert(0, HERE)
    from run_bench import load_suite
    _, cases = load_suite(a.suite)
    cases = {c["name"]: c for c in cases}
    known = load_known(a.known)
    os.makedirs(a.out, exist_ok=True)
    results = {}
    for n in a.cells_across:
        out = os.path.join(a.out, f"n{n}")
        t0 = time.time()
        p = subprocess.run([sys.executable, os.path.join(HERE, "run_bench.py"), a.suite, "-j", str(a.jobs),
                            "--no-images", "--no-metrics", "--cells-across", str(n), "--timeout", str(a.timeout),
                            "--out", out], capture_output=True, text=True)
        try:
            with open(os.path.join(out, "results.json"), encoding="utf-8") as f:
                results[n] = json.load(f)["results"]
        except (OSError, ValueError, KeyError):
            print((p.stdout + p.stderr)[-2000:])
            sys.exit(f"run_bench.py gave no results for {n} cells across (exit {p.returncode})")
        print(f"{n:3d} cells across: {len(results[n])} cases, {time.time() - t0:5.0f} s", flush=True)
    rows = judge(cases, results, known)
    bad = [r for r in rows if r[3]]
    fixed = [r for r in rows if r[4]]
    stale = stale_known(known, results)
    md = ["# Meshes at other resolutions", "",
          f"suite `{os.path.basename(a.suite)}`, cells across {' '.join(map(str, a.cells_across))}", "",
          "| case | cells across | findings | note |", "|---|---:|---|---|"]
    for name, n, got, unexpected, fx, reason in rows:
        if not unexpected and not reason and not fx:   # nothing, or only the suite's "allow"
            continue
        note = ("REGRESSION: " + ", ".join(unexpected)) if unexpected else f"known: {reason}"
        if fx:
            note += "; fixed: " + ", ".join(fx) + " (remove from the known list)"
        md.append(f"| {name} | {n} | {', '.join(got) or '-'} | {note.replace('|', '/')} |")
    for key in stale:
        md.append(f"| {key} | | | known entry of a case this sweep did not run (remove it?) |")
    md += ["", f"{len(rows)} runs, {len(bad)} with unexpected findings, {len(fixed)} known findings gone"]
    with open(os.path.join(a.out, "summary.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(md) + "\n")
    print("\n".join(md[4:]))
    print(f"summary: {os.path.join(a.out, 'summary.md')}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
