"""V&V tests of cutmesh (issue #181): the volume of a sphere and the pressure drop of a pipe, against exact solutions.

    python benchmark/vv/vv.py list [--set full|pr]
    python benchmark/vv/vv.py run --set full --out DIR [--repeat 3] [--only NAME ...] [--native] [--np 4] [--keep]
    python benchmark/vv/vv.py judge DIR                    # the verdict again, from the results in DIR
    python benchmark/vv/vv.py compare OLD NEW [...]        # two or more results.json (or their folders)
    python benchmark/vv/vv.py review DIR/rep1 DIR/rep2 ... # how far runs of the same version differ

Exit code of run and judge: 0 passed (or, with a part of the cases, every case passed), 1 wrong use, 2 failed.
"""
import argparse
import hashlib
import json
import math
import os
import platform
import shutil
import subprocess
import sys
import time
import traceback
import uuid

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
import vv_cases as vc        # noqa: E402
import vv_foam as vf         # noqa: E402
import vv_judge              # noqa: E402
import vv_mesh as vm         # noqa: E402
import vv_report             # noqa: E402


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def digest(v):
    return hashlib.sha256(json.dumps(v, sort_keys=True).encode()).hexdigest()


def git(*a):
    p = subprocess.run(["git", "-C", ROOT, *a], capture_output=True, text=True)
    return p.stdout.strip() if p.returncode == 0 else None


def environment(foam):
    import numpy
    import scipy
    sys.path.insert(0, ROOT)
    import cutmesh
    core = next((os.path.join(ROOT, "cutmesh", f) for f in sorted(os.listdir(os.path.join(ROOT, "cutmesh"))) if f.startswith("_core")), None)
    status = git("status", "--porcelain", "--untracked-files=no")
    return {"cutmesh": cutmesh.__version__, "core_sha256": core and sha256(core), "git_sha": git("rev-parse", "HEAD"),
            "git_dirty": bool(status) if status is not None else None, "python": platform.python_version(),
            "numpy": numpy.__version__, "scipy": scipy.__version__, "platform": platform.platform(), "machine": platform.machine(),
            "cpus": os.cpu_count(), "openfoam": foam.describe()}


def input_of(case, env):
    """what a result of this case depends on, besides the machine"""
    return digest({"case": case, "meshDict": None if case.get("mesher") == "blockMesh" else vc.mesh_dict(case),
                   "criteria": vc.CRITERIA, "code": env["git_sha"], "core": env["core_sha256"]})


def write_json(path, v):
    with open(path + ".part", "w", encoding="utf-8") as f:
        json.dump(v, f, indent=1)
        f.write("\n")
    os.replace(path + ".part", path)


def passed(ok, detail=None):
    return {"status": "passed" if ok else "failed", "detail": detail}


# ------------------------------------------------------------------ cutmesh
def cutmesh(folder, log, *args):
    """a cutmesh command in the folder -> (exit code, stdout as JSON or None)"""
    env = dict(os.environ, PYTHONPATH=ROOT + os.pathsep + os.environ.get("PYTHONPATH", ""))
    p = subprocess.run([sys.executable, "-m", "cutmesh", *args], cwd=folder, env=env, capture_output=True, text=True, encoding="utf-8")
    with open(os.path.join(folder, log), "w", encoding="utf-8") as f:
        f.write(p.stderr)
    try:
        return p.returncode, json.loads(p.stdout)
    except ValueError:
        return p.returncode, None


def check_record(folder, answer, code, case_id, run_id):
    """the record of a run against itself: what is wrong with it (nothing: []).  answer: what the command printed"""
    bad, docs = [], {}
    for n in ("report.json", "evidence.json", "resolved_input.json"):
        try:
            with open(os.path.join(folder, n), encoding="utf-8") as f:
                docs[n] = json.load(f)
        except (OSError, ValueError) as e:
            bad.append(f"{n}: {type(e).__name__}")
    if bad:
        return bad
    rep, ev = docs["report.json"], docs["evidence.json"]
    for n, d in (("report.json", rep), ("evidence.json", ev)):
        for k, v in (("case_id", case_id), ("run_id", run_id)):
            if d.get(k) != v:
                bad.append(f"{n}: {k} is {d.get(k)!r}, not {v!r}")
    if answer != rep:
        bad.append("the printed report is not report.json")
    if code != 0 or rep.get("exit_code") != code:
        bad.append(f"exit code {code}, in the report {rep.get('exit_code')}")
    if rep.get("execution_status") != "completed":
        bad.append(f"execution_status {rep.get('execution_status')}")
    if rep.get("quality_status") != "passed":
        bad.append(f"quality_status {rep.get('quality_status')}")
    quality = docs["resolved_input.json"].get("meshQuality") or {}
    if any(quality.get(k) != v for k, v in vc.CRITERIA["mesh"].items()):
        bad.append("meshQuality in effect is not the one of the criteria")
    checks = [c for c in ev.get("checks", []) if c.get("required")]
    bad += [f"check {c['code']}: {c['status']}" for c in checks if c["status"] != "passed"]
    if not checks:
        bad.append("evidence.json has no required check")
    files = {f["path"]: f["sha256"] for f in ev.get("files", [])}
    for n in ("points", "faces", "owner", "neighbour", "boundary"):
        if f"case/constant/polyMesh/{n}" not in files:
            bad.append(f"evidence.json has no checksum of {n}")
    for p, s in files.items():
        q = os.path.join(folder, *p.split("/"))
        if not os.path.isfile(q) or sha256(q) != s:
            bad.append(f"{p}: not the file of the checksum")
    return bad


def make_mesh(case, folder, r, run_id):
    """validate, request and run, in this order -> the case folder of the mesh, None when it cannot be used"""
    gates = r["gates"]
    vc.write_stl(os.path.join(folder, "surface.stl"), vc.surface(case))
    write_json(os.path.join(folder, "meshDict.json"), vc.mesh_dict(case))
    r["files"] = {n: sha256(os.path.join(folder, n)) for n in ("surface.stl", "meshDict.json")}
    rc, v = cutmesh(folder, "log.validate", "validate", "meshDict.json", "--json")
    gates["validate"] = passed(rc == 0 and bool(v) and v.get("status") == "ok", f"exit code {rc}, status {v and v.get('status')}")
    if gates["validate"]["status"] != "passed":
        return None
    rc, _ = cutmesh(folder, "log.request", "request", "meshDict.json", "--case-id", r["name"], "--run-id", run_id, "-o", "request.json")
    gates["request"] = passed(rc == 0, f"exit code {rc}")
    if rc:
        return None
    t = time.time()
    rc, answer = cutmesh(folder, "log.run", "run", "request.json", "--json")
    r["seconds"]["mesh"] = round(time.time() - t, 2)
    gates["run"] = passed(rc == 0, f"exit code {rc}")
    record = os.path.join(folder, "runs", run_id)
    bad = check_record(record, answer, rc, r["name"], run_id)
    gates["record"] = passed(not bad, "; ".join(bad) or None)
    if rc or bad:
        return None
    mesh = os.path.join(record, "case")
    with open(os.path.join(mesh, "cutmesh_report.json"), encoding="utf-8") as f:
        native = json.load(f)
    r["warnings"] = [w["code"] for w in native["warnings"]]
    r["peak_GB"]["mesh"] = (native.get("memory") or {}).get("peakGB")
    for k in ("max_non_orthogonality", "max_skewness"):
        r["values"][k] = answer["metrics"][k]["value"]
    return mesh


# ------------------------------------------------------------------ one case
def measure_sphere(case, folder, r, m, figures):
    h, radius = vc.SPHERE_D / case["n"], vc.SPHERE_D / 2
    centre, limits = vc.sphere_centre(case, h), vc.CRITERIA["sphere"]
    exact = math.pi * vc.SPHERE_D ** 3 / 6
    stl = vc.triangles_volume(vc.read_stl_triangles(os.path.join(folder, "surface.stl")))
    s = vm.sphere_surface(m, "sphere", centre, radius)
    at = vm.lattice(m, centre, radius, h)
    r["values"].update(stl_volume=stl, fluid_volume=figures["volume"], body_volume=vc.BOX ** 3 - figures["volume"], lattice=at,
                       area=s["area"], area_error=s["area"] / (4 * math.pi * radius ** 2) - 1, radius_rms=s["radius_rms"],
                       radius_max=s["radius_max"])
    r["gates"]["stl_volume"] = passed(abs(stl / exact - 1) <= limits["stl_volume_error"], f"{stl / exact - 1:+.3e}")
    # the grid has to stand still: cells of h next to the sphere, planes through the corner of the box, and so the
    # sphere at shift * h in a cell
    tol, wrong = limits["lattice"], []
    off = abs((at["phase"] - case["shift"] + 0.5) % 1 - 0.5)
    for what, v in (("h", abs(at["h"] / h - 1)), ("the origin", max(abs(x) for x in at["origin"]) / h), ("the planes", at["scatter"]),
                    ("the place of the sphere", off)):
        if not v <= tol:
            wrong.append(f"{what} off by {v:.2e}")
    r["gates"]["lattice"] = passed(not wrong, "; ".join(wrong) or None)


def run_pipe(case, folder, r, m, cf, sf, foam, log):
    gates = r["gates"]
    r["values"].update(vf.write_flow(case, folder, m, cf, sf, foam.processes), h=vc.PIPE_D / case["n"],
                       grid_origin=m["points"].min(0).tolist())
    t = time.time()
    conv, text, peak, codes = vf.solve(case, folder, foam, log)
    r["seconds"]["solver"], r["peak_GB"]["solver"] = round(time.time() - t, 2), peak
    gates["solver"] = passed(not any(codes) and len(codes) > 1, f"exit codes {codes}")
    r["values"]["convergence"] = conv
    gates["convergence"] = passed(conv["status"] == "passed", "; ".join(conv["reasons"]) or None)
    if gates["solver"]["status"] != "passed":
        return
    rows = vf.history(folder, text)
    with open(os.path.join(folder, "history.csv"), "w", encoding="utf-8") as f:
        f.write("iteration," + ",".join("residual_" + k for k in vf.RESIDUALS) + ",pressure_drop_Pa,flow_imbalance\n")
        f.writelines(f"{int(x[0])}," + ",".join("%.10g" % y for y in x[1:]) + "\n" for x in rows)
    s = vf.sections(case, folder)
    r["values"].update(sections=s, pressure_drop=s["A"]["pressure"] - s["B"]["pressure"])
    area, tol = math.pi * vc.PIPE_D ** 2 / 4, vc.CRITERIA["pipe"]["section"]
    wrong = [f"{k}: {n} off by {abs(v / ref - 1):.2e}" for k, x in s.items() for n, v, ref in
             (("area", x["area"], area), ("flow", x["flow"], vf.FLOW)) if not abs(v / ref - 1) <= tol]
    gates["sections"] = passed(not wrong, "; ".join(wrong) or None)


def run_case(case, folder, campaign, foam, log=print):
    """the result of a case; whatever goes wrong is in its gates"""
    os.makedirs(folder)
    t0 = time.time()
    r = {"schema": "cutmesh-vv-result-1", "name": case["name"], "campaign": campaign["id"], "inputs": campaign["inputs"][case["name"]],
         "case": case, "started": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "run_id": None, "gates": {}, "values": {},
         "seconds": {}, "peak_GB": {}, "warnings": [], "error": None, "mesh_sha256": None}
    try:
        _run_case(case, folder, campaign, foam, r, log)
    except Exception as e:                      # a broken file or program: the gates not reached stay not evaluated
        r["error"] = f"{type(e).__name__}: {e}"
        with open(os.path.join(folder, "log.error"), "w", encoding="utf-8") as f:
            f.write(traceback.format_exc())
    r["seconds"]["total"] = round(time.time() - t0, 2)
    write_json(os.path.join(folder, "result.json"), r)
    return r


def _run_case(case, folder, campaign, foam, r, log):
    gates = r["gates"]
    if case.get("mesher") == "blockMesh":
        mesh = os.path.join(folder, "case")
        vf.write_system(case, mesh)
        vf.put(mesh, "system/blockMeshDict", vf.block_mesh_dict(case))
        t = time.time()
        if foam.run(mesh, "blockMesh", "log.blockMesh")[0]:
            raise RuntimeError("blockMesh failed")
        r["seconds"]["mesh"] = round(time.time() - t, 2)
    else:
        r["run_id"] = f"{case['name']}-{campaign['id']}"
        mesh = make_mesh(case, folder, r, r["run_id"])
        if mesh is None:
            return
        vf.write_system(case, mesh)
    r["mesh_sha256"] = digest({n: sha256(os.path.join(mesh, "constant", "polyMesh", n))
                               for n in ("points", "faces", "owner", "neighbour")})
    m = vm.read(mesh)
    figures, bad, cf, sf = vm.measure(m)
    want = ({"xmin", "xmax", "ymin", "ymax", "zmin", "zmax", "sphere"} if case["kind"] == "sphere" else {"inlet", "outlet", "wall"})
    if {p[0] for p in m["patches"]} != want:
        bad.append(f"patches {sorted(p[0] for p in m['patches'])}")
    r["values"].update({k: figures[k] for k in ("cells", "faces", "points", "min_cell_volume", "closedness")})
    gates["mesh_checks"] = passed(not bad, "; ".join(bad) or None)
    rc, text, _ = foam.run(mesh, "checkMesh", "log.checkMesh")
    gates["checkmesh"] = passed(vf.checkmesh_verdict(rc, text) == "passed", f"exit code {rc}")
    r["openfoam_version"] = vf.version_of(text)
    if case["kind"] == "sphere":
        measure_sphere(case, folder, r, m, figures)
    elif all(g["status"] == "passed" for g in gates.values()):      # no flow on a mesh that failed a check
        run_pipe(case, mesh, r, m, cf, sf, foam, log)


def tidy(folder):
    """take away the meshes and fields of a case: the logs, tables and records stay"""
    for d, subs, files in os.walk(folder):
        for s in list(subs):
            if s == "polyMesh" or s.startswith("processor") or (s.isdigit() and os.path.basename(d) != "postProcessing"
                                                                and os.path.exists(os.path.join(d, s, "U"))):
                shutil.rmtree(os.path.join(d, s))
                subs.remove(s)
        if "surface.stl" in files:
            os.remove(os.path.join(d, "surface.stl"))


# ------------------------------------------------------------------ a campaign
def found_results(out):
    """every result.json under DIR/cases, whatever case it is of"""
    res = []
    for d, _, files in os.walk(os.path.join(out, "cases")):
        if "result.json" in files:
            try:
                with open(os.path.join(d, "result.json"), encoding="utf-8") as f:
                    v = json.load(f)
            except ValueError:
                v = None
            res.append(v if isinstance(v, dict) else {"name": f"unreadable: {os.path.relpath(d, out)}"})
    return sorted(res, key=lambda r: str(r.get("name")))


def conclude(out, campaign):
    """judge what is in the folder, write the reports -> exit code"""
    cases = [vc.ALL[n] for n in campaign["cases"]]
    results = found_results(out)
    verdict = vv_judge.judge(cases, results, campaign)
    usable = [r for r in results if r.get("name") in vc.ALL and isinstance(r.get("case"), dict)]
    campaign["environment"]["openfoam"]["version"] = next((r["openfoam_version"] for r in usable if r.get("openfoam_version")), None)
    vv_report.write(out, campaign, usable, verdict)
    print(f"verification_status: {verdict['verification_status']} (cases: {verdict['cases_status']}); validation_status: "
          f"{verdict['validation_status']} -> {os.path.join(out, 'summary.md')}")
    for n, v in verdict["cases"].items():
        if v["status"] != "passed":
            print(f"  {n}: {'; '.join(v['reasons'])}")
    for t in verdict["targets"]:
        print(f"  {t['name']}: {t['status']}" + (f" ({t['reason']})" if t["reason"] else ""))
    return vv_judge.exit_code(verdict)


def campaign_run(names, which, out, foam, keep):
    os.makedirs(os.path.join(out, "cases"))
    env = environment(foam)
    campaign = {"id": uuid.uuid4().hex[:12], "set": which, "cases": names, "started": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                "environment": env, "inputs": {n: input_of(vc.ALL[n], env) for n in names}}
    write_json(os.path.join(out, "campaign.json"), campaign)
    for n in names:
        folder = os.path.join(out, "cases", n)
        r = run_case(vc.ALL[n], folder, campaign, foam)
        v = vv_judge.judge_case(vc.ALL[n], [r], campaign)
        print(f"  {n:22s} {v['status']:7s} {r['seconds']['total']:7.1f} s  "
              + (f"error {100 * v['errors']['exact']:+.4f} %" if v["errors"] else "; ".join(v["reasons"])), flush=True)
        if v["status"] == "passed" and not keep:
            tidy(folder)
    return conclude(out, campaign)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="command", required=True)
    for c in ("list", "run"):
        p = sub.add_parser(c)
        p.add_argument("--set", default="full", choices=["full", "pr", "diagnostics"])
    p.add_argument("--only", action="append", metavar="NAME", help="these cases only (any of `list`, also of the diagnostics)")
    p.add_argument("--out", required=True, help="a new folder")
    p.add_argument("--repeat", type=int, default=1, help="run everything this many times (DIR/rep1, DIR/rep2, ...)")
    p.add_argument("--docker", default=vf.IMAGE, metavar="IMAGE", help=f"OpenFOAM image (default {vf.IMAGE})")
    p.add_argument("--native", action="store_true", help="the OpenFOAM on PATH instead of an image")
    p.add_argument("--np", type=int, default=4, help="processes of the solver (default 4)")
    p.add_argument("--keep", action="store_true", help="keep the meshes and fields of the cases that pass")
    sub.add_parser("judge").add_argument("dir")
    for c in ("compare", "review"):
        sub.add_parser(c).add_argument("dirs", nargs="+")
    a = ap.parse_args(argv)
    if a.command in ("list", "run"):
        cases = vc.DIAGNOSTICS if a.set == "diagnostics" else vc.SETS[a.set]
        names = [c["name"] for c in cases]
    if a.command == "list":
        print("\n".join(names))
        return 0
    if a.command == "judge":
        with open(os.path.join(a.dir, "campaign.json"), encoding="utf-8") as f:
            return conclude(a.dir, json.load(f))
    if a.command == "compare":
        print(vv_report.compare([vv_report.load(d) for d in a.dirs], [os.path.basename(os.path.normpath(d)) for d in a.dirs]))
        return 0
    if a.command == "review":
        print(vv_report.repeatability([vv_report.load(d) for d in a.dirs])[1])
        return 0
    which = a.set
    if a.only:
        unknown = [n for n in a.only if n not in vc.ALL]
        if unknown or len(set(a.only)) != len(a.only):
            ap.error("unknown or repeated cases: " + ", ".join(unknown or a.only))
        names, which = a.only, "chosen"
    out = os.path.abspath(a.out)
    if os.path.isdir(out) and os.listdir(out):
        ap.error(f"{out} is not empty: results of another run could mix in")
    foam = vf.OpenFOAM(a.docker, a.native, a.np)
    codes = []
    for k in range(a.repeat):
        d = os.path.join(out, f"rep{k + 1}") if a.repeat > 1 else out
        print(f"{which}: {len(names)} cases -> {d}", flush=True)
        codes.append(campaign_run(names, which, d, foam, a.keep))
    if a.repeat > 1:
        rows, md = vv_report.repeatability([vv_report.load(os.path.join(out, f"rep{k + 1}")) for k in range(a.repeat)])
        write_json(os.path.join(out, "repeatability.json"), rows)
        with open(os.path.join(out, "repeatability.md"), "w", encoding="utf-8") as f:
            f.write("# Repeated runs\n\n" + md)
        print(md)
    return max(codes)


if __name__ == "__main__":
    sys.exit(main())
