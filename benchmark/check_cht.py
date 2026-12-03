"""Does the heat balance of a conjugate heat transfer run on a cutmesh multi-region mesh close?
Meshes the multi-region example (examples/heated_duct: a duct with a heated block and a heated
rod) with this checkout, runs chtMultiRegionSimpleFoam of OpenFOAM on it with the case files of
examples/heated_duct/cht, and checks the heat flows at the end of the run.

    python benchmark/check_cht.py [--out DIR] [--docker IMAGE | --native | --wsl DISTRO]
                                  [--tol FRACTION] [--parallel N] [--rotor]

--docker IMAGE (default opencfd/openfoam-default:2512): OpenFOAM in that image (docker run, the
case folder mounted); --native: the OpenFOAM on PATH (its environment sourced); --wsl DISTRO:
the OpenFOAM of that WSL distribution (its /usr/lib/openfoam/openfoam*/etc/bashrc).

Steps: cutmesh writes case/constant/polyMesh and case/constant/regionProperties; the files of
examples/heated_duct/cht are copied into the case (they hold no regionProperties, so cutmesh's
is kept); the case's Allrun splits the mesh into its regions (splitMeshRegions -cellZonesOnly
-overwrite) and runs chtMultiRegionSimpleFoam, whose function objects write the wall heat
flows of every region (wallHeatFlux) and the mass and enthalpy flows of the inlet and the outlet
(surfaceFieldValue) to postProcessing/.

--parallel N (v1.5.0): cutmesh writes the case decomposed into N parts ("decompose": {"n": N}
added to the example's meshDict), and Allrun.parallel splits the regions in parallel
(splitMeshRegions -cellZonesOnly -overwrite -parallel) and runs chtMultiRegionSimpleFoam
-parallel on it: the same checks.

--rotor (#81): an MRF rotating zone in the fluid (a cylinder between the block and the rod,
turning about its axis) is added to the example's meshDict: cutmesh writes the regions to
constant/polyMesh/regionZones, Allrun splits by them (splitMeshRegions -cellZonesFileOnly
regionZones), the rotor stays a cell zone of the fluid and constant/fluid/MRFProperties turns
it.  Also checked: the rotor's cells in the split fluid mesh are the cells cutmesh wrote, and
the solver created the MRF zone.

Checks (relative to the heat generated, --tol, default 0.02):
  - each interface: the heat flow on the fluid side and on the solid side are equal and opposite
  - each solid: the heat leaving it through its interface is the heat it generates (the h
    source of system/<solid>/fvOptions)
  - the enthalpy flow out of the duct, cp (sum(phi T) at the outlet + at the inlet), is the
    heat generated in all the solids (the duct walls are adiabatic)
  - the mass flow out is the mass flow in
  - steady: over the last tenth of the iterations the fluid-side heat flows and the enthalpy
    flow vary (max - min) by less than a tenth of the tolerance (at least 10 samples there)
Exit code 1 when a check fails or a step does not run.  Written: DIR/summary.md, DIR/case (the
case with its logs).  --out DIR must be new or empty (nothing is deleted); without it each run
writes to a new folder benchmark/results/cht/<date-time>.  Exit code 2 for an --out in use.
"""
import argparse
import glob
import json
import os
import re
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
EXAMPLE = os.path.join(ROOT, "examples", "heated_duct")
DEFAULT_IMAGE = "opencfd/openfoam-default:2512"
BASHRC = 'for f in /usr/lib/openfoam/openfoam*/etc/bashrc; do . "$f"; done; '


# --rotor: an MRF zone in the fluid, between the heated block and the rod
ROTOR = {"name": "rotor", "cylinder": {"point1": [0.78, 0.2, 0.1], "point2": [0.78, 0.2, 0.3], "radius": 0.1},
         "surfaceLevel": 2, "omega": 10}


def mesh(case, parallel=0, rotor=False):
    """mesh examples/heated_duct into case with this checkout (decomposed into `parallel`
    parts if > 0, with an MRF rotor in the fluid if rotor) -> (ok, output)"""
    env = dict(os.environ, PYTHONPATH=ROOT)
    md = "meshDict.json"
    if parallel or rotor:
        # the example's meshDict with decompose / the rotor, beside the case (paths made absolute)
        with open(os.path.join(EXAMPLE, md), encoding="utf-8") as f:
            d = json.load(f)
        d["domain"] = os.path.join(EXAMPLE, d["domain"])
        if parallel:
            d["decompose"] = {"n": parallel}
        if rotor:
            d["rotatingZones"] = [ROTOR]
        md = os.path.join(os.path.dirname(os.path.abspath(case)), "meshDict.variant.json")
        with open(md, "w", encoding="utf-8") as f:
            json.dump(d, f, indent=2)
    p = subprocess.run([sys.executable, "-m", "cutmesh", md, "-case", case], cwd=EXAMPLE, env=env,
                       capture_output=True, text=True)
    return p.returncode == 0, p.stdout + p.stderr


def wsl_path(path):
    """C:\\a\\b -> /mnt/c/a/b"""
    path = os.path.abspath(path)
    drive, rest = os.path.splitdrive(path)
    return "/mnt/" + drive.rstrip(":").lower() + rest.replace("\\", "/")


def run_openfoam(case, runner, image, script="Allrun"):
    """run the case's Allrun (or Allrun.parallel) -> (return code, output)"""
    case = os.path.abspath(case)
    if runner == "docker":
        # more processes than cores on a small runner; mpirun as root where the uid is 0
        cmd = ["docker", "run", "--rm", "-v", f"{case}:/case", "-w", "/case", "--entrypoint", "bash",
               "-e", "OMPI_MCA_rmaps_base_oversubscribe=1",
               "-e", "OMPI_ALLOW_RUN_AS_ROOT=1", "-e", "OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1"]
        if hasattr(os, "getuid"):
            cmd += ["-u", f"{os.getuid()}:{os.getgid()}", "-e", "HOME=/tmp"]
        cmd += [image, "-c", BASHRC + f"sh ./{script}"]
    elif runner == "native":
        cmd = ["bash", "-c", f"sh ./{script}"]
    else:  # wsl: --exec, so that no shell of WSL expands the command line before bash -c
        cmd = ["wsl", "-d", image, "--exec", "bash", "-c", BASHRC + f'cd "$1" && sh ./{script}', "bash",
               wsl_path(case)]
    p = subprocess.run(cmd, cwd=case, capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def read(path):
    with open(path, encoding="utf-8") as f:
        return f.read()


def regions(case):
    """{"fluid": [...], "solid": [...]} from constant/regionProperties"""
    txt = read(os.path.join(case, "constant", "regionProperties"))
    return {k: v.split() for k, v in re.findall(r"\b(fluid|solid)\s*\(([^)]*)\)", txt)}


def heat_source(case, solid):
    """the heat generated in a solid, W: the explicit h source of system/<solid>/fvOptions"""
    p = os.path.join(case, "system", solid, "fvOptions")
    if not os.path.exists(p):
        return 0.0
    m = re.search(r"\bh\s*\{[^}]*\bexplicit\s+([-+0-9.eE]+)\s*;", re.sub(r"//[^\n]*", "", read(p)))
    return float(m.group(1)) if m else 0.0


def fluid_cp(case, fluid):
    m = re.search(r"\bCp\s+([-+0-9.eE]+)\s*;", read(os.path.join(case, "constant", fluid, "thermophysicalProperties")))
    return float(m.group(1))


def dat(case, region, name, fname):
    """the rows of postProcessing/<region>/<name>/<time>/<fname> (all start times, in order) as
    lists of strings, comments dropped"""
    files = sorted(glob.glob(os.path.join(case, "postProcessing", region, name, "*", fname)),
                   key=lambda p: float(os.path.basename(os.path.dirname(p))))
    rows = []
    for p in files:
        rows += [s.split() for s in read(p).splitlines() if s.strip() and not s.startswith("#")]
    return rows


def wall_heat(case, region):
    """{patch: [(iteration, heat flow W)]} from the wallHeatFlux file of a region (the
    "integral" column: positive into the region's domain is OpenFOAM's sign, see below)"""
    out = {}
    for r in dat(case, region, f"wallHeatFlux_{region}", "wallHeatFlux.dat"):
        out.setdefault(r[1], []).append((float(r[0]), float(r[-1])))
    return out


def series(case, region, name):
    """[(iteration, value)] of a surfaceFieldValue file with one field"""
    return [(float(r[0]), float(r[1])) for r in dat(case, region, name, "surfaceFieldValue.dat")]


MIN_SAMPLES = 10   # samples over the last tenth of the run that the steadiness check needs


def spread(seq, frac=0.9):
    """max - min of [(iteration, value)] over the iterations from frac of the last one on.  The
    run's function objects write a sample every iteration (wallHeatFlux) or every 10
    (surfaceFieldValue); with fewer than MIN_SAMPLES in the window, or none before the last
    iteration, steadiness cannot be judged: ValueError"""
    last = seq[-1][0]
    win = [v for i, v in seq if i >= frac * last]
    if len(win) < MIN_SAMPLES or min(i for i, _ in seq if i >= frac * last) >= last:
        raise ValueError(f"{len(win)} sample(s) over the last tenth of the run (iterations "
                         f"{frac * last:g} to {last:g}): {MIN_SAMPLES} needed to judge steadiness")
    return max(win) - min(win)


def checks(case, tol):
    """-> (rows [(check, value, reference, relative error, ok)], notes)"""
    reg = regions(case)
    fluids, solids = reg.get("fluid", []), reg.get("solid", [])
    if len(fluids) != 1:
        raise ValueError(f"one fluid region expected, regionProperties has {fluids}")
    fluid = fluids[0]
    q = {s: heat_source(case, s) for s in solids}
    qtot = sum(q.values())
    scale = max(abs(qtot), 1e-30)
    cp = fluid_cp(case, fluid)
    fw = wall_heat(case, fluid)
    rows, notes = [], []

    def row(name, value, ref, unit="W", base=scale, steady=None):
        err = abs(value - ref) / base
        ok = err <= tol
        if steady is not None:
            ok = ok and steady <= tol / 10
        rows.append((name, f"{value:.6g} {unit}", f"{ref:.6g} {unit}", err, steady, ok))

    # wallHeatFlux: q = (heat flux into the wall from the region): positive on the fluid side
    # where the fluid is heated, negative on the side of the solid that loses its heat
    for s in solids:
        fpatch, spatch = f"{fluid}_to_{s}", f"{s}_to_{fluid}"
        fs = fw.get(fpatch)
        ss = wall_heat(case, s).get(spatch)
        if not fs or not ss:
            raise ValueError(f"no wallHeatFlux values for {fpatch} / {spatch}")
        drift = spread(fs) / scale
        row(f"interface {s}: fluid side = -(solid side)", fs[-1][1], -ss[-1][1], steady=drift)
        row(f"interface {s}: heat leaving the solid = its source", -ss[-1][1], q[s])
    others = [p for p in fw if not p.startswith(f"{fluid}_to_")]
    for p in others:
        row(f"wall {p}: adiabatic", fw[p][-1][1], 0.0)
    mi, mo = series(case, fluid, "massFlow_inlet"), series(case, fluid, "massFlow_outlet")
    row("mass flow out = in", mo[-1][1], -mi[-1][1], unit="kg/s", base=abs(mi[-1][1]))
    ti, to = series(case, fluid, "phiT_inlet"), series(case, fluid, "phiT_outlet")
    n = min(len(ti), len(to))
    h = [(ti[k][0], cp * (to[k][1] + ti[k][1])) for k in range(n)]
    row("enthalpy flow cp (sum(phi T)_out + sum(phi T)_in) = total source", h[-1][1], qtot,
        steady=spread(h) / scale)
    dT = (to[-1][1] / mo[-1][1]) - (ti[-1][1] / mi[-1][1])
    notes.append(f"mass flow {mo[-1][1]:.6g} kg/s, cp {cp:g} J/(kg K), bulk temperature rise "
                 f"{dT:.4g} K, sources {', '.join(f'{s} {v:g} W' for s, v in q.items())}")
    return rows, notes


def rotor_checks(case, slog):
    """--rotor: the rotor's cells in the split fluid mesh (all parts) are the cells cutmesh
    wrote, and the solver made the MRF zone of them"""
    sys.path.insert(0, ROOT)
    from cutmesh.readfoam import read_cell_zone_file
    parts = sorted(glob.glob(os.path.join(case, "processor[0-9]*"))) or [case]
    fluid = regions(case)["fluid"][0]

    def cells(sub):
        return sum(len(read_cell_zone_file(os.path.join(p, "constant", *sub, "cellZones")).get(ROTOR["name"], []))
                   for p in parts)
    want, got = cells(["polyMesh"]), cells([fluid, "polyMesh"])
    rows = [(f"rotor cells in the {fluid} region = cells cutmesh wrote", f"{got}", f"{want}",
             0.0 if got == want and want > 0 else 1.0, None, got == want and want > 0)]
    mrf = bool(re.search(r"creating MRF zone: MRF_" + ROTOR["name"] + r"\b", slog))
    rows.append(("MRF zone created by the solver (creating MRF zone: MRF_rotor)", "yes" if mrf else "no", "yes",
                 0.0 if mrf else 1.0, None, mrf))
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", help="output folder: new or empty (default: a new folder "
                    "benchmark/results/cht/<date-time>)")
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--docker", default=DEFAULT_IMAGE, metavar="IMAGE", help=f"OpenFOAM image (default {DEFAULT_IMAGE})")
    g.add_argument("--native", action="store_true", help="the OpenFOAM on PATH")
    g.add_argument("--wsl", metavar="DISTRO", help="the OpenFOAM of a WSL distribution")
    ap.add_argument("--tol", type=float, default=0.02, help="relative tolerance (default 0.02)")
    ap.add_argument("--parallel", type=int, default=0, metavar="N",
                    help="mesh decomposed into N parts (cutmesh) and run in parallel")
    ap.add_argument("--rotor", action="store_true",
                    help="an MRF rotating zone in the fluid (regions with rotatingZones, #81)")
    args = ap.parse_args(argv)
    runner, image = ("native", None) if args.native else ("wsl", args.wsl) if args.wsl else ("docker", args.docker)
    if args.out:
        # never delete what is there: the folder must be new or empty
        out = os.path.abspath(args.out)
        if os.path.exists(out) and (not os.path.isdir(out) or os.listdir(out)):
            print(f"--out {out} exists and is not an empty folder: give a new one")
            return 2
    else:
        stamp = time.strftime("%Y%m%d-%H%M%S")
        out = base = os.path.join(HERE, "results", "cht", stamp)
        k = 1
        while os.path.exists(out):
            k += 1
            out = f"{base}-{k}"
    os.makedirs(out, exist_ok=True)
    print(f"output: {out}")
    case = os.path.join(out, "case")
    md = ["# Conjugate heat transfer on examples/heated_duct"
          + (f" (decomposed by cutmesh, {args.parallel} processes)" if args.parallel else "")
          + (" with an MRF rotor in the fluid" if args.rotor else ""), "",
          f"OpenFOAM: {runner}{' ' + image if image else ''}", ""]

    def fail(msg, log=""):
        print(msg)
        if log:
            print(log[-3000:])
        md.append(f"**{msg}**")
        with open(os.path.join(out, "summary.md"), "w", encoding="utf-8") as f:
            f.write("\n".join(md) + "\n")
        return 1

    t0 = time.time()
    ok, log = mesh(case, args.parallel, args.rotor)
    with open(os.path.join(out, "cutmesh.log"), "w", encoding="utf-8") as f:
        f.write(log)
    print(f"mesh examples/heated_duct {'ok' if ok else 'FAILED'} {time.time() - t0:.1f} s", flush=True)
    if not ok:
        return fail("meshing failed", log)
    # the case files after the mesh: they hold no regionProperties, cutmesh's stays
    src = os.path.join(EXAMPLE, "cht")
    if os.path.exists(os.path.join(src, "constant", "regionProperties")):
        return fail("examples/heated_duct/cht must not hold constant/regionProperties (cutmesh writes it)")
    shutil.copytree(src, case, dirs_exist_ok=True)
    t0 = time.time()
    rc, log = run_openfoam(case, runner, image, "Allrun.parallel" if args.parallel else "Allrun")
    elapsed = time.time() - t0
    with open(os.path.join(out, "Allrun.log"), "w", encoding="utf-8") as f:
        f.write(log)
    solver_log = os.path.join(case, "log.chtMultiRegionSimpleFoam")
    slog = read(solver_log) if os.path.exists(solver_log) else ""
    iters = re.findall(r"^Time = (\S+)", slog, re.M)
    print(f"Allrun exit {rc}, {len(iters)} iterations, {elapsed:.0f} s", flush=True)
    if rc != 0 or not re.search(r"^End\s*$", slog, re.M):
        return fail(f"the OpenFOAM run failed (exit {rc})", log + slog[-3000:])
    converged = "converged in" in slog or "reached convergence" in slog
    try:
        rows, notes = checks(case, args.tol)
        if args.rotor:
            rows += rotor_checks(case, slog)
    except (OSError, ValueError, IndexError) as e:
        return fail(f"cannot read the results: {e}")
    md += [f"chtMultiRegionSimpleFoam: {len(iters)} iterations"
           f" ({'residual control met' if converged else 'stopped at endTime'}), {elapsed:.0f} s", "",
           f"tolerance: {args.tol:g} of the heat generated (steady: max - min under {args.tol / 10:g} over the last "
           "tenth of the iterations)", "",
           "| check | value | expected | relative error | max - min over the last tenth | ok |",
           "|---|---|---|---|---|---|"]
    for name, v, ref, err, steady, ok in rows:
        md.append(f"| {name} | {v} | {ref} | {err:.2e} | {'' if steady is None else f'{steady:.2e}'} | "
                  f"{'yes' if ok else '**NO**'} |")
    md += [""] + notes
    with open(os.path.join(out, "summary.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(md) + "\n")
    for name, v, ref, err, steady, ok in rows:
        print(f"  {'ok  ' if ok else 'FAIL'} {name}: {v} (expected {ref}, error {err:.2e}"
              f"{'' if steady is None else f', max - min over the last tenth {steady:.2e}'})")
    for n in notes:
        print("  " + n)
    bad = sum(not r[-1] for r in rows)
    print(f"{len(rows) - bad} of {len(rows)} checks pass")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
