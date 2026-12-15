"""Do snappyHexMesh cases of the OpenFOAM tutorials mesh with `cutmesh mesh -case DIR --snappy`?
The cases are copied out of the OpenFOAM image when this runs (they are not in this repository),
with the surfaces their Allrun takes from resources/geometry.  For each case:

- `cutmesh mesh -case DIR --snappy --json` converts and meshes it (exit code 0);
- checkMesh of OpenFOAM reads the mesh and ends with "Mesh OK." (benchmark/check_openfoam.py);
- every patch of the mesh is named in the boundaryField of 0.orig/U (or 0/U): by its name, a
  regular expression, one of its groups (inGroups), or, for a constraint type (symmetryPlane,
  empty, ...), by the file's #includeEtc "caseDicts/setConstraintTypes".

A case can instead expect a warning code: then the report must have it, and checkMesh is not
required to pass (DTCHull: its hull is thinner than the base cells where it meets the symmetry
plane, so the plane bends there, which cutmesh reports as boundary.symmetryPlaneNotPlanar and
checkMesh rejects; motorBike: its surfaces are not closed, and plates of the bike thinner than
its cells give leak.throughWall).  Any other outcome fails: exit code 1.

    python benchmark/check_snappy.py [--out DIR] [--docker IMAGE] [--only NAME ...]

Written: DIR/summary.md, and per case DIR/<name>/ (the case, cutmesh_report.json, mesh.log,
checkMesh.log).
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
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, ROOT)
from check_openfoam import DEFAULT_IMAGE, check_mesh  # noqa: E402
from cutmesh import foamdict  # noqa: E402
from cutmesh.readfoam import read_boundary  # noqa: E402

# (name, tutorial folder, what is expected: "ok" or a warning code)
CASES = [
    ("flange", "mesh/snappyHexMesh/flange", "ok"),
    ("simpleCarSolarPanel", "heatTransfer/buoyantSimpleFoam/simpleCarSolarPanel", "ok"),
    ("sloshingCylinder", "multiphase/interFoam/laminar/sloshingCylinder", "ok"),
    ("DTCHull", "multiphase/interFoam/RAS/DTCHull", "boundary.symmetryPlaneNotPlanar"),
    # surfaces not closed (externalFlow with method fill, from locationInMesh); thin plates of
    # the bike are thinner than its cells (level 5-6), so fluid leaks across them
    ("motorBike", "incompressible/simpleFoam/motorBike", "leak.throughWall"),
]
CONSTRAINT = {"symmetryPlane", "symmetry", "empty", "wedge", "cyclic", "cyclicAMI", "cyclicACMI", "processor"}


def fetch(tutorial, dst, image):
    """copy the tutorial out of the image into dst, with the surfaces its Allrun copies from
    resources/geometry into constant/triSurface"""
    if os.path.exists(dst):
        shutil.rmtree(dst)
    out = os.path.dirname(os.path.abspath(dst))
    os.makedirs(out, exist_ok=True)
    name = os.path.basename(dst)
    # (set -e only after the OpenFOAM environment: its bashrc trips it)
    script = ('for f in /usr/lib/openfoam/openfoam*/etc/bashrc; do . "$f"; done; set -e; T="$FOAM_TUTORIALS"; '
              'cp -r "$T/$1" "/out/$2"; mkdir -p "/out/$2/constant/triSurface"; '
              'for g in $(cat "$T/$1"/Allrun* | grep -o "resources/geometry/[A-Za-z0-9._-]*" | sort -u); do '
              'cp "$T/$g" "/out/$2/constant/triSurface/"; done')
    cmd = ["docker", "run", "--rm", "-v", f"{out}:/out", "--entrypoint", "bash"]
    if hasattr(os, "getuid"):
        cmd += ["-u", f"{os.getuid()}:{os.getgid()}", "-e", "HOME=/tmp"]
    p = subprocess.run(cmd + [image, "-c", script, "bash", tutorial, name], capture_output=True, text=True)
    if p.returncode:
        raise RuntimeError(f"could not copy {tutorial} out of {image}: {p.stderr.strip()[-500:]}")


def unnamed_patches(case):
    """the patches of the mesh that the boundaryField of 0.orig/U (or 0/U) does not name"""
    u = next((os.path.join(case, z, "U") for z in ("0.orig", "0") if os.path.isfile(os.path.join(case, z, "U"))),
             None)
    if u is None:
        return None
    U = foamdict.read(u)
    bf = U.get("boundaryField")
    constraints = any("setConstraintTypes" in e for e in U.etc)
    miss = []
    for p in read_boundary(case):
        names = [p["name"]] + p.get("groups", []) + ([p["type"]] if p["type"] in ("wall",) else [])
        if any(bf.lookup(n) is not None for n in names):
            continue
        if p["type"] in CONSTRAINT and constraints:
            continue
        miss.append(p["name"])
    return miss


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", default="snappy_out")
    ap.add_argument("--docker", default=DEFAULT_IMAGE, metavar="IMAGE")
    ap.add_argument("--only", nargs="*")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    rows, failed = [], []
    for name, tut, expect in CASES:
        if args.only and name not in args.only:
            continue
        case = os.path.abspath(os.path.join(args.out, name))
        t0 = time.time()
        fetch(tut, case, args.docker)
        p = subprocess.run([sys.executable, "-m", "cutmesh", "mesh", "-case", case, "--snappy", "--json"],
                           cwd=ROOT, capture_output=True, text=True)
        with open(os.path.join(case, "mesh.log"), "w") as f:
            f.write(p.stderr)
        try:
            rep = json.loads(p.stdout)
        except ValueError:
            rep = {}
        codes = sorted({w["code"] for w in rep.get("warnings", [])})
        problems = []
        if p.returncode or rep.get("status") == "error":
            problems.append(f"cutmesh exit code {p.returncode}")
        mesh_ok = None
        if not problems:
            text, rc = check_mesh(case, True, args.docker)
            with open(os.path.join(case, "checkMesh.log"), "w") as f:
                f.write(text)
            mesh_ok = rc == 0 and "Mesh OK." in text
            if expect == "ok" and not mesh_ok:
                problems.append("checkMesh does not pass")
            if expect != "ok" and expect not in codes:
                problems.append(f"no warning {expect}")
            miss = unnamed_patches(case)
            if miss:
                problems.append("patches not in 0/U: " + ", ".join(miss[:5]))
        q = rep.get("quality", {})
        rows.append((name, rep.get("mesh", {}).get("cells", "-"), q.get("maxNonOrth"), q.get("maxSkewness"),
                     {True: "OK", False: "fails", None: "-"}[mesh_ok], ", ".join(codes) or "-",
                     "; ".join(problems) or "passes", time.time() - t0))
        print(f"{name}: {rows[-1][-2]} ({rows[-1][1]} cells, checkMesh {rows[-1][4]}, warnings {rows[-1][5]})",
              flush=True)
        if problems:
            failed.append(name)
    fmt = (lambda v: f"{v:.3g}" if isinstance(v, float) else str(v))
    lines = ["## snappyHexMesh tutorials (cutmesh mesh --snappy)", "", f"OpenFOAM: {args.docker}", "",
             "| case | cells | max non-orth | max skewness | checkMesh | warnings | result | s |",
             "|---|---|---|---|---|---|---|---|"]
    lines += ["| " + " | ".join(fmt(x) for x in r[:-1]) + f" | {r[-1]:.0f} |" for r in rows]
    with open(os.path.join(args.out, "summary.md"), "w") as f:
        f.write("\n".join(lines) + "\n")
    if failed:
        print("failed: " + ", ".join(failed))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
