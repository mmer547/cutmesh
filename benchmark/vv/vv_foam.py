"""The OpenFOAM side of the V&V tests: checkMesh, and the laminar flow through the pipe with simpleFoam.

The solver goes on until every one of the last 100 iterations keeps the limits of criteria.json: first to the residuals
(residualControl), then in further steps without that control, up to the largest number of iterations.  A figure of one
iteration alone never decides.
"""
import glob
import math
import os
import re
import subprocess

import numpy as np
import vv_cases as vc
import vv_mesh

IMAGE = "opencfd/openfoam-default:2512"
HEADER = "FoamFile {{ version 2.0; format ascii; class {cls}; object {name}; }}\n"
RESIDUALS = ("Ux", "Uy", "Uz", "p")
EXTRA = 20                  # iterations beyond the window: those right after a restart are not judged
# The sections are moved by a millionth of the diameter, both the same way: at 0 degrees they lie in planes of faces of the
# mesh, where OpenFOAM cuts the cells on both sides and counts the section twice.  Their distance stays 10 D.
PLANES = tuple(x + 1e-6 * vc.PIPE_D for x in vc.SECTIONS)
FLOW = vc.SPEED * math.pi * vc.PIPE_D ** 2 / 4

# the largest sum of the resident memory of the processes, sampled by the shell beside the program (peak.kb)
SAMPLER = r"""
( m=0; while :; do s=$(cat /proc/[0-9]*/status 2>/dev/null | awk '/^Name:/{n=$2} /^VmRSS:/{if (n ~ /^(simpleFoam|checkMesh|decomposePar|blockMesh)/) t+=$2} END{print t+0}')
  if [ "$s" -gt "$m" ]; then m=$s; echo $m > peak.kb; fi; sleep 0.5; done ) & sampler=$!
trap 'kill $sampler 2>/dev/null' EXIT
"""


class OpenFOAM:
    """runs commands in a case folder, in a Docker image or with the OpenFOAM on PATH"""

    def __init__(self, image=IMAGE, native=False, processes=4):
        self.image, self.native, self.processes = image, native, processes

    def run(self, case, command, log, timeout=6 * 3600):
        """-> (exit code, output, peak memory in GB); the output goes to CASE/log"""
        case = os.path.abspath(case)
        peak = os.path.join(case, "peak.kb")
        if os.path.exists(peak):
            os.remove(peak)
        script = SAMPLER + command
        if self.native:
            cmd = ["bash", "-c", script]
        else:
            cmd = ["docker", "run", "--rm", "--init", "--shm-size=1g", "-v", f"{case}:/case", "-w", "/case", "--entrypoint", "bash"]
            if hasattr(os, "getuid"):
                cmd += ["-u", f"{os.getuid()}:{os.getgid()}", "-e", "HOME=/tmp"]
            cmd += ["-e", "OMPI_ALLOW_RUN_AS_ROOT=1", "-e", "OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1",
                    # more processes than cores: the runners of GitHub have 2 cores of 2 threads
                    "-e", "OMPI_MCA_rmaps_base_oversubscribe=1", self.image, "-c",
                    'for f in /usr/lib/openfoam/openfoam*/etc/bashrc; do . "$f"; done\n' + script]
        with open(os.path.join(case, log), "w", encoding="utf-8") as f:
            try:
                rc = subprocess.run(cmd, cwd=case, stdout=f, stderr=subprocess.STDOUT, timeout=timeout).returncode
            except subprocess.TimeoutExpired:
                rc = 124
        with open(os.path.join(case, log), encoding="utf-8", errors="replace") as f:
            text = f.read()
        gb = None
        if os.path.exists(peak):
            with open(peak) as f:
                gb = round(int(f.read().split()[0]) / 1024 ** 2, 3)
            os.remove(peak)
        return rc, text, gb

    def describe(self):
        """the image with its digest (or native), and the version OpenFOAM gives"""
        digest = None
        if not self.native:
            p = subprocess.run(["docker", "image", "inspect", self.image, "--format", "{{json .RepoDigests}}"],
                               capture_output=True, text=True)
            digest = p.stdout.strip() if p.returncode == 0 else None
        return {"image": None if self.native else self.image, "digest": digest, "native": self.native,
                "processes": self.processes}


def version_of(text):
    """the version in the banner of an OpenFOAM program"""
    m = re.search(r"^\|.*Version:\s*(\S+)", text, re.M) or re.search(r"^Build\s*:\s*(\S+)", text, re.M)
    return m.group(1) if m else None


def why(text, n=300):
    """what a program that failed said: from its fatal error, or else its last lines"""
    at = text.find("FOAM FATAL")
    words = " ".join((text[at:] if at >= 0 else text).split())
    return words[:n] if at >= 0 else words[-n:]


def checkmesh_verdict(rc, text):
    """passed only with exit code 0, Mesh OK and no fatal error"""
    return "passed" if rc == 0 and re.search(r"^\s*Mesh OK\.", text, re.M) and "FOAM FATAL" not in text else "failed"


# ------------------------------------------------------------------ the files of a case
def put(case, name, body, cls="dictionary"):
    path = os.path.join(case, name)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(HEADER.format(cls=cls, name=os.path.basename(name)) + body.strip() + "\n")


def vec(v):
    return "(" + " ".join(repr(float(x)) for x in v) + ")"


def control(case, end, flow=True):
    functions = []
    if flow:
        axis = vc.axes(case["angle"])[0]
        for k, x in zip("AB", PLANES):
            plane = (f"regionType sampledSurface; name s{k}; sampledSurfaceDict {{ type plane; planeType pointAndNormal;"
                     f" pointAndNormalDict {{ point {vec(axis * x)}; normal {vec(axis)}; }} triangulate false; interpolate true; }}")
            common = "type surfaceFieldValue; libs (fieldFunctionObjects); writeFields no; writeControl timeStep; writeInterval 1; log no;"
            functions += [f"p{k} {{ {common} {plane} operation areaAverage; fields (p); }}",
                          f"U{k} {{ {common} {plane} operation areaNormalIntegrate; fields (U); }}"]
        functions += [f"phi_{p} {{ {common} regionType patch; name {p}; operation sum; fields (phi); }}" for p in ("inlet", "outlet")]
        planes = " ".join(f"s{k} {{ type plane; planeType pointAndNormal; pointAndNormalDict {{ point {vec(axis * x)};"
                          f" normal {vec(axis)}; }} triangulate false; interpolate true; }}" for k, x in zip("AB", PLANES))
        functions.append(f"sections {{ type surfaces; libs (sampling); writeControl onEnd; surfaceFormat raw; fields (U p); surfaces {{ {planes} }} }}")
    return f"""
application simpleFoam; startFrom latestTime; startTime 0; stopAt endTime; endTime {end}; deltaT 1;
writeControl timeStep; writeInterval {end}; purgeWrite 1; writeFormat {"binary" if flow else "ascii"}; writePrecision 16; timePrecision 8; runTimeModifiable false;
functions
{{
    {chr(10).join(functions)}
}}"""


def solution(stop):
    # (the correction of the non-orthogonality comes with every iteration of SIMPLE: more correctors within one change the
    # time, not the solution.  PCG with tighter solves and one corrector: the same pressure drop to 9 digits, twice the time)
    limits = vc.CRITERIA["pipe"]
    ctrl = f"residualControl {{ p {limits['residual_p']}; U {limits['residual_U']}; }}" if stop else ""
    return f"""
solvers
{{
    p {{ solver GAMG; smoother GaussSeidel; tolerance 1e-13; relTol 0.05; }}
    U {{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0.01; }}
}}
SIMPLE {{ nNonOrthogonalCorrectors 0; consistent yes; {ctrl} }}
relaxationFactors {{ equations {{ U 0.9; }} }}"""


# The gradient takes the cells at the points of a cell too: with those at its faces alone (leastSquares) the cut cells at the
# wall of a turned pipe give it an error of the first order, which 0 and 45 degrees hide by their symmetry (+0.11 % at 15
# degrees, D/h = 48).
SCHEMES = """
ddtSchemes { default steadyState; }
gradSchemes { default pointCellsLeastSquares; }
divSchemes { default none; div(phi,U) bounded Gauss linear; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }"""


def write_system(case, folder, end=1):
    """what checkMesh needs, and the schemes common to every pipe"""
    put(folder, "system/controlDict", control(case, end, flow=False))
    put(folder, "system/fvSchemes", SCHEMES)
    put(folder, "system/fvSolution", solution(True))


def parabola(points, axis):
    """the speed along the axis at points: 2 U (1 - 4 r^2 / D^2)"""
    r2 = (points ** 2).sum(1) - (points @ axis) ** 2
    return 2 * vc.SPEED * np.maximum(1 - 4 * r2 / vc.PIPE_D ** 2, 0)


def write_flow(case, folder, mesh, cf, sf, processes):
    """0/, constant/ and system/ of the flow: the inlet has the parabola at the centres of its faces, scaled so that
    the flow through the area vectors of the mesh is U pi D^2 / 4.  The flow starts from a uniform speed, not from
    the solution -> figures of the inlet"""
    axis = vc.axes(case["angle"])[0]
    f = vv_mesh.patch(mesh, "inlet")
    u = parabola(cf[f], axis)
    raw = -float(u @ (sf[f] @ axis))
    u = u * (FLOW / raw)
    rows = "\n".join(vec(axis * x) for x in u)
    put(folder, "0/U", f"""dimensions [0 1 -1 0 0 0 0];
internalField uniform {vec(axis * vc.SPEED)};
boundaryField
{{
    inlet {{ type fixedValue; value nonuniform List<vector> {len(u)}
(
{rows}
)
; }}
    outlet {{ type zeroGradient; }}
    wall {{ type noSlip; }}
}}""", "volVectorField")
    put(folder, "0/p", """dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField { inlet { type zeroGradient; } outlet { type fixedValue; value uniform 0; } wall { type zeroGradient; } }""",
        "volScalarField")
    put(folder, "constant/transportProperties", f"transportModel Newtonian; nu {vc.NU};")
    put(folder, "constant/turbulenceProperties", "simulationType laminar;")
    put(folder, "system/decomposeParDict", f"numberOfSubdomains {processes}; method scotch;")
    return {"flow_target": FLOW, "scale": FLOW / raw, "inlet_area": float(np.abs(sf[f] @ axis).sum())}


def block_mesh_dict(case):
    """an O-grid of hexahedra, D/h cells across the pipe: a mesh without cut cells to compare with"""
    n, r, c = case["n"], vc.PIPE_D / 2, 0.27 * vc.PIPE_D / math.sqrt(2) * 1.25
    side, ring = max(2, round(0.5 * n)), max(2, round(0.27 * n))
    along = round(vc.PIPE_L / vc.PIPE_D * n)
    q = r / math.sqrt(2)
    corners = [(-c, -c), (c, -c), (c, c), (-c, c), (-q, -q), (q, -q), (q, q), (-q, q)]
    turn = vc.axes(case["angle"])

    def at(x, y, z):
        return vec(np.array([x, y, z]) @ turn)
    v = [at(x, y, z) for x in (0, vc.PIPE_L) for y, z in corners]
    blocks = [f"hex (0 1 2 3 8 9 10 11) ({side} {side} {along}) simpleGrading (1 1 1)"]
    edges, wall, ends = [], [], [[(0, 3, 2, 1)], [(8, 9, 10, 11)]]
    for i, (dy, dz) in enumerate(((0, -1), (1, 0), (0, 1), (-1, 0))):
        j = (i + 1) % 4
        blocks.append(f"hex ({4 + i} {4 + j} {j} {i} {12 + i} {12 + j} {8 + j} {8 + i}) ({side} {ring} {along}) simpleGrading (1 1 1)")
        edges += [f"arc {4 + i + k} {4 + j + k} {at(x, r * dy, r * dz)}" for k, x in ((0, 0), (8, vc.PIPE_L))]
        wall.append((4 + i, 4 + j, 12 + j, 12 + i))
        ends[0].append((4 + i, i, j, 4 + j))
        ends[1].append((12 + i, 12 + j, 8 + j, 8 + i))

    def faces(x):
        return " ".join("(" + " ".join(map(str, f)) + ")" for f in x)
    return f"""scale 1;
vertices ({' '.join(v)});
blocks ({' '.join(blocks)});
edges ({' '.join(edges)});
boundary
(
    inlet {{ type patch; faces ({faces(ends[0])}); }}
    outlet {{ type patch; faces ({faces(ends[1])}); }}
    wall {{ type wall; faces ({faces(wall)}); }}
);"""


# ------------------------------------------------------------------ results
def read_log(text):
    """the initial residuals of every iteration: {iteration: {field: the first solve of the iteration}}"""
    out, now = {}, None
    for line in text.splitlines():
        if line.startswith("Time = "):
            now = out.setdefault(int(float(line[7:].rstrip("s"))), {})
        elif now is not None and "Initial residual = " in line:
            m = re.search(r"Solving for (\w+), Initial residual = ([^,]+),", line)
            if m:
                now.setdefault(m.group(1), float(m.group(2)))
    return {k: v for k, v in out.items() if v}


def read_table(folder, name):
    """{iteration: value} of a surfaceFieldValue over all starts (a later start replaces the rows it repeats), and its area"""
    out, area = {}, None
    files = glob.glob(os.path.join(folder, "postProcessing", name, "*", "surfaceFieldValue*.dat"))
    for p in sorted(files, key=lambda p: float(os.path.basename(os.path.dirname(p)))):
        with open(p, encoding="utf-8") as f:
            for line in f:
                m = re.match(r"#\s*Area\s*:?\s*(\S+)", line)
                if m:
                    area = float(m.group(1))
                elif line.strip() and not line.startswith("#"):
                    t, v = line.split()[0], line.split()[-1]
                    out[int(float(t))] = float(v)
    return out, area


def history(folder, text):
    """per iteration: residuals, the pressure drop [Pa] and the imbalance of the flow (nan where one is missing)"""
    res = read_log(text)
    col = {k: read_table(folder, k)[0] for k in ("pA", "pB", "phi_inlet", "phi_outlet")}
    its = sorted(res)
    nan = float("nan")
    rows = []
    for i in its:
        qi, qo = col["phi_inlet"].get(i, nan), col["phi_outlet"].get(i, nan)
        rows.append([i] + [res[i].get(k, nan) for k in RESIDUALS]
                    + [vc.RHO * (col["pA"].get(i, nan) - col["pB"].get(i, nan)), abs(qi + qo) / FLOW])
    return np.array(rows, float).reshape(-1, 3 + len(RESIDUALS))


def convergence(rows, limits=None):
    """whether the last iterations keep every limit -> {status, what is wrong, figures}.  A missing or non-finite value,
    a gap between the iterations or too few of them is not converged"""
    limits = limits or vc.CRITERIA["pipe"]
    n = limits["window"]
    out = {"iterations": int(rows[-1, 0]) if len(rows) else 0, "window": n, "status": "failed", "reasons": []}
    w = rows[-n:]
    if len(w) < n:
        out["reasons"].append(f"only {len(w)} iterations")
        return out
    if not np.array_equal(w[:, 0], np.arange(w[0, 0], w[0, 0] + n)):
        out["reasons"].append("iterations are missing in the window")
    if not np.all(np.isfinite(w)):
        out["reasons"].append("a value is missing or not finite")
        return out
    top = w[:, 1:].max(0)
    fig = dict(zip([f"residual_{k}" for k in RESIDUALS], top[:len(RESIDUALS)].tolist()))
    fig["pressure_variation"] = float(np.ptp(w[:, -2]) / vc.PRESSURE_DROP)
    fig["flow_imbalance"] = float(top[-1])
    out["figures"] = fig
    for k, v in fig.items():
        limit = limits["residual_U"] if k.startswith("residual_U") else limits[k]
        if not v <= limit:
            out["reasons"].append(f"{k} {v:.3g} over {limit:g}")
    if out["iterations"] > limits["max_iterations"]:
        out["reasons"].append("more iterations than allowed")
    out["status"] = "failed" if out["reasons"] else "passed"
    return out


def solve(case, folder, foam, log=print):
    """run simpleFoam until it has converged or the iterations are spent -> (convergence, log text, peak GB, exit codes)"""
    limits = vc.CRITERIA["pipe"]
    rc, text, peak = foam.run(folder, "decomposePar -force", "log.decomposePar")
    codes, whole = [rc], ""
    conv = {"status": "failed", "reasons": ["decomposePar failed"], "iterations": 0, "window": limits["window"]}
    end, stop, k = limits["max_iterations"] - limits["window"] - EXTRA, True, 0
    while rc == 0:
        put(folder, "system/controlDict", control(case, end))
        put(folder, "system/fvSolution", solution(stop))
        rc, text, gb = foam.run(folder, f"mpirun -np {foam.processes} simpleFoam -parallel", f"log.simpleFoam.{k}")
        codes.append(rc)
        peak = max(peak or 0, gb or 0)
        whole += text
        if rc != 0 or "FOAM FATAL" in text or not re.search(r"^End\b", text, re.M):
            rc = rc or 1
            conv = dict(conv, reasons=["simpleFoam failed: " + why(text)])
            break
        rows = history(folder, whole)
        conv = convergence(rows, limits)
        log(f"    {conv['iterations']} iterations: {conv['status']} {'; '.join(conv['reasons'])}")
        done = conv["iterations"]
        if conv["status"] == "passed" or done >= limits["max_iterations"]:
            break
        end, stop, k = min(done + limits["window"] + EXTRA, limits["max_iterations"]), False, k + 1
    return conv, whole, peak, codes


def sections(case, folder):
    """area, flow and speed of the two sections at the last iteration (the errors of the speed: over the points where the
    plane cuts the edges of the mesh, relative to the mean speed)"""
    axis = vc.axes(case["angle"])[0]
    out = {}
    for k, x in zip("AB", vc.SECTIONS):
        p, area = read_table(folder, "p" + k)
        q, _ = read_table(folder, "U" + k)
        last = max(p)
        raw = max(glob.glob(os.path.join(folder, "postProcessing", "sections", "*", f"U_s{k}.raw")),
                  key=lambda f: float(os.path.basename(os.path.dirname(f))))
        v = np.loadtxt(raw)
        u, r = v[:, 3:6] @ axis, np.sqrt(np.maximum((v[:, :3] ** 2).sum(1) - (v[:, :3] @ axis) ** 2, 0)) / (vc.PIPE_D / 2)
        exact = 2 * vc.SPEED * (1 - r ** 2)
        bins = np.minimum((r * 10).astype(int), 9)
        out[k] = {"position": x, "area": area, "flow": abs(q[last]), "pressure": vc.RHO * p[last],
                  "speed_rms_error": float(np.sqrt(np.mean((u - exact) ** 2)) / vc.SPEED),
                  "speed_max_error": float(np.abs(u - exact).max() / vc.SPEED),
                  "profile": [{"r": float(r[bins == b].mean()), "u": float(u[bins == b].mean()), "exact": float(exact[bins == b].mean()),
                               "n": int((bins == b).sum())} for b in range(10) if (bins == b).any()]}
    return out
