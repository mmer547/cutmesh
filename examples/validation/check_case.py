"""Compare the finished cases of make_case.py with their reference values.

    python check_case.py DIR [DIR ...] [--json]     # exit code 1 if a figure is outside its range

The reference values and where they come from (only these numbers are used; no figure, table or data file of
the sources is included here):

exact        solutions of the equations, computed below
John2002     V. John, Higher order finite element methods and multigrid solvers in a benchmark problem for the 3D
             Navier-Stokes equations, Int. J. Numer. Meth. Fluids 40 (2002) 775-798, doi:10.1002/fld.377
Schaefer1996 M. Schaefer, S. Turek, Benchmark computations of laminar flow around a cylinder, Notes on Numerical Fluid
             Mechanics 52 (1996) 547-566: the ranges of the benchmark
Fornberg1988 B. Fornberg, Steady viscous flow past a sphere at high Reynolds numbers, J. Fluid Mech. 190 (1988) 471-489
Johnson1999  T. A. Johnson, V. C. Patel, Flow past a sphere up to a Reynolds number of 300, J. Fluid Mech. 378 (1999) 19-70
             (the two sphere papers as later papers quote them)
Prandtl      Prandtl's friction law for smooth pipes (F. M. White, Viscous Fluid Flow, and other textbooks)
TMR          Turbulence Modeling Resource, https://tmbwg.github.io/turbmodels/ : results of the code CFL3D with the same
             turbulence model (flatplate_sa.html, naca0012_val_sa.html)
"""
import argparse
import json
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))

from cutmesh import quality                                   # noqa: E402
from cutmesh.readfoam import read_mesh                        # noqa: E402


# ------------------------------------------------------------------ reading OpenFOAM's files
def last_time(d):
    return os.path.join(d, max((t for t in os.listdir(d) if re.fullmatch(r"\d+(\.\d+)?", t)), key=float))


def _list(text, at):
    """the numbers of the list that begins after position at"""
    m = re.compile(r"nonuniform List<(\w+)>\s*\d+\s*\(").search(text, at)
    end = text.index("\n)", m.end())
    v = np.array(text[m.end():end].replace("(", " ").replace(")", " ").split(), float)
    return v.reshape(-1, 3) if m.group(1) == "vector" else v


def internal(d, name):
    with open(os.path.join(last_time(d), name)) as f:
        text = f.read()
    return _list(text, text.index("internalField"))


def on_patch(d, name, patch):
    with open(os.path.join(last_time(d), name)) as f:
        text = f.read()
    return _list(text, re.compile(r"\n\s*" + patch + r"\s*\n").search(text, text.index("boundaryField")).end())


def table(d, function, file):
    """the numbers of the last row of the output of a function object"""
    p = os.path.join(d, "postProcessing", function)
    with open(os.path.join(p, max(os.listdir(p), key=float), file)) as f:
        rows = [x for x in f if x.strip() and not x.startswith("#")]
    return [float(x) for x in rows[-1].replace("(", " ").replace(")", " ").split() if not x[0].isalpha()]


def volumes(d):
    m = read_mesh(d)
    return quality.check(m["points"], quality.FlatFaces(m["faces"]), m["owner"], m["neighbour"], log=lambda s: None)["_V"]


def patch_faces(d, patch):
    """the centres and area vectors of the faces of a patch, and the cells they belong to"""
    m = read_mesh(d)
    c, s = quality.face_geometry(m["points"], quality.FlatFaces(m["faces"]))
    p = next(p for p in m["patches"] if p["name"] == patch)
    f = slice(p["startFace"], p["startFace"] + p["nFaces"])
    return c[f], s[f], np.asarray(m["owner"])[f]


# ------------------------------------------------------------------ exact solutions
def duct_flow():
    """the flow through a square duct of side 1 with a pressure gradient and a viscosity of 1"""
    n = np.arange(1, 200, 2)
    return (1 - 192 / np.pi ** 5 * np.sum(np.tanh(n * np.pi / 2) / n ** 5)) / 12


LAYER_HEAT = 2 * np.pi / (np.log(2) / 10 + np.log(1.5))       # r = 1, 2, 3; conductivity 10 and 1; T = 1, 0; length 1


def layer_temperature(r):
    q = LAYER_HEAT / (2 * np.pi)
    return np.where(r < 2, 1 - q * np.log(np.maximum(r, 1e-9)) / 10, q * np.log(3 / r))


def couette_speed(r):
    return -r / 3 + 4 / (3 * r)                               # r = 1 turns at 1 rad/s, r = 2 stands


COUETTE_TORQUE = 4 * np.pi * 0.5 / (1 - 1 / 4)                # length 0.5, viscosity 1


def eccentric(x, y, ri=0.8, c=0.18, modes=64):
    """w with -Laplace(w) = 1 between the circles of radius ri about (c, 0) and 1 about (0, 0), 0 on both.
    (1 - r^2) / 4 satisfies the equation and the outer circle.  A Moebius map takes the two circles to
    concentric ones, where the harmonic function that corrects the inner circle is a Fourier series"""
    # z -> (z - a) / (1 - a z) maps the unit circle to itself, and the inner one to |zeta| = rho
    b = (1 + (c - ri) * (c + ri)) / (2 * c)
    a = b - np.sqrt(b * b - 1)
    rho = abs((c + ri - a) / (1 - a * (c + ri)))
    t = 2 * np.pi * np.arange(1024) / 1024
    zeta = rho * np.exp(1j * t)
    z = (zeta + a) / (1 + a * zeta)
    g = np.fft.rfft((np.abs(z) ** 2 - 1) / 4).real / len(t)       # (even in t)
    zeta = (x + 1j * y - a) / (1 - a * (x + 1j * y))
    lr, th = np.log(np.abs(zeta)), np.angle(zeta)
    w = (1 - x * x - y * y) / 4 + g[0] * lr / np.log(rho)
    for n in range(1, modes):
        w = w + 2 * g[n] * np.cos(n * th) * np.sinh(n * lr) / np.sinh(n * np.log(rho))
    return w


def eccentric_flow(half=np.pi, ri=0.8, c=0.18):
    """the integral of w over the angles from -half to half about the inner axis, on the side of the gap"""
    th = -half + (np.arange(400) + 0.5) * 2 * half / 400
    u, weight = np.polynomial.legendre.leggauss(60)
    depth = -c * np.cos(th) + np.sqrt(1 - (c * np.sin(th)) ** 2) - ri
    rr = ri + depth[:, None] * (1 + u) / 2
    w = eccentric(c + rr * np.cos(th[:, None]), rr * np.sin(th[:, None]))
    return float(np.sum(w * rr * depth[:, None] / 2 * weight) * 2 * half / len(th))


def smooth_pipe_friction(re):
    """the Darcy friction factor of Prandtl's law for smooth pipes, 1 / sqrt(f) = 2 log10(Re sqrt(f)) - 0.8"""
    f = 0.02
    for _ in range(50):
        f = (2 * np.log10(re * np.sqrt(f)) - 0.8) ** -2
    return float(f)


# ------------------------------------------------------------------ the checks: (quantity, value, reference, range, source)
def near(ref, percent=5.0):
    return sorted((ref * (1 - percent / 100), ref * (1 + percent / 100)))


def thin_wall(d):
    q = duct_flow()
    return [(f"flow of duct {k} [m3/s]", abs(table(d, f"q{k}", "surfaceFieldValue.dat")[-1]), q, near(q), "exact")
            for k in (1, 2)]


def layers(d):
    r = np.hypot(*internal(d, "C")[:, :2].T)
    e = internal(d, "T") - layer_temperature(r)
    heat = abs(table(d, "q1", "surfaceFieldValue.dat")[-1]) * 10
    return [("heat flow [W]", heat, LAYER_HEAT, near(LAYER_HEAT), "exact"),
            ("temperature error, rms [K]", float(np.sqrt(np.average(e ** 2, weights=volumes(d)))), 0.0, (0, 0.05), "exact"),
            ("temperature error, largest [K]", float(abs(e).max()), 0.0, (0, 0.05), "exact")]


def rotor(d):
    c, u = internal(d, "C"), internal(d, "U")
    r = np.hypot(c[:, 0], c[:, 1])
    e = (u[:, 1] * c[:, 0] - u[:, 0] * c[:, 1]) / r - couette_speed(r)
    return [(f"torque on the {n} cylinder [N m]", abs(table(d, p, "moment.dat")[3]), COUETTE_TORQUE, near(COUETTE_TORQUE), "exact")
            for p, n in (("shaft", "inner"), ("outer", "outer"))] + [
        ("velocity error, rms [m/s]", float(np.sqrt(np.average(e ** 2, weights=volumes(d)))), 0.0, (0, 0.05), "exact"),
        ("velocity error, largest [m/s]", float(abs(e).max()), 0.0, (0, 0.05), "exact")]


def wake_length(d):
    """from the back of the sphere to where the flow on the axis turns downstream"""
    c, u = internal(d, "C"), internal(d, "U")
    s = (np.hypot(c[:, 1], c[:, 2]) < 0.05) & (c[:, 0] > 0.55) & (c[:, 0] < 2.6)
    x = np.round(c[s, 0], 3)
    xs = np.unique(x)
    ux = np.array([u[s, 0][x == v].mean() for v in xs])
    i = np.flatnonzero((ux[:-1] < 0) & (ux[1:] >= 0))[-1]
    return xs[i] - ux[i] * (xs[i + 1] - xs[i]) / (ux[i + 1] - ux[i]) - 0.5


def sphere(d):
    return [("drag coefficient", table(d, "coeff", "coefficient.dat")[1], 1.0852, near(1.0852), "Fornberg1988"),
            ("wake length / diameter", float(wake_length(d)), 0.88, near(0.88), "Johnson1999")]


def cylinder_3d(d):
    c, p = table(d, "coeff", "coefficient.dat"), table(d, "pr", "p")
    return [("drag coefficient", c[1], 6.18533, (6.05, 6.25), "John2002; range Schaefer1996"),
            ("lift coefficient", c[4], 0.009401, (0.008, 0.010), "John2002; range Schaefer1996"),
            ("pressure difference [Pa]", p[1] - p[2], 0.1708, (0.165, 0.175), "John2002; range Schaefer1996")]


def skin_friction(d):
    """(x, skin friction coefficient) along the plate"""
    c, _, _ = patch_faces(d, "plate")
    w = -on_patch(d, "wallShearStress", "plate")[:, 0]
    x = np.round(c[:, 0], 5)
    xs = np.unique(x)
    return xs, np.array([2 * w[np.abs(x - v) < 1e-4].mean() for v in xs])


def plate(d):
    x, cf = skin_friction(d)
    return [("skin friction coefficient at x = 0.97 m", float(np.interp(0.970084, x, cf)), 0.00270562, near(0.00270562), "TMR"),
            ("drag coefficient of the plate", table(d, "coeff", "coefficient.dat")[1] / 2, 0.00285985, near(0.00285985), "TMR")]


def airfoil(d):
    c = table(d, "coeff", "coefficient.dat")
    if case_name(d) == "airfoil_0":
        return [("drag coefficient", c[1], 0.00819, near(0.00819), "TMR")]
    return [("lift coefficient", c[4], 1.0909, near(1.0909), "TMR"), ("drag coefficient", c[1], 0.01231, near(0.01231), "TMR")]


def rms(d, e, scale):
    return float(np.sqrt(np.average(e ** 2, weights=volumes(d))) / scale)


def diffusion(d):
    """errors relative to the range of the solution; the order comes from several meshes (orders)"""
    x, y, z = internal(d, "C").T
    if case_name(d).split("_")[1] in ("varying", "block"):
        k = 2 * np.sqrt(2)
        e, span = internal(d, "T") - np.exp(k * x) * np.cos(2 * y) * np.cos(2 * z), np.exp(k / 2) - np.exp(-k / 2)
    else:
        e, span = internal(d, "T") - (1 - 4 * (x * x + y * y + z * z)), 1.0
    return [("error, rms", rms(d, e, span), 0.0, (0, 0.05), "exact"), ("error, largest", float(abs(e).max() / span), 0.0, (0, 0.1), "exact")]


def laminar_pipe(d):
    from make_case import TURN
    x = internal(d, "C") @ TURN                               # (back to the axes of the pipe)
    u = internal(d, "U") @ TURN
    e = u - np.c_[2 * (1 - 4 * (x[:, 1] ** 2 + x[:, 2] ** 2)), np.zeros((len(x), 2))]
    drop = 32 * 0.1 * 2                                       # 32 nu U L / D^2
    return [("velocity error, rms", rms(d, np.linalg.norm(e, axis=1), 1), 0.0, (0, 0.05), "exact"),
            ("velocity error, largest", float(np.linalg.norm(e, axis=1).max()), 0.0, (0, 0.2), "exact"),
            ("pressure drop [Pa]", table(d, "pin", "surfaceFieldValue.dat")[-1], drop, near(drop), "exact")]


def turbulent_pipe(d):
    log = next(os.path.join(d, f) for f in os.listdir(d) if f == "log.simpleFoam")
    with open(log) as f:
        g = float(re.findall(r"pressure gradient = ([-+.\deE]+)", f.read())[-1])
    ref = smooth_pipe_friction(1e5)
    yp = table(d, "yp", "yPlus.dat")
    return [("friction factor", 2 * g, ref, near(ref), "Prandtl"), ("mean y+ of the wall", yp[-1], 0.0, (30, 100), "chosen")]


def annulus(d):
    x, y, _ = internal(d, "C").T
    w, v = internal(d, "T"), volumes(d)
    n = np.abs(np.arctan2(y, x - 0.18)) < np.pi / 12          # 30 degrees at the narrowest gap
    q = eccentric_flow()
    # the exact speed at the centres of the same cells, so that how the cells fill the 30 degrees does not count
    e = float(v[n] @ eccentric(x[n], y[n]) / v[n].sum())
    return [("flow, whole section", float(v @ w / 0.00625), q, near(q), "exact"),
            ("mean speed at the narrowest gap", float(v[n] @ w[n] / v[n].sum()), e, near(e), "exact")]


def orders(dirs):
    """for each family of meshes (NAME_8, NAME_16, ...): the errors, and the order from each mesh to the next"""
    fam = {}
    for d in dirs:
        m = re.fullmatch(r"((?:diffusion|laminar_pipe)_\w+|annulus)_(\d+)", case_name(d))
        if m:
            fam.setdefault(m.group(1), []).append((int(m.group(2)), d))
    out = {}
    for k, v in fam.items():
        rows = [(n, [q["value"] if q["reference"] == 0 else abs(q["value"] / q["reference"] - 1) for q in check(d)["results"]],
                 [q["quantity"] for q in check(d)["results"]]) for n, d in sorted(v)]
        out[k] = {"cells_across": [r_[0] for r_ in rows], "errors": {
            q: [r_[1][i] for r_ in rows] for i, q in enumerate(rows[0][2])}}
        out[k]["orders"] = {q: [float(np.log(a / b) / np.log(m / n)) for a, b, n, m in zip(e, e[1:], out[k]["cells_across"], out[k]["cells_across"][1:])]
                            for q, e in out[k]["errors"].items()}
    return out


CHECKS = {"thin_wall": thin_wall, "layers": layers, "rotor": rotor, "sphere": sphere, "cylinder_3d": cylinder_3d,
          "plate": plate, "airfoil": airfoil, "diffusion": diffusion, "laminar_pipe": laminar_pipe,
          "turbulent": turbulent_pipe, "annulus": annulus}


def case_name(d):
    with open(os.path.join(d, "case.json"), encoding="utf-8") as f:
        return json.load(f)["name"]


def check(d):
    name = case_name(d)
    f = next(f for k, f in CHECKS.items() if name.startswith(k))
    out = []
    for quantity, value, ref, (lo, hi), source in f(d):
        out.append({"quantity": quantity, "value": value, "reference": ref, "difference_percent":
                    100 * (value / ref - 1) if ref else None, "range": [lo, hi], "ok": bool(lo <= value <= hi), "source": source})
    return {"case": name, "folder": d, "iterations_or_time": os.path.basename(last_time(d)), "results": out}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("dirs", nargs="+", metavar="DIR")
    ap.add_argument("--json", action="store_true")
    a = ap.parse_args()
    res = [check(d) for d in a.dirs]
    if a.json:
        print(json.dumps(res, indent=1))
    else:
        for r in res:
            print(f"{r['case']} (last time {r['iterations_or_time']})")
            for q in r["results"]:
                diff = "" if q["difference_percent"] is None else f"{q['difference_percent']:+.2f}%"
                print(f"  {q['quantity']:42s} {q['value']:.6g}  reference {q['reference']:.6g}  {diff:8s} "
                      f"{'ok' if q['ok'] else 'OUTSIDE ' + str(q['range'])}  [{q['source']}]")
        for k, v in orders(a.dirs).items():
            print(f"{k}: cells across {v['cells_across']}")
            for q in v["errors"]:
                print(f"  {q:26s} " + "  ".join(f"{e:.3g}" for e in v["errors"][q]) + "   order " + "  ".join(f"{o:.2f}" for o in v["orders"][q]))
    return 0 if all(q["ok"] for r in res for q in r["results"]) else 1


if __name__ == "__main__":
    sys.exit(main())
