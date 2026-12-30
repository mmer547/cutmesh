"""Make a flow (or heat conduction) case with a known answer: the surface, the mesh and the OpenFOAM files.

    python make_case.py NAME [--out DIR] [--np 4]     # NAME: thin_wall, layers, rotor_mrf, ... (--list)
    cd DIR && ./Allrun                                 # OpenFOAM v2606 (openfoam.com), on np processes
    python check_case.py DIR                           # the results against the reference values

Every shape is computed here from its dimensions; no geometry or data of others is included.
check_case.py names the sources of the reference values.
"""
import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))

import cutmesh                                                # noqa: E402
from cutmesh.geometry import write_stl_ascii                  # noqa: E402


# ------------------------------------------------------------------ shapes
def quad(a, b, c, d):
    return [np.array([a, b, c], float), np.array([a, c, d], float)]


def ring(r, z, n=720, centre=(0.0, 0.0)):
    t = 2 * np.pi * np.arange(n) / n
    return np.c_[centre[0] + r * np.cos(t), centre[1] + r * np.sin(t), np.full(n, z)]


def band(a, b):
    """the triangles between two rings of the same number of points"""
    a2, b2 = np.roll(a, -1, 0), np.roll(b, -1, 0)
    return np.concatenate([np.stack([a, a2, b2], 1), np.stack([a, b2, b], 1)])


def annulus(r1, r2, length, outer, inner):
    """the fluid between two cylinders about z, as solids outer, inner and ends"""
    return {outer: band(ring(r2, 0), ring(r2, length)), inner: band(ring(r1, length), ring(r1, 0)),
            "ends": np.concatenate([band(ring(r1, 0), ring(r2, 0)), band(ring(r2, length), ring(r1, length))])}


def sphere(r, n):
    """an icosahedron, each triangle divided in four n times"""
    g = (1 + 5 ** 0.5) / 2
    v = np.array([(-1, g, 0), (1, g, 0), (-1, -g, 0), (1, -g, 0), (0, -1, g), (0, 1, g), (0, -1, -g), (0, 1, -g),
                  (g, 0, -1), (g, 0, 1), (-g, 0, -1), (-g, 0, 1)], float)
    f = [(0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11), (1, 5, 9), (5, 11, 4), (11, 10, 2), (10, 7, 6),
         (7, 1, 8), (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9), (4, 9, 5), (2, 4, 11), (6, 2, 10),
         (8, 6, 7), (9, 8, 1)]
    t = v[np.array(f)]

    def unit(x):
        return x / np.linalg.norm(x, axis=-1, keepdims=True)
    for _ in range(n):
        t = unit(t)
        a, b, c = t[:, 0], t[:, 1], t[:, 2]
        ab, bc, ca = unit(a + b), unit(b + c), unit(c + a)
        t = np.concatenate([np.stack(q, 1) for q in ((a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca))])
    return r * unit(t)


def naca0012(w, n=400):
    """the wing section with a sharp trailing edge at chord 1, from z = -w to 2 w"""
    x = (1 + np.cos(np.linspace(0, np.pi, n + 1))) / 2
    y = 0.594689181 * (0.298222773 * np.sqrt(x) - 0.127125232 * x - 0.357907906 * x ** 2 + 0.291984971 * x ** 3
                       - 0.105174606 * x ** 4)
    up = np.c_[x, y]
    up[0], up[-1] = (1, 0), (0, 0)
    lower = np.c_[x[::-1], -y[::-1]][1:-1]
    p = np.r_[up, lower]
    q = np.roll(p, -1, 0)

    def at(a, z):
        return np.c_[a[:, 0], a[:, 1], np.full(len(a), z)]
    side = np.concatenate([np.stack([at(p, -w), at(q, -w), at(q, 2 * w)], 1),
                           np.stack([at(p, -w), at(q, 2 * w), at(p, 2 * w)], 1)])
    caps = []
    for z, top in ((-w, False), (2 * w, True)):
        u, lo = at(up, z), at(np.c_[x, -y], z)
        lo[0], lo[-1] = u[0], u[-1]
        for i in range(n):
            for t in ((u[i], u[i + 1], lo[i + 1]), (u[i], lo[i + 1], lo[i])):
                if np.linalg.norm(np.cross(t[1] - t[0], t[2] - t[0])) > 0:
                    caps.append(t if top else t[::-1])
    t = np.concatenate([side, np.array(caps)])
    volume = np.einsum("ij,ij->i", t[:, 0], np.cross(t[:, 1], t[:, 2])).sum()
    return t if volume > 0 else t[:, ::-1]


# ------------------------------------------------------------------ OpenFOAM files
def foam(cls, name, body):
    return f"FoamFile {{ version 2.0; format ascii; class {cls}; object {name}; }}\n{body.strip()}\n"


DIM = {"U": "[0 1 -1 0 0 0 0]", "p": "[0 2 -2 0 0 0 0]", "T": "[0 0 0 1 0 0 0]", "DT": "[0 2 -1 0 0 0 0]",
       "nut": "[0 2 -1 0 0 0 0]", "nuTilda": "[0 2 -1 0 0 0 0]"}


def field(name, internal, **patches):
    """a field file: the internal value and the condition of each patch (the name, or a pattern)"""
    cls = "volVectorField" if name == "U" else "volScalarField"
    rows = "\n".join(f'    "{k}" {{ {v} }}' for k, v in patches.items())
    return foam(cls, name, f"dimensions {DIM[name]};\ninternalField uniform {internal};\nboundaryField\n{{\n{rows}\n}}")


def fixed(v):
    return f"type fixedValue; value uniform {v};"


ZERO, NOSLIP, SYM = "type zeroGradient;", "type noSlip;", "type symmetry;"


def flow_rate(name, patch):
    return (f"{name} {{ type surfaceFieldValue; libs (fieldFunctionObjects); regionType patch; name {patch}; operation sum;"
            " fields (phi); writeFields no; writeControl writeTime; }")


def coefficients(patch, speed, length, area, drag="(1 0 0)", lift="(0 1 0)", every=1):
    return (f"coeff {{ type forceCoeffs; libs (forces); patches ({patch}); rho rhoInf; rhoInf 1; magUInf {speed};"
            f" lRef {length}; Aref {area}; CofR (0 0 0); dragDir {drag}; liftDir {lift}; pitchAxis (0 0 1);"
            f" writeControl timeStep; writeInterval {every}; }}")


def control(app, end, functions, step=1, write=None):
    return foam("dictionary", "controlDict", f"""
application {app}; startFrom startTime; startTime 0; stopAt endTime; endTime {end}; deltaT {step};
writeControl timeStep; writeInterval {write or end}; writeFormat ascii; writePrecision 12; runTimeModifiable false;
functions
{{
    {functions}
}}""")


def schemes(convection, ddt="steadyState", grad="", laplacian="Gauss linear corrected", sngrad="corrected", more="",
            gradient="Gauss linear"):
    return foam("dictionary", "fvSchemes", f"""
ddtSchemes {{ default {ddt}; }}
gradSchemes {{ default {gradient}; {grad} }}
divSchemes {{ default none; {convection} div((nuEff*dev2(T(grad(U))))) Gauss linear; }}
laplacianSchemes {{ default {laplacian}; {more} }}
interpolationSchemes {{ default linear; }}
snGradSchemes {{ default {sngrad}; }}
wallDist {{ method meshWave; }}""")


def solution(p_tol, p_rel, u_tol, u_rel, algorithm, relax, p="p", others="U"):
    return foam("dictionary", "fvSolution", f"""
solvers
{{
    "({p})" {{ solver PCG; preconditioner {{ preconditioner GAMG; smoother DICGaussSeidel; }} tolerance {p_tol}; relTol {p_rel}; }}
    "({others})" {{ solver smoothSolver; smoother symGaussSeidel; tolerance {u_tol}; relTol {u_rel}; }}
}}
{algorithm}
relaxationFactors {{ equations {{ {relax} }} }}""")


def simple(correctors, control_, ref=""):
    return f"SIMPLE {{ nNonOrthogonalCorrectors {correctors}; consistent yes; {ref} residualControl {{ {control_} }} }}"


LAMINAR = "simulationType laminar;"
SA = "simulationType RAS; RAS { RASModel SpalartAllmaras; turbulence on; printCoeffs on; }"


def box(lo, hi, level):
    return {"box": {"min": list(lo), "max": list(hi)}, "level": level}


# ------------------------------------------------------------------ the cases
# each returns {stl: {file: {solid: triangles}}, md: the meshDict, app, nu, files: {path: text}, before: commands}
def thin_wall(n=64):
    """two square ducts with opposite flows, 0.02 m of wall between them, turned against the grid"""
    a, b, gap = np.radians(17), np.radians(10), 0.02
    q = np.array([[np.cos(b), 0, np.sin(b)], [0, 1, 0], [-np.sin(b), 0, np.cos(b)]]) @ np.array(
        [[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1]])

    def duct(k, y0):
        v = [q @ np.array([x, y0 + y, z], float) for x in (0, 2) for y in (0, 1) for z in (0, 1)]
        side = {"x0": (0, 1, 3, 2), "x1": (4, 6, 7, 5), "y0": (0, 4, 5, 1), "y1": (2, 3, 7, 6), "z0": (0, 2, 6, 4),
                "z1": (1, 5, 7, 3)}
        s = {m: quad(*[v[i] for i in f]) for m, f in side.items()}
        return {f"low{k}": s["x0"], f"high{k}": s["x1"], f"wall{k}": s["y0"] + s["y1"] + s["z0"] + s["z1"]}
    solids = {**duct(1, 0.0), **duct(2, 1 + gap)}
    return {
        "stl": {"domain.stl": solids}, "app": "simpleFoam", "nu": 1, "turbulence": LAMINAR,
        "md": {"domain": "domain.stl", "baseCellSize": 1 / n, "minRegionVolume": 0,
               "patchTypes": {k: "wall" if k.startswith("wall") else "patch" for k in solids}},
        "files": {
            "0/U": field("U", "(0 0 0)", **{"wall.*": NOSLIP, "(low|high).*": ZERO}),
            "0/p": field("p", 1, **{"wall.*": ZERO, "(low1|high2)": fixed(2), "(high1|low2)": fixed(0)}),
            "system/controlDict": control("simpleFoam", 4000, " ".join(flow_rate(f"q{k}", f"low{k}") for k in (1, 2))),
            "system/fvSchemes": schemes("div(phi,U) bounded Gauss linear;"),
            "system/fvSolution": solution(1e-13, 0.001, 1e-14, 0.01, simple(1, "p 1e-7; U 1e-8;"), "U 0.9;")}}


def layers(n=32):
    """heat conduction through a hollow cylinder of two layers, the inner one ten times as conductive"""
    return {
        "stl": {"domain.stl": annulus(1, 3, 1, "outer", "hot")}, "app": "laplacianFoam", "nu": 1, "turbulence": LAMINAR,
        "md": {"domain": "domain.stl", "baseCellSize": 1 / n, "patchTypes": {"hot": "wall", "outer": "wall", "ends": "patch"},
               "defaultRegion": "outerLayer",
               "regions": [{"name": "inner", "cylinder": {"point1": [0, 0, -0.5], "point2": [0, 0, 1.5], "radius": 2.0},
                            "surfaceLevel": 0}]},
        "transport": "DT DT [0 2 -1 0 0 0 0] 1;", "before": "setFields",
        "files": {
            "0/T": field("T", 0.5, hot=fixed(1), outer=fixed(0), ends=ZERO),
            "0/DT": field("DT", 1, **{".*": "type calculated; value uniform 1;"}),
            "system/setFieldsDict": foam("dictionary", "setFieldsDict", "defaultFieldValues (volScalarFieldValue DT 1);\n"
                                         "regions (zoneToCell { zone inner; fieldValues (volScalarFieldValue DT 10); });"),
            "system/controlDict": control("laplacianFoam", 1, "gradT { type grad; libs (fieldFunctionObjects); field T; result"
                                          " gradT; writeControl writeTime; } " + " ".join(
                                              f"{k} {{ type surfaceFieldValue; libs (fieldFunctionObjects); regionType patch;"
                                              f" name {p}; operation areaNormalIntegrate; fields (gradT); writeFields no;"
                                              " writeControl writeTime; }" for k, p in (("q1", "hot"), ("q2", "outer")))),
            "system/fvSchemes": schemes("", more="laplacian(DT,T) Gauss harmonic corrected;"),
            "system/fvSolution": solution(1e-13, 0.001, 1e-14, 0.01, simple(20, ""), "", p="T")}}


def rotor(ami, n=16):
    """laminar flow between cylinders, the inner one turning, with a rotating zone between them"""
    length = 0.5
    wall = "type movingWallVelocity; value uniform (0 0 0);" if ami else fixed("(0 0 0)")
    sides = {"ends": SYM, **({"rotor_AMI.*": "type cyclicAMI;"} if ami else {})}
    forces = " ".join(f"{p} {{ type forces; libs (forces); patches ({p}); rho rhoInf; rhoInf 1; CofR (0 0 0);"
                      " writeControl timeStep; writeInterval 1; }" for p in ("shaft", "outer"))
    app = "pimpleFoam" if ami else "simpleFoam"
    ref = "pRefCell 0; pRefValue 0;"
    return {
        "stl": {"domain.stl": annulus(1, 2, length, "outer", "shaft")}, "app": app, "nu": 1, "turbulence": LAMINAR,
        "md": {"domain": "domain.stl", "baseCellSize": 1 / n,
               "patchTypes": {"shaft": "wall", "outer": "wall", "ends": "symmetry"},
               "rotatingZones": [{"name": "rotor", "cylinder": {"point1": [0, 0, -0.1], "point2": [0, 0, length + 0.1],
                                                                "radius": 1.5},
                                  "surfaceLevel": 0, "volumeLevel": 0, "omega": 1.0, "ami": ami}],
               "addLayers": {"patches": ["shaft", "outer"], "nLayers": 3, "expansionRatio": 1.2,
                             "finalLayerThickness": 0.5}},
        "files": {
            "0/U": field("U", "(0 0 0)", shaft=wall, outer=NOSLIP, **sides),
            "0/p": field("p", 0, **{"(shaft|outer)": ZERO}, **sides),
            "system/controlDict": control(app, 6.28 if ami else 3000, forces, step=0.01 if ami else 1,
                                          write=628 if ami else 3000),
            "system/fvSchemes": schemes(f"div(phi,U) {'' if ami else 'bounded '}Gauss linear;",
                                        ddt="backward" if ami else "steadyState"),
            "system/fvSolution": foam("dictionary", "fvSolution", f"""
solvers
{{
    "(p|pFinal|pcorr.*)" {{ solver GAMG; smoother DICGaussSeidel; tolerance 1e-9; relTol 0.001; }}
    "U.*" {{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-11; relTol 0.001; }}
}}
PIMPLE {{ correctPhi yes; consistent yes; nOuterCorrectors 8; nCorrectors 1; nNonOrthogonalCorrectors 1; {ref} }}
{simple(1, "p 1e-6; U 1e-8;", ref)}
relaxationFactors {{ equations {{ "U.*" 0.9; }} }}""")}}


def sphere_re100(level=5):
    """uniform flow about a sphere, Re = 100"""
    U = "(1 0 0)"
    return {
        "stl": {"sphere.stl": {"sphere": sphere(0.5, 6)}}, "app": "simpleFoam", "nu": 0.01, "turbulence": LAMINAR,
        "md": {"externalFlow": {"box": {"min": [-15, -15, -15], "max": [25, 15, 15]}, "bodies": ["sphere.stl"],
                                "names": {"xmin": "inlet", "xmax": "outlet", "ymin": "far", "ymax": "far", "zmin": "far",
                                          "zmax": "far"}, "seed": [-5, 5, 5]},
               "baseCellSize": 1.0, "bufferLayers": 4, "surfaceRefinement": {"default": 0, "sphere": level},
               "refinementRegions": [box((-3, -3, -3), (10, 3, 3), 2), box((-1.5, -1.6, -1.6), (5, 1.6, 1.6), 3),
                                     box((-1, -1.1, -1.1), (2.6, 1.1, 1.1), level - 1)],
               "patchTypes": {"sphere": "wall", "far": "patch"},
               "addLayers": {"patches": ["sphere"], "nLayers": 4, "expansionRatio": 1.2, "finalLayerThickness": 0.3}},
        "files": {
            "0/U": field("U", U, inlet=fixed(U), outlet=f"type inletOutlet; inletValue uniform (0 0 0); value uniform {U};",
                         far="type slip;", sphere=NOSLIP),
            "0/p": field("p", 0, inlet=ZERO, outlet=fixed(0), far="type slip;", sphere=ZERO),
            "system/controlDict": control("simpleFoam", 4000, coefficients("sphere", 1, 1, 0.785398163)),
            "system/fvSchemes": schemes("div(phi,U) bounded Gauss linearUpwind grad(U);"),
            "system/fvSolution": solution(1e-12, 0.01, 1e-12, 0.05, simple(1, "p 1e-6; U 1e-7;"), "U 0.8;")}}


def cylinder_3d(n=40):
    """laminar flow about a cylinder across a square channel, Re = 20 (the benchmark DFG 3D-1Q)"""
    h, lo, hi, m = 0.41, -0.1, 0.51, 720
    a, b = ring(0.05, lo, m, (0.5, 0.2)), ring(0.05, hi, m, (0.5, 0.2))
    c0, c1 = np.tile([0.5, 0.2, lo], (m, 1)), np.tile([0.5, 0.2, hi], (m, 1))
    solid = np.concatenate([band(a, b), np.stack([c0, np.roll(a, -1, 0), a], 1), np.stack([c1, b, np.roll(b, -1, 0)], 1)])
    U = "(0.2 0 0)"
    inlet = ('type exprFixedValue; valueExpr "vector(16*0.45*pos().y()*pos().z()*(0.41-pos().y())*(0.41-pos().z())'
             f'/pow(0.41,4),0,0)"; value uniform {U};')
    return {
        "stl": {"cylinder.stl": {"cylinder": solid}}, "app": "simpleFoam", "nu": 0.001, "turbulence": LAMINAR,
        "md": {"externalFlow": {"box": {"min": [0, 0, 0], "max": [2.5, h, h]}, "bodies": ["cylinder.stl"],
                                "names": {"xmin": "inlet", "xmax": "outlet", "ymin": "channel", "ymax": "channel",
                                          "zmin": "channel", "zmax": "channel"}, "seed": [1.0, 0.2, 0.2]},
               "baseCellSize": 0.1 / n * 4, "surfaceRefinement": {"default": 0, "cylinder": 2},
               "refinementRegions": [box((0.35, 0.08, -0.1), (0.9, 0.32, 0.6), 1)],
               "patchTypes": {"cylinder": "wall", "channel": "wall"},
               "addLayers": {"patches": ["cylinder"], "nLayers": 4, "expansionRatio": 1.2, "finalLayerThickness": 0.5}},
        "files": {
            "0/U": field("U", U, inlet=inlet, outlet=f"type inletOutlet; inletValue uniform (0 0 0); value uniform {U};",
                         channel=NOSLIP, cylinder=NOSLIP),
            "0/p": field("p", 0, inlet=ZERO, outlet=fixed(0), channel=ZERO, cylinder=ZERO),
            "system/controlDict": control("simpleFoam", 4000, coefficients("cylinder", 0.2, 0.1, 0.041) + (
                " pr { type probes; libs (sampling); fields (p); probeLocations ((0.4499 0.2 0.205) (0.5501 0.2 0.205));"
                " fixedLocations true; interpolationScheme cellPoint; writeControl writeTime; }")),
            "system/fvSchemes": schemes("div(phi,U) bounded Gauss linear;"),
            "system/fvSolution": solution(1e-12, 0.01, 1e-12, 0.05, simple(1, "p 1e-6; U 1e-7;"), "U 0.8;")}}


def flat_plate(level=4):
    """turbulent boundary layer on a plate 2 m long, Re = 5 million per metre, Spalart-Allmaras to the wall"""
    x0, x1, y, w = -0.32, 2.0, 1.04, 0.08

    def side(a, b, z, flip):
        if flip:
            return quad((a, 0, z), (b, 0, z), (b, y, z), (a, y, z))
        return quad((a, 0, z), (a, y, z), (b, y, z), (b, 0, z))

    def floor(a, b):
        return quad((a, 0, 0), (b, 0, 0), (b, 0, w), (a, 0, w))

    def lid(a, b):
        return quad((a, y, 0), (a, y, w), (b, y, w), (b, y, 0))
    solids = {"inlet": quad((x0, 0, 0), (x0, 0, w), (x0, y, w), (x0, y, 0)),
              "outlet": quad((x1, 0, 0), (x1, y, 0), (x1, y, w), (x1, 0, w)), "top": lid(x0, 0) + lid(0, x1),
              "lead": floor(x0, 0), "plate": floor(0, x1),
              "sides": side(x0, 0, 0, False) + side(0, x1, 0, False) + side(x0, 0, w, True) + side(0, x1, w, True)}
    U, sym = "(1 0 0)", {"(lead|sides)": SYM}
    return {
        "stl": {"domain.stl": solids}, "app": "simpleFoam", "nu": 2e-7, "turbulence": SA,
        "md": {"domain": "domain.stl", "baseCellSize": 0.08, "surfaceRefinement": {"default": 0, "plate": level, "lead": level},
               "bufferLayers": 4, "patchTypes": {"inlet": "patch", "outlet": "patch", "top": "patch", "lead": "symmetry",
                                                 "plate": "wall", "sides": "symmetry"},
               "addLayers": {"patches": ["plate", "lead"], "nLayers": 37 if level == 3 else 34, "expansionRatio": 1.2,
                             "relativeSizes": False, "firstLayerThickness": 5e-6, "minThickness": 1e-6}},
        "files": {
            "0/U": field("U", U, inlet=fixed(U), plate=NOSLIP, **sym,
                         **{"(outlet|top)": f"type inletOutlet; inletValue uniform {U}; value uniform {U};"}),
            "0/p": field("p", 0, **{"(inlet|plate)": ZERO, "(outlet|top)": fixed(0)}, **sym),
            "0/nuTilda": field("nuTilda", 4e-5, inlet=fixed(6e-7), plate=fixed(0), **sym,
                               **{"(outlet|top)": "type inletOutlet; inletValue uniform 6e-7; value uniform 6e-7;"}),
            "0/nut": field("nut", 4.2e-8, plate=fixed(0), **sym,
                           **{"(inlet|outlet|top)": "type calculated; value uniform 4.2e-8;"}),
            "system/controlDict": control("simpleFoam", 8000, coefficients("plate", 1, 1, 0.08, every=20) + (
                " shear { type wallShearStress; libs (fieldFunctionObjects); patches (plate); writeControl onEnd; }")),
            "system/fvSchemes": schemes("div(phi,U) bounded Gauss linearUpwind grad(U);"
                                        " div(phi,nuTilda) bounded Gauss limitedLinear 1;"),
            "system/fvSolution": solution(1e-12, 0.02, 1e-13, 0.02, simple(0, "p 1e-6; U 1e-8; nuTilda 1e-7;"),
                                          "U 0.9; nuTilda 0.8;", others="U|nuTilda")}}


def airfoil(angle, cl=0.0, iterations=2000):
    """NACA 0012, Re = 6 million, Spalart-Allmaras.  The far field, 10 chords away, carries the velocity of
    a vortex of the lift coefficient cl"""
    w, r, first, ratio, level = 0.025, 10.0, 0.9e-6, 1.2, 4
    n_layers = int(round(np.log(1 + 0.6 * w / 2 ** level * (ratio - 1) / first) / np.log(ratio)))
    c, s = float(np.cos(np.radians(angle))), float(np.sin(np.radians(angle)))
    d2 = "(sqr(pos().x()-0.25)+sqr(pos().y()))"
    v = (f"vector({c}+{cl / 2}/(2*pi())*pos().y()/{d2}, {s}-{cl / 2}/(2*pi())*(pos().x()-0.25)/{d2}, 0)")
    U, sides = f"({c} {s} 0)", {"sides": SYM}

    def slab(a, b, lv):
        return box((*a, -w), (*b, 2 * w), lv)
    return {
        "stl": {"wing.stl": {"wing": naca0012(w)}}, "app": "simpleFoam", "nu": 1.6666666667e-7, "turbulence": SA,
        "md": {"externalFlow": {"box": {"min": [-r, -r, 0], "max": [r, r, w]}, "bodies": ["wing.stl"],
                                "names": {"xmin": "far", "xmax": "far", "ymin": "far", "ymax": "far", "zmin": "sides",
                                          "zmax": "sides"}, "seed": [-2, 0.3, w / 2]},
               "baseCellSize": w, "surfaceRefinement": {"default": 0, "wing": level},
               "refinementRegions": [slab((-0.25, -0.25), (1.6, 0.4), 1), slab((-0.08, -0.12), (1.25, 0.2), 2),
                                     slab((-0.03, -0.07), (0.12, 0.07), level + 1)],
               "bufferLayers": 3, "exactFeatureCut": False, "featureCaps": False,
               "patchTypes": {"wing": "wall", "sides": "symmetry", "far": "patch"},
               "addLayers": {"patches": ["wing"], "nLayers": n_layers, "expansionRatio": ratio, "relativeSizes": False,
                             "firstLayerThickness": first, "minThickness": 1e-7}},
        "files": {
            "0/U": field("U", U, wing=NOSLIP, far=f'type exprMixed; refValue uniform {U}; valueExpr "{v}";'
                         f' gradientExpr "vector(0,0,0)"; fractionExpr "(phi<0 ? 1 : 0)"; value uniform {U};', **sides),
            "0/p": field("p", 0, wing=ZERO, far=f'type exprMixed; valueExpr "0.5*(1-sqr(mag({v})))"; gradientExpr "0";'
                         ' fractionExpr "(phi<0 ? 0 : 1)"; value uniform 0;', **sides),
            "0/nuTilda": field("nuTilda", 5e-7, wing=fixed(0), **sides,
                               far="type inletOutlet; inletValue uniform 5e-7; value uniform 5e-7;"),
            "0/nut": field("nut", 3.5e-8, wing="type nutUSpaldingWallFunction; value uniform 0;", **sides,
                           far="type calculated; value uniform 3.5e-8;"),
            "system/controlDict": control("simpleFoam", iterations, coefficients(
                "wing", 1, 1, w, f"({c} {s} 0)", f"({-s} {c} 0)", every=10)),
            "system/fvSchemes": schemes(
                "div(phi,U) bounded Gauss linearUpwindV grad(U); div(phi,nuTilda) bounded Gauss linearUpwind grad(nuTilda);",
                grad="limited cellLimited Gauss linear 1; grad(U) $limited; grad(nuTilda) $limited;",
                laplacian="Gauss linear limited 0.5", sngrad="limited 0.5"),
            "system/fvSolution": solution(1e-11, 0.02, 1e-12, 0.02, simple(0, "p 1e-7; U 1e-8;"), "U 0.8; nuTilda 0.7;",
                                          others="U|nuTilda")}}


def turned(points):
    """points turned by 17 degrees about z and 10 about y, so that nothing lies along the grid"""
    return np.asarray(points, float) @ TURN.T


_A, _B = np.radians(17), np.radians(10)
TURN = np.array([[np.cos(_B), 0, np.sin(_B)], [0, 1, 0], [-np.sin(_B), 0, np.cos(_B)]]) @ np.array(
    [[np.cos(_A), -np.sin(_A), 0], [np.sin(_A), np.cos(_A), 0], [0, 0, 1]])


def pipe(length, n=720):
    """a pipe of diameter 1 along x from 0"""
    def at(x):
        r = ring(0.5, 0, n)
        return np.c_[np.full(n, x), r[:, 0], r[:, 1]]
    a, b = at(0.0), at(length)
    ca, cb = np.tile([0.0, 0, 0], (n, 1)), np.tile([length, 0, 0], (n, 1))
    return {"low": np.stack([ca, np.roll(a, -1, 0), a], 1), "high": np.stack([cb, b, np.roll(b, -1, 0)], 1), "wall": band(a, b)}


def diffusion(kind, n):
    """diffusion with a known solution in a ball of diameter 1, cells of size 1 / n.  kind:
    uniform, levels (half of the ball one level finer), layers (3 at the wall): 1 - 4 r^2, which is 0 on the wall
    varying: exp(2 sqrt(2) x) cos(2 y) cos(2 z), which varies along the wall
    block: that in a sheared block made by OpenFOAM's blockMesh, not by cutmesh, to compare with
    (least-squares gradients: on cut cells those of Gauss linear lose some of the order)"""
    md = {"domain": "ball.stl", "baseCellSize": 1 / n, "patchTypes": {"wall": "wall"}}
    if kind == "levels":
        md.update(refinementRegions=[box((0.03, -1, -1), (1, 1, 1), 1)], bufferLayers=1)
    if kind == "layers":
        md["addLayers"] = {"patches": ["wall"], "nLayers": 3, "expansionRatio": 1.2, "finalLayerThickness": 0.3}
    varies = kind in ("varying", "block")
    exact = "exp(2*sqrt(2.0)*pos().x())*cos(2*pos().y())*cos(2*pos().z())"
    files = {
        "0/T": field("T", 0, wall=f'type exprFixedValue; valueExpr "{exact}"; value uniform 0;' if varies else fixed(0)),
        "system/controlDict": control("laplacianFoam", 1, ""), "system/fvSchemes": schemes("", gradient="leastSquares"),
        "system/fvSolution": solution(1e-14, 1e-5, 1e-14, 0.01, simple(40, ""), "", p="T")}
    if not varies:
        files["constant/fvOptions"] = foam("dictionary", "fvOptions", "drive { type scalarSemiImplicitSource; selectionMode all;"
                                           " volumeMode specific; injectionRateSuSp { T (24 0); } }")
    if kind == "block":
        md = None
        files["system/blockMeshDict"] = foam("dictionary", "blockMeshDict", f"""
vertices ((-0.5 -0.5 -0.5) (0.5 -0.5 -0.5) (0.8 0.5 -0.5) (-0.2 0.5 -0.5)
          (-0.5 -0.5 0.5) (0.5 -0.5 0.5) (0.8 0.5 0.5) (-0.2 0.5 0.5));
blocks (hex (0 1 2 3 4 5 6 7) ({n} {n} {n}) simpleGrading (1 1 1));
defaultPatch {{ name wall; type wall; }}""")
    return {"stl": {} if md is None else {"ball.stl": {"wall": sphere(0.5, 7)}}, "app": "laplacianFoam", "nu": 1,
            "turbulence": LAMINAR, "md": md, "transport": "DT DT [0 2 -1 0 0 0 0] 1;", "files": files,
            "before": "blockMesh" if md is None else None}


def laminar_pipe(kind, n):
    """fully developed laminar flow through a pipe turned against the grid (diameter 1, length 2, mean speed 1, Re = 10).
    kind: uniform cells of size 1 / n, or 3 layers at the wall (layers)"""
    md = {"domain": "pipe.stl", "baseCellSize": 1 / n, "patchTypes": {"low": "patch", "high": "patch", "wall": "wall"}}
    if kind == "layers":
        md["addLayers"] = {"patches": ["wall"], "nLayers": 3, "expansionRatio": 1.2, "finalLayerThickness": 0.3}
    a = [float(x) for x in TURN[:, 0]]
    along = f"(pos().x()*({a[0]})+pos().y()*({a[1]})+pos().z()*({a[2]}))"
    inlet = f'type exprFixedValue; valueExpr "vector({a[0]},{a[1]},{a[2]})*2*(1-4*(magSqr(pos())-sqr({along})))"; value uniform (0 0 0);'
    return {
        "stl": {"pipe.stl": {k: turned(v) for k, v in pipe(2.0).items()}}, "app": "simpleFoam", "nu": 0.1, "turbulence": LAMINAR, "md": md,
        "files": {
            "0/U": field("U", f"({a[0]} {a[1]} {a[2]})", low=inlet, high=ZERO, wall=NOSLIP),
            "0/p": field("p", 0, low=ZERO, high=fixed(0), wall=ZERO),
            "system/controlDict": control("simpleFoam", 4000, "pin { type surfaceFieldValue; libs (fieldFunctionObjects); regionType patch;"
                                          " name low; operation areaAverage; fields (p); writeFields no; writeControl writeTime; }"),
            "system/fvSchemes": schemes("div(phi,U) bounded Gauss linear;", gradient="leastSquares"),
            "system/fvSolution": solution(1e-13, 0.001, 1e-14, 0.01, simple(1, "p 1e-8; U 1e-9;"), "U 0.9;")}}


def turbulent_pipe(model, first, n=32):
    """fully developed turbulent flow through a smooth pipe with wall functions, Re = 100,000: a periodic piece one
    diameter long.  first: the thickness of the layer at the wall in diameters"""
    k, l = 0.005, 0.07                                        # (to start with)
    eps, omega = 0.09 ** 0.75 * k ** 1.5 / l, k ** 0.5 / (0.09 ** 0.25 * l)
    second = {"kEpsilon": ("epsilon", eps, "[0 2 -3 0 0 0 0]", "epsilonWallFunction"),
              "kOmegaSST": ("omega", omega, "[0 0 -1 0 0 0 0]", "omegaWallFunction")}[model]
    ref = "pRefCell 0; pRefValue 0;"
    DIM.update({"k": "[0 2 -2 0 0 0 0]", second[0]: second[2]})
    ends = {"(low|high)_c": "type cyclic;"}
    return {
        "stl": {"pipe.stl": pipe(1.0)}, "app": "simpleFoam", "nu": 1e-5,
        "turbulence": f"simulationType RAS; RAS {{ RASModel {model}; turbulence on; printCoeffs on; }}",
        "md": {"domain": "pipe.stl", "baseCellSize": 1 / n, "patchTypes": {"low": "patch", "high": "patch", "wall": "wall"},
               "addLayers": {"patches": ["wall"], "nLayers": 2 if first < 0.03 else 1, "expansionRatio": 1.2, "relativeSizes": False,
                             "firstLayerThickness": first}},
        "before": "createPatch -overwrite", "files": {
            "system/createPatchDict": foam("dictionary", "createPatchDict", "pointSync false;\npatches\n(\n" + "\n".join(
                f"    {{ name {a}_c; patchInfo {{ type cyclic; neighbourPatch {b}_c; transform translational; separationVector ({s} 0 0); }}"
                f" constructFrom patches; patches ({a}); }}" for a, b, s in (("low", "high", 1), ("high", "low", -1))) + "\n);"),
            "constant/fvOptions": foam("dictionary", "fvOptions", "drive { type meanVelocityForce; active yes; selectionMode all;"
                                       " fields (U); Ubar (1 0 0); }"),
            "0/U": field("U", "(1 0 0)", wall=NOSLIP, **ends), "0/p": field("p", 0, wall=ZERO, **ends),
            "0/k": field("k", k, wall=f"type kqRWallFunction; value uniform {k};", **ends),
            f"0/{second[0]}": field(second[0], second[1], wall=f"type {second[3]}; value uniform {second[1]};", **ends),
            "0/nut": field("nut", 1e-3, wall="type nutkWallFunction; value uniform 0;", **ends),
            "system/controlDict": control("simpleFoam", 6000, "yp { type yPlus; libs (fieldFunctionObjects); writeControl onEnd; }"
                                          " shear { type wallShearStress; libs (fieldFunctionObjects); patches (wall); writeControl onEnd; }"),
            "system/fvSchemes": schemes(f"div(phi,U) bounded Gauss linearUpwind grad(U); div(phi,k) bounded Gauss limitedLinear 1;"
                                        f" div(phi,{second[0]}) bounded Gauss limitedLinear 1;"),
            "system/fvSolution": solution(1e-10, 0.01, 1e-11, 0.01, simple(1, f"p 1e-6; U 1e-7; k 1e-7; {second[0]} 1e-7;", ref),
                                          f"U 0.8; k 0.7; {second[0]} 0.7;", others=f"U|k|{second[0]}")}}


def turbulent_wedge(model, first, n=32):
    """turbulent_pipe on a wedge of 5 degrees made by OpenFOAM's blockMesh, not by cutmesh, with the same thicknesses at
    the wall, to compare with"""
    c = turbulent_pipe(model, first, n)
    files = c["files"]
    del files["system/createPatchDict"]
    rows = [(1.2 * first, 1), (first, 1)] if first < 0.03 else [(first, 1)]                # (thickness, cells)
    core = 0.5 - sum(t for t, _ in rows)
    rows.insert(0, (core, round(core * n)))
    total = sum(k for _, k in rows)
    y, z = 0.5 * np.cos(np.radians(2.5)), 0.5 * np.sin(np.radians(2.5))
    files["system/blockMeshDict"] = foam("dictionary", "blockMeshDict", f"""
vertices ((0 0 0) (1 0 0) (1 {y} {-z}) (0 {y} {-z}) (1 {y} {z}) (0 {y} {z}));
blocks (hex (0 1 2 3 0 1 4 5) (4 {total} 1) simpleGrading (1 ({" ".join(f"({t / 0.5} {k / total} 1)" for t, k in rows)}) 1));
boundary
(
    low_c {{ type cyclic; neighbourPatch high_c; faces ((0 5 3 0)); }}
    high_c {{ type cyclic; neighbourPatch low_c; faces ((1 2 4 1)); }}
    wall {{ type wall; faces ((3 5 4 2)); }}
    front {{ type wedge; faces ((0 3 2 1)); }}
    back {{ type wedge; faces ((0 1 4 5)); }}
);""")
    for f in [f for f in files if f.startswith("0/")]:
        files[f] = files[f].replace("boundaryField\n{", 'boundaryField\n{\n    "(front|back)" { type wedge; }', 1)
    return dict(c, stl={}, md=None, before="blockMesh")


def annulus_gap(halvings):
    """fully developed laminar flow between eccentric cylinders (radii 0.8 and 1, axes 0.18 apart), solved as
    diffusion with a source of 1.  The gap is 0.02 at its narrowest: 3, 6 or 13 cells of
    0.00625 m, halved once or twice"""
    length = 0.00625
    outer, inner = ring(1, 0), ring(0.8, 0, centre=(0.18, 0))
    up = np.array([0, 0, length])
    solids = {"walls": band(outer, outer + up), "core": band(inner + up, inner),
              "ends": np.concatenate([band(inner, outer), band(outer + up, inner + up)])}
    return {
        "stl": {"domain.stl": solids}, "app": "laplacianFoam", "nu": 1, "turbulence": LAMINAR,
        "transport": "DT DT [0 2 -1 0 0 0 0] 1;",
        "md": {"domain": "domain.stl", "baseCellSize": length / 2 ** halvings, "fillThinWalls": 0, "thinCutCells": 0, "patchTypes": {"ends": "patch", "walls": "wall", "core": "wall"}},
        "files": {
            "constant/fvOptions": foam("dictionary", "fvOptions", "drive { type scalarSemiImplicitSource; selectionMode all;"
                                       " volumeMode specific; injectionRateSuSp { T (1 0); } }"),
            "0/T": field("T", 0, ends=ZERO, **{"(walls|core)": fixed(0)}),
            "system/controlDict": control("laplacianFoam", 1, ""), "system/fvSchemes": schemes(""),
            "system/fvSolution": solution(1e-14, 1e-4, 1e-14, 0.01, simple(20, ""), "", p="T")}}


def _with(f, *a):
    return lambda: f(*a)


CASES = {
    "thin_wall": thin_wall, "thin_wall_coarse": lambda: thin_wall(32),
    "layers": layers, "layers_coarse": lambda: layers(16),
    "rotor_mrf": lambda: rotor(False), "rotor_ami": lambda: rotor(True),
    "sphere": sphere_re100, "cylinder_3d": cylinder_3d,
    "plate": flat_plate, "plate_coarse": lambda: flat_plate(3),
    "airfoil_0": lambda: airfoil(0, iterations=1200), "airfoil_10": lambda: airfoil(10, cl=1.07),
    **{f"diffusion_{k}_{n}": _with(diffusion, k, n) for k in ("uniform", "levels", "layers", "varying", "block")
       for n in (8, 16, 32, 64)},
    **{f"laminar_pipe_{k}_{n}": _with(laminar_pipe, k, n) for k in ("uniform", "layers") for n in (8, 16, 32, 64)},
    **{f"turbulent_{k}_{m}_{i}": _with(c, m, f) for k, c in (("pipe", turbulent_pipe), ("wedge", turbulent_wedge))
       for m in ("kEpsilon", "kOmegaSST") for i, f in ((1, 0.016), (2, 0.024), (3, 0.036))},
    **{f"annulus_{a}": _with(annulus_gap, lv) for lv, a in enumerate((3, 6, 13))},
}

ALLRUN = """#!/bin/bash
# OpenFOAM v2606 (openfoam.com): load its environment first
cd "${{0%/*}}" || exit 1
set -e
{before}checkMesh > log.checkMesh 2>&1 || true
{solve}
postProcess -func writeCellCentres -latestTime > log.writeCellCentres 2>&1
rm -rf processor*
echo "done: time $(foamListTimes -latestTime | tail -1)"
"""


PARALLEL = """decomposePar -force > log.decomposePar 2>&1
mpirun -np {np} {app} -parallel > log.{app} 2>&1
reconstructPar -latestTime > log.reconstructPar 2>&1"""


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(text)


def write_case(name, out, processes=4):
    """the files of the case NAME in the folder out, all but the mesh -> its meshDict (None: blockMesh makes the mesh)"""
    c = CASES[name]()
    os.makedirs(out, exist_ok=True)
    for f, solids in c["stl"].items():
        write_stl_ascii(os.path.join(out, f), [(k, np.asarray(v, float)) for k, v in solids.items()])
    if c["md"] is not None:
        write(os.path.join(out, "meshDict.json"), json.dumps(dict(c["md"], writeFormat="ascii", case="."), indent=1) + "\n")
    write(os.path.join(out, "case.json"), json.dumps({"name": name}) + "\n")
    files = dict(c["files"])
    files["constant/transportProperties"] = foam("dictionary", "transportProperties", f"transportModel Newtonian; nu {c['nu']};"
                                                 f" {c.get('transport', '')}")
    files["constant/turbulenceProperties"] = foam("dictionary", "turbulenceProperties", c["turbulence"])
    files["system/decomposeParDict"] = foam("dictionary", "decomposeParDict", f"numberOfSubdomains {processes}; method scotch;")
    for f, text in files.items():
        write(os.path.join(out, f), text)
    before = f"{c['before']} > log.{c['before'].split()[0]} 2>&1\n" if c.get("before") else ""
    solve = PARALLEL.format(np=processes, app=c["app"]) if processes > 1 else f"{c['app']} > log.{c['app']} 2>&1"
    write(os.path.join(out, "Allrun"), ALLRUN.format(before=before, solve=solve))
    os.chmod(os.path.join(out, "Allrun"), 0o755)
    return os.path.join(out, "meshDict.json") if c["md"] is not None else None


def make(name, out, processes=4, log=print):
    """the case NAME in the folder out -> the cutmesh.Result of its mesh (None: blockMesh makes it)"""
    md = write_case(name, out, processes)
    return cutmesh.mesh(md, log=log) if md else None


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("name", nargs="?", choices=list(CASES), metavar="NAME")
    ap.add_argument("--list", action="store_true", help="list the cases")
    ap.add_argument("--out", help="the folder of the case (default: runs/NAME)")
    ap.add_argument("--np", type=int, default=4, help="processes of the solver (default 4)")
    a = ap.parse_args()
    if a.list or not a.name:
        print("\n".join(CASES))
        return 0
    out = a.out or os.path.join("runs", a.name)
    r = make(a.name, out, a.np)
    if r is None:
        print(f"{a.name}: in {out}; run {out}/Allrun, which makes the mesh too")
        return 0
    if not r.ok:
        print(r.error, file=sys.stderr)
        return r.exit_code
    print(f"{a.name}: {r.report['mesh']['cells']} cells in {out}; then run {out}/Allrun and python check_case.py {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
