"""The cases of the V&V tests (issue #181): what each one is, its surface and its meshDict.

sphere_n16_s025: D/h = 16, the sphere moved by 0.25 h along x in a fixed box.
pipe_n12_a15:    D/h = 12, the axis of the pipe at 15 degrees to x in the xy plane.
"""
import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(HERE, "criteria.json"), encoding="utf-8") as _f:
    CRITERIA = json.load(_f)

SPHERE_D = 0.1
BOX = 0.2                       # the box is [0, BOX]^3, the sphere at its centre plus the shift
SPHERE_BASE = SPHERE_D / 16     # the same base cells at every D/h: the surface level makes h
SPHERE_DIVISIONS = 7            # 327680 triangles: the volume is 0.0034 % under the sphere's

PIPE_D = 0.01
PIPE_L = 20 * PIPE_D
PIPE_SEGMENTS = 512
PIPE_LEVEL = 2                  # the level of the cells in the pipe
SECTIONS = (5 * PIPE_D, 15 * PIPE_D)
RHO, NU, SPEED = 1000.0, 1e-6, 0.01
PRESSURE_DROP = 32 * RHO * NU * SPEED * (SECTIONS[1] - SECTIONS[0]) / PIPE_D ** 2       # 0.32 Pa


def sphere_case(n, shift):
    return {"name": f"sphere_n{n}_s{round(shift * 100):03d}", "kind": "sphere", "n": n, "shift": shift,
            "divisions": SPHERE_DIVISIONS}


def pipe_case(n, angle, segments=PIPE_SEGMENTS, mesher="cutmesh"):
    extra = ("_block" if mesher == "blockMesh" else "") + (f"_stl{segments}" if segments != PIPE_SEGMENTS else "")
    return {"name": f"pipe_n{n}_a{angle:02d}{extra}", "kind": "pipe", "n": n, "angle": angle, "segments": segments,
            "mesher": mesher}


SPHERES = [sphere_case(n, s) for n in (16, 32, 64) for s in (0.0, 0.25, 0.5, 0.75)]
PIPES = [pipe_case(n, a) for n in (12, 24, 48) for a in (0, 15, 45)]
SETS = {"full": SPHERES + PIPES,
        "pr": [c for c in SPHERES if c["n"] == 16] + [c for c in PIPES if c["n"] == 12 and c["angle"] in (0, 45)]}
# to find the cause of an anomaly: the structured mesh has no cut cells, the finer STL less of a polygon
DIAGNOSTICS = ([pipe_case(n, 0, mesher="blockMesh") for n in (12, 24, 48)]
               + [pipe_case(n, a, segments=2 * PIPE_SEGMENTS) for n in (12, 24, 48) for a in (0, 15, 45)]
               + [dict(c, divisions=SPHERE_DIVISIONS + 1, name=c["name"] + "_stl8") for c in SPHERES])
ALL = {c["name"]: c for c in SETS["full"] + DIAGNOSTICS}


# ------------------------------------------------------------------ surfaces
def unit_sphere(divisions):
    """an icosahedron, each triangle divided in four, the points put on the sphere: (T, 3, 3)"""
    g = (1 + 5 ** 0.5) / 2
    v = np.array([(-1, g, 0), (1, g, 0), (-1, -g, 0), (1, -g, 0), (0, -1, g), (0, 1, g), (0, -1, -g), (0, 1, -g),
                  (g, 0, -1), (g, 0, 1), (-g, 0, -1), (-g, 0, 1)], float)
    f = [(0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11), (1, 5, 9), (5, 11, 4), (11, 10, 2), (10, 7, 6),
         (7, 1, 8), (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9), (4, 9, 5), (2, 4, 11), (6, 2, 10),
         (8, 6, 7), (9, 8, 1)]

    def unit(x):
        return x / np.linalg.norm(x, axis=-1, keepdims=True)
    t = unit(v)[np.array(f)]
    for _ in range(divisions):
        a, b, c = t[:, 0], t[:, 1], t[:, 2]
        ab, bc, ca = unit(a + b), unit(b + c), unit(c + a)
        t = np.concatenate([np.stack(q, 1) for q in ((a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca))])
    return t


def axes(angle):
    """the axis of the pipe and two directions across it (rows), the axis turned by angle degrees about z"""
    c, s = math.cos(math.radians(angle)), math.sin(math.radians(angle))
    return np.array([[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]])


def pipe_surface(angle, segments):
    """a pipe from the origin along axes(angle)[0]: {solid: (T, 3, 3)}, normals out of the fluid"""
    t = 2 * np.pi * np.arange(segments) / segments
    ring = np.c_[np.zeros(segments), PIPE_D / 2 * np.cos(t), PIPE_D / 2 * np.sin(t)]
    a, b = ring, ring + [PIPE_L, 0, 0]
    a2, b2 = np.roll(a, -1, 0), np.roll(b, -1, 0)
    ca, cb = np.zeros((segments, 3)), np.tile([PIPE_L, 0.0, 0.0], (segments, 1))
    solids = {"inlet": np.stack([ca, a2, a], 1), "outlet": np.stack([cb, b, b2], 1),
              "wall": np.concatenate([np.stack([a, a2, b2], 1), np.stack([a, b2, b], 1)])}
    return {k: v @ axes(angle) for k, v in solids.items()}


def surface(case):
    if case["kind"] == "sphere":
        h = SPHERE_D / case["n"]
        return {"sphere": unit_sphere(case["divisions"]) * (SPHERE_D / 2) + sphere_centre(case, h)}
    return pipe_surface(case["angle"], case["segments"])


def sphere_centre(case, h=None):
    h = SPHERE_D / case["n"] if h is None else h
    return np.array([BOX / 2 + case["shift"] * h, BOX / 2, BOX / 2])


def write_stl(path, solids):
    """ASCII with every digit of the coordinates: a binary STL rounds them to single precision"""
    with open(path, "w", encoding="ascii", newline="\n") as f:
        for name, tris in solids.items():
            f.write(f"solid {name}\n")
            for t in tris.tolist():
                f.write("facet normal 0 0 0\nouter loop\n" + "".join("vertex %r %r %r\n" % tuple(p) for p in t)
                        + "endloop\nendfacet\n")
            f.write(f"endsolid {name}\n")


def read_stl_triangles(path):
    """the triangles of an STL of write_stl, read back from the file (not with cutmesh)"""
    with open(path, encoding="ascii") as f:
        v = [line[7:] for line in f if line.startswith("vertex ")]
    return np.array(" ".join(v).split(), float).reshape(-1, 3, 3)


def triangles_volume(t):
    t = t - t.reshape(-1, 3).mean(0)
    return float(np.einsum("ij,ij->", t[:, 0], np.cross(t[:, 1], t[:, 2])) / 6)


# ------------------------------------------------------------------ meshDict
def mesh_dict(case):
    """the settings of a case: no layers, no automatic refinement, and the quality limits written out"""
    md = {"writeFormat": "ascii", "addLayers": None, "autoGapRefinement": None, "gapRefinement": None,
          "curvatureRefinement": [], "checkLeaks": "error", "strictInput": True,
          "meshQuality": dict(CRITERIA["mesh"], onViolation="error")}
    if case["kind"] == "sphere":
        level = round(math.log2(case["n"] * SPHERE_BASE / SPHERE_D))
        md.update(externalFlow={"box": {"min": [0, 0, 0], "max": [BOX] * 3}, "bodies": ["surface.stl"]},
                  baseCellSize=SPHERE_BASE, surfaceRefinement={"default": 0, "sphere": level}, featureLevel=0,
                  patchTypes={"sphere": "wall"})
    else:
        # cells of h everywhere in the pipe (a cylinder 1.2 D wide around it); four times as large outside, in the box
        # around the turned pipe: with h there too the pressure drop changes by 0.05 % at D/h = 12 and 0.003 % at 24, and 45 degrees at D/h = 48 takes over 14 GB
        axis, out = axes(case["angle"])[0], PIPE_D / 10
        region = {"point1": (-out * axis).tolist(), "point2": ((PIPE_L + out) * axis).tolist(), "radius": 0.6 * PIPE_D}
        md.update(domain="surface.stl", baseCellSize=2 ** PIPE_LEVEL * PIPE_D / case["n"], featureLevel=PIPE_LEVEL,
                  surfaceRefinement={"default": PIPE_LEVEL}, refinementRegions=[{"cylinder": region, "level": PIPE_LEVEL}],
                  patchTypes={"inlet": "patch", "outlet": "patch", "wall": "wall"})
    return md
