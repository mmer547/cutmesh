"""Dent where a body meets a face on a grid plane: a cylinder through a channel
(DFG 2D-1 shape), thickness nz cells.  Reports how far the cylinder wall leaves the circle.

python repro.py [h_frac=20] [nz=1] [nLayers=0] [extra json]
"""
import json
import os
import sys
import tempfile

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
from cutmesh.geometry import write_stl_ascii          # noqa: E402
from cutmesh.mesher import load_config, generate      # noqa: E402
from cutmesh import quality                           # noqa: E402

D = 0.1
R = D / 2
C = np.array([0.2, 0.2])
LX, LY = 2.2, 0.41


def channel_stl(path, T, n=192):
    """box [0,LX]x[0,LY]x[0,T] minus the cylinder (center C, radius R); fluid inside,
    normals outward from the fluid"""
    corners = np.array([[LX, LY], [0, LY], [0, 0], [LX, 0]])
    ca = np.sort(np.mod(np.arctan2(corners[:, 1] - C[1], corners[:, 0] - C[0]), 2 * np.pi))
    t = np.sort(np.concatenate([np.linspace(0, 2 * np.pi, n + 1)[:-1], ca]))
    circ = C + R * np.stack([np.cos(t), np.sin(t)], 1)
    d = np.stack([np.cos(t), np.sin(t)], 1)
    # ray from C to the box boundary
    with np.errstate(divide="ignore"):
        sx = np.where(d[:, 0] > 0, (LX - C[0]) / d[:, 0], np.where(d[:, 0] < 0, -C[0] / d[:, 0], np.inf))
        sy = np.where(d[:, 1] > 0, (LY - C[1]) / d[:, 1], np.where(d[:, 1] < 0, -C[1] / d[:, 1], np.inf))
    box = C + np.minimum(sx, sy)[:, None] * d
    m = len(t)
    front, back, cyl, walls = [], [], [], []
    for i in range(m):
        j = (i + 1) % m
        a, b, A, B = circ[i], circ[j], box[i], box[j]
        # z = 0 face, normal -z: (a, A, B), (a, B, b) wound clockwise seen from +z
        back += [[[*a, 0], [*B, 0], [*A, 0]], [[*a, 0], [*b, 0], [*B, 0]]]
        front += [[[*a, T], [*A, T], [*B, T]], [[*a, T], [*B, T], [*b, T]]]
        # cylinder wall, normal toward the axis
        cyl += [[[*a, 0], [*a, T], [*b, T]], [[*a, 0], [*b, T], [*b, 0]]]
        if not np.allclose(A, B):
            walls += [[[*A, 0], [*B, 0], [*B, T]], [[*A, 0], [*B, T], [*A, T]]]
    write_stl_ascii(path, [("front", np.array(front)), ("back", np.array(back)),
                           ("cylinder", np.array(cyl)), ("walls", np.array(walls))])


def wall_error(M, name="cylinder"):
    P = np.asarray(M["points"])
    nf, fv = M["faces"]
    fptr = np.concatenate([[0], np.cumsum(nf)])
    p = next(p for p in M["patches"] if p["name"] == name)
    fs = range(p["startFace"], p["startFace"] + p["nFaces"])
    verts = np.unique(np.concatenate([fv[fptr[f]:fptr[f + 1]] for f in fs]))
    cen = np.array([P[fv[fptr[f]:fptr[f + 1]]].mean(0) for f in fs])
    rv = np.hypot(P[verts, 0] - C[0], P[verts, 1] - C[1]) - R
    rc = np.hypot(cen[:, 0] - C[0], cen[:, 1] - C[1]) - R
    return rv, rc


def run(hfrac=20, nz=1, nl=0, extra=None, log=None):
    h = D / hfrac
    with tempfile.TemporaryDirectory() as d:
        channel_stl(os.path.join(d, "s.stl"), nz * h)
        md = {"domain": "s.stl", "baseCellSize": h, "surfaceRefinement": {"default": 0},
              "featureLevel": 0, "fillThinGaps": 0, "fillThinWalls": 0, "thinCutCells": 0}
        if nl:
            md["addLayers"] = {"nLayers": nl, "patches": ["cylinder"]}
        md.update(extra or {})
        with open(os.path.join(d, "m.json"), "w") as f:
            json.dump(md, f)
        cfg = load_config(os.path.join(d, "m.json"))
        M = generate(cfg, log=log or (lambda s: None))
        if nl:
            from cutmesh.layers import add_layers
            M = add_layers(M, md["addLayers"], log=log or (lambda s: None))
    return M, h


if __name__ == "__main__":
    a = sys.argv[1:]
    hfrac = int(a[0]) if len(a) > 0 else 20
    nz = int(a[1]) if len(a) > 1 else 1
    nl = int(a[2]) if len(a) > 2 else 0
    extra = json.loads(a[3]) if len(a) > 3 else None
    M, h = run(hfrac, nz, nl, extra, log=print if os.environ.get("V") else None)
    rv, rc = wall_error(M)
    q = quality.check(M["points"], M["faces"], M["owner"], M["neighbour"], log=lambda s: None)
    print(f"D/{hfrac} nz={nz} layers={nl}: wall verts r-R max {rv.max()/h:+.3f}h min {rv.min()/h:+.3f}h,"
          f" face centers |r-R| max {np.abs(rc).max()/h:.3f}h;"
          f" nonOrtho {q['maxNonOrth']:.1f} skew {q['maxSkewness']:.2f} neg {q['nNegVol']}")
