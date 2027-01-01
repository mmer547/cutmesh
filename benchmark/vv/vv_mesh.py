"""Checks of a written polyMesh that do not use cutmesh: its own reader (ASCII), volumes, closedness, connection and boundary."""
import os
import re

import numpy as np


def _body(path):
    """(number of entries, the text between the outer parentheses) of a list file"""
    with open(path, "rb") as f:
        b = f.read()
    if not re.search(rb"format\s+ascii", b[:2000]):
        raise ValueError(f"{path}: not ASCII")
    m = re.compile(rb"\n\s*(\d+)\s*\n\(").search(b, b.index(b"}"))
    return int(m.group(1)), b[m.end():b.rindex(b")")]


def _numbers(b, dtype):
    return np.array(b.translate(bytes.maketrans(b"()", b"  ")).split(), dtype)


def read(case):
    """points, faces (flat: nodes, start), owner, neighbour and patches [(name, type, start, n)]"""
    d = os.path.join(case, "constant", "polyMesh")
    n, b = _body(os.path.join(d, "points"))
    points = _numbers(b, float).reshape(-1, 3)
    if len(points) != n:
        raise ValueError("points: the count is wrong")
    n, b = _body(os.path.join(d, "faces"))
    size = np.array(re.findall(rb"(\d+)\(", b), np.int64)
    flat = _numbers(b, np.int64)
    if len(size) != n or len(flat) != n + size.sum():
        raise ValueError("faces: the count is wrong")
    head = np.cumsum(np.r_[0, size[:-1] + 1])
    nodes = np.delete(flat, head)
    lists = {}
    for f in ("owner", "neighbour"):
        n, b = _body(os.path.join(d, f))
        lists[f] = _numbers(b, np.int64)
        if len(lists[f]) != n:
            raise ValueError(f"{f}: the count is wrong")
    with open(os.path.join(d, "boundary"), encoding="utf-8") as f:
        t = f.read()
    patches = []
    for m in re.finditer(r"([\w.\-]+)\s*\{([^}]*)\}", t[t.index("}") + 1:]):
        v = dict(re.findall(r"(\w+)\s+([^;]+);", m.group(2)))
        patches.append((m.group(1), v["type"].strip(), int(v["startFace"]), int(v["nFaces"])))
    return {"points": points, "nodes": nodes, "start": np.r_[0, np.cumsum(size)], "patches": patches, **lists}


def fan(m):
    """the triangles of every face, from the mean of its points to its edges: face, a, b, c"""
    size = np.diff(m["start"])
    face = np.repeat(np.arange(len(size)), size)
    nxt = np.arange(len(m["nodes"])) + 1
    nxt[m["start"][1:] - 1] = m["start"][:-1]
    p = m["points"][m["nodes"]]
    mid = np.stack([np.bincount(face, p[:, k], len(size)) for k in range(3)], 1) / size[:, None]
    return face, mid[face], p, m["points"][m["nodes"][nxt]], m["nodes"], m["nodes"][nxt]


def _sum(index, v, n):
    return np.stack([np.bincount(index, v[:, k], n) for k in range(3)], 1)


def measure(m):
    """geometry and topology of a mesh of read() -> (figures, list of what is wrong, per face: centre and area vector)"""
    own, nei = m["owner"], m["neighbour"]
    nf, ni = len(own), len(nei)
    nc = int(max(own.max(), nei.max() if ni else 0)) + 1
    face, a, b, c, n0, n1 = fan(m)
    s = np.cross(b - a, c - a) / 2
    area = np.linalg.norm(s, axis=1)
    sf = _sum(face, s, nf)
    cf = _sum(face, (a + b + c) / 3 * area[:, None], nf) / np.maximum(np.bincount(face, area, nf), 1e-300)[:, None]
    # divergence theorem on the triangles: the signed volumes of the tetrahedra from a middle point
    o = m["points"].mean(0)
    v = np.bincount(face, np.einsum("ij,ij->i", a - o, s) / 3, nf)
    vol = np.bincount(own, v, nc) - np.bincount(nei, v[:ni], nc)
    net = _sum(own, sf, nc) - _sum(nei, sf[:ni], nc)
    mag = np.linalg.norm(sf, axis=1)
    total = np.bincount(own, mag, nc) + np.bincount(nei, mag[:ni], nc)
    closedness = np.linalg.norm(net, axis=1) / total
    bad = []

    def need(ok, text):
        if not ok:
            bad.append(text)
    need(ni < nf and np.all(own[:ni] < nei), "an internal face has owner >= neighbour")
    # (two faces may join the same two cells: cells merged or cut can meet in faces that are not in one plane)
    key = own[:ni] * nc + nei
    need(np.all(np.diff(key) >= 0), "the internal faces are not in upper-triangular order")
    need(len(np.unique(np.r_[own, nei])) == nc, "a cell has no faces")
    need(m["nodes"].min() >= 0 and len(np.unique(m["nodes"])) == len(m["points"]), "a point is not used by any face")
    need(np.all(np.isfinite(m["points"])), "a coordinate is not finite")
    need(vol.min() > 0, f"{int((vol <= 0).sum())} cells of volume <= 0")
    need(closedness.max() < 1e-6, f"{int((closedness >= 1e-6).sum())} open cells")
    at = ni
    for name, _, start, n in m["patches"]:
        need(start == at, f"patch {name} does not start where the one before it ends")
        need(n > 0, f"patch {name} has no faces")
        at = start + n
    need(at == nf, "the patches do not cover the boundary faces")
    regions = count_regions(nc, own[:ni], nei)
    need(regions == 1, f"{regions} separate regions of cells")
    # the boundary is a closed surface: each of its edges belongs to two (or a pair number of) faces, run both ways
    on = face >= ni
    e0, e1 = n0[on], n1[on]
    np_ = len(m["points"])
    fwd, bwd = np.sort(e0 * np_ + e1), np.sort(e1 * np_ + e0)
    need(np.array_equal(fwd, bwd), "the boundary faces do not make a closed surface")
    return ({"cells": nc, "faces": nf, "points": np_, "volume": float(v[ni:].sum()), "volume_of_cells": float(vol.sum()),
             "min_cell_volume": float(vol.min()), "closedness": float(closedness.max()), "regions": regions},
            bad, cf, sf)


def count_regions(n, a, b):
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    return int(connected_components(coo_matrix((np.ones(len(a), np.int8), (a, b)), shape=(n, n)), directed=False)[0])


def patch(m, name):
    p = next(p for p in m["patches"] if p[0] == name)
    return slice(p[2], p[2] + p[3])


def sphere_surface(m, name, centre, radius):
    """area of a patch, and its distance from the sphere: RMS over the area and the largest (relative to the radius)"""
    f = patch(m, name)
    lo, hi = m["start"][f.start], m["start"][f.stop]
    _, a, b, c, _, _ = (x[lo:hi] for x in fan(m))
    area = np.linalg.norm(np.cross(b - a, c - a), axis=1) / 2

    def off(x):
        return np.linalg.norm(x - centre, axis=1) / radius - 1
    mid = np.stack([off((a + b) / 2), off((b + c) / 2), off((c + a) / 2)])        # exact for polynomials of degree 2
    every = np.concatenate([mid.ravel(), off(a), off(b), off((a + b + c) / 3)])
    return {"area": float(area.sum()), "radius_rms": float(np.sqrt((mid ** 2).mean(0) @ area / area.sum())),
            "radius_max": float(np.abs(every).max())}


def lattice(m, centre, radius, h):
    """the grid next to the sphere, from the points of the mesh 2 h to 3.5 h off it (nearer, the hanging vertices of a
    level transition follow the vertices snapped onto the sphere): the length of its edges, the offset of its planes
    from 0 along each axis, and where the centre of the sphere lies in a cell (0 to 1, in x)"""
    _, _, p, q, _, _ = fan(m)
    d = np.linalg.norm(p - centre, axis=1) - radius
    near = (d > 2 * h) & (d < 3.5 * h)
    p, q = p[near], q[near]
    length = float(np.median(np.linalg.norm(q - p, axis=1)))
    # the phase of every plane as an angle: a mean that does not break at the end of a cell
    z = np.exp(2j * np.pi * p / length)
    origin = np.angle(z.mean(0)) / (2 * np.pi) * length
    scatter = float(np.abs((p - origin) / length - np.round((p - origin) / length)).max())
    return {"h": length, "origin": origin.tolist(), "scatter": scatter,
            "phase": float(((centre[0] - origin[0]) / length + 1e-9) % 1.0)}
