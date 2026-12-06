"""Checks of a generated mesh against the STL.

through_wall(): connections of the fluid through a solid wall (a bypass).  For every
cell, the line from its centre to each of its face centres is sampled, and where cells
fill a wall, the lines between the fluid on the two sides of their faces and across
them (see through_wall).  Where a line runs through the solid, the STL normals near
the entry and the exit are compared.  Opposite normals mean the line crossed a wall (fluid on both sides joined by the mesh); a line
merely cutting a corner of the solid sees normals at about 90 degrees or less.

python -m cutmesh.diagnose meshDict.json [CASE]   (CASE default: the meshDict's case)
"""
import itertools

import numpy as np

from . import quality
from .geometry import _core


def _face_geometry(points, faces):
    """quality.face_geometry of faces given as FlatFaces or (sizes, vertices), without
    building a FlatFaces (its per-vertex arrays) when the Rust extension is there"""
    if _core is not None and isinstance(faces, tuple):
        return _core.face_geometry(np.ascontiguousarray(points, float), np.ascontiguousarray(faces[0], np.int64),
                                   np.ascontiguousarray(faces[1], np.int64))
    ff = faces if isinstance(faces, quality.FlatFaces) else quality.FlatFaces(faces)
    return quality.face_geometry(points, ff)


def _cell_reach(C, Cf, owner, neighbour, use_rs=True):
    """per cell the longest line from its centre to its face centres (0 without faces)"""
    if use_rs and _core is not None and hasattr(_core, "cell_reach"):
        return _core.cell_reach(np.ascontiguousarray(C, float), np.ascontiguousarray(Cf, float),
                                np.ascontiguousarray(owner, np.int64), np.ascontiguousarray(neighbour, np.int64))
    nI = len(neighbour)
    reach = np.zeros(len(C))
    np.maximum.at(reach, owner, np.linalg.norm(Cf - C[owner], axis=1))
    np.maximum.at(reach, neighbour, np.linalg.norm(Cf[:nI] - C[neighbour], axis=1))
    return reach


def _free_distance(dom, C, Cf, owner, neighbour):
    """per cell centre in the fluid: its distance to the STL less the ray shift of
    inside() (-inf outside).  A line from the centre shorter than that stays inside.
    Where the STL is farther than the longest line from the centre to its face centres
    the distance does not matter (every line is shorter): there it is inf, found
    without the closest point (a search that stops at that radius)."""
    margin = dom.inside_shift + 1e-9 * dom.L
    if hasattr(dom._rs, "distance_below_each"):
        reach = _cell_reach(C, Cf, owner, neighbour)
        dC = dom._rs.distance_below_each(np.ascontiguousarray(C, float), np.ascontiguousarray(reach + margin, float))
    else:
        _, dC, _ = dom.closest(C)
    return np.where(dom.inside(C), dC - margin, -np.inf)


def wall_ends(dom, feature_angle):
    """the free ends of the walls for through_wall(ends=...): the sharp edges where the
    solid juts into the fluid (feature_edges' concave edges, concave seen from the
    fluid), or None without any"""
    from .geometry import FeatureSet
    ends = FeatureSet(dom.feature_edges(feature_angle, concave_only=True), L=dom.L)
    return ends if ends._kd is not None else None


def _not_at_ends(mids, lens, ends, stats, S=None):
    """the lines (midpoints, lengths, and their ends S[k, 2, 3] or None) with no wall end
    nearer than twice their length -> (number, midpoints, ends)"""
    mids = np.asarray(mids, float).reshape(-1, 3)
    keep = np.ones(len(mids), bool)
    if len(mids):
        _, d = ends.closest(mids)
        keep = ~(np.asarray(d) < 2.0 * np.asarray(lens))
    if stats is not None:
        stats["atWallEnds"] = int((~keep).sum())
    return int(keep.sum()), mids[keep], (None if S is None else S[keep])


def _ends_of(A, B):
    """the lines A -> B as one array [k, 2, 3]"""
    return np.stack([np.asarray(A, float).reshape(-1, 3), np.asarray(B, float).reshape(-1, 3)], axis=1)


def _cat(*parts):
    """the line ends of the parts joined, or None if a part lacks them"""
    if any(p is None for p in parts):
        return None
    return np.concatenate([np.asarray(p, float).reshape(-1, 2, 3) for p in parts])


def through_wall(dom, points, faces, owner, neighbour, samples=16, cos_opposite=-0.5, geom=None, mark=None,
                 ends=None, stats=None, segments=False):
    """(number of lines through a wall, their midpoints): the lines from each cell centre to
    its face centres (_centre_lines), and two kinds of lines for cells that fill a thin wall,
    which no centre line enters and leaves (#91): across the internal faces whose centre is
    not in the fluid (_face_lines: two cells from the two sides meet inside the wall) and
    between the neighbours of a cell whose centre is not in the fluid (_bridge_lines: one
    cell lies in the wall).  The arguments as in _centre_lines; stats["atWallEnds"] counts
    all three.  segments True: also the two ends of each line, [n, 2, 3] (None from a Rust
    extension without the line indices)."""
    geom = {} if geom is None else geom
    n, X, S = _centre_lines(dom, points, faces, owner, neighbour, samples, cos_opposite, geom, mark, ends, stats)
    st = {}
    n2, X2, S2 = _face_lines(dom, points, faces, owner, neighbour, geom["C"], geom["Cf"], samples, cos_opposite,
                             ends, st)
    n3, X3, S3 = _bridge_lines(dom, owner, neighbour, geom["C"], geom["Cf"], geom["Sf"], samples, cos_opposite,
                               ends, st)
    if stats is not None and st.get("atWallEnds"):
        stats["atWallEnds"] = stats.get("atWallEnds", 0) + st["atWallEnds"]
    if (mark or None) is not None:
        mark("lines across cells filling a wall")
    if n2 or n3:
        n += n2 + n3
        X = np.concatenate([np.asarray(x, float).reshape(-1, 3) for x in (X, X2, X3)])
        S = _cat(S, S2, S3)
    return (n, X, S) if segments else (n, X)


def _cell_vertices(faces, owner, neighbour, cells):
    """(cell, vertex) pairs of the given cells, sorted by cell, each pair once"""
    nI = len(neighbour)
    if isinstance(faces, tuple):
        sizes = np.asarray(faces[0], np.int64); flat = np.asarray(faces[1], np.int64)
    else:
        ff = faces if isinstance(faces, quality.FlatFaces) else quality.FlatFaces(faces)
        sizes = np.bincount(ff.fid, minlength=len(owner)); flat = ff.v
    want = np.zeros(int(max(owner.max(), neighbour.max() if nI else 0)) + 1, bool)
    want[cells] = True
    fo = np.flatnonzero(want[owner])
    fn = np.flatnonzero(want[neighbour])
    ptr = np.zeros(len(sizes) + 1, np.int64)
    np.cumsum(sizes, out=ptr[1:])
    out_c, out_v = [], []
    for fl, cl in ((fo, owner[fo]), (fn, neighbour[fn])):
        if not len(fl):
            continue
        k = sizes[fl]
        start = np.repeat(ptr[fl], k)
        off = np.arange(k.sum()) - np.repeat(np.cumsum(k) - k, k)
        out_v.append(flat[start + off])
        out_c.append(np.repeat(cl, k))
    if not out_c:
        return np.zeros(0, np.int64), np.zeros(0, np.int64)
    cv = np.unique(np.stack([np.concatenate(out_c), np.concatenate(out_v)], 1), axis=0)
    return cv[:, 0], cv[:, 1]


def _face_lines(dom, points, faces, owner, neighbour, C, Cf, samples, cos_opposite, ends, stats):
    """The internal faces whose centre is not in the fluid: the line between a point in the
    fluid of each of their two cells, where it crosses a wall -> (number, midpoints).  Cells
    from the two sides of a thin wall can each fill the wall and meet at a face inside it
    (#91): the fluid on the two sides is joined there, while the line from each centre to
    that face only enters the solid.  A cell's point: its centre if in the fluid, else its
    vertex in the fluid farthest from the STL (a cell centred in the wall still reaches the
    fluid on its own side); a cell with neither is left out."""
    nI = len(neighbour)
    if not nI:
        return 0, np.zeros((0, 3)), np.zeros((0, 2, 3))
    f = np.flatnonzero(~dom.inside(Cf[:nI]))
    if not len(f):
        return 0, np.zeros((0, 3)), np.zeros((0, 2, 3))
    cells = np.unique(np.concatenate([owner[f], neighbour[f]]))
    Q = np.full((len(C), 3), np.nan)
    cin = dom.inside(C[cells])
    Q[cells[cin]] = C[cells[cin]]
    rest = cells[~cin]
    if len(rest):
        P = np.asarray(points, float)
        cc, vv = _cell_vertices(faces, owner, neighbour, rest)
        fl = dom.inside(P[vv])
        if fl.any():
            _, d, _ = dom.closest(P[vv[fl]])
            dd = np.full(len(vv), -1.0)
            dd[fl] = d
            o = np.lexsort((-dd, cc))                    # by cell, the farthest first
            first = o[np.r_[True, cc[o][1:] != cc[o][:-1]]]
            good = first[dd[first] > 0]
            Q[cc[good]] = P[vv[good]]
    A, B = Q[owner[f]], Q[neighbour[f]]
    ok = ~(np.isnan(A).any(1) | np.isnan(B).any(1))
    if not ok.any():
        return 0, np.zeros((0, 3)), np.zeros((0, 2, 3))
    T = dom.tris
    tn = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
    tn /= np.maximum(np.linalg.norm(tn, axis=1), 1e-300)[:, None]
    return _segments(dom, A[ok], B[ok], tn, samples, cos_opposite, ends, stats)


def _bridge_lines(dom, owner, neighbour, C, Cf, Sf, samples, cos_opposite, ends, stats):
    """The cells whose centre is not in the fluid: the lines between the points just beyond
    their internal faces (in the neighbours, a tenth of the face's size past the face) that
    are in the fluid, where such a line crosses a wall -> (number, midpoints).  A cell lying
    in a thin wall, with faces on both of its faces, joins the fluid on the two sides while
    no vertex of it is in the fluid (#91)."""
    nI = len(neighbour)
    if not nI:
        return 0, np.zeros((0, 3)), np.zeros((0, 2, 3))
    cand = ~dom.inside(C)
    if not cand.any():
        return 0, np.zeros((0, 3)), np.zeros((0, 2, 3))
    fo = np.flatnonzero(cand[owner[:nI]])
    fn = np.flatnonzero(cand[neighbour])
    fc = np.concatenate([fo, fn])
    cl = np.concatenate([owner[fo], neighbour[fn]])
    sgn = np.concatenate([np.ones(len(fo)), -np.ones(len(fn))])
    a = np.linalg.norm(Sf[fc], axis=1)
    E = Cf[fc] + (0.1 * sgn / np.sqrt(np.maximum(a, 1e-300)))[:, None] * Sf[fc]
    ok = dom.inside(E)
    cl, E = cl[ok], E[ok]
    if len(cl) < 2:
        return 0, np.zeros((0, 3)), np.zeros((0, 2, 3))
    o = np.argsort(cl, kind="stable")
    cl, E = cl[o], E[o]
    start = np.flatnonzero(np.r_[True, cl[1:] != cl[:-1]])
    cnt = np.diff(np.r_[start, len(cl)])
    ia, ib = [], []
    for k in np.unique(cnt):
        if k < 2:
            continue
        pr = np.array(list(itertools.combinations(range(int(k)), 2)), np.int64)
        s0 = start[cnt == k]
        ia.append((s0[:, None] + pr[None, :, 0]).ravel())
        ib.append((s0[:, None] + pr[None, :, 1]).ravel())
    if not ia:
        return 0, np.zeros((0, 3)), np.zeros((0, 2, 3))
    T = dom.tris
    tn = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
    tn /= np.maximum(np.linalg.norm(tn, axis=1), 1e-300)[:, None]
    return _segments(dom, E[np.concatenate(ia)], E[np.concatenate(ib)], tn, samples, cos_opposite, ends, stats)


def _segments(dom, A, B, tn, samples, cos_opposite, ends, stats):
    """the lines A -> B through a wall (sampled; the STL normals at the first and the last
    sample in the solid opposite) -> (number, midpoints, ends [k, 2, 3]), less those at the
    free ends of walls"""
    if getattr(dom, "_rs", None) is not None and hasattr(dom._rs, "through_wall_idx"):
        i = np.asarray(dom._rs.through_wall_idx(np.ascontiguousarray(A, float), np.ascontiguousarray(B, float),
                                                np.ascontiguousarray(tn, float), int(samples), float(cos_opposite)),
                       np.int64)
        a, b = A[i], B[i]
        X = 0.5 * (a + b)
        if ends is None:
            return len(i), X, _ends_of(a, b)
        return _not_at_ends(X, np.linalg.norm(b - a, axis=1), ends, stats, _ends_of(a, b))
    if getattr(dom, "_rs", None) is not None and hasattr(dom._rs, "through_wall"):
        n, X = dom._rs.through_wall(np.ascontiguousarray(A, float), np.ascontiguousarray(B, float),
                                    np.ascontiguousarray(tn, float), int(samples), float(cos_opposite))
        X = np.asarray(X, float).reshape(-1, 3)
        if ends is None:
            return n, X, None
        length = {m.tobytes(): l_ for m, l_ in zip(0.5 * (A + B), np.linalg.norm(B - A, axis=1))}
        return _not_at_ends(X, np.array([length[m.tobytes()] for m in X]), ends, stats)
    ts = (np.arange(samples) + 0.5) / samples
    hits, mids, lens, ss = 0, [], [], []
    for s0 in range(0, len(A), 200000):
        a, b = A[s0:s0 + 200000], B[s0:s0 + 200000]
        Q = a[:, None, :] + ts[None, :, None] * (b - a)[:, None, :]
        out = ~dom.inside(Q.reshape(-1, 3)).reshape(len(a), samples)
        h = np.nonzero(out.any(1))[0]
        if not len(h):
            continue
        first = np.argmax(out[h], 1)
        last = samples - 1 - np.argmax(out[h][:, ::-1], 1)
        _, _, t1 = dom.closest(Q[h, first])
        _, _, t2 = dom.closest(Q[h, last])
        wall = np.einsum("ij,ij->i", tn[t1], tn[t2]) < cos_opposite
        hits += int(wall.sum())
        mids.append(0.5 * (a[h[wall]] + b[h[wall]]))
        lens.append(np.linalg.norm(b[h[wall]] - a[h[wall]], axis=1))
        ss.append(_ends_of(a[h[wall]], b[h[wall]]))
    X = np.concatenate(mids) if mids else np.zeros((0, 3))
    S = np.concatenate(ss) if ss else np.zeros((0, 2, 3))
    if ends is not None:
        return _not_at_ends(X, np.concatenate(lens) if lens else np.zeros(0), ends, stats, S)
    return hits, X, S


def _centre_lines(dom, points, faces, owner, neighbour, samples=16, cos_opposite=-0.5, geom=None, mark=None,
                  ends=None, stats=None):
    """(number of cell-centre -> face-centre lines through a wall, their midpoints).
    geom (a dict): receives the face centres and area vectors, the cell centres and
    volumes (Cf, Sf, C, V) for a later quality check of the same mesh.
    mark(part): ends a part of the timing (mesher.Timer.mark)
    ends: the free ends of the walls (an object with closest(p) -> (points, distances),
    e.g. geometry.FeatureSet of the sharp edges where the solid juts into the fluid).
    A line through a wall whose end lies within the reach of the cell (nearer to the
    line's midpoint than twice its length: the line runs from the centre to a face, about
    half the cell) does not count: the fluid on the two sides meets around that end
    within the cell (at the free end of a thin wall).  stats (a dict): receives "atWallEnds", the lines not counted so."""
    mark = mark or (lambda part: None)
    nI = len(neighbour)
    if getattr(dom, "_rs", None) is None and dom._kd is None:
        dom.build_search(0.01 * dom.L)          # Python closest-point search (no Rust)
    Cf, Sf = _face_geometry(points, faces)
    nC = int(max(owner.max(), neighbour.max() if nI else 0)) + 1
    C, V = quality.cell_geometry(nC, owner, neighbour, Cf, Sf)
    mark("face and cell geometry")
    if geom is not None:
        geom.update(Cf=Cf, Sf=Sf, C=C, V=V)
    T = dom.tris
    tn = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
    tn /= np.maximum(np.linalg.norm(tn, axis=1), 1e-300)[:, None]
    if getattr(dom, "_rs", None) is not None and hasattr(dom._rs, "through_wall_cells_idx"):
        # the lines built, filtered and sampled in Rust (the same lines, in the same order),
        # with the index of each: cell owner[i] to face i, then cell neighbour[j] to face j
        free = _free_distance(dom, C, Cf, owner, neighbour)
        mark("distance of the cell centres to the STL")
        n, mids, lens, li = dom._rs.through_wall_cells_idx(
            np.ascontiguousarray(C, float), np.ascontiguousarray(Cf, float),
            np.ascontiguousarray(owner, np.int64), np.ascontiguousarray(neighbour, np.int64),
            np.ascontiguousarray(free, float), np.ascontiguousarray(tn, float), int(samples), float(cos_opposite))
        li = np.asarray(li, np.int64)
        own = li < len(owner)
        face = np.where(own, li, li - len(owner))
        cell = np.empty_like(li)
        cell[own] = np.asarray(owner)[face[own]]
        cell[~own] = np.asarray(neighbour)[face[~own]]
        S = _ends_of(C[cell], Cf[face])
        if ends is None:
            return n, np.asarray(mids, float).reshape(-1, 3), S
        return _not_at_ends(mids, lens, ends, stats, S)
    if (getattr(dom, "_rs", None) is not None and hasattr(dom._rs, "through_wall_cells")
            and (ends is None or hasattr(dom._rs, "through_wall_cells_len"))):
        # an extension without the line indices: the lines without their ends
        free = _free_distance(dom, C, Cf, owner, neighbour)
        mark("distance of the cell centres to the STL")
        if ends is not None and hasattr(dom._rs, "through_wall_cells_len"):
            n, mids, lens = dom._rs.through_wall_cells_len(
                np.ascontiguousarray(C, float), np.ascontiguousarray(Cf, float),
                np.ascontiguousarray(owner, np.int64), np.ascontiguousarray(neighbour, np.int64),
                np.ascontiguousarray(free, float), np.ascontiguousarray(tn, float), int(samples), float(cos_opposite))
            return _not_at_ends(mids, lens, ends, stats)
        n, X = dom._rs.through_wall_cells(np.ascontiguousarray(C, float), np.ascontiguousarray(Cf, float),
                                          np.ascontiguousarray(owner, np.int64), np.ascontiguousarray(neighbour, np.int64),
                                          np.ascontiguousarray(free, float), np.ascontiguousarray(tn, float),
                                          int(samples), float(cos_opposite))
        return n, X, None
    cells = np.concatenate([owner, neighbour])
    fcs = np.concatenate([np.arange(len(owner)), np.arange(nI)])
    A, B = C[cells], Cf[fcs]
    ts = (np.arange(samples) + 0.5) / samples
    if getattr(dom, "_rs", None) is not None:
        # a line from a centre in the fluid that stays closer to it than the STL (less the
        # ray shift of inside()) has every sample inside: no need to sample it
        _, dC, _ = dom.closest(C)
        free = np.where(dom.inside(C), dC - dom.inside_shift - 1e-9 * dom.L, -np.inf)
        ln = np.linalg.norm(B - A, axis=1) * ts[-1]
        keep = np.nonzero(ln >= free[cells])[0]
        A, B = A[keep], B[keep]
    if getattr(dom, "_rs", None) is not None and hasattr(dom._rs, "through_wall"):
        # the same samples and tests per line, in parallel
        return _segments(dom, A, B, tn, samples, cos_opposite, ends, stats)
    hits, mids, lens, ss = 0, [], [], []
    for s0 in range(0, len(A), 200000):
        a, b = A[s0:s0 + 200000], B[s0:s0 + 200000]
        Q = a[:, None, :] + ts[None, :, None] * (b - a)[:, None, :]
        out = ~dom.inside(Q.reshape(-1, 3)).reshape(len(a), samples)
        h = np.nonzero(out.any(1))[0]
        if not len(h):
            continue
        first = np.argmax(out[h], 1)
        last = samples - 1 - np.argmax(out[h][:, ::-1], 1)
        _, _, t1 = dom.closest(Q[h, first])
        _, _, t2 = dom.closest(Q[h, last])
        wall = np.einsum("ij,ij->i", tn[t1], tn[t2]) < cos_opposite
        hits += int(wall.sum())
        mids.append(0.5 * (a[h[wall]] + b[h[wall]]))
        lens.append(np.linalg.norm(b[h[wall]] - a[h[wall]], axis=1))
        ss.append(_ends_of(a[h[wall]], b[h[wall]]))
    X = np.concatenate(mids) if mids else np.zeros((0, 3))
    S = np.concatenate(ss) if ss else np.zeros((0, 2, 3))
    if ends is not None:
        return _not_at_ends(X, np.concatenate(lens) if lens else np.zeros(0), ends, stats, S)
    return hits, X, S


def main(argv=None):
    import sys
    from .geometry import Surface
    from .mesher import load_config, _rel
    from .readfoam import read_mesh
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv or argv[0] in ("-h", "--help"):
        print(__doc__)
        return 0
    cfg = load_config(argv[0])
    case = argv[1] if len(argv) > 1 else _rel(cfg, cfg.get("case", "."))
    from .external import domain_solids
    dom = Surface(domain_solids(cfg)[0], log=print, what="domain STL")
    m = read_mesh(case)
    st = {}
    n, X = through_wall(dom, m["points"], m["faces"], m["owner"], m["neighbour"],
                        ends=wall_ends(dom, cfg["featureAngle"]), stats=st)
    print(f"lines in cells through a solid wall: {n}"
          + (f" ({st['atWallEnds']} more next to the free end of a wall not counted)" if st.get("atWallEnds") else ""))
    for x in X[:20]:
        print(f"    at ({x[0]:.6g} {x[1]:.6g} {x[2]:.6g})")
    return 1 if n else 0


if __name__ == "__main__":
    import sys
    sys.exit(main())
