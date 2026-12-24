"""checkMesh-style geometry and topology checks (same formulas as OpenFOAM's
primitiveMeshTools where practical), vectorised over flattened face lists."""
import itertools
from functools import cached_property

import numpy as np

from .geometry import _core


class FlatFaces:
    """faces: list of vertex lists, or a (sizes, flat_vertices) tuple (CSR)."""

    def __init__(self, faces):
        if isinstance(faces, tuple):
            self.n = np.asarray(faces[0], np.int64)
            self.v = np.asarray(faces[1], np.int64)
            self.ptr = np.concatenate([[0], np.cumsum(self.n)])
        else:
            self.n = np.array([len(f) for f in faces], np.int64)
            self.ptr = np.concatenate([[0], np.cumsum(self.n)])
            self.v = np.fromiter(itertools.chain.from_iterable(faces), np.int64, count=int(self.ptr[-1]))

    @cached_property
    def fid(self):
        return np.repeat(np.arange(len(self.n)), self.n)

    @cached_property
    def nxt(self):
        nxt = np.arange(len(self.v)) + 1
        nxt[self.ptr[1:] - 1] = self.ptr[:-1]
        return nxt


def face_geometry(points, ff, com=False):
    """Face centres and area vectors from a fan of triangles around the vertex average.
    The triangles are weighted by their area projected on the face normal (signed, as in
    openfoam.org's releases): for a non-convex face, triangles folding back over the fan have
    negative weight, so overlapping parts are not counted twice.  com: as openfoam.com's
    releases (v2606 and the like) have them, the triangles weighted by the magnitude of their
    area, a triangle by its centroid; the two differ on warped faces only (#158)."""
    return _core.face_geometry(np.ascontiguousarray(points, float), ff.n, ff.v, com)


def cell_geometry(nC, owner, neighbour, Cf, Sf):
    return _core.cell_geometry(int(nC), np.asarray(owner, np.int64), np.asarray(neighbour, np.int64),
                               np.ascontiguousarray(Cf, float), np.ascontiguousarray(Sf, float))


def face_skewness(points, ff, Cf, Sf, C, owner, neighbour, faces=None, limit=None):
    """skewness per face as in checkMesh: distance of the face centre from the line
    between the cell centres (boundary faces: from the normal through the owner centre),
    divided by the extent of the face in that direction, at least 0.2 x the centre
    distance (boundary faces: 0.4 x the distance owner centre - face).
    faces: evaluate only these (face ids), returned in that order.
    limit (scalar or per face): faces whose upper bound |sv| / (0.2 or 0.4 |d|) is at
    most this get the bound instead of the exact value (enough to compare with limit)"""
    nI = len(neighbour)
    f = np.arange(len(Sf)) if faces is None else np.asarray(faces, np.int64)
    if not len(f):
        return np.zeros(0)
    inner = f < nI
    Cpf = Cf[f] - C[owner[f]]
    d = np.empty((len(f), 3))
    d[inner] = C[neighbour[f[inner]]] - C[owner[f[inner]]]
    nb = Sf[f[~inner]] / np.maximum(np.linalg.norm(Sf[f[~inner]], axis=1), 1e-300)[:, None]
    d[~inner] = nb * np.einsum("ij,ij->i", nb, Cpf[~inner])[:, None]
    S = Sf[f]
    sv = Cpf - (np.einsum("ij,ij->i", S, Cpf) / (np.einsum("ij,ij->i", S, d) + 1e-300))[:, None] * d
    msv = np.linalg.norm(sv, axis=1)
    fd = np.where(inner, 0.2, 0.4) * np.linalg.norm(d, axis=1)
    sk = msv / (fd + 1e-300)
    e = np.arange(len(f)) if limit is None else np.nonzero(sk > limit)[0]
    if len(e):
        # the extent of the face in the direction of sv
        svh = sv[e] / (msv[e] + 1e-300)[:, None]
        nv = ff.n[f[e]]
        st = np.concatenate([[0], np.cumsum(nv)[:-1]])
        k = np.repeat(np.arange(len(e)), nv)
        vi = np.arange(int(nv.sum())) + np.repeat(ff.ptr[f[e]] - st, nv)
        proj = np.abs(np.einsum("ij,ij->i", svh[k], points[ff.v[vi]] - Cf[f[e]][k]))
        sk[e] = msv[e] / (np.maximum(fd[e], np.maximum.reduceat(proj, st)) + 1e-300)
    return sk


CLOSED_TOL = 1e-6          # checkMesh's closedness threshold ("Open cells")


def open_cells(points, ff, owner, neighbour, Sf, magSf, nC):
    """the cells whose faces do not close them (#118): per cell the closedness |sum Sf| /
    sum |Sf| (checkMesh flags it above CLOSED_TOL) and the directed edges of its faces
    without their reverse in the cell (a face missing, or two faces that do not share an
    edge).  -> (cells, closedness, open edges) of the open ones, the worst first"""
    nI = len(neighbour)
    s = np.zeros((nC, 3)); np.add.at(s, owner, Sf); np.add.at(s, neighbour, -Sf[:nI])
    sa = np.bincount(owner, magSf, nC) + np.bincount(neighbour, magSf[:nI], nC)
    closed = np.linalg.norm(s, axis=1) / np.maximum(sa, 1e-300)
    inn = ff.fid < nI
    cell_of_v = np.concatenate([owner[ff.fid], neighbour[ff.fid[inn]]])
    a = np.concatenate([ff.v, ff.v[ff.nxt][inn]])
    b = np.concatenate([ff.v[ff.nxt], ff.v[inn]])
    lo, hi = np.minimum(a, b), np.maximum(a, b)
    _, eid = np.unique(lo * (len(points) + 1) + hi, return_inverse=True)
    ne = int(eid.max()) + 1 if len(eid) else 1
    fs = np.sort((cell_of_v * ne + eid.ravel()) * 2 + (a < b))
    oe = np.zeros(nC, np.int64)
    if len(fs):
        st = np.flatnonzero(np.concatenate([[True], fs[1:] != fs[:-1]]))
        cnt = np.diff(np.append(st, len(fs)))
        k = fs[st] // 2
        same = k[1:] == k[:-1]
        partner = np.zeros(len(st), bool)
        partner[1:] |= same; partner[:-1] |= same
        oe = np.bincount(k[~partner] // ne, cnt[~partner], nC).astype(np.int64)
    c = np.flatnonzero((closed > CLOSED_TOL) | (oe > 0))
    c = c[np.lexsort((-oe[c], -closed[c]))]
    return c, closed[c], oe[c]


def _quality_metrics_py(points, ff, owner, neighbour, Cf, Sf, C, magSf):
    nC, nI = len(C), len(neighbour)
    # --- closedness
    s = np.zeros((nC, 3)); np.add.at(s, owner, Sf); np.add.at(s, neighbour, -Sf[:nI])
    sa = np.bincount(owner, magSf, nC) + np.bincount(neighbour, magSf[:nI], nC)
    closed = np.linalg.norm(s, axis=1) / np.maximum(sa, 1e-300)
    # --- cell edge closedness (each directed edge has its reverse within the cell)
    inn = ff.fid < nI
    cell_of_v = np.concatenate([owner[ff.fid], neighbour[ff.fid[inn]]])
    # the neighbour side sees the face reversed
    a = np.concatenate([ff.v, ff.v[ff.nxt][inn]])
    b = np.concatenate([ff.v[ff.nxt], ff.v[inn]])
    # key (cell, undirected edge, direction): one int64 packing (cell, a, b) overflows
    # above ~2M cells, so the edge is numbered first
    lo, hi = np.minimum(a, b), np.maximum(a, b)
    _, eid = np.unique(lo * (len(points) + 1) + hi, return_inverse=True)
    K = (cell_of_v * (int(eid.max()) + 1 if len(eid) else 1) + eid.ravel()) * 2
    fs = np.sort(K + (a < b))
    dup = int(np.count_nonzero(fs[1:] == fs[:-1]))     # repeats in the sorted list
    # runs of equal keys; the two directions of one edge in one cell are adjacent runs
    # (keys 2k, 2k+1): a run without its partner is that many edges with no reverse
    if len(fs):
        st = np.flatnonzero(np.concatenate([[True], fs[1:] != fs[:-1]]))
        cnt = np.diff(np.append(st, len(fs)))
        k = fs[st] // 2
        same = k[1:] == k[:-1]
        partner = np.zeros(len(st), bool)
        partner[1:] |= same; partner[:-1] |= same
        open_edges = int(cnt[~partner].sum())
    else:
        open_edges = 0
    # --- non-orthogonality / skewness
    d = C[neighbour] - C[owner[:nI]]
    cosang = np.einsum("ij,ij->i", d, Sf[:nI]) / np.maximum(np.linalg.norm(d, axis=1) * magSf[:nI], 1e-300)
    sk = face_skewness(points, ff, Cf, Sf, C, owner, neighbour)
    # --- face pyramids (tets from face triangles to owner / neighbour centres)
    e = Cf[ff.fid]
    pa, pb = points[ff.v], points[ff.v[ff.nxt]]
    tri_n = np.cross(pb - pa, e - pa) * 0.5
    vo = np.einsum("ij,ij->i", tri_n, e - C[owner[ff.fid]]) / 3.0
    neg_own = np.minimum.reduceat(vo, ff.ptr[:-1]) <= 0
    iv = ff.fid < nI
    vn = np.einsum("ij,ij->i", tri_n[iv], e[iv] - C[neighbour[ff.fid[iv]]]) / 3.0
    neg_nei = np.zeros(len(ff.n), bool)
    if nI:
        neg_nei[:nI] = np.maximum.reduceat(vn, ff.ptr[:nI]) >= 0
    # checkMesh's face-pyramid test uses the whole face (area vector + centre)
    pyr_o = np.einsum("ij,ij->i", Sf, Cf - C[owner]) / 3.0
    pyr_n = np.einsum("ij,ij->i", Sf[:nI], C[neighbour] - Cf[:nI]) / 3.0
    nPyr = int(np.sum(pyr_o <= 0) + np.sum(pyr_n <= 0))
    return float(closed.max()), open_edges, dup, cosang, sk, nPyr, int(neg_own.sum() + neg_nei.sum())


def bad_tet_faces(points, ff, owner, neighbour, Cf, C):
    """the faces failing the face-triangle tet test (nBadTetDecomp): a triangle from an edge
    to the face centre spans a tet of non-positive volume with the owner or the neighbour
    centre (the tet decomposition of particle tracking and sampling).  -> (faces, sides,
    worst): sides 1 owner, 2 neighbour, 3 both; worst the largest volume of the wrong sign"""
    if points.dtype == np.float64:
        f, s, w = _core.bad_tet_faces(np.ascontiguousarray(points), ff.ptr, np.ascontiguousarray(ff.v),
                                      np.ascontiguousarray(owner, np.int64),
                                      np.ascontiguousarray(neighbour, np.int64),
                                      np.ascontiguousarray(Cf, float), np.ascontiguousarray(C, float))
        return np.asarray(f, np.int64), np.asarray(s, np.int64), np.asarray(w, float)
    nI = len(neighbour)
    out = []
    for f0 in range(0, len(ff.n), 200000):       # (memory)
        f1 = min(f0 + 200000, len(ff.n))
        a0, a1 = ff.ptr[f0], ff.ptr[f1]
        fid = ff.fid[a0:a1]
        e = Cf[fid]
        pa, pb = points[ff.v[a0:a1]], points[ff.v[ff.nxt[a0:a1]]]
        tri_n = np.cross(pb - pa, e - pa) * 0.5
        st = ff.ptr[f0:f1] - a0
        wo = np.maximum.reduceat(-np.einsum("ij,ij->i", tri_n, e - C[owner[fid]]) / 3.0, st)
        wn = np.full(f1 - f0, -np.inf)
        if f0 < nI:
            k = min(f1, nI) - f0
            iv = fid < nI
            vn = np.einsum("ij,ij->i", tri_n[iv], e[iv] - C[neighbour[fid[iv]]]) / 3.0
            wn[:k] = np.maximum.reduceat(vn, st[:k])
        side = (wo >= 0).astype(np.int64) + 2 * (wn >= 0)
        b = np.flatnonzero(side)
        out.append((b + f0, side[b], np.maximum(wo, wn)[b]))
    if not out:
        return np.zeros(0, np.int64), np.zeros(0, np.int64), np.zeros(0)
    return tuple(np.concatenate(x) for x in zip(*out))


def symmetry_planes(patches, Cf, Sf, log=print):
    """the symmetryPlane patches that OpenFOAM does not take as planar: a face's unit normal
    differs from the patch's area-weighted normal by more than 1e-15 (squared), as
    symmetryPlanePolyPatch checks.  [{patch, at, deviation}], each also a warning"""
    out = []
    for p in patches:
        if p["type"] != "symmetryPlane" or not p["nFaces"]:
            continue
        s = slice(int(p["startFace"]), int(p["startFace"]) + int(p["nFaces"]))
        A = np.asarray(Sf[s], float)
        a = np.linalg.norm(A, axis=1)
        n = A.sum(axis=0)
        if a.sum() <= 1e-150:
            continue
        # normals that cancel (opposite sides of a box in one patch): no plane, every face is off it
        n = n / np.linalg.norm(n) if np.linalg.norm(n) > 1e-9 * a.sum() else np.zeros(3)
        ok = a > 1e-150
        u = A[ok] / a[ok, None]
        d = np.sum((u - n) ** 2, axis=1)
        if d.size and d.max() > 1e-15:
            # the bent faces: off the plane of most faces (the few bent ones tilt the average)
            m = np.median(u, axis=0)
            m = m / np.linalg.norm(m) if np.linalg.norm(m) > 1e-9 else u[0]
            dm = np.zeros(len(A))
            dm[ok] = np.sum((u - m) ** 2, axis=1)
            k = int(np.argmax(dm))
            at = [float(x) for x in np.asarray(Cf[s][k], float)]
            out.append({"patch": p["name"], "at": at, "deviation": float(d.max()), "faces": int(np.sum(dm > 1e-15))})
            if not n.any():
                log(f"WARNING: patch {p['name']!r} of type symmetryPlane is not planar: its faces face opposite"
                    f" ways ({out[-1]['faces']} of them against the rest, one at"
                    f" ({' '.join(f'{x:.4g}' for x in at)})); OpenFOAM stops on it. Give each side its own patch"
                    " or use the type symmetry")
                continue
            log(f"WARNING: patch {p['name']!r} of type symmetryPlane is not planar: {out[-1]['faces']} faces"
                f" bent off its plane, the worst at ({' '.join(f'{x:.4g}' for x in at)}); OpenFOAM stops on"
                " it. Refine there (a body or a feature thinner than the cells meets the plane) or use the"
                " type symmetry")
    return out


POCKET_RATIO = 0.01


def wall_pockets(owner, neighbour, V, C, patches, ratio=POCKET_RATIO):
    """groups of small cells against a wall that the rest of the mesh reaches through one cell
    only (v2.4.1, #111): pressure in them is held by little more than that one face, and solvers can
    give extreme values there.  A cell is small when its volume is below ratio x that of its
    largest neighbour; a group is the small cells joined by their internal faces; it is a
    pocket when all its other internal faces go to one cell and it has faces on wall patches
    only (a face on an inlet, an outlet or any other patch is another way out).
    [{cells, joinedTo, volume, volumeRatio (of the pocket over joinedTo), patches, at (the
    volume-weighted centre)}], the smallest volumeRatio first."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    owner = np.asarray(owner, np.int64)
    neighbour = np.asarray(neighbour, np.int64)
    V = np.asarray(V, float)
    nI, nC = len(neighbour), len(V)
    o = owner[:nI]
    vmax = np.zeros(nC)
    np.maximum.at(vmax, o, V[neighbour])
    np.maximum.at(vmax, neighbour, V[o])
    small = V < ratio * vmax
    if not small.any():
        return []
    sid = np.full(nC, -1, np.int64)
    sc = np.flatnonzero(small)
    sid[sc] = np.arange(len(sc))
    both = small[o] & small[neighbour]
    ns = len(sc)
    k, lab = connected_components(coo_matrix((np.ones(int(both.sum())), (sid[o[both]], sid[neighbour[both]])),
                                             shape=(ns, ns)), directed=False)
    # the cells outside each group that its internal faces reach
    e1 = small[o] & ~small[neighbour]
    e2 = small[neighbour] & ~small[o]
    grp = np.concatenate([lab[sid[o[e1]]], lab[sid[neighbour[e2]]]])
    ext = np.concatenate([neighbour[e1], o[e2]])
    pair = np.unique(np.stack([grp, ext], 1), axis=0) if len(grp) else np.zeros((0, 2), np.int64)
    n_ext = np.bincount(pair[:, 0], minlength=k)
    via = np.full(k, -1, np.int64)
    via[pair[:, 0]] = pair[:, 1]
    # the patches of each group's boundary faces
    btype = np.empty(len(owner) - nI, object)
    bname = np.empty(len(owner) - nI, object)
    for p in patches:
        s = slice(int(p["startFace"]) - nI, int(p["startFace"]) - nI + int(p["nFaces"]))
        btype[s] = p["type"]
        bname[s] = p["name"]
    bo = owner[nI:]
    bs = small[bo]
    bgrp = lab[sid[bo[bs]]]
    not_wall = np.zeros(k, bool)
    not_wall[bgrp[btype[bs] != "wall"]] = True
    on_wall = np.zeros(k, bool)
    on_wall[bgrp[btype[bs] == "wall"]] = True
    pk = np.flatnonzero((n_ext == 1) & on_wall & ~not_wall)
    if not len(pk):
        return []
    vol = np.bincount(lab, V[sc], k)
    cen = np.stack([np.bincount(lab, V[sc] * C[sc, j], k) for j in range(3)], 1) / np.maximum(vol, 1e-300)[:, None]
    out = []
    for g in pk.tolist():
        cells = sc[lab == g]
        pn = sorted(set(bname[bs][bgrp == g].tolist()))
        out.append({"cells": [int(c) for c in cells], "joinedTo": int(via[g]), "volume": float(vol[g]),
                    "volumeRatio": float(vol[g] / V[via[g]]), "patches": pn,
                    "at": [round(float(x), 6) for x in cen[g]]})
    out.sort(key=lambda d: (d["volumeRatio"], d["cells"][0]))
    return out


def check(points, faces, owner, neighbour, log=print, geom=None):
    """geom: (Cf, Sf, C, V) of this mesh if known (face_geometry / cell_geometry)"""
    nI = len(neighbour)
    nC = int(max(owner.max(), neighbour.max() if len(neighbour) else 0)) + 1
    ff = faces if isinstance(faces, FlatFaces) else FlatFaces(faces)
    if geom is not None:
        Cf, Sf, C, V = geom
    else:
        Cf, Sf = face_geometry(points, ff)
        C, V = cell_geometry(nC, owner, neighbour, Cf, Sf)
    magSf = np.linalg.norm(Sf, axis=1)
    res = {}
    # --- topology: upper triangular ordering
    ok_ut = bool(np.all(owner[:nI] < neighbour))
    key = owner[:nI] * (nC + 1) + neighbour
    ok_order = bool(np.all(np.diff(key) >= 0))
    if points.dtype == np.float64:
        # Keep lower-precision inputs on the original path: their edge differences
        # are rounded in the input dtype before the face-pyramid cross products.
        metrics = _core.quality_metrics(
            np.ascontiguousarray(points), ff.ptr, np.ascontiguousarray(ff.v),
            np.ascontiguousarray(owner, np.int64), np.ascontiguousarray(neighbour, np.int64),
            Cf, Sf, C, magSf)
    else:
        metrics = _quality_metrics_py(points, ff, owner, neighbour, Cf, Sf, C, magSf)
    max_closed, open_edges, dup, cosang, sk, nPyr, nBadTet = metrics
    # OpenFOAM's two lines compute warped faces' centres differently (openfoam.org: projected,
    # signed weights, as above; openfoam.com: magnitudes).  A layer face can be fine in one and
    # its pyramid inverted in the other (#158: checkMesh v2606 failed 21 faces of DrivAer that
    # passed here): the faces are measured both ways, the worse counts
    Cf_c, Sf_c = face_geometry(points, ff, com=True)
    C_c, V_c = cell_geometry(nC, owner, neighbour, Cf_c, Sf_c)
    magSf_c = np.linalg.norm(Sf_c, axis=1)
    if points.dtype == np.float64:
        m_c = _core.quality_metrics(
            np.ascontiguousarray(points), ff.ptr, np.ascontiguousarray(ff.v),
            np.ascontiguousarray(owner, np.int64), np.ascontiguousarray(neighbour, np.int64),
            Cf_c, Sf_c, C_c, magSf_c)
    else:
        m_c = _quality_metrics_py(points, ff, owner, neighbour, Cf_c, Sf_c, C_c, magSf_c)
    _, _, _, cosang_c, sk_c, nPyr_c, _ = m_c
    del Cf_c, Sf_c, magSf_c, m_c
    cosang = np.minimum(cosang, cosang_c)
    sk = np.maximum(sk, sk_c)
    nNeg, nNeg_c = int(np.sum(V <= 0)), int(np.sum(V_c <= 0))
    # Keep NumPy's vector acos and reductions for bit-identical reports.
    nonorth = np.degrees(np.arccos(np.clip(cosang, -1, 1)))
    skew, skew_b = sk[:nI], sk[nI:]
    nF = len(ff.n)
    nB = nF - nI
    res.update(
        nPoints=len(points), nCells=nC, nFaces=nF, nInternalFaces=nI,
        upperTriangular=ok_ut and ok_order,
        maxClosedness=max_closed,
        openCellEdges=open_edges, duplicateCellEdges=dup,
        minVol=float(V.min()), maxVol=float(V.max()), totalVol=float(V.sum()),
        nNegVol=max(nNeg, nNeg_c),
        maxNonOrth=float(nonorth.max()) if nI else 0.0,
        avgNonOrth=float(nonorth.mean()) if nI else 0.0,
        nNonOrth70=int(np.sum(nonorth > 70)),
        maxSkewness=float(max(skew.max() if nI else 0, skew_b.max() if nB else 0)),
        nSkew4=int(np.sum(skew > 4) + np.sum(skew_b > 4)),
        nBadPyramids=max(nPyr, nPyr_c),
        nBadPyramidsOrg=nPyr, nBadPyramidsCom=nPyr_c,
        nBadTetDecomp=nBadTet,
        minFaceArea=float(magSf.min()),
    )
    res["nOpenCells"] = 0
    if max_closed > CLOSED_TOL or open_edges:
        res["_open"] = oc = open_cells(points, ff, owner, neighbour, Sf, magSf, nC)
        res["nOpenCells"] = len(oc[0])
    res["_C"] = C; res["_V"] = V; res["_nonorth"] = nonorth; res["_skew"] = skew; res["_skew_b"] = skew_b
    res["_ff"] = ff; res["_Cf"] = Cf; res["_Sf"] = Sf
    res["badTetDecompAt"] = []
    if nBadTet:
        bf, bs, bw = res["_badTet"] = bad_tet_faces(points, ff, owner, neighbour, Cf, C)
        # the worst first: the wrong-signed volume against the face's size cubed
        o = np.argsort(-(bw / np.maximum(magSf[bf] ** 1.5, 1e-300)), kind="stable")[:5]
        res["badTetDecompAt"] = [[round(float(x), 6) for x in Cf[bf[i]]] for i in o]
    if log:
        log("  checkMesh-style report")
        log(f"    points {res['nPoints']}, cells {nC}, faces {nF} (internal {nI})")
        log(f"    upper-triangular order: {'OK' if res['upperTriangular'] else 'FAILED'}")
        log(f"    cell closedness max {res['maxClosedness']:.2e}, open cell edges {open_edges}"
            f"  (open cells: {res['nOpenCells']})")
        log(f"    volume min {res['minVol']:.3e} max {res['maxVol']:.3e} total {res['totalVol']:.6e}"
            f"  (non-positive: {res['nNegVol']})")
        log(f"    non-orthogonality max {res['maxNonOrth']:.1f} avg {res['avgNonOrth']:.2f}"
            f"  (>70: {res['nNonOrth70']})")
        log(f"    skewness max {res['maxSkewness']:.2f}  (>4: {res['nSkew4']})")
        log(f"    face pyramids (checkMesh test): {res['nBadPyramids']} non-positive")
        log(f"    face-triangle tets (stricter, tet decomposition): {res['nBadTetDecomp']} non-positive"
            + (" (particle tracking and sampling; finite-volume solvers do not use them), e.g. at "
               + ", ".join("(" + " ".join(f"{v:.6g}" for v in x) + ")" for x in res["badTetDecompAt"][:3])
               if res["badTetDecompAt"] else ""))
    return res
