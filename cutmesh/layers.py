"""Prism boundary layers on wall patches of a polyMesh (post-processing step).

The mesh is shrunk away from the walls and the gap is filled with prism layers:

0. Wall points closer than mergeWallPoints x the local wall edge length (near-duplicates
   that cutting leaves along concave edges) are merged first: the zero-length edges
   between them would give the layer faces there arbitrary normals.
1. Wall points move inwards along the (area weighted) point normal by the total
   layer thickness T.  The interior points within nRings edges of the wall follow by
   Laplacian smoothing of the displacement (zero beyond the band), so the cells next
   to the wall are compressed rather than inverted.  Being based on the mesh edges,
   the displacement does not leak through thin solid walls, and gaps between a wall
   and a constraint surface are compressed evenly.
2. Points on patches without layers (inlet, outlet, ...) and on face zones (the
   rotating-zone interface) only slide along those surfaces; so do the wall points on
   their rims.
3. Between the original wall position and the shrunk wall, nLayers prism cells are
   inserted per wall face (geometric growth by expansionRatio towards the interior).
   The original wall face becomes the internal face to the first original cell.
4. Where the point normal is undefined (sharp convex edges) or a cell becomes
   invalid, too non-orthogonal or too skewed, the thickness at the points involved is
   halved (nIter times) and then set to zero until the mesh is valid.
   At points with zero thickness the layer points collapse into one, so the layers
   terminate there with wedge cells (as in snappyHexMesh).

Thicknesses are relative to the local cell size (max extent of the cell at the wall)
unless relativeSizes is false.  firstLayerThickness gives the layer at the wall instead of
finalLayerThickness (the innermost): final = first x expansionRatio^(nLayers - 1).
yPlus {target, velocity, length, nu} gives the layer at the wall (in metres, whatever
relativeSizes is) for a target y+ at its cell centre, from the skin friction of a turbulent
flat plate (first_layer_for_yplus).
patchLayers sets nLayers, expansionRatio and the thickness per patch.  minThickness left out stays relative (0.05 x the cell size)
also with relativeSizes false.
"""
import itertools
import json
import time
import numpy as np
from scipy import sparse
from scipy.spatial import cKDTree

from . import quality
from .geometry import _core, paused_gc, searchsorted, unique, unique_rows

DEFAULTS = {
    "patches": None,             # patch names with layers (default: all wall patches)
    "nLayers": 3,
    "expansionRatio": 1.2,
    "finalLayerThickness": 0.3,  # thickness of the layer next to the interior mesh
    "firstLayerThickness": None,  # thickness of the layer at the wall instead (not with finalLayerThickness)
    "yPlus": None,               # {target, velocity, length, nu}: the layer at the wall for this y+ (v2.2.0)
    "patchLayers": {},           # {patch: {nLayers, expansionRatio, finalLayerThickness | firstLayerThickness | yPlus}}
    "relativeSizes": True,       # thicknesses relative to the local cell size
    "minThickness": 0.05,        # total thickness below this collapses the layers (left out: x the local cell size)
    "minNormalCos": 0.25,        # collapse where cos(point normal, face normal) is below
    "nRings": 6,                 # interior points within this many edges of the wall are displaced
    "nSmooth": 60,               # Laplacian smoothing sweeps of the interior displacement
    "nIter": 8,                  # validity iterations halving the thickness at bad cells
    "nCollapseIter": 60,         # then iterations collapsing the layers there
    "maxThicknessSlope": 1.0,    # thickness may change by this much per unit length along the wall (0.5 before v2.18.0)
    "minEndThickness": 0.5,      # a point alone extruded on a layer face, thinner than this x its target, gets none (0 = off)
    "minVolumeRatio": 0.05,      # outermost layer cell / cell outside it below this, where the layers are thinner than their target: none there (0 = off)
    "maxNonOrtho": 65.0,         # [deg] cells at faces above this (original faces: above their value + 2) are bad
    "maxSkewness": 4.0,          # cells at faces more skewed than this (original faces: their value + 0.2) are bad
    "wallNonOrthMargin": None,   # [deg] wall faces may get this much worse than their value as boundary faces
    "relaxed": None,             # {maxNonOrtho, maxSkewness} used after the nIter halvings, before collapsing
    "cornerStretch": True,       # move corner points by T / cos so the layers keep thickness T
    "maxGapFraction": 0.3,       # total thickness at most this fraction of the distance to a facing wall
    "mergeWallPoints": 0.1,      # first merge wall points closer than this x the local wall edge length (0 = off)
    "concaveSlide": 0.5,         # concave corners: wall points slide along their wall to keep c + k*s0 off the other wall (None = off)
}


def _ptr(n):
    return np.concatenate([[0], np.cumsum(n)])


def _nonorth(C, Cf, Sf, own, nei):
    nI = len(nei)
    d = C[nei] - C[own[:nI]]
    c = np.einsum("ij,ij->i", d, Sf[:nI]) / np.maximum(
        np.linalg.norm(d, axis=1) * np.linalg.norm(Sf[:nI], axis=1), 1e-300)
    return np.degrees(np.arccos(np.clip(c, -1, 1)))


def _nonorth_at(C, Cf, Sf, own, nei, f):
    """_nonorth() at the internal faces f"""
    d = C[nei[f]] - C[own[f]]
    s = Sf[f]
    c = np.einsum("ij,ij->i", d, s) / np.maximum(np.linalg.norm(d, axis=1) * np.linalg.norm(s, axis=1), 1e-300)
    return np.degrees(np.arccos(np.clip(c, -1, 1)))


def _cells_bad(P, nn, vv, own, nei, nC, max_no=None, max_sk=None, fixed=None, known=None):
    """cells with non-positive volume or a non-positive face pyramid (checkMesh), or a
    face more non-orthogonal than max_no (scalar or per internal face) or more skewed
    than allowed (max_sk = (face ids, limit per face); face ids None: all faces in order).
    The internal faces come first (nei: their neighbours), or nei is per face with -1
    for the boundary faces, in any order (max_no then per face as well).
    fixed = (mask, centres): cells whose centre is given instead of computed (cells of
    which only some faces are in the list); their volume is not checked.
    known = (mask, centres, area vectors) of the first faces: those of the faces with mask
    (quality.face_geometry() of their points) instead of computing them."""
    nei = np.asarray(nei, np.int64)
    no = None if max_no is None else np.ascontiguousarray(np.broadcast_to(np.asarray(max_no, float), (len(nei),)))
    sk = None
    if max_sk is not None and max_sk[0] is None:
        sk = np.ascontiguousarray(max_sk[1], float)
    elif max_sk is not None:
        sk = np.full(len(nn), np.inf)
        sk[np.asarray(max_sk[0], np.int64)] = max_sk[1]
    fm, fc = (None, None) if fixed is None else (np.ascontiguousarray(fixed[0], bool),
                                                 np.ascontiguousarray(fixed[1], float))
    km, kc, ks = (None, None, None) if known is None else (np.ascontiguousarray(known[0], bool),
                                                           np.ascontiguousarray(known[1], float),
                                                           np.ascontiguousarray(known[2], float))
    return _core.cells_bad(np.ascontiguousarray(P, float), np.ascontiguousarray(nn, np.int64),
                           np.ascontiguousarray(vv, np.int64), np.ascontiguousarray(own, np.int64), nei, int(nC),
                           no, sk, fm, fc, km, kc, ks)


def _cells_bad_py(P, nn, vv, own, nei, nC, max_no=None, max_sk=None, fixed=None):
    """_cells_bad() in NumPy (the reference of the tests)"""
    nei = np.asarray(nei, np.int64)
    if len(nei) == len(nn) and (nei < 0).any():
        # per-face neighbours: internal faces first
        intl = nei >= 0
        od = np.concatenate([np.nonzero(intl)[0], np.nonzero(~intl)[0]])
        ni = int(intl.sum())
        inv = np.empty(len(od), np.int64); inv[od] = np.arange(len(od))
        vv = np.asarray(vv)[_gather_idx(_ptr(nn), od)]
        nn, own, nei = np.asarray(nn)[od], np.asarray(own)[od], nei[od[:ni]]
        if max_no is not None and np.ndim(max_no):
            max_no = np.asarray(max_no)[od[:ni]]
        if max_sk is not None:
            max_sk = (inv[np.asarray(max_sk[0], np.int64)], max_sk[1])
    ff = quality.FlatFaces((nn, vv))
    nI = len(nei)
    out = np.zeros(nC, bool)
    for com in (False, True):        # bad in either of OpenFOAM's two lines (#158)
        Cf, Sf = quality.face_geometry(P, ff, com=com)
        C, V = quality.cell_geometry(nC, own, nei, Cf, Sf)
        bad = V <= 0
        if fixed is not None:
            fm, fc = fixed
            C[fm] = fc[fm]
            bad[fm] = False
        po = np.einsum("ij,ij->i", Sf, Cf - C[own]) <= 0
        pn = np.einsum("ij,ij->i", Sf[:nI], C[nei] - Cf[:nI]) <= 0
        bad[own[po]] = True
        bad[nei[pn]] = True
        if max_no is not None:
            hi = _nonorth(C, Cf, Sf, own, nei) > max_no
            bad[own[:nI][hi]] = True
            bad[nei[hi]] = True
        if max_sk is not None:
            fs, lim = max_sk
            hi = fs[quality.face_skewness(P, ff, Cf, Sf, C, own, nei, fs, lim) > lim]
            bad[own[hi]] = True
            bad[nei[hi[hi < nI]]] = True
        out |= bad
    return out


def _plane_groups(normals, tol=0.99):
    """distinct planes among unit normals (averaged within a group)"""
    groups = []
    for m in normals:
        for g in groups:
            c = np.dot(g[0], m)
            if abs(c) > tol:
                g.append(m if c > 0 else -m)
                break
        else:
            groups.append([m])
    out = []
    for g in groups:
        a = np.sum(g, 0)
        out.append(a / np.linalg.norm(a))
    return out


def _project(d, planes):
    """remove the components of d normal to the constraint planes"""
    if not planes:
        return d
    if len(planes) == 1:
        m = planes[0]
        return d - np.dot(d, m) * m
    if len(planes) == 2:
        t = np.cross(planes[0], planes[1])
        nt = np.linalg.norm(t)
        if nt < 1e-6:
            return d - np.dot(d, planes[0]) * planes[0]
        t /= nt
        return np.dot(d, t) * t
    return np.zeros(3)


def _projectors(cplanes, ids):
    """3x3 matrices removing the components normal to the constraint planes"""
    M = np.repeat(np.eye(3)[None], len(ids), 0)
    for k, p in enumerate(ids.tolist()):
        pl = cplanes[p]
        if len(pl) == 1:
            M[k] -= np.outer(pl[0], pl[0])
        elif len(pl) == 2:
            t = np.cross(pl[0], pl[1])
            nt = np.linalg.norm(t)
            M[k] = np.outer(t, t) / nt ** 2 if nt > 1e-6 else M[k] - np.outer(pl[0], pl[0])
        elif len(pl) > 2:
            M[k] = 0.0
    return M


def _constraint_planes(pid, nrm):
    """{point: [plane normals]} from (point id, unit face normal) pairs"""
    o = np.argsort(pid, kind="stable")
    pid, nrm = pid[o], nrm[o]
    u, st = np.unique(pid, return_index=True)
    en = np.append(st[1:], len(pid))
    return {int(p): _plane_groups(list(nrm[a:b])) for p, a, b in zip(u, st, en)}


def _gap_width(X, dirn, h, R, PO, nO):
    """distance along dirn from each point X to the nearest facing wall point ahead (inf
    if none within R): an obstacle point PO with normal nO counts when it lies ahead,
    within a cone around dirn (or 0.7 h laterally) and its normal faces back.
    The nearest-neighbour search widens until no candidate within the range can be missed."""
    nX, nPO = len(X), len(PO)
    X, dirn, h, R = (np.ascontiguousarray(a, float) for a in (X, dirn, h, R))
    PO, nO = np.ascontiguousarray(PO, float), np.ascontiguousarray(nO, float)
    width = np.full(nX, np.inf)
    if not nX or not nPO:
        return width

    def reach(w, hc):
        # candidates with along < w lie closer than this
        return np.sqrt(w * w + np.maximum(0.36 * w * w, 0.49 * hc * hc))

    tree = cKDTree(PO)
    todo = np.nonzero(R > 0)[0]
    k = 32
    while len(todo):
        kq = min(k, nPO)
        step = max(1, 4_000_000 // kq)
        left = []
        for a in range(0, len(todo), step):
            c = todo[a:a + step]
            h_ = h[c]
            dist, idx = tree.query(X[c], k=kq, distance_upper_bound=float(reach(R[c], h_).max()), workers=-1)
            dist, idx = dist.reshape(len(c), kq), idx.reshape(len(c), kq)
            width[c] = _core.gap_rows(X[c], dirn[c], h_, R[c], PO, nO, np.asarray(idx, np.int64))
            done = (idx[:, -1] >= nPO) | (dist[:, -1] >= reach(np.minimum(width[c], R[c]), h_))
            left.append(c[~done])
        todo = np.concatenate(left) if kq < nPO else np.zeros(0, np.int64)
        k *= 4
    return width


def _slide_pairs(PW, dirn, own_keys, CfL, mL, reach, hw, cos_max=0.84):
    """(wall point, layer face) pairs for the concave-corner slide: faces of another wall
    within reach with the point on their fluid side.  A face belongs to another wall when
    its fluid normal mL is at an angle to the point's extrusion direction and to the
    normals of all its own faces (|cos| < cos_max: a corner, not the same smoothly curved
    wall - also not for a point on the corner, whose own faces lie on both walls and whose
    direction already is the offset corner - and not a facing wall).
    Returns (w, f, s0, slide direction in the point's tangent plane, 1 / (direction . mL))."""
    nL = len(CfL)
    tree = cKDTree(CfL)
    lists = tree.query_ball_point(PW, reach, workers=-1)
    ln = np.fromiter(map(len, lists), np.int64, count=len(lists))
    pw = np.repeat(np.arange(len(PW)), ln)
    pf = np.fromiter(itertools.chain.from_iterable(lists), np.int64, count=int(ln.sum()))
    # not the point's own faces (own_keys is sorted), the point on the fluid side, the face
    # at an angle to the point's direction
    pw, pf, s0, c = _core.slide_candidates(pw, pf, np.asarray(own_keys, np.int64), *(
        np.ascontiguousarray(a, float) for a in (PW, CfL, mL, dirn, hw)), float(cos_max))
    m = mL[pf]
    ok = np.arange(len(pw))
    ow, of = own_keys // nL, own_keys % nL
    ow_s = np.argsort(ow, kind="stable")
    st = np.searchsorted(ow[ow_s], np.arange(len(PW) + 1))
    deg = st[1:] - st[:-1]
    for j in range(int(deg.max()) if len(deg) else 0):
        h = ok[deg[pw[ok]] > j]
        fo = of[ow_s[np.minimum(st[pw[h]] + j, len(ow) - 1)]]
        bad = ~(np.abs(np.einsum("ij,ij->i", m[h], mL[fo])) < cos_max)
        if bad.any():
            ok = np.setdiff1d(ok, h[bad], assume_unique=True)
    pw, pf, s0, m, c = pw[ok], pf[ok], np.maximum(s0[ok], 0.0), m[ok], c[ok]
    d = m - c[:, None] * dirn[pw]                   # in the point's tangent plane
    dn = np.linalg.norm(d, axis=1)                  # = d_unit . m
    return pw, pf, s0, d / dn[:, None], 1.0 / dn


def _slide(D, PW, T, cF, pairs, CfL, mL, radL, kap, proj, sweeps=6):
    """Concave corners: the moved wall point q = p + D of a point near another wall must
    stay clear of that wall's layers.  Where q is closer to the plane of a face f of the
    other wall than c_f + kap * s0 (c_f: layer thickness of f, s0: the original distance of
    p from that plane) and q projects onto f, q slides along its own wall (keeping its own
    clearance) away from f.  With kap < 1 the points within c_f / (1 - kap) of the corner
    keep their order: a fan instead of overlapping, inverted layer cells."""
    pw, pf, s0, d, inv = pairs
    if not len(pw):
        return D
    # (a sweep only changes the points it pushes: the next one looks at their pairs only)
    cur = np.nonzero((T[pw] > 0) & (cF[pf] > 0))[0]          # live pairs
    D = np.array(D, float)
    PW, CfL, mL = (np.ascontiguousarray(x, float) for x in (PW, CfL, mL))
    cF, radL, T = (np.ascontiguousarray(x, float) for x in (cF, radL, T))
    for _ in range(sweeps):
        # q = PW + D closer to the face plane than cF + kap s0 by need, projecting onto it
        a, need = _core.slide_sweep(cur, pw, pf, s0, PW, D, CfL, mL, cF, radL, T, float(kap))
        if not len(a):
            break
        amt = need * inv[a]
        o = np.lexsort((-amt, pw[a]))                 # largest push per point
        first = o[np.r_[True, pw[a][o][1:] != pw[a][o][:-1]]]
        sel = a[first]
        push = d[sel] * amt[first][:, None]
        for k in np.nonzero(np.isin(pw[sel], _proj_keys(proj)))[0].tolist():
            push[k] = _project(push[k], proj[int(pw[sel][k])])
        D[pw[sel]] += push
        moved = np.zeros(len(D), bool); moved[pw[sel]] = True
        cur = cur[moved[pw[cur]]]
    return D


def _proj_keys(proj):
    """the points of a {point: planes} dict, as an array"""
    return np.fromiter(proj.keys(), np.int64, count=len(proj))


def _merge_close_wall_points(mesh, names, tol, log, max_rounds=10):
    """Merge wall points of the layer patches that are closer than tol x the longest wall
    edge at either of them into one point (the one with the most wall faces).  Cutting
    leaves such near-duplicates along concave edges (an octree vertex snapped onto the edge
    next to a cut point): the zero-length edge between them has no direction, and the
    layer side face on it, or a sliver wall face along it, flips or gets an arbitrary
    normal.  Faces left with fewer than 3 points (zero area after the merge) are removed;
    points on other patches or face zones are not merged.
    A group of close points is left as it is where its merge would make a face touch
    itself, leave a cell with fewer than 4 faces, or make a cell invalid (volume not
    positive or below half of the original, a face pyramid not positive: a thin cell whose
    short edges all lie on the wall would collapse); the other groups are checked again.
    Returns (mesh, number of points merged away, number of faces removed)."""
    P = np.asarray(mesh["points"], float)
    nn = np.asarray(mesh["faces"][0], np.int64)
    vv = np.asarray(mesh["faces"][1], np.int64)
    own = np.asarray(mesh["owner"], np.int64)
    nei = np.asarray(mesh["neighbour"], np.int64)
    patches = mesh["patches"]
    nI, nF, nP = len(nei), len(nn), len(P)
    nC = int(max(own.max(), nei.max() if nI else 0)) + 1
    ptr = _ptr(nn)
    fid = np.repeat(np.arange(nF), nn)
    nxt = np.arange(len(vv)) + 1
    nxt[ptr[1:] - 1] = ptr[:-1]
    bpatch = np.full(nF, -1, np.int64)
    for k, p in enumerate(patches):
        bpatch[p["startFace"]:p["startFace"] + p["nFaces"]] = k
    lp = np.array([p["name"] in names for p in patches])
    is_lf = (bpatch >= 0) & lp[np.maximum(bpatch, 0)]
    # points that must stay: on other boundary faces or face zones
    fixed = np.zeros(nP, bool)
    fixed[vv[((bpatch >= 0) & ~is_lf)[fid]]] = True
    for fl, _ in (mesh.get("face_zones") or {}).values():
        fl = np.asarray(fl, np.int64)
        if len(fl):
            zf = np.zeros(nF, bool); zf[fl] = True
            fixed[vv[zf[fid]]] = True
    lw = is_lf[fid]
    a, b = vv[lw], vv[nxt][lw]
    elen = np.linalg.norm(P[a] - P[b], axis=1)
    hp = np.zeros(nP)
    np.maximum.at(hp, a, elen); np.maximum.at(hp, b, elen)
    short = (elen < tol * np.maximum(hp[a], hp[b])) & ~fixed[a] & ~fixed[b] & (a != b)
    if not short.any():
        return mesh, 0, 0
    _, lab = sparse.csgraph.connected_components(
        sparse.csr_matrix((np.ones(int(short.sum())), (a[short], b[short])), shape=(nP, nP)), directed=False)
    cnt = np.bincount(lab)
    nwf = np.bincount(vv[lw], minlength=nP)
    ok = cnt > 1                                      # groups still to be merged
    nei_f = np.concatenate([nei, np.full(nF - nI, -1)])
    V0 = None
    n_rej = 0
    # the faces without a merged point keep their points: what a merge changes is computed
    # at the faces with one (keepv: the points that stay, n2: their number per face)
    keepv0 = vv != vv[nxt]
    n20 = np.bincount(fid[keepv0], minlength=nF)

    def cell_vol(sel, n_f, rmap, keep_v):
        """centres and volumes of the cells sel from their faces (n_f: sizes per face, the
        points rmap[vv] (None: vv), of which keep_v), computed over these faces only (the
        same sums); also the faces, their centres and area vectors"""
        fs = np.nonzero(sel[own] | ((nei_f >= 0) & sel[np.maximum(nei_f, 0)]))[0]
        fs = fs[n_f[fs] >= 3]
        ix = _gather_idx(ptr, fs)
        ix = ix[keep_v[ix]]
        Cf, Sf = quality.face_geometry(P, quality.FlatFaces((n_f[fs], vv[ix] if rmap is None else rmap[vv[ix]])))
        C, V = quality.cell_geometry(nC, own[fs], nei[fs[fs < nI]], Cf, Sf)
        return fs, Cf, Sf, C, V

    for _ in range(max_rounds):
        mem = np.nonzero(ok[lab])[0]
        if not len(mem):
            log(f"addLayers: {n_rej} groups of close wall points left as they are (merging would"
                f" make a face or cell invalid)")
            return mesh, 0, 0
        o = np.lexsort((-nwf[mem], lab[mem]))
        lead = np.full(lab.max() + 1, -1, np.int64)
        lead[lab[mem][o][::-1]] = mem[o][::-1]
        repr_ = np.arange(nP)
        repr_[mem] = lead[lab[mem]]
        tf = np.unique(fid[ok[lab][vv]])                  # faces with a merged point
        ix = _gather_idx(ptr, tf)
        keepv = keepv0.copy()
        keepv[ix] = repr_[vv[ix]] != repr_[vv[nxt[ix]]]
        n2 = n20.copy()
        if len(tf):
            n2[tf] = np.add.reduceat(keepv[ix].astype(np.int64), np.concatenate([[0], np.cumsum(nn[tf])[:-1]]))
        fkeep = n2 >= 3
        badf = []
        for f in tf[fkeep[tf]].tolist():                  # a face must not touch itself
            q = repr_[vv[ptr[f]:ptr[f + 1]]][keepv[ptr[f]:ptr[f + 1]]]
            if len(np.unique(q)) != len(q):
                badf.append(f)
        nfc = np.bincount(own[fkeep], minlength=nC) + np.bincount(nei[fkeep[:nI]], minlength=nC)
        # the cells around the merged points stay valid
        cells = np.unique(np.concatenate([own[tf], nei_f[tf]]))
        cells = cells[cells >= 0]
        sel = np.zeros(nC, bool); sel[cells] = True
        if V0 is None:                                 # (the cells of the first round: all)
            V0 = cell_vol(sel, nn, None, np.ones(len(vv), bool))[4]
        fs, Cf, Sf, C, V = cell_vol(sel, n2, repr_, keepv)
        o2, ne2 = own[fs], nei[fs[fs < nI]]
        badc = np.zeros(nC, bool)
        badc[nfc < 4] = True
        badc |= sel & ((V <= 0) | (V < 0.5 * V0))
        po = np.einsum("ij,ij->i", Sf, Cf - C[o2]) <= 0
        pn = np.einsum("ij,ij->i", Sf[:len(ne2)], C[ne2] - Cf[:len(ne2)]) <= 0
        badc[o2[po & sel[o2]]] = True
        badc[ne2[pn & sel[ne2]]] = True
        if not len(badf) and not badc.any():
            break
        # leave the groups at the faces and cells that fail as they are
        fb = np.zeros(nF, bool)
        fb[badf] = True
        fb |= badc[own] | (badc[np.maximum(nei_f, 0)] & (nei_f >= 0))
        drop = np.unique(lab[vv[fb[fid]]])
        drop = drop[ok[drop]]
        n_rej += len(drop)
        ok[drop] = False
    else:
        log("addLayers: close wall points not merged (no valid merge found)")
        return mesh, 0, 0
    if n_rej:
        log(f"addLayers: {n_rej} groups of close wall points left as they are (merging would"
            f" make a face or cell invalid)")
    # rebuild: drop degenerate faces (order and patches kept), then unused points
    newf = np.cumsum(fkeep) - 1
    vv3 = repr_[vv][keepv & fkeep[fid]]
    used = np.zeros(nP, bool); used[vv3] = True
    pmap = np.cumsum(used) - 1
    out_p = []
    for k, p in enumerate(patches):
        s0, s1 = p["startFace"], p["startFace"] + p["nFaces"]
        out_p.append(dict(p, startFace=int(fkeep[:s0].sum()), nFaces=int(fkeep[s0:s1].sum())))
    fz = {}
    for name, (fl, flip) in (mesh.get("face_zones") or {}).items():
        fl = np.asarray(fl, np.int64); flip = np.asarray(flip, bool)
        k = fkeep[fl]
        fz[name] = (newf[fl[k]], flip[k])
    out = dict(mesh, points=P[used], faces=(n2[fkeep], pmap[vv3]), owner=own[fkeep],
               neighbour=nei[fkeep[:nI]], patches=out_p, face_zones=fz)
    return out, int(len(mem) - ok.sum()), int((~fkeep).sum())


# the angle in degrees up to which the faces of one cell on a layer patch are joined
LAYER_WALL_ANGLE = 5.0


def _join_layer_walls(mesh, names, log):
    """Join the faces of one cell on the patches names where they fold by up to LAYER_WALL_ANGLE
    (mesher.merge_coplanar_wall_faces).  The mesh keeps those of curved walls apart (#180), but
    the small ones have their centre far off the cell centre's normal: layers on them would go
    over maxNonOrtho, and the layers end there and around.  Returns the mesh (the same object
    when nothing was joined)."""
    from .mesher import merge_coplanar_wall_faces
    nn = np.asarray(mesh["faces"][0], np.int64)
    vv = np.asarray(mesh["faces"][1], np.int64)
    own = np.asarray(mesh["owner"], np.int64)
    nI = len(mesh["neighbour"])
    if any(len(fl) and np.max(fl) >= nI for fl, _ in (mesh.get("face_zones") or {}).values()):
        return mesh                       # a zone of wall faces: left as it is
    P, ptr = np.asarray(mesh["points"], float), _ptr(nn)
    N, V, O, out_p, start, joined = [nn[:nI]], [vv[:ptr[nI]]], [own[:nI]], [], nI, 0
    for p in mesh["patches"]:
        f0, f1 = p["startFace"], p["startFace"] + p["nFaces"]
        n, v, o, nj = nn[f0:f1], vv[ptr[f0]:ptr[f1]], own[f0:f1], 0
        if p["name"] in names and f1 > f0:
            n, v, o, _, nj = merge_coplanar_wall_faces(P, n, v, o, 0, [dict(p, startFace=0)], LAYER_WALL_ANGLE)
        N.append(n); V.append(v); O.append(o)
        out_p.append(dict(p, startFace=int(start), nFaces=len(n)))
        start += len(n)
        joined += nj
    if not joined:
        return mesh
    log(f"addLayers: {joined} wall faces joined to their neighbour in the same cell")
    v = np.concatenate(V)
    used = np.zeros(len(P), bool); used[v] = True
    return dict(mesh, points=P[used], faces=(np.concatenate(N), (np.cumsum(used) - 1)[v]), owner=np.concatenate(O),
                patches=out_p)


PATCH_KEYS = ("nLayers", "expansionRatio", "finalLayerThickness", "firstLayerThickness", "yPlus")
THICKNESS_KEYS = ("finalLayerThickness", "firstLayerThickness", "yPlus")   # one of them sets the layers
YPLUS_KEYS = ("target", "velocity", "length", "nu")
YPLUS_MIN_RE = 1e3     # below it Cf of the formula grows without bound (and has no value under Re 2.1)


def first_layer_for_yplus(yp):
    """the layer at the wall for a target y+ (yp: {target, velocity, length, nu}), from the
    skin friction of a turbulent flat plate of that length (Schlichting):

        Re = U L / nu,  Cf = (2 log10 Re - 0.65)^-2.3,  u_tau = U sqrt(Cf / 2)

    y+ is taken at the centre of the cell at the wall (as OpenFOAM's yPlus does), at
    y = target nu / u_tau from the wall, so the layer is 2 y thick.  -> dict with Re, Cf,
    uTau, wallDistance (y) and firstLayerThickness"""
    yt, U, L, nu = (float(yp[k]) for k in YPLUS_KEYS)
    Re = U * L / nu
    if not Re >= YPLUS_MIN_RE:
        raise ValueError(f"addLayers.yPlus: Re = velocity length / nu is {Re:.3g}; the turbulent"
                         f" flat-plate formula needs Re of at least {YPLUS_MIN_RE:g}")
    Cf = (2.0 * np.log10(Re) - 0.65) ** -2.3
    ut = U * np.sqrt(0.5 * Cf)
    y = yt * nu / ut
    return {"target": yt, "velocity": U, "length": L, "nu": nu, "Re": float(Re), "Cf": float(Cf),
            "uTau": float(ut), "wallDistance": float(y), "firstLayerThickness": float(2.0 * y)}


def _final_thickness(s, n, r):
    """(the thickness of the innermost layer, the yPlus figures or None) of the settings s
    with n layers of ratio r: from yPlus (metres), firstLayerThickness or finalLayerThickness"""
    if s.get("yPlus"):
        yp = first_layer_for_yplus(s["yPlus"])
        return yp["firstLayerThickness"] * r ** (n - 1), yp
    if s.get("firstLayerThickness") is not None:
        return float(s["firstLayerThickness"]) * r ** (n - 1), None
    return float(s["finalLayerThickness"]), None


def _hashable(v):
    # a dict is yPlus: its four values only (comment keys may hold lists)
    return tuple(v.get(k) for k in YPLUS_KEYS) if isinstance(v, dict) else v


def patch_settings(spec, names):
    """the layer settings of each patch: those of addLayers, with its patchLayers entry on
    top.  An entry's firstLayerThickness replaces finalLayerThickness and the other way
    round.  -> [(settings, [patch names])], patches with the same settings together, in
    the order of names"""
    base = {k: v for k, v in (spec or {}).items() if k not in ("patchLayers", "patches")}
    groups = {}
    for n in names:
        e = dict(base)
        o = dict(((spec or {}).get("patchLayers") or {}).get(n) or {})
        for k in THICKNESS_KEYS:
            if k in o:
                for k2 in THICKNESS_KEYS:
                    if k2 != k:
                        e.pop(k2, None)
        if isinstance(o.get("yPlus"), dict) and isinstance(base.get("yPlus"), dict):
            o["yPlus"] = dict(base["yPlus"], **o["yPlus"])      # the entry's values over addLayers'
        e.update(o)
        key = tuple(_hashable(e.get(k)) for k in PATCH_KEYS)
        groups.setdefault(key, (e, []))[1].append(n)
    return list(groups.values())


def add_layers(mesh, spec=None, log=print):
    """mesh: dict(points, faces=(sizes, flat), owner, neighbour, patches,
    cell_zones={name: cells}, face_zones={name: (faces, flip)}).  Returns a new dict.

    With patchLayers, the patches with the same settings get their layers together, one
    group after the other, the thickest first (the walls of a later group extrude the layers
    of an earlier one where they meet, and leave them as they are elsewhere); layer_thickness
    is that of the last group, layer_passes those of all."""
    pl = (spec or {}).get("patchLayers") or {}
    if (spec or {}).get("_joinWalls", True):
        on = (spec or {}).get("patches") or [p["name"] for p in mesh["patches"] if p["type"] == "wall"]
        mesh = _join_layer_walls(mesh, set(on) | set(pl), log)
    if not pl:
        out = _add_layers(mesh, spec, log)
        if out is not mesh:
            yp = out.pop("_yplus_pass", None)
            out["layer_yplus"] = [yp] if yp else []
            out["layer_stats"] = [out.pop("_layer_stats")]
        return out
    names = (spec or {}).get("patches") or [p["name"] for p in mesh["patches"] if p["type"] == "wall"]
    names = list(names) + [n for n in pl if n not in names]
    out, passes, yps, sts = mesh, [], [], []
    mw = float((spec or {}).get("mergeWallPoints", DEFAULTS["mergeWallPoints"]) or 0)
    if mw:
        # once for all the patches: a later merge would renumber the points kept below
        res = _merge_close_wall_points(out, names, mw, log)
        if res[1]:
            out = res[0]
            log(f"addLayers: merged {res[1]} wall points closer than {mw:g} x the local edge length into"
                f" their neighbour ({res[2]} degenerate faces removed)")
    keep = np.zeros(len(out["points"]), bool)

    groups = patch_settings(spec, names)
    # with relative sizes, a yPlus group (metres) is compared with the others at the median
    # size of the cells at their walls; without yPlus the relative totals as they are
    mixed = (bool(dict(DEFAULTS, **(spec or {}))["relativeSizes"])
             and len({bool(e.get("yPlus")) for e, _ in groups}) > 1)

    def total(e, ns):
        g = dict(DEFAULTS, **e)
        n, r = int(g["nLayers"]), float(g["expansionRatio"])
        t = _final_thickness(g, n, r)[0] * sum(r ** -k for k in range(n))
        return t * _wall_cell_size(out, ns) if mixed and not g.get("yPlus") else t

    # the thickest layers first: a later group cannot compress the layers kept before it
    for e, ns in sorted(groups, key=lambda g_: -total(*g_)):
        e = dict(e, patches=ns, mergeWallPoints=0, _keep=keep)
        log(f"addLayers: patches {ns}: " + ", ".join(
            f"{k} {e[k]:g}" if not isinstance(e[k], dict) else f"{k} " + json.dumps(e[k])
            for k in PATCH_KEYS if e.get(k) is not None))
        n0 = len(out["points"])
        res = _add_layers(out, e, log)
        if res is out:
            continue                      # no faces on these patches (unknown names): nothing done
        res["layer_relaxed"] = res.get("layer_relaxed", 0) + out.get("layer_relaxed", 0)  # earlier groups too
        out = res
        passes.append(out["layer_thickness"])
        yp = res.pop("_yplus_pass", None)
        if yp:
            yps.append(yp)
        sts.append(res.pop("_layer_stats"))
        # the layers made so far keep their shape: their points stay out of the interior
        # band of the later groups (new points, and the wall points moved to the layer top)
        keep = np.concatenate([keep, np.ones(len(out["points"]) - n0, bool)])
        keep[out["layer_thickness"]["points"]] = True
    out["layer_passes"] = passes
    out["layer_yplus"] = yps
    out["layer_stats"] = sts
    return out


RATIO_OVER = (10, 100, 1000)


def _ratio_stats(r, at):
    """median, 95th percentile and largest of the thickness ratios r, where the largest is,
    and the faces over 10, 100 and 1000 (over, v2.4.1, #111)"""
    if not len(r):
        return None
    i = int(np.argmax(r))
    return {"faces": int(len(r)), "median": float(np.median(r)), "p95": float(np.percentile(r, 95)),
            "max": float(r[i]), "maxAt": [round(float(x), 6) for x in at[i]],
            "over": {str(t): int(np.sum(r > t)) for t in RATIO_OVER}}


def layer_report(stats, geom=None):
    """the layers of a mesh for the JSON report: stats the layer_stats of add_layers (one per
    group of patches), geom (owner, neighbour, C, Cf, Sf) of the final mesh, or None.

    coverage: the wall points with layers of full thickness, reduced ones and none (fractions;
    a point is counted in each group it belongs to).  thicknessRatio: at each layer face, the
    thickness of the cell outside the layers over that of the outermost layer cell, both as
    twice the distance of their centre from the face along its normal (1 to expansionRatio is
    a smooth transition).  With the cell volumes (a sixth item of geom), thicknessRatio.worst
    lists the faces of the largest ratios (v2.4.1, #111): the ratio, where, the patch, the cells
    (outside, outermost layer), their thicknesses and volume ratio (layer over outside)."""
    def frac(c):
        n = max(c["wallPoints"], 1)
        return {"wallPoints": c["wallPoints"], "full": round(c["full"] / n, 4),
                "reduced": round(c["reduced"] / n, 4), "none": round(c["none"] / n, 4)}

    tot = {k: sum(st[k] for st in stats) for k in ("wallPoints", "full", "reduced", "none")}
    rep = {"layerCells": sum(st["layerCells"] for st in stats), "coverage": frac(tot), "patches": {}}
    if all("seconds" in st for st in stats):
        # the time of the layers: setup, the validity iterations and the result (summed over
        # the groups of patches), and the number of iterations
        rep["seconds"] = {k: round(sum(st["seconds"][k] for st in stats), 3) for k in ("setup", "iterations", "result")}
        rep["iterations"] = int(sum(st["iterations"] for st in stats))
    for st in stats:
        for name, c in st["patches"].items():
            rep["patches"][name] = dict(nLayers=st["nLayers"], coverage=frac(c))
    if geom is None:
        return rep
    own, nei, C, Cf, Sf = geom[:5]
    V = geom[5] if len(geom) > 5 else None
    own = np.asarray(own, np.int64)
    nei = np.asarray(nei, np.int64)
    nI, nC = len(nei), len(C)
    key = own[:nI] * nC + nei
    srt = np.argsort(key, kind="stable")
    rs, ats, names, cells, thick = [], [], [], [], []
    for st in stats:
        q = st["_outer"] * nC + st["_last"]
        pos = np.clip(np.searchsorted(key[srt], q), 0, max(nI - 1, 0))
        ok = key[srt][pos] == q if nI else np.zeros(len(q), bool)
        f = srt[pos[ok]]
        n = Sf[f] / np.maximum(np.linalg.norm(Sf[f], axis=1), 1e-300)[:, None]
        a = np.abs(np.einsum("ij,ij->i", C[st["_outer"][ok]] - Cf[f], n))
        b = np.abs(np.einsum("ij,ij->i", Cf[f] - C[st["_last"][ok]], n))
        rs.append(a / np.maximum(b, 1e-300))
        ats.append(Cf[f])
        names.append(np.asarray(st["_names"], object)[st["_patch"][ok]] if ok.any() else np.zeros(0, object))
        cells.append(np.stack([st["_outer"][ok], st["_last"][ok]], 1))
        thick.append(np.stack([2 * a, 2 * b], 1))
    r, at, nm = np.concatenate(rs), np.concatenate(ats), np.concatenate(names)
    rep["thicknessRatio"] = _ratio_stats(r, at)
    if rep["thicknessRatio"] is not None and V is not None:
        cl, th = np.concatenate(cells), np.concatenate(thick)
        top = np.argsort(-r, kind="stable")[:10]
        rep["thicknessRatio"]["worst"] = [
            {"ratio": float(r[i]), "at": [round(float(x), 6) for x in at[i]], "patch": str(nm[i]),
             "cells": [int(cl[i, 0]), int(cl[i, 1])], "thickness": [float(th[i, 0]), float(th[i, 1])],
             "volumeRatio": float(V[cl[i, 1]] / V[cl[i, 0]]) if V[cl[i, 0]] > 0 else None}
            for i in top.tolist()]
    for name, p in rep["patches"].items():
        m = nm == name
        p["thicknessRatio"] = _ratio_stats(r[m], at[m])
    return rep


def _wall_cell_size(mesh, names):
    """the median of the largest extent of the cells at the faces of the patches names
    (the cell size that relative layer thicknesses are taken from); 0 without such faces"""
    nn = np.asarray(mesh["faces"][0], np.int64)
    vv = np.asarray(mesh["faces"][1], np.int64)
    own = np.asarray(mesh["owner"], np.int64)
    nei = np.asarray(mesh["neighbour"], np.int64)
    P = np.asarray(mesh["points"], float)
    fw = [np.arange(p["startFace"], p["startFace"] + p["nFaces"]) for p in mesh["patches"] if p["name"] in names]
    fw = np.concatenate(fw) if fw else np.zeros(0, np.int64)
    if not len(fw):
        return 0.0
    nC = int(max(own.max(), nei.max() if len(nei) else 0)) + 1
    cmap = np.full(nC, -1, np.int64)
    uc = np.unique(own[fw])
    cmap[uc] = np.arange(len(uc))
    ptr = _ptr(nn)
    lo = np.full((len(uc), 3), np.inf); hi = np.full((len(uc), 3), -np.inf)
    for side in (own, nei):
        f = np.nonzero(cmap[side] >= 0)[0]
        k = np.repeat(cmap[side[f]], nn[f])
        pv = P[vv[_gather_idx(ptr, f)]]
        np.minimum.at(lo, k, pv); np.maximum.at(hi, k, pv)
    return float(np.median((hi - lo).max(1)))


@paused_gc
def _add_layers(mesh, spec=None, log=print):
    t0 = time.time()
    s = dict(DEFAULTS)
    s.update(spec or {})
    if s["mergeWallPoints"]:
        names0 = s["patches"] or [p["name"] for p in mesh["patches"] if p["type"] == "wall"]
        res = _merge_close_wall_points(mesh, names0, float(s["mergeWallPoints"]), log)
        if res[1]:
            mesh = res[0]
            log(f"addLayers: merged {res[1]} wall points closer than {float(s['mergeWallPoints']):g} x the"
                f" local edge length into their neighbour ({res[2]} degenerate faces removed)")
    N = int(s["nLayers"])
    r = float(s["expansionRatio"])
    P0 = np.asarray(mesh["points"], float)
    nn = np.asarray(mesh["faces"][0], np.int64)
    vv = np.asarray(mesh["faces"][1], np.int64)
    own = np.asarray(mesh["owner"], np.int64)
    nei = np.asarray(mesh["neighbour"], np.int64)
    patches = mesh["patches"]
    cell_zones = mesh.get("cell_zones") or {}
    face_zones = mesh.get("face_zones") or {}
    nI, nF, nP0 = len(nei), len(nn), len(P0)
    nC = int(max(own.max(), nei.max() if nI else 0)) + 1
    ptr = _ptr(nn)

    names = s["patches"] or [p["name"] for p in patches if p["type"] == "wall"]
    bpatch = np.full(nF, -1, np.int64)
    for k, p in enumerate(patches):
        bpatch[p["startFace"]:p["startFace"] + p["nFaces"]] = k
    lp = np.array([p["name"] in names for p in patches])
    is_lf = np.zeros(nF, bool)
    is_lf[nI:] = lp[bpatch[nI:]]
    Lf = np.nonzero(is_lf)[0]
    if not len(Lf):
        log("addLayers: no faces on the layer patches")
        return mesh
    ff = quality.FlatFaces((nn, vv))
    Cf, Sf = quality.face_geometry(P0, ff)
    nf_unit = Sf / np.maximum(np.linalg.norm(Sf, axis=1), 1e-300)[:, None]

    # ---------------------------------------------------------------- wall points
    lfn = nn[Lf]
    lfv = vv[_gather_idx(ptr, Lf)]
    lpos = np.full(nF, -1, np.int64); lpos[Lf] = np.arange(len(Lf))
    lff = np.repeat(np.arange(len(Lf)), lfn)              # layer face index per vertex
    nfv = nf_unit[Lf][lff]                                 # its unit normal
    W = unique(lfv)
    widx = np.full(nP0, -1, np.int64)
    widx[W] = np.arange(len(W))
    nW = len(W)
    lfw = widx[lfv]
    npn = np.zeros((nW, 3))
    np.add.at(npn, lfw, Sf[Lf][lff])                      # area weighted
    npn /= np.maximum(np.linalg.norm(npn, axis=1), 1e-300)[:, None]
    # at edges and corners the area weighting follows the largest face (a big face on one
    # side tilts the normal away from the bisector, and the corner point then moves too
    # far off one wall and too little off the other): where the faces lie in distinct
    # planes, use the offset corner x with n_i . x = 1 for every plane
    cfa = np.ones(nW)
    np.minimum.at(cfa, lfw, np.einsum("ij,ij->i", npn[lfw], nfv))
    multi = np.nonzero(cfa < 0.97)[0]
    if len(multi):
        o = np.argsort(lfw, kind="stable")
        st = np.searchsorted(lfw[o], np.arange(nW + 1))
        for w in multi.tolist():
            G = np.array(_plane_groups(list(nfv[o[st[w]:st[w + 1]]]), tol=0.97))
            if len(G) < 2:
                continue
            x = np.linalg.lstsq(G, np.ones(len(G)), rcond=None)[0]
            nx = np.linalg.norm(x)
            if nx > 0 and np.all(G @ (x / nx) > 0):
                npn[w] = x / nx
    cmin = np.ones(nW)
    np.minimum.at(cmin, lfw, np.einsum("ij,ij->i", npn[lfw], nfv))

    # interior points: band of nRings edges around the wall points (point graph)
    isw = widx >= 0
    nR = int(s["nRings"])
    ea, eb = vv, vv[ff.nxt]                 # the edges of the faces (most of them twice)
    near = isw.copy()                       # within nRings edges of a wall point
    for _ in range(nR):
        on = near[ea] | near[eb]
        near[ea[on]] = True
        near[eb[on]] = True
    # The graph of the edges with a point near the walls: the rows of those points are
    # those of the graph of all edges (their entries in the same order).  The search for
    # the wall points near a bad cell (rings() below, at most nRings + 1 edges) only
    # follows edges with a point near the walls too.
    on = near[ea] | near[eb]
    ea, eb = ea[on], eb[on]
    ek = unique(np.minimum(ea, eb) * nP0 + np.maximum(ea, eb))
    ea, eb = ek // nP0, ek % nP0
    del on, ek
    # conductance 1 / edge length: the displacement decays linearly with the distance,
    # and thin cells at the wall (short edges) move almost rigidly with it.  Edges shorter
    # than 1e-12 x the longest edge of the mesh count as that long: when one of these may
    # be, the longest edge is found among all edges.
    elen = np.linalg.norm(P0[ea] - P0[eb], axis=1)
    if len(elen) and elen.min() < 1e-12 * float(np.linalg.norm(P0.max(0) - P0.min(0))):
        fa_, fb_ = np.minimum(vv, vv[ff.nxt]), np.maximum(vv, vv[ff.nxt])
        ek = unique(fa_ * nP0 + fb_)
        lmax = float(np.max(np.linalg.norm(P0[ek // nP0] - P0[ek % nP0], axis=1)))
        del fa_, fb_, ek
    else:
        lmax = float(np.max(elen)) if len(elen) else 0.0
    ew = 1.0 / np.maximum(elen, 1e-12 * lmax)
    adj = sparse.csr_matrix((np.concatenate([ew, ew]), (np.concatenate([ea, eb]), np.concatenate([eb, ea]))),
                            shape=(nP0, nP0))
    deg = np.asarray(adj.sum(1)).ravel()

    def rings(mask, k):
        m = mask.astype(float)
        for _ in range(k):
            m = np.maximum(m, (adj @ m > 0).astype(float))
        return m > 0

    inb = near & ~isw
    if s.get("_keep") is not None:
        inb &= ~np.asarray(s["_keep"], bool)       # the layers of earlier patch groups stay
    band = np.nonzero(inb)[0]

    # constraint surfaces: boundary faces without layers, face zones
    cfaces = [np.nonzero((bpatch >= 0) & ~is_lf)[0]]
    for fl, _ in face_zones.values():
        cfaces.append(np.asarray(fl, np.int64))
    cfaces = unique(np.concatenate(cfaces)) if cfaces else np.zeros(0, np.int64)
    cidx = _gather_idx(ptr, cfaces)
    # (only the points that can move need them: the wall points and the band)
    cidx = cidx[(isw | inb)[vv[cidx]]]
    cplanes = _constraint_planes(vv[cidx], nf_unit[ff.fid[cidx]])

    # extrusion direction (inwards), projected onto the constraint planes
    dirn = -npn.copy()
    ok_dir = cmin >= float(s["minNormalCos"])
    for w in np.nonzero(np.isin(W, list(cplanes.keys())))[0].tolist():
        d = _project(dirn[w], cplanes[int(W[w])])
        nd = np.linalg.norm(d)
        if nd < 0.3:
            ok_dir[w] = False
        else:
            dirn[w] = d / nd
    # boundary edges of more than two boundary faces (two walls touching along an edge, a
    # pinch): the side faces of the layers pair the faces across each edge, which is not
    # unique there, and the cells would be left open; the layers end at those points
    bix = np.arange(ptr[nI], ptr[nF])
    ba_, bb_ = vv[bix], vv[ff.nxt[bix]]
    bek, bcnt = np.unique(np.minimum(ba_, bb_) * (nP0 + 1) + np.maximum(ba_, bb_), return_counts=True)
    nme = bek[bcnt > 2]
    if len(nme):
        pw = widx[np.concatenate([nme // (nP0 + 1), nme % (nP0 + 1)])]
        pw = np.unique(pw[pw >= 0])
        ok_dir[pw] = False
        log(f"addLayers: {len(nme)} boundary edges of more than two faces (walls touching):"
            f" no layers at their {len(pw)} wall points")

    # at corners the point moves along the bisector: T / cos keeps the layer thickness T
    # normal to every face around it (the offset surface of the corner)
    cdir = np.ones(nW)
    np.minimum.at(cdir, lfw, -np.einsum("ij,ij->i", dirn[lfw], nfv))
    stretch = 1.0 / np.clip(cdir, 0.5, 1.0) if s["cornerStretch"] else np.ones(nW)

    # local cell size: max extent of the cells at the wall (min over the point's faces)
    oc = own[Lf]
    uc, inv = np.unique(oc, return_inverse=True)
    cmap = np.full(nC, -1, np.int64); cmap[uc] = np.arange(len(uc))
    fsel = np.nonzero((cmap[own] >= 0) | (np.concatenate([cmap[nei], np.full(nF - nI, -1)]) >= 0))[0]
    lo = np.full((len(uc), 3), np.inf); hi = np.full((len(uc), 3), -np.inf)
    ks, pvs = [], []
    for side in (own, np.concatenate([nei, np.full(nF - nI, -1)])):
        fs_ = fsel[cmap[np.maximum(side[fsel], 0)] >= 0]
        fs_ = fs_[side[fs_] >= 0]
        ks.append(np.repeat(cmap[side[fs_]], nn[fs_]))
        pvs.append(vv[_gather_idx(ptr, fs_)])
    # (np.minimum.at / np.maximum.at by groups of the sorted cells)
    k = np.concatenate(ks)
    o = np.argsort(k, kind="stable")
    u, st = np.unique(k[o], return_index=True)
    if len(u):
        pv = P0[np.concatenate(pvs)[o]]
        lo[u] = np.minimum.reduceat(pv, st, axis=0); hi[u] = np.maximum.reduceat(pv, st, axis=0)
    del ks, pvs, k, o
    hcell = (hi - lo).max(1)
    hw = np.full(nW, np.inf)
    np.minimum.at(hw, lfw, hcell[inv][lff])
    scale = hw if s["relativeSizes"] else np.ones(nW)

    gsum = float(sum(r ** -(N - 1 - j) for j in range(N)))
    # the layer at the wall is tfin r^-(N-1) thick (frac below); from yPlus in metres
    tfin, yp = _final_thickness(s, N, r)
    if yp is not None:
        log(f"addLayers: yPlus {yp['target']:g} (velocity {yp['velocity']:g}, length {yp['length']:g},"
            f" nu {yp['nu']:g}): Re {yp['Re']:.4g}, Cf {yp['Cf']:.4g} (turbulent flat plate),"
            f" u_tau {yp['uTau']:.4g}; first cell centre {yp['wallDistance']:.4g} from the wall,"
            f" first layer {yp['firstLayerThickness']:.4g} thick")
        if yp["Re"] < 5e5:
            log(f"addLayers: yPlus: Re {yp['Re']:.4g} is below 5e5, where a flat plate is often still"
                " laminar (the formula is for a turbulent boundary layer)")
    T = np.where(ok_dir, tfin * gsum * (np.ones(nW) if yp is not None else scale), 0.0)
    T_target = T.copy()
    T_full = T.copy()                         # the target before the narrow gaps cut it
    gf = s["maxGapFraction"]
    if gf:
        # narrow gaps: the layers from facing walls would meet; limit each side to a
        # fraction of the distance to the opposite wall (measured along the extrusion
        # direction to the wall points ahead whose own normal faces back).  The facing
        # wall may be any wall patch, also one without layers.  The point moves by
        # T * stretch, so that displacement is what the limit applies to.
        wp = np.array([p["type"] == "wall" for p in patches])
        wf = np.nonzero(is_lf | ((bpatch >= 0) & wp[bpatch]))[0]
        wfn = nn[wf]
        wfv = vv[_gather_idx(ptr, wf)]
        O, oinv = np.unique(wfv, return_inverse=True)
        onrm = np.zeros((len(O), 3))
        np.add.at(onrm, oinv, Sf[wf][np.repeat(np.arange(len(wf)), wfn)])
        onrm /= np.maximum(np.linalg.norm(onrm, axis=1), 1e-300)[:, None]
        width = _gap_width(P0[W], dirn, hw, T * stretch / float(gf), P0[O], onrm)
        lim = float(gf) * width / stretch
        ng = int(((lim < T) & (T > 0)).sum())
        T = np.minimum(T, lim)
        T_target = T.copy()
        log(f"addLayers: {ng} wall points in narrow gaps, thickness limited to {gf:g} x the gap")
    # minThickness follows relativeSizes; left out with absolute sizes it stays relative to
    # the cell size (the default 0.05 read as a length would drop every layer thinner than it)
    rel_min = s["relativeSizes"] or "minThickness" not in (spec or {})
    tmin = float(s["minThickness"]) * (hw if rel_min else np.ones(nW))
    kap = s["concaveSlide"]
    slide = None
    if kap is not None:
        # concave corners: the layers of the two walls overlap near the corner, where a
        # point of one wall moving along its normal ends up behind the corner point (which
        # moves T / cos along the bisector) and the layer cells between them invert
        CfL, mL = Cf[Lf], -nf_unit[Lf]
        radL = np.zeros(len(Lf))
        np.maximum.at(radL, lff, np.linalg.norm(P0[lfv] - CfL[lff], axis=1))
        reach = 2.0 * T * stretch + 2.0 * np.where(np.isfinite(hw), hw, 0.0)
        pairs = _slide_pairs(P0[W], dirn, unique(lfw * len(Lf) + lff), CfL, mL, reach, hw)
        proj = {int(w): cplanes[int(W[w])] for w in np.unique(pairs[0]).tolist() if int(W[w]) in cplanes}
        slide = (pairs, CfL, mL, radL, float(kap), proj)
        log(f"addLayers: {len(np.unique(pairs[0]))} wall points near concave corners may slide along their wall")
    frac = np.concatenate([[0.0], np.cumsum([r ** -(N - 1 - j) for j in range(N)])]) / gsum

    # the band rows split into the band columns (iterated) and the wall columns (fixed in
    # one smoothing); the points beyond the band stay at zero
    adjB = adj[band]
    A_bb = adjB[:, band].tocsr()
    A_bw = adjB[:, W].tocsr()
    del adjB
    bb_ptr = A_bb.indptr.astype(np.int64)
    bb_idx = A_bb.indices.astype(np.int64)
    degB = deg[band]
    bpos = np.full(nP0, -1, np.int64); bpos[band] = np.arange(len(band))
    cb = np.array([p for p in band.tolist() if p in cplanes], np.int64)
    projB = _projectors(cplanes, cb)
    cbB = bpos[cb]
    log(f"addLayers: {len(Lf)} wall faces on {names}, {nW} wall points,"
        f" {int((~ok_dir).sum())} collapsed (sharp edges), {len(band)} interior points displaced")

    def interior(Dw):
        """Laplacian smoothing of the displacement in the band (Jacobi, starting from
        zero), wall fixed"""
        cw = A_bw @ Dw
        ns = int(s["nSmooth"])
        return _core.jacobi_band(bb_ptr, bb_idx, A_bb.data, cw, degB, cbB, projB, ns)

    C0, V0 = quality.cell_geometry(nC, own, nei, Cf, Sf)
    # skewness limit (checkMesh warns above 4): maxSkewness, or for faces of the original
    # mesh their own value + 0.2
    skmax = s["maxSkewness"]

    # Only the cells with a point that can move (wall points, band) change shape.  The
    # validity iterations evaluate those, the layer cells and the faces around them; the
    # cells across those faces keep their centres.  The faces between two fixed cells
    # keep their flags, evaluated here once (their non-orthogonality cannot break its
    # limit, their own value + 2 deg).
    moved0 = isw.copy(); moved0[band] = True
    o_nei0 = np.concatenate([nei, np.full(nF - nI, -1)])
    fmv = np.logical_or.reduceat(moved0[vv], ptr[:-1])
    dyn = np.zeros(nC, bool)
    dyn[own[fmv]] = True
    dyn[o_nei0[fmv & (o_nei0 >= 0)]] = True
    fdyn = dyn[own] | ((o_nei0 >= 0) & dyn[np.maximum(o_nei0, 0)])
    Fd = np.nonzero(fdyn)[0]
    bad_fixed = (V0 <= 0) & ~dyn
    bad_fixed[own[~fdyn & (np.einsum("ij,ij->i", Sf, Cf - C0[own]) <= 0)]] = True
    bad_fixed[nei[~fdyn[:nI] & (np.einsum("ij,ij->i", Sf[:nI], C0[nei] - Cf[:nI]) <= 0)]] = True
    # the faces Fd without a point that can move keep their centre and area vector
    known_d = (~fmv[Fd], Cf[Fd], Sf[Fd])
    del fmv, fdyn, V0
    # limits of the faces Fd (the internal ones first).  Non-orthogonality: maxNonOrtho, or
    # for faces of the original mesh their own value + 2 deg (only what the layers make
    # worse counts)
    nFdI = int(np.searchsorted(Fd, nI))
    lim_d = np.full(len(Fd), float(s["maxNonOrtho"]))
    lim_d[:nFdI] = np.maximum(lim_d[:nFdI], _nonorth_at(C0, Cf, Sf, own, nei, Fd[:nFdI]) + 2.0)
    fpos_d = np.searchsorted(Fd, Lf)                    # the layer faces among them
    if s["wallNonOrthMargin"] is not None:
        # wall faces become internal faces to the layers; their angle stays close to the
        # angle between the face normal and (face centre - cell centre) of the cut cell
        dw = Cf[Lf] - C0[own[Lf]]
        cw = np.einsum("ij,ij->i", dw, nf_unit[Lf]) / np.maximum(np.linalg.norm(dw, axis=1), 1e-300)
        lim_d[fpos_d] = np.maximum(lim_d[fpos_d], np.degrees(np.arccos(np.clip(cw, -1, 1)))
                                   + float(s["wallNonOrthMargin"]))
    if skmax is not None:
        # (faces whose bound is below the limit get the bound: they end at skmax all the same)
        sk_d = np.maximum(float(skmax), quality.face_skewness(P0, ff, Cf, Sf, C0, own, nei, Fd,
                                                              limit=float(skmax) - 0.2 - 1e-6) + 0.2)
    # The iterations number the cells and points of the faces Fd on their own (the layer
    # cells and points after them): the same arithmetic, over far fewer cells and points
    # than the mesh has.
    o_d0, ne_d0 = own[Fd], o_nei0[Fd]
    cells_d = unique(np.concatenate([o_d0, ne_d0[ne_d0 >= 0]]))
    nCd = len(cells_d)
    cmap_d = np.full(nC, -1, np.int64); cmap_d[cells_d] = np.arange(nCd)
    v_d0 = vv[_gather_idx(ptr, Fd)]
    pts_d = unique(v_d0)
    nPd = len(pts_d)
    pmap_d = np.full(nP0, -1, np.int64); pmap_d[pts_d] = np.arange(nPd)
    base_ne = np.where(ne_d0 >= 0, cmap_d[np.maximum(ne_d0, 0)], -1)
    # the faces of an iteration: the faces Fd, then the layer faces (up to N per wall face
    # and N per edge of a wall face, of up to 4 points)
    nb_d, nvb_d = len(Fd), len(v_d0)
    cap = N * (len(Lf) + len(lfw))
    buf_n = np.empty(nb_d + cap, np.int64); buf_n[:nb_d] = nn[Fd]
    buf_v = np.empty(nvb_d + 5 * N * len(lfw), np.int64); buf_v[:nvb_d] = pmap_d[v_d0]
    buf_o = np.empty(nb_d + cap, np.int64); buf_o[:nb_d] = cmap_d[o_d0]
    buf_ne = np.empty(nb_d + cap, np.int64)
    P0d = P0[pts_d]
    band_d, W_d = pmap_d[band], pmap_d[W]
    fixed_d = (np.concatenate([~dyn[cells_d], np.zeros(len(Lf) * N, bool)]),     # up to all layer cells
               np.concatenate([C0[cells_d], np.zeros((len(Lf) * N, 3))]))
    del o_d0, ne_d0, v_d0, pmap_d, cmap_d

    zone_names = list(cell_zones.keys())
    czone = np.full(nC, -1, np.int64)
    for zi, zn in enumerate(zone_names):
        czone[np.asarray(cell_zones[zn], np.int64)] = zi
    fz_names = {zn: zn + "_interface" for zn in zone_names}

    # wall edges for the thickness taper
    wa_ = lfw
    lptr = _ptr(lfn)
    nx_ = np.arange(len(lfw)) + 1
    nx_[lptr[1:] - 1] = lptr[:-1]
    wb_ = lfw[nx_]
    we = unique_rows(np.sort(np.stack([wa_, wb_], 1), 1))
    wlen = np.linalg.norm(P0[W[we[:, 0]]] - P0[W[we[:, 1]]], axis=1)
    slope = float(s["maxThicknessSlope"])
    # per vertex of the layer faces: the face across the edge to the next vertex (any
    # boundary face, -1: none) and its index among the layer faces (-1: none)
    bidx = np.arange(ptr[nI], ptr[nF])
    bkey = vv[bidx] * (nP0 + 1) + vv[ff.nxt[bidx]]
    bf_ = ff.fid[bidx]
    o_ = np.argsort(bkey, kind="stable")
    bkey_s, bf_s = bkey[o_], bf_[o_]
    del bidx, bkey, bf_, o_
    rk = W[wb_] * (nP0 + 1) + W[wa_]
    pos_ = np.clip(searchsorted(bkey_s, rk), 0, len(bkey_s) - 1)
    g_all = np.where(bkey_s[pos_] == rk, bf_s[pos_], -1)
    gl_all = np.where(g_all >= 0, lpos[np.maximum(g_all, 0)], -1)
    del bkey_s, bf_s, rk, pos_

    sw = slope * wlen
    we0, we1 = np.ascontiguousarray(we[:, 0], np.int64), np.ascontiguousarray(we[:, 1], np.int64)
    end_f = float(s["minEndThickness"])
    min_vr = float(s["minVolumeRatio"])
    cut_end = np.zeros(nW, bool)               # points whose layers these two rules took
    cut_vr = np.zeros(nW, bool)

    def taper(T):
        """limit T[p] <= T[q] + slope * |pq| along the wall (layers end gradually): T[p] <-
        min(T[p], T[q] + slope |pq|) over the edges pq, then T[q] from the new T[p], until T
        no longer changes (at most 50 times)"""
        if not len(we):
            return T
        return _core.taper(np.ascontiguousarray(T, float), we0, we1, sw, 50)

    def trim_ends(T):
        """the layers end without spikes: a point that is the only extruded point of a layer
        face makes its layer cells there spikes of one point, and where its thickness was cut
        below end_f x its target (bad cells around it, a narrow gap) they are thin beside the cell outside
        them (volume ratios of 1e-3, where solvers diverge); such points get no layers, then
        the taper again, until neither changes anything (at most 20 times)"""
        if not end_f:
            return T
        for _ in range(20):
            e = T > 0
            one = np.bincount(lff, weights=e[lfw], minlength=len(Lf)) == 1
            vt = one[lff] & e[lfw]
            thin = np.zeros(nW, bool)
            thin[lfw[vt]] = True
            thin &= T < end_f * T_full
            if not thin.any():
                break
            T = T.copy()
            T[thin] = 0.0
            cut_end[thin] = True
            T = taper(T)
            T[T < tmin] = 0.0
        return T

    def layer_faces(lev_, cbase, meta=True):
        """all faces of the layer cells (the level faces, then the side faces), unordered,
        in the numbering of lev_ (the points of each wall point level by level) and cbase
        (the first layer cell).  Returns (sizes, vertices, owner, neighbour (-1:
        boundary)), with meta also (patch, zone)."""
        am = act[lff]
        av = lfw[am]                                   # W index per vertex of active faces
        gl = gl_all[am]
        ga = np.where(gl >= 0, aidx[np.maximum(gl, 0)], -1)      # active layer face across
        n_, v_, o_, ne_, ed = _core.layer_faces(np.ascontiguousarray(lev_, np.int64), av, lfn[A],
                                                 np.ascontiguousarray(wb_[am]), ga, int(cbase))
        if not meta:
            return n_, v_, o_, ne_
        # side faces: the patch of the boundary face across (none between layer cells),
        # and between layer cells of different zones the zone of the interface they extend
        side = ed >= 0
        es = ed[side]
        g = g_all[am][es]
        both = ga[es] >= 0
        fa_e = np.repeat(np.arange(nA), lfn[A])[es]
        z2 = czone[own[Lf[A[fa_e]]]]
        zg = np.where(both, czone[own[Lf[A[np.maximum(ga[es], 0)]]]], -1)
        pat = np.full(len(n_), -1, np.int64)
        pat[:nA] = bpatch[fa]
        pat[side] = np.where(both, -1, np.where(g >= 0, bpatch[np.maximum(g, 0)], -1))
        zone = np.full(len(n_), -1, np.int64)
        zone[side] = np.where(both & (z2 != zg), np.maximum(z2, zg), -1)
        return n_, v_, o_, ne_, pat, zone

    def levels(Wid, nbase):
        """the point of each wall point level by level (N: the moved wall point): Wid, and
        for the extruded points nbase + their layer points"""
        lv = np.repeat(Wid[:, None], N + 1, 1)
        lv[ext, :N] = nbase + eid[ext][:, None] * N + np.arange(N)[None, :]
        return lv

    def to_mesh(bd):
        """a validity flag per cell of the layered mesh from those of the iterations' numbering"""
        out = np.zeros(nC + nA * N, bool)
        out[cells_d] = bd[:nCd]
        out[nC:] = bd[nCd:]
        out[:nC] |= bad_fixed
        return out

    n_half = int(s["nIter"])
    n_tot = n_half + int(s["nCollapseIter"])
    rx = s.get("relaxed") or {}
    rx_no = float(rx.get("maxNonOrtho", s["maxNonOrtho"]))
    rx_sk = rx.get("maxSkewness", skmax)
    rx_sk = None if rx_sk is None else float(rx_sk)
    n_relaxed = 0                       # cells kept under the relaxed criteria only
    pv_fixed = None                     # the points of the cells in bad_fixed
    t_setup = time.time() - t0
    for it in range(n_tot + 1):
        t_it = time.time()
        T[T < tmin] = 0.0
        T = taper(T)
        T[T < tmin] = 0.0
        T = trim_ends(T)
        ext = T > 0
        # ------------------------------------------------------------ positions
        D = dirn * (T * stretch)[:, None]
        if slide is not None:
            pairs_, CfL_, mL_, radL_, kap_, proj_ = slide
            cF = np.bincount(lff, weights=T[lfw], minlength=len(Lf)) / lfn
            D = _slide(D, P0[W], T, cF, pairs_, CfL_, mL_, radL_, kap_, proj_)
        Dint = interior(D)
        ne = int(ext.sum())
        eid = np.full(nW, -1, np.int64); eid[ext] = np.arange(ne)
        newpos = (P0[W][ext][:, None, :] + frac[None, :N, None] * D[ext][:, None, :]).reshape(-1, 3)
        Pd = P0d.copy()
        Pd[band_d] += Dint
        Pd[W_d] = P0[W] + D
        Pd = np.concatenate([Pd, newpos])

        # ------------------------------------------------------------ faces
        act = np.zeros(len(Lf), bool)
        act[lff[ext[lfw]]] = True
        A = np.nonzero(act)[0]
        nA = len(A)
        aidx = np.full(len(Lf), -1, np.int64); aidx[A] = np.arange(nA)
        nCn = nC + nA * N                      # cells: original + layer cells of active faces
        fa = Lf[A]

        # ------------------------------------------------------------ validity
        # the faces of the cells that can change (in any order), in the iterations' numbering
        ln, lv, lo, lne = layer_faces(levels(W_d, nPd), nCd, meta=False)
        nf_, nv_ = nb_d + len(ln), nvb_d + len(lv)
        buf_n[nb_d:nf_] = ln; buf_v[nvb_d:nv_] = lv; buf_o[nb_d:nf_] = lo; buf_ne[nb_d:nf_] = lne
        buf_ne[:nb_d] = base_ne
        buf_ne[fpos_d[A]] = nCd + np.arange(nA) * N        # the active wall faces become internal
        n_d, v_d, o_d, ne_d = buf_n[:nf_], buf_v[:nv_], buf_o[:nf_], buf_ne[:nf_]
        del ln, lv, lo, lne
        nCdn = nCd + nA * N
        nl = len(n_d) - len(Fd)                # (the original faces come first)
        max_no = np.concatenate([lim_d, np.full(nl, float(s["maxNonOrtho"]))])
        max_sk = None
        if skmax is not None:
            max_sk = (None, np.concatenate([sk_d, np.full(nl, float(skmax))]))
        fixed = (fixed_d[0][:nCdn], fixed_d[1][:nCdn])
        relax_now = bool(rx) and it >= n_half       # after the halvings: the relaxed criteria
        if relax_now:
            r_no = np.maximum(max_no, rx_no)
            r_sk = None if max_sk is None or rx_sk is None else (max_sk[0], np.maximum(max_sk[1], rx_sk))
            bd = _cells_bad(Pd, n_d, v_d, o_d, ne_d, nCdn, r_no, r_sk, fixed, known_d)
        else:
            bd = _cells_bad(Pd, n_d, v_d, o_d, ne_d, nCdn, max_no, max_sk, fixed, known_d)
        bad = to_mesh(bd)
        nbad = int(bad.sum())
        # layers thinner than their target (before the narrow gaps cut it) beside a cell outside them many times their volume
        # (where the thickness was cut at bad cells, in narrow gaps or at the ends): the jump
        # in cell size there makes solvers diverge, and the layers go
        thin_jump = np.zeros(nW, bool)
        if min_vr and nA:
            fcd, scd = quality.face_geometry(Pd, quality.FlatFaces((n_d, v_d)))[:2]
            fv = np.einsum("ij,ij->i", fcd, scd)
            intl_d = ne_d >= 0
            Vd = (np.bincount(o_d, fv, nCdn) - np.bincount(ne_d[intl_d], fv[intl_d], nCdn)) / 3.0
            vo, vl = Vd[buf_o[fpos_d[A]]], Vd[nCd + np.arange(nA) * N]
            jump = np.minimum(vo, vl) < min_vr * np.maximum(vo, vl)
            if jump.any():
                fj = np.zeros(len(Lf), bool); fj[A[jump]] = True
                thin_jump[lfw[fj[lff]]] = True
                thin_jump &= (T > 0) & (T < 0.99 * T_full)
            del fcd, scd, fv, Vd
        njump = int(thin_jump.sum())
        log(f"  iteration {it}: {ne}/{nW} points extruded, {nA} faces with layers,"
            f" {nbad} invalid cells" + (" (relaxed criteria)" if relax_now else "")
            + (f", {njump} points with layers too thin beside the cell outside them" if njump else "")
            + f" ({nCdn} cells checked, {time.time() - t_it:.2f}s)")
        if (nbad == 0 and njump == 0) or it == n_tot:
            if relax_now:
                strict = to_mesh(_cells_bad(Pd, n_d, v_d, o_d, ne_d, nCdn, max_no, max_sk, fixed, known_d))
                n_relaxed = int((strict & ~bad).sum())
            del n_d, v_d, o_d, ne_d, fixed, Pd
            break
        del n_d, v_d, o_d, ne_d, fixed, Pd
        # ------------------------------------------------------------ shrink at bad cells
        hit = np.zeros(nW, bool)
        bl = np.nonzero(bad[nC:])[0] // N              # active face index of bad layer cells
        if len(bl):
            bf = np.zeros(len(Lf), bool); bf[A[bl]] = True
            hit[lfw[bf[lff]]] = True
        if bad[:nC].any():
            # the points of the bad cells: those that move (all their faces are in Fd)
            # and those that do not (bad_fixed)
            bcd = bd[:nCd]
            fo = Fd[bcd[buf_o[:nb_d]] | ((base_ne >= 0) & bcd[np.maximum(base_ne, 0)])]
            if pv_fixed is None:
                pv_fixed = np.zeros(nP0, bool)
                if bad_fixed.any():
                    fo_f = np.nonzero(bad_fixed[own] | ((o_nei0 >= 0) & bad_fixed[np.maximum(o_nei0, 0)]))[0]
                    pv_fixed[vv[_gather_idx(ptr, fo_f)]] = True
            pv = pv_fixed.copy()
            pv[vv[_gather_idx(ptr, fo)]] = True
            # wall points that displace these cells: the nearest ones along the edges
            reach = pv.copy()
            live = np.zeros(nP0, bool); live[W[T > 0]] = True
            for _ in range(int(s["nRings"]) + 1):
                if (reach & live).any():
                    break
                reach = rings(reach, 1)
            hit[widx[reach & live]] = True
        if not rx and not (T[hit | thin_jump] > 0).any():
            break                   # cells no layer can mend (bad before the layers): no change to come
        if it < n_half:
            T[hit] *= 0.5
        else:
            T[hit] = 0.0
        T[thin_jump] = 0.0
        cut_vr |= thin_jump
    n_it = it + 1
    t_iter = time.time() - t0 - t_setup

    # ------------------------------------------------------------ result
    P = P0.copy()
    P[band] += Dint
    P[W] = P0[W] + D
    P = np.concatenate([P, newpos])
    del Dint, newpos
    del buf_n, buf_v, buf_o, buf_ne
    # the original faces (the active wall faces now internal), then the layer faces
    o_nei = o_nei0.copy()
    o_pat = bpatch.copy()
    o_nei[fa] = nC + np.arange(nA) * N
    o_pat[fa] = -1
    ln, lv, lo, lne, lpat, lzone = layer_faces(levels(W, nP0), nC)
    n_all, v_all, o_all = np.concatenate([nn, ln]), np.concatenate([vv, lv]), np.concatenate([own, lo])
    ne_all, p_all = np.concatenate([o_nei, lne]), np.concatenate([o_pat, lpat])
    z_all = np.concatenate([np.full(nF, -1, np.int64), lzone])
    old_all = np.concatenate([np.arange(nF), np.full(len(ln), -1, np.int64)])
    del o_nei, o_pat, ln, lv, lo, lne, lpat, lzone
    lz = np.repeat(czone[own[fa]], N)
    cz = np.concatenate([czone, lz])
    # the ends of the layers: the wedges of a wall face with some points not extruded into one
    cell_of = np.arange(nCn)                # layer cells -> their number in the mesh returned
    n_ends = 0
    if N > 1 and nA:
        part = np.bincount(lff, weights=ext[lfw], minlength=len(Lf))[A] < lfn[A]
        part = _ends_to_merge(P, n_all, v_all, o_all, ne_all, nC, N, part, float(s["maxNonOrtho"]), skmax)
        n_ends = int(part.sum())
    if n_ends:
        keepc = np.ones(nCn, bool)
        keepc[nC:] = ~np.repeat(part, N) | (np.arange(nA * N) % N == 0)
        cell_of = (np.cumsum(keepc) - 1)[_end_cells(nC, N, part)]
        o_all = cell_of[o_all]
        ne_all = np.where(ne_all >= 0, cell_of[np.maximum(ne_all, 0)], -1)
        kf = o_all != ne_all                # not the faces between the wedges made one
        v_all = v_all[np.repeat(kf, n_all)]
        n_all, o_all, ne_all, p_all = n_all[kf], o_all[kf], ne_all[kf], p_all[kf]
        z_all, old_all = z_all[kf], old_all[kf]
        cz = cz[keepc]
        nCn = int(keepc.sum())
        log(f"addLayers: the layer cells of {n_ends} wall faces at the ends of the layers made one cell each")
    intl = ne_all >= 0
    ii = np.nonzero(intl)[0]
    # internal faces by (owner, neighbour), as a stable sort: the original internal faces
    # (the first nI) are usually in that order already; the others are sorted and merged in
    k1 = o_all[:nI] * nCn + ne_all[:nI]
    if np.all(k1[1:] >= k1[:-1]):
        i2 = ii[nI:]
        i2 = i2[np.lexsort((ne_all[i2], o_all[i2]))]
        at2 = np.searchsorted(k1, o_all[i2] * nCn + ne_all[i2], side="right") + np.arange(len(i2))
        ii = np.empty(len(ii), np.int64)
        rest = np.ones(len(ii), bool); rest[at2] = False
        ii[at2] = i2
        ii[rest] = np.arange(nI)
        del i2, at2, rest
    else:
        ii = ii[np.lexsort((ne_all[ii], o_all[ii]))]
    del k1
    bb = np.nonzero(~intl)[0]
    bb = bb[np.lexsort((o_all[bb], p_all[bb]))]
    order = np.concatenate([ii, bb])
    new_n = n_all[order]
    new_v = v_all[_gather_idx(_ptr(n_all), order)]
    new_own = o_all[order]
    new_nei = ne_all[ii]
    nb_new = np.bincount(p_all[bb], minlength=len(patches))
    out_p, start = [], len(ii)
    for k, p in enumerate(patches):
        out_p.append(dict(p, startFace=start, nFaces=int(nb_new[k])))
        start += int(nb_new[k])
    newid = np.empty(len(order), np.int64); newid[order] = np.arange(len(order))
    out_cz = {zn: np.nonzero(cz == zi)[0] for zi, zn in enumerate(zone_names)}
    out_rz = None
    if mesh.get("region_zones"):
        # the regions of a mesh with rotating zones (regionZones): a layer cell in the region
        # of the cell it grew from
        par = np.concatenate([np.arange(nC), np.repeat(own[fa], N)])
        if n_ends:
            par = par[keepc]
        out_rz = {}
        for zn, c in mesh["region_zones"].items():
            inr = np.zeros(nC, bool)
            inr[np.asarray(c, np.int64)] = True
            out_rz[zn] = np.nonzero(inr[par])[0]
    out_fz = {}
    oldmap = np.full(nF, -1, np.int64)
    has_old = old_all >= 0
    oldmap[old_all[has_old]] = newid[np.nonzero(has_old)[0]]
    for name, (fl, flip) in face_zones.items():
        fl = oldmap[np.asarray(fl, np.int64)]
        flip = np.asarray(flip, bool)
        zi = next((i for i, zn in enumerate(zone_names) if fz_names[zn] == name), -1)
        add_f = np.nonzero(z_all == zi)[0] if zi >= 0 else np.zeros(0, np.int64)
        nf_ = newid[add_f]
        nflip = cz[o_all[add_f]] != zi                 # normal points into the zone
        out_fz[name] = (np.concatenate([fl, nf_]), np.concatenate([flip, nflip]))
    # (a point collapsed at a sharp edge has target 0: it has no layers, not full ones)
    full = (T > 0) & (T >= 0.99 * T_target)
    red = (T > 0) & ~full
    t_all = time.time() - t0
    secs = dict(setup=round(t_setup, 3), iterations=round(t_iter, 3), result=round(t_all - t_setup - t_iter, 3))
    log(f"addLayers: {nCn - nC} layer cells, total {nCn} cells; wall points with full thickness"
        f" {100 * full.mean():.1f}%, reduced {100 * red.mean():.1f}%,"
        f" none {100 * (T <= 0).mean():.1f}% ({t_all:.1f}s: setup {t_setup:.1f}s, {n_it} iterations"
        f" {t_iter:.1f}s, result {secs['result']:.1f}s)")

    def counts(w):
        return dict(wallPoints=int(len(w)), full=int(full[w].sum()), reduced=int(red[w].sum()),
                    none=int((T[w] <= 0).sum()))

    lpk = bpatch[Lf]                                   # patch of each layer face
    stats = dict(nLayers=N, layerCells=int(nCn - nC), **counts(np.arange(nW)), seconds=secs, iterations=n_it,
                 patches={patches[k]["name"]: counts(unique(lfw[lpk[lff] == k])) for k in np.unique(lpk).tolist()},
                 # the cell outside the layers and the outermost layer cell of each layer face
                 _outer=own[fa], _last=cell_of[nC + np.arange(nA, dtype=np.int64) * N], _patch=lpk[A],
                 _names=[p["name"] for p in patches])
    ne_cut, nv_cut = int((cut_end & (T <= 0)).sum()), int((cut_vr & (T <= 0)).sum())
    why = []
    if nv_cut:
        why.append(f"{nv_cut} where, thinner than their target, they were beside a cell over {1 / min_vr:g} x"
                   " their volume (minVolumeRatio)")
    if ne_cut:
        why.append(f"{ne_cut} where one alone would have been extruded on a face, below {end_f:g} x its target"
                   " (minEndThickness)")
    if why:
        log("addLayers: no layers at wall points: " + "; ".join(why))
    if rx:
        log(f"addLayers: relaxed criteria (maxNonOrtho {rx_no:g}" + (f", maxSkewness {rx_sk:g}" if rx_sk else "")
            + f") after {n_half} halvings: {n_relaxed} cells kept that the strict criteria (maxNonOrtho"
            f" {float(s['maxNonOrtho']):g}" + (f", maxSkewness {float(skmax):g}" if skmax else "") + ") reject")
    if nbad:
        log(f"addLayers: WARNING {nbad} invalid cells remain")
    return dict(mesh, points=P, faces=(new_n, new_v), owner=new_own, neighbour=new_nei,
                patches=out_p, cell_zones=out_cz, face_zones=out_fz, region_zones=out_rz, layer_relaxed=n_relaxed,
                layer_thickness=dict(points=W, T=T, T_target=T_target, hw=hw, X=P0[W]), _layer_stats=stats,
                _yplus_pass=dict(yp, patches=list(names)) if yp is not None else None)


def _end_cells(nC, N, part):
    """per cell of the layered mesh the cell it becomes part of: the first one of its column for
    the layer cells of the wall faces part, itself for the others"""
    c = np.arange(nC + len(part) * N)
    k = np.flatnonzero(np.repeat(part, N))
    c[nC + k] = nC + k // N * N
    return c


def _ends_to_merge(P, nn, vv, own, nei, nC, N, part, max_no, max_sk, rounds=4):
    """The wall faces of part (mask over the layer faces, some of whose points are not extruded)
    whose N layer cells can become one cell.  They are thin wedges on top of each other, flat
    and with few faces, where the solvers' cell velocity goes wrong (#158); together they are as
    thick as the layers.  A face whose one cell would be invalid, or have a face more
    non-orthogonal than max_no or more skewed than max_sk, keeps its layers."""
    part = part.copy()
    nCn = nC + len(part) * N
    sizes = np.asarray(nn, np.int64)
    for k in range(rounds + 1):
        if not part.any():
            break
        c = _end_cells(nC, N, part)
        o, ne = c[own], np.where(nei >= 0, c[np.maximum(nei, 0)], -1)
        one = np.zeros(nCn, bool)
        one[nC + np.flatnonzero(part) * N] = True
        # the cells made one and those beside them: all their faces
        at = (one[o] | ((ne >= 0) & one[np.maximum(ne, 0)])) & (o != ne)
        near = one.copy()
        near[o[at]] = True
        near[ne[at & (ne >= 0)]] = True
        f = np.flatnonzero((near[o] | ((ne >= 0) & near[np.maximum(ne, 0)])) & (o != ne))
        ids = unique(np.concatenate([o[f], ne[f][ne[f] >= 0]]))
        lid = np.full(nCn, -1, np.int64)
        lid[ids] = np.arange(len(ids))
        fo, fn = lid[o[f]], np.where(ne[f] >= 0, lid[np.maximum(ne[f], 0)], -1)
        mine = at[f]
        v = np.asarray(vv)[_gather_idx(_ptr(sizes), f)]
        ps = unique(v)
        # (the cells farther away have some of their faces only: their centre does not count, as
        # no limit holds at their faces, and their flags are not read)
        bad = _cells_bad(P[ps], sizes[f], np.searchsorted(ps, v), fo, fn, len(ids),
                         np.where(mine, max_no, 180.0),
                         None if max_sk is None else (None, np.where(mine, float(max_sk), np.inf)))
        hit = np.zeros(nCn, bool)
        hit[ids[bad]] = True
        b = hit & one
        if not b.any():
            break
        part[(np.flatnonzero(b) - nC) // N] = False
        if k == rounds:
            part[:] = False
    return part


def _gather_idx(ptr, faces):
    """the positions ptr[f]..ptr[f+1] of the points of the faces, face after face"""
    return _core.gather_idx(np.ascontiguousarray(ptr, np.int64), np.ascontiguousarray(faces, np.int64))


def main(argv=None):
    """python -m cutmesh.layers CASE [layerDict.json] [-out CASE2] [-noCheck] [-ascii | -binary]

    Adds layers to CASE/constant/polyMesh (written by cutmesh, or an OpenFOAM polyMesh in
    ASCII or binary with faceCompactList faces) and writes the result to CASE2 (default:
    CASE, overwriting the mesh), in the format of the input unless -ascii / -binary."""
    import json
    import sys
    from .readfoam import read_mesh
    from .polymesh import write_polymesh
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv or argv[0] in ("-h", "--help"):
        print(main.__doc__); return 0
    out = None
    if "-out" in argv:
        i = argv.index("-out"); out = argv[i + 1]; del argv[i:i + 2]
    check = "-noCheck" not in argv
    fmt = "ascii" if "-ascii" in argv else "binary" if "-binary" in argv else None
    argv = [a for a in argv if a not in ("-noCheck", "-ascii", "-binary")]
    case = argv[0]
    spec = {}
    if len(argv) > 1:
        with open(argv[1]) as f:
            spec = json.load(f)
        spec = spec.get("addLayers", spec)
    m = read_mesh(case)
    L = add_layers(m, spec)
    write_polymesh(out or case, L["points"], L["faces"], L["owner"], L["neighbour"], L["patches"],
                   L["cell_zones"], L["face_zones"], fmt=fmt or m["format"], region_zones=L.get("region_zones"))
    if check:
        quality.check(L["points"], L["faces"], L["owner"], L["neighbour"])
    return 0


if __name__ == "__main__":
    import sys
    sys.exit(main())
