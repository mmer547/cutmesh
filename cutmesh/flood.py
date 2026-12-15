"""Inside / outside of a surface that is not watertight, by a flood fill from a point
(insidePoint, v2.4.0, #97).

An octree of its own covers the surface's bounding box (two base cells around it); its
cells are split near the triangles down to the level of their surface (the cell size of
surfaceRefinement there).  A leaf the surface may touch (its centre closer to the surface
than half its diagonal) is "blocked", the others are "free": free leaves never meet the
surface, so free leaves that share a face are joined without crossing it.  A hole in the
surface smaller than about one and a half cells of its level is covered by blocked leaves
and closed; through a larger one the fill leaks.

The free leaves joined to the point are inside.  Those joined to the box's boundary are
outside; if the point is among them the fill went out of the surface through a hole, and
meshing stops (OpenSurfaceLeak, with the path).  The other free leaves (the inside of a
body in the fluid, fluid behind a gap too narrow for the free leaves) are inside or
outside by a vote of crossings counted to the leaves already labelled.

A point in a free leaf takes the leaf's label.  A point in a blocked leaf (near the
surface), moved by the perturbation of the ray parity (so a closed surface gets the sides of
the parity), takes the label of a free leaf a few cells away, flipped for every crossing of
the surface on the way: the steps go away from the closest point of the surface, then along
the axes; a way through an edge or a corner of a triangle is not used.  A point on the
surface (closer than 1e-8 of the leaf) takes the side of the ray parity.  Near an open edge
(a closed hole) a way may pass through the hole without a crossing: there every way out is
taken, and if they disagree the point takes the side of the plane of the closest triangle
(the hole is closed as its rim's faces go on), by the orientation of the triangles.  The same in Rust
(TriMesh.set_flood); Surface.inside() and everything built on it (sdf, the cut, the
checks) then use it."""
import numpy as np

from .geometry import INSIDE_PERT, STLError, _core
from .octree import Octree

BLOCKED, INSIDE, OUTSIDE = 0, 1, 2
NEAR_HOLE = 3       # blocked, and a way out of it may pass through a closed hole
_DIRS = np.array([(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)], np.int64)
# exclusive: the diagonals too (12 along the edges of a cube, 8 to its corners), where two or
# three faces meet and the axes stay by one of them
_DIAG = np.array([d for d in __import__("itertools").product((-1, 0, 1), repeat=3)
                  if sum(map(abs, d)) >= 2], float)
_DIAG = _DIAG[np.argsort(np.abs(_DIAG).sum(1), kind="stable")]
_DIAG /= np.linalg.norm(_DIAG, axis=1)[:, None]
STEPS = 4           # steps of one cell away from the surface, then along each axis
DEGENERATE = 1e-7   # a crossing this close (barycentric) to a triangle's edge: another way
# moves of the ends of a pocket's crossings, in leaf sizes (the first try does not move them)
_JITTER = np.array([(0.0, 0.0, 0.0), (0.27, -0.19, 0.11), (-0.13, 0.23, -0.29), (0.31, 0.07, -0.17)])
ON_SURFACE = 1e-8   # x the leaf size: a point this close to the surface is on it (the ray parity)


class OpenSurfaceLeak(STLError):
    """The fill from insidePoint reached the boundary of the box around the surface: a hole
    larger than the cells there.  path: [n, 3] points from insidePoint out of the box;
    near: the point of the path closest to the surface (near the hole)."""

    def __init__(self, message, path, near):
        super().__init__(message)
        self.path = np.asarray(path, float)
        self.near = np.asarray(near, float)


def _dist_below(tris, spacing):
    """dist_below(c, r) -> distance to tris where it is below r (inf elsewhere)"""
    if _core is not None:
        return _core.TriMesh(np.ascontiguousarray(tris, float)).distance_below
    from scipy.spatial import cKDTree

    from .geometry import _sample_triangles
    pts, _ = _sample_triangles(tris, spacing)
    kd = cKDTree(pts)

    def f(c, r):
        # the nearest sample is up to about the spacing farther than the surface
        d, _ = kd.query(c, distance_upper_bound=r + spacing, workers=-1)
        d = np.maximum(d - spacing, 0.0)
        return np.where(d < r, d, np.inf)
    return f


def _open_edges(tris):
    """(a, b, triangle) of the edges with one triangle; vertices welded as repair_triangles
    welds them"""
    V = tris.reshape(-1, 3)
    lo = V.min(0)
    L = max(float(np.linalg.norm(V.max(0) - lo)), 1e-300)
    _, vid = np.unique(np.round((V - lo) / L * 1e9).astype(np.int64), axis=0, return_inverse=True)
    F = vid.reshape(-1, 3)
    E = np.sort(np.stack([F.ravel(), np.roll(F, -1, 1).ravel()], 1), 1)
    _, inv, cnt = np.unique(E, axis=0, return_inverse=True, return_counts=True)
    one = np.nonzero(cnt[inv.ravel()] == 1)[0]
    t, k = one // 3, one % 3
    return tris[t, k], tris[t, (k + 1) % 3], t


def _orientation(dom, seed):
    """+1 if the triangles face out of the fluid (seen from the seed: positive volume), -1
    into it, 0 if their orientation does not agree (or the volume is nearly zero)"""
    if (getattr(dom, "repair", None) or {}).get("inconsistentEdges"):
        return 0
    T = dom.tris - np.asarray(seed, float)
    v = float(np.einsum("ij,ij->i", T[:, 0], np.cross(T[:, 1], T[:, 2])).sum())
    L = float(np.linalg.norm(dom.bbmax - dom.bbmin))
    return 0 if abs(v) <= 1e-9 * L ** 3 else (1 if v > 0 else -1)


BYTES_PER_LEAF = 400.0   # memory of the fill per octree leaf, at its peak (measured: about 250)


def estimate_leaves(dom, h0, tri_level, pad=2):
    """about how many leaves FloodSign makes (before making them): the base cells of the box
    and, near each triangle, a band of about 8 cells of its level per cell of area"""
    n = np.maximum(np.ceil((dom.bbmax - dom.bbmin) / float(h0)).astype(np.int64), 1) + 2 * pad
    t = dom.tris
    area = 0.5 * np.linalg.norm(np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0]), axis=1)
    h = float(h0) / 2.0 ** np.asarray(tri_level, float)
    return float(np.prod(n.astype(float))) + 8.0 * float((area / h ** 2).sum())


class FloodSign:
    def __init__(self, dom, seed, h0, tri_level, pad=2, log=print, what="insidePoint", exclusive=False):
        tri_level = np.asarray(tri_level, np.int64)
        K = int(max(tri_level.max(), 0))
        self.dom = dom
        self.K = K
        self.exclusive = bool(exclusive)
        self.h0 = float(h0)
        lo = dom.bbmin - pad * self.h0
        n = np.maximum(np.ceil((dom.bbmax - dom.bbmin) / self.h0).astype(np.int64), 1) + 2 * pad
        oc = Octree(lo, self.h0, n, K)
        self.oc = oc
        self.lo = lo
        self.n = n
        self.hK = self.h0 / 2.0 ** K
        if dom._rs is None and dom._kd_spacing is None:
            dom.build_search(2 * self.hK)
        # split the leaves near triangles of a finer level (with a margin of a child cell)
        dist = {L: _dist_below(dom.tris[tri_level >= L], self.h0 / 2.0 ** L / 2)
                for L in sorted(set(tri_level.tolist())) if L > 0}
        for l in range(K):
            sel = np.nonzero(oc.lev == l)[0]
            if not len(sel) or not any(L > l for L in dist):
                continue
            L1 = min(L for L in dist if L > l)
            c = oc.centers(sel)
            r = 0.5 * np.sqrt(3) * oc.h(l) + oc.h(l + 1)
            sp = dist[L1](np.ascontiguousarray(c), float(r)) < r
            m = np.zeros(len(oc.lev), bool)
            m[sel[sp]] = True
            oc.split(m)
        nleaf = len(oc.lev)
        c = oc.centers()
        hd = 0.5 * np.sqrt(3) * oc.leaf_sizes()
        if hasattr(dom._rs, "distance_below_each"):
            d = dom._rs.distance_below_each(np.ascontiguousarray(c, float), np.ascontiguousarray(hd * 1.001, float))
        else:
            _, d, _ = dom.closest(c)
        free = ~(d < hd * (1 + 1e-9))
        self.state = np.full(nleaf, BLOCKED, np.int8)
        # adjacency of free leaves through their faces (a finer neighbour finds the coarser)
        fi = np.nonzero(free)[0]
        E = []
        for l in range(K + 1):
            s = fi[oc.lev[fi] == l]
            if not len(s):
                continue
            for dd in _DIRS:
                nb = oc.find_covering(l, oc.ijk[s] + dd)
                ok = nb >= 0
                ok[ok] = free[nb[ok]]
                E.append(np.column_stack([s[ok], nb[ok]]))
        E = np.concatenate(E) if E else np.zeros((0, 2), np.int64)
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import breadth_first_order, connected_components
        G = coo_matrix((np.ones(len(E), np.int8), (E[:, 0], E[:, 1])), shape=(nleaf, nleaf)).tocsr()
        _, comp = connected_components(G, directed=False)
        N = n[None, :] * (1 << oc.lev)[:, None]
        edge = free & ((oc.ijk == 0) | (oc.ijk == N - 1)).any(1)
        out_comp = np.unique(comp[edge])
        seed = np.asarray(seed, float)
        s_leaf = int(self.locate(seed[None])[0])
        if s_leaf < 0:
            raise STLError(f"{what} {seed.tolist()} is outside the bounding box of the surface")
        if not free[s_leaf]:
            # near the surface: the nearest free leaf joined to the point without a crossing
            s_leaf = self._free_near(seed, free, c)
            if s_leaf < 0:
                raise STLError(f"{what} {seed.tolist()} is closer to the surface than a cell of the fill, and no"
                               f" cell nearby is joined to it without crossing the surface: move it farther into"
                               " the fluid")
        sc = comp[s_leaf]
        if sc in out_comp:
            order, pred = breadth_first_order(G, s_leaf, directed=False, return_predecessors=True)
            tgt = next(int(v) for v in order if edge[v])
            path = [tgt]
            while path[-1] != s_leaf:
                path.append(int(pred[path[-1]]))
            P = np.vstack([seed, c[path[::-1]]])
            _, dp, _ = dom.closest(P)
            near = P[int(np.argmin(dp))]
            e = OpenSurfaceLeak(
                f"{what}: the fluid joined to {seed.tolist()} goes out of the surface through a hole larger than"
                f" the cells there, near {np.round(near, 6).tolist()}: close the hole in the STL, or, if coarser"
                " cells are acceptable there, lower the surfaceRefinement level of that solid (a hole smaller"
                " than about one and a half cells of its level is closed; finer cells do not close it), and"
                " check that the point is in the fluid", P, near)
            raise e
        lab = np.full(nleaf, BLOCKED, np.int8)
        lab[free & (comp == sc)] = INSIDE
        lab[free & np.isin(comp, out_comp)] = OUTSIDE
        pockets = np.setdiff1d(np.unique(comp[free]), np.append(out_comp, sc))
        if len(pockets) and self.exclusive:
            lab[free & np.isin(comp, pockets)] = OUTSIDE        # the fluid is the seed's region only
        elif len(pockets):
            self._vote(lab, comp, free, pockets, c, log)
        self.orient = 0
        ea, eb, et = _open_edges(dom.tris)
        if len(ea):
            self._mark_holes(lab, ea, eb, et, tri_level, c)
            self.orient = _orientation(dom, seed)
        self.state = lab
        self.nleaf = nleaf
        log(f"{what}: fill of {nleaf} cells ({int(free.sum())} off the surface, level up to {K}):"
            f" {int((lab == INSIDE).sum())} inside, {int((lab == OUTSIDE).sum())} outside,"
            f" {len(pockets)} pockets " + ("outside (only the region of the point is fluid)" if self.exclusive
                                           else "labelled by crossings"))
        self.ijk, self.lev = oc.ijk, oc.lev

    def _free_near(self, p, free, c, k=64):
        """the free leaf nearest to p (of the k nearest) joined to it by a segment without a
        crossing, -1 if none"""
        from scipy.spatial import cKDTree
        fi = np.nonzero(free)[0]
        _, nn = cKDTree(c[fi]).query(p, k=min(k, len(fi)))
        cand = fi[np.atleast_1d(nn)]
        _, bad, zero = self._crossings(np.repeat(p[None], len(cand), 0), c[cand])
        ok = np.nonzero(zero & ~bad)[0]
        return int(cand[ok[0]]) if len(ok) else -1

    def _mark_holes(self, lab, ea, eb, et, tri_level, c):
        """NEAR_HOLE: the blocked leaves from which a way out (up to STEPS leaves long) may
        reach a hole closed by the fill (smaller than about 3 cells of its rim's level)"""
        from scipy.spatial import cKDTree
        he = self.h0 / 2.0 ** tri_level[et]
        sp = float(he.min()) / 2
        ln = np.sqrt(((eb - ea) ** 2).sum(1))
        ns = np.maximum(np.ceil(ln / sp).astype(np.int64), 1)
        idx = np.repeat(np.arange(len(ea)), ns + 1)
        t = (np.arange(len(idx)) - np.repeat(np.cumsum(ns + 1) - (ns + 1), ns + 1)) / ns[idx]
        S = ea[idx] + t[:, None] * (eb[idx] - ea[idx])
        kd = cKDTree(S)
        size = self.oc.leaf_sizes()
        for l in np.unique(self.oc.lev):
            sel = np.nonzero((lab == BLOCKED) & (self.oc.lev == l))[0]
            if not len(sel):
                continue
            s = size[sel[0]]
            r = 0.5 * np.sqrt(3) * s + (STEPS + 1) * s + 3 * float(he.max()) + sp
            d, _ = kd.query(c[sel], distance_upper_bound=r)
            lab[sel[np.isfinite(d)]] = NEAR_HOLE

    def _vote(self, lab, comp, free, pockets, c, log):
        """label the free leaves neither joined to the point nor to the box's boundary: from
        up to 3 of their largest leaves, the crossings to the 3 nearest labelled leaves.  A
        pocket without a usable crossing (every way through an edge of a triangle) tries
        again with both ends moved within their leaves (to the 8 nearest), then takes the
        ray parity"""
        from scipy.spatial import cKDTree
        known = np.nonzero(lab != BLOCKED)[0]
        kd = cKDTree(c[known])
        size = self.oc.leaf_sizes()
        fi = np.nonzero(free & np.isin(comp, pockets))[0]
        o = np.lexsort((fi, self.oc.lev[fi], comp[fi]))
        fi = fi[o]
        cs = comp[fi]
        first = np.searchsorted(cs, pockets)
        cnt = np.searchsorted(cs, pockets, side="right") - first
        reps, rp = [], []
        for k in range(3):
            m = cnt > k
            reps.append(fi[first[m] + k]); rp.append(np.nonzero(m)[0])
        reps = np.concatenate(reps); rp = np.concatenate(rp)
        vin = np.zeros(len(pockets))
        vout = np.zeros(len(pockets))
        for r, jit in enumerate(_JITTER):
            sel = np.nonzero(vin[rp] + vout[rp] == 0)[0]
            if not len(sel):
                break
            R, RP = reps[sel], rp[sel]
            k = min(3 if r == 0 else 8, len(known))
            _, nn = kd.query(c[R], k=k)
            nn = np.asarray(nn).reshape(len(R), -1)
            tg = known[nn.ravel()]
            # (moved by less than half a leaf: the ends stay in their leaves)
            A = np.repeat(c[R] + np.outer(size[R], jit), nn.shape[1], axis=0)
            B = c[tg] - np.outer(size[tg], jit[::-1])
            par, bad, _ = self._crossings(A, B)
            val = np.where(par, 3 - lab[tg], lab[tg]).astype(np.int64)     # INSIDE <-> OUTSIDE
            pk = np.repeat(RP, nn.shape[1])
            vin += np.bincount(pk[~bad], weights=(val[~bad] == INSIDE), minlength=len(pockets))
            vout += np.bincount(pk[~bad], weights=(val[~bad] == OUTSIDE), minlength=len(pockets))
        pl = np.where(vin > vout, INSIDE, OUTSIDE).astype(np.int8)
        none = np.nonzero(vin + vout == 0)[0]
        if len(none):
            q = c[fi[first[none]]]
            par = self.dom._rs.inside_parity(np.ascontiguousarray(q)) if self.dom._rs is not None \
                else self.dom._parity_inside(q)
            pl[none] = np.where(par, INSIDE, OUTSIDE)
            log(f"insidePoint: {len(none)} pockets labelled by the ray parity (no crossing clear of"
                " the triangles' edges)")
        inp = free & np.isin(comp, pockets)
        lab[inp] = pl[np.searchsorted(pockets, comp[inp])]

    # ------------------------------------------------------------------ queries
    def locate(self, p):
        """leaf of each point (-1 outside the box)"""
        q = np.floor((np.asarray(p, float) - self.lo) / self.hK).astype(np.int64)
        return self.oc.find_covering(self.K, q)

    def _crossings(self, a, b):
        """(odd number of crossings a -> b, a way through an edge or a corner of a triangle,
        no crossing)"""
        dom = self.dom
        n = len(a)
        seg, t, tri = dom.segment_hits(a, b)
        cnt = np.bincount(seg, minlength=n)
        par = cnt % 2 == 1
        bad = np.zeros(n, bool)
        if len(seg):
            X = a[seg] + t[:, None] * (b[seg] - a[seg])
            T = dom.tris[tri]
            v0, v1 = T[:, 1] - T[:, 0], T[:, 2] - T[:, 0]
            w = X - T[:, 0]
            d00 = (v0 * v0).sum(1); d01 = (v0 * v1).sum(1); d11 = (v1 * v1).sum(1)
            d20 = (w * v0).sum(1); d21 = (w * v1).sum(1)
            den = d00 * d11 - d01 * d01
            den = np.where(den != 0, den, 1.0)
            bv = (d11 * d20 - d01 * d21) / den
            bw = (d00 * d21 - d01 * d20) / den
            m = np.minimum(np.minimum(bv, bw), 1 - bv - bw) < DEGENERATE
            bad[seg[m]] = True
        return par, bad, cnt == 0

    def inside(self, p, parity=None):
        """True where p is inside (Python reference of the Rust query).  parity(p): the ray
        parity, for a point with no usable way to a free leaf"""
        p = np.atleast_2d(np.asarray(p, float))
        leaf = self.locate(p)
        res = np.zeros(len(p), bool)
        ing = leaf >= 0
        st = np.full(len(p), OUTSIDE, np.int8)
        st[ing] = self.state[leaf[ing]]
        res[st == INSIDE] = True
        todo = np.nonzero((st == BLOCKED) | (st == NEAR_HOLE))[0]
        if not len(todo):
            return res
        # the point moved as the ray parity moves it (so a closed surface gets the same
        # sides); one on the surface (closer than the tolerance of the crossings) takes the
        # side of the parity
        P = p[todo] + self.dom.L * INSIDE_PERT
        cp, d, tri = self.dom.closest(P)
        u = P - cp
        nu = np.sqrt((u * u).sum(1))
        s = self.oc.leaf_sizes()[leaf[todo]]
        # (exclusive: no parity, wrong where bodies overlap or cut the box; the moved point is
        # off the surface)
        on = (nu <= ON_SURFACE * s) & (not self.exclusive)
        u /= np.maximum(nu, 1e-300)[:, None]
        dirs = [u] + [np.broadcast_to(dd.astype(float), u.shape) for dd in _DIRS]
        if self.exclusive:
            dirs += [np.broadcast_to(dd, u.shape) for dd in _DIAG]
        if on.any():
            res[todo[on]] = parity(p[todo[on]]) if parity is not None else False
        hole = st[todo] == NEAR_HOLE
        # (direction, point): side by the first free leaf along it, -1 none; zside: by the
        # first way without a crossing (exclusive: the fluid is the seed's region only, so
        # the parity of crossings, wrong where bodies overlap or cut the box, comes last)
        side = np.full((len(dirs), len(todo)), -1, np.int8)
        zside = np.full(len(todo), -1, np.int8)
        zero_d = np.zeros((len(dirs), len(todo)), bool)       # the way of that direction: no crossing
        for j, D in enumerate(dirs):
            # away from holes the first direction with a side decides (exclusive: the first
            # without a crossing); near one, all of them
            more = (zside < 0) if self.exclusive else (side[:j] < 0).all(0)
            left = np.nonzero(~on & (hole | more))[0]
            for k in range(1, STEPS + 1):
                if not len(left):
                    break
                R = P[left] + D[left] * (k * s[left])[:, None]
                lr = self.locate(R)
                sr = np.full(len(left), OUTSIDE, np.int8)
                sr[lr >= 0] = self.state[lr[lr >= 0]]
                cand = np.nonzero((sr == INSIDE) | (sr == OUTSIDE))[0]
                if not len(cand):
                    continue
                par, bad, zero = self._crossings(P[left[cand]], R[cand])
                ok = cand[~bad]
                side[j, left[ok]] = (sr[ok] == INSIDE) != par[~bad]
                z = left[ok[zero[~bad]]]
                zero_d[j, z] = True
                z = z[zside[z] < 0]
                zside[z] = side[j, z]
                left = np.setdiff1d(left, left[ok])
        known = side >= 0
        anyk = known.any(0)
        first = side[np.argmax(known, 0), np.arange(len(todo))] == 1
        n_in = (side == 1).sum(0)
        n_out = (side == 0).sum(0)
        res[todo[~on & anyk]] = first[~on & anyk]
        if self.exclusive:
            zk = ~on & ~hole & (zside >= 0)
            res[todo[zk]] = zside[zk] == 1
            # near a hole: the side most ways without a crossing take (else most ways), a tie
            # outside (the bodies' normals and the box's point opposite ways: no plane side)
            hz = ~on & hole & anyk
            zin, zout = ((side == 1) & zero_d).sum(0), ((side == 0) & zero_d).sum(0)
            use_z = zin + zout > 0
            vin, vout = np.where(use_z, zin, n_in), np.where(use_z, zout, n_out)
            res[todo[hz]] = (vin > vout)[hz]
        # near a hole, ways that disagree (or none): the side of the closest triangle's plane
        tie = ~on & hole & (((n_in > 0) & (n_out > 0)) | ~anyk)
        if tie.any() and self.orient and not self.exclusive:
            T = self.dom.tris[tri[tie]]
            nrm = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
            res[todo[tie]] = self.orient * ((P[tie] - cp[tie]) * nrm).sum(1) < 0
            anyk = anyk | tie
        rest = ~on & ~anyk
        if rest.any():
            res[todo[rest]] = parity(p[todo[rest]]) if parity is not None else False
        return res

    def arrays(self):
        """(origin, h0, n, K, ijk, lev, state, orient, exclusive): what TriMesh.set_flood takes"""
        return ([float(v) for v in self.lo], self.h0, [int(v) for v in self.n], int(self.K),
                np.ascontiguousarray(self.ijk, np.int64), np.ascontiguousarray(self.lev, np.int64),
                np.ascontiguousarray(self.state, np.int8), int(self.orient), self.exclusive)


def write_path(case_dir, P, log=print):
    """the leak path of OpenSurfaceLeak as a polyline in CASE/cutmesh_hole_path.vtk"""
    import os
    path = os.path.join(case_dir, "cutmesh_hole_path.vtk")
    P = np.asarray(P, float)
    n = len(P)
    try:
        os.makedirs(case_dir, exist_ok=True)
        with open(path, "w", encoding="ascii", newline="\n") as f:
            f.write("# vtk DataFile Version 3.0\ncutmesh hole path: from insidePoint out of the surface\n"
                    "ASCII\nDATASET POLYDATA\n")
            f.write(f"POINTS {n} double\n")
            np.savetxt(f, P, fmt="%.9g")
            f.write(f"LINES 1 {n + 1}\n{n} " + " ".join(str(i) for i in range(n)) + "\n")
    except OSError as e:
        log(f"note: {path} was not written ({e})")
        return None
    log(f"insidePoint: the path out of the surface written to {path} (open it in ParaView with the STL)")
    return path
