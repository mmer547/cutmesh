"""Collapse of the short edges that make faces skewed over checkMesh's limit (#156).

Where the wall passes close to a vertex of a cell, the cut leaves a tiny wall face there (a
triangle on the next facet of the STL, or one folded nearly onto a point): its centre is far
from the normal through its cell's centre, and it is far smaller than that distance, which is
checkMesh's skewness.  Its neighbours in the wall are folded from it too far, or touch it at
a vertex only, to join it (mesher.join_skewed_wall_faces).  One of its short edges goes
instead: a vertex moves onto the other end, in every face, and the faces with that edge
lose it (a triangle goes)."""
import numpy as np

from . import quality

MAX_LENGTH = 0.6        # the longest edge to collapse, over the size of the cell (cube root of its volume)
MIN_VOLUME = 0.3        # a cell keeps at least this fraction of its volume
MAX_DENT = 0.02         # the fluid gained or lost, over the volume of the cell (the wall moves that much)
GAIN = 0.8              # a face still over the limit after a collapse: its skewness at most this times the old
MAX_TURN = 30.0         # degrees a wall face may turn (one not tiny: TINY)
TINY = 0.02             # area of a tiny wall face over the square of its cell's size


def _cat_ranges(lo, hi):
    n = hi - lo
    return np.arange(int(n.sum())) + np.repeat(lo - np.concatenate([[0], np.cumsum(n)[:-1]]), n)


class _Local:
    """the faces around some vertices as Python lists, changed face by face.
    poly: face -> vertices (None: gone); own, nei (-1: boundary), patch (-1: internal);
    faces_of: cell -> its faces, for the cells whose faces are all here"""

    def __init__(self, P, nn, vv, ptr, owner, neighbour, bpatch, seeds, nC):
        nI = len(neighbour)
        vm = np.zeros(len(P), bool)
        vm[seeds] = True
        fv = np.flatnonzero(np.logical_or.reduceat(vm[vv], ptr[:-1]))     # the faces with a seed vertex
        cm = np.zeros(nC, bool)
        cm[owner[fv]] = True
        cm[neighbour[fv[fv < nI]]] = True                     # their cells can change
        fi = np.flatnonzero(cm[owner[:nI]] | cm[neighbour])
        cm[owner[fi]] = True
        cm[neighbour[fi]] = True                              # and the cells beside those: their centres
        F = np.concatenate([np.flatnonzero(cm[owner[:nI]] | cm[neighbour]),
                            nI + np.flatnonzero(cm[owner[nI:]])])
        self.P = P
        self.poly, self.own, self.nei, self.patch, self.faces_of, self.at = {}, {}, {}, {}, {}, {}
        for f in F.tolist():
            p = vv[ptr[f]:ptr[f + 1]].tolist()
            self.poly[f] = p
            o = self.own[f] = int(owner[f])
            n = self.nei[f] = int(neighbour[f]) if f < nI else -1
            self.patch[f] = -1 if f < nI else int(bpatch[f - nI])
            for c in ((o, n) if n >= 0 else (o,)):
                if cm[c]:
                    self.faces_of.setdefault(c, []).append(f)
            for v in p:
                self.at.setdefault(v, set()).add(f)
        self.changed = set()
        self.left = np.bincount(bpatch)                       # the faces of each patch (all of the mesh)

    def cells_at(self, v):
        return {c for f in self.at[v] for c in (self.own[f], self.nei[f]) if c >= 0}

    def state(self, cells, new=None):
        """the geometry of the faces of the cells, with new polygons (face -> vertices, None:
        gone) in place of theirs: a dict, or None where a cell beside them is not all here"""
        new = new or {}

        def get(f):
            return new[f] if f in new else self.poly[f]
        mine = sorted({f for c in cells for f in self.faces_of[c] if get(f) is not None})
        ring = set(cells)
        for f in mine:
            ring.add(self.own[f])
            if self.nei[f] >= 0:
                ring.add(self.nei[f])
        if not all(c in self.faces_of for c in ring):
            return None
        F = sorted({f for c in ring for f in self.faces_of[c] if get(f) is not None})
        F = [f for f in F if self.nei[f] >= 0] + [f for f in F if self.nei[f] < 0]
        lid = {c: i for i, c in enumerate(sorted(ring))}
        out = len(lid)                                      # the cells farther away, as one
        own = np.array([lid.get(self.own[f], out) for f in F], np.int64)
        nei = np.array([lid.get(self.nei[f], out) for f in F if self.nei[f] >= 0], np.int64)
        ff = quality.FlatFaces([get(f) for f in F])
        pos = {f: i for i, f in enumerate(F)}
        k = np.array([pos[f] for f in mine], np.int64)
        ki = k[k < len(nei)]
        s = dict(bad=0, tets=0, skew=np.zeros(len(mine)), nonorth=0.0)
        for com in (False, True):                           # the worse of OpenFOAM's two lines
            Cf, Sf = quality.face_geometry(self.P, ff, com=com)
            C, V = quality.cell_geometry(out + 1, own, nei, Cf, Sf)
            s["bad"] += int((np.einsum("ij,ij->i", Sf[k], Cf[k] - C[own[k]]) <= 0).sum())
            s["bad"] += int((np.einsum("ij,ij->i", Sf[ki], C[nei[ki]] - Cf[ki]) <= 0).sum())
            s["skew"] = np.maximum(s["skew"], quality.face_skewness(self.P, ff, Cf, Sf, C, own, nei, k))
            if len(ki):
                d = C[nei[ki]] - C[own[ki]]
                cs = np.einsum("ij,ij->i", d, Sf[ki]) / np.maximum(
                    np.linalg.norm(d, axis=1) * np.linalg.norm(Sf[ki], axis=1), 1e-300)
                s["nonorth"] = max(s["nonorth"], float(np.degrees(np.arccos(np.clip(cs.min(), -1.0, 1.0)))))
            if not com:
                s["V"] = {c: float(V[lid[c]]) for c in cells}
                s["S"] = {f: Sf[pos[f]] for f in mine if self.nei[f] < 0}
                s["tets"] = self._bad_tets(ff, k, own, nei, Cf, C)
        s["bad"] += sum(v <= 0 for v in s["V"].values())
        return s

    def _bad_tets(self, ff, k, own, nei, Cf, C):
        """the tets (face centre, edge, cell centre) of the faces k with no positive volume"""
        mk = np.zeros(len(ff.n), bool)
        mk[k] = True
        i = np.flatnonzero(mk[ff.fid])
        f = ff.fid[i]
        a, b, c = self.P[ff.v[i]], self.P[ff.v[ff.nxt[i]]], Cf[f]
        S = np.cross(b - a, c - a)
        n = int((np.einsum("ij,ij->i", S, c - C[own[f]]) <= 0).sum())
        j = f < len(nei)
        return n + int((np.einsum("ij,ij->i", S[j], C[nei[f[j]]] - c[j]) <= 0).sum())

    def collapsed(self, u, v):
        """the polygons with vertex u moved onto v (None: gone), or None where a face would
        touch itself"""
        new = {}
        for f in self.at[u]:
            p = [v if x == u else x for x in self.poly[f]]
            p = [x for i, x in enumerate(p) if x != p[i - 1]]
            if len(p) < 3:
                new[f] = None
                continue
            if len(set(p)) < len(p):
                return None
            new[f] = p
        return new

    def closed(self, c, new):
        """cell c with the new polygons is one closed surface like a sphere: every edge between
        two faces, no two faces on the same vertices"""
        e, vs, sets = set(), set(), set()
        n = 0
        for f in self.faces_of[c]:
            p = new[f] if f in new else self.poly[f]
            if p is None:
                continue
            n += 1
            key = frozenset(p)
            if key in sets:
                return False
            sets.add(key)
            vs |= key
            q = p if self.own[f] == c else p[::-1]
            for i in range(len(q)):
                k = (q[i - 1], q[i])
                if k in e:
                    return False
                e.add(k)
        return n >= 4 and all((b, a) in e for a, b in e) and len(vs) - len(e) // 2 + n == 2

    def empties_patch(self, new):
        """the new polygons would take the last face of a patch (a small inlet)"""
        gone = [self.patch[f] for f, p in new.items() if p is None and self.patch[f] >= 0]
        return any(gone.count(r) >= self.left[r] for r in set(gone))

    def apply(self, new):
        for f, p in new.items():
            for x in self.poly[f]:
                self.at[x].discard(f)
            if p is None:
                for c in (self.own[f], self.nei[f]):
                    if c in self.faces_of:
                        self.faces_of[c].remove(f)
                if self.patch[f] >= 0:
                    self.left[self.patch[f]] -= 1
            else:
                for x in p:
                    self.at[x].add(f)
            self.poly[f] = p
            self.changed.add(f)


def _skewed(P, nn, vv, ptr, owner, neighbour, nC, limit):
    """the faces skewed over limit among those of the cells with a wall face, the worst first"""
    nI = len(neighbour)
    inS = np.zeros(nC, bool)
    inS[owner[nI:]] = True
    fi = np.flatnonzero(inS[owner[:nI]] | inS[neighbour])
    F = np.concatenate([fi, np.arange(nI, len(nn))])
    ff = quality.FlatFaces((nn[F], vv[_cat_ranges(ptr[F], ptr[F + 1])]))
    cells = np.flatnonzero(inS)
    lid = np.full(nC, len(cells), np.int64)
    lid[cells] = np.arange(len(cells))
    o, n = lid[owner[F]], lid[neighbour[fi]]
    # (not the faces to a cell without a wall face: its centre is not known here)
    k = np.concatenate([np.flatnonzero((o[:len(fi)] < len(cells)) & (n < len(cells))),
                        np.arange(len(fi), len(F))])
    sk = np.zeros(len(k))
    for com in (False, True):
        Cf, Sf = quality.face_geometry(P, ff, com=com)
        C, _ = quality.cell_geometry(len(cells) + 1, o, n, Cf, Sf)
        sk = np.maximum(sk, quality.face_skewness(P, ff, Cf, Sf, C, o, n, k, limit))
    h = np.flatnonzero(sk > limit)
    return F[k[h[np.argsort(-sk[h], kind="stable")]]]


def _try(L, u, v, size, sides, limit, max_nonorth):
    """vertex u moved onto v, at a face of a cell of this size: (score, new polygons), or None
    where it may not"""
    if not sides(u) <= sides(v):
        return None
    cells = L.cells_at(u)
    if not all(c in L.faces_of for c in cells):
        return None
    new = L.collapsed(u, v)
    if new is None or L.empties_patch(new) or not all(L.closed(c, new) for c in cells):
        return None
    s0, s1 = L.state(cells), L.state(cells, new)
    if s0 is None or s1 is None or s1["bad"] or s1["tets"] > s0["tets"]:
        return None
    if any(s1["V"][c] < MIN_VOLUME * s0["V"][c] for c in cells):
        return None
    if abs(sum(s1["V"].values()) - sum(s0["V"].values())) > MAX_DENT * size ** 3:
        return None
    if s1["nonorth"] > max(max_nonorth, s0["nonorth"]):
        return None
    n0, n1 = int((s0["skew"] > limit).sum()), int((s1["skew"] > limit).sum())
    w0, w1 = float(s0["skew"].max()), float(s1["skew"].max())
    if n1 > n0 or w1 > (w0 if n1 < n0 else GAIN * w0):
        return None
    cmin = np.cos(np.radians(MAX_TURN))
    for g, S in s1["S"].items():
        S0 = s0["S"][g]
        a, b = np.linalg.norm(S0), np.linalg.norm(S)
        if max(a, b) > TINY * s0["V"][L.own[g]] ** (2.0 / 3.0) and S0 @ S < cmin * a * b:
            return None
    return (n1, w1), new


def collapse_skewed_faces(P, nn, vv, owner, neighbour, patches, nC, cell_zone=None, limit=4.0, max_nonorth=70.0,
                          rounds=4):
    """Collapse a short edge of each face skewed over limit (checkMesh's skewness) at the
    wall, where the cells around it stay valid.  An edge goes only when
    - it is shorter than MAX_LENGTH of the size of the face's cell;
    - the vertex that moves stays on every patch and zone interface it lies on, and no patch
      loses its last face;
    - every cell around stays closed, keeps MIN_VOLUME of its volume and sees all its faces,
      and the fluid changes by MAX_DENT of the cell at most;
    - fewer faces are skewed over limit and none more than the worst before, or as many and
      the worst by GAIN less, and none gets non-orthogonal over max_nonorth (or over the
      worst before);
    - no wall face but a tiny one turns by more than MAX_TURN.
    Other faces stay as they are.  Returns (nn, vv, owner, neighbour, patches, edges
    collapsed, faces gone)."""
    nn = np.asarray(nn, np.int64); vv = np.asarray(vv, np.int64)
    owner = np.asarray(owner, np.int64); neighbour = np.asarray(neighbour, np.int64)
    n_edges = n_gone = 0
    for _ in range(rounds):
        nI, nF = len(neighbour), len(nn)
        if nF == nI:
            break
        ptr = np.concatenate([[0], np.cumsum(nn)])
        cand = _skewed(P, nn, vv, ptr, owner, neighbour, nC, limit)
        if not len(cand):
            break
        bpatch = np.repeat(np.arange(len(patches)), [p["nFaces"] for p in patches])
        L = _Local(P, nn, vv, ptr, owner, neighbour, bpatch, vv[_cat_ranges(ptr[cand], ptr[cand + 1])], nC)

        def sides(v):
            """the patches and zone interfaces vertex v lies on"""
            s = set()
            for f in L.at[v]:
                if L.nei[f] < 0:
                    s.add(L.patch[f])
                elif cell_zone is not None and cell_zone[L.own[f]] != cell_zone[L.nei[f]]:
                    s.add(("zone", *sorted((int(cell_zone[L.own[f]]), int(cell_zone[L.nei[f]])))))
            return s

        done = 0
        for f in cand.tolist():
            p = L.poly[f]
            s0 = None if p is None else L.state([L.own[f]])
            if s0 is None:
                continue
            size = max(s0["V"][L.own[f]], 0.0) ** (1.0 / 3.0)
            edges = sorted((float(np.linalg.norm(P[p[i]] - P[p[i - 1]])), p[i - 1], p[i]) for i in range(len(p)))
            best = None
            for ln, a, b in edges:
                if ln > MAX_LENGTH * size or best is not None:
                    break                                  # (the shortest edge that will do)
                for u, v in ((a, b), (b, a)):
                    r = _try(L, u, v, size, sides, limit, max_nonorth)
                    if r is not None and (best is None or r[0] < best[0]):
                        best = r
            if best is not None:
                n_gone += sum(q is None for q in best[1].values())
                L.apply(best[1])
                done += 1
        if not done:
            break
        n_edges += done
        # the face lists again: the new vertices of the changed faces, without the faces gone
        ch = np.array(sorted(L.changed), np.int64)
        gone = np.array([L.poly[f] is None for f in ch.tolist()])
        nn2 = nn.copy()
        nn2[ch] = [len(L.poly[f] or ()) for f in ch.tolist()]
        ptr2 = np.concatenate([[0], np.cumsum(nn2)])
        same = np.ones(nF, bool)
        same[ch] = False
        vv2 = np.empty(int(ptr2[-1]), np.int64)
        sf = np.flatnonzero(same)
        vv2[_cat_ranges(ptr2[sf], ptr2[sf + 1])] = vv[_cat_ranges(ptr[sf], ptr[sf + 1])]
        for f in ch[~gone].tolist():
            vv2[ptr2[f]:ptr2[f + 1]] = L.poly[f]
        keep = np.ones(nF, bool)
        keep[ch[gone]] = False
        start, new_p = int(keep[:nI].sum()), []
        for q in patches:
            n = int(keep[q["startFace"]:q["startFace"] + q["nFaces"]].sum())
            new_p.append(dict(q, startFace=start, nFaces=n))
            start += n
        nn, vv, owner, neighbour, patches = nn2[keep], vv2, owner[keep], neighbour[keep[:nI]], new_p
    return nn, vv, owner, neighbour, patches, n_edges, n_gone
