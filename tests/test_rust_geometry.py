"""Rust extension (cutmesh._core) against NumPy references written here (brute force).

python -m unittest discover -s tests   (build the extension first: python tools/build_rust.py)
"""
import os
import sys
import unittest
import unittest.mock

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

from cutmesh import geometry as G     # noqa: E402

STL = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "examples", "stirred_tank", "tank.stl")


def brute_closest(p, tris):
    """the distance from each point to the nearest triangle, over all triangles"""
    n, m = len(p), len(tris)
    P = np.repeat(p, m, 0)
    T = np.tile(tris, (n, 1, 1))
    cp = G.closest_point_triangles(P, T[:, 0], T[:, 1], T[:, 2])
    return np.linalg.norm(cp - P, axis=1).reshape(n, m).min(1)


def winding_number(p, tris):
    """the generalised winding number of the closed surface about each point (solid
    angles, Van Oosterom and Strackee): 1 inside, 0 outside"""
    w = np.zeros(len(p))
    for t in tris:
        a, b, c = t[0] - p, t[1] - p, t[2] - p
        la, lb, lc = (np.linalg.norm(x, axis=1) for x in (a, b, c))
        det = np.einsum("ij,ij->i", a, np.cross(b, c))
        den = (la * lb * lc + np.einsum("ij,ij->i", a, b) * lc + np.einsum("ij,ij->i", b, c) * la
               + np.einsum("ij,ij->i", c, a) * lb)
        w += 2.0 * np.arctan2(det, den)
    return w / (4.0 * np.pi)


def brute_segments(p, seg):
    """(closest point, distance) of the segment set to each point, over all segments"""
    a, d = seg[:, 0], seg[:, 1] - seg[:, 0]
    t = np.clip(np.einsum("pkj,kj->pk", p[:, None] - a[None], d) / np.einsum("kj,kj->k", d, d), 0, 1)
    cp = a[None] + t[:, :, None] * d[None]
    dist = np.linalg.norm(cp - p[:, None], axis=2)
    k = dist.argmin(1)
    r = np.arange(len(p))
    return cp[r, k], dist[r, k]


def gap_widths_ref(dom, p, ti, lw, h0, nacross, eps):
    """mesher._gap_widths from inside() and segment_hits(): the line along the normal into
    the fluid (the side of the probe behind the triangle, at least a few inside_shift
    off the wall) to the first wall within nacross cells of level lw"""
    wmax = nacross * h0 / 2.0 ** lw
    T = dom.tris[ti]
    nrm = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
    nrm /= np.maximum(np.linalg.norm(nrm, axis=1), 1e-300)[:, None]
    e = max(eps, 4.0 * dom.inside_shift)
    back = dom.inside(p - e * nrm)
    if e != eps:
        ambiguous = back == dom.inside(p + e * nrm)
        if ambiguous.any():
            back[ambiguous] = dom.inside(p[ambiguous] - eps * nrm[ambiguous])
    into = np.where(back[:, None], -nrm, nrm)
    seg, t, _ = dom.segment_hits(p + eps * into, p + wmax[:, None] * into)
    w = np.full(len(p), np.inf)
    if len(seg):
        first = np.ones(len(seg), bool)
        first[1:] = seg[1:] != seg[:-1]
        w[seg[first]] = eps + t[first] * (wmax[seg[first]] - eps)
    return w


def face_geometry_ref(points, faces):
    """face centres and area vectors: a fan of triangles around the vertex average,
    weighted by their area projected on the face normal (signed, as in OpenFOAM)"""
    C, S = [], []
    for f in faces:
        q = points[f]
        e = q.mean(0)
        b = np.roll(q, -1, 0)
        nv = np.cross(b - q, e - q)
        sumN = nv.sum(0)
        nhat = sumN / max(np.linalg.norm(sumN), 1e-300)
        w = nv @ nhat
        C.append((w[:, None] * (q + b + e)).sum(0) / (3 * w.sum()) if w.sum() > 1e-300 else e)
        S.append(0.5 * sumN)
    return np.array(C), np.array(S)


def cell_geometry_ref(nC, owner, neighbour, Cf, Sf):
    """cell centres and volumes: pyramids from the face-centre average to the faces"""
    nI = len(neighbour)
    cnt = np.bincount(owner, minlength=nC) + np.bincount(neighbour, minlength=nC)
    est = np.zeros((nC, 3))
    np.add.at(est, owner, Cf)
    np.add.at(est, neighbour, Cf[:nI])
    est /= np.maximum(cnt, 1)[:, None]
    po = np.einsum("ij,ij->i", Sf, Cf - est[owner])
    pn = -np.einsum("ij,ij->i", Sf[:nI], Cf[:nI] - est[neighbour])
    vol = np.bincount(owner, po, nC) + np.bincount(neighbour, pn, nC)
    cc = np.zeros((nC, 3))
    np.add.at(cc, owner, po[:, None] * (0.75 * Cf + 0.25 * est[owner]))
    np.add.at(cc, neighbour, pn[:, None] * (0.75 * Cf[:nI] + 0.25 * est[neighbour]))
    return cc / vol[:, None], vol / 3.0


class RustMatchesReference(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.dom = G.Surface(G.read_stl(STL))
        cls.dom.build_search(0.002)
        rng = np.random.default_rng(0)
        lo, hi = cls.dom.bbmin, cls.dom.bbmax
        P = lo - 0.05 * (hi - lo) + rng.random((20000, 3)) * 1.1 * (hi - lo)
        t = cls.dom.tris[rng.integers(0, len(cls.dom.tris), 20000)]
        w = rng.dirichlet([1, 1, 1], 20000)
        Q = np.einsum("nk,nkj->nj", w, t) + rng.normal(0, 1e-3, (20000, 3))
        cls.X = np.concatenate([P, Q])
        # a subset for the brute-force references (both kinds of points)
        cls.Y = np.concatenate([P[::40], Q[::40]])
        cls.dY = brute_closest(cls.Y, cls.dom.tris)

    def test_closest(self):
        cp, d, t = self.dom.closest(self.X)
        np.testing.assert_allclose(np.linalg.norm(cp - self.X, axis=1), d, atol=1e-12)
        self.assertTrue(((t >= 0) & (t < len(self.dom.tris))).all())
        _, dY, _ = self.dom.closest(self.Y)
        np.testing.assert_allclose(dY, self.dY, rtol=0, atol=1e-12)

    def test_inside(self):
        # the ray parity against the winding number, away from the surface (the parity's
        # rays are shifted by inside_shift)
        far = self.dY > 1e-5
        w = winding_number(self.Y[far], self.dom.tris)
        self.assertTrue((np.minimum(np.abs(w), np.abs(np.abs(w) - 1)) < 1e-6).all())
        np.testing.assert_array_equal(self.dom.inside(self.Y[far]), np.abs(w) > 0.5)
        self.assertGreater(int((np.abs(w) > 0.5).sum()), 100)

    def test_inside_grid_matches_bvh(self):
        # the (y, z) grid of BVH leaves tests the leaves the traversal tests: the same
        # parity, also for probes on the triangles' vertices, edges and box borders
        rng = np.random.default_rng(5)
        T = self.dom.tris
        V = T.reshape(-1, 3)
        mids = 0.5 * (T[:, 0] + T[:, 1])
        Y = np.concatenate([self.X, V, mids, V + rng.normal(0, 1e-12, V.shape),
                            np.stack([V[:, 0] - 1.0, V[:, 1], V[:, 2]], 1)])
        for k in range(3):
            Z = Y.copy()
            Z[:, k] += rng.choice([-1.0, 1.0], len(Z)) * rng.random(len(Z)) * 1e-9
            np.testing.assert_array_equal(self.dom._rs.inside(Z), self.dom._rs.inside_bvh(Z))
        far = np.array([[1e9, 0, 0], [0, 1e9, 0], [0, 0, -1e9], [np.nan, 0, 0]])
        np.testing.assert_array_equal(self.dom._rs.inside(far), self.dom._rs.inside_bvh(far))
        self.assertTrue(self.dom._rs.inside_grid())
        # solids in a row along x overlap in (y, z): no grid (its registrations would
        # grow with the square of the triangles), the BVH answers
        V = np.array([[x, y, z] for z in (0, 1) for y in (0, 1) for x in (0, 1)], float)
        F = np.array([(0, 2, 1), (1, 2, 3), (4, 5, 6), (5, 7, 6), (0, 1, 4), (1, 5, 4),
                      (2, 6, 3), (3, 6, 7), (0, 4, 2), (2, 4, 6), (1, 3, 5), (3, 7, 5)])
        T = np.concatenate([V[F] + [2.0 * i, 0, 0] for i in range(3000)])
        m = G._core.TriMesh(np.ascontiguousarray(T))
        self.assertFalse(m.inside_grid())
        q = rng.random((5000, 3)) * [6000, 1, 1]
        np.testing.assert_array_equal(m.inside(q), m.inside_bvh(q))
        self.assertTrue(m.inside(np.array([[0.5, 0.5, 0.5], [3000.5, 0.5, 0.5]])).all())

    def test_unique_points(self):
        # the KD-tree points of the refinement sources: the distinct rows (any order)
        from scipy.spatial import cKDTree
        from cutmesh import mesher
        rng = np.random.default_rng(6)
        p = np.round(rng.random((20000, 3)), 3)
        p = np.concatenate([p, p[:5000], -0.0 * p[:10]])
        a = G._core.unique_points(p)
        b = mesher._unique_points(p)
        self.assertEqual(len(a), len(b))
        np.testing.assert_array_equal(np.unique(a.view(np.uint64), axis=0), np.unique(b.view(np.uint64), axis=0))
        q = rng.random((3000, 3))
        k = mesher._points_kd(p)
        np.testing.assert_array_equal(k.query(q, distance_upper_bound=0.01)[0],
                                      cKDTree(b).query(q, distance_upper_bound=0.01)[0])

    def test_samples_by_triangle(self):
        # samples(ordered=False): the points and triangle ids of samples(), as a multiset
        for spacing, regions in ((0.004, None), (0.0015, [0]), (0.01, [1])):
            a, ia = self.dom.samples(spacing, regions)
            b, ib = self.dom.samples(spacing, regions, ordered=False)
            ka = np.concatenate([a.view(np.int64), ia[:, None]], 1)
            kb = np.concatenate([b.view(np.int64), ib[:, None]], 1)
            self.assertGreater(len(ka), 1000)
            np.testing.assert_array_equal(ka[np.lexsort(ka.T[::-1])], kb[np.lexsort(kb.T[::-1])])

    def test_sdf(self):
        sign = np.where(self.dom.inside(self.Y), -1.0, 1.0)
        np.testing.assert_allclose(self.dom.sdf(self.Y), sign * self.dY, rtol=0, atol=1e-12)
        _, d, _ = self.dom.closest(self.X)
        np.testing.assert_array_equal(self.dom.sdf(self.X), np.where(self.dom.inside(self.X), -d, d))

    def test_sdf_cached(self):
        # the cache gives the distances computed before for the same points (bit for bit)
        ref = self.dom.sdf(self.X)
        c = self.dom.point_cache()
        half = len(self.X) // 2
        a = self.dom.sdf(self.X[:half], cache=c)
        self.assertEqual(len(c), half)
        Y = np.concatenate([self.X[half // 2:], self.X[:half // 2], self.X[:10]])   # repeats and new points
        b = self.dom.sdf(Y, cache=c)
        self.assertEqual(len(c), len(self.X))
        np.testing.assert_array_equal(a, ref[:half])
        np.testing.assert_array_equal(b, np.concatenate([ref[half // 2:], ref[:half // 2], ref[:10]]))

    def test_release_search(self):
        # the centroid index let go after the snapping (memory) is built again if asked
        d = G.Surface(G.read_stl(STL))
        d.build_search(0.002)
        pts = self.X[::7]
        thr = np.full(len(pts), 0.004)
        before = d.approx_below(pts, thr)
        d.release_search()
        self.assertIsNone(d._centroid_search)
        np.testing.assert_array_equal(d.approx_below(pts, thr), before)
        self.assertIsNotNone(d._centroid_search)

    def test_large_surface_without_index(self):
        # a surface too large for the spacing gets no centroid index: the exact distance decides (#168)
        d = G.Surface(G.read_stl(STL))
        pts = self.X[::7]
        dist = d.closest(pts)[1]
        n, _ = G.subdivide_triangles(d.tris, 0.002)
        self.assertLess(G._centroid_estimate(d.tris, 0.002), 1.5 * len(n))
        self.assertGreater(G._centroid_estimate(d.tris, 0.002), len(n) / 3)
        with unittest.mock.patch.object(G, "MAX_CENTROIDS", 10):
            d.build_search(0.002)
        self.assertIsNone(d._centroid_search)
        self.assertEqual(d._rmax, 0.0)
        for threshold in (0.0, 0.004, np.inf, dist * 0.999, dist * 1.001 + 1e-12):
            np.testing.assert_array_equal(d.approx_below(pts, threshold), dist < threshold)
        d.release_search()
        np.testing.assert_array_equal(d.approx_below(pts, 0.004), dist < 0.004)
        d.build_search(0.002)                      # within the limit again: the index
        self.assertIsNotNone(d._centroid_search)

    def test_slender_triangles_over_limit(self):
        # slender triangles make far more centroids than estimated: the count made decides (#170)
        v = np.array([(0, 0, 0), (8192, 0, 0), (8192, 1, 0), (0, 1, 0),
                      (0, 0, 1), (8192, 0, 1), (8192, 1, 1), (0, 1, 1)], float) / 8192
        quads = [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (3, 7, 6, 2), (0, 4, 7, 3), (1, 2, 6, 5)]
        s = G.Surface([("box", v[[(a, b, c) for a, b, c, _ in quads] + [(a, c, d) for a, _, c, d in quads]])])
        spacing = 120 / 8192
        pieces, parent = G.subdivide_triangles(s.tris, spacing)
        n = len(pieces)
        self.assertEqual(n, 17500)
        self.assertEqual(np.bincount(parent).max(), 2187)      # over 3000 only all triangles together
        self.assertLess(G._centroid_estimate(s.tris, spacing), 1000)
        centres = pieces.mean(1)
        for limit, exact in ((10, True), (1000, True), (3000, True), (n - 1, True), (n, False), (20000, False)):
            with self.subTest(limit=limit), unittest.mock.patch.object(G, "MAX_CENTROIDS", limit):
                s.build_search(spacing)
                self.assertEqual(s._exact_search, exact)
                self.assertEqual(s._centroid_search is None, exact)
                self.assertEqual(s._rmax == 0.0, exact)
                np.testing.assert_array_equal(s.approx_below(centres, 1e-7), True)

    def test_centroid_thresholds(self):
        # the Rust centroid index against the KD-tree of the same centroids (approx_distance)
        pts = self.X[::11]
        dist = self.dom.approx_distance(pts)
        pieces, _ = G.subdivide_triangles(self.dom.tris, self.dom._kd_spacing)
        self.assertEqual(self.dom._rmax, np.linalg.norm(pieces - pieces.mean(1)[:, None], axis=2).max())
        for threshold in (0.0, 0.001, np.inf, np.nextafter(dist, 0), dist, np.nextafter(dist, np.inf)):
            np.testing.assert_array_equal(self.dom.approx_below(pts, threshold), dist < threshold)
        self.assertEqual(self.dom.approx_below(pts[:0], 0.01).shape, (0,))

    def test_rebuild_centroid_index(self):
        # A single triangle with tied longest edges, at nonzero world coordinates.
        t = np.array([[[5., 6., 7.], [6., 7., 7.], [6., 6., 8.]]])
        s = G.Surface([("wall", t)])
        for spacing in (0.24, 2.0):
            s.build_search(spacing)
            pieces, _ = G.subdivide_triangles(t, spacing)
            centres = pieces.mean(1)
            self.assertEqual(s._rmax, np.linalg.norm(pieces - centres[:, None], axis=2).max())
            np.testing.assert_array_equal(s.approx_below(centres, 1e-12), True)
            np.testing.assert_array_equal(s.approx_below(centres, 0.0), False)
            # Requesting distances after a rebuild must use this spacing as well.
            np.testing.assert_array_equal(s.approx_distance(centres), 0.0)

    def test_ordered_surface_samples(self):
        # the Rust sampling against the NumPy one (_sample_triangles): the same points in
        # the same order
        for spacing, regions in ((0.01, None), (0.007, [1, 3]), (1.0, [0]), (0.01, [])):
            with self.subTest(spacing=spacing, regions=regions):
                pts, ti = self.dom.samples(spacing, regions)
                sel = (np.arange(len(self.dom.tris)) if regions is None
                       else np.nonzero(np.isin(self.dom.region, regions))[0])
                want, parents = G._sample_triangles(self.dom.tris[sel], spacing)
                np.testing.assert_array_equal(pts.view(np.uint64), want.view(np.uint64))
                np.testing.assert_array_equal(ti, sel[parents])

    def test_batched_gap_widths(self):
        from cutmesh.mesher import _gap_widths
        p = self.dom.tris.mean(1)
        ti = np.arange(len(p))
        limits_level = ti % 3
        for eps in (0.0001, 0.1 * self.dom.inside_shift):
            got = _gap_widths(self.dom, p, ti, limits_level, 0.2, 2.0, eps)
            ref = gap_widths_ref(self.dom, p, ti, limits_level, 0.2, 2.0, eps)
            np.testing.assert_allclose(got, ref, rtol=0, atol=1e-12)
            self.assertTrue(np.isinf(got).any() and np.isfinite(got).any())

    def test_feature_segments(self):
        seg = self.dom.feature_edges(30.0)
        c, d = G.FeatureSet(seg, L=self.dom.L).closest(self.X)
        c1, d1 = brute_segments(self.X[::20], G.FeatureSet(seg, L=self.dom.L).seg)
        np.testing.assert_allclose(d[::20], d1, atol=1e-12)
        np.testing.assert_allclose(c[::20], c1, atol=1e-9)


class RustCutKernel(unittest.TestCase):
    def test_cut_batch_matches_cutcontext(self):
        from cutmesh.cutcell import CutContext, split_components
        # two unit cubes side by side (x in [0, 1] and [1, 2]), cut by a slanted plane
        xs, P = [0.0, 1.0, 2.0], []
        for x in xs:
            for y in (0.0, 1.0):
                for z in (0.0, 1.0):
                    P.append([x, y, z])
        P = np.array(P)
        vid = {tuple(p): i for i, p in enumerate(P.tolist())}
        v = lambda x, y, z: vid[(float(x), float(y), float(z))]

        def cube(x0, fid0):
            x1 = x0 + 1
            q = [[v(x0, 0, 0), v(x0, 0, 1), v(x0, 1, 1), v(x0, 1, 0)], [v(x1, 0, 0), v(x1, 1, 0), v(x1, 1, 1), v(x1, 0, 1)],
                 [v(x0, 0, 0), v(x1, 0, 0), v(x1, 0, 1), v(x0, 0, 1)], [v(x0, 1, 0), v(x0, 1, 1), v(x1, 1, 1), v(x1, 1, 0)],
                 [v(x0, 0, 0), v(x0, 1, 0), v(x1, 1, 0), v(x1, 0, 0)], [v(x0, 0, 1), v(x1, 0, 1), v(x1, 1, 1), v(x0, 1, 1)]]
            return [(fid0 + k, f) for k, f in enumerate(q)]
        c0 = cube(0, 0)
        c1 = cube(1, 6)
        c1[0] = (1, c0[1][1][::-1])        # shared face x = 1, same id, reversed
        phi = P[:, 0] * 0.4 + P[:, 2] - 0.8
        phi[v(1, 0, 0)] = 0.0              # a vertex on the surface
        for shared in (True, False):
            ctx = CutContext(P.tolist(), phi.tolist(), 100)
            ref = []
            for c in (c0, c1):
                neg, pos, _ = ctx.cut(c, shared)
                ref.append((split_components(neg), split_components(pos) if shared else []))
            res, newp, par, nid = G._core.cut_batch(P, phi, 100, [c0, c1], shared, {})
            norm = lambda r: [[[(int(f), list(map(int, p))) for f, p in comp] for comp in side] for side in r]
            self.assertEqual([norm(r) for r in res], [norm(r) for r in ref])
            np.testing.assert_allclose(newp, np.array(ctx.pos[len(P):]).reshape(-1, 3), atol=0)
            self.assertEqual([tuple(x) for x in par], [tuple(x) for x in ctx.new_parents])
            self.assertEqual(nid, ctx.next_id)


class RustChordHook(unittest.TestCase):
    def test_pierce_matches_python(self):
        from cutmesh import mesher
        # unit square face in z = 0, cut along the chord from (1, 0.2) to (0.2, 1); the
        # kept vertex is (0, 0); a feature edge crosses the face at (0.8, 0.8)
        seg = np.array([[[0.8, 0.8, -1.0], [0.8, 0.8, 1.0]], [[5, 5, -1.0], [5, 5, 1.0]]])
        fr = G.FeatureSet(seg, L=10.0)
        fp = G.FeatureSet(seg, L=10.0)
        fp._rs = None
        fp.closest = fr.closest

        class Ctx:
            pos = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.2, 0.0], [0.2, 1.0, 0.0]]
            phi = [-1.0, 1.0, 1.0, 1.0, 0.0, 0.0]
        poly = [0, 1, 2, 3]
        xr = mesher.make_chord_hook(fr)(Ctx, poly, 4, 5)
        xp = mesher.make_chord_hook(fp)(Ctx, poly, 4, 5)
        np.testing.assert_allclose(xr, [0.8, 0.8, 0.0], atol=1e-12)
        np.testing.assert_allclose(xr, xp, atol=1e-12)
        # the kept side bulging towards the feature point: no bend (non-convex)
        Ctx.phi = [1.0, 1.0, -1.0, 1.0, 0.0, 0.0]
        self.assertIsNone(mesher.make_chord_hook(fr)(Ctx, poly, 4, 5))
        self.assertIsNone(mesher.make_chord_hook(fp)(Ctx, poly, 4, 5))


class RustFaceCellGeometry(unittest.TestCase):
    def setUp(self):
        from cutmesh import quality
        self.q = quality
        rng = np.random.default_rng(3)
        self.P = rng.random((400, 3))
        # random (also non-convex, non-planar) polygons of 3..9 vertices
        self.faces = [list(rng.choice(400, rng.integers(3, 10), replace=False)) for _ in range(500)]

    def test_face_geometry(self):
        ff = self.q.FlatFaces(self.faces)
        c1, s1 = face_geometry_ref(self.P, self.faces)
        c2, s2 = self.q.face_geometry(self.P, ff)
        np.testing.assert_allclose(c2, c1, atol=1e-12)
        np.testing.assert_allclose(s2, s1, atol=1e-12)

    def test_cell_geometry(self):
        # a unit cube split into two cells by an internal face, as a polyMesh
        P = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1],
                      [0.5, 0, 0], [0.5, 1, 0], [0.5, 1, 1], [0.5, 0, 1.0]])
        faces = [[8, 9, 10, 11],                                  # internal, owner 0 -> 1
                 [0, 4, 7, 3], [0, 8, 11, 4], [3, 7, 10, 9], [0, 3, 9, 8], [4, 11, 10, 7],
                 [1, 2, 6, 5], [8, 1, 5, 11], [9, 10, 6, 2], [8, 9, 2, 1], [11, 5, 6, 10]]
        own = np.array([0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1]); nei = np.array([1])
        ff = self.q.FlatFaces(faces)
        Cf, Sf = self.q.face_geometry(P, ff)
        c1, v1 = cell_geometry_ref(2, own, nei, Cf, Sf)
        c2, v2 = self.q.cell_geometry(2, own, nei, Cf, Sf)
        np.testing.assert_allclose(v2, [0.5, 0.5], atol=1e-12)
        np.testing.assert_allclose(c2, [[0.25, 0.5, 0.5], [0.75, 0.5, 0.5]], atol=1e-12)
        np.testing.assert_allclose(v2, v1, atol=1e-14)
        np.testing.assert_allclose(c2, c1, atol=1e-14)

    def test_poly_cell(self):
        P = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1.0]])
        cube = [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [2, 3, 7, 6], [1, 2, 6, 5], [0, 4, 7, 3]]
        cf, sf, V, cc = G._core.poly_cell(P, cube)
        self.assertAlmostEqual(V, 1.0, places=12)
        np.testing.assert_allclose(cc, [0.5, 0.5, 0.5], atol=1e-12)
        c1, s1 = face_geometry_ref(P, cube)
        np.testing.assert_allclose(cf, c1, atol=1e-12)
        np.testing.assert_allclose(sf, s1, atol=1e-12)


if __name__ == "__main__":
    unittest.main()
