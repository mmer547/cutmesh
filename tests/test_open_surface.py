"""insidePoint (v2.4.0, #97): the sides of a surface that is not closed by a flood fill from a
point (cutmesh/flood.py, TriMesh.set_flood).  A hole smaller than the cells is closed, a larger
one stops with the path; a closed surface keeps the sides (and the mesh) of the ray parity."""
import json
import os
import sys
import tempfile
import unittest

import numpy as np

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, ROOT)

from cutmesh import geometry as G  # noqa: E402
from cutmesh import mesher, report  # noqa: E402
from cutmesh.config import ConfigError  # noqa: E402
from cutmesh.flood import BLOCKED, NEAR_HOLE, FloodSign, OpenSurfaceLeak  # noqa: E402
from cutmesh.readfoam import read_polymesh  # noqa: E402

HI = (1.03, 0.97, 1.01)


def box_tris(lo, hi, n=20, skip=(), inward=False):
    """a box, each face an n x n grid of quads, outward normals (inward: into the box);
    skip: (face, i, j) quads left out (face = 2 * axis + side)"""
    lo = np.asarray(lo, float)
    hi = np.asarray(hi, float)
    T = []
    for ax in range(3):
        a, b = [k for k in range(3) if k != ax]
        for side in (0, 1):
            for i in range(n):
                for j in range(n):
                    if (2 * ax + side, i, j) in skip:
                        continue

                    def P(u, v):
                        x = np.zeros(3)
                        x[ax] = hi[ax] if side else lo[ax]
                        x[a] = lo[a] + (hi[a] - lo[a]) * u / n
                        x[b] = lo[b] + (hi[b] - lo[b]) * v / n
                        return x
                    q = [P(i, j), P(i + 1, j), P(i + 1, j + 1), P(i, j + 1)]
                    # the quad's normal is e_a x e_b: +e_ax for ax 0 and 2, -e_ax for ax 1
                    out = (side == 1) != (ax == 1)
                    if out == inward:
                        q = q[::-1]
                    T += [[q[0], q[1], q[2]], [q[0], q[2], q[3]]]
    return np.array(T)


def write_stl(path, T, name="walls"):
    with open(path, "w") as f:
        f.write(f"solid {name}\n")
        for t in T:
            f.write(" facet normal 0 0 0\n  outer loop\n")
            for v in t:
                f.write(f"   vertex {v[0]:.9g} {v[1]:.9g} {v[2]:.9g}\n")
            f.write("  endloop\n endfacet\n")
        f.write(f"endsolid {name}\n")


def lattice_and_random(seed=0):
    g = np.arange(-0.2, 1.3, 0.025)
    P = np.stack(np.meshgrid(g, g, g, indexing="ij"), -1).reshape(-1, 3)
    rng = np.random.default_rng(seed)
    return np.vstack([P, rng.uniform(-0.1, 1.1, (60000, 3)), rng.uniform(0.95, 1.05, (20000, 3))])


def quiet(s):
    pass


class BoxOrientation(unittest.TestCase):
    def test_closed_and_oriented(self):
        dom = G.Surface([("w", box_tris((0, 0, 0), HI))])
        self.assertEqual(dom.repair["openEdges"], 0)
        self.assertEqual(dom.repair["inconsistentEdges"], 0)
        self.assertAlmostEqual(dom.repair["volume"], np.prod(HI), places=9)


class Sides(unittest.TestCase):
    def flood(self, T, seed=(0.5, 0.5, 0.5)):
        dom = G.Surface([("w", T)])
        return dom, FloodSign(dom, seed, 0.2, np.full(len(dom.tris), 2), log=quiet)

    def test_closed_surface_keeps_the_parity(self):
        dom, F = self.flood(box_tris((0, 0, 0), HI))
        P = lattice_and_random()
        parity = dom.inside(P)
        py = F.inside(P, parity=dom._rs.inside_parity)
        dom.set_flood(F)
        np.testing.assert_array_equal(dom.inside(P), parity)
        np.testing.assert_array_equal(py, parity)            # the Python reference

    def test_small_hole_closed(self):
        dom, F = self.flood(box_tris((0, 0, 0), HI, skip={(1, 7, 9), (3, 10, 10)}))
        P = lattice_and_random(1)
        py = F.inside(P, parity=dom._rs.inside_parity)
        dom.set_flood(F)
        rs = dom.inside(P)
        np.testing.assert_array_equal(py, rs)
        truth = (P > 0).all(1) & (P < HI).all(1)
        off = np.abs(dom.sdf(P)) > dom.inside_shift      # (nearer: the side of the shifted point)
        np.testing.assert_array_equal(rs[off], truth[off])
        self.assertFalse((dom._rs.inside_parity(P) == truth).all())    # (the parity is wrong)

    def test_point_in_a_closed_hole(self):
        """a point in the hole (or next to it) takes the side of the plane its rim's faces
        span, though a way along +x goes out through the hole without a crossing (Codex
        review of #112); with either orientation of the triangles, in Rust and in Python"""
        c = np.array([1.03, 0.36375, 0.47975])                # in the quad (1, 7, 9)
        rng = np.random.default_rng(3)
        Q = np.vstack([c + rng.uniform(-0.12, 0.12, (5000, 3)),
                       [[1.0299, 0.36375, 0.47975], [1.0301, 0.36375, 0.47975]]])
        Q = Q[np.abs(Q - HI).min(1) > 1e-6]
        truth = ((Q > 0) & (Q < HI)).all(1)
        for inward in (False, True):
            dom, F = self.flood(box_tris((0, 0, 0), HI, skip={(1, 7, 9)}, inward=inward))
            self.assertEqual(F.orient, -1 if inward else 1)
            self.assertTrue((F.state == NEAR_HOLE).any())
            np.testing.assert_array_equal(F.inside(Q, parity=dom._rs.inside_parity), truth)
            dom.set_flood(F)
            np.testing.assert_array_equal(dom.inside(Q), truth)

    def test_body_inside_is_outside(self):
        """the inside of a closed body in the fluid: a pocket, outside by the vote"""
        T = np.concatenate([box_tris((0, 0, 0), HI, skip={(0, 3, 3)}),
                            box_tris((0.3, 0.35, 0.4), (0.6, 0.65, 0.7), n=6, inward=True)])
        dom, F = self.flood(T, seed=(0.15, 0.15, 0.15))
        dom.set_flood(F)
        P = np.array([[0.45, 0.5, 0.55], [0.8, 0.8, 0.8], [0.15, 0.5, 0.5], [1.2, 0.5, 0.5]])
        np.testing.assert_array_equal(dom.inside(P), [False, True, True, False])

    def test_pocket_through_triangle_diagonals(self):
        """a pocket whose straight ways to the labelled leaves all cross faces on their
        diagonals: tried again with moved ends (it was taken as outside)"""
        T = np.concatenate([box_tris((0, 0, 0), (3, 3, 3), n=1), box_tris((6, 0, 0), (9, 3, 3), n=1)])
        dom = G.Surface([("w", T)])
        F = FloodSign(dom, (1.5, 1.5, 1.5), 1.0, np.zeros(len(dom.tris), int), log=quiet)
        dom.set_flood(F)
        np.testing.assert_array_equal(dom.inside(np.array([[7.5, 1.5, 1.5], [1.5, 1.5, 1.5], [4.5, 1.5, 1.5]])),
                                      [True, True, False])

    def test_large_hole_stops_with_the_path(self):
        skip = {(1, i, j) for i in range(7, 11) for j in range(7, 11)}
        with self.assertRaises(OpenSurfaceLeak) as cm:
            self.flood(box_tris((0, 0, 0), HI, skip=skip))
        e = cm.exception
        self.assertTrue(np.allclose(e.path[0], 0.5))
        self.assertTrue((e.path[-1] > np.array(HI) + 0.2).any() or (e.path[-1] < -0.2).any())
        # near the hole: on the face x = 1.03, y and z in the left-out quads
        self.assertAlmostEqual(e.near[0], 1.03, delta=0.05)
        self.assertTrue(7 / 20 * HI[1] - 0.03 < e.near[1] < 11 / 20 * HI[1] + 0.03)
        self.assertTrue(7 / 20 * HI[2] - 0.03 < e.near[2] < 11 / 20 * HI[2] + 0.03)

    def test_slit_by_position(self):
        """a slit in a wall on cell faces (x = 8), as in the manual: closed below sqrt(2) = 1.41
        cells wherever it is, open from 1 + sqrt(2) = 2.41; in between, open centred on a row of
        cells and closed centred between two rows (1.5 and 1.75 cells, issue #114).  With the wall
        through cell centres (x = 8.5) the bounds are about 1.73 and 1 + sqrt(3) = 2.73 cells."""
        def cube_with_slit(w, yc, X=8.0):
            T = []

            def face(ax, val, out, rects):
                a, b = [k for k in range(3) if k != ax]
                for u0, u1, v0, v1 in rects:
                    q = []
                    for u, v in ((u0, v0), (u1, v0), (u1, v1), (u0, v1)):
                        x = np.zeros(3); x[ax] = val; x[a] = u; x[b] = v
                        q.append(x)
                    if out != (ax == 1):          # (u, v) is right-handed about +x and +z only
                        q = q[::-1]
                    T.extend([[q[0], q[1], q[2]], [q[0], q[2], q[3]]])
            face(0, 0.0, False, [(0, 8, 0, 8)])
            face(1, 0.0, False, [(0, X, 0, 8)])
            face(2, 0.0, False, [(0, X, 0, 8)])
            face(0, X, True, [(0, yc - w / 2, 0, 8), (yc + w / 2, 8, 0, 8), (yc - w / 2, yc + w / 2, 0, 2),
                              (yc - w / 2, yc + w / 2, 6, 8)])
            face(1, 8.0, True, [(0, X, 0, 8)])
            face(2, 8.0, True, [(0, X, 0, 8)])
            return np.array(T)
        for w, yc, X, leak in ((1.25, 3.5, 8.0, False), (1.25, 4.0, 8.0, False), (1.35, 3.5, 8.0, False),
                               (1.5, 3.5, 8.0, True), (1.5, 4.0, 8.0, False),
                               (1.75, 3.5, 8.0, True), (1.75, 4.0, 8.0, False),
                               (2.5, 3.5, 8.0, True), (2.5, 4.0, 8.0, True),
                               (1.5, 3.5, 8.5, False), (2.6, 3.5, 8.5, True), (2.6, 4.0, 8.5, False),
                               (2.85, 4.0, 8.5, True)):
            dom = G.Surface([("w", cube_with_slit(w, yc, X))])
            try:
                FloodSign(dom, (2.5, 2.5, 2.5), 1.0, np.zeros(len(dom.tris), int), log=quiet)
                got = False
            except OpenSurfaceLeak:
                got = True
            self.assertEqual(got, leak, (w, yc, X))

    def test_seed_checks(self):
        T = box_tris((0, 0, 0), HI)
        # a seed closer to the surface than a fill cell: the free cell joined to it decides
        P = lattice_and_random()
        _, F0 = self.flood(T)
        _, F1 = self.flood(T, seed=(0.001, 0.5, 0.5))
        self.assertTrue(np.array_equal(F0.inside(P), F1.inside(P)))
        # ...and none joined to it (a seed in a closed pocket smaller than the cells)
        T2 = np.concatenate([T, box_tris((0.49, 0.49, 0.49), (0.51, 0.51, 0.51), n=1)])
        with self.assertRaisesRegex(G.STLError, "no cell nearby is joined to it"):
            self.flood(T2, seed=(0.5, 0.5, 0.5))
        with self.assertRaisesRegex(G.STLError, "outside the bounding box"):
            self.flood(T, seed=(5, 0.5, 0.5))


class Mesh(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        d = cls.tmp.name
        write_stl(os.path.join(d, "closed.stl"), box_tris((0, 0, 0), HI))
        write_stl(os.path.join(d, "small.stl"), box_tris((0, 0, 0), HI, skip={(1, 7, 9)}))
        write_stl(os.path.join(d, "large.stl"),
                  box_tris((0, 0, 0), HI, skip={(1, i, j) for i in range(7, 11) for j in range(7, 11)}))
        cls.runs = {}
        for name, stl, ip in (("c0", "closed.stl", None), ("c1", "closed.stl", [0.5, 0.5, 0.5]),
                              ("s1", "small.stl", [0.5, 0.5, 0.5])):
            cls.runs[name] = cls.mesh(name, stl, ip)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    @classmethod
    def mesh(cls, name, stl, ip, **kw):
        d = cls.tmp.name
        cfg = {"domain": stl, "baseCellSize": 0.2, "surfaceRefinement": {"default": 2}, "case": name, **kw}
        if ip is not None:
            cfg["insidePoint"] = ip
        path = os.path.join(d, name + ".json")
        with open(path, "w") as f:
            json.dump(cfg, f)
        logs = []
        R = mesher.run(path, log=logs.append)
        return R, logs, os.path.join(d, name)

    def test_closed_surface_same_mesh(self):
        """insidePoint on a closed surface: the mesh of the ray parity, bit for bit"""
        for f in ("points", "faces", "owner", "neighbour", "boundary"):
            with open(os.path.join(self.runs["c0"][2], "constant", "polyMesh", f), "rb") as a, \
                    open(os.path.join(self.runs["c1"][2], "constant", "polyMesh", f), "rb") as b:
                self.assertEqual(a.read(), b.read(), f)

    def test_small_hole_as_closed(self):
        """a hole smaller than the cells: the mesh of the closed surface but at the hole,
        where the vertices go onto its rim"""
        R0, _, c0 = self.runs["c0"]
        R1, logs, c1 = self.runs["s1"]
        self.assertEqual(R1["report"]["status"], "ok", R1["report"]["warnings"])
        P0, P1 = read_polymesh(c0)[0], read_polymesh(c1)[0]
        self.assertEqual(len(P0), len(P1))
        k0 = {tuple(np.round(p, 9)) for p in P0}
        k1 = {tuple(np.round(p, 9)) for p in P1}
        moved = np.array(sorted(k1 - k0))
        self.assertLessEqual(len(moved), 8)
        lo = np.array([1.03, 7 / 20 * HI[1], 9 / 20 * HI[2]])
        hi = np.array([1.03, 8 / 20 * HI[1], 10 / 20 * HI[2]])
        self.assertTrue(((moved >= lo - 0.06) & (moved <= hi + 0.06)).all())
        self.assertEqual(R1["report"]["mesh"]["cells"], R0["report"]["mesh"]["cells"])
        self.assertEqual(R1["report"]["quality"]["nNegVol"], 0)
        self.assertIsNone(R1["report"]["checks"]["volume"]["difference"])        # (skipped: open)
        self.assertTrue(any("open edges (not closed: the sides go by the fill" in s for s in logs))

    def test_large_hole_stops(self):
        with self.assertRaises(OpenSurfaceLeak) as cm:
            self.mesh("l1", "large.stl", [0.5, 0.5, 0.5])
        e = cm.exception
        rep = e.report
        self.assertEqual(rep["exitCode"], 1)
        err = rep["errors"][0]
        self.assertEqual(err["code"], "insidePoint.leak")
        self.assertEqual(err["path"], "insidePoint")
        self.assertEqual(len(err["at"]), 3)
        self.assertTrue(os.path.isfile(err["file"]))
        with open(err["file"]) as f:
            self.assertIn("cutmesh hole path", f.read())
        self.assertEqual(report.errors_of(e)[0]["code"], "insidePoint.leak")

    def test_point_in_a_body(self):
        """#142: insidePoint in a closed body instead of the fluid around it: its walls are
        lost in the mesh, and validate says so too"""
        d = self.tmp.name
        write_stl(os.path.join(d, "body.stl"), np.concatenate([
            box_tris((0, 0, 0), HI), box_tris((0.35, 0.35, 0.35), (0.65, 0.65, 0.65), n=6, inward=True)]))
        for ip, codes in (([0.5, 0.5, 0.5], ["fluid.bothSides"]), ([0.1, 0.1, 0.1], [])):
            logs = []
            with open(os.path.join(d, "body.json"), "w") as f:
                json.dump({"domain": "body.stl", "baseCellSize": 0.1, "surfaceRefinement": {"default": 1},
                           "insidePoint": ip}, f)
            mesher.read_input(mesher.load_config(os.path.join(d, "body.json")), logs.append)
            self.assertEqual([w["code"] for w in report.warnings_of(logs)], codes)

    def test_without_inside_point_warns(self):
        """the default stays: an open STL warns (stl.openEdges) and the parity decides"""
        R, logs, _ = self.mesh("s0", "small.stl", None)
        self.assertIn("stl.openEdges", [w["code"] for w in R["report"]["warnings"]])


class Config(unittest.TestCase):
    def check(self, extra):
        with tempfile.TemporaryDirectory() as d:
            write_stl(os.path.join(d, "a.stl"), box_tris((0, 0, 0), HI, n=2))
            cfg = {"domain": "a.stl", "baseCellSize": 0.2, **extra}
            path = os.path.join(d, "m.json")
            with open(path, "w") as f:
                json.dump(cfg, f)
            mesher.validate_config(mesher.load_config(path), quiet)

    def test_valid(self):
        self.check({"insidePoint": [0.5, 0.5, 0.5]})
        self.check({"insidePoint": None})

    def test_invalid(self):
        with self.assertRaisesRegex(ConfigError, "insidePoint must be a list of 3 numbers"):
            self.check({"insidePoint": [0.5, 0.5]})

    def test_fill_too_large_for_memory(self):
        """the fill's octree is checked against the memory before it is made"""
        from unittest import mock
        with tempfile.TemporaryDirectory() as d:
            write_stl(os.path.join(d, "a.stl"), box_tris((0, 0, 0), HI, n=2))
            cfg = mesher.load_config({"domain": "a.stl", "baseCellSize": 0.001, "insidePoint": [0.5, 0.5, 0.5],
                                      "_base": d})
            with mock.patch.object(mesher, "_memory", return_value=(8 * 2 ** 30, 4 * 2 ** 30)), \
                    mock.patch("cutmesh.flood.Octree", side_effect=AssertionError("made")):
                with self.assertRaisesRegex(ConfigError, "insidePoint: the fill from it needs about"):
                    mesher.read_input(cfg, quiet)

    def test_not_with_external_flow(self):
        with self.assertRaisesRegex(ConfigError, "insidePoint is for a domain STL"):
            with tempfile.TemporaryDirectory() as d:
                cfg = mesher.load_config({"externalFlow": {"box": {"min": [0, 0, 0], "max": [1, 1, 1]}},
                                          "baseCellSize": 0.2, "insidePoint": [0.5, 0.5, 0.5], "_base": d})
                mesher.validate_config(cfg, quiet)


if __name__ == "__main__":
    unittest.main()
