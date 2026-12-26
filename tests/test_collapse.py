"""Short edges at faces skewed over checkMesh's limit collapsed (cutmesh/collapse.py, #156), walls
too thin for fillThinWalls not split for, the iterations of the layers ended where they
cannot mend a cell, and faces across a flat patch given to the wall beside it (v2.16.0);
faces of a flat wall reaching onto another wall split at the plane (v2.17.0).

python -m unittest discover -s tests
"""
import json
import os
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

from cutmesh import quality                                   # noqa: E402
from cutmesh.collapse import collapse_skewed_faces            # noqa: E402
from cutmesh.geometry import Surface, read_stl, write_stl_ascii      # noqa: E402
from cutmesh.layers import add_layers                         # noqa: E402
from cutmesh.mesher import _thin_wall_cells, faces_across_flat_patches, generate, load_config   # noqa: E402
from cutmesh.mesher import split_faces_off_flat_walls         # noqa: E402

NONE = np.zeros(0, np.int64)


def box(lo, hi, inward=False):
    """the 12 triangles of a box, normals out of it (or into it)"""
    x = np.array([[(hi if i >> k & 1 else lo)[k] for k in range(3)] for i in range(8)], float)
    q = [(0, 2, 3, 1), (4, 5, 7, 6), (0, 1, 5, 4), (2, 6, 7, 3), (0, 4, 6, 2), (1, 3, 7, 5)]
    t = np.array([[x[a], x[b], x[c]] for f in q for a, b, c in ((f[0], f[1], f[2]), (f[0], f[2], f[3]))])
    return t[:, ::-1] if inward else t


class Collapse(unittest.TestCase):
    def cell(self, drop=0.015, corner=0.1):
        """a flat cell with a small wall triangle at a corner, on the next facet of the wall
        (as in test_quality_criteria.SkewedWallFaces)"""
        c = 1 - corner
        P = np.array([[0, 0, 0], [1, 0, 0], [1, 1, -drop], [0, 1, 0], [0, 0, .2], [1, 0, .2], [1, 1, .2],
                      [0, 1, .2], [c, 1, 0], [1, c, 0]], float)
        out = [[0, 3, 8, 9, 1], [2, 9, 8], [4, 5, 6, 7], [0, 1, 5, 4], [1, 9, 2, 6, 5], [3, 7, 6, 2, 8],
               [0, 4, 7, 3]]
        return P, np.array([len(f) for f in out]), np.concatenate(out), np.zeros(len(out), np.int64)

    def check(self, P, nn, vv, own):
        return quality.check(P, quality.FlatFaces((nn, vv)), own, NONE, log=lambda s: None)

    def test_small_triangle(self):
        P, nn, vv, own = self.cell()
        patches = [dict(name="walls", type="wall", startFace=0, nFaces=len(nn))]
        q0 = self.check(P, nn, vv, own)
        self.assertGreater(q0["maxSkewness"], 4)
        self.assertEqual(q0["nOpenCells"], 0)
        P0 = P.copy()
        nn2, vv2, own2, nei2, p2, ne, ng = collapse_skewed_faces(P, nn, vv, own, NONE, patches, 1)
        self.assertGreaterEqual(ne, 1)
        self.assertEqual(ng, 1)                              # the triangle
        self.assertEqual((len(nn2), len(own2), p2[0]["nFaces"], len(nei2)), (6, 6, 6, 0))
        q = self.check(P, nn2, vv2, own2)
        self.assertLess(q["maxSkewness"], 4)
        self.assertEqual((q["nOpenCells"], q["nBadPyramids"], q["nNegVol"]), (0, 0, 0))
        self.assertAlmostEqual(q["totalVol"], q0["totalVol"], delta=0.02 * q0["totalVol"])
        np.testing.assert_array_equal(P, P0)                 # vertices are joined, none is moved

    def test_patches_keep_their_edges(self):
        # the triangle on a patch of its own, between three patches: each of its vertices lies on
        # patches the others do not, and moving one would take it off a patch
        P, nn, vv, own = self.cell()
        patches = [dict(name=n, type="patch", startFace=i, nFaces=1) for i, n in enumerate("abcdefg")]
        r = collapse_skewed_faces(P, nn, vv, own, NONE, patches, 1)
        self.assertEqual(r[5:], (0, 0))
        np.testing.assert_array_equal(r[1], vv)

    def test_last_face_of_a_patch(self):
        # the small triangle is the only face of an inlet in the wall: it stays, though each of
        # its vertices lies on the same two patches
        P, nn, vv, own = self.cell()
        o = np.r_[1, 0, 2:len(nn)]                           # the triangle first
        faces = np.split(vv, np.cumsum(nn)[:-1])
        nn, vv = nn[o], np.concatenate([faces[i] for i in o])
        patches = [dict(name="inlet", type="patch", startFace=0, nFaces=1),
                   dict(name="walls", type="wall", startFace=1, nFaces=len(nn) - 1)]
        r = collapse_skewed_faces(P, nn, vv, own, NONE, patches, 1)
        self.assertEqual([p["nFaces"] for p in r[4]], [1, len(nn) - 1])
        np.testing.assert_array_equal(r[1], vv)

    def test_long_edges_stay(self):
        # no short edge: nothing to collapse, the faces come back as they were
        P, nn, vv, own = self.cell(drop=0.0, corner=0.9)
        patches = [dict(name="walls", type="wall", startFace=0, nFaces=len(nn))]
        r = collapse_skewed_faces(P, nn, vv, own, NONE, patches, 1, limit=0.01)
        np.testing.assert_array_equal(r[0], nn)
        np.testing.assert_array_equal(r[1], vv)


class ThinWallPasses(unittest.TestCase):
    """fillThinWalls splits only for walls its smallest cells can hold"""

    def generate(self, d, t, fill):
        # a box of fluid with a plate of thickness t in it, off the vertex planes
        write_stl_ascii(os.path.join(d, "p.stl"), [("walls", np.concatenate([
            box((0, 0, 0), (.6, .6, .6)), box((.1, .234, .1), (.5, .234 + t, .5), inward=True)]))])
        with open(os.path.join(d, "m.json"), "w") as f:
            json.dump({"domain": "p.stl", "baseCellSize": 0.1, "surfaceRefinement": {"default": 0},
                       "featureLevel": 0, "thinCutCells": 0, "fillThinWalls": fill}, f)
        lines = []
        R = generate(load_config(os.path.join(d, "m.json")), log=lines.append)
        return R["leaves"], R["checks"]["leak"]["lines"], lines

    def test_thickness(self):
        with tempfile.TemporaryDirectory() as d:
            write_stl_ascii(os.path.join(d, "p.stl"), [("walls", np.concatenate([
                box((0, 0, 0), (1, 1, 1)), box((.1, .43, .1), (.9, .45, .9), inward=True)]))])
            dom = Surface(read_stl(os.path.join(d, "p.stl")))
        c = np.array([[.5, .45, .5], [.5, .75, .5]])
        w = _thin_wall_cells(dom, c, np.array([.1, .1]))
        self.assertAlmostEqual(w[0], 0.02, places=9)         # along the normal, not along the line
        self.assertEqual(w[1], 0.0)

    def test_too_thin_to_keep(self):
        # 3 passes make cells of 1/8: a plate of 1/50 of a cell would vanish in them too.  It is
        # not split for, and the leak check still reports it, with the hint to raise fillThinWalls
        with tempfile.TemporaryDirectory() as d:
            n0, _, _ = self.generate(d, 0.002, 0)
            n3, leaks, lines = self.generate(d, 0.002, 3)
            self.assertEqual(n3, n0)
            self.assertGreater(leaks, 0)
            self.assertTrue(any(s.startswith("thin walls: ") and "cells not split" in s for s in lines))
            self.assertTrue(any("fillThinWalls (3) used all its passes" in s for s in lines))

    def test_thick_enough(self):
        with tempfile.TemporaryDirectory() as d:
            n0, _, _ = self.generate(d, 0.02, 0)
            n3, leaks, _ = self.generate(d, 0.02, 3)
            self.assertGreater(n3, n0)
            self.assertEqual(leaks, 0)


class FlatPatches(unittest.TestCase):
    def test_face_closing_a_gap(self):
        # a flat ground and a wall just over it, sloping up: the face closing the wedge between
        # them stands on the ground and is closest to it, but goes to the wall
        g = box((0, 0, 0), (1, 1, 1))
        ground, rest = g[:2], g[2:]
        body = box((.4, .4, .02), (.6, .6, .3), inward=True)
        with tempfile.TemporaryDirectory() as d:
            write_stl_ascii(os.path.join(d, "g.stl"), [("ground", ground), ("body", body), ("far", rest)])
            dom = Surface(read_stl(os.path.join(d, "g.stl")))
        ig, ib = dom.names.index("ground"), dom.names.index("body")
        C = np.array([[.5, .5, .005], [.2, .2, 0], [.5, .5, .02], [.2, .2, .005]])
        S = np.array([[1, 0, -.1], [0, 0, -1], [0, 0, 1], [1, 0, 0]]) * .03 ** 2
        reg = np.array([ig, ig, ib, ig])
        _, dist, _ = dom.closest(C)
        wall = np.array([n != "far" for n in dom.names])
        f, r = faces_across_flat_patches(dom, C, S, reg, dist, wall)
        # (the last face has no other wall within its size: it stays)
        self.assertEqual((f.tolist(), r.tolist()), ([0], [ib]))
        wall[ib] = False                                     # not a wall: nowhere to go
        self.assertEqual(len(faces_across_flat_patches(dom, C, S, reg, dist, wall)[0]), 0)


    def test_faces_on_two_walls(self):
        # faces of the ground with vertices on the body over it: the part in the plane stays
        g = box((0, 0, 0), (1, 1, 1))
        with tempfile.TemporaryDirectory() as d:
            write_stl_ascii(os.path.join(d, "g.stl"), [
                ("ground", g[:2]), ("body", box((.4, .4, .02), (.6, .6, .3), inward=True)), ("far", g[2:])])
            dom = Surface(read_stl(os.path.join(d, "g.stl")))
        ig, ib = dom.names.index("ground"), dom.names.index("body")
        P = np.array([[.38, .45, 0], [.38, .5, 0], [.42, .5, 0], [.42, .45, .02],       # one vertex up
                      [.38, .55, 0], [.42, .55, .02], [.42, .5, .02],                   # two up
                      [.1, .1, 0], [.1, .2, 0], [.2, .2, 0], [.2, .1, .02]], float)     # up, but on no wall
        faces = [[0, 1, 2, 3], [1, 4, 5, 6], [7, 8, 9, 10], [7, 8, 9]]
        nn, vv = np.array([len(f) for f in faces]), np.concatenate(faces)
        S = quality.face_geometry(P, quality.FlatFaces((nn, vv)))[1]
        reg = np.full(4, ig)
        wall = np.array([n != "far" for n in dom.names])
        mv, mr, sp, parts, sr = split_faces_off_flat_walls(P, dom, nn, vv, S, reg, wall)
        self.assertEqual((mv.tolist(), mr.tolist()), ([1], [ib]))
        self.assertEqual((sp.tolist(), sr.tolist()), ([0], [ib]))
        self.assertEqual(parts, [([0, 1, 2], [2, 3, 0])])
        wall[ig] = False                                     # an inlet is left as it is
        self.assertEqual([len(q) for q in split_faces_off_flat_walls(P, dom, nn, vv, S, reg, wall)], [0] * 5)


class LayerIterations(unittest.TestCase):
    def test_cell_bad_before_the_layers(self):
        # a cell the layers did not break stays bad whatever their thickness: the iterations end
        # once nothing more changes (they ran to the last one, nIter + nCollapseIter)
        with tempfile.TemporaryDirectory() as d:
            write_stl_ascii(os.path.join(d, "b.stl"), [("walls", box((0, 0, 0), (1, 1, 1)))])
            with open(os.path.join(d, "m.json"), "w") as f:
                json.dump({"domain": "b.stl", "baseCellSize": 0.1, "surfaceRefinement": {"default": 0},
                           "featureLevel": 0}, f)
            R = generate(load_config(os.path.join(d, "m.json")), log=lambda s: None)
        P = R["points"] = np.array(R["points"])
        k = int(np.argmin(np.linalg.norm(P - 0.5, axis=1)))
        P[k] += 0.25                                         # an inner vertex through its cells
        lines = []
        add_layers(R, {"patches": ["walls"], "nLayers": 2}, log=lines.append)
        it = [s for s in lines if s.strip().startswith("iteration ")]
        self.assertGreater(int(it[-1].split("layers, ")[1].split()[0]), 0)
        self.assertLess(len(it), 25)
        self.assertTrue(any("invalid cells remain" in s for s in lines))


if __name__ == "__main__":
    unittest.main()
