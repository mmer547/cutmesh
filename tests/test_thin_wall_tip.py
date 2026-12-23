"""#144: open cells at the tip of a solid fin thinner than the cells.  The fins of the synthetic
thin_walls (0.004 thick, a quarter of the cells of 17 cells across) end at y = 0.1.  A face of a
coarse cell there, beside finer cells, crosses the fin between a solid vertex a hair from its
near side and a fluid vertex beyond its far side: the crossing, interpolated inside the fin,
was nearer the near side, and moved onto it, off its edge.  The face of the finer cells crossing
the same line on the near side got its own point at the same place: two cells with edges
without a partner (mesh.openCells), and the fin gone in the coarse cell (a leak, and boundary
faces far from the STL).  A crossing goes where its edge meets the surface now.

What is left at 17 cells across is not the tip: two lines where the fins meet the top of the
box (a solid vertex on the boundary snapped onto one side of the fin)."""
import json
import os
import sys
import tempfile
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "benchmark"))

from cutmesh import mesher                  # noqa: E402
from cutmesh.geometry import Surface         # noqa: E402
import make_synthetic                       # noqa: E402


def thin_walls():
    sl = [(0, 0), (1, 0), (1, 1)]
    for k in range(4):
        x = .8 - k * .2
        sl += [(x + .002, 1), (x + .002, .1), (x - .002, .1), (x - .002, 1)]
    sl += [(0, 1)]
    return make_synthetic.extrude(sl, 0, .3)


def mesh(cells_across):
    with tempfile.TemporaryDirectory() as d:
        make_synthetic.write_binary(os.path.join(d, "thin_walls.stl"), thin_walls())
        with open(os.path.join(d, "meshDict.json"), "w") as f:
            json.dump({"domain": "thin_walls.stl", "baseCellSize": 1 / cells_across,
                       "surfaceRefinement": {"default": 2}}, f)
        return mesher.run(os.path.join(d, "meshDict.json"), os.path.join(d, "case"), log=lambda s: None)


class FinTip(unittest.TestCase):
    def test_no_open_cells_at_the_tips(self):
        R = mesh(17)
        ch = R["report"]["checks"]
        self.assertEqual(ch["openCells"]["count"], 0)
        self.assertLess(ch["boundaryDistance"]["smallestCells"], 1.0)
        at = np.array(ch["leak"]["at"]).reshape(-1, 3)
        self.assertEqual(len(at), 0, at)


class FinCorners(unittest.TestCase):
    """#144, v2.11.4: where a fin meets another wall, a solid vertex in it (0.0005 off one side)
    went onto that side and the fin was gone in the cell on the other side.
    - The top of the box at 17 cells across: the vertex's cell kept a solid vertex on another
      face, so the thin-wall rule (onto the middle of the wall) did not see it; the rule looks
      at each face too now.  The vertex lies in the plane of the top, where the samples of
      the wall's width could not tell inside from outside (no width): they are taken again a
      hair off the plane.
    - The floor at the tips at 39 and 42: the vertex went onto the fin's edge first; the strip
      rule of #101 (a vertex between two feature edges stays) reached the far edge only
      within the snap's reach.  In a solid thinner than the cell it reaches a cell now."""
    def test_no_leak(self):
        for n in (17, 39):
            with self.subTest(cells_across=n):
                self.assertEqual(mesh(n)["report"]["checks"]["leak"]["lines"], 0)


class CrossingsOnEdges(unittest.TestCase):
    """_crossings_on_edges on a slab 0.198 < x < 0.202 (a box), without the mesher"""
    def setUp(self):
        self.dom = Surface([("wall", make_synthetic.box([0.198, -1, -1], [0.202, 1, 1]))])

    def run_(self, a, b, interp):
        P = np.array([a, b, interp], float)
        newv, par = np.array([2]), np.array([[0, 1]])
        cp, _, _ = self.dom.closest(P[newv])
        ok = np.array([True])
        mesher._crossings_on_edges(self.dom, P, newv, par, cp, ok)
        return cp[0], ok[0]

    def test_across_the_wall(self):
        # solid 0.0005 from the near side, fluid beyond the far side: interpolated at 0.1994,
        # nearest the near side (0.198, off the edge): onto the far side, where the edge leaves
        cp, ok = self.run_([0.1985, 0, 0], [0.206, 0, 0], [0.1994, 0, 0])
        self.assertTrue(ok)
        np.testing.assert_allclose(cp, [0.202, 0, 0], atol=1e-12)

    def test_on_its_edge(self):
        cp, ok = self.run_([0.191, 0, 0], [0.1985, 0, 0], [0.1979, 0, 0])
        self.assertTrue(ok)
        np.testing.assert_allclose(cp, [0.198, 0, 0], atol=1e-12)

    def test_no_crossing(self):
        # the edge does not reach the surface: the point stays where it was interpolated
        cp, ok = self.run_([0.1985, 0, 0], [0.2015, 0, 0], [0.1990, 0, 0])
        self.assertFalse(ok)


if __name__ == "__main__":
    unittest.main()
