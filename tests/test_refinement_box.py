"""refinementRegions with a box (v1.1.0): the cells inside the box are refined to its level,
those well outside stay at the base size; a box and a cylinder in one region refine both.
distanceRefinement (v1.2.0): the bands around a patch get their levels.
featureRefinement (v1.4.0): the feature lines get the level of their solid or pair of solids.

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
from cutmesh.geometry import Box, write_stl_ascii             # noqa: E402
from cutmesh.mesher import load_config, generate              # noqa: E402


def box_tris(lo, hi):
    x0, y0, z0 = lo; x1, y1, z1 = hi
    V = np.array([[x0, y0, z0], [x1, y0, z0], [x1, y1, z0], [x0, y1, z0],
                  [x0, y0, z1], [x1, y0, z1], [x1, y1, z1], [x0, y1, z1]], float)
    F = [(0, 2, 1), (0, 3, 2), (4, 5, 6), (4, 6, 7), (0, 1, 5), (0, 5, 4),
         (1, 2, 6), (1, 6, 5), (2, 3, 7), (2, 7, 6), (3, 0, 4), (3, 4, 7)]
    return V[np.array(F)]


def mesh(regions, h=0.1, **kw):
    with tempfile.TemporaryDirectory() as d:
        # a channel 2 x 1 x 1: the box stands for the wake region behind a body; its floor
        # (z = 0) is a patch of its own
        T = box_tris([0, 0, 0], [2, 1, 1])
        floor = np.all(np.abs(T[:, :, 2]) < 1e-12, axis=1)
        write_stl_ascii(os.path.join(d, "s.stl"), [("walls", T[~floor]), ("floor", T[floor])])
        with open(os.path.join(d, "m.json"), "w") as f:
            json.dump(dict({"domain": "s.stl", "baseCellSize": h, "refinementRegions": regions,
                            "fillThinGaps": 0, "fillThinWalls": 0}, **kw), f)
        M = generate(load_config(os.path.join(d, "m.json")), log=lambda s: None)
    q = quality.check(M["points"], M["faces"], M["owner"], M["neighbour"], log=lambda s: None)
    return q["_C"], np.cbrt(q["_V"]), q


class RefinementBox(unittest.TestCase):
    h = 0.1

    def test_level_inside_the_box(self):
        lo, hi = [0.8, 0.3, 0.3], [1.6, 0.7, 0.7]
        C, s, q = mesh([{"box": {"min": lo, "max": hi}, "level": 2}])
        inside = Box(lo, hi).inside(C)
        np.testing.assert_allclose(s[inside], self.h / 4, rtol=1e-6)
        # beyond the buffer layers (2 cells per level) the base size
        far = Box(lo, hi).sdf(C) > 2 * self.h + 2 * self.h / 2 + self.h
        np.testing.assert_allclose(s[far], self.h, rtol=1e-6)
        self.assertEqual(q["nNegVol"], 0)
        self.assertAlmostEqual(q["totalVol"], 2.0, places=9)

    def test_box_and_cylinder(self):
        lo, hi = [0.2, 0.2, 0.2], [0.6, 0.6, 0.6]
        cyl = {"point1": [1.4, 0.5, 0.2], "point2": [1.4, 0.5, 0.8], "radius": 0.15}
        C, s, _ = mesh([{"box": {"min": lo, "max": hi}, "cylinder": cyl, "level": 1}])
        np.testing.assert_allclose(s[Box(lo, hi).inside(C)], self.h / 2, rtol=1e-6)
        r = np.hypot(C[:, 0] - 1.4, C[:, 1] - 0.5)
        incyl = (r < 0.15) & (C[:, 2] > 0.2) & (C[:, 2] < 0.8)
        np.testing.assert_allclose(s[incyl], self.h / 2, rtol=1e-6)


class DistanceRefinement(unittest.TestCase):
    h = 0.1

    def test_bands_around_a_patch(self):
        C, s, q = mesh([], distanceRefinement=[{"patches": ["floor"], "levels": [[0.08, 3], [0.3, 1]]}])
        z = C[:, 2]
        np.testing.assert_allclose(s[z < 0.08], self.h / 8, rtol=1e-6)        # within 0.08: level 3
        self.assertTrue(np.all(s[z < 0.3] <= self.h / 2 * (1 + 1e-6)))       # within 0.3: level 1 or finer
        # beyond the outer band and its buffer layers (2 cells of level 1): the base size
        np.testing.assert_allclose(s[z > 0.3 + 2 * self.h / 2 + self.h], self.h, rtol=1e-6)
        self.assertEqual(q["nNegVol"], 0)
        self.assertAlmostEqual(q["totalVol"], 2.0, places=9)



class FeatureRefinement(unittest.TestCase):
    """the channel 2 x 1 x 1 with its floor a solid of its own: the lines between floor and
    walls (the bottom edges) and the sharp edges within the walls (the top and vertical
    edges) get their own levels"""
    h = 0.1

    def near(self, C, y, z):
        """cells with the centre within 0.03 of the line along x at (y, z), away from the ends"""
        return (np.hypot(C[:, 1] - y, C[:, 2] - z) < 0.03) & (C[:, 0] > 0.6) & (C[:, 0] < 1.4)

    def test_line_between_solids(self):
        C, s, q = mesh([], featureRefinement={"default": 0, "floor/walls": 2})
        self.assertTrue(np.all(s[self.near(C, 0, 0)] <= self.h / 4 * (1 + 1e-6)))       # bottom edge: level 2
        np.testing.assert_allclose(s[self.near(C, 0, 1)], self.h, rtol=1e-6)            # top edge: level 0
        self.assertEqual(q["nNegVol"], 0)

    def test_edges_within_a_solid(self):
        C, s, _ = mesh([], featureRefinement={"default": 0, "walls": 2})
        self.assertTrue(np.all(s[self.near(C, 0, 1)] <= self.h / 4 * (1 + 1e-6)))       # top edge: level 2
        np.testing.assert_allclose(s[self.near(C, 0, 0)], self.h, rtol=1e-6)            # bottom edge: level 0

    def test_comment_keys_ignored(self):
        # keys starting with _ or // are comments, as elsewhere in the meshDict
        fr = {"_note": "refine the floor", "//": "x", "default": 0, "floor/walls": 2}
        C, s, _ = mesh([], featureRefinement=fr)
        self.assertTrue(np.all(s[self.near(C, 0, 0)] <= self.h / 4 * (1 + 1e-6)))
        # tools/edge_check.py reads the levels the same way
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tools"))
        from edge_check import feature_lines
        seg = np.zeros((2, 2, 3))
        lines = feature_lines({"featureRefinement": fr, "surfaceRefinement": {}}, ["walls", "floor"], seg,
                              np.array([[0, 1], [0, 0]]))
        self.assertEqual(sorted((n, lv) for n, lv, _ in lines), [("walls", 0), ("walls/floor", 2)])

    def test_default_is_feature_level(self):
        # without featureRefinement the lines get featureLevel, as before
        C, s, _ = mesh([], featureLevel=1)
        self.assertTrue(np.all(s[self.near(C, 0, 0)] <= self.h / 2 * (1 + 1e-6)))
        self.assertTrue(np.all(s[self.near(C, 0, 1)] <= self.h / 2 * (1 + 1e-6)))


if __name__ == "__main__":
    unittest.main()
