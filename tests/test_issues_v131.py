"""Behaviour checked for the v1.3.1 issues:

- #80: fluid regions cut off from the rest below minRegionVolume are removed (an
  intended channel of its own too), each removed region logged with its volume, centre
  and extent; minRegionVolume 0 keeps it (with the warning of separate regions).
- #84: fillThinGaps / fillThinWalls / thinCutCells set in the meshDict with the
  cylindrical base: a warning that they work on a Cartesian base only.
- #83: a partition written as coincident triangles of opposite orientation (zero
  thickness) is removed by the STL repair: no patch, the fluid on both sides joined.

python -m unittest discover -s tests
"""
import json
import os
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from cutmesh import quality                                   # noqa: E402
from cutmesh.geometry import write_stl_ascii                  # noqa: E402
from cutmesh.mesher import load_config, generate              # noqa: E402
from test_cylbase import MANUAL, cylinder_stl                 # noqa: E402


def box_tris(lo, hi):
    x0, y0, z0 = lo; x1, y1, z1 = hi
    V = np.array([[x0, y0, z0], [x1, y0, z0], [x1, y1, z0], [x0, y1, z0],
                  [x0, y0, z1], [x1, y0, z1], [x1, y1, z1], [x0, y1, z1]], float)
    F = [(0, 2, 1), (0, 3, 2), (4, 5, 6), (4, 6, 7), (0, 1, 5), (0, 5, 4),
         (1, 2, 6), (1, 6, 5), (2, 3, 7), (2, 7, 6), (3, 0, 4), (3, 4, 7)]
    return V[np.array(F)]


def mesh(d, solids, **md):
    write_stl_ascii(os.path.join(d, "s.stl"), solids)
    with open(os.path.join(d, "m.json"), "w") as f:
        json.dump(dict({"domain": "s.stl", "fillThinGaps": 0, "fillThinWalls": 0}, **md), f)
    msgs = []
    M = generate(load_config(os.path.join(d, "m.json")), log=msgs.append)
    q = quality.check(M["points"], M["faces"], M["owner"], M["neighbour"], log=lambda s: None)
    return M, q, msgs


class SeparateChannels(unittest.TestCase):
    """#80: a main channel 1 x 0.4 x 0.4 and a separate small duct 0.4 x 0.1 x 0.1 beside
    it (volume ratio 0.025): kept by the default threshold 0.001, removed by 0.05, kept by
    0 whatever its size"""

    def solids(self):
        return [("main", box_tris([0, 0, 0], [1, 0.4, 0.4])),
                ("duct", box_tris([0.3, 0.6, 0.15], [0.7, 0.7, 0.25]))]

    def test_threshold(self):
        with tempfile.TemporaryDirectory() as d:
            kw = dict(baseCellSize=0.05, surfaceRefinement={"duct": 1})
            _, q, msgs = mesh(d, self.solids(), **kw)
            self.assertAlmostEqual(q["totalVol"], 0.16 + 0.004, places=9)       # both kept
            self.assertTrue(any("2 separate regions" in m for m in msgs))
            M, q, msgs = mesh(d, self.solids(), minRegionVolume=0.05, **kw)
            self.assertAlmostEqual(q["totalVol"], 0.16, places=9)               # the duct removed
            dp = next(p for p in M["patches"] if p["name"] == "duct")
            self.assertEqual(dp["nFaces"], 0)
            line = next(m for m in msgs if "removed fluid region" in m)
            self.assertIn("centre (0.5 0.65 0.2)", line)
            self.assertIn("minRegionVolume", line)
            self.assertTrue(any("set minRegionVolume to 0" in m for m in msgs))
            _, q, _ = mesh(d, self.solids(), minRegionVolume=0, **kw)
            self.assertAlmostEqual(q["totalVol"], 0.164, places=9)


class CylindricalBaseThinOptions(unittest.TestCase):
    """#84: the Cartesian-only splitting options, set in the meshDict, are reported"""

    def run_case(self, **md):
        with tempfile.TemporaryDirectory() as d:
            cylinder_stl(os.path.join(d, "cyl.stl"), 0.1, 0.1)
            with open(os.path.join(d, "m.json"), "w") as f:
                json.dump(dict({"domain": "cyl.stl", "baseCellSize": 0.025, "featureLevel": 0,
                                "baseMesh": dict({"type": "cylindrical", "nz": 6}, **MANUAL)}, **md), f)
            msgs = []
            generate(load_config(os.path.join(d, "m.json")), log=msgs.append)
        return [m for m in msgs if "work on a Cartesian base only" in m]

    def test_warning_only_when_set(self):
        self.assertEqual(self.run_case(), [])                       # the defaults: no warning
        w = self.run_case(fillThinGaps=1, fillThinWalls=2, thinCutCells=0)
        self.assertEqual(len(w), 1)
        self.assertIn("fillThinGaps, fillThinWalls", w[0])
        self.assertNotIn("thinCutCells", w[0])                      # 0: off, nothing to ignore


class ZeroThicknessPartition(unittest.TestCase):
    """#83: a partition across a closed box as coincident opposite triangles is a
    zero-thickness membrane to the repair: removed, logged, no patch; the halves join"""

    def test_membrane_removed(self):
        V = np.array([[0.5, 0, 0], [0.5, 0.4, 0], [0.5, 0.4, 0.3], [0.5, 0, 0.3]], float)
        plate = np.array([V[[0, 1, 2]], V[[0, 2, 3]]])
        both = np.concatenate([plate, plate[:, ::-1]])              # front and back, same place
        with tempfile.TemporaryDirectory() as d:
            M, q, msgs = mesh(d, [("walls", box_tris([0, 0, 0], [1, 0.4, 0.4])), ("baffle", both)],
                              baseCellSize=0.05)
        self.assertTrue(any("zero-thickness membranes" in m for m in msgs))
        self.assertNotIn("baffle", [p["name"] for p in M["patches"] if p["nFaces"] > 0])
        self.assertAlmostEqual(q["totalVol"], 0.16, places=9)
        self.assertFalse(any("separate regions" in m for m in msgs))


if __name__ == "__main__":
    unittest.main()
