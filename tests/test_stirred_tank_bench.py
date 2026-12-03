"""Tip-gap diagnostics of benchmark/stirred_tank_bench.py (#68): the gap stays open with at
least 2 cells across on the coarse grid, and closes in places when the impeller and the ring's
inner face are one level coarser (2.5 mm cells against the 2 mm gap).

python -m unittest discover -s tests
"""
import json
import os
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
sys.path.insert(0, os.path.join(HERE, "..", "benchmark"))

import stirred_tank_bench as bench                         # noqa: E402
from cutmesh.geometry import write_stl_ascii               # noqa: E402
from cutmesh.mesher import run                             # noqa: E402


class TipGap(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.gap = 0.002
        cls.stl = os.path.join(cls.tmp.name, "tank.stl")
        write_stl_ascii(cls.stl, bench.tank.build() + bench.tank.stator_ring(cls.gap))

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def summary(self, grid):
        spec = bench.GRIDS[grid]
        cfg = bench.mesh_dict(self.stl, os.path.join(self.tmp.name, grid), self.gap, spec["h0"],
                              spec.get("levels"), spec.get("autoGap"))
        cfg["checkLeaks"] = False
        md = os.path.join(self.tmp.name, grid + ".json")
        with open(md, "w") as f:
            json.dump(cfg, f)
        R = run(md, check=False, log=lambda s: None)
        return bench.gap_summary(bench.gap_rays(R, self.gap))

    def test_coarse_gap_open(self):
        g = self.summary("coarse")
        self.assertEqual(g["rays"], 140)
        self.assertEqual(g["closed"], 0)
        self.assertGreaterEqual(g["cellsMin"], 2)
        self.assertGreater(g["widthRatioMin"], 0.99)

    def test_coarser_surface_closes_the_gap(self):
        g = self.summary("coarse_l3")
        self.assertGreater(g["closed"], 0)
        self.assertLess(g["widthRatioMin"], 0.9)


if __name__ == "__main__":
    unittest.main()
