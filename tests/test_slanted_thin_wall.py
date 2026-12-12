"""#101: a flat solid wall a quarter of a cell thick, slanted to the grid (Cartesian base).

The two-pass channel of benchmark/agent_check/two_pass_leak: a divider 0.5 mm thick, slanted
by 0.005 over its 0.17 m (1.7 degrees), in cells of 2 mm (surfaceRefinement 1) refined to 1 mm
by fillThinWalls next to it.  Where the finer cells meet the coarser ones along the divider,
their hanging vertices on its far side followed a parent snapped onto the near side, so a cell
lost its last solid vertex and the divider vanished in it: 343 lines through it before the
fix, the same with fillThinWalls 3, 5 and 8.

Then 2 lines were left, at the end of the divider on the inlet / outlet plane x = 0: the
vertices there, on the 0.5 mm strip between the two edges of the divider (in the solid
beyond the plane), were snapped onto one edge, so the divider ended in a cell above it."""
import contextlib
import io
import json
import os
import sys
import tempfile
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "benchmark", "agent_check"))

from cutmesh import mesher                  # noqa: E402
import make_two_pass                        # noqa: E402


def mesh(slant, fill=3):
    with tempfile.TemporaryDirectory() as d:
        with contextlib.redirect_stdout(io.StringIO()):
            make_two_pass.main([os.path.join(d, "two_pass.stl"), "--slant", str(slant)])
        md = {"domain": "two_pass.stl", "baseCellSize": 0.004, "surfaceRefinement": {"default": 1},
              "patchTypes": {"inlet": "patch", "outlet": "patch"}, "fillThinWalls": fill, "checkLeaks": True}
        with open(os.path.join(d, "m.json"), "w") as f:
            json.dump(md, f)
        return mesher.generate(mesher.load_config(os.path.join(d, "m.json")), log=lambda s: None)


class SlantedThinWall(unittest.TestCase):
    def test_no_leak_along_the_divider(self):
        for slant in (0.0025, 0.005, 0.01, 0.015):
            with self.subTest(slant=slant):
                R = mesh(slant)
                self.assertEqual(R["checks"]["leak"]["lines"], 0)
                # the end of the divider on x = 0: points on both of its edges
                P = R["points"]
                x0 = P[np.abs(P[:, 0]) < 1e-9]
                for y in (0.01975, 0.02025):
                    self.assertTrue((np.abs(x0[:, 1] - y) < 1e-9).any(), y)

    def test_fill_thin_walls_passes_alike(self):
        self.assertEqual(mesh(0.005, 3)["checks"]["leak"]["lines"], mesh(0.005, 8)["checks"]["leak"]["lines"])


if __name__ == "__main__":
    unittest.main()
