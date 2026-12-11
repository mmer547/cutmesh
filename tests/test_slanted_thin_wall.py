"""#101: a flat solid wall a quarter of a cell thick, slanted to the grid (Cartesian base).

The two-pass channel of benchmark/agent_check/two_pass_leak: a divider 0.5 mm thick, slanted
by 0.005 over its 0.17 m (1.7 degrees), in cells of 2 mm (surfaceRefinement 1) refined to 1 mm
by fillThinWalls next to it.  Where the finer cells meet the coarser ones along the divider,
their hanging vertices on its far side followed a parent snapped onto the near side, so a cell
lost its last solid vertex and the divider vanished in it: 343 lines through it before the
fix, the same with fillThinWalls 3, 5 and 8."""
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
        for slant in (0.0025, 0.005, 0.01):
            with self.subTest(slant=slant):
                R = mesh(slant)
                leak = R["checks"]["leak"]
                at = np.asarray(R["leak_lines"]).reshape(-1, 2, 3).mean(1)
                # the lines left are at the end of the divider on the inlet / outlet plane
                # (x = 0, within the first cell): a feature snap there, not this fix
                self.assertLessEqual(leak["lines"], 2)
                self.assertTrue((at[:, 0] < 0.002).all(), at)

    def test_fill_thin_walls_passes_alike(self):
        self.assertEqual(mesh(0.005, 3)["checks"]["leak"]["lines"], mesh(0.005, 8)["checks"]["leak"]["lines"])


if __name__ == "__main__":
    unittest.main()
