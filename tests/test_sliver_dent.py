"""#183: a small cell at a curved wall that fails only the tet decomposition, which checkMesh does not look at, stays
where taking it away would leave a dent in the wall (0.34 cells in this pipe, 12 cells across and along the grid)."""
import json
import os
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import cutmesh                                                # noqa: E402
from cutmesh.geometry import write_stl_ascii                  # noqa: E402
from cutmesh.readfoam import read_mesh                        # noqa: E402

N, LENGTH = 12, 2.0


def pipe(n=512):
    """a pipe of diameter 1 along x"""
    t = 2 * np.pi * np.arange(n) / n
    a = np.c_[np.zeros(n), np.cos(t) / 2, np.sin(t) / 2]
    b = a + [LENGTH, 0, 0]
    a2, b2 = np.roll(a, -1, 0), np.roll(b, -1, 0)
    return [("inlet", np.stack([np.zeros((n, 3)), a2, a], 1)), ("outlet", np.stack([np.tile([LENGTH, 0, 0], (n, 1)), b, b2], 1)),
            ("wall", np.concatenate([np.stack([a, a2, b2], 1), np.stack([a, b2, b], 1)]))]


class WallOfAPipe(unittest.TestCase):
    def test_no_dent(self):
        with tempfile.TemporaryDirectory() as d:
            write_stl_ascii(os.path.join(d, "pipe.stl"), pipe())
            with open(os.path.join(d, "m.json"), "w") as f:
                json.dump({"domain": "pipe.stl", "case": "case", "baseCellSize": 1 / N, "surfaceRefinement": {"default": 0},
                           "patchTypes": {"inlet": "patch", "outlet": "patch", "wall": "wall"}}, f)
            r = cutmesh.mesh(os.path.join(d, "m.json"), log=lambda s: None)
            self.assertTrue(r.ok, r.error)
            m = read_mesh(os.path.join(d, "case"))
        p = next(p for p in m["patches"] if p["name"] == "wall")
        size, nodes = m["faces"]
        at = np.concatenate([[0], np.cumsum(size)])
        on = np.unique(nodes[at[p["startFace"]]:at[p["startFace"] + p["nFaces"]]])
        off = (np.hypot(m["points"][on, 1], m["points"][on, 2]) - 0.5) * N
        self.assertLess(np.abs(off).max(), 0.06)
        q = r.report["quality"]
        self.assertEqual((q["nNegVol"], q["nOpenCells"]), (0, 0))
        self.assertLess(q["maxNonOrth"], 70)
        self.assertLess(q["maxSkewness"], 4)


if __name__ == "__main__":
    unittest.main()
