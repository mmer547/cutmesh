"""#184: where a flat end meets a curved wall (the rim of a pipe) the level-set cut lost the wedge of fluid along the
edge in cells whose vertices were all snapped onto the walls: the edge was chamfered by up to a cell.  Without layers
the rim is cut by the STL planes, as the edges between flat walls are."""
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


def pipe(angle, length, n=256):
    """a pipe of diameter 1 along x, turned by angle (degrees) about z: (axes, [(name, triangles)])"""
    a = np.radians(angle)
    ax = np.array([[np.cos(a), np.sin(a), 0], [-np.sin(a), np.cos(a), 0], [0, 0, 1.0]])
    t = 2 * np.pi * np.arange(n + 1) / n
    ring = np.stack([0 * t, 0.5 * np.cos(t), 0.5 * np.sin(t)], 1)
    ring[-1] = ring[0]
    e = np.array([length, 0, 0])
    p, q, o = ring[:-1], ring[1:], np.zeros((n, 3))
    walls = np.concatenate([np.stack([p, q + e, q], 1), np.stack([p, p + e, q + e], 1)])
    walls = walls[:, ::-1] if np.einsum("j,j", np.cross(*(walls[0, 1:] - walls[0, 0])), walls[0, 0]) < 0 else walls
    return ax, [(name, T @ ax) for name, T in (("walls", walls), ("inlet", np.stack([o, q, p], 1)),
                                                  ("outlet", np.stack([o + e, p + e, q + e], 1)))]


class RimCut(unittest.TestCase):
    def chamfer(self, n, angle, length, **keys):
        """(the largest distance, in cells, of the walls patch's points from the wall, the report)"""
        ax, solids = pipe(angle, length)
        with tempfile.TemporaryDirectory() as d:
            write_stl_ascii(os.path.join(d, "s.stl"), solids)
            with open(os.path.join(d, "m.json"), "w") as f:
                json.dump(dict({"domain": "s.stl", "case": "case", "baseCellSize": 1 / n,
                                "surfaceRefinement": {"default": 0}, "featureLevel": 0}, **keys), f)
            r = cutmesh.mesh(os.path.join(d, "m.json"), log=lambda s: None)
            self.assertTrue(r.ok, r.error)
            m = read_mesh(os.path.join(d, "case"))
        p = next(p for p in m["patches"] if p["name"] == "walls")
        sizes, nodes = m["faces"]
        at = np.concatenate([[0], np.cumsum(sizes)])
        v = np.unique(nodes[at[p["startFace"]]:at[p["startFace"] + p["nFaces"]]])
        x = m["points"][v] @ ax.T
        q = r.report["quality"]
        self.assertEqual(q["nNegVol"] + q["nOpenCells"], 0)
        self.assertLess(q["maxNonOrth"], 70)
        self.assertLess(q["maxSkewness"], 4)
        return np.abs(np.hypot(x[:, 1], x[:, 2]) - 0.5).max() * n

    def test_rim_of_a_turned_pipe(self):
        for n, angle, length in CASES:
            with self.subTest(n=n, angle=angle, length=length):
                self.assertLess(self.chamfer(n, angle, length), 0.06)


# cells across, angle, length.  The wedge was lost to: the level-set cut; the sliver rule (a cap on one wall);
# the rounding of the STL's coordinates in the convexity check; the rule for cells touching the wall; and two vertex
# ids for one point of the rim (a loop through both; a chain of cells merged to a skewness over 4)
CASES = ((16, 30, 2.02), (13, 38, 2.02), (12, 22, 2.02), (16, 38, 2.02), (13, 22, 2.04), (19, 15, 2.03), (16, 38, 2.04))


if __name__ == "__main__":
    unittest.main()
