"""Pockets of small cells at a wall joined to the fluid through one cell only (#111):
quality.wall_pockets on hand-made cell graphs, the warning and its code, and the report.
Since v2.11.1 the mesher removes those it can (#144): small cells no merge kept valid,
together below quality.POCKET_RATIO of the one cell they join, with the faces they share
close to the STL.

python -m unittest discover -s tests
"""
import json
import os
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

from cutmesh import quality, report                    # noqa: E402
from cutmesh.mesher import run, wall_pocket_check       # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "benchmark"))
import make_synthetic                                   # noqa: E402


def graph(internal, boundary, V):
    """owner, neighbour, patches of a mesh with the internal faces [(a, b)] and the boundary
    faces {patch: (type, [cells])}"""
    own = [a for a, _ in internal]
    nei = [b for _, b in internal]
    patches, start = [], len(internal)
    for name, (typ, cells) in boundary.items():
        own += cells
        patches.append({"name": name, "type": typ, "startFace": start, "nFaces": len(cells)})
        start += len(cells)
    C = np.zeros((len(V), 3))
    C[:, 0] = np.arange(len(V))
    return np.array(own), np.array(nei), np.array(V, float), C, patches


class Pockets(unittest.TestCase):
    def test_kinds(self):
        # 0, 3, 6: big cells (volume 1) in a row.  1-2: two small cells at the wall joined to 0
        # only: a pocket.  4: a small wall cell joined to 0 and 3 (two ways out): not one.
        # 5: a small cell joined to 3 only, with a face on the outlet: not one.  7: a small
        # cell joined to 6 only with no boundary face (inside the fluid): not one.  8: a cell
        # of half the volume of 6 (not small) joined to 6 only at the wall: not one.
        V = [1, 0.001, 0.002, 1, 0.003, 0.004, 1, 0.001, 0.5]
        internal = [(0, 3), (3, 6), (0, 1), (1, 2), (0, 2), (0, 4), (3, 4), (3, 5), (6, 7), (6, 8)]
        boundary = {"inlet": ("patch", [0]), "outlet": ("patch", [5, 6]),
                    "body": ("wall", [1, 1, 2, 4, 5, 8]), "floor": ("wall", [2])}
        own, nei, V, C, patches = graph(internal, boundary, V)
        pk = quality.wall_pockets(own, nei, V, C, patches)
        self.assertEqual(len(pk), 1)
        p = pk[0]
        self.assertEqual(p["cells"], [1, 2])
        self.assertEqual(p["joinedTo"], 0)
        self.assertAlmostEqual(p["volume"], 0.003)
        self.assertAlmostEqual(p["volumeRatio"], 0.003)
        self.assertEqual(p["patches"], ["body", "floor"])
        self.assertAlmostEqual(p["at"][0], (1 * 0.001 + 2 * 0.002) / 0.003, places=5)

    def test_ratio_and_order(self):
        # the small cells are those below ratio x the largest neighbour; pockets come smallest
        # volume ratio first
        V = [1, 0.02, 1, 0.005]
        own, nei, V, C, patches = graph([(0, 1), (0, 2), (2, 3)], {"w": ("wall", [1, 3])}, V)
        self.assertEqual([p["cells"] for p in quality.wall_pockets(own, nei, V, C, patches)], [[3]])
        self.assertEqual([p["cells"] for p in quality.wall_pockets(own, nei, V, C, patches, ratio=0.05)],
                         [[3], [1]])
        self.assertEqual(quality.wall_pockets(own, nei, V, C, patches, ratio=0.001), [])

    def test_warning(self):
        # the check logs a warning with a stable code and gives the report's entry
        V = [1, 0.001, 1]
        own, nei, V, C, patches = graph([(0, 1), (0, 2)], {"w": ("wall", [1, 0, 2])}, V)
        msgs = []
        rep = wall_pocket_check(None, None, own, nei, patches, {"C": C, "V": V}, msgs.append)
        self.assertEqual(rep["count"], 1)
        self.assertEqual(rep["ratio"], quality.POCKET_RATIO)
        self.assertEqual(rep["items"][0]["joinedTo"], 0)
        (w,) = [m for m in msgs if "WARNING" in m]
        self.assertEqual(report.classify(w)[0], "mesh.wallPockets")
        self.assertIn("1 cells of 0.001 of cell 0's volume", w)
        msgs = []
        V[1] = 0.5
        rep = wall_pocket_check(None, None, own, nei, patches, {"C": C, "V": V}, msgs.append)
        self.assertEqual(rep, {"count": 0, "ratio": quality.POCKET_RATIO, "items": []})
        self.assertFalse(any("WARNING" in m for m in msgs))


class Removed(unittest.TestCase):
    @staticmethod
    def rotated_cube(**md):
        # the synthetic cube_rotated at 36 cells across: a small cell beside a sliver the mesher
        # removes, then joined to one cell only (and its mirror image), 0.002 of that cell (made
        # by the splits of fillThinGaps 2, off by default since v2.15.0)
        T = make_synthetic.rotate(make_synthetic.rotate(make_synthetic.box([-.5, -.5, -.5], [.5, .5, .5]),
                                                        [0, 0, 1], 30), [1, 1, 0], 20)
        span = float((T.reshape(-1, 3).max(0) - T.reshape(-1, 3).min(0)).max())
        with tempfile.TemporaryDirectory() as d:
            make_synthetic.write_binary(os.path.join(d, "c.stl"), T)
            with open(os.path.join(d, "m.json"), "w") as f:
                json.dump(dict({"domain": "c.stl", "baseCellSize": span / 36, "surfaceRefinement": {"default": 2},
                                "fillThinGaps": 2},
                               **md), f)
            msgs = []
            R = run(os.path.join(d, "m.json"), os.path.join(d, "case"), log=msgs.append)
        return R, msgs

    def test_rotated_cube(self):
        R, msgs = self.rotated_cube()
        ch = R["report"]["checks"]
        self.assertEqual(ch["wallPockets"]["count"], 0)
        self.assertLess(abs(ch["volume"]["difference"]), 1e-4)
        self.assertTrue(any("in 2 pockets below 0.01" in m for m in msgs), [m for m in msgs if "slivers" in m])

    def test_not_on_other_patches(self):
        # on a patch of type patch (an inlet, say) the cells have another way out: kept, with
        # their faces on that patch
        R, msgs = self.rotated_cube(patchTypes={"walls": "patch"})
        self.assertFalse(any("pockets below" in m for m in msgs), [m for m in msgs if "slivers" in m])
        self.assertEqual(R["report"]["mesh"]["cells"], self.rotated_cube()[0]["report"]["mesh"]["cells"] + 2)


if __name__ == "__main__":
    unittest.main()
