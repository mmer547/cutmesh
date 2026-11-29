"""A body meeting a face of the domain that lies on a grid plane (#68): a cylinder through a
channel (the DFG 2D-1 shape), the channel's front and back on grid planes.  The faces on
those planes next to the cylinder have no fluid vertex: by the plain rule of the cut they
were all solid and the cylinder's wall passed through the grid vertices on the plane, up to
0.82 h off the circle (in a mesh one cell thick, the whole wall).  faces_on_plane counts
their surface vertices as fluid, so the face is split along the chord on the cylinder.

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
from cutmesh.layers import add_layers                         # noqa: E402
from cutmesh.mesher import load_config, generate              # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "benchmark", "repro"))
from junction_dent import channel_stl, wall_error, C, R, D    # noqa: E402


def channel_mesh(hfrac, nz, layers=0):
    h = D / hfrac
    msgs = []
    with tempfile.TemporaryDirectory() as d:
        channel_stl(os.path.join(d, "s.stl"), nz * h)
        md = {"domain": "s.stl", "baseCellSize": h, "surfaceRefinement": {"default": 0}, "featureLevel": 0,
              "fillThinGaps": 0, "fillThinWalls": 0, "thinCutCells": 0}
        with open(os.path.join(d, "m.json"), "w") as f:
            json.dump(md, f)
        M = generate(load_config(os.path.join(d, "m.json")), log=msgs.append)
    if layers:
        M = add_layers(M, {"nLayers": layers, "patches": ["cylinder"]}, log=msgs.append)
    return M, h, msgs


class CylinderThroughChannel(unittest.TestCase):
    def check(self, M, h):
        rv, rc = wall_error(M)
        # on the circle (the STL is a 192-gon: its chords lie up to 0.0013 h inside)
        self.assertLess(np.abs(rv).max(), 0.01 * h)
        self.assertLess(np.abs(rc).max(), 0.1 * h)
        q = quality.check(M["points"], M["faces"], M["owner"], M["neighbour"], log=lambda s: None)
        self.assertEqual(q["nNegVol"], 0)
        self.assertEqual(q["openCellEdges"], 0)
        self.assertLess(q["maxSkewness"], 4.0)
        self.assertLess(q["maxNonOrth"], 65.0)
        return q

    def test_one_cell_thick(self):
        M, h, msgs = channel_mesh(10, 1)
        self.check(M, h)
        self.assertTrue(any("faces on a face of the STL where a body meets it" in m for m in msgs))

    def test_two_cells_thick(self):
        M, h, _ = channel_mesh(10, 2)
        self.check(M, h)

    def test_layers_follow_the_circle(self):
        # the layers are extruded from the wall: on the circle, no arrowhead pattern
        M, h, _ = channel_mesh(10, 1, layers=4)
        self.check(M, h)


if __name__ == "__main__":
    unittest.main()
