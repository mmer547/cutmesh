"""addLayers settings of v1.1.0: firstLayerThickness (the layer at the wall) and patchLayers
(the number of layers, expansion ratio and thickness per patch).  A channel with a floor
and a ceiling: the point planes above the floor and below the ceiling, away from the side
walls, are the layer interfaces.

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
from cutmesh.config import ConfigError, validate_config       # noqa: E402
from cutmesh.geometry import write_stl_ascii                  # noqa: E402
from cutmesh.layers import add_layers, patch_settings         # noqa: E402
from cutmesh.mesher import DEFAULTS, load_config, generate    # noqa: E402

H = 0.05          # base cell
LX, LY, LZ = 0.6, 0.3, 0.3


def channel_stl(path):
    V = np.array([[0, 0, 0], [LX, 0, 0], [LX, LY, 0], [0, LY, 0],
                  [0, 0, LZ], [LX, 0, LZ], [LX, LY, LZ], [0, LY, LZ]], float)
    quads = {"floor": (0, 3, 2, 1), "ceiling": (4, 5, 6, 7),
             "walls": [(0, 1, 5, 4), (2, 3, 7, 6), (1, 2, 6, 5), (0, 4, 7, 3)]}
    out = []
    for name, q in quads.items():
        qs = q if isinstance(q, list) else [q]
        out.append((name, np.array([V[[a, b, c]] for a, b, c, d in qs] + [V[[a, c, d]] for a, b, c, d in qs])))
    write_stl_ascii(path, out)


_MESH = None


def base_mesh():
    global _MESH
    if _MESH is None:
        with tempfile.TemporaryDirectory() as d:
            channel_stl(os.path.join(d, "s.stl"))
            with open(os.path.join(d, "m.json"), "w") as f:
                json.dump({"domain": "s.stl", "baseCellSize": H, "fillThinGaps": 0, "fillThinWalls": 0}, f)
            _MESH = generate(load_config(os.path.join(d, "m.json")), log=lambda s: None)
    return _MESH


def planes(M, at_floor):
    """z of the point planes next to the floor (or below the ceiling) in the middle of the
    channel, sorted away from that wall, up to one base cell"""
    P = np.asarray(M["points"])
    mid = (np.abs(P[:, 0] - LX / 2) < 0.12) & (np.abs(P[:, 1] - LY / 2) < 0.06)
    d = P[mid, 2] if at_floor else LZ - P[mid, 2]
    return np.unique(np.round(d[d < 0.99 * H], 12))


class FirstLayerThickness(unittest.TestCase):
    def test_absolute(self):
        spec = {"patches": ["floor"], "nLayers": 4, "expansionRatio": 1.2, "relativeSizes": False,
                "firstLayerThickness": 0.002}
        M = add_layers(base_mesh(), spec, log=lambda s: None)
        z = planes(M, True)
        self.assertAlmostEqual(z[1], 0.002, places=9)                  # the first layer
        np.testing.assert_allclose(np.diff(z[:5]), 0.002 * 1.2 ** np.arange(4), rtol=1e-6)
        q = quality.check(M["points"], M["faces"], M["owner"], M["neighbour"], log=lambda s: None)
        self.assertEqual(q["nNegVol"], 0)

    def test_relative_same_as_final(self):
        # first = final / r^(N-1): the same layers
        a = add_layers(base_mesh(), {"patches": ["floor"], "nLayers": 3, "expansionRatio": 1.5,
                                     "finalLayerThickness": 0.36}, log=lambda s: None)
        b = add_layers(base_mesh(), {"patches": ["floor"], "nLayers": 3, "expansionRatio": 1.5,
                                     "firstLayerThickness": 0.16}, log=lambda s: None)
        np.testing.assert_allclose(planes(a, True), planes(b, True), atol=1e-12)


class PatchLayers(unittest.TestCase):
    def test_two_walls(self):
        spec = {"patches": ["floor"], "nLayers": 2, "expansionRatio": 1.2, "relativeSizes": False,
                "firstLayerThickness": 0.003,
                "patchLayers": {"ceiling": {"nLayers": 5, "expansionRatio": 1.1, "firstLayerThickness": 0.001}}}
        msgs = []
        M = add_layers(base_mesh(), spec, log=msgs.append)
        zf, zc = planes(M, True), planes(M, False)
        np.testing.assert_allclose(np.diff(zf[:3]), [0.003, 0.0036], rtol=1e-6)
        np.testing.assert_allclose(np.diff(zc[:6]), 0.001 * 1.1 ** np.arange(5), rtol=1e-6)
        self.assertEqual(len(M["layer_passes"]), 2)
        q = quality.check(M["points"], M["faces"], M["owner"], M["neighbour"], log=lambda s: None)
        self.assertEqual(q["nNegVol"], 0)
        self.assertEqual(q["openCellEdges"], 0)
        self.assertFalse(any("WARNING" in m for m in msgs))

    def test_unknown_patch(self):
        # a group with no faces (an unknown name, which check_names only warns about) is skipped
        for spec in ({"patches": ["missing"], "patchLayers": {"missing": {"nLayers": 4}}},
                     {"patches": ["floor"], "patchLayers": {"missing": {"nLayers": 4}}}):
            M = add_layers(base_mesh(), spec, log=lambda s: None)
            q = quality.check(M["points"], M["faces"], M["owner"], M["neighbour"], log=lambda s: None)
            self.assertEqual(q["nNegVol"], 0)
        self.assertEqual(len(M["layer_passes"]), 1)               # the floor's

    def test_settings_per_patch(self):
        spec = {"nLayers": 3, "finalLayerThickness": 0.3,
                "patchLayers": {"a": {"firstLayerThickness": 0.1}, "b": {"nLayers": 3}}}
        g = patch_settings(spec, ["a", "b", "c"])
        self.assertEqual([ns for _, ns in g], [["a"], ["b", "c"]])
        self.assertNotIn("finalLayerThickness", g[0][0])          # first replaces final
        self.assertEqual(g[0][0]["firstLayerThickness"], 0.1)

    def test_both_thicknesses_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            channel_stl(os.path.join(d, "s.stl"))
            for al in ({"finalLayerThickness": 0.3, "firstLayerThickness": 0.1},
                       {"patchLayers": {"floor": {"finalLayerThickness": 0.3, "firstLayerThickness": 0.1}}}):
                cfg = dict(DEFAULTS, domain="s.stl", baseCellSize=H, addLayers=al, _base=d)
                with self.assertRaises(ConfigError) as cm:
                    validate_config(cfg, None)
                self.assertIn("not both", str(cm.exception))


if __name__ == "__main__":
    unittest.main()
