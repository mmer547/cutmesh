"""addLayers.yPlus (v2.2.0): the layer at the wall from a target y+, by the skin friction of a
turbulent flat plate.  The channel of test_layer_settings (floor and ceiling); the point planes
above the floor and below the ceiling are the layer interfaces.

python -m unittest discover -s tests
"""
import math
import os
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from cutmesh import quality, report                           # noqa: E402
from cutmesh.config import ConfigError, validate_config       # noqa: E402
from cutmesh.layers import add_layers, first_layer_for_yplus, patch_settings   # noqa: E402
from cutmesh.mesher import DEFAULTS                           # noqa: E402
from test_layer_settings import H, base_mesh, channel_stl, planes   # noqa: E402

# Re 1e5: Cf 0.005848, u_tau 0.05407, y = 1.849e-4 y+: y+ 5.41 puts the first cell centre 1 mm
# from the wall, in a layer 2 mm thick
YP = {"target": 5.41, "velocity": 1.0, "length": 1.0, "nu": 1e-5}


class Formula(unittest.TestCase):
    def test_flat_plate(self):
        f = first_layer_for_yplus({"target": 1, "velocity": 10, "length": 1, "nu": 1.5e-5})
        Re = 10 * 1 / 1.5e-5
        Cf = (2 * math.log10(Re) - 0.65) ** -2.3
        self.assertAlmostEqual(f["Re"], Re, delta=1e-6 * Re)
        self.assertAlmostEqual(f["Cf"], Cf, delta=1e-12)
        self.assertAlmostEqual(f["Cf"], 0.004027, delta=1e-6)
        # the wall shear stress of the plate, tau_w / rho = Cf U^2 / 2 = u_tau^2
        self.assertAlmostEqual(f["uTau"] ** 2, 0.5 * Cf * 10 ** 2, delta=1e-12)
        # y+ at the first cell centre is the target; the layer is twice as thick
        self.assertAlmostEqual(f["wallDistance"] * f["uTau"] / 1.5e-5, 1.0, delta=1e-12)
        self.assertAlmostEqual(f["firstLayerThickness"], 2 * f["wallDistance"], delta=1e-15)
        self.assertAlmostEqual(f["firstLayerThickness"], 6.686e-5, delta=1e-8)

    def test_scaling(self):
        # y grows with y+ and nu, shrinks with the velocity
        a = first_layer_for_yplus(dict(YP))
        self.assertAlmostEqual(first_layer_for_yplus(dict(YP, target=2 * YP["target"]))["wallDistance"],
                               2 * a["wallDistance"], delta=1e-15)
        self.assertLess(first_layer_for_yplus(dict(YP, velocity=2.0))["wallDistance"], a["wallDistance"])


class Layers(unittest.TestCase):
    def test_first_layer(self):
        # relativeSizes stays true (the default): the yPlus layer is in metres all the same
        spec = {"patches": ["floor"], "nLayers": 4, "expansionRatio": 1.2, "yPlus": YP}
        msgs = []
        M = add_layers(base_mesh(), spec, log=msgs.append)
        t1 = first_layer_for_yplus(YP)["firstLayerThickness"]
        self.assertAlmostEqual(t1, 0.002, delta=2e-6)
        z = planes(M, True)
        self.assertAlmostEqual(z[1], t1, places=9)
        np.testing.assert_allclose(np.diff(z[:5]), t1 * 1.2 ** np.arange(4), rtol=1e-6)
        q = quality.check(M["points"], M["faces"], M["owner"], M["neighbour"], log=lambda s: None)
        self.assertEqual(q["nNegVol"], 0)
        self.assertEqual(len(M["layer_yplus"]), 1)
        self.assertEqual(M["layer_yplus"][0]["patches"], ["floor"])
        self.assertAlmostEqual(M["layer_yplus"][0]["firstLayerThickness"], t1)
        self.assertTrue(any("addLayers: yPlus 5.41" in m and "first layer" in m for m in msgs), msgs)
        self.assertTrue(any("below 5e5" in m for m in msgs))           # Re 1e5: maybe laminar
        self.assertFalse(any("WARNING" in m for m in msgs))

    def test_patch_override(self):
        # the ceiling takes only another target from its entry, the rest from addLayers' yPlus
        spec = {"patches": ["floor"], "nLayers": 3, "expansionRatio": 1.2, "yPlus": YP,
                "patchLayers": {"ceiling": {"yPlus": {"target": YP["target"] / 2}}}}
        M = add_layers(base_mesh(), spec, log=lambda s: None)
        tf = first_layer_for_yplus(YP)["firstLayerThickness"]
        tc = first_layer_for_yplus(dict(YP, target=YP["target"] / 2))["firstLayerThickness"]
        self.assertAlmostEqual(planes(M, True)[1], tf, places=9)
        self.assertAlmostEqual(planes(M, False)[1], tc, places=9)
        by = {tuple(y["patches"]): y for y in M["layer_yplus"]}
        self.assertEqual(set(by), {("floor",), ("ceiling",)})
        self.assertAlmostEqual(by[("ceiling",)]["target"], YP["target"] / 2)
        self.assertEqual(by[("ceiling",)]["velocity"], YP["velocity"])

    def test_order_of_mixed_groups(self):
        # relative 0.3 of 0.05 m cells (0.015 m) is thinner than a 0.02 m yPlus layer: the
        # yPlus group goes first (thickest first), though 0.3 > 0.02 as numbers
        yc = dict(YP, target=YP["target"] * 10)
        spec = {"patches": ["floor"], "nLayers": 1, "finalLayerThickness": 0.3,
                "patchLayers": {"ceiling": {"yPlus": yc}}}
        msgs = []
        M = add_layers(base_mesh(), spec, log=msgs.append)
        order = [m for m in msgs if m.startswith("addLayers: patches")]
        self.assertEqual(len(order), 2, order)
        self.assertIn("ceiling", order[0])
        self.assertAlmostEqual(planes(M, False)[1], first_layer_for_yplus(yc)["firstLayerThickness"], places=9)
        self.assertAlmostEqual(planes(M, True)[1], 0.3 * H, places=9)

    def test_settings_per_patch(self):
        # an entry's thickness replaces addLayers' yPlus and the other way round
        spec = {"yPlus": YP, "patchLayers": {"a": {"firstLayerThickness": 0.1},
                                             "b": {"yPlus": {"target": 1}}}}
        g = {tuple(ns): e for e, ns in patch_settings(spec, ["a", "b", "c"])}
        self.assertNotIn("yPlus", g[("a",)])
        self.assertEqual(g[("b",)]["yPlus"], dict(YP, target=1))
        self.assertEqual(g[("c",)]["yPlus"], YP)
        g = {tuple(ns): e for e, ns in patch_settings(
            {"finalLayerThickness": 0.3, "patchLayers": {"a": {"yPlus": YP}}}, ["a", "b"])}
        self.assertNotIn("finalLayerThickness", g[("a",)])
        self.assertEqual(g[("b",)]["finalLayerThickness"], 0.3)

    def test_comment_in_yplus(self):
        # comment keys may hold lists: they must not break the grouping of the patches
        spec = {"yPlus": dict(YP, _note=["water"]), "patchLayers": {"a": {"yPlus": {"target": 1, "//": {"x": 1}}}}}
        g = {tuple(ns): e for e, ns in patch_settings(spec, ["a", "b", "c"])}
        self.assertEqual(sorted(g), [("a",), ("b", "c")])
        self.assertEqual(g[("a",)]["yPlus"]["target"], 1)

    def test_low_reynolds(self):
        with self.assertRaises(ValueError):
            first_layer_for_yplus({"target": 1, "velocity": 0.01, "length": 0.01, "nu": 0.001})

    def test_report(self):
        M = add_layers(base_mesh(), {"patches": ["floor"], "yPlus": YP}, log=lambda s: None)
        rep = report.build("mesh", [], R=M)
        y = rep["layers"]["yPlus"]
        self.assertEqual(len(y), 1)
        self.assertEqual(y[0]["patches"], ["floor"])
        for k in ("target", "velocity", "length", "nu", "Re", "Cf", "uTau", "wallDistance", "firstLayerThickness"):
            self.assertIsInstance(y[0][k], float, k)
        self.assertNotIn("layers", report.build("mesh", [], R=add_layers(base_mesh(), {"patches": ["floor"]},
                                                                           log=lambda s: None)))


class Config(unittest.TestCase):
    def check(self, al, log=None):
        with tempfile.TemporaryDirectory() as d:
            channel_stl(os.path.join(d, "s.stl"))
            cfg = dict(DEFAULTS, domain="s.stl", baseCellSize=H, addLayers=al, _base=d)
            validate_config(cfg, log)

    def test_unknown_key_warned(self):
        msgs = []
        self.check({"yPlus": dict(YP, rho=1.2)}, msgs.append)
        self.assertTrue(any("WARNING" in m and "rho" in m for m in msgs), msgs)

    def test_accepted(self):
        self.check({"yPlus": YP})
        self.check({"yPlus": YP, "patchLayers": {"floor": {"yPlus": {"target": 30}}}})
        self.check({"patchLayers": {"floor": {"yPlus": YP}}})

    def test_rejected(self):
        for al, word in (({"yPlus": YP, "firstLayerThickness": 0.1}, "not both"),
                         ({"yPlus": YP, "finalLayerThickness": 0.3}, "not both"),
                         ({"patchLayers": {"floor": {"yPlus": YP, "firstLayerThickness": 0.1}}}, "not both"),
                         ({"patchLayers": {"floor": {"yPlus": {"target": 1}}}}, "velocity"),
                         ({"yPlus": {"target": 1, "velocity": 1, "length": 1}}, "nu"),
                         ({"yPlus": dict(YP, nu=0)}, "nu"),
                         ({"yPlus": {"target": 1, "velocity": 0.01, "length": 0.01, "nu": 0.001}}, "Re"),
                         ({"yPlus": YP, "patchLayers": {"floor": {"yPlus": {"velocity": 1e-4}}}},
                          "patchLayers.floor.yPlus: Re")):
            with self.subTest(al=al):
                with self.assertRaises(ConfigError) as cm:
                    self.check(al)
                self.assertIn(word, str(cm.exception))


if __name__ == "__main__":
    unittest.main()
