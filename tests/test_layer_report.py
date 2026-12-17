"""The layers in the JSON report (v2.2.0): coverage (wall points with layers of full
thickness, reduced ones and none) as the log gives it, and the thickness ratio of the cell
outside the layers over the outermost layer.  The channel of test_layer_settings.

python -m unittest discover -s tests
"""
import json
import os
import re
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from cutmesh import quality, report                           # noqa: E402
from cutmesh.layers import add_layers, layer_report           # noqa: E402
from cutmesh.mesher import run                                # noqa: E402
from test_layer_settings import H, LX, LY, base_mesh, channel_stl     # noqa: E402


def geometry(M):
    q = quality.check(np.asarray(M["points"]), M["faces"], np.asarray(M["owner"]), np.asarray(M["neighbour"]),
                      log=lambda s: None)
    return M["owner"], M["neighbour"], q["_C"], q["_Cf"], q["_Sf"]


def logged(msgs):
    """(full, reduced, none) of the log lines, in per cent"""
    return [tuple(float(x) for x in re.search(r"full thickness ([\d.]+)%, reduced ([\d.]+)%, none ([\d.]+)%",
                                               m).groups()) for m in msgs if "full thickness" in m]


class Report(unittest.TestCase):
    def test_coverage_and_ratio(self):
        # 2 layers, ratio 1.2, the outer one 0.3 H: layers 0.25 H + 0.3 H; the interior
        # points move away from the wall too, so the cell outside is taken from the point
        # planes in the middle of the floor
        msgs = []
        M = add_layers(base_mesh(), {"patches": ["floor"], "nLayers": 2, "expansionRatio": 1.2,
                                     "finalLayerThickness": 0.3}, log=msgs.append)
        st = M["layer_stats"]
        self.assertEqual(len(st), 1)
        rep = layer_report(st, geometry(M))
        c = rep["coverage"]
        self.assertEqual(c["wallPoints"], st[0]["wallPoints"])
        self.assertAlmostEqual(c["full"] + c["reduced"] + c["none"], 1.0, places=3)
        (lf,) = logged(msgs)
        np.testing.assert_allclose([100 * c["full"], 100 * c["reduced"], 100 * c["none"]], lf, atol=0.051)
        self.assertEqual(rep["layerCells"], st[0]["layerCells"])
        self.assertEqual(set(rep["patches"]), {"floor"})
        tr = rep["thicknessRatio"]
        self.assertEqual(tr["faces"], rep["layerCells"] // 2)
        P = np.asarray(M["points"])
        mid = (np.abs(P[:, 0] - LX / 2) < 0.12) & (np.abs(P[:, 1] - LY / 2) < 0.06)
        z = np.unique(np.round(P[mid, 2], 5))
        self.assertAlmostEqual(z[2], 0.55 * H, places=9)
        self.assertAlmostEqual(tr["median"], (z[3] - z[2]) / (z[2] - z[1]), delta=0.01)
        self.assertGreaterEqual(tr["p95"], tr["median"])
        self.assertGreaterEqual(tr["max"], tr["p95"])
        self.assertEqual(rep["patches"]["floor"]["thicknessRatio"], tr)
        self.assertEqual(rep["patches"]["floor"]["nLayers"], 2)

    def test_groups(self):
        # two groups of patches: each patch has its own figures, the totals add up
        spec = {"patches": ["floor"], "nLayers": 2, "finalLayerThickness": 0.3,
                "patchLayers": {"ceiling": {"nLayers": 3}}}
        msgs = []
        M = add_layers(base_mesh(), spec, log=msgs.append)
        rep = layer_report(M["layer_stats"], geometry(M))
        self.assertEqual(set(rep["patches"]), {"floor", "ceiling"})
        self.assertEqual(rep["patches"]["ceiling"]["nLayers"], 3)
        self.assertEqual(rep["coverage"]["wallPoints"],
                         sum(p["coverage"]["wallPoints"] for p in rep["patches"].values()))
        self.assertEqual(rep["thicknessRatio"]["faces"],
                         sum(p["thicknessRatio"]["faces"] for p in rep["patches"].values()))
        self.assertEqual(len(logged(msgs)), 2)
        # the time of the layers (v2.7.0): the sums over the groups, and the iterations
        st = M["layer_stats"]
        self.assertEqual(set(rep["seconds"]), {"setup", "iterations", "result"})
        for k in ("setup", "iterations", "result"):
            self.assertAlmostEqual(rep["seconds"][k], sum(x["seconds"][k] for x in st), places=2)
        self.assertEqual(rep["iterations"], sum(x["iterations"] for x in st))
        self.assertGreaterEqual(rep["iterations"], 2)
        # without the geometry: the coverage only
        rep = layer_report(M["layer_stats"])
        self.assertNotIn("thicknessRatio", rep)
        self.assertIn("coverage", rep["patches"]["floor"])

    def test_collapsed_points_have_no_layers(self):
        # a point collapsed at a sharp edge (target thickness 0) is counted as none, not
        # full: the three fractions add up to 1
        msgs = []
        M = add_layers(base_mesh(), {"patches": ["floor", "walls"], "minNormalCos": 0.99}, log=msgs.append)
        self.assertTrue(any(re.search(r", [1-9]\d* collapsed", m) for m in msgs), msgs)
        (lf,) = logged(msgs)
        self.assertAlmostEqual(sum(lf), 100.0, delta=0.15)
        s = M["layer_stats"][0]
        self.assertEqual(s["full"] + s["reduced"] + s["none"], s["wallPoints"])


    def test_worst_faces(self):
        # with the cell volumes: the faces of the largest ratios (#111), each with its cells,
        # thicknesses and volume ratio, and the faces over 10, 100 and 1000
        M = add_layers(base_mesh(), {"patches": ["floor", "walls"], "minNormalCos": 0.99, "nLayers": 3},
                       log=lambda s: None)
        q = quality.check(np.asarray(M["points"]), M["faces"], np.asarray(M["owner"]), np.asarray(M["neighbour"]),
                          log=lambda s: None)
        rep = layer_report(M["layer_stats"], geometry(M) + (q["_V"],))
        tr = rep["thicknessRatio"]
        w = tr["worst"]
        self.assertEqual(len(w), min(10, tr["faces"]))
        self.assertAlmostEqual(w[0]["ratio"], tr["max"])
        self.assertEqual(w[0]["at"], tr["maxAt"])
        self.assertEqual([x["ratio"] for x in w], sorted((x["ratio"] for x in w), reverse=True))
        own, nei = np.asarray(M["owner"]), np.asarray(M["neighbour"])
        for x in w:
            self.assertIn(x["patch"], {"floor", "walls"})
            self.assertAlmostEqual(x["ratio"], x["thickness"][0] / x["thickness"][1])
            out, last = x["cells"]
            self.assertTrue(np.any((own[:len(nei)] == out) & (nei == last)))
            self.assertAlmostEqual(x["volumeRatio"], q["_V"][last] / q["_V"][out])
        self.assertEqual(set(tr["over"]), {"10", "100", "1000"})
        self.assertGreaterEqual(tr["over"]["10"], tr["over"]["100"])
        self.assertGreaterEqual(tr["over"]["100"], tr["over"]["1000"])
        self.assertEqual(min(tr["over"]["10"], 10), sum(x["ratio"] > 10 for x in w))
        # per patch: the counts, no list
        self.assertNotIn("worst", rep["patches"]["floor"]["thicknessRatio"])
        self.assertEqual(sum(p["thicknessRatio"]["over"]["10"] for p in rep["patches"].values()), tr["over"]["10"])

    def test_concave_cylinder(self):
        # the closed cylinder of test_concave_layers (concave edges where the ends meet the
        # side wall): the report gives the coverage of the log and a ratio at every layer face
        from test_concave_layers import ConcaveCorner
        msgs = []
        M = add_layers(ConcaveCorner.mesh(), {"nLayers": 3}, log=msgs.append)
        rep = layer_report(M["layer_stats"], geometry(M))
        c = rep["coverage"]
        (lf,) = logged(msgs)
        np.testing.assert_allclose([100 * c["full"], 100 * c["reduced"], 100 * c["none"]], lf, atol=0.051)
        self.assertEqual(rep["thicknessRatio"]["faces"], rep["layerCells"] // 3)
        self.assertGreater(rep["thicknessRatio"]["median"], 0)


class Run(unittest.TestCase):
    def mesh(self, check, **extra):
        with tempfile.TemporaryDirectory() as d:
            channel_stl(os.path.join(d, "s.stl"))
            p = os.path.join(d, "m.json")
            with open(p, "w") as f:
                json.dump({"domain": "s.stl", "baseCellSize": H, "fillThinGaps": 0, "fillThinWalls": 0,
                           "addLayers": {"patches": ["floor", "ceiling"], "nLayers": 2}, **extra}, f)
            msgs = []
            R = run(p, os.path.join(d, "case"), log=msgs.append, check=check, report=False)
            return report.build("mesh", msgs, R=R), msgs

    def test_report(self):
        rep, msgs = self.mesh(True)
        L = rep["layers"]
        self.assertEqual(set(L["patches"]), {"floor", "ceiling"})
        self.assertGreater(L["thicknessRatio"]["faces"], 0)
        self.assertNotIn("yPlus", L)
        self.assertTrue(any("over the outermost layer: median" in m for m in msgs))
        self.assertTrue(any(re.search(r"faces over 10: \d+, 100: \d+, 1000: \d+", m) for m in msgs), msgs)
        self.assertIn("worst", L["thicknessRatio"])
        self.assertEqual(rep["checks"]["wallPockets"]["count"], 0)
        json.loads(report.dumps(rep))
        rep, _ = self.mesh(False)                   # -noCheck: no geometry, the coverage only
        self.assertIn("coverage", rep["layers"])
        self.assertNotIn("thicknessRatio", rep["layers"])

    def test_report_of_a_mesh_breaking_the_criteria(self):
        # meshQuality with onViolation "error" stops the run (exit 2): its report still has
        # the layers, which may be why
        # (the closed cylinder of test_concave_layers: its cut cells are not orthogonal;
        # addLayers keeps its own maxNonOrtho, so the layers stay)
        from cutmesh.mesher import MeshQualityError
        from test_concave_layers import cylinder_stl
        h = 0.01
        with tempfile.TemporaryDirectory() as d:
            cylinder_stl(os.path.join(d, "s.stl"), 4.37 * h, -3.13 * h, 3.13 * h)
            p = os.path.join(d, "m.json")
            with open(p, "w") as f:
                json.dump({"domain": "s.stl", "baseCellSize": h, "surfaceRefinement": {"default": 0},
                           "addLayers": {"nLayers": 2, "maxNonOrtho": 89},
                           "meshQuality": {"maxNonOrtho": 1, "onViolation": "error"}}, f)
            with self.assertRaises(MeshQualityError) as cm:
                run(p, os.path.join(d, "case"), log=lambda s: None, report=False)
        L = cm.exception.report["layers"]
        self.assertIn("coverage", L)
        self.assertGreater(L["thicknessRatio"]["faces"], 0)


if __name__ == "__main__":
    unittest.main()
