"""meshQuality (v1.4.0): the quality criteria of a case.  They reach the merging of cells
and the boundary layers where those leave theirs out; the faces breaking them are
reported at the end with where they are; relaxed criteria let the boundary layers keep
cells the strict ones reject (the count is reported); onViolation "error" stops after
writing the mesh.

python -m unittest discover -s tests
"""
import json
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from cutmesh.mesher import DEFAULTS, MeshQualityError, layer_spec, quality_limit, run  # noqa: E402
from cutmesh.layers import add_layers                                                  # noqa: E402
import test_concave_layers as tcl                                                      # noqa: E402

H = 0.01


def case(d, **md):
    tcl.cylinder_stl(os.path.join(d, "s.stl"), 4.37 * H, -3.13 * H, 3.13 * H)
    with open(os.path.join(d, "m.json"), "w") as f:
        json.dump(dict({"domain": "s.stl", "baseCellSize": H, "featureLevel": 0, "case": "case"}, **md), f)
    return os.path.join(d, "m.json")


class Report(unittest.TestCase):
    def test_violations_reported_and_error(self):
        with tempfile.TemporaryDirectory() as d:
            msgs = []
            R = run(case(d, meshQuality={"maxNonOrtho": 10, "maxSkewness": 0.5}), check=False, log=msgs.append)
            rep = R["quality_report"]
            no = rep["criteria"]["maxNonOrtho"]
            self.assertGreater(no["over"], 0)
            self.assertEqual(len(no["worst"]), 3)
            self.assertFalse(rep["passed"])
            self.assertTrue(any(m.startswith("meshQuality: ") and "faces over maxNonOrtho 10" in m for m in msgs))
            self.assertTrue(any("WARNING: meshQuality" in m for m in msgs))
            # the same with onViolation error: stops, the mesh written for inspection
            with self.assertRaises(MeshQualityError):
                run(case(d, meshQuality={"maxNonOrtho": 10, "onViolation": "error"}), check=False, log=lambda s: None)
            self.assertTrue(os.path.isfile(os.path.join(d, "case", "constant", "polyMesh", "owner")))
            # relaxed limits the mesh meets: passes, the strict count still reported
            R = run(case(d, meshQuality={"maxNonOrtho": 10, "relaxed": {"maxNonOrtho": 89},
                                         "onViolation": "error"}), check=False, log=lambda s: None)
            no = R["quality_report"]["criteria"]["maxNonOrtho"]
            self.assertGreater(no["over"], 0)
            self.assertEqual(no["overRelaxed"], 0)
            self.assertTrue(R["quality_report"]["passed"])


class Propagation(unittest.TestCase):
    def test_stages_take_the_case_criteria(self):
        cfg = dict(DEFAULTS, meshQuality={"maxNonOrtho": 50, "maxSkewness": 3, "relaxed": {"maxNonOrtho": 70}},
                   addLayers={"nLayers": 2}, _given=["meshQuality", "addLayers"])
        self.assertEqual(quality_limit(cfg, "maxNonOrtho", "mergeMaxNonOrtho"), 50)
        cfg2 = dict(cfg, mergeMaxNonOrtho=60, _given=["meshQuality", "mergeMaxNonOrtho"])
        self.assertEqual(quality_limit(cfg2, "maxNonOrtho", "mergeMaxNonOrtho"), 60)    # its own value wins
        spec = layer_spec(cfg)
        self.assertEqual((spec["maxNonOrtho"], spec["maxSkewness"], spec["relaxed"]), (50, 3, {"maxNonOrtho": 70}))
        spec = layer_spec(dict(cfg, addLayers={"maxNonOrtho": 40}))
        self.assertEqual(spec["maxNonOrtho"], 40)


class RelaxedLayers(unittest.TestCase):
    def test_relaxed_criteria_keep_layers(self):
        # a closed cylinder (cut cells, non-orthogonal faces) and strict criteria the layers
        # cannot meet: halved, then collapsed at most wall points; with relaxed ones the cells
        # they accept are kept (thinner) and counted
        spec = {"maxNonOrtho": 20, "nIter": 2, "nCollapseIter": 3}
        strict_msgs, relaxed_msgs = [], []
        M = tcl.ConcaveCorner().mesh()
        A = add_layers(M, spec, log=strict_msgs.append)
        B = add_layers(M, dict(spec, relaxed={"maxNonOrtho": 80}), log=relaxed_msgs.append)
        none = lambda msgs: float(next(m for m in msgs if "full thickness" in m).split("none ")[1].split("%")[0])  # noqa: E731
        self.assertGreater(none(strict_msgs), 50)               # collapsed at most points
        self.assertLess(none(relaxed_msgs), 5)                  # kept under the relaxed criteria
        self.assertGreater(B["layer_relaxed"], 0)
        self.assertEqual(A["layer_relaxed"], 0)
        self.assertTrue(any("relaxed criteria (maxNonOrtho 80" in m for m in relaxed_msgs))

    def test_relaxed_count_over_patch_groups(self):
        # with patchLayers the groups get their layers one after the other: the count is
        # that of all groups, not of the last one (the wall split into two patches)
        M = tcl.ConcaveCorner().mesh()
        p = M["patches"][0]
        h = p["nFaces"] // 2
        M = dict(M, patches=[dict(p, name="a", nFaces=h),
                             dict(p, name="b", startFace=p["startFace"] + h, nFaces=p["nFaces"] - h)])
        spec = {"maxNonOrtho": 20, "nIter": 2, "nCollapseIter": 3, "relaxed": {"maxNonOrtho": 80},
                "patchLayers": {"a": {"nLayers": 2}}}
        msgs = []
        R = add_layers(M, spec, log=msgs.append)
        per = [int(m.split(" halvings: ")[1].split(" cells")[0]) for m in msgs if " halvings: " in m]
        self.assertEqual(len(per), 2)
        self.assertTrue(all(n > 0 for n in per))
        self.assertEqual(R["layer_relaxed"], sum(per))


class SymmetryPlanes(unittest.TestCase):
    def test_bent_face(self):
        import numpy as np
        from cutmesh import quality, report
        # four faces of the plane y = 0 (normal +y) and, from 1, one bent a little off it
        Sf = np.array([[0, 1, 0], [0, 2, 0], [0, 1, 1e-6], [0, 1, 0], [1, 0, 0]], float)
        Cf = np.arange(15, dtype=float).reshape(5, 3)
        patches = [{"name": "mid", "type": "symmetryPlane", "startFace": 0, "nFaces": 2},
                   {"name": "bent", "type": "symmetryPlane", "startFace": 1, "nFaces": 3},
                   {"name": "wall", "type": "wall", "startFace": 4, "nFaces": 1}]
        logs = []
        out = quality.symmetry_planes(patches, Cf, Sf, logs.append)
        self.assertEqual([(o["patch"], o["faces"], o["at"]) for o in out], [("bent", 1, [6.0, 7.0, 8.0])])
        self.assertEqual(len(logs), 1)
        self.assertEqual(report.classify(logs[0])[0], "boundary.symmetryPlaneNotPlanar")
        # within OpenFOAM's tolerance (1e-15 on the squared difference of the unit normals)
        Sf[2] = [0, 1, 1e-8]
        self.assertEqual(quality.symmetry_planes(patches, Cf, Sf, logs.append), [])
        # opposite sides of a box in one patch: the normals cancel, no plane
        Sf = np.array([[0, 1, 0], [0, 1, 0], [0, -1, 0], [0, -1, 0]], float)
        Cf = np.arange(12, dtype=float).reshape(4, 3)
        logs = []
        out = quality.symmetry_planes([{"name": "sides", "type": "symmetryPlane", "startFace": 0,
                                        "nFaces": 4}], Cf, Sf, logs.append)
        self.assertEqual([(o["patch"], o["faces"]) for o in out], [("sides", 2)])
        self.assertEqual(report.classify(logs[0])[0], "boundary.symmetryPlaneNotPlanar")


if __name__ == "__main__":
    unittest.main()
