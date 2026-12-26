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

import numpy as np                                                                     # noqa: E402

from cutmesh import report                                                             # noqa: E402
from cutmesh import quality                                                            # noqa: E402
from cutmesh.mesher import (DEFAULTS, MeshQualityError, checkmesh_limits_check, join_skewed_wall_faces,  # noqa: E402
                            layer_spec, quality_limit, run)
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
        # (minVolumeRatio 0: the thinned layers stay even beside the larger cells outside them,
        # which test_layer_ends checks)
        spec = {"maxNonOrtho": 20, "nIter": 2, "nCollapseIter": 3, "minVolumeRatio": 0}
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


class CheckMeshLimits(unittest.TestCase):
    """#144: faces over checkMesh's limits are warned of without meshQuality (they gave the status
    ok before: the 0.5 mm rotor-stator example has 72.5 degrees)"""
    def q(self):
        # 3 internal faces (non-orthogonality 10, 75, 72) and 1 boundary face (skewness 5)
        return {"_nonorth": np.array([10.0, 75.0, 72.0]), "_skew": np.array([0.5, 1.0, 3.9]),
                "_skew_b": np.array([5.0]), "_C": np.arange(12.0).reshape(4, 3)}

    def test_warned_without_meshquality(self):
        msgs = []
        rep = checkmesh_limits_check(self.q(), [0, 1, 2, 3], None, msgs.append)
        self.assertEqual(rep["checked"], ["maxNonOrtho", "maxSkewness"])
        self.assertEqual(rep["maxNonOrtho"]["over"], 2)
        self.assertEqual(rep["maxNonOrtho"]["worst"], [[75.0, [3.0, 4.0, 5.0]], [72.0, [6.0, 7.0, 8.0]]])
        self.assertEqual(rep["maxSkewness"]["over"], 1)
        self.assertEqual(rep["maxSkewness"]["worst"], [[5.0, [9.0, 10.0, 11.0]]])
        self.assertEqual(len(msgs), 1)
        self.assertEqual(report.classify(msgs[0])[0], "quality.checkMeshLimits")
        self.assertIn("2 over non-orthogonality 70", msgs[0])
        self.assertIn("1 over skewness 4", msgs[0])

    def test_meshquality_sets_the_limit(self):
        # a limit meshQuality sets is its criterion (quality.criteria): counted, not warned of
        msgs = []
        rep = checkmesh_limits_check(self.q(), [0, 1, 2, 3], {"maxNonOrtho": 80}, msgs.append)
        self.assertEqual(rep["checked"], ["maxSkewness"])
        self.assertEqual(rep["maxNonOrtho"]["over"], 2)
        self.assertNotIn("non-orthogonality", msgs[0])
        msgs = []
        checkmesh_limits_check(self.q(), [0, 1, 2, 3], {"maxNonOrtho": 80, "maxSkewness": 6}, msgs.append)
        self.assertEqual(msgs, [])

    def test_within_the_limits(self):
        q = self.q()
        q["_nonorth"][:] = 10.0; q["_skew_b"][:] = 1.0
        msgs = []
        rep = checkmesh_limits_check(q, [0, 1, 2, 3], None, msgs.append)
        self.assertEqual((rep["maxNonOrtho"]["over"], rep["maxSkewness"]["over"]), (0, 0))
        self.assertEqual(msgs, [])


class SkewedWallFaces(unittest.TestCase):
    """#144: a small wall triangle on the next facet of a faceted wall, in the corner of a flat
    cell (folded by about 12 degrees, skewness about 9 from the cell's centre), joins the cell's main wall face"""
    def cell(self, drop=0.015):
        P = np.array([[0, 0, 0], [1, 0, 0], [1, 1, -drop], [0, 1, 0], [0, 0, .2], [1, 0, .2], [1, 1, .2],
                      [0, 1, .2], [.9, 1, 0], [1, .9, 0]], float)
        # outward (each edge the reverse of its partner's): the main wall face, the triangle
        # folded down at the corner (1, 1), the top and the four sides
        out = [[0, 3, 8, 9, 1], [2, 9, 8], [4, 5, 6, 7], [0, 1, 5, 4], [1, 9, 2, 6, 5], [3, 7, 6, 2, 8],
               [0, 4, 7, 3]]
        nn = np.array([len(f) for f in out])
        return P, nn, np.concatenate(out), np.zeros(len(out), np.int64),             [{"name": "walls", "type": "wall", "startFace": 0, "nFaces": len(out)}]

    def test_joined(self):
        P, nn, vv, own, patches = self.cell()
        q0 = quality.check(P, quality.FlatFaces((nn, vv)), own, np.zeros(0, np.int64), log=lambda s: None)
        self.assertGreater(q0["maxSkewness"], 4)
        self.assertEqual(q0["nOpenCells"], 0)
        nn2, vv2, own2, p2, nj = join_skewed_wall_faces(P, nn, vv, own, np.zeros(0, np.int64), patches, 1)
        self.assertEqual(nj, 1)
        self.assertEqual(len(nn2), 6)
        self.assertEqual(p2[0]["nFaces"], 6)
        q = quality.check(P, quality.FlatFaces((nn2, vv2)), own2, np.zeros(0, np.int64), log=lambda s: None)
        self.assertLess(q["maxSkewness"], 4)
        self.assertLess(q["maxClosedness"], 1e-12)
        self.assertEqual(q["nOpenCells"], 0)

    def test_fold_too_large(self):
        # folded by about 55 degrees: not one face; left as it is
        P, nn, vv, own, patches = self.cell(drop=0.1)
        nn2, _, _, _, nj = join_skewed_wall_faces(P, nn, vv, own, np.zeros(0, np.int64), patches, 1)
        self.assertEqual((nj, len(nn2)), (0, 7))


class NonOrthogonalPieces(unittest.TestCase):
    """#144: cut cells (pieces) with a face over checkMesh's non-orthogonality (70) are merge
    candidates too, merged where the union stays valid and within mergeMaxNonOrtho: the
    synthetic star_prism at 27 cells across had 3 such faces (71.3 degrees), with the splits of
    fillThinGaps 2 (off by default since v2.15.0)"""
    def test_star_prism(self):
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "benchmark"))
        import make_synthetic
        star = [(np.cos(a) * (0.5 if k % 2 == 0 else 0.18), np.sin(a) * (0.5 if k % 2 == 0 else 0.18))
                for k, a in enumerate(np.linspace(0, 2 * np.pi, 13)[:-1])]
        T = make_synthetic.extrude(star, 0, .4)
        span = float((T.reshape(-1, 3).max(0) - T.reshape(-1, 3).min(0)).max())
        with tempfile.TemporaryDirectory() as d:
            make_synthetic.write_binary(os.path.join(d, "s.stl"), T)
            with open(os.path.join(d, "m.json"), "w") as f:
                json.dump({"domain": "s.stl", "baseCellSize": span / 27, "surfaceRefinement": {"default": 2},
                           "fillThinGaps": 2}, f)
            msgs = []
            R = run(os.path.join(d, "m.json"), os.path.join(d, "case"), log=msgs.append)
        self.assertEqual(R["report"]["checks"]["checkMeshLimits"]["maxNonOrtho"]["over"], 0)
        self.assertTrue(any("with a face over 70 deg non-orthogonal" in m for m in msgs))


class SkewedMerges(unittest.TestCase):
    """#156: a merge may not make a face of the merged cell more skewed than checkMesh's limit
    (4): the synthetic cube_rotated at 27 cells across had an internal face of 5.2 between two
    cut cells, one of them the union of small pieces whose centre moved off the face"""
    def test_cube_rotated(self):
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "benchmark"))
        import make_synthetic
        T = make_synthetic.rotate(make_synthetic.rotate(make_synthetic.box([-.5, -.5, -.5], [.5, .5, .5]),
                                                        [0, 0, 1], 30), [1, 1, 0], 20)
        span = float((T.reshape(-1, 3).max(0) - T.reshape(-1, 3).min(0)).max())
        with tempfile.TemporaryDirectory() as d:
            make_synthetic.write_binary(os.path.join(d, "c.stl"), T)
            with open(os.path.join(d, "m.json"), "w") as f:
                json.dump({"domain": "c.stl", "baseCellSize": span / 27, "surfaceRefinement": {"default": 2}}, f)
            R = run(os.path.join(d, "m.json"), os.path.join(d, "case"), log=lambda s: None)
        lim = R["report"]["checks"]["checkMeshLimits"]
        self.assertEqual(lim["maxSkewness"]["over"], 0)
        self.assertEqual(lim["maxNonOrtho"]["over"], 0)


class FacePyramids(unittest.TestCase):
    """#158: checkMesh of openfoam.com (v2606) found 21 inverted face pyramids in the DrivAer mesh
    that cutmesh counted none of: its face centre (triangle areas as weights, a triangle's
    centroid) differs from openfoam.org's, which cutmesh computed.  Both are checked now; the
    two cells are those of the first face checkMesh reported"""
    def setUp(self):
        with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "data",
                               "inverted_pyramid_com.json")) as f:
            m = json.load(f)
        self.P = np.array(m["points"], float)
        self.nn = np.array([len(x) for x in m["faces"]], np.int64)
        self.vv = np.concatenate([np.array(x, np.int64) for x in m["faces"]])
        self.own, self.nei = np.array(m["owner"], np.int64), np.array(m["neighbour"], np.int64)

    def test_counted(self):
        q = quality.check(self.P, quality.FlatFaces((self.nn, self.vv)), self.own, self.nei, log=lambda s: None)
        self.assertEqual(q["nBadPyramidsOrg"], 0)
        self.assertGreater(q["nBadPyramidsCom"], 0)
        self.assertEqual(q["nBadPyramids"], q["nBadPyramidsCom"])

    def test_cells_bad(self):
        from cutmesh.layers import _cells_bad, _cells_bad_py
        for f in (_cells_bad, _cells_bad_py):
            self.assertTrue(f(self.P, self.nn, self.vv, self.own, self.nei, 2).any(), f.__name__)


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
