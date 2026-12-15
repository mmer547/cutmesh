"""refinementRegions shapes of v2.3.0 (sphere, cone, line, a closed STL) and their modes
(inside, outside, distance), and patchNames (solids renamed and merged into patches).

python -m unittest discover -s tests
"""
import json
import os
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from cutmesh import quality, readfoam, report                          # noqa: E402
from cutmesh.config import ConfigError, validate_config                # noqa: E402
from cutmesh.geometry import Cone, Polyline, RegionMode, Sphere, write_stl_ascii   # noqa: E402
from cutmesh.mesher import generate, load_config, run                  # noqa: E402
from test_refinement_box import box_tris                               # noqa: E402

H = 0.1


def _case(d, regions, **kw):
    T = box_tris([0, 0, 0], [2, 1, 1])
    floor = np.all(np.abs(T[:, :, 2]) < 1e-12, axis=1)
    write_stl_ascii(os.path.join(d, "s.stl"), [("walls", T[~floor]), ("floor", T[floor])])
    p = os.path.join(d, "m.json")
    with open(p, "w") as f:
        json.dump(dict({"domain": "s.stl", "baseCellSize": H, "refinementRegions": regions,
                        "fillThinGaps": 0, "fillThinWalls": 0}, **kw), f)
    return p


def mesh(regions, extra_files=(), **kw):
    with tempfile.TemporaryDirectory() as d:
        for name, solids in extra_files:
            write_stl_ascii(os.path.join(d, name), solids)
        M = generate(load_config(_case(d, regions, **kw)), log=lambda s: None)
    q = quality.check(M["points"], M["faces"], M["owner"], M["neighbour"], log=lambda s: None)
    return q["_C"], np.cbrt(q["_V"]), q, M


# beyond the buffer layers (2 cells per level) and one base cell: the base size
FAR = 2 * H + 2 * H / 2 + H


class Shapes(unittest.TestCase):
    def check(self, shape, regions, level, **kw):
        C, s, q, _ = mesh(regions, **kw)
        np.testing.assert_allclose(s[shape.sdf(C) < 0], H / 2 ** level, rtol=1e-6)
        np.testing.assert_allclose(s[shape.sdf(C) > FAR], H, rtol=1e-6)
        self.assertEqual(q["nNegVol"], 0)
        self.assertAlmostEqual(q["totalVol"], 2.0, places=9)
        return C, s

    def test_sphere(self):
        self.check(Sphere([1, 0.5, 0.5], 0.2), [{"sphere": {"centre": [1, 0.5, 0.5], "radius": 0.2}, "level": 2}], 2)

    def test_cone(self):
        c = {"point1": [0.6, 0.5, 0.5], "point2": [1.4, 0.5, 0.5], "radius1": 0.3, "radius2": 0.1}
        self.check(Cone(c["point1"], c["point2"], 0.3, 0.1), [{"cone": c, "level": 2}], 2)

    def test_hollow_cone(self):
        c = {"point1": [0.6, 0.5, 0.5], "point2": [1.4, 0.5, 0.5], "radius1": 0.4, "radius2": 0.4,
             "innerRadius1": 0.25, "innerRadius2": 0.25}
        C, s = self.check(Cone(c["point1"], c["point2"], 0.4, 0.4, 0.25, 0.25), [{"cone": c, "level": 1}], 1)
        # the hollow (beyond its buffer layers) keeps the base size
        r = np.hypot(C[:, 1] - 0.5, C[:, 2] - 0.5)
        hollow = (r < 0.1) & (C[:, 0] > 0.9) & (C[:, 0] < 1.1)
        self.assertTrue(hollow.any())
        np.testing.assert_allclose(s[hollow], H, rtol=1e-6)

    def test_hollow_cone_distance(self):
        # the distance to the walls of the hollow cone, not to the openings of the hollow
        c = Cone([0, 0, 0], [0, 0, 2], 1.0, 1.0, 0.8, 0.8)
        P = np.array([[0, 0, 0.01], [0, 0, 1], [0.9, 0, 1], [0.9, 0, -0.5], [1.5, 0, 1], [0, 0, -1]])
        np.testing.assert_allclose(c.sdf(P), [0.8, 0.8, -0.1, 0.5, 0.5, np.hypot(0.8, 1)], atol=1e-12)
        # mode distance: the axis near the openings stays at the base size
        c = {"point1": [0.6, 0.5, 0.5], "point2": [1.4, 0.5, 0.5], "radius1": 0.4, "radius2": 0.4,
             "innerRadius1": 0.3, "innerRadius2": 0.3}
        g = RegionMode(Cone(c["point1"], c["point2"], 0.4, 0.4, 0.3, 0.3), "distance", 0.02)
        C, s = self.check(g, [{"cone": c, "level": 1, "mode": "distance", "distance": 0.02}], 1)
        r = np.hypot(C[:, 1] - 0.5, C[:, 2] - 0.5)
        axis = (r < 0.1) & (np.abs(C[:, 0] - 0.6) < 0.1)
        self.assertTrue(axis.any())
        np.testing.assert_allclose(s[axis], H, rtol=1e-6)

    def test_line(self):
        pts = [[0.3, 0.5, 0.5], [1.0, 0.5, 0.5], [1.7, 0.5, 0.8]]
        self.check(Polyline(pts, 0.1), [{"line": {"points": pts, "radius": 0.1}, "level": 2}], 2)

    def test_stl_inside(self):
        # a closed STL box: refined inside as the box is
        lo, hi = [0.8, 0.3, 0.3], [1.6, 0.7, 0.7]
        from cutmesh.geometry import Box
        b = Box(lo, hi)
        C, s, q, _ = mesh([{"stl": "b.stl", "level": 2}], extra_files=[("b.stl", [("b", box_tris(lo, hi))])])
        np.testing.assert_allclose(s[b.inside(C)], H / 4, rtol=1e-6)
        np.testing.assert_allclose(s[b.sdf(C) > FAR], H, rtol=1e-6)
        self.assertAlmostEqual(q["totalVol"], 2.0, places=9)

    def test_outside(self):
        sph = Sphere([1, 0.5, 0.5], 0.3)
        C, s, q, _ = mesh([{"sphere": {"centre": [1, 0.5, 0.5], "radius": 0.3}, "level": 1, "mode": "outside"}])
        np.testing.assert_allclose(s[sph.sdf(C) > 0], H / 2, rtol=1e-6)
        np.testing.assert_allclose(s[sph.sdf(C) < -(2 * H / 2 + H)], H, rtol=1e-6)
        self.assertAlmostEqual(q["totalVol"], 2.0, places=9)

    def test_distance(self):
        # a shell around the sphere's surface; its middle stays coarse
        sph = Sphere([1, 0.5, 0.5], 0.4)
        C, s, q, _ = mesh([{"sphere": {"centre": [1, 0.5, 0.5], "radius": 0.4}, "level": 2,
                            "mode": "distance", "distance": 0.05}])
        d = sph.sdf(C)
        np.testing.assert_allclose(s[np.abs(d) < 0.05], H / 4, rtol=1e-6)
        mid = np.linalg.norm(C - [1, 0.5, 0.5], axis=1) < 0.15
        self.assertTrue(mid.any())
        self.assertTrue(np.all(s[mid] > H / 4 * 1.5))
        self.assertAlmostEqual(q["totalVol"], 2.0, places=9)

    def test_distance_of_an_stl(self):
        lo, hi = [0.6, 0.2, 0.2], [1.4, 0.8, 0.8]
        C, s, _, _ = mesh([{"stl": "b.stl", "level": 2, "mode": "distance", "distance": 0.05}],
                          extra_files=[("b.stl", [("b", box_tris(lo, hi))])])
        c = 0.5 * (np.array(lo) + hi)
        q = np.abs(C - c) - 0.5 * (np.array(hi) - lo)
        d = np.linalg.norm(np.maximum(q, 0), axis=1) + np.minimum(q.max(1), 0)
        np.testing.assert_allclose(s[np.abs(d) < 0.05], H / 4, rtol=1e-6)


class ShapeConfig(unittest.TestCase):
    def bad(self, region, text):
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaises(ConfigError) as cm:
                validate_config(load_config(_case(d, [region])), None)
        self.assertIn(text, str(cm.exception))

    def test_errors(self):
        self.bad({"level": 1}, "one of box, cylinder, sphere, cone, line, stl is required")
        self.bad({"sphere": {"centre": [0, 0, 0]}, "level": 1}, "radius is required")
        self.bad({"cone": {"point1": [0, 0, 0], "point2": [0, 0, 0], "radius1": 1, "radius2": 1}, "level": 1},
                 "must differ")
        self.bad({"cone": {"point1": [0, 0, 0], "point2": [0, 0, 1], "radius1": 0, "radius2": 0}, "level": 1},
                 "must not both be 0")
        self.bad({"cone": {"point1": [0, 0, 0], "point2": [0, 0, 1], "radius1": 1, "radius2": 1,
                           "innerRadius1": 1}, "level": 1}, "innerRadius1 must be less than radius1")
        self.bad({"line": {"points": [[0, 0, 0]], "radius": 1}, "level": 1}, "2 or more points")
        self.bad({"stl": "none.stl", "level": 1}, "none.stl")
        self.bad({"sphere": {"centre": [0, 0, 0], "radius": 1}, "level": 1, "mode": "near"}, "mode must be")
        self.bad({"sphere": {"centre": [0, 0, 0], "radius": 1}, "level": 1, "mode": "distance"},
                 "distance is required")
        self.bad({"sphere": {"centre": [0, 0, 0], "radius": 1}, "level": 1, "distance": 0.1},
                 "for mode \"distance\" only")


class PatchNames(unittest.TestCase):
    def run_case(self, names, **kw):
        with tempfile.TemporaryDirectory() as d:
            T = box_tris([0, 0, 0], [2, 1, 1])
            z0 = np.all(np.abs(T[:, :, 2]) < 1e-12, axis=1)
            z1 = np.all(np.abs(T[:, :, 2] - 1) < 1e-12, axis=1)
            x0 = np.all(np.abs(T[:, :, 0]) < 1e-12, axis=1)
            rest = ~(z0 | z1 | x0)
            write_stl_ascii(os.path.join(d, "s.stl"), [("ground", T[z0]), ("inlet", T[x0]),
                                                      ("top", T[z1]), ("sides", T[rest])])
            p = os.path.join(d, "m.json")
            with open(p, "w") as f:
                json.dump(dict({"domain": "s.stl", "baseCellSize": 0.25, "case": "c",
                                "patchNames": names}, **kw), f)
            logs = []
            R = run(p, log=logs.append, report=False)
            with open(os.path.join(d, "c", "constant", "polyMesh", "boundary")) as f:
                boundary = f.read()
        return R, logs, boundary

    def test_rename_and_merge(self):
        R, logs, boundary = self.run_case({"top": "walls", "sides": "walls", "inlet": "in"},
                                          patchTypes={"in": "patch"}, surfaceRefinement={"walls": 1})
        names = [p["name"] for p in R["patches"]]
        self.assertEqual(names, ["ground", "in", "walls"])
        nf = {p["name"]: p["nFaces"] for p in R["patches"]}
        self.assertIn("in\n    {\n        type            patch", boundary)
        self.assertTrue(any("top+sides -> walls" in m for m in logs), logs)
        self.assertFalse(any("WARNING" in m for m in logs), [m for m in logs if "WARNING" in m])
        # the same mesh as with the solids' own names, the faces of top and sides in one patch
        R0, _, _ = self.run_case({}, patchTypes={"inlet": "patch"}, surfaceRefinement={"top": 1, "sides": 1})
        n0 = {p["name"]: p["nFaces"] for p in R0["patches"]}
        self.assertEqual(nf, {"ground": n0["ground"], "in": n0["inlet"], "walls": n0["top"] + n0["sides"]})
        self.assertEqual(len(R["points"]), len(R0["points"]))
        self.assertEqual(len(R["owner"]), len(R0["owner"]))

    def test_unknown_solid_warned(self):
        _, logs, _ = self.run_case({"side": "walls"})
        w = [m for m in logs if "WARNING" in m]
        self.assertEqual(len(w), 1, w)
        self.assertIn("patchNames names 'side'", w[0])
        self.assertIn("did you mean 'sides'", w[0])

    def test_groups(self):
        R, logs, boundary = self.run_case({"top": "walls", "sides": "walls"},
                                          patchGroups={"walls": ["shell", "wall"], "inlet": ["ports"], "x": ["a"]},
                                          patchTypes={"inlet": "patch"})
        self.assertIn("walls\n    {\n        type            wall;\n        inGroups        List<word> 2(wall shell);",
                      boundary)
        self.assertIn("inlet\n    {\n        type            patch;\n        inGroups        List<word> 1(ports);",
                      boundary)
        self.assertIn("ground\n    {\n        type            wall;\n        inGroups        List<word> 1(wall);",
                      boundary)
        w = [m for m in logs if "WARNING" in m]
        self.assertEqual(len(w), 1, w)
        self.assertIn("patchGroups names 'x'", w[0])
        self.assertEqual(report.classify(w[0])[0], "meshDict.unknownSolid")
        with tempfile.TemporaryDirectory() as d:       # read back (ami and layers alone keep them)
            os.makedirs(os.path.join(d, "constant", "polyMesh"))
            with open(os.path.join(d, "constant", "polyMesh", "boundary"), "w") as f:
                f.write(boundary)
            g = {p["name"]: p.get("groups") for p in readfoam.read_boundary(d)}
            self.assertEqual(g, {"ground": None, "inlet": ["ports"], "walls": ["shell"]})
            # names with other characters of an OpenFOAM word (snappyHexMesh's motorBike_frame:016%13)
            with open(os.path.join(d, "constant", "polyMesh", "boundary"), "w") as f:
                f.write(boundary.replace("walls\n", "motorBike_frame:016%13\n"))
            self.assertEqual([p["name"] for p in readfoam.read_boundary(d)], ["ground", "inlet", "motorBike_frame:016%13"])
        with tempfile.TemporaryDirectory() as d:
            p = _case(d, [], patchGroups={"walls": ["two words"]})
            with self.assertRaisesRegex(ConfigError, "patchGroups.walls"):
                validate_config(load_config(p), None)

    def test_empty_patches(self):
        from cutmesh.mesher import final_patches
        P = [dict(name="a", type="wall", startFace=5, nFaces=3), dict(name="b", type="wall", startFace=8, nFaces=0),
             dict(name="c", type="cyclicAMI", startFace=8, nFaces=0), dict(name="d", type="patch", startFace=8,
                                                                            nFaces=2)]
        self.assertEqual(final_patches(P, {}, lambda s: None), P)
        logs = []
        out = final_patches(P, {"keepEmptyPatches": False, "patchGroups": {"d": ["g"]}}, logs.append)
        self.assertEqual([(p["name"], p.get("groups")) for p in out], [("a", None), ("c", None), ("d", ["g"])])
        self.assertEqual(logs, ["patches without faces not written (keepEmptyPatches false): b"])

    def test_bad_name(self):
        with tempfile.TemporaryDirectory() as d:
            p = _case(d, [], patchNames={"walls": "two words"})
            with self.assertRaises(ConfigError) as cm:
                validate_config(load_config(p), None)
        self.assertIn("patchNames.walls", str(cm.exception))

    def test_words_only_in_boundary(self):
        # patch names, types and groups go into boundary as words: text that would add entries or a
        # directive (#codeStream) is stopped in the meshDict and, from any other source, at the writer
        inject = "patch;\n#codeStream { code #{ #}; }\nx"
        for key, value in [("patchTypes", {"walls": inject}), ("patchNames", {"walls": "a;b"}),
                           ("patchGroups", {"walls": ["g}"]}), ("patchTypes", {"walls": "$x"})]:
            with tempfile.TemporaryDirectory() as d:
                p = _case(d, [], **{key: value})
                with self.assertRaisesRegex(ConfigError, key + ".walls"):
                    validate_config(load_config(p), None)
        from cutmesh.polymesh import write_polymesh
        with tempfile.TemporaryDirectory() as d:
            for patch in [dict(name="a;b", type="wall"), dict(name="a", type=inject),
                          dict(name="a", type="wall", groups=["(g)"])]:
                with self.assertRaisesRegex(ConfigError, "is not an OpenFOAM word"):
                    write_polymesh(d, np.zeros((4, 3)), [[0, 1, 2]], [0], [], [dict(startFace=0, nFaces=1, **patch)])


if __name__ == "__main__":
    unittest.main()
