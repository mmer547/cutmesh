"""externalFlow (v1.2.0): an outer box with bodies taken out by a mesh boolean.  A building
sunk into the ground: the solid is removed, the box faces become named patches (type
patch unless patchTypes says otherwise), the building's solid a wall; changing only the
box remeshes the same way.  A hollow body: its closed cavity is a second fluid region,
removed by the seed point.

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
from cutmesh.geometry import STLError, write_stl_ascii  # noqa: E402
from cutmesh.mesher import DEFAULTS, load_config, generate    # noqa: E402

try:
    import manifold3d  # noqa: F401
    HAVE_M3 = True
except ImportError:
    HAVE_M3 = False

NAMES = {"xmin": "inlet", "xmax": "outlet", "zmin": "ground", "ymin": "sides", "ymax": "sides", "zmax": "top"}


def box_tris(lo, hi, inward=False):
    x0, y0, z0 = lo; x1, y1, z1 = hi
    V = np.array([[x0, y0, z0], [x1, y0, z0], [x1, y1, z0], [x0, y1, z0],
                  [x0, y0, z1], [x1, y0, z1], [x1, y1, z1], [x0, y1, z1]], float)
    F = np.array([(0, 2, 1), (0, 3, 2), (4, 5, 6), (4, 6, 7), (0, 1, 5), (0, 5, 4),
                  (1, 2, 6), (1, 6, 5), (2, 3, 7), (2, 7, 6), (3, 0, 4), (3, 4, 7)])
    return V[F[:, ::-1] if inward else F]


def mesh(d, ext, **kw):
    md = dict({"externalFlow": ext, "baseCellSize": 0.2, "fillThinGaps": 0, "fillThinWalls": 0}, **kw)
    with open(os.path.join(d, "m.json"), "w") as f:
        json.dump(md, f)
    msgs = []
    M = generate(load_config(os.path.join(d, "m.json")), log=msgs.append)
    q = quality.check(M["points"], M["faces"], M["owner"], M["neighbour"], log=lambda s: None)
    return M, q, msgs


@unittest.skipUnless(HAVE_M3, "manifold3d is not installed")
class ExternalFlow(unittest.TestCase):
    def test_building_on_the_ground(self):
        with tempfile.TemporaryDirectory() as d:
            # sunk 0.3 into the ground: the part below the box is cut off by the boolean
            write_stl_ascii(os.path.join(d, "bld.stl"), [("building", box_tris([1, 0.6, -0.3], [1.6, 1.4, 1.0]))])
            ext = {"box": {"min": [0, 0, 0], "max": [4, 2, 2]}, "bodies": ["bld.stl"], "names": NAMES}
            M, q, _ = mesh(d, ext, patchTypes={"ground": "wall"})
            types = {p["name"]: p["type"] for p in M["patches"]}
            self.assertEqual(types, {"inlet": "patch", "outlet": "patch", "sides": "patch", "ground": "wall",
                                     "top": "patch", "building": "wall"})
            self.assertTrue(all(p["nFaces"] > 0 for p in M["patches"]))
            self.assertAlmostEqual(q["totalVol"], 16 - 0.6 * 0.8 * 1.0, places=9)
            self.assertEqual(q["nNegVol"], 0)
            # only the box changes: the same patches, the volume of the new box
            ext["box"] = {"min": [-1, 0, 0], "max": [6, 3, 2.5]}
            M2, q2, _ = mesh(d, ext, patchTypes={"ground": "wall"})
            self.assertEqual({p["name"]: p["type"] for p in M2["patches"]}, types)
            self.assertAlmostEqual(q2["totalVol"], 7 * 3 * 2.5 - 0.6 * 0.8 * 1.0, places=9)

    def test_seed_removes_a_closed_cavity(self):
        with tempfile.TemporaryDirectory() as d:
            # a hollow body (outer shell, inner shell turned inwards): its cavity is fluid too
            tris = np.concatenate([box_tris([1, 1, 1], [3, 3, 3]), box_tris([1.4, 1.4, 1.4], [2.6, 2.6, 2.6], True)])
            write_stl_ascii(os.path.join(d, "hollow.stl"), [("body", tris)])
            ext = {"box": {"min": [0, 0, 0], "max": [4, 4, 4]}, "bodies": ["hollow.stl"]}
            outside = 64 - 8
            cavity = 1.2 ** 3
            _, q, msgs = mesh(d, ext, minRegionVolume=0)
            self.assertAlmostEqual(q["totalVol"], outside + cavity, places=9)
            self.assertTrue(any("2 separate regions" in m for m in msgs))
            _, q, msgs = mesh(d, dict(ext, seed=[0.5, 0.5, 0.5]), minRegionVolume=0)
            self.assertAlmostEqual(q["totalVol"], outside, places=9)
            _, q, _ = mesh(d, dict(ext, seed=[2.0, 2.0, 2.0]), minRegionVolume=0)
            self.assertAlmostEqual(q["totalVol"], cavity, places=9)


class ExternalFill(unittest.TestCase):
    """method fill (v2.4.0): the box faces and the bodies as they are, the fluid filled from
    seed; bodies that are not closed, without manifold3d"""

    def test_building_as_with_the_boolean(self):
        with tempfile.TemporaryDirectory() as d:
            write_stl_ascii(os.path.join(d, "bld.stl"), [("building", box_tris([1, 0.6, -0.3], [1.6, 1.4, 1.0]))])
            ext = {"box": {"min": [0, 0, 0], "max": [4, 2, 2]}, "bodies": ["bld.stl"], "names": NAMES,
                   "seed": [0.3, 0.3, 1.5], "method": "fill"}
            M, q, msgs = mesh(d, ext, patchTypes={"ground": "wall"})
            self.assertEqual({p["name"]: p["type"] for p in M["patches"]},
                             {"inlet": "patch", "outlet": "patch", "sides": "patch", "ground": "wall",
                              "top": "patch", "building": "wall"})
            self.assertTrue(all(p["nFaces"] > 0 for p in M["patches"]))
            self.assertAlmostEqual(q["totalVol"], 16 - 0.6 * 0.8 * 1.0, places=9)
            self.assertEqual(q["nNegVol"], 0)
            self.assertTrue(any("the fluid filled from seed" in m for m in msgs))
            self.assertTrue(any("volume check: skipped" in m for m in msgs))

    def test_open_and_overlapping_bodies(self):
        from test_open_surface import box_tris as grid_box
        with tempfile.TemporaryDirectory() as d:
            # a body with a hole smaller than the cells, one overlapping it, one sunk into the
            # ground with its bottom (below the box) missing
            write_stl_ascii(os.path.join(d, "a.stl"), [("a", grid_box((1, 0.6, 0.6), (2, 1.4, 1.4), n=10, skip={(1, 4, 4)}))])
            write_stl_ascii(os.path.join(d, "b.stl"), [("b", grid_box((1.6, 0.8, 0.8), (2.6, 1.2, 1.6), n=10))])
            write_stl_ascii(os.path.join(d, "c.stl"), [("c", grid_box((3, 0.4, -0.4), (3.4, 0.8, 0.6), n=10,
                                                                      skip={(4, i, j) for i in range(10) for j in range(10)}))])
            ext = {"box": {"min": [0, 0, 0], "max": [4, 2, 2]}, "bodies": ["a.stl", "b.stl", "c.stl"],
                   "seed": [0.3, 0.3, 1.5]}
            M, q, msgs = mesh(d, ext, surfaceRefinement={"default": 1})
            self.assertTrue(any("method fill" in m or "not a closed" in m or "manifold3d is not installed" in m
                                for m in msgs if m.startswith("externalFlow:")))
            vol = 16 - 1 * 0.8 * 0.8 - 1.0 * 0.4 * 0.8 + 0.4 * 0.4 * 0.6 - 0.4 * 0.4 * 0.6
            vol = 16 - (0.8 * 0.8 * 1.0 + 1.0 * 0.4 * 0.8 - 0.4 * 0.4 * 0.6) - 0.4 * 0.4 * 0.6
            self.assertAlmostEqual(q["totalVol"], vol, delta=0.01)
            self.assertEqual(q["nNegVol"], 0)
            names = {p["name"] for p in M["patches"]}
            self.assertTrue({"a", "b", "c"} <= names)

    def test_sides_of_open_and_overlapping_bodies(self):
        """the sides by the fill, in Rust and in Python, against the boxes: only the seed's
        region is fluid, though the parity of crossings is wrong where bodies overlap or cut
        the box"""
        from test_open_surface import box_tris as grid_box
        from cutmesh.mesher import domain_surface
        with tempfile.TemporaryDirectory() as d:
            boxes = [((2, 2, 2), (6, 6, 6), {(1, 3, 3)}), ((4.3, 4.3, 4.3), (8.1, 8.1, 8.1), set()),
                     ((7.1, 1.1, -1.3), (9.3, 3.2, 2.2), {(4, 2, 2)})]
            for k, (lo, hi, skip) in enumerate(boxes):
                write_stl_ascii(os.path.join(d, f"{k}.stl"), [(f"b{k}", grid_box(lo, hi, n=8, skip=skip))])
            with open(os.path.join(d, "m.json"), "w") as f:
                json.dump({"externalFlow": {"box": {"min": [0, 0, 0], "max": [10, 10, 10]},
                                            "bodies": ["0.stl", "1.stl", "2.stl"], "seed": [1, 1, 9],
                                            "method": "fill"},
                           "baseCellSize": 1.0, "surfaceRefinement": {"default": 2}}, f)
            dom = domain_surface(load_config(os.path.join(d, "m.json")), log=lambda s: None)
            Q = np.random.default_rng(0).uniform(-0.5, 10.5, (40000, 3))
            truth = ((Q > 0) & (Q < 10)).all(1)
            for lo, hi, _ in boxes:
                truth &= ~((Q > lo) & (Q < hi)).all(1)
            planes = np.array([0, 10] + [v for lo, hi, _ in boxes for v in lo + hi])
            far = np.abs(Q[:, :, None] - planes).min((1, 2)) > 0.05     # (the sides in a closed hole may go either way)
            rs = dom.inside(Q)
            np.testing.assert_array_equal(rs, dom._flood.inside(Q, parity=dom._rs.inside_parity))
            np.testing.assert_array_equal(rs[far], truth[far])

    def test_seed(self):
        with tempfile.TemporaryDirectory() as d:
            write_stl_ascii(os.path.join(d, "bld.stl"), [("building", box_tris([1, 0.6, 0], [1.6, 1.4, 1.0]))])
            ext = {"box": {"min": [0, 0, 0], "max": [4, 2, 2]}, "bodies": ["bld.stl"], "method": "fill"}
            with self.assertRaises(STLError) as cm:
                mesh(d, ext)
            self.assertIn("give externalFlow.seed", str(cm.exception))
            with self.assertRaises(STLError) as cm:
                mesh(d, dict(ext, seed=[5, 1, 1]))
            self.assertIn("is not inside the box", str(cm.exception))

    def test_without_manifold3d(self):
        from unittest import mock
        with tempfile.TemporaryDirectory() as d, mock.patch.dict(sys.modules, {"manifold3d": None}):
            write_stl_ascii(os.path.join(d, "bld.stl"), [("building", box_tris([1, 0.6, 0], [1.6, 1.4, 1.0]))])
            ext = {"box": {"min": [0, 0, 0], "max": [4, 2, 2]}, "bodies": ["bld.stl"], "seed": [0.3, 0.3, 1.5]}
            _, q, msgs = mesh(d, ext)
            self.assertAlmostEqual(q["totalVol"], 16 - 0.6 * 0.8 * 1.0, places=9)
            self.assertTrue(any("manifold3d is not installed" in m for m in msgs))
            with self.assertRaises(STLError) as cm:
                mesh(d, dict(ext, method="boolean"))
            self.assertIn("pip install manifold3d", str(cm.exception))

    @unittest.skipUnless(HAVE_M3, "manifold3d is not installed")
    def test_boolean_needs_closed_bodies(self):
        from test_open_surface import box_tris as grid_box
        with tempfile.TemporaryDirectory() as d:
            write_stl_ascii(os.path.join(d, "a.stl"), [("a", grid_box((1, 0.6, 0.6), (2, 1.4, 1.4), n=10, skip={(1, 4, 4)}))])
            ext = {"box": {"min": [0, 0, 0], "max": [4, 2, 2]}, "bodies": ["a.stl"], "seed": [0.3, 0.3, 1.5],
                   "method": "boolean"}
            with self.assertRaises(STLError) as cm:
                mesh(d, ext)
            self.assertIn('method "fill" does not', str(cm.exception))

    def test_not_manifold_of_both_manifold3d_versions(self):
        """a body that is not closed: up to 3.x Manifold() has an error status, 4.0 raises
        ManifoldError; the same NotClosed (#141)"""
        from types import SimpleNamespace as NS
        from cutmesh.external import NotClosed, _manifold

        class ManifoldError(Exception):
            pass

        def raises(mesh):
            raise ManifoldError("Not manifold")
        errors = NS(NoError=NS(name="NoError"), NotManifold=NS(name="NotManifold"))
        old = NS(Mesh64=lambda **k: None, Error=errors, Manifold=lambda m: NS(status=lambda: errors.NotManifold))
        new = NS(Mesh64=lambda **k: None, Error=errors, Manifold=raises, ManifoldError=ManifoldError)
        for m3, why in ((old, "(NotManifold)"), (new, "(Not manifold)")):
            with self.assertRaises(NotClosed) as cm:
                _manifold(m3, np.zeros((3, 3)), np.zeros((1, 3)), np.zeros(1), "body a.stl")
            self.assertIn(why, str(cm.exception))

    def test_body_filled_through_a_hole(self):
        """#142: the fluid goes into a body through a hole larger than the cells: the mesh has
        no wall there, and a warning says so (none with a hole smaller than the cells)"""
        from test_open_surface import box_tris as grid_box
        from cutmesh.report import warnings_of
        with tempfile.TemporaryDirectory() as d:
            for name, skip in (("large", {(1, i, j) for i in range(10) for j in range(10)}), ("small", {(1, 4, 4)})):
                write_stl_ascii(os.path.join(d, name + ".stl"),
                                [(name, grid_box((1, 0.6, 0.6), (2, 1.4, 1.4), n=10, skip=skip))])
            ext = {"box": {"min": [0, 0, 0], "max": [4, 2, 2]}, "seed": [0.3, 0.3, 1.5], "method": "fill"}
            M, _, msgs = mesh(d, dict(ext, bodies=["large.stl"]))
            self.assertEqual({p["name"]: p["nFaces"] for p in M["patches"]}["large"], 0)
            w = warnings_of(msgs)
            self.assertEqual([x["code"] for x in w if x["code"] != "stl.openEdges"], ["fluid.bothSides"])
            self.assertIn("'large' (100% of its area)", w[-1]["message"])
            _, _, msgs = mesh(d, dict(ext, bodies=["small.stl"]))
            self.assertNotIn("fluid.bothSides", [x["code"] for x in warnings_of(msgs)])

    def test_solids_the_mesh_lost(self):
        """#142: a solid smaller than the cells gets no face: a warning; one in another body
        (no fluid at it) and one in a region the seed removes do not"""
        from cutmesh.report import warnings_of
        with tempfile.TemporaryDirectory() as d:
            write_stl_ascii(os.path.join(d, "big.stl"), [("big", box_tris([1, 0.6, 0.6], [2, 1.4, 1.4]))])
            write_stl_ascii(os.path.join(d, "hidden.stl"), [("hidden", box_tris([1.3, 0.8, 0.8], [1.7, 1.2, 1.2]))])
            write_stl_ascii(os.path.join(d, "tiny.stl"), [("tiny", box_tris([3.08, 1.08, 1.08], [3.12, 1.12, 1.12]))])
            ext = {"box": {"min": [0, 0, 0], "max": [4, 2, 2]}, "seed": [0.3, 0.3, 1.5], "method": "fill",
                   "bodies": ["big.stl", "hidden.stl", "tiny.stl"]}
            M, _, msgs = mesh(d, ext)
            n = {p["name"]: p["nFaces"] for p in M["patches"]}
            self.assertEqual((n["hidden"], n["tiny"]), (0, 0))
            w = warnings_of(msgs)
            self.assertEqual([x["code"] for x in w], ["boundary.solidLost"], w)
            self.assertIn("['tiny']", w[0]["message"])

    @unittest.skipUnless(HAVE_M3, "manifold3d is not installed")
    def test_solid_of_a_removed_region_is_not_lost(self):
        from cutmesh.report import warnings_of
        with tempfile.TemporaryDirectory() as d:
            write_stl_ascii(os.path.join(d, "hollow.stl"), [
                ("shell", box_tris([1, 1, 1], [3, 3, 3])), ("cavity", box_tris([1.4, 1.4, 1.4], [2.6, 2.6, 2.6], True))])
            ext = {"box": {"min": [0, 0, 0], "max": [4, 4, 4]}, "bodies": ["hollow.stl"], "seed": [0.5, 0.5, 0.5]}
            M, _, msgs = mesh(d, ext, minRegionVolume=0)
            self.assertEqual({p["name"]: p["nFaces"] for p in M["patches"]}["cavity"], 0)
            self.assertEqual(warnings_of(msgs), [])


class SeedCell(unittest.TestCase):
    def test_the_cell_holding_the_seed(self):
        # a big cell [0, 1]^3 and a small one beside it: the seed at x = 0.97 is in the big
        # cell, although the small cell's centre is nearer (as a refined cell across a thin
        # wall can be)
        from cutmesh.mesher import seed_cell

        def faces(lo, hi):
            lo, hi = np.array(lo, float), np.array(hi, float)
            F, S = [], []
            for ax in range(3):
                for s in (-1, 1):
                    f = 0.5 * (lo + hi)
                    f[ax] = lo[ax] if s < 0 else hi[ax]
                    n = np.zeros(3)
                    n[ax] = s
                    F.append(f)
                    S.append(n * np.prod([hi[a] - lo[a] for a in range(3) if a != ax]))
            return np.array(F), np.array(S)

        F0, S0 = faces([0, 0, 0], [1, 1, 1])
        F1, S1 = faces([1, 0, 0], [1.1, 0.1, 0.1])
        Cc = np.array([[0.5, 0.5, 0.5], [1.05, 0.05, 0.05]])
        x = np.array([0.97, 0.05, 0.05])
        self.assertEqual(int(np.argmin(np.linalg.norm(Cc - x, axis=1))), 1)
        c, out = seed_cell(x, Cc, np.concatenate([F0, F1]), np.concatenate([S0, S1]),
                           np.zeros(0, int), np.zeros(0, int), np.array([0] * 6 + [1] * 6))
        self.assertEqual(c, 0)
        self.assertLess(out, 0)


class ExternalFlowInput(unittest.TestCase):
    def test_domain_or_external(self):
        with tempfile.TemporaryDirectory() as d:
            write_stl_ascii(os.path.join(d, "s.stl"), [("walls", box_tris([0, 0, 0], [1, 1, 1]))])
            ext = {"box": {"min": [0, 0, 0], "max": [1, 1, 1]}}
            for extra, msg in (({}, "domain (an STL) or externalFlow"),
                               ({"domain": "s.stl", "externalFlow": ext}, "not both"),
                               ({"externalFlow": {"box": {"min": [0, 0, 0], "max": [1, 0, 1]}}}, "the box is empty"),
                               ({"externalFlow": dict(ext, names={"front": "inlet"})}, "unknown keys"),
                               ({"externalFlow": dict(ext, bodies=["none.stl"])}, "file not found")):
                cfg = dict(DEFAULTS, baseCellSize=0.1, _base=d, **extra)
                with self.assertRaises(ConfigError) as cm:
                    validate_config(cfg, None)
                self.assertIn(msg, str(cm.exception))
            validate_config(dict(DEFAULTS, baseCellSize=0.1, _base=d, externalFlow=ext), None)


if __name__ == "__main__":
    unittest.main()
