"""Refinement by curvature (curvatureRefinement, v2.4.0): the curvature the surface has at each
triangle, the level it asks for, the mesh, the checks of the meshDict and snappyHexMesh's
curvatureLevel."""
import json
import os
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from cutmesh.config import ConfigError, validate_config                  # noqa: E402
from cutmesh.geometry import Surface, write_stl_ascii                   # noqa: E402
from cutmesh.mesher import (DEFAULTS, curvature_levels, generate, load_config,   # noqa: E402
                            surface_curvature)
from cutmesh.snappy import convert                                      # noqa: E402
from test_snappy import block_mesh, snappy                              # noqa: E402

quiet = lambda *a: None                                                  # noqa: E731


def sphere_tris(R, n, centre=(0, 0, 0)):
    """a UV sphere: n bands from pole to pole, 2n around"""
    th = np.linspace(0, np.pi, n + 1)
    ph = np.linspace(0, 2 * np.pi, 2 * n + 1)
    c = np.asarray(centre, float)
    P = lambda i, j: c + R * np.array([np.sin(th[i]) * np.cos(ph[j]), np.sin(th[i]) * np.sin(ph[j]),  # noqa: E731
                                       np.cos(th[i])])
    T = []
    for i in range(n):
        for j in range(2 * n):
            a, b, cc, d = P(i, j), P(i + 1, j), P(i + 1, j + 1), P(i, j + 1)
            if i > 0:
                T.append([a, b, d])
            if i < n - 1:
                T.append([b, cc, d])
    return np.array(T)


def cylinder_tris(R, H, n, m=1):
    """a closed cylinder on the z axis, z in [0, H]: n strips around, m rows along"""
    ph = np.linspace(0, 2 * np.pi, n + 1)
    z = np.linspace(0, H, m + 1)
    P = lambda j, k: np.array([R * np.cos(ph[j]), R * np.sin(ph[j]), z[k]])        # noqa: E731
    T = []
    for j in range(n):
        for k in range(m):
            T += [[P(j, k), P(j + 1, k), P(j + 1, k + 1)], [P(j, k), P(j + 1, k + 1), P(j, k + 1)]]
        T += [[np.zeros(3), P(j + 1, 0), P(j, 0)], [np.array([0, 0, H]), P(j, m), P(j + 1, m)]]
    return np.array(T)


def cfg_of(entries, angle=30.0):
    return dict(DEFAULTS, featureAngle=angle, curvatureRefinement=entries)


class Curvature(unittest.TestCase):
    def test_sphere(self):
        for R, n in ((0.5, 40), (2.0, 64)):
            k = surface_curvature(Surface([("s", sphere_tris(R, n))]), 30.0)
            self.assertAlmostEqual(np.median(1 / k), R, delta=0.01 * R)
            # never below the true curvature by more than the facets' own error (the skinny
            # triangles at the poles take it larger)
            self.assertTrue(np.all(1 / k < 1.001 * R))

    def test_cylinder_strips_and_rows(self):
        # long strips (one row) and short ones: the same; the flat caps (beyond the 90 degree
        # feature edges) none
        for m in (1, 20):
            s = Surface([("c", cylinder_tris(0.5, 3.0, 64, m))])
            k = surface_curvature(s, 30.0)
            side = np.ptp(s.tris[:, :, 2], axis=1) > 1e-9
            np.testing.assert_allclose(1 / k[side], 0.5, rtol=1e-3)
            self.assertLess(k[~side].max(), 1e-5)

    def test_feature_edges_are_not_curvature(self):
        # a box: every edge sharp
        from test_refinement_box import box_tris
        k = surface_curvature(Surface([("b", box_tris([0, 0, 0], [1, 1, 1]))]), 30.0)
        self.assertEqual(k.max(), 0.0)
        # a coarse cylinder (12 strips, 30 degrees each): its edges are feature edges at 30
        s = Surface([("c", cylinder_tris(0.5, 1.0, 12))])
        self.assertLess(surface_curvature(s, 29.0).max(), 1e-5)
        self.assertGreater(surface_curvature(s, 45.0).max(), 1.0)

    def test_level_for_the_angle(self):
        # the level L with h_L * curvature <= angle < h_{L-1} * curvature
        s = Surface([("s", sphere_tris(0.3, 48))])
        for h0, ang in ((0.25, 10.0), (0.25, 20.0), (1.0, 5.0), (0.05, 10.0)):
            lv = curvature_levels(cfg_of([{"angle": ang, "maxLevel": 20}]), s, h0)
            want = max(0, int(np.ceil(np.log2(h0 / 0.3 / np.radians(ang)))))
            self.assertEqual(np.bincount(lv).argmax(), want, (h0, ang))
            self.assertLessEqual(h0 / 2 ** want / 0.3, np.radians(ang))
            if want:
                self.assertGreater(h0 / 2 ** (want - 1) / 0.3, np.radians(ang))
        # a cylinder: its side (1 / 2^3 / 0.5 = 14 deg), not its caps
        c = Surface([("c", cylinder_tris(0.5, 2.0, 96, 4))])
        lv = curvature_levels(cfg_of([{"angle": 15.0, "maxLevel": 9}]), c, 1.0)
        side = np.ptp(c.tris[:, :, 2], axis=1) > 1e-9
        self.assertEqual(set(lv[side].tolist()), {3})
        self.assertEqual(set(lv[~side].tolist()), {0})
        # maxLevel caps it
        lv = curvature_levels(cfg_of([{"angle": 1.0, "maxLevel": 2}]), s, 1.0)
        self.assertEqual(lv.max(), 2)

    def test_patches(self):
        s = Surface([("a", sphere_tris(0.3, 32)), ("b", sphere_tris(0.6, 32, centre=(3, 0, 0)))])
        lv = curvature_levels(cfg_of([{"angle": 10.0, "maxLevel": 9, "patches": ["b"]}]), s, 1.0)
        self.assertEqual(lv[s.region == 0].max(), 0)
        self.assertEqual(np.bincount(lv[s.region == 1]).argmax(), 4)   # 1 / 2^4 / 0.6 = 6 deg
        # two entries: the higher level wins
        lv = curvature_levels(cfg_of([{"angle": 10.0, "maxLevel": 9, "patches": ["b"]},
                                      {"angle": 20.0, "maxLevel": 9}]), s, 1.0)
        self.assertEqual(np.bincount(lv[s.region == 0]).argmax(), 4)    # 1 / 2^4 / 0.3 = 12 deg
        self.assertEqual(np.bincount(lv[s.region == 1]).argmax(), 4)


class Mesh(unittest.TestCase):
    def mesh(self, d, **kw):
        write_stl_ascii(os.path.join(d, "ball.stl"), [("ball", sphere_tris(0.3, 48))])
        cfg = {"externalFlow": {"box": {"min": [-1, -1, -1], "max": [1, 1, 1]}, "bodies": ["ball.stl"],
                                "seed": [-0.9, -0.9, -0.9]},
               "baseCellSize": 0.25, "surfaceRefinement": {"ball": 1}, "case": "case", **kw}
        p = os.path.join(d, "meshDict.json")
        with open(p, "w") as f:
            json.dump(cfg, f)
        logs = []
        M = generate(load_config(p), logs.append)
        return M, logs

    def test_sphere_cells(self):
        with tempfile.TemporaryDirectory() as d:
            M0, logs0 = self.mesh(d)
            M, logs = self.mesh(d, curvatureRefinement=[{"angle": 10, "maxLevel": 6}])
            self.assertEqual([m for m in logs if m.startswith("curvature")],
                             ["curvature refinement: 9024 triangles of ['ball'] -> level 3"])
            self.assertTrue(any("max level 3 (smallest cell 0.03125)" in m for m in logs))
            # the wall faces: cells of level 3 (0.03125) on the ball, level 1 (0.125) without
            for MM, h in ((M, 0.03125), (M0, 0.125)):
                P = MM["points"]
                nn, vv = MM["faces"]
                st = np.concatenate([[0], np.cumsum(nn)])
                pb = [p for p in MM["patches"] if p["name"] == "ball"][0]
                ext = [np.ptp(P[vv[st[f]:st[f + 1]]], axis=0).max()
                       for f in range(pb["startFace"], pb["startFace"] + pb["nFaces"])]
                # (cut faces: a cell's width, up to its diagonal on a slant)
                self.assertLess(np.median(ext), 1.5 * h)
                self.assertGreater(np.median(ext), 0.5 * h)
            self.assertGreater(len(M["owner"]), 4 * len(M0["owner"]))

    def test_nothing_curved_enough(self):
        with tempfile.TemporaryDirectory() as d:
            _, logs = self.mesh(d, curvatureRefinement=[{"angle": 89, "maxLevel": 6}])
            self.assertTrue(any("no triangle curved enough" in m for m in logs))


class Config(unittest.TestCase):
    def check(self, cr):
        with tempfile.TemporaryDirectory() as d:
            write_stl_ascii(os.path.join(d, "s.stl"), [("s", sphere_tris(0.3, 8))])
            p = os.path.join(d, "meshDict.json")
            with open(p, "w") as f:
                json.dump({"domain": "s.stl", "baseCellSize": 0.1, "curvatureRefinement": cr}, f)
            validate_config(load_config(p), quiet)

    def test_errors(self):
        self.check([{"angle": 10, "maxLevel": 3, "patches": ["s"]}])
        for cr, msg in (({"angle": 10, "maxLevel": 3}, "curvatureRefinement must be a list"),
                        ([{"maxLevel": 3}], "angle is required"),
                        ([{"angle": 10}], "maxLevel is required"),
                        ([{"angle": 0, "maxLevel": 3}], r"angle must be in \(0, 90\]"),
                        ([{"angle": 120, "maxLevel": 3}], r"angle must be in \(0, 90\]"),
                        ([{"angle": 10, "maxLevel": -1}], "maxLevel must be an integer"),
                        ([{"angle": 10, "maxLevel": 3, "patches": []}], "patches must be a non-empty list"),
                        ([{"angle": 10, "maxLevel": 3, "patches": None}], "patches must be a non-empty list")):
            with self.assertRaisesRegex(ConfigError, msg):
                self.check(cr)


class Snappy(unittest.TestCase):
    def test_curvature_level(self):
        with tempfile.TemporaryDirectory() as d:
            os.makedirs(os.path.join(d, "system"))
            os.makedirs(os.path.join(d, "constant", "triSurface"))
            write_stl_ascii(os.path.join(d, "constant", "triSurface", "ball.stl"), [("skin", sphere_tris(0.2, 24, centre=(0.5, 0.5, 0.5)))])
            write_stl_ascii(os.path.join(d, "constant", "triSurface", "pin.stl"),
                            [("pin", cylinder_tris(0.05, 0.4, 32) + [1.4, 0.5, 0.3])])
            block_mesh(d, (0, 0, 0), (2, 1, 1), (10, 5, 5))
            snappy(d, "    ball.stl { type triSurfaceMesh; name ball; }\n"
                      "    pin.stl { type triSurfaceMesh; name pin; }",
                   "ball { level (1 1); curvatureLevel (10 0 5 -1); }"
                   " pin { level (1 2); curvatureLevel (4 1 6 0.1); }",
                   "(0.1 0.1 0.1)")
            cfg, notes = convert(d, quiet)
            self.assertEqual(cfg["curvatureRefinement"], [
                {"patches": ["ball"], "angle": 5.72958, "maxLevel": 5},
                {"patches": ["pin"], "angle": 14.3239, "maxLevel": 6}])
            msg = [n["message"] for n in notes if "curvatureLevel" in n["message"]]
            self.assertEqual(len(msg), 2)
            self.assertTrue(all(n["converted"] for n in notes if "curvatureLevel" in n["message"]))
            self.assertIn("10 cells per radius", msg[0])

    def test_curvature_level_of_regions(self):
        # a region's curvatureLevel overrides the surface's (#117); a region without one keeps
        # the surface's; a key of a region that is not converted is in the notes
        def run(surface, region):
            with tempfile.TemporaryDirectory() as d:
                os.makedirs(os.path.join(d, "system"))
                os.makedirs(os.path.join(d, "constant", "triSurface"))
                T = sphere_tris(0.2, 24, centre=(0.5, 0.5, 0.5))
                up = T[:, :, 2].mean(1) > 0.5
                write_stl_ascii(os.path.join(d, "constant", "triSurface", "ball.stl"),
                                [("skin", T[up]), ("other", T[~up])])
                block_mesh(d, (0, 0, 0), (2, 1, 1), (10, 5, 5))
                snappy(d, "    ball.stl { type triSurfaceMesh; name ball; }",
                       "ball { level (1 1); %s regions { skin { level (2 2); %s } } }" % (surface, region),
                       "(0.1 0.1 0.1)")
                return convert(d, quiet)
        cfg, notes = run("", "curvatureLevel (10 0 5 -1);")
        self.assertEqual(cfg["curvatureRefinement"], [{"patches": ["ball_skin"], "angle": 5.72958, "maxLevel": 5}])
        self.assertEqual(cfg["surfaceRefinement"], {"ball_skin": 2, "ball_other": 1})
        self.assertTrue(any(n["converted"] and "regions skin" in n["where"] and "curvatureLevel" in n["message"]
                            for n in notes))
        cfg, _ = run("curvatureLevel (10 0 5 -1);", "")
        self.assertEqual(cfg["curvatureRefinement"], [{"patches": ["ball_other", "ball_skin"], "angle": 5.72958,
                                                       "maxLevel": 5}])
        cfg, _ = run("curvatureLevel (4 0 5 -1);", "curvatureLevel (10 0 6 -1);")
        self.assertEqual(cfg["curvatureRefinement"], [{"patches": ["ball_skin"], "angle": 5.72958, "maxLevel": 6},
                                                      {"patches": ["ball_other"], "angle": 14.3239, "maxLevel": 5}])
        cfg, notes = run("gapMode mixed;", "curvatureLevel (10 0); blockLevel 3;")
        self.assertNotIn("curvatureRefinement", cfg)
        lost = [(n["where"], n["message"]) for n in notes if not n["converted"]]
        self.assertTrue(any("regions skin" in w and "curvatureLevel" in m for w, m in lost), lost)
        self.assertTrue(any("regions skin" in w and m == "blockLevel is not converted" for w, m in lost), lost)
        self.assertTrue(any(m == "gapMode is not converted" for w, m in lost), lost)

    def test_curvature_level_not_understood(self):
        with tempfile.TemporaryDirectory() as d:
            os.makedirs(os.path.join(d, "system"))
            os.makedirs(os.path.join(d, "constant", "triSurface"))
            write_stl_ascii(os.path.join(d, "constant", "triSurface", "ball.stl"), [("skin", sphere_tris(0.2, 24))])
            block_mesh(d, (0, 0, 0), (2, 1, 1), (10, 5, 5))
            snappy(d, "    ball.stl { type triSurfaceMesh; name ball; }",
                   "ball { level (1 1); curvatureLevel (10 0); }", "(0.1 0.1 0.1)")
            cfg, notes = convert(d, quiet)
            self.assertNotIn("curvatureRefinement", cfg)
            self.assertTrue(any(not n["converted"] and "curvatureLevel" in n["message"] for n in notes))


if __name__ == "__main__":
    unittest.main()
