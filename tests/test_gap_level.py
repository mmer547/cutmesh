"""autoGapRefinement per patch (#122): a list of entries, each refining the walls of its
patches only; cutmesh convert gives each region's gapLevel to its own patches, the same
whatever the order of the solids in the STL.

python -m unittest discover -s tests
"""
import json
import os
import sys
import tempfile
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
sys.path.insert(0, HERE)

from cutmesh.config import ConfigError, check_names, validate_config                  # noqa: E402
from cutmesh.geometry import Surface, write_stl_ascii                   # noqa: E402
from cutmesh.mesher import DEFAULTS, _auto_gap_entries, _auto_gap_samples, _auto_gap_spec, load_config   # noqa: E402
from cutmesh.snappy import convert                                      # noqa: E402
from test_auto_gap import box                                           # noqa: E402
from test_curvature import sphere_tris                                  # noqa: E402
from test_snappy import block_mesh, snappy                              # noqa: E402


def quiet(s):
    pass


def ball_case(d, order, surface="", skin="", other=""):
    """a ball of two regions (skin: the upper half, other: the lower) in one STL, the
    solids in the given order"""
    os.makedirs(os.path.join(d, "system"))
    os.makedirs(os.path.join(d, "constant", "triSurface"))
    T = sphere_tris(0.2, 24, centre=(0.5, 0.5, 0.5))
    up = T[:, :, 2].mean(1) > 0.5
    solids = {"skin": T[up], "other": T[~up]}
    write_stl_ascii(os.path.join(d, "constant", "triSurface", "ball.stl"), [(n, solids[n]) for n in order])
    block_mesh(d, (0, 0, 0), (2, 1, 1), (10, 5, 5))
    snappy(d, "    ball.stl { type triSurfaceMesh; name ball; }",
           "ball { level (1 1); %s regions { skin { level (2 2); %s } other { %s } } }" % (surface, skin, other),
           "(0.1 0.1 0.1)")
    return convert(d, quiet)


class Convert(unittest.TestCase):
    def run_both(self, **kw):
        out = []
        for order in (("skin", "other"), ("other", "skin")):
            with tempfile.TemporaryDirectory() as d:
                out.append(ball_case(d, order, **kw))
        self.assertEqual(out[0][0].get("autoGapRefinement"), out[1][0].get("autoGapRefinement"))
        return out[0]

    def test_regions_in_either_order(self):
        # the case of #122: the global setting took the last region's cells across and the
        # highest maxLevel (8 and 6 in one order, 2 and 6 in the other)
        cfg, notes = self.run_both(skin="gapLevel (2 0 6);", other="gapLevel (8 0 4);")
        self.assertEqual(cfg["autoGapRefinement"],
                         [{"patches": ["ball_skin"], "cellsAcross": 2, "maxLevel": 6},
                          {"patches": ["ball_other"], "cellsAcross": 8, "maxLevel": 4}])
        msg = [n["message"] for n in notes if n["converted"] and "gapLevel" in n["message"]]
        self.assertEqual(len(msg), 2)
        self.assertTrue(all("min level 0 is not converted" in m for m in msg), msg)

    def test_one_region_only(self):
        cfg, _ = self.run_both(skin="gapLevel (2 0 6);")
        self.assertEqual(cfg["autoGapRefinement"], [{"patches": ["ball_skin"], "cellsAcross": 2, "maxLevel": 6}])

    def test_the_same_for_both_regions(self):
        cfg, _ = self.run_both(skin="gapLevel (2 0 6);", other="gapLevel (2 0 6);")
        self.assertEqual(cfg["autoGapRefinement"],
                         [{"patches": ["ball_other", "ball_skin"], "cellsAcross": 2, "maxLevel": 6}])

    def test_surface_and_region(self):
        # the surface's gapLevel for the regions without their own
        cfg, _ = self.run_both(surface="gapLevel (4 1 5);", skin="gapLevel (3 0 7);")
        self.assertEqual(cfg["autoGapRefinement"],
                         [{"patches": ["ball_skin"], "cellsAcross": 3, "maxLevel": 7},
                          {"patches": ["ball_other"], "cellsAcross": 4, "maxLevel": 5}])

    def test_not_understood(self):
        cfg, notes = self.run_both(skin="gapLevel (2 0);")
        self.assertNotIn("autoGapRefinement", cfg)
        self.assertTrue(any(not n["converted"] and "regions skin" in n["where"] and "gapLevel" in n["message"]
                            for n in notes))


class Samples(unittest.TestCase):
    def test_only_the_patches_of_an_entry(self):
        # a slab 0.05 thick: the floor and the ceiling face each other across the gap; an
        # entry for the floor samples the floor only (the gap is still measured to the ceiling)
        (_, T), = box((0, 0, 0), (1, 1, 0.05))
        floor = np.all(np.abs(T[:, :, 2]) < 1e-12, axis=1)
        dom = Surface([("floor", T[floor]), ("rest", T[~floor])])
        dom.build_search(0.01)
        rl = np.array([1, 1])
        groups, nun = _auto_gap_samples(dom, 0.1, rl, 3.0, 4)
        z = np.concatenate([p[:, 2] for _, p, _ in groups])
        self.assertTrue(np.any(z < 1e-9) and np.any(z > 0.05 - 1e-9))
        sel = dom.region == dom.names.index("floor")
        groups, nun = _auto_gap_samples(dom, 0.1, rl, 3.0, 4, sel)
        self.assertEqual([lv for lv, _, _ in groups], [3])
        self.assertTrue(np.all(np.abs(groups[0][1][:, 2]) < 1e-9))
        self.assertGreater(len(groups[0][1]), 100)

    def test_entries(self):
        sref = {"default": 1, "a": 3}
        cfg = {"autoGapRefinement": True}
        self.assertEqual(_auto_gap_entries(cfg, sref), [(3.0, 5, None)])
        cfg = {"autoGapRefinement": {"cellsAcross": 2}}
        self.assertEqual(_auto_gap_entries(cfg, sref), [(2.0, 5, None)])
        cfg = {"autoGapRefinement": [{"patches": ["a"], "cellsAcross": 2, "maxLevel": 6}, {"maxLevel": 4}]}
        self.assertEqual(_auto_gap_entries(cfg, sref), [(2.0, 6, ["a"]), (3.0, 4, None)])
        self.assertEqual(_auto_gap_spec(cfg, sref), (2.0, 6))

    def test_entries_of_no_solid(self):
        """#124: an entry none of whose patches is a solid of the domain is left out, also
        from the highest level; one with a solid among unknown names stays"""
        sref = {"default": 1}
        cfg = {"autoGapRefinement": [{"patches": ["skin"], "cellsAcross": 2, "maxLevel": 4},
                                     {"patches": ["typo"], "cellsAcross": 8, "maxLevel": 8},
                                     {"patches": ["typo", "other"], "maxLevel": 5}]}
        names = ["skin", "other"]
        self.assertEqual(_auto_gap_entries(cfg, sref, names),
                         [(2.0, 4, ["skin"]), (3.0, 5, ["typo", "other"])])
        self.assertEqual(_auto_gap_spec(cfg, sref, names), (3.0, 5))
        cfg = {"autoGapRefinement": [{"patches": ["typo"], "maxLevel": 8}]}
        self.assertIsNone(_auto_gap_spec(cfg, sref, names))
        cfg = {"autoGapRefinement": True}
        self.assertEqual(_auto_gap_spec(cfg, sref, names), (3.0, 3))

    def test_default_level_without_unknown_names_and_comments(self):
        """#134: the default maxLevel (2 above the highest of surfaceRefinement) does not count
        the comments and the unknown names there; `default` and a given maxLevel stay"""
        names = ["a", "b"]
        plain = {"default": 1, "a": 2}
        noisy = {**plain, "typo": 6, "_memo": "keep", "//memo": "keep"}
        for ag in (True, {"cellsAcross": 2}, {"maxLevel": 3}, [{"patches": ["a"]}, {"patches": ["b"], "maxLevel": 5}]):
            cfg = {"autoGapRefinement": ag}
            self.assertEqual(_auto_gap_entries(cfg, noisy, names), _auto_gap_entries(cfg, plain, names))
        self.assertEqual(_auto_gap_entries({"autoGapRefinement": True}, noisy, names), [(3.0, 4, None)])
        self.assertEqual(_auto_gap_entries({"autoGapRefinement": True}, {"_memo": "keep"}, names), [(3.0, 2, None)])

    def test_smallest_cell_without_unknown_entry(self):
        """#124: cutmesh validate gives the same max level and smallest cell with and without
        an entry of an unknown patch (only meshDict.unknownSolid tells it is ignored)"""
        from contextlib import redirect_stderr, redirect_stdout
        import io
        from cutmesh.__main__ import main as cli
        good = {"patches": ["a"], "cellsAcross": 2, "maxLevel": 3}
        inputs, codes = [], []
        with tempfile.TemporaryDirectory() as d:
            write_stl_ascii(os.path.join(d, "s.stl"), [("a", sphere_tris(0.3, 8))])
            for i, ag in enumerate(([good], [good, {"patches": ["typo"], "cellsAcross": 8, "maxLevel": 8}],
                                    [{"patches": ["typo"], "maxLevel": 8}])):
                p = os.path.join(d, f"meshDict{i}.json")
                with open(p, "w") as f:
                    json.dump({"domain": "s.stl", "baseCellSize": 0.1, "autoGapRefinement": ag}, f)
                out = io.StringIO()
                with redirect_stdout(out), redirect_stderr(io.StringIO()):
                    self.assertEqual(cli(["validate", p, "--json"]), 0)
                rep = json.loads(out.getvalue())
                inputs.append((rep["input"]["maxLevel"], rep["input"]["smallestCell"]))
                codes.append([w["code"] for w in rep["warnings"]])
        self.assertEqual(inputs[0], (3, 0.1 / 8))
        self.assertEqual(inputs[1], inputs[0])
        self.assertEqual(inputs[2], (0, 0.1))       # nothing but the base cells
        self.assertEqual(codes[0], [])
        self.assertIn("meshDict.unknownSolid", codes[1])
        self.assertIn("meshDict.unknownSolid", codes[2])

    def test_other_ignored_entries(self):
        """#124: distanceRefinement and featureRefinement entries of no solid are ignored,
        and do not set the max level either; entries of the solid do"""
        from contextlib import redirect_stderr, redirect_stdout
        import io
        from cutmesh.__main__ import main as cli
        cases = [({}, 0),
                 ({"distanceRefinement": [{"patches": ["typo"], "levels": [[0.05, 6]]}]}, 0),
                 ({"distanceRefinement": [{"patches": ["a"], "levels": [[0.05, 2]]}]}, 2),
                 ({"featureRefinement": {"typo": 7, "a/typo": 7}}, 0),
                 ({"featureRefinement": {"a": 2}}, 2)]
        with tempfile.TemporaryDirectory() as d:
            write_stl_ascii(os.path.join(d, "s.stl"), [("a", sphere_tris(0.3, 8))])
            for i, (extra, lmax) in enumerate(cases):
                p = os.path.join(d, f"meshDict{i}.json")
                with open(p, "w") as f:
                    json.dump(dict({"domain": "s.stl", "baseCellSize": 0.1}, **extra), f)
                out = io.StringIO()
                with redirect_stdout(out), redirect_stderr(io.StringIO()):
                    self.assertEqual(cli(["validate", p, "--json"]), 0)
                with self.subTest(extra=extra):
                    self.assertEqual(json.loads(out.getvalue())["input"]["maxLevel"], lmax)


class Validate(unittest.TestCase):
    def check(self, ag, log=quiet):
        with tempfile.TemporaryDirectory() as d:
            write_stl_ascii(os.path.join(d, "s.stl"), [("a", sphere_tris(0.3, 8))])
            p = os.path.join(d, "meshDict.json")
            with open(p, "w") as f:
                json.dump({"domain": "s.stl", "baseCellSize": 0.1, "autoGapRefinement": ag}, f)
            validate_config(load_config(p), log)

    def test_list(self):
        self.check([{"patches": ["a"], "cellsAcross": 2, "maxLevel": 6}, {"cellsAcross": 3}])
        for bad, what in (([{"patches": []}], "patches must be a non-empty list"),
                          ([{"cellsAcross": 0}], "autoGapRefinement[0].cellsAcross"),
                          ([{"maxLevel": 1.5}], "autoGapRefinement[0].maxLevel"),
                          ([3], "autoGapRefinement[0] must be an object"),
                          ("yes", "must be true, an object {...} or a list [...]")):
            with self.subTest(bad=bad), self.assertRaises(ConfigError) as e:
                self.check(bad)
            self.assertIn(what, str(e.exception))
        msgs = []
        self.check([{"cells": 3, "patches": ["b"]}], msgs.append)
        self.assertTrue(any("WARNING" in m and "unknown key" in m and "cells" in m for m in msgs), msgs)
        msgs = []
        check_names(dict(DEFAULTS, autoGapRefinement=[{"patches": ["a", "b"]}]), ["a"], msgs.append)
        self.assertEqual(len(msgs), 1)
        self.assertIn("autoGapRefinement.patches names 'b'", msgs[0])


if __name__ == "__main__":
    unittest.main()
