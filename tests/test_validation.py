"""examples/validation: the cases can be made (without OpenFOAM), the exact solutions are right, and the pages of
the documentation site show the results that are saved."""
import json
import os
import re
import sys
import tempfile
import unittest

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DIR = os.path.join(ROOT, "examples", "validation")
sys.path.insert(0, ROOT)
sys.path.insert(0, DIR)

import cutmesh                                                # noqa: E402
import check_case as check                                    # noqa: E402
import make_case                                              # noqa: E402


class Cases(unittest.TestCase):
    def test_written_and_valid(self):
        for name in make_case.CASES:
            with self.subTest(case=name), tempfile.TemporaryDirectory() as d:
                md = make_case.write_case(name, d)
                if md is None:                                # (blockMesh makes the mesh)
                    self.assertTrue(os.path.isfile(os.path.join(d, "system", "blockMeshDict")))
                    continue
                if re.search(r"_(16|32|64|6|13)$", name):       # (the smallest mesh of each series is enough)
                    continue
                r = cutmesh.validate(md)
                self.assertEqual((r.exit_code, r.report["warnings"]), (0, []), r.error)
                self.assertEqual(check.case_name(d), name)
                for f in ("Allrun", "system/controlDict", "system/fvSchemes", "system/fvSolution", "constant/transportProperties"):
                    with open(os.path.join(d, f), encoding="utf-8") as g:
                        text = g.read()
                    self.assertEqual(text.count("{"), text.count("}"), f)
                    self.assertEqual(text.count("("), text.count(")"), f)
                # a condition for each patch, by its name or by a pattern
                patches = set(r.report["input"]["domain"]["patchTypes"])
                for f in os.listdir(os.path.join(d, "0")):
                    with open(os.path.join(d, "0", f), encoding="utf-8") as g:
                        names = re.findall(r'^    "([^"]+)" \{', g.read(), re.M)
                    if name.startswith("turbulent_pipe"):     # (createPatch makes low and high periodic)
                        patches = {"wall", "low_c", "high_c"}
                    for p in patches:
                        self.assertTrue(any(re.fullmatch(n, p) for n in names), f"{f}: {p} not in {names}")

    def test_mesh(self):
        with tempfile.TemporaryDirectory() as d:
            r = make_case.make("rotor_mrf", d, log=None)
            self.assertTrue(r.ok, r.error)
            self.assertAlmostEqual(r.report["checks"]["volume"]["mesh"], np.pi * 3 * 0.5, delta=0.01)
            self.assertEqual(r.report["mesh"]["cellZones"].keys(), {"rotor"})

    def test_eccentric_annulus(self):
        t = np.linspace(0, 6, 30)
        for x, y in ((np.cos(t), np.sin(t)), (0.18 + 0.8 * np.cos(t), 0.8 * np.sin(t))):
            self.assertLess(np.abs(check.eccentric(x, y)).max(), 1e-12)
        h, w = 1e-3, check.eccentric
        self.assertAlmostEqual((w(-0.8 + h, 0.1) + w(-0.8 - h, 0.1) + w(-0.8, 0.1 + h) + w(-0.8, 0.1 - h) - 4 * w(-0.8, 0.1)) / h ** 2, -1, 4)
        f = check.smooth_pipe_friction(1e5)
        self.assertAlmostEqual(1 / np.sqrt(f), 2 * np.log10(1e5 * np.sqrt(f)) - 0.8, 10)

    def test_exact_solutions(self):
        self.assertAlmostEqual(check.duct_flow(), 0.0351443, 7)
        self.assertAlmostEqual(float(check.layer_temperature(np.array(1.0))), 1)
        self.assertAlmostEqual(float(check.layer_temperature(np.array(3.0))), 0)
        self.assertAlmostEqual(float(check.layer_temperature(np.array(2.0))), float(check.layer_temperature(np.array(2 - 1e-12))))
        self.assertEqual((round(check.couette_speed(1.0), 12), round(check.couette_speed(2.0), 12)), (1, 0))
        # the torque is that of the shear at r = 1: 2 pi r^2 L mu r d(u/r)/dr
        h = 1e-6
        shear = (check.couette_speed(1 + h) / (1 + h) - check.couette_speed(1 - h) / (1 - h)) / (2 * h)
        self.assertAlmostEqual(-2 * np.pi * 0.5 * shear, check.COUETTE_TORQUE, 5)


class Results(unittest.TestCase):
    """results.json and the pages made of it"""

    def setUp(self):
        with open(os.path.join(DIR, "results.json"), encoding="utf-8") as f:
            r = json.load(f)
        self.cases, self.orders = r["cases"], r["orders"]

    def test_ranges(self):
        outside = set()
        self.assertEqual(set(self.cases), set(make_case.CASES))
        for name, c in self.cases.items():
            for q in c["results"]:
                with self.subTest(case=name, quantity=q["quantity"]):
                    self.assertEqual(q["ok"], q["range"][0] <= q["value"] <= q["range"][1])
                    if not q["ok"]:
                        outside.add(name)
        # 3 cells across the gap; k-omega SST with wall functions (on the blockMesh wedge too).  The pages say so
        self.assertEqual(outside, {"annulus_3", *(f"turbulent_pipe_kOmegaSST_{i}" for i in (1, 2, 3)),
                                   *(f"turbulent_wedge_kOmegaSST_{i}" for i in (1, 2))})

    def test_pages_show_them(self):
        for page in ("docs/validation.html", "docs/en/validation.html"):
            with open(os.path.join(ROOT, page), encoding="utf-8") as f:
                text = f.read()
            for name, c in self.cases.items():
                if name.startswith(("diffusion", "laminar_pipe")):
                    continue                                  # (their errors: below)
                if not name.startswith("turbulent"):
                    self.assertIn(f"{c['mesh']['cells']:,}", text, name)
                for q in c["results"]:
                    if q["difference_percent"] is not None:
                        with self.subTest(page=page, case=name, quantity=q["quantity"]):
                            self.assertIn(f"{q['difference_percent']:+.2f}%".replace("-", "−"), text)
            for k, v in self.orders.items():
                if k != "annulus":
                    o = next(o for q, o in v["orders"].items() if q.endswith("rms"))
                    for x in o:
                        self.assertIn(f"{x:.2f}", text, k)
            for img in re.findall(r'src="([^"]+\.png)"', text):
                self.assertTrue(os.path.isfile(os.path.join(ROOT, os.path.dirname(page), img)), img)


if __name__ == "__main__":
    unittest.main()
