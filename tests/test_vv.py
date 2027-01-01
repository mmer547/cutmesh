"""benchmark/vv (#181): the judge of the V&V tests, which must not pass on results that are missing, double, old, not finite,
not converged or without a quality; its surfaces, its checks of a polyMesh and its reading of OpenFOAM's output.
Nothing is solved here (no OpenFOAM)."""
import contextlib
import copy
import io
import json
import math
import os
import shutil
import sys
import tempfile
import unittest

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "benchmark", "vv"))

import vv                  # noqa: E402
import vv_cases as vc      # noqa: E402
import vv_foam as vf       # noqa: E402
import vv_judge            # noqa: E402
import vv_mesh as vm       # noqa: E402
import vv_report           # noqa: E402

SPHERE = math.pi * vc.SPHERE_D ** 3 / 6


def error_of(case):
    """errors of second order within every target at the finest mesh"""
    return -0.01 * (16 / case["n"]) ** 2 if case["kind"] == "sphere" else -0.006 * (12 / case["n"]) ** 2


def campaign_of(cases, error=error_of):
    camp = {"id": "now", "inputs": {c["name"]: "in-" + c["name"] for c in cases}}
    res = []
    for c in cases:
        e = error(c)
        values = ({"body_volume": SPHERE * (1 + e), "stl_volume": SPHERE * (1 - 3.4e-5)} if c["kind"] == "sphere"
                  else {"pressure_drop": vc.PRESSURE_DROP * (1 + e)})
        res.append({"name": c["name"], "campaign": "now", "inputs": "in-" + c["name"], "case": dict(c), "values": values,
                    "gates": {g: {"status": "passed"} for g in vv_judge.gates_of(c)}})
    return res, camp


class Judge(unittest.TestCase):
    def setUp(self):
        self.cases = vc.SETS["full"]
        self.results, self.camp = campaign_of(self.cases)

    def judge(self, cases=None):
        return vv_judge.judge(cases or self.cases, self.results, self.camp)

    def result(self, name):
        return next(r for r in self.results if r["name"] == name)

    def target(self, v, name):
        return next(t for t in v["targets"] if t["name"] == name)

    def refused(self, name, reason):
        v = self.judge()
        self.assertEqual(v["verification_status"], "failed")
        self.assertEqual(v["cases"][name]["status"], "failed")
        self.assertIn(reason, "; ".join(v["cases"][name]["reasons"]))
        self.assertIsNone(v["cases"][name]["errors"])
        self.assertEqual(vv_judge.exit_code(v), 2)

    def test_all_good(self):
        v = self.judge()
        self.assertEqual(v["verification_status"], "passed", v["targets"])
        self.assertEqual(vv_judge.exit_code(v), 0)
        self.assertEqual(v["validation_status"], "not_evaluated")      # an exact solution is not an experiment
        self.assertEqual(len(v["series"]), 7)

    def test_missing(self):
        for name in ("sphere_n64_s050", "pipe_n24_a15"):
            with self.subTest(name):
                self.setUp()
                self.results.remove(self.result(name))
                self.refused(name, "no result")

    def test_nothing(self):
        self.results = []
        self.assertEqual(self.judge()["verification_status"], "failed")

    def test_double(self):
        self.results.append(copy.deepcopy(self.result("pipe_n48_a45")))
        self.refused("pipe_n48_a45", "2 results")

    def test_unexpected(self):
        self.results.append(dict(self.result("pipe_n48_a45"), name="pipe_n96_a45"))
        v = self.judge()
        self.assertEqual((v["verification_status"], v["unexpected_results"]), ("failed", ["pipe_n96_a45"]))

    def test_old(self):
        self.result("sphere_n64_s000")["campaign"] = "before"
        self.refused("sphere_n64_s000", "another campaign")

    def test_other_inputs(self):
        self.result("sphere_n64_s000")["inputs"] = "other"
        self.refused("sphere_n64_s000", "other inputs")
        self.setUp()
        self.result("sphere_n64_s000")["case"]["shift"] = 0.25
        self.refused("sphere_n64_s000", "another definition")

    def test_not_finite(self):
        for bad in (float("nan"), float("inf"), None, "0.32", True):
            with self.subTest(bad):
                self.setUp()
                self.result("pipe_n48_a00")["values"]["pressure_drop"] = bad
                self.refused("pipe_n48_a00", "not finite")

    def test_every_gate(self):
        """a gate that failed, that was not evaluated or that is not there"""
        for name in ("sphere_n64_s000", "pipe_n48_a15"):
            for g in vv_judge.GATES[vc.ALL[name]["kind"]]:
                for state in ("failed", "not_evaluated", None):
                    with self.subTest(case=name, gate=g, state=state):
                        self.setUp()
                        if state:
                            self.result(name)["gates"][g] = {"status": state}
                        else:
                            del self.result(name)["gates"][g]
                        self.refused(name, g)

    def test_error_over(self):
        for name, factor in (("sphere: error", 1.2e-3), ("pipe: error", 1.1e-2)):
            with self.subTest(name):
                kind = name.split(":")[0]
                n = 64 if kind == "sphere" else 48
                # every position alike, so that only the error is over
                self.results, self.camp = campaign_of(
                    self.cases, lambda c: factor if c["kind"] == kind and c["n"] == n else 3 * factor if c["kind"] == kind else error_of(c))
                v = self.judge()
                self.assertEqual(self.target(v, name)["status"], "failed")
                self.assertEqual(self.target(v, f"{kind}: spread")["status"], "passed")
                self.assertEqual((v["cases_status"], v["verification_status"]), ("passed", "failed"))

    def test_spread_over_with_every_error_within(self):
        for kind, n, e in (("sphere", 64, 0.9e-3), ("pipe", 48, 0.8e-2)):
            with self.subTest(kind):
                first = [True]

                def error(c):
                    if c["kind"] != kind or c["n"] != n:
                        return error_of(c)
                    s, first[0] = (1 if first[0] else -1), False
                    return s * e
                self.results, self.camp = campaign_of(self.cases, error)
                v = self.judge()
                self.assertEqual(self.target(v, f"{kind}: error")["status"], "passed")
                self.assertEqual(self.target(v, f"{kind}: spread")["status"], "failed")
                self.assertEqual(v["verification_status"], "failed")

    def test_sphere_against_the_stl(self):
        """within the target of the exact volume, not of the STL's"""
        self.results, self.camp = campaign_of(self.cases, lambda c: 0.98e-3 if c["kind"] == "sphere" and c["n"] == 64 else error_of(c))
        v = self.judge()
        self.assertEqual(self.target(v, "sphere: error")["status"], "passed")
        self.assertEqual(self.target(v, "sphere: error against the STL")["status"], "failed")

    def test_improvement(self):
        """over the target on the coarse mesh: the finest has to be better; within it: it need not be"""
        for coarse, fine, want in ((0.02, 0.021, "failed"), (0.02, 0.005, "passed"), (0.004, 0.005, "passed")):
            with self.subTest(coarse=coarse, fine=fine):
                self.results, self.camp = campaign_of(
                    self.cases, lambda c: error_of(c) if c["kind"] == "sphere" else {12: coarse, 24: 0.01, 48: fine}[c["n"]])
                self.assertEqual(self.target(self.judge(), "pipe: improvement")["status"], want)

    def test_part_of_the_cases(self):
        """the set of a pull request: its cases can pass, the targets are never said to be met"""
        cases = vc.SETS["pr"]
        self.assertEqual(len(cases), 6)
        self.results, self.camp = campaign_of(cases)
        v = self.judge(cases)
        self.assertEqual((v["cases_status"], v["verification_status"]), ("passed", "not_evaluated"))
        self.assertEqual({t["status"] for t in v["targets"]}, {"not_evaluated"})
        self.assertEqual(vv_judge.exit_code(v), 0)
        self.results.pop()
        self.assertEqual(vv_judge.exit_code(self.judge(cases)), 2)


class Convergence(unittest.TestCase):
    def test_asymptotic(self):
        s = vv_judge.series((16, 32, 64), (-0.016, -0.004, -0.001))
        self.assertTrue(s["monotonic"] and s["asymptotic"])
        self.assertAlmostEqual(s["order"], 2)
        self.assertAlmostEqual(s["gci_fine"], 1.25 * 0.003 / 0.999 / 3)

    def test_no_gci(self):
        """not monotonic; changing sign; of another order; coming to rest off the exact value"""
        for errors, monotonic in (((0.01, -0.01, 0.002), False), ((0.001, 0.004, 0.02), False), ((0.01, 0.01, 0.01), False),
                                  ((0.016, 0.008, 0.004), True), ((0.116, 0.104, 0.101), True), ((-0.0048, -0.0010, 0.00024), True)):
            with self.subTest(errors):
                s = vv_judge.series((1, 2, 4), errors)
                self.assertEqual(s["monotonic"], monotonic)
                self.assertIsNone(s["gci_fine"])


class Iterations(unittest.TestCase):
    def rows(self, n=150):
        r = np.zeros((n, 7))
        r[:, 0] = np.arange(1, n + 1)
        r[:, 1:4], r[:, 4], r[:, 5], r[:, 6] = 5e-8, 5e-7, vc.PRESSURE_DROP, 1e-6
        return r

    def test_converged(self):
        self.assertEqual(vf.convergence(self.rows())["status"], "passed")

    def test_one_iteration_breaks_it(self):
        """in the window one value is enough; before the window it does not matter"""
        for col, bad in ((1, 2e-7), (2, 2e-7), (3, 2e-7), (4, 2e-6), (5, vc.PRESSURE_DROP * 1.001), (6, 2e-5), (4, np.nan), (5, np.inf)):
            for at, want in ((-60, "failed"), (20, "passed")):
                with self.subTest(column=col, at=at):
                    r = self.rows()
                    r[at, col] = bad
                    self.assertEqual(vf.convergence(r)["status"], want)

    def test_too_few_or_with_a_gap(self):
        self.assertEqual(vf.convergence(self.rows(99))["status"], "failed")
        self.assertEqual(vf.convergence(self.rows(0))["status"], "failed")
        self.assertEqual(vf.convergence(np.delete(self.rows(), 100, 0))["status"], "failed")

    def test_too_many(self):
        r = self.rows()
        r[:, 0] += 5000
        self.assertEqual(vf.convergence(r)["status"], "failed")

    def test_log(self):
        """the first solve of an iteration counts, not the ones of the non-orthogonal correctors"""
        t = ("Time = 1\n\nsmoothSolver:  Solving for Ux, Initial residual = 1, Final residual = 0.001, No Iterations 2\n"
             "GAMGPCG:  Solving for p, Initial residual = 0.5, Final residual = 0.001, No Iterations 2\n"
             "GAMGPCG:  Solving for p, Initial residual = 0.01, Final residual = 0.001, No Iterations 2\nTime = 2s\n"
             "smoothSolver:  Solving for Ux, Initial residual = nan, Final residual = 0.001, No Iterations 2\n")
        r = vf.read_log(t)
        self.assertEqual(r[1], {"Ux": 1.0, "p": 0.5})
        self.assertTrue(math.isnan(r[2]["Ux"]))

    def test_why(self):
        self.assertEqual(vf.why("a\n--> FOAM FATAL ERROR:\n no\n  file"), "FOAM FATAL ERROR: no file")
        self.assertEqual(vf.why("x" * 999 + "\nno slots\n", 10), "x no slots")

    def test_checkmesh(self):
        self.assertEqual(vf.checkmesh_verdict(0, "\nMesh OK.\n"), "passed")
        for rc, t in ((1, "\nMesh OK.\n"), (0, "\nFailed 1 mesh checks.\n"), (0, ""), (0, "Mesh OK.\nFOAM FATAL ERROR")):
            self.assertEqual(vf.checkmesh_verdict(rc, t), "failed")


class Surfaces(unittest.TestCase):
    def test_cases(self):
        self.assertEqual((len(vc.SPHERES), len(vc.PIPES), len({c["name"] for c in vc.SETS["full"]})), (12, 9, 21))
        self.assertEqual(len(vc.ALL), 21 + len(vc.DIAGNOSTICS))
        self.assertAlmostEqual(vc.PRESSURE_DROP, 0.32, 12)
        for c in vc.SPHERES:
            md = vc.mesh_dict(c)
            self.assertAlmostEqual(md["baseCellSize"] / 2 ** md["surfaceRefinement"]["sphere"], vc.SPHERE_D / c["n"], 15)
        for c in vc.PIPES:                 # h at the wall and in the whole pipe
            md = vc.mesh_dict(c)
            (region,) = md["refinementRegions"]
            self.assertEqual(region["level"], md["surfaceRefinement"]["default"])
            self.assertAlmostEqual(md["baseCellSize"] / 2 ** region["level"], vc.PIPE_D / c["n"], 15)

    def test_sphere_volume(self):
        e = vc.triangles_volume(vc.unit_sphere(vc.SPHERE_DIVISIONS)) / (4 * math.pi / 3) - 1
        self.assertLess(abs(e), vc.CRITERIA["sphere"]["stl_volume_error"])

    def test_same_triangles_moved(self):
        a, b = (vc.surface(dict(vc.sphere_case(16, s), divisions=2))["sphere"] for s in (0, 0.5))
        np.testing.assert_allclose(b - a, np.broadcast_to([0.5 * vc.SPHERE_D / 16, 0, 0], a.shape), atol=1e-15)

    def test_pipe(self):
        for angle in (0, 15, 45):
            t = np.concatenate(list(vc.pipe_surface(angle, 512).values()))
            self.assertAlmostEqual(vc.triangles_volume(t) / (math.pi / 4 * vc.PIPE_D ** 2 * vc.PIPE_L), 1, 4)
            n = np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0]).sum(0)
            np.testing.assert_allclose(n / vc.PIPE_D ** 2, 0, atol=1e-12)

    def test_stl_keeps_every_digit(self):
        with tempfile.TemporaryDirectory() as d:
            t = vc.surface(dict(vc.sphere_case(16, 0.25), divisions=1))
            vc.write_stl(os.path.join(d, "s.stl"), t)
            np.testing.assert_array_equal(vc.read_stl_triangles(os.path.join(d, "s.stl")), t["sphere"])


class Meshes(unittest.TestCase):
    """a run of cutmesh on a small sphere: the record and the mesh, whole and damaged"""
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.case = dict(vc.sphere_case(16, 0.25), divisions=4)
        cls.r = {"name": "s", "gates": {}, "seconds": {}, "peak_GB": {}, "values": {}}
        cls.mesh = vv.make_mesh(cls.case, cls.tmp, cls.r, "r1")
        cls.record = os.path.join(cls.tmp, "runs", "r1")
        with open(os.path.join(cls.record, "report.json"), encoding="utf-8") as f:
            cls.answer = json.load(f)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp)

    def test_record(self):
        self.assertIsNotNone(self.mesh, self.r["gates"])
        self.assertEqual({g["status"] for g in self.r["gates"].values()}, {"passed"})
        self.assertEqual(vv.check_record(self.record, self.answer, 0, "s", "r1"), [])

    def test_record_refused(self):
        def change(name, **k):
            p = os.path.join(d, name)
            with open(p, encoding="utf-8") as f:
                v = dict(json.load(f), **k)
            with open(p, "w", encoding="utf-8") as f:
                json.dump(v, f)
            return v
        with tempfile.TemporaryDirectory() as tmp:
            for k, (what, args) in enumerate({
                    "other run": ("run_id", {"run_id": "r2"}), "exit code": ("exit code", {"code": 2}),
                    "quality": ("quality_status", {"report": {"quality_status": "not_evaluated"}}),
                    "evidence": ("evidence.json: run_id", {"evidence": {"run_id": "r0"}}),
                    "printed": ("printed", {"answer": {}}), "no report": ("report.json", {"remove": "report.json"}),
                    "limits": ("meshQuality", {"input": {"meshQuality": None}}),
                    "mesh": ("checksum", {"mesh": True})}.values()):
                with self.subTest(what):
                    d = os.path.join(tmp, str(k))
                    shutil.copytree(self.record, d)
                    answer = self.answer
                    if "report" in args:
                        answer = change("report.json", **args["report"])
                    if "evidence" in args:
                        change("evidence.json", **args["evidence"])
                    if "input" in args:
                        change("resolved_input.json", **args["input"])
                    if "remove" in args:
                        os.remove(os.path.join(d, args["remove"]))
                    if "mesh" in args:
                        with open(os.path.join(d, "case", "constant", "polyMesh", "points"), "a") as f:
                            f.write(" ")
                    bad = vv.check_record(d, args.get("answer", answer), args.get("code", 0), "s", args.get("run_id", "r1"))
                    self.assertIn(what, "; ".join(bad))

    def test_measure(self):
        """the same volumes as cutmesh's own check, and the grid where it has to be"""
        m = vm.read(self.mesh)
        fig, bad, _, _ = vm.measure(m)
        self.assertEqual(bad, [])
        self.assertEqual(fig["cells"], self.answer["metrics"]["cells"]["value"])
        # (the faces on the sphere are not plane: cutmesh takes the triangles from another point of them)
        self.assertLess(abs(fig["volume"] / self.answer["metrics"]["mesh_volume"]["value"] - 1), 2e-5)
        self.assertAlmostEqual(fig["volume"] / fig["volume_of_cells"], 1, 12)
        h = vc.SPHERE_D / 16
        centre = vc.sphere_centre(self.case)
        at = vm.lattice(m, centre, vc.SPHERE_D / 2, h)
        self.assertAlmostEqual(at["h"] / h, 1, 9)
        self.assertAlmostEqual(at["phase"], 0.25, 6)
        s = vm.sphere_surface(m, "sphere", centre, vc.SPHERE_D / 2)
        self.assertLess(abs(s["area"] / (math.pi * vc.SPHERE_D ** 2) - 1), 0.02)
        self.assertLess(s["radius_rms"], s["radius_max"])

    def test_grid_of_a_refined_sphere(self):
        """the points at the level transition that follow the snapped ones do not count"""
        case = dict(vc.sphere_case(32, 0.25), divisions=4, name="fine")
        d = os.path.join(self.tmp, "fine")
        os.makedirs(d)
        r = {"name": "fine", "gates": {}, "seconds": {}, "peak_GB": {}, "values": {}}
        m = vm.read(vv.make_mesh(case, d, r, "r1"))
        vv.measure_sphere(case, d, r, m, vm.measure(m)[0])
        self.assertEqual(r["gates"]["lattice"]["status"], "passed", r["gates"]["lattice"])

    def test_grid_that_moved_with_the_sphere(self):
        m = vm.read(self.mesh)
        for move, want in ((0, "passed"), (0.25, "failed")):
            moved = dict(m, points=m["points"] + [move * vc.SPHERE_D / 16, 0, 0])
            r = {"values": {}, "gates": {}}
            vv.measure_sphere(self.case, self.tmp, r, moved, vm.measure(moved)[0])
            self.assertEqual(r["gates"]["lattice"]["status"], want)

    def test_damaged(self):
        def damage(what):
            m = {k: (v.copy() if isinstance(v, np.ndarray) else list(v)) for k, v in vm.read(self.mesh).items()}
            ni = len(m["neighbour"])
            if what == "volume <= 0":
                m["points"][:, 0] *= -1
            elif what == "open cells":
                m["nodes"][m["start"][10]] = m["nodes"][m["start"][5000]]
            elif what == "upper-triangular":
                m["neighbour"][[0, 1]] = m["neighbour"][[1, 0]]
            elif what == "cover":
                m["patches"] = m["patches"][:-1]
            elif what == "closed surface":
                f = m["start"][ni]
                m["nodes"][f] = m["nodes"][m["start"][ni + 500]]
            elif what == "not used":
                m["points"] = np.r_[m["points"], [[0, 0, 0]]]
            return vm.measure(m)[1]
        for what in ("volume <= 0", "open cells", "upper-triangular", "cover", "closed surface", "not used"):
            with self.subTest(what):
                self.assertIn(what, "; ".join(damage(what)))

    def test_regions(self):
        self.assertEqual(vm.count_regions(4, np.array([0, 2]), np.array([1, 3])), 2)


class Reports(unittest.TestCase):
    def write(self, out, cases):
        res, camp = campaign_of(cases)
        for r in res:
            os.makedirs(os.path.join(out, "cases", r["name"]))
            vv.write_json(os.path.join(out, "cases", r["name"], "result.json"), r)
        camp.update(set="full", cases=[c["name"] for c in cases], environment={
            "cutmesh": "0", "git_sha": "abc", "git_dirty": False, "cpus": 1, "openfoam": {}})
        vv.write_json(os.path.join(out, "campaign.json"), camp)

    def judge(self, out):
        with contextlib.redirect_stdout(io.StringIO()):
            return vv.main(["judge", out])

    def test_files(self):
        with tempfile.TemporaryDirectory() as d:
            self.write(d, vc.SETS["full"])
            self.assertEqual(self.judge(d), 0)
            doc = vv_report.load(d)
            self.assertEqual(doc["verdict"]["verification_status"], "passed")
            with open(os.path.join(d, "results.csv"), encoding="utf-8") as f:
                self.assertEqual(len(f.readlines()), 22)
            with open(os.path.join(d, "summary.md"), encoding="utf-8") as f:
                self.assertIn("**verification_status: passed**", f.read())
            self.assertTrue(os.path.getsize(os.path.join(d, "errors.png")))
            self.assertIn("pipe_n48_a45", vv_report.compare([doc, doc], ["a", "b"]))
            self.assertEqual({r["error_range"] for r in vv_report.repeatability([doc, doc])[0]}, {0.0})
            # a result copied in under another folder, and one that cannot be read
            shutil.copytree(os.path.join(d, "cases", "pipe_n12_a00"), os.path.join(d, "cases", "copy"))
            self.assertEqual(self.judge(d), 2)
            shutil.rmtree(os.path.join(d, "cases", "copy"))
            with open(os.path.join(d, "cases", "pipe_n12_a00", "result.json"), "w") as f:
                f.write("{")
            self.assertEqual(self.judge(d), 2)

    def test_folder_in_use(self):
        """no run into a folder that holds something"""
        with tempfile.TemporaryDirectory() as d:
            self.write(d, vc.SETS["pr"])
            with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                vv.main(["run", "--set", "pr", "--out", d])


if __name__ == "__main__":
    unittest.main()
