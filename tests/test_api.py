"""The public Python API (cutmesh.validate, mesh, check): the same results as the commands, failures
as results, Ctrl-C, and the keys given more than once in a meshDict."""
import gc
import io
import json
import os
import pickle
import signal
import subprocess
import sys
import tempfile
import time
import unittest
import weakref
from contextlib import redirect_stderr, redirect_stdout
from unittest import mock

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, ROOT)

import cutmesh                                                # noqa: E402
from cutmesh import mesher, report                            # noqa: E402
from cutmesh.__main__ import main as cli                      # noqa: E402
from cutmesh.config import read_json                          # noqa: E402
from cutmesh.geometry import write_stl_ascii                  # noqa: E402
from test_cli_report import box, jsonschema                   # noqa: E402


class Api(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.d = tmp.name
        write_stl_ascii(os.path.join(self.d, "box.stl"), [("inlet", box()[:2]), ("walls", box()[2:])])

    def meshdict(self, name="m.json", **md):
        return self.write(name, json.dumps(dict({"domain": "box.stl", "baseCellSize": 0.25, "case": "case"}, **md)))

    def write(self, name, text):
        p = os.path.join(self.d, name)
        with open(p, "w", encoding="utf-8") as f:
            f.write(text)
        return p

    def cli_json(self, *args):
        out, err = io.StringIO(), io.StringIO()
        with redirect_stdout(out), redirect_stderr(err):
            rc = cli(list(args) + ["--json"])
        rep = json.loads(out.getvalue())
        if jsonschema is not None:
            jsonschema.validate(rep, report.REPORT_SCHEMA)
        return rc, rep, err.getvalue()

    @staticmethod
    def untimed(rep):
        return {k: v for k, v in rep.items() if k not in ("seconds", "timings", "memory", "case")}


class SameAsTheCommands(Api):
    def test_mesh_validate_check(self):
        p = self.meshdict(surfaceRefinement={"walls": 1}, meshQuality={"maxNonOrtho": 65})
        lines = []
        for name, f in (("validate", cutmesh.validate), ("mesh", cutmesh.mesh), ("check", cutmesh.check)):
            with self.subTest(command=name):
                r = f(p, log=lines.append)
                rc, rep, _ = self.cli_json(name, p)
                self.assertEqual((r.exit_code, r.ok, r.error, r.traceback), (rc, True, None, None))
                self.assertEqual(self.untimed(r.report), self.untimed(rep))
                self.assertIs(r.raise_for_status(), r)
        self.assertEqual(os.path.normcase(r.case), os.path.normcase(os.path.join(os.path.abspath(self.d), "case")))
        self.assertTrue(any("quality" in s for s in lines))

    def test_silent_without_log(self):
        out = io.StringIO()
        with redirect_stdout(out), redirect_stderr(out):
            self.assertTrue(cutmesh.mesh(self.meshdict()).ok)
        self.assertEqual(out.getvalue(), "")

    def test_dict_and_case(self):
        """a dict reads its paths from the current directory; case wins over the meshDict's"""
        md = {"domain": "box.stl", "baseCellSize": 0.25, "case": "other", "_base": "a comment"}
        cwd = os.getcwd()
        os.chdir(self.d)
        try:
            r = cutmesh.mesh(md, "mine", write_report=False)
        finally:
            os.chdir(cwd)
        self.assertTrue(r.ok, r.error)
        self.assertEqual(r.report["mesh"]["cells"], 64)
        self.assertEqual(os.listdir(os.path.join(self.d, "mine")), ["constant"])
        self.assertFalse(os.path.exists(os.path.join(self.d, "other")))
        self.assertEqual(md["_base"], "a comment")              # not changed

    def test_failures_are_results(self):
        r = cutmesh.validate(self.meshdict(domain="nope.stl"))
        self.assertEqual((r.exit_code, r.ok, r.report["errors"][0]["path"]), (1, False, "domain"))
        with self.assertRaises(cutmesh.CutmeshError) as cm:
            r.raise_for_status()
        self.assertIs(cm.exception.result, r)
        self.assertIn("nope.stl", str(cm.exception))
        self.assertEqual(pickle.loads(pickle.dumps(cm.exception)).result.report, r.report)     # (process pools)
        self.assertEqual(cutmesh.mesh(os.path.join(self.d, "none.json")).exit_code, 1)
        self.assertEqual(cutmesh.validate({"domain": {1, 2}}).exit_code, 1)                     # not JSON
        r = cutmesh.check(case=os.path.join(self.d, "nomesh"))
        self.assertEqual((r.exit_code, r.report["errors"][0]["code"]), (1, "file.notFound"))
        with mock.patch.object(mesher, "generate", side_effect=RuntimeError("bang")):
            r = cutmesh.mesh(self.meshdict())
            rc, _, err = self.cli_json("mesh", self.meshdict())
        self.assertEqual((r.exit_code, rc, r.error), (3, 3, "bang"))
        self.assertIn("RuntimeError: bang", r.traceback)
        self.assertIn("RuntimeError: bang", err)

    def test_wrong_calls_raise(self):
        for f, a, k in ((cutmesh.mesh, (), {}), (cutmesh.check, (), {}), (cutmesh.mesh, ("m.json",), {"snappy": True})):
            with self.assertRaises(TypeError):
                f(*a, **k)

    def test_quality_error_keeps_no_arrays(self):
        """the result of a mesh that breaks its criteria holds none of its arrays"""
        kept = []

        def breaks(cfg, R, log):
            kept.append(weakref.ref(R["points"]))
            raise mesher.MeshQualityError("broken")
        gc.collect()
        gc.disable()
        try:
            with mock.patch.object(mesher, "quality_report", breaks):
                r = cutmesh.mesh(self.meshdict(meshQuality={"maxNonOrtho": 65}))
            alive = kept[0]() is not None
        finally:
            gc.enable()
        self.assertEqual((r.exit_code, r.error), (2, "broken"))
        self.assertGreater(r.report["mesh"]["cells"], 0)
        self.assertFalse(alive)


class Package(unittest.TestCase):
    def test_names(self):
        for n in cutmesh.__all__:
            self.assertTrue(hasattr(cutmesh, n), n)
            self.assertIn(n, dir(cutmesh))
        with self.assertRaises(AttributeError):
            cutmesh.no_such_name

    def test_import_loads_nothing_heavy(self):
        code = ("import sys; sys.path.insert(0, sys.argv[1]); import cutmesh; "
                "print([m for m in sys.modules if m.startswith(('numpy', 'scipy', 'cutmesh.'))])")
        out = subprocess.run([sys.executable, "-c", code, ROOT], capture_output=True, text=True, check=True).stdout
        self.assertEqual(out.strip(), "[]")


class Interrupt(Api):
    def interrupted(self, name):
        """patch the function of mesher so that Ctrl-C comes in it"""
        return mock.patch.object(mesher, name, side_effect=KeyboardInterrupt)

    def test_mesh(self):
        p = self.meshdict()
        self.assertTrue(cutmesh.mesh(p).ok)
        with self.interrupted("generate"):
            with self.assertRaises(KeyboardInterrupt) as cm:
                cutmesh.mesh(p)
            self.assertEqual(cm.exception.report["exitCode"], 130)
            rc, rep, err = self.cli_json("mesh", p)
        self.assertEqual((rc, rep["exitCode"], rep["status"]), (130, 130, "error"))
        self.assertEqual([e["code"] for e in rep["errors"]], ["cancelled"])
        self.assertIn("interrupted", err)
        self.assertNotIn("Traceback", err)
        with open(os.path.join(self.d, "case", report.REPORT_FILE)) as f:     # not the one of the first run
            self.assertEqual(json.load(f)["exitCode"], 130)

    def test_other_commands(self):
        p = self.meshdict()
        for name, inside in (("validate", "read_input"), ("check", "validate_config"), ("convert", "load_config")):
            with self.subTest(command=name), self.interrupted(inside):
                args = ("-case", self.d) if name == "convert" else (p,)
                if name == "convert":
                    with mock.patch("cutmesh.snappy.convert", side_effect=KeyboardInterrupt):
                        rc, rep, _ = self.cli_json(name, *args)
                else:
                    rc, rep, _ = self.cli_json(name, *args)
                self.assertEqual((rc, rep["exitCode"], rep["command"]), (130, 130, name))

    @unittest.skipIf(os.name == "nt", "no Ctrl-C to a single process on Windows")
    def test_signal(self):
        p = self.meshdict(baseCellSize=0.02, surfaceRefinement={"walls": 2})
        q = subprocess.Popen([sys.executable, "-m", "cutmesh", "mesh", p, "--json"], cwd=ROOT,
                             stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                             preexec_fn=lambda: signal.signal(signal.SIGINT, signal.default_int_handler))
        first = q.stderr.readline()                     # the log has begun: the run is on
        time.sleep(0.2)
        q.send_signal(signal.SIGINT)
        out, err = q.communicate(timeout=120)
        self.assertEqual(q.returncode, 130, first + err)
        self.assertEqual(json.loads(out)["exitCode"], 130)


class DuplicateKeys(Api):
    def test_paths(self):
        text = ('{"a": 1, "a": 2, "_n": 1, "_n": 2, "//x": {"b": 1, "b": 2}, "z": [{"q": 1}, {"name": 1, "name": 2,'
                ' "name": 3}], "s": {"t": {"u": 1, "u": 1}}, "old": {"v": 1, "v": 2}, "old": {}}')
        v, keys = read_json(io.StringIO(text))
        self.assertEqual(v, json.loads(text))
        self.assertEqual(keys, ["a", "old", "z[1].name", "s.t.u"])

    def test_warning(self):
        p = self.write("m.json", '{"domain": "box.stl", "baseCellSize": 0.5, "baseCellSize": 0.25, "case": "case",'
                                 ' "surfaceRefinement": {"walls": 0, "walls": 1}, "_duplicates": "a comment"}')
        for f in (cutmesh.validate, cutmesh.mesh):
            r = f(p)
            self.assertEqual((r.exit_code, r.report["status"]), (0, "warn"))
            self.assertEqual([w["code"] for w in r.report["warnings"]], ["meshDict.duplicateKey"] * 2)
            self.assertIn("'surfaceRefinement.walls'", r.report["warnings"][1]["message"])
        self.assertEqual(cutmesh.validate(p).report["input"]["baseCellSize"], 0.25)


if __name__ == "__main__":
    unittest.main()
