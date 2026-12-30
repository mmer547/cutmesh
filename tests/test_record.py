"""Requests and their records (cutmesh/record.py): run, validate and check of a request.json, the
files left in output_dir, the verdicts, and the schemas of the common format."""
import hashlib
import io
import json
import os
import shutil
import subprocess
import sys
import tempfile
import threading
import time
import unittest
from contextlib import redirect_stderr, redirect_stdout
from unittest import mock

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, ROOT)

import cutmesh                                                # noqa: E402
from cutmesh import mesher, record, templates                 # noqa: E402
from cutmesh.__main__ import main as cli                      # noqa: E402
from cutmesh.geometry import write_stl_ascii                  # noqa: E402
from test_api import Api                                      # noqa: E402
from test_cli_report import box, jsonschema                   # noqa: E402

QUALITY = {"maxNonOrtho": 65, "maxSkewness": 4}
# SHA-256 of the files of cutmesh/schemas as they were published
PUBLISHED = {
    "LICENSE.schemas.txt": "18839467b85ae66e3eaadfa108d760778a9bc5664e1640a9716ebf4353edc3f6",
    "capabilities.schema.json": "222ece9d283d0c538a813bd12d2ec3eda24736b32b47c082260682d2975fcc64",
    "evidence.schema.json": "dc1b065c42e14b2483c5bd4739ce4629be5934fde43433e10cb46976cd8f344e",
    "intake_error.schema.json": "9d0e017e25513308584152cb004b733e7e2d5c484ba4460866a841f8e9c283e2",
    "manifest.schema.json": "f69d8540ab657fc6efd23f3eb92d9390198b90b13f86193dfc47317e5bfdbc79",
    "preprocessor-report.schema.json": "e536f0a152211d5d5be7e1817fdac19590f6e5b867f9438756316db8d3d6e016",
    "progress.schema.json": "3c6d2b3b85690ed7a64d185fdbd1dfc650eb3703a7d275412d59ce9f1ac94fa5",
    "report.schema.json": "56d7e810c884de50e3f46e48d6ec8db2f41d19228669386bf49adfff6a0d4a94",
    "request.schema.json": "15d5a20a307f20022c06ebfadb5f4d833c73c5006f4a5549c4d7259b1b2544f4",
}


class Requests(Api):
    """a folder with box.stl, and requests of it"""

    def request(self, name="request.json", operation="run", parameters=None, md=None, **kw):
        req = {"schema_version": "1.0", "tool": "cutmesh", "case_id": "case01", "run_id": "r001",
               "operation": operation, "output_dir": "runs/r001",
               "parameters": dict({"domain": "box.stl", "baseCellSize": 0.25}, **(md or {}))
               if parameters is None else parameters}
        req.update(kw)
        return self.write(name, json.dumps({k: v for k, v in req.items() if v is not None}, ensure_ascii=False))

    def out(self, *p):
        return os.path.join(self.d, "runs", "r001", *p)

    def read(self, *p):
        with open(self.out(*p), encoding="utf-8") as f:
            return json.load(f)

    def valid(self, doc, *names):
        if jsonschema is None:
            return
        for n in names:
            jsonschema.Draft202012Validator(record.get_schema(n)).validate(doc)

    def cli(self, *args):
        """(exit code, the JSON of stdout, stderr); a report or intake_error follows its schemas"""
        out, err = io.StringIO(), io.StringIO()
        with redirect_stdout(out), redirect_stderr(err):
            rc = cli(list(args) + ["--json"])
        doc = json.loads(out.getvalue())
        self.assertEqual(doc.get("exit_code", doc.get("exitCode")), rc)
        if doc.get("kind") == "intake_error":
            self.valid(doc, "intake_error")
        elif "operation" in doc:
            self.valid(doc, "report", "preprocessor-report")
        return rc, doc, err.getvalue()

    def verify(self, doc):
        """the record in output_dir belongs together and to the report doc"""
        self.assertEqual(self.read("report.json"), doc)
        ids = {k: doc[k] for k in ("tool", "case_id", "run_id")}
        ev, pr = self.read("evidence.json"), self.read("progress.json")
        self.valid(ev, "evidence")
        self.valid(pr, "progress")
        self.assertEqual(pr["stage"], "finished")
        docs = [ev, pr]
        roles = {}
        for a in doc["artifacts"]:
            self.assertTrue(os.path.exists(self.out(a["path"])), a)
            roles[a["role"]] = a["path"]
        self.assertEqual(roles["evidence"], "evidence.json")
        if "manifest" in roles:
            man = self.read("manifest.json")
            self.valid(man, "manifest")
            docs.append(man)
            for k in ("request", "resolved_input", "report", "log"):
                self.assertTrue(os.path.isfile(self.out(man[k])))
            for k in ("operation", "tool_version"):
                self.assertEqual(man[k], doc[k])
            for dep in man["dependencies"]:
                with open(self.out(dep["path"]), "rb") as f:
                    self.assertEqual(dep["revision"], "sha256:" + hashlib.sha256(f.read()).hexdigest())
        for x in docs:
            self.assertEqual({k: x[k] for k in ids}, ids)
        # every file is listed with its checksum, but for those written after or during the list
        have = {os.path.relpath(os.path.join(d, n), self.out()).replace(os.sep, "/")
                for d, _, names in os.walk(self.out()) for n in names}
        self.assertEqual({x["path"] for x in ev["files"]}, have - {"evidence.json", "progress.json", "report.json"})
        for x in ev["files"]:
            with open(self.out(x["path"]), "rb") as f:
                self.assertEqual(x["sha256"], hashlib.sha256(f.read()).hexdigest())
        # a value that says "not evaluated" or "not applicable" has a reason
        fields = {"convergence_status", "validation_status", "eligible_for_ranking"}
        if doc["quality_status"] == "not_evaluated":
            fields.add("quality_status")
        self.assertEqual({r["field"] for r in ev["reasons"]}, fields)
        return ev

    @staticmethod
    def polymesh(case):
        p = os.path.join(case, "constant", "polyMesh")
        out = {}
        for n in os.listdir(p):
            with open(os.path.join(p, n), "rb") as f:
                out[n] = f.read()
        return out


class Run(Requests):
    def test_passed(self):
        p = self.request(md={"meshQuality": QUALITY, "surfaceRefinement": {"walls": 1}, "//note": "x"})
        rc, doc, err = self.cli("run", p)
        self.assertEqual((rc, doc["execution_status"], doc["quality_status"], doc["stop_reason"]),
                         (0, "completed", "passed", "mesh_written"), err)
        self.assertEqual((doc["convergence_status"], doc["validation_status"], doc["eligible_for_ranking"]),
                         ("not_applicable", "not_evaluated", False))
        self.assertEqual((doc["warnings"], doc["errors"]), ([], []))
        ev = self.verify(doc)
        with open(p, "rb") as f, open(self.out("request.json"), "rb") as g:
            self.assertEqual(f.read(), g.read())
        native = self.read("case", "cutmesh_report.json")
        self.assertEqual(doc["metrics"]["cells"]["value"], native["mesh"]["cells"])
        self.assertEqual({c["code"]: c["status"] for c in ev["checks"] if c["required"]},
                         dict.fromkeys(("positive_volume", "closed_cells", "face_pyramids", "max_non_orthogonality",
                                        "max_skewness"), "passed"))
        self.assertIsNone(ev["native_exit_code"])
        man = self.read("manifest.json")
        self.assertEqual([d["path"] for d in man["dependencies"]], ["../../box.stl"])
        self.assertEqual((man["solver"], man["parent_case_id"], man["changes"], man["seed"]),
                         ("not_applicable", None, [], None))
        self.assertIn("maxNonOrtho <= 65", man["criteria"])
        self.assertIn("run", man["invocation"])
        with open(self.out("run.log"), encoding="utf-8") as f:
            self.assertIn("quality check", f.read())

    def test_resolved_input_is_the_run(self):
        """the keys that were given and no others; `cutmesh mesh` of it, and the request again, give the same files"""
        md = {"meshQuality": QUALITY, "surfaceRefinement": {"walls": 1, "_n": 1}, "//note": "x", "case": "case",
              "addLayers": {"patches": ["walls"], "nLayers": 2}}
        self.assertEqual(self.cli("run", self.request(md=md))[0], 0)
        got = self.read("resolved_input.json")
        self.assertEqual(got, {"domain": "../../box.stl", "baseCellSize": 0.25,
                               **{k: md[k] for k in ("meshQuality", "surfaceRefinement", "addLayers")}})
        mesh = self.polymesh(self.out("case"))
        again = os.path.join(self.d, "again")
        self.assertTrue(cutmesh.mesh(self.out("resolved_input.json"), again).ok)
        self.assertEqual(self.polymesh(again), mesh)
        r = cutmesh.run(self.request("second.json", md=md, run_id="r002", output_dir="runs/r002"))
        self.assertEqual((r.exit_code, self.polymesh(r.case)), (0, mesh))
        self.assertEqual(os.path.basename(r.output_dir), "r002")
        # the values left out, with their origin
        ev = {v["path"]: v for v in self.read("effective_values.json")["values"]}
        self.assertEqual((ev["/mergeMaxNonOrtho"]["value"], ev["/mergeMaxNonOrtho"]["source"]), (65.0, "meshQuality"))
        self.assertEqual((ev["/addLayers/maxSkewness"]["value"], ev["/addLayers/maxSkewness"]["source"]),
                         (4, "meshQuality"))
        self.assertEqual(ev["/bufferLayers"]["source"], "default")
        self.assertEqual((ev["/featureLevel"]["value"], ev["/featureLevel"]["source"]), (1, "derived"))
        self.assertNotIn("/baseCellSize", ev)
        self.assertNotIn("/addLayers/nLayers", ev)

    def test_paths_through_a_link(self):
        """the folder of the request reached through a link (or, on Windows, by its short name)"""
        other = os.path.join(self.d, "other")
        os.mkdir(os.path.join(self.d, "real folder"))
        if os.name == "nt":
            import ctypes
            buf = ctypes.create_unicode_buffer(1024)
            ctypes.windll.kernel32.GetShortPathNameW(os.path.join(self.d, "real folder"), buf, 1024)
            other = buf.value
        else:
            os.symlink(os.path.join(self.d, "real folder"), other)
        shutil.copyfile(os.path.join(self.d, "box.stl"), os.path.join(other, "box.stl"))
        r = cutmesh.run(shutil.copyfile(self.request(), os.path.join(other, "request.json")))
        self.assertTrue(r.ok, r.error)
        with open(os.path.join(r.output_dir, "resolved_input.json"), encoding="utf-8") as f:
            self.assertEqual(json.load(f)["domain"], "../../box.stl")

    def test_no_criteria(self):
        for i, md in enumerate(({}, {"meshQuality": {"onViolation": "error"}})):
            with self.subTest(md=md):
                shutil.rmtree(self.out(), ignore_errors=True)
                rc, doc, _ = self.cli("run", self.request(md=md))
                self.assertEqual((rc, doc["quality_status"]), (0, "not_evaluated"))
                self.assertEqual([w["code"] for w in doc["warnings"]], ["quality.criteriaMissing"])
                ev = self.verify(doc)
                self.assertIn("criteria_missing", [r["code"] for r in ev["reasons"]])
                self.assertEqual(self.read("manifest.json")["criteria"][:2],
                                 ["meshQuality: not_specified", "cell_volume > 0"])

    def sphere(self):
        """a surface whose mesh is not orthogonal"""
        import test_concave_layers as tcl
        tcl.cylinder_stl(os.path.join(self.d, "s.stl"), 0.0437, -0.0313, 0.0313)
        return {"domain": "s.stl", "baseCellSize": 0.01, "featureLevel": 0}

    def test_failed_criteria(self):
        """exit code 2 whatever onViolation says; `cutmesh mesh` goes on giving 0 with "warn"; the limit
        that counts is the relaxed one, where there is one"""
        md = self.sphere()
        for how in ("warn", "error"):
            with self.subTest(onViolation=how):
                shutil.rmtree(self.out(), ignore_errors=True)
                mq = {"maxNonOrtho": 10, "onViolation": how}
                rc, doc, err = self.cli("run", self.request(md=dict(md, meshQuality=mq)))
                self.assertEqual((rc, doc["execution_status"], doc["quality_status"]), (2, "completed", "failed"), err)
                self.assertEqual([(e["code"], e["path"]) for e in doc["errors"]],
                                 [("quality.max_non_orthogonality", "/parameters/meshQuality/maxNonOrtho")])
                self.assertRegex(doc["errors"][0]["message"], r"faces over 10; largest .*; worst at \(\S+ \S+ \S+\)")
                self.assertIn("mesh", [a["role"] for a in doc["artifacts"]])
                self.verify(doc)
        self.assertEqual(cutmesh.mesh(self.meshdict(**dict(md, meshQuality={"maxNonOrtho": 10}))).exit_code, 0)
        shutil.rmtree(self.out())
        rc, doc, _ = self.cli("run", self.request(md=dict(md, meshQuality={"maxNonOrtho": 10, "relaxed":
                                                                              {"maxNonOrtho": 80}})))
        self.assertEqual((rc, doc["quality_status"]), (0, "passed"))
        self.assertIn("maxNonOrtho <= 80 (relaxed from 10)", self.read("manifest.json")["criteria"])

    def test_required_checks(self):
        """cells of no volume fail without meshQuality too; a leak fails with checkLeaks "error" only"""
        cfg = mesher.load_config(self.meshdict(checkLeaks="error"))
        plan = record._plan(cfg, "run")
        native = {"quality": {"nNegVol": 2, "nBadPyramids": 0},
                  "checks": {"openCells": {"geometric": 0}, "leak": {"lines": 3, "at": [[0, 0, 0]]}}}
        got = {c["code"]: (c["required"], c["status"]) for c in record._judge(plan, native, cfg)}
        self.assertEqual(got["positive_volume"], (True, "failed"))
        self.assertEqual(got["leak"], (True, "failed"))
        self.assertEqual(got["closed_cells"], (True, "passed"))
        self.assertEqual(got["volume_difference"], (False, "not_evaluated"))
        cfg["checkLeaks"] = True
        self.assertIn(("leak", False), [(c["code"], c["required"]) for c in record._plan(cfg, "run")])
        real = mesher.quality.check

        def negative(*a, **k):
            return dict(real(*a, **k), nNegVol=1)
        with mock.patch.object(mesher.quality, "check", negative):
            rc, doc, _ = self.cli("run", self.request())
        self.assertEqual((rc, doc["quality_status"]), (2, "failed"))
        self.assertEqual([e["code"] for e in doc["errors"]], ["quality.positive_volume"])

    def test_failure_and_interrupt(self):
        for exc, code, status in ((RuntimeError("bang"), 3, "failed"), (KeyboardInterrupt(), 130, "cancelled")):
            with self.subTest(status=status):
                shutil.rmtree(self.out(), ignore_errors=True)
                with mock.patch.object(mesher, "generate", side_effect=exc):
                    rc, doc, err = self.cli("run", self.request())
                self.assertEqual((rc, doc["execution_status"], doc["quality_status"]), (code, status, "not_evaluated"))
                self.assertEqual([e["retryable"] for e in doc["errors"]], [status == "cancelled"])
                self.assertNotIn("mesh", [a["role"] for a in doc["artifacts"]])
                self.verify(doc)
                self.assertTrue(self.read("manifest.json")["criteria"])
        shutil.rmtree(self.out())
        with mock.patch.object(mesher, "generate", side_effect=KeyboardInterrupt):
            with self.assertRaises(KeyboardInterrupt) as cm:
                cutmesh.run(self.request())
        self.assertEqual(cm.exception.report["exit_code"], 130)
        # while the record is written
        shutil.rmtree(self.out())
        real, calls = record._Run.evidence, []

        def once(run):
            calls.append(1)
            if len(calls) == 1:
                raise KeyboardInterrupt
            return real(run)
        with mock.patch.object(record._Run, "evidence", once):
            rc, doc, _ = self.cli("run", self.request())
        self.assertEqual((rc, doc["execution_status"]), (130, "cancelled"))
        self.verify(doc)

    def test_record_cannot_be_written(self):
        """no file is named that is not there"""
        with mock.patch.object(record._Run, "evidence", side_effect=OSError("disk full")):
            rc, doc, err = self.cli("run", self.request())
        self.assertEqual((rc, doc["execution_status"]), (3, "failed"))
        self.assertIn("disk full", err)
        for a in doc["artifacts"]:
            self.assertTrue(os.path.exists(self.out(a["path"])), a)
        self.assertNotIn("evidence", [a["role"] for a in doc["artifacts"]])

    @unittest.skipUnless(os.name == "nt", "other systems replace a file that is open")
    def test_file_open_in_another_process(self):
        """a virus scanner or a reader has a file of the record open for a moment"""
        p = os.path.join(self.d, "x.json")
        record._write_json(p, {"a": 1})
        f = open(p)
        t = threading.Timer(0.3, f.close)
        t.start()
        record._write_json(p, {"a": 2})
        t.join()
        with open(p) as f:
            self.assertEqual(json.load(f), {"a": 2})
        with open(p), self.assertRaises(PermissionError):
            record._write_json(p, {"a": 3}, wait=0.0)
        self.assertFalse(os.path.exists(p + ".tmp"))

    def test_progress(self):
        seen = []
        real = record._Progress._write

        def note(p):
            ok = real(p)
            seen.append(self.read("progress.json"))
            return ok
        with mock.patch.object(record._Progress, "_write", note):
            self.assertEqual(self.cli("run", self.request())[0], 0)
        stages = list(dict.fromkeys(s["stage"] for s in seen))
        self.assertEqual((stages[0], stages[-1]), ("started", "finished"))
        self.assertIn("domain_cut", stages)
        self.assertIn("write_polyMesh", stages)
        t = [s["elapsed_s"] for s in seen]
        self.assertEqual(t, sorted(t))

    def test_as_a_process(self):
        """stdout is the report alone, and the exit code its exit_code"""
        q = subprocess.run([sys.executable, "-m", "cutmesh", "run", self.request(), "--json"], cwd=ROOT,
                           capture_output=True, text=True)
        self.assertEqual((q.returncode, json.loads(q.stdout)["exit_code"]), (0, 0), q.stderr)
        out = io.StringIO()
        with redirect_stdout(out):
            self.assertEqual(cli(["run", self.request("b.json", run_id="r002", output_dir="runs/r002")]), 0)
        self.assertIn("run r002: completed, quality not_evaluated", out.getvalue())


class Rejections(Requests):
    def test_intake_errors(self):
        good = {"schema_version": "1.0", "tool": "cutmesh", "case_id": "c", "run_id": "r", "operation": "run",
                "output_dir": "runs/r001", "parameters": {}}

        def but(**kw):
            return json.dumps({k: v for k, v in dict(good, **kw).items() if v is not None})
        cases = {
            "{": "request.invalid_json", "": "request.invalid_json", "[" * 100000: "request.invalid_json",
            '{"tool": "cutmesh", "tool": "cutmesh"}': "request.invalid_json",
            but(parameters={"baseCellSize": 1})[:-2] + ', "baseCellSize": 2}}': "request.invalid_json",
            but(parameters={"baseCellSize": float("nan")}): "request.invalid_json",
            but().replace('"runs/r001"', "1e999"): "request.invalid_json",
            but(case_id="x").replace('"x"', '"\\ud800"'): "request.invalid_json",
            "[1]": "request.invalid", but(schema_version="2.0"): "request.unsupported_version",
            but(schema_version=None): "request.unsupported_version", but(tool="other"): "request.wrong_tool",
            but(case_id=None): "request.unidentified", but(run_id="a b"): "request.unidentified",
            but(run_id="r1\n"): "request.unidentified", but(case_id="../x"): "request.unidentified",
            but(operation="mesh"): "request.unidentified", but(operation=["run"]): "request.unidentified",
        }
        for text, code in cases.items():
            with self.subTest(text=text[:80]):
                rc, doc, err = self.cli("run", self.write("bad.json", text), "--tracking-id", "job-1")
                self.assertEqual((rc, doc["kind"], doc["code"], doc["tracking_id"]), (1, "intake_error", code, "job-1"))
                self.assertIn("ERROR", err)
        self.assertEqual(self.cli("run", os.path.join(self.d, "none.json"))[1]["code"], "request.not_readable")
        self.assertIsNone(self.cli("run", self.write("bad.json", "{"))[1]["tracking_id"])
        self.assertFalse(os.path.exists(os.path.join(self.d, "runs")))
        r = cutmesh.run(self.write("bad.json", "{"), tracking_id="t")
        self.assertEqual((r.exit_code, r.report["tracking_id"], r.output_dir, r.case), (1, "t", None, None))
        # the command line itself
        for args in (("run",), ("run", "a", "b"), ("run", "a", "--tracking-id", "a b"), ("run", "a", "-case", "x")):
            self.assertEqual(self.cli(*args)[1]["code"], "usage")

    def rejected(self, path_, code, stored=True, **kw):
        shutil.rmtree(self.out(), ignore_errors=True)
        rc, doc, err = self.cli("run", self.request(**kw))
        self.assertEqual((rc, doc["execution_status"], doc["quality_status"]), (1, "rejected", "not_evaluated"))
        self.assertIn((code, path_), [(e["code"], e["path"]) for e in doc["errors"]])
        self.assertIn("ERROR", err)
        self.assertEqual(os.path.exists(self.out("report.json")), stored)
        if stored:
            self.verify(doc)
            self.assertFalse(os.path.exists(self.out("manifest.json")))
            self.assertFalse(os.path.exists(self.out("resolved_input.json")))
        return doc

    def test_rejected(self):
        """found before the input in effect is known: a report, but no manifest"""
        bad = "meshDict.invalid"
        self.rejected("/parameters", "request.parameters", parameters=[1])
        self.rejected("/extra~1key", "request.unknownKey", **{"extra/key": 1})
        self.rejected("/parameters/domain", bad, md={"domain": "none.stl"})
        self.rejected("/parameters/baseCellSize", bad, md={"baseCellSize": -1})
        self.rejected("/parameters/baseCelSize", "meshDict.unknownKey", md={"baseCelSize": 1})
        doc = self.rejected("/parameters/rotatingZones/0/cylinder/radius", bad, md={"rotatingZones": [
            {"name": "r", "cylinder": {"point1": [0, 0, 0], "point2": [0, 0, 1]}, "typo": 1}], "meshQuality": {"x": 1}})
        self.assertLessEqual({"/parameters/rotatingZones/0/typo", "/parameters/meshQuality/x"},
                             {e["path"] for e in doc["errors"]})
        self.rejected("/parameters/case", "request.case", md={"case": "elsewhere"})
        self.rejected("/operation", "request.operation", stored=False, operation="validate")
        self.assertFalse(os.path.exists(self.out()))
        for name in ("", 3, None, "box.stl", "a\0b"):
            self.rejected("/output_dir", "request.outputDir", stored=False, output_dir=name)

    def test_case_of_the_run_is_accepted(self):
        for case in ("case", "runs/r001/case", self.out("case")):
            shutil.rmtree(self.out(), ignore_errors=True)
            self.assertEqual(self.cli("run", self.request(md={"case": case}))[0], 0, case)

    def test_rejected_by_the_mesher(self):
        """found once the input in effect is known: the manifest is kept"""
        rc, doc, _ = self.cli("run", self.request(md={"baseCellSize": 1.5}))
        self.assertEqual((rc, doc["execution_status"], doc["stop_reason"]), (1, "rejected", "input_rejected"))
        self.assertEqual(doc["errors"][0]["path"], "/parameters/baseCellSize")
        self.verify(doc)
        self.assertTrue(os.path.exists(self.out("manifest.json")))

    def test_output_dir_is_never_written_over(self):
        self.assertEqual(self.cli("run", self.request())[0], 0)
        before = {p: os.stat(self.out(p)).st_mtime_ns for p in record._files_under(self.out())}
        rc, doc, _ = self.cli("run", self.request())
        self.assertEqual((rc, doc["errors"][0]["code"], doc["artifacts"]), (1, "request.outputDir", []))
        self.assertEqual({p: os.stat(self.out(p)).st_mtime_ns for p in record._files_under(self.out())}, before)

    def test_two_runs_at_once(self):
        """of runs that start together in one output_dir exactly one gets it"""
        p, codes = self.request(), []
        gate = threading.Barrier(4)
        real = os.listdir

        def listdir(d="."):
            names = real(d)
            if os.path.abspath(d) == os.path.abspath(self.out()) and not names:
                try:
                    gate.wait(5)                     # all have found it empty
                except threading.BrokenBarrierError:
                    pass
            return names

        def go():
            codes.append(cutmesh.run(p).exit_code)
        with mock.patch.object(record.os, "listdir", listdir):
            ts = [threading.Thread(target=go) for _ in range(4)]
            for t in ts:
                t.start()
            for t in ts:
                t.join()
        self.assertEqual(sorted(codes), [0, 1, 1, 1])
        self.verify(self.read("report.json"))


class Lineage(Requests):
    """--parent and --reason: a changed case with what changed, or the same case run again"""

    def first(self, **md):
        md = md or {"surfaceRefinement": {"walls": 1}, "refinementRegions": [
            {"box": {"min": [0, 0, 0], "max": [0.5, 0.5, 0.5]}, "level": 1}]}
        rc, doc, err = self.cli("run", self.request(md=md))
        self.assertEqual(rc, 0, err)
        return md

    def child(self, md, case_id="case02", run_id="r002", parent=None, reason="finer walls"):
        """(exit code, report, manifest or None) of runs/<run_id>, a child of runs/r001"""
        shutil.rmtree(os.path.join(self.d, "runs", run_id), ignore_errors=True)
        p = self.request("child.json", md=md, case_id=case_id, run_id=run_id, output_dir="runs/" + run_id)
        rc, doc, _ = self.cli("run", p, "--parent", parent or self.out(), "--reason", reason)
        m = os.path.join(self.d, "runs", run_id, "manifest.json")
        if not os.path.exists(m):
            return rc, doc, None
        with open(m, encoding="utf-8") as f:
            man = json.load(f)
        self.valid(man, "manifest")
        with open(os.path.join(self.d, "runs", run_id, "evidence.json"), encoding="utf-8") as f:
            ev = json.load(f)
        self.valid(ev, "evidence")
        self.assertEqual(ev["parent_run_id"], "r001")
        return rc, doc, man

    def test_changes(self):
        md = self.first()
        new = json.loads(json.dumps(md))
        new["surfaceRefinement"] = {"inlet": 1}
        new["refinementRegions"][0]["box"]["max"] = [0.5, 0.5, 0.75]
        new["checkLeaks"] = True                         # (the default, but written now)
        rc, doc, man = self.child(new)
        self.assertEqual((rc, man["parent_case_id"]), (0, "case01"))
        got = {c["path"]: (c["before"], c["after"]) for c in man["changes"]}
        self.assertEqual(got, {
            "/parameters/surfaceRefinement/walls": (1, {"omitted": True}),
            "/parameters/surfaceRefinement/inlet": ({"omitted": True}, 1),
            "/parameters/refinementRegions/0/box/max": ([0.5, 0.5, 0.5], [0.5, 0.5, 0.75]),
            "/parameters/checkLeaks": ({"omitted": True}, True)})
        self.assertEqual({c["reason"] for c in man["changes"]}, {"finer walls"})

    def test_the_same_again(self):
        md = self.first()
        rc, doc, man = self.child(md, case_id="case01", reason="again")
        self.assertEqual((rc, man["parent_case_id"], man["changes"]), (0, None, []))
        self.assertEqual(self.polymesh(os.path.join(self.d, "runs", "r002", "case")), self.polymesh(self.out("case")))

    def test_surface_file(self):
        """a changed surface is a change, the same one in another folder is not"""
        self.first(surfaceRefinement={"walls": 1})
        os.makedirs(os.path.join(self.d, "copy"))
        stl = os.path.join(self.d, "copy", "box.stl")
        shutil.copyfile(os.path.join(self.d, "box.stl"), stl)
        md = {"surfaceRefinement": {"walls": 1}, "domain": "copy/box.stl"}
        self.assertEqual(self.child(md, case_id="case01")[0], 0)
        write_stl_ascii(stl, [("inlet", box(hi=(1, 1, 2))[:2]), ("walls", box(hi=(1, 1, 2))[2:])])
        rc, doc, man = self.child(md)
        self.assertEqual((rc, [c["path"] for c in man["changes"]]), (0, ["/parameters/domain"]))
        c = man["changes"][0]
        self.assertNotEqual(c["before"]["sha256"], c["after"]["sha256"])

    def rejected(self, code, md, stored, **kw):
        rc, doc, man = self.child(md, **kw)
        self.assertEqual((rc, [e["code"] for e in doc["errors"]], man), (1, [code], None))
        self.assertEqual(os.path.exists(os.path.join(self.d, "runs", "r002", "report.json")), stored)

    def test_refused(self):
        md = self.first()
        self.rejected("request.caseId", dict(md, baseCellSize=0.2), True, case_id="case01")    # changed, same name
        self.rejected("request.caseId", md, True)                                              # new name, no change
        self.rejected("request.parent", md, False, parent=os.path.join(self.d, "nowhere"))
        self.rejected("request.parent", md, False, reason="  ")
        for one in (("--parent", self.out()), ("--reason", "x")):
            p = self.request("c.json", md=md, run_id="r003", output_dir="runs/r003")
            self.assertEqual(self.cli("run", p, *one)[1]["errors"][0]["code"], "request.parent")
        self.assertFalse(os.path.exists(os.path.join(self.d, "runs", "r003")))
        # itself
        p = self.request("c.json", md=md, output_dir="runs/r003")
        self.assertEqual(self.cli("run", p, "--parent", self.out(), "--reason", "x")[1]["errors"][0]["path"], "/run_id")
        # a record that was changed
        with open(self.out("resolved_input.json"), "a") as f:
            f.write(" ")
        self.rejected("request.parent", md, False)

    def test_another_version(self):
        md = self.first()
        with mock.patch.object(record, "__version__", "9.9.9"):
            rc, doc, man = self.child(dict(md, baseCellSize=0.2))
            self.assertEqual([c["path"] for c in man["changes"]], ["/parameters/baseCellSize", "/tool_version"])
            self.assertIn("lineage.versionChanged", [w["code"] for w in doc["warnings"]])
            rc, doc, man = self.child(md)                          # a new case: the version alone changed
            self.assertEqual((rc, [c["path"] for c in man["changes"]]), (0, ["/tool_version"]))
            rc, doc, man = self.child(md, case_id="case01")        # the same case again
            self.assertEqual((rc, man["parent_case_id"], man["changes"]), (0, None, []))
            self.assertIn("lineage.versionChanged", [w["code"] for w in doc["warnings"]])

    def test_api(self):
        md = self.first()
        p = self.request("c.json", md=dict(md, baseCellSize=0.2), case_id="case02", run_id="r002", output_dir="runs/r002")
        r = cutmesh.run(p, parent=self.out(), reason="coarser")
        self.assertTrue(r.ok, r.error)
        r = cutmesh.run(p, parent=self.out())
        self.assertEqual(r.report["errors"][0]["code"], "request.parent")

    def test_differences(self):
        d = record._differences
        self.assertEqual(d({"a": 1}, {"a": 1.0}), [])
        self.assertEqual(d({"a": 1}, {"a": True}), [("/a", 1, True)])
        self.assertEqual(d({"a": None}, {}), [("/a", None, {"omitted": True})])
        self.assertEqual(d({"a/b": [1]}, {"a/b": [1, 2]}), [("/a~1b", [1], [1, 2])])
        self.assertEqual(d([{"x": 1}, {"x": 2}], [{"x": 1}, {"x": 3}]), [("/1/x", 2, 3)])


class MakeRequest(Requests):
    IDS = ("--case-id", "case01", "--run-id", "r9")

    def request_command(self, *args):
        out, err = io.StringIO(), io.StringIO()
        with redirect_stdout(out), redirect_stderr(err):
            rc = cli(["request", *args, "--json"])
        return rc, json.loads(out.getvalue()), err.getvalue()

    def make(self, *args):
        """(exit code, the JSON of stdout, stderr, the file) of a request in another folder than its source"""
        out = os.path.join(self.d, "made", "req.json")
        return (*self.request_command(*args, "-o", out), out)

    def test_from_a_meshdict_and_a_run(self):
        p = self.meshdict(**{"//n": "x", "refinementRegions": [{"box": {"min": [0, 0, 0], "max": [1, 1, 1]}, "level": 0}]})
        rc, req, err, out = self.make(p, *self.IDS, "--set", "surfaceRefinement.walls=1", "--set",
                                      "refinementRegions[0].level=1", "--set", 'meshQuality={"maxNonOrtho": 65}', "--set",
                                      "/patchTypes/inlet=patch")
        self.assertEqual(rc, 0, err)
        self.valid(req, "request")
        with open(out, encoding="utf-8") as f:
            self.assertEqual(json.load(f), req)
        self.assertEqual(req["parameters"], {
            "domain": "../box.stl", "baseCellSize": 0.25, "refinementRegions": [
                {"box": {"min": [0, 0, 0], "max": [1, 1, 1]}, "level": 1}],
            "surfaceRefinement": {"walls": 1}, "meshQuality": {"maxNonOrtho": 65}, "patchTypes": {"inlet": "patch"}})
        self.assertEqual(req["output_dir"], "runs/r9")
        rc, doc, _ = self.cli("run", out)
        self.assertEqual((rc, doc["quality_status"]), (0, "passed"))
        # a child of that run
        run = os.path.join(self.d, "made", "runs", "r9")
        child = os.path.join(self.d, "child.json")
        rc, req, err = self.request_command(run, "--case-id", "case02", "--run-id", "r10", "--set", "baseCellSize=0.2",
                                            "-o", child)
        self.assertEqual((rc, req["parameters"]["domain"], req["parameters"]["baseCellSize"]), (0, "box.stl", 0.2))
        r = cutmesh.run(child, parent=run, reason="finer")
        with open(os.path.join(r.output_dir, "manifest.json"), encoding="utf-8") as f:
            self.assertEqual([c["path"] for c in json.load(f)["changes"]], ["/parameters/baseCellSize"])
        # a check of it, and a request made of a request
        check = os.path.join(self.d, "check.json")
        rc, req, err = self.request_command(run, "--case-id", "case01", "--run-id", "c1", "--operation", "check", "-o", check)
        self.assertEqual((rc, req["parameters"]["case"]), (0, "made/runs/r9/case"))
        rc, doc, _ = self.cli("check", check)
        self.assertEqual((rc, doc["quality_status"]), (0, "passed"))
        rc, req, err = self.request_command(out, "--case-id", "case01", "--run-id", "c2", "--operation", "check", "-o",
                                            os.path.join(self.d, "check2.json"))
        self.assertEqual((rc, req["parameters"]["case"]), (0, "made/runs/r9/case"))
        rc, again, _ = self.request_command(out, *self.IDS, "-o", os.path.join(self.d, "made", "second.json"))
        with open(out, encoding="utf-8") as f:
            self.assertEqual(again, json.load(f))

    def test_refused(self):
        p = self.meshdict()
        for args, text in ((("--set", "baseCelSize=1"), "did you mean 'baseCellSize'"),
                           (("--set", "domain=no.stl"), "no.stl"), (("--set", "baseCellSize=big"), "baseCellSize"),
                           (("--set", "baseCellSize.x=1"), "baseCellSize")):
            with self.subTest(args=args):
                rc, doc, err, out = self.make(p, *self.IDS, *args)
                self.assertEqual((rc, doc.get("kind")), (1, "intake_error"), doc)
                self.assertIn(text, doc["message"])
                self.assertFalse(os.path.exists(out))
        self.assertEqual(self.make(os.path.join(self.d, "none"), *self.IDS)[0], 1)
        for args in ((p, "--run-id", "r"), (p, *self.IDS, "--set", "x"), (p, *self.IDS, "--operation", "mesh"), self.IDS):
            self.assertEqual(self.make(*args)[1]["code"], "usage")
        self.assertEqual(self.make(p, "--case-id", "a b", "--run-id", "r")[0], 1)
        self.assertEqual(self.make(p, *self.IDS)[0], 0)
        self.assertEqual(self.make(p, *self.IDS)[0], 1)              # not written over
        self.assertEqual(self.make(p, *self.IDS, "--force")[0], 0)

    def test_set_in_a_list(self):
        md = {"refinementRegions": [{"level": 1}]}
        record._set(md, "refinementRegions[0].level", 2)
        self.assertEqual(md, {"refinementRegions": [{"level": 2}]})
        for key in ("refinementRegions[1].level", "refinementRegions.x", "[]"):
            with self.assertRaises(ValueError):
                record._set(md, key, 1)


class Study(unittest.TestCase):
    """examples/study"""
    DIR = os.path.join(ROOT, "examples", "study")

    def study(self, **limits):
        with open(os.path.join(self.DIR, "study.json"), encoding="utf-8") as f:
            s = json.load(f)
        s["meshDict"] = os.path.join(self.DIR, "duct.json")
        s["variables"] = {"baseCellSize": {"unit": "m", "min": 0.01, "max": 0.1, "values": [0.1, 0.05, 0.04]}}
        s["limits"].update(limits)
        return s

    def run_study(self, s):
        """(the process, its summary.json or None, its output folder)"""
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        with open(os.path.join(tmp.name, "study.json"), "w", encoding="utf-8") as f:
            json.dump(s, f)
        out = os.path.join(tmp.name, "out")
        env = dict(os.environ, PYTHONPATH=ROOT + os.pathsep + os.environ.get("PYTHONPATH", ""))
        q = subprocess.run([sys.executable, os.path.join(self.DIR, "study.py"), os.path.join(tmp.name, "study.json"),
                            "--out", out], env=env, capture_output=True, text=True)
        if not os.path.isdir(out):
            return q, None, out
        with open(os.path.join(out, "summary.json"), encoding="utf-8") as f:
            return q, json.load(f), out

    def test_study(self):
        q, s, out = self.run_study(self.study())
        self.assertEqual((q.returncode, s["stopped"], [r["usable"] for r in s["cases"]]), (0, None, [True] * 3), q.stderr)
        for r in s["cases"][1:]:
            with open(os.path.join(out, r["run_id"], "manifest.json"), encoding="utf-8") as f:
                m = json.load(f)
            self.assertEqual((m["parent_case_id"], [c["path"] for c in m["changes"]]),
                             ("case01", ["/parameters/baseCellSize"]))

    def test_limits(self):
        q, s, _ = self.run_study(self.study(max_cases=1))
        self.assertEqual((q.returncode, s["stopped"], len(s["cases"])), (1, "max_cases 1", 1), q.stderr)
        q, s, _ = self.run_study(self.study(max_seconds=0))
        self.assertEqual((q.returncode, s["stopped"], s["cases"]), (1, "max_seconds 0", []), q.stderr)
        bad = self.study()
        bad["variables"]["baseCellSize"]["max"] = 0.05
        q, s, _ = self.run_study(bad)
        self.assertEqual((q.returncode, s), (1, None))

    def simulated(self, slow, spec):
        """summary.json of the study spec with a cutmesh that answers at once, but for the third
        `slow` command, which takes until its time limit; and the commands"""
        import importlib.util
        m = importlib.util.spec_from_file_location("study", os.path.join(self.DIR, "study.py"))
        study = importlib.util.module_from_spec(m)
        m.loader.exec_module(study)
        commands = []

        def cutmesh_(command, *args, timeout=None):
            commands.append(command)
            if command == slow and commands.count(slow) == 3:
                time.sleep(timeout + 0.01)
                return None, None
            return 0, {"quality_status": "passed", "metrics": {}}
        with tempfile.TemporaryDirectory() as d:
            with open(os.path.join(d, "study.json"), "w", encoding="utf-8") as f:
                json.dump(spec, f)
            argv = ["study.py", os.path.join(d, "study.json"), "--out", os.path.join(d, "out")]
            with mock.patch.object(study, "cutmesh", cutmesh_), mock.patch.object(sys, "argv", argv),                     redirect_stdout(io.StringIO()):
                self.assertEqual(study.main(), 1)
            with open(os.path.join(d, "out", "summary.json"), encoding="utf-8") as f:
                return json.load(f), commands

    def test_the_last_case_at_the_time_limit(self):
        """is a stopped study too, whether the run or the request took the time"""
        for slow in ("run", "request"):
            with self.subTest(slow=slow):
                s, commands = self.simulated(slow, self.study(max_seconds=1))
                self.assertEqual((s["stopped"], [r["usable"] for r in s["cases"]]),
                                 ("max_seconds 1", [True, True, False]))
                self.assertEqual(commands.count("run"), 3 if slow == "run" else 2)

    def test_many_combinations(self):
        """are not all made before the limit of cases counts"""
        s = self.study(max_cases=2)
        s["variables"] = {f"k{i}": {"unit": "1", "min": 0, "max": 9, "values": list(range(10))} for i in range(12)}
        s, _ = self.simulated(None, s)
        self.assertEqual((s["cases_planned"], len(s["cases"]), s["stopped"]), (10 ** 12, 2, "max_cases 2"))


class ValidateAndCheck(Requests):
    def test_validate(self):
        rc, doc, _ = self.cli("validate", self.request(operation="validate", md={"meshQuality": QUALITY}))
        self.assertEqual((rc, doc["quality_status"], doc["stop_reason"]), (0, "not_evaluated", "input_valid"))
        self.assertGreater(doc["metrics"]["min_cells"]["value"], 0)
        ev = self.verify(doc)
        self.assertFalse(os.path.exists(self.out("case")))
        self.assertIsNone(cutmesh.validate(self.request(operation="validate", output_dir="runs/r003")).case)
        st = {c["code"]: c["status"] for c in ev["checks"]}
        self.assertEqual((st.pop("input"), set(st.values())), ("passed", {"not_evaluated"}))
        self.assertIn("max_skewness", st)
        self.assertEqual({c["detail"] for c in ev["checks"] if c["status"] == "not_evaluated"},
                         {"needs the mesh: `cutmesh run` carries it out"})
        rc, doc, _ = self.cli("validate", self.request(operation="run", output_dir="runs/r002"))
        self.assertEqual((rc, doc["errors"][0]["code"]), (1, "request.operation"))

    def check(self, **md):
        shutil.rmtree(os.path.join(self.d, "runs", "c1"), ignore_errors=True)
        p = self.request("check.json", "check", md=dict({"case": "runs/r001/case"}, **md), run_id="c1",
                         output_dir="runs/c1")
        rc, doc, _ = self.cli("check", p)
        with open(os.path.join(self.d, "runs", "c1", "evidence.json")) as f:
            ev = json.load(f)
        self.valid(ev, "evidence")
        return rc, doc, {c["code"]: c["status"] for c in ev["checks"]}

    def test_check(self):
        self.assertEqual(self.cli("run", self.request())[0], 0)
        before = self.polymesh(self.out("case"))
        rc, doc, st = self.check(meshQuality=QUALITY)
        self.assertEqual((rc, doc["quality_status"], st["mesh_unchanged"]), (0, "passed", "passed"))
        with open(os.path.join(self.d, "runs", "c1", "manifest.json")) as f:
            man = json.load(f)
        self.valid(man, "manifest")
        self.assertIn("../r001/case/constant/polyMesh/owner", [d["path"] for d in man["dependencies"]])
        rc, doc, _ = self.check()                     # no criteria: not passed
        self.assertEqual((rc, doc["quality_status"]), (0, "not_evaluated"))
        self.assertIn("quality.criteriaMissing", [w["code"] for w in doc["warnings"]])
        # the case of the result is the one that was checked
        shutil.rmtree(os.path.join(self.d, "runs", "c1"))
        r = cutmesh.check(os.path.join(self.d, "check.json"))
        self.assertEqual((r.exit_code, os.path.realpath(r.case)), (0, os.path.realpath(self.out("case"))))
        self.assertEqual(self.polymesh(self.out("case")), before)
        self.verify(self.read("report.json"))         # (nothing written into the run)
        # a mesh changed since its run
        with open(self.out("case", "constant", "polyMesh", "boundary"), "a") as f:
            f.write("\n")
        rc, doc, st = self.check(meshQuality=QUALITY)
        self.assertEqual((rc, st["mesh_unchanged"]), (0, "failed"))
        self.assertIn("check.meshChanged", [w["code"] for w in doc["warnings"]])
        rc, doc, _ = self.check(case="nowhere")
        self.assertEqual((rc, doc["errors"][0]["code"]), (1, "file.notFound"))

    def test_check_needs_the_case(self):
        rc, doc, _ = self.cli("check", self.request(operation="check"))
        self.assertEqual((rc, doc["errors"][0]["path"]), (1, "/parameters/case"))
        self.assertEqual(self.cli("check", self.request(operation="check"), "-case", "x")[1]["errors"][0]["code"], "usage")

    def test_meshdicts_as_before(self):
        """a meshDict, and a file that is not JSON, are answered in the format of the commands"""
        p = self.meshdict()
        self.assertEqual(self.cli("validate", p, "--tracking-id", "t")[1]["command"], "validate")
        bad = self.write("bad.json", "{")
        for cmd in ("validate", "check"):
            self.assertEqual(self.cli(cmd, bad)[1]["command"], cmd)
            self.assertEqual(self.cli(cmd, bad, "--tracking-id", "t")[1]["kind"], "intake_error")


class SameAsMesh(Requests):
    def test_cli_and_api(self):
        """the same request through the command, the API and `cutmesh mesh`: the same mesh and verdict"""
        md = {"meshQuality": QUALITY, "surfaceRefinement": {"walls": 1}}
        rc, doc, _ = self.cli("run", self.request(md=md))
        r = cutmesh.run({"schema_version": "1.0", "tool": "cutmesh", "case_id": "case01", "run_id": "r002",
                         "operation": "run", "output_dir": os.path.join(self.d, "runs", "r002"),
                         "parameters": dict(md, domain=os.path.join(self.d, "box.stl"), baseCellSize=0.25)})
        m = cutmesh.mesh(self.meshdict(**md))
        for k in ("exit_code", "quality_status", "metrics", "warnings", "errors"):
            self.assertEqual(r.report[k], doc[k], k)
        with open(os.path.join(r.case, "cutmesh_report.json")) as f:
            native = json.load(f)
        for k in ("mesh", "quality", "checks", "warnings"):
            self.assertEqual(native[k], m.report[k], k)
        self.assertEqual(self.polymesh(r.case), self.polymesh(m.case))
        self.assertEqual(self.polymesh(r.case), self.polymesh(self.out("case")))

    def test_packages_in_the_manifest(self):
        """the versions of what the mesh depends on; manifold3d only where it can matter"""
        import numpy
        self.assertEqual(self.cli("run", self.request())[0], 0)
        env = self.read("manifest.json")["environment"]
        self.assertIn(f"numpy {numpy.__version__}", env)
        self.assertNotIn("manifold3d", env)
        shutil.rmtree(self.out())
        md = {"baseCellSize": 0.5, "externalFlow": {"box": {"min": [-1, -1, -1], "max": [2, 2, 2]}, "bodies": ["box.stl"],
                                                    "seed": [-0.75, -0.75, -0.75]}}
        self.assertEqual(self.cli("run", self.request(parameters=md))[0], 0)
        try:
            from importlib.metadata import version
            want = "manifold3d " + version("manifold3d")
        except ImportError:                              # (PackageNotFoundError)
            want = "manifold3d not installed"
        self.assertIn(want, self.read("manifest.json")["environment"])

    def test_every_file_is_found_from_the_record(self):
        """the paths of all the keys that name files"""
        for n in ("a.stl", "z.stl", "b1.stl"):
            shutil.copyfile(os.path.join(self.d, "box.stl"), os.path.join(self.d, n))
        md = {"externalFlow": {"bodies": ["b1.stl"]}, "refinementRegions": [{"stl": "a.stl", "level": 1}, {"box": {}}],
              "regions": [{"name": "s", "stl": "a.stl"}], "rotatingZones": [{"name": "z", "stl": "z.stl"}],
              "domain": ["box.stl", "a.stl"]}
        got = []
        record._map_files(md, lambda p: got.append(p) or p)
        self.assertEqual(sorted(got), sorted(["b1.stl", "a.stl", "a.stl", "z.stl", "box.stl", "a.stl"]))
        # no key of the schema that names a file is missing
        keys = set()

        def walk(p, key):
            if p.get("x-widget") in ("stl", "stlList"):
                keys.add(key)
            for k, v in (p.get("properties") or {}).items():
                walk(v, k)
            for v in [p.get("items")] + p.get("anyOf", []) + p.get("oneOf", []):
                if isinstance(v, dict):
                    walk(v, key)
        walk(record.get_schema("parameters"), "")
        self.assertEqual(keys, {"domain", "bodies", "stl"})


class Schemas(unittest.TestCase):
    def test_published_files(self):
        """as published, with their licence, byte for byte (also in a Windows checkout)"""
        d = os.path.join(ROOT, "cutmesh", "schemas")
        got = {}
        for n in os.listdir(d):
            with open(os.path.join(d, n), "rb") as f:
                got[n] = hashlib.sha256(f.read()).hexdigest()
        self.assertEqual(got, PUBLISHED)
        self.assertEqual(set(got) - {"LICENSE.schemas.txt"}, {n + ".schema.json" for n in record.SCHEMAS})

    @unittest.skipIf(jsonschema is None, "needs jsonschema")
    def test_capabilities_and_schema_command(self):
        cap = cutmesh.capabilities()
        jsonschema.Draft202012Validator(cutmesh.get_schema("capabilities")).validate(cap)
        self.assertEqual(cap["tool_version"], cutmesh.__version__)
        for name, command in cap["schemas"].items():
            out = io.StringIO()
            with redirect_stdout(out):
                self.assertEqual(cli(command.split()[1:]), 0)
            schema = json.loads(out.getvalue())
            jsonschema.Draft202012Validator.check_schema(schema)
            self.assertEqual(schema, cutmesh.get_schema(name, "en"))
        jsonschema.Draft202012Validator(cutmesh.get_schema("request")).validate(json.loads(cap["examples"][-1]))
        with self.assertRaises(ValueError):
            cutmesh.get_schema("nothing")

    @unittest.skipIf(jsonschema is None, "needs jsonschema")
    def test_requests_accepted_as_the_schema_does(self):
        good = {"schema_version": "1.0", "tool": "cutmesh", "case_id": "c", "run_id": "r", "operation": "run",
                "output_dir": "o", "parameters": {}}
        v = jsonschema.Draft202012Validator(cutmesh.get_schema("request"))

        def ours(req):
            try:
                record._identify(req)
            except record.IntakeError:
                return False
            run = record._Run(req, b"", ".", "", None)
            return not run.envelope() and isinstance(req.get("output_dir"), str) and bool(req["output_dir"])
        variants = [good] + [{k: x for k, x in good.items() if k != drop} for drop in good]
        for k in good:
            variants += [dict(good, **{k: x}) for x in (None, 1, "", "a b", "-x", [], {}, "x.y-z_1", True)]
        variants += [dict(good, more=1), [], "x"]
        for req in variants:
            if isinstance(req, dict) and req.get("tool") == "x.y-z_1":
                continue                              # (another tool's: valid, but not for cutmesh)
            with self.subTest(req=req):
                self.assertEqual(ours(req), v.is_valid(req))

    def test_every_number_has_a_unit(self):
        def walk(p, path, unit):
            unit = p.get("x-unit", unit)
            t = p.get("type")
            if {"number", "integer"} & set(t if isinstance(t, list) else [t]):
                self.assertTrue(unit, path)
            for k, v in (p.get("properties") or {}).items():
                walk(v, f"{path}.{k}", unit)
            for v in [p.get("items"), p.get("additionalProperties")] + p.get("prefixItems", []) + p.get("anyOf", []) \
                    + p.get("oneOf", []):
                if isinstance(v, dict):
                    walk(v, path + "[]", unit)
        s = cutmesh.get_schema("parameters")
        walk(s, "", None)
        p = s["properties"]
        self.assertEqual([p["baseCellSize"]["x-unit"], p["featureAngle"]["x-unit"], p["featureLevel"]["x-unit"]],
                         ["m", "deg", "1"])


class Templates(Requests):
    def test_templates_run(self):
        """the meshDict of a template is accepted as parameters (with its "case" and comments)"""
        write_stl_ascii(os.path.join(self.d, "model.stl"), [("inlet", box()[:2]), ("outlet", box()[2:4]),
                                                            ("walls", box()[4:])])
        md = json.loads(templates.text("internal_flow"))
        md["baseCellSize"] = 0.1
        rc, doc, err = self.cli("run", self.request(parameters=md))
        self.assertEqual((rc, doc["quality_status"]), (0, "passed"), err)


if __name__ == "__main__":
    unittest.main()
