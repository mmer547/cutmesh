"""v2.0.0: the subcommands (mesh, validate, check, schema), --json, the exit codes and the JSON
report (CASE/cutmesh_report.json) with its warning codes."""
import io
import json
import os
import re
import sys
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from cutmesh import report                                    # noqa: E402
from cutmesh.__main__ import main as cli                      # noqa: E402
from cutmesh.geometry import write_stl_ascii                  # noqa: E402
import test_concave_layers as tcl                             # noqa: E402

try:
    import jsonschema
except ImportError:                                           # pragma: no cover
    jsonschema = None

ROOT = os.path.join(os.path.dirname(__file__), "..")


def box(lo=(0, 0, 0), hi=(1, 1, 1)):
    import numpy as np
    x0, y0, z0 = lo
    x1, y1, z1 = hi
    v = np.array([[x0, y0, z0], [x1, y0, z0], [x1, y1, z0], [x0, y1, z0],
                  [x0, y0, z1], [x1, y0, z1], [x1, y1, z1], [x0, y1, z1]], float)
    q = [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (2, 3, 7, 6), (1, 2, 6, 5), (0, 4, 7, 3)]
    return np.array([[v[a], v[b], v[c]] for a, b, c, d in q for a, b, c in ((a, b, c), (a, c, d))])


class CLI(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.d = self.tmp.name

    def tearDown(self):
        self.tmp.cleanup()

    def meshdict(self, name="m.json", **md):
        if not os.path.exists(os.path.join(self.d, "box.stl")):
            write_stl_ascii(os.path.join(self.d, "box.stl"), [("inlet", box()[:2]), ("walls", box()[2:])])
        p = os.path.join(self.d, name)
        with open(p, "w") as f:
            json.dump(dict({"domain": "box.stl", "baseCellSize": 0.25, "case": "case"}, **md), f)
        return p

    def cli(self, *args):
        out, err = io.StringIO(), io.StringIO()
        with redirect_stdout(out), redirect_stderr(err):
            rc = cli(list(args))
        return rc, out.getvalue(), err.getvalue()

    def cli_json(self, *args):
        rc, out, err = self.cli(*args, "--json")
        rep = json.loads(out)                     # stdout holds the report alone
        self.assertEqual(rep["exitCode"], rc)
        if jsonschema is not None:
            jsonschema.validate(rep, report.REPORT_SCHEMA)
        return rc, rep, err

    def test_mesh_json_and_report_file(self):
        p = self.meshdict()
        rc, rep, err = self.cli_json("mesh", p)
        self.assertEqual(rc, 0, err)
        self.assertEqual(rep["status"], "ok")
        self.assertEqual(rep["command"], "mesh")
        self.assertGreater(rep["mesh"]["cells"], 0)
        self.assertEqual({q["name"] for q in rep["mesh"]["patches"]}, {"inlet", "walls"})
        self.assertEqual(rep["quality"]["nNegVol"], 0)
        self.assertEqual(rep["checks"]["fluidRegions"], 1)
        self.assertAlmostEqual(rep["checks"]["volume"]["stl"], 1.0)
        self.assertIn("cutmesh", err)                 # the log went to stderr
        # the time and the peak memory of each stage (v2.7.0)
        self.assertIn("domain cut", rep["timings"])
        if sys.platform.startswith("linux"):
            mem = rep["memory"]
            self.assertGreater(mem["peakGB"], 0)
            self.assertEqual(set(mem["stagePeakGB"]), set(rep["timings"]))
            self.assertLessEqual(max(mem["stagePeakGB"].values()), mem["peakGB"])
        with open(os.path.join(self.d, "case", report.REPORT_FILE)) as f:
            saved = json.load(f)
        self.assertEqual(saved["mesh"], rep["mesh"])
        # the legacy form is mesh; --no-report writes no report
        os.remove(os.path.join(self.d, "case", report.REPORT_FILE))
        rc, out, err = self.cli(p, "-noCheck", "--no-report")
        self.assertEqual(rc, 0, err)
        self.assertIn("total", out)
        self.assertFalse(os.path.exists(os.path.join(self.d, "case", report.REPORT_FILE)))

    def test_input_errors(self):
        p = self.meshdict(baseCelSize=1, surfaceRefinement={"default": "x"})
        for cmd in ("validate", "mesh"):
            with self.subTest(cmd=cmd):
                rc, rep, err = self.cli_json(cmd, p)
                self.assertEqual(rc, report.EXIT_INPUT)
                self.assertEqual(rep["status"], "error")
                self.assertEqual([e["path"] for e in rep["errors"]], ["surfaceRefinement.default"])
                self.assertEqual([w["code"] for w in rep["warnings"]], ["meshDict.unknownKey"])
                self.assertIn("ERROR:", err)
        rc, rep, _ = self.cli_json("validate", self.meshdict("m2.json", domain="nope.stl"))
        self.assertEqual(rc, 1)
        self.assertEqual(rep["errors"][0]["path"], "domain")
        # usage errors: exit code 1, and with --json a report too
        rc, rep, err = self.cli_json("mesh", p, "-bogus")
        self.assertEqual(rc, 1)
        self.assertEqual(rep["errors"][0]["code"], "usage")
        self.assertEqual(self.cli("validate")[0], 1)
        self.assertEqual(self.cli("schema", "--lang", "fr")[0], 1)

    def test_cells_larger_than_the_domain(self):
        """#143: no cell in the fluid is an input error, not an unexpected failure; validate
        warns of it.  A cell as thick as the domain (a 2D mesh) is fine"""
        p = self.meshdict(baseCellSize=1.5)
        rc, rep, _ = self.cli_json("mesh", p)
        self.assertEqual((rc, rep["status"]), (1, "error"))
        self.assertEqual([(e["code"], e["path"]) for e in rep["errors"]], [("meshDict.invalid", "baseCellSize")])
        rc, rep, _ = self.cli_json("validate", p)
        self.assertEqual((rc, [w["code"] for w in rep["warnings"]]), (0, ["size.cellsLargerThanDomain"]))
        rc, rep, _ = self.cli_json("mesh", self.meshdict(baseCellSize=1.0))
        self.assertEqual((rc, rep["warnings"], rep["mesh"]["cells"]), (0, [], 1))

    def test_error_paths(self):
        """the key a meshDict problem names (and none for a file name or a sentence)"""
        p = self.meshdict("m3.json", rotatingZones=[{"name": "r", "cylinder": {"point1": [0, 0, 0],
                                                                                 "point2": [0, 0, 1]}}],
                          decompose={})
        rc, rep, _ = self.cli_json("validate", p)
        self.assertEqual(rc, 1)
        self.assertEqual(sorted(e["path"] for e in rep["errors"]),
                         ["decompose.n", "rotatingZones[0].cylinder.radius"])
        bad = os.path.join(self.d, "bad.json")
        with open(bad, "w") as f:
            f.write('{"domain": "box.stl",')
        rc, rep, _ = self.cli_json("validate", bad)
        self.assertEqual(rc, 1)
        self.assertEqual([e["path"] for e in rep["errors"]], [None])
        for problem, path in (("give domain or externalFlow, not both", None),
                              ("meshDict: 2 problem(s)", None),
                              ("baseCellSize is required", "baseCellSize"),
                              ("regions[1] ('heater'): name must be a name of letters", "regions[1].name"),
                              ("refinementRegions[0]: level is required", "refinementRegions[0].level"),
                              ("patchTypes.walls must be a patch type name", "patchTypes.walls")):
            self.assertEqual(report.error_path(problem), path, problem)

    def test_missing_package(self):
        from cutmesh.geometry import STLError
        e = STLError("externalFlow (a box with bodies taken out) needs the package manifold3d:"
                     " pip install manifold3d")
        rep = report.build("validate", [], exc=e)
        self.assertEqual(rep["exitCode"], report.EXIT_INPUT)
        self.assertEqual(rep["errors"][0]["code"], "dependency.missing")
        self.assertEqual(rep["errors"][0]["hint"], "Install the package: pip install manifold3d.")

    def test_report_is_strict_json(self):
        """NaN and infinities become null: the report is JSON that every parser reads"""
        import numpy as np
        text = report.dumps({"a": float("nan"), "b": [np.float64("inf"), 1.5], "c": np.array([2.0, -np.inf])})

        def no_constants(c):
            raise ValueError(c)
        self.assertEqual(json.loads(text, parse_constant=no_constants),
                         {"a": None, "b": [None, 1.5], "c": [2.0, None]})

    def test_validate(self):
        p = self.meshdict(surfaceRefinement={"walls": 1})
        rc, rep, err = self.cli_json("validate", p)
        self.assertEqual(rc, 0, err)
        i = rep["input"]
        self.assertEqual(i["domain"]["solids"], ["inlet", "walls"])
        self.assertEqual(i["domain"]["patchTypes"], {"inlet": "wall", "walls": "wall"})
        self.assertEqual(i["maxLevel"], 1)
        self.assertGreater(i["minCells"], 0)
        self.assertFalse(os.path.exists(os.path.join(self.d, "case")))     # nothing meshed or written
        rc, out, _ = self.cli("validate", p)
        self.assertIn("input ok", out)

    def test_quality_error_exit_2(self):
        tcl.cylinder_stl(os.path.join(self.d, "s.stl"), 0.0437, -0.0313, 0.0313)
        p = self.meshdict(domain="s.stl", baseCellSize=0.01, featureLevel=0,
                          meshQuality={"maxNonOrtho": 10, "onViolation": "error"})
        rc, rep, err = self.cli_json("mesh", p, "-noCheck")
        self.assertEqual(rc, report.EXIT_QUALITY)
        self.assertEqual(rep["errors"][0]["code"], "quality.criteria")
        self.assertGreater(rep["quality"]["criteria"]["criteria"]["maxNonOrtho"]["over"], 0)
        self.assertGreater(rep["mesh"]["cells"], 0)           # written for inspection
        self.assertTrue(os.path.isfile(os.path.join(self.d, "case", report.REPORT_FILE)))
        # check finds the same; without the meshDict only the checkMesh-like figures
        rc, rep, _ = self.cli_json("check", p)
        self.assertEqual(rc, report.EXIT_QUALITY)
        self.assertEqual(rep["checks"]["leak"]["lines"], 0)
        rc, rep, _ = self.cli_json("check", "-case", os.path.join(self.d, "case"))
        self.assertEqual(rc, 0)
        self.assertNotIn("criteria", rep["quality"])

    def test_check(self):
        p = self.meshdict()
        self.assertEqual(self.cli(p)[0], 0)
        rc, rep, err = self.cli_json("check", p)
        self.assertEqual(rc, 0, err)
        self.assertEqual(rep["command"], "check")
        self.assertEqual(rep["checks"]["leak"]["lines"], 0)
        rc, rep, _ = self.cli_json("check", "-case", os.path.join(self.d, "nomesh"))
        self.assertEqual(rc, report.EXIT_INPUT)
        self.assertEqual(rep["errors"][0]["code"], "file.notFound")
        self.assertEqual(self.cli("check")[0], 1)                 # neither meshDict nor -case

    def test_help(self):
        """--help of a command is about that command, with every option it takes"""
        import cutmesh.__main__ as m
        whole = self.cli("--help")[1]
        for cmd in m.COMMANDS:
            with self.subTest(command=cmd):
                rc, out, _ = self.cli(cmd, "--help")
                self.assertEqual(rc, 0)
                self.assertTrue(out.startswith(f"usage:\n  cutmesh {cmd}"), out[:80])
                usage, text = out.split("\n\n")[:2]
                self.assertTrue(text.startswith(f"  {cmd} "), text)
                for o in m._OPTIONS[cmd][0] | m._OPTIONS[cmd][1]:
                    self.assertIn(o, out)
                self.assertIn("exit codes", out)
                self.assertLess(len(out), len(whole) / 2)
                for other in set(m.COMMANDS) - {cmd}:
                    self.assertNotIn(f"\n  cutmesh {other} ", out)
        self.assertIn("usage:\n  cutmesh mesh", self.cli("m.json", "--help")[1])       # (as mesh)
        rc, out, err = self.cli("study", "--help")
        self.assertEqual((rc, out), (1, ""))
        self.assertIn("no command and no file 'study'", err)
        self.assertEqual(self.cli("version")[0], 1)

    def test_schema(self):
        rc, out, _ = self.cli("schema", "--report")
        self.assertEqual(rc, 0)
        self.assertEqual(json.loads(out), report.REPORT_SCHEMA)
        rc, out, _ = self.cli("schema", "--lang", "en")
        self.assertEqual(rc, 0)
        self.assertIn("baseCellSize", json.loads(out)["properties"])


class WarningCodes(unittest.TestCase):
    def test_codes_unique_and_hinted(self):
        codes = [c for c, _, _ in report.WARNING_CODES]
        self.assertEqual(len(codes), len(set(codes)))
        for c, _, h in report.WARNING_CODES:
            self.assertRegex(c, r"^[a-zA-Z]+\.[a-zA-Z]+$")
            self.assertTrue(h)

    def test_every_warning_of_the_source_has_a_code(self):
        # each WARNING the code can log is classified (not "other"): the text of each log call
        # with its fields replaced by a sample value (config.py's c.warn(...) logs
        # "WARNING: meshDict: " + its message)
        import ast

        def text(n):
            if isinstance(n, ast.Constant) and isinstance(n.value, str):
                return n.value
            if isinstance(n, ast.JoinedStr):
                return "".join(text(v) for v in n.values)
            if isinstance(n, ast.FormattedValue):
                return "7"
            if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Add):
                return text(n.left) + text(n.right)
            if isinstance(n, ast.IfExp):
                return text(n.body)
            return "7"
        src = os.path.join(ROOT, "cutmesh")
        found = 0
        for fn in sorted(os.listdir(src)):
            if not fn.endswith(".py") or fn in ("report.py", "__main__.py"):
                continue
            with open(os.path.join(src, fn), encoding="utf-8") as f:
                tree = ast.parse(f.read())
            for n in ast.walk(tree):
                if not (isinstance(n, ast.Call) and n.args):
                    continue
                name = ast.unparse(n.func)
                if name not in ("log", "self.log", "c.warn"):
                    continue
                s = text(n.args[0])
                if name == "c.warn":
                    s = "WARNING: meshDict: " + s
                if "WARNING" not in s or s == "WARNING: meshDict: 7":
                    continue
                found += 1
                with self.subTest(file=fn, line=s[:70]):
                    self.assertNotEqual(report.classify(s)[0], "other", s)
        self.assertGreaterEqual(found, 25)

    def test_samples(self):
        cases = {
            "WARNING: leak check: 3 lines within cells cross a solid wall, e.g. at (0 0 0)": "leak.throughWall",
            "WARNING: the fluid has 2 separate regions (cells 10, 5)": "fluid.separateRegions",
            "WARNING: meshQuality: the mesh breaks the criteria (onViolation \"error\" would stop here)":
                "quality.criteria",
            "addLayers: WARNING 4 invalid cells remain": "layers.invalidCells",
        }
        for line, code in cases.items():
            self.assertEqual(report.classify(line)[0], code)
            self.assertEqual(report.warnings_of([line])[0]["code"], code)
        self.assertEqual(report.warnings_of(["no warning here"]), [])


class AllOptionsExample(unittest.TestCase):
    """examples/all_options: every key of the meshDict, with complete examples of the features
    that are off by default"""
    DIR = os.path.join(ROOT, "examples", "all_options")

    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, cls.DIR)
        import make_meshdict
        cls.mk = make_meshdict

    def test_files_are_up_to_date(self):
        # rerun python examples/all_options/make_meshdict.py after changing the schema
        for name, text in self.mk.files().items():
            with open(os.path.join(self.DIR, name), encoding="utf-8") as f:
                self.assertEqual(f.read(), text, name)

    def test_every_key_is_written(self):
        from cutmesh.schema import meshdict_schema
        props = meshdict_schema("en")["properties"]
        for name in ("meshDict.json", "meshDict.en.json"):
            with open(os.path.join(self.DIR, name), encoding="utf-8") as f:
                md = json.load(f)
            self.assertEqual([k for k in md if not k.startswith("//")], list(props), name)
        ex = dict(self.mk.EXAMPLES)

        def keys(v):
            out = set()
            for x in (v if isinstance(v, list) else [v]):
                out |= set(x) if isinstance(x, dict) else set()
            return out

        def sub(p):
            for alt in p.get("anyOf", []) + p.get("oneOf", []) + [p]:
                if "properties" in alt:
                    return set(alt["properties"])
                if "properties" in alt.get("items", {}):
                    return set(alt["items"]["properties"])
            return set()
        for key, v in ex.items():
            want = sub(props[key])
            got = keys(v) | keys(self.mk.EXAMPLES_2.get(key, {}))
            with self.subTest(key=key):
                self.assertEqual(want - got, set())          # every sub-key in an example

    def test_meshes_and_examples_are_valid(self):
        from cutmesh.config import validate_config
        from cutmesh.mesher import load_config
        with tempfile.TemporaryDirectory() as d:
            for name in ("meshDict.json", "model.stl"):
                with open(os.path.join(self.DIR, name), "rb") as f, open(os.path.join(d, name), "wb") as g:
                    g.write(f.read())
            for name in ("body.stl", "rotor2.stl", "block.stl"):      # the STLs the examples name
                write_stl_ascii(os.path.join(d, name), [("walls", box((0.7, 0.05, 0.05), (0.9, 0.15, 0.15)))])
            p = os.path.join(d, "meshDict.json")
            with open(p, encoding="utf-8") as f:
                base = json.load(f)
            out, err = io.StringIO(), io.StringIO()
            with redirect_stdout(out), redirect_stderr(err):
                rc = cli(["mesh", p, "--json"])
            rep = json.loads(out.getvalue())
            self.assertEqual(rc, 0, err.getvalue())
            self.assertEqual(rep["warnings"], [])
            self.assertGreater(rep["mesh"]["cells"], 1000)
            for exkey in [k for k in base if k.startswith("//") and (k.endswith(" (例)") or k.endswith(" (例 2)"))]:
                key = exkey[2:].rsplit(" (", 1)[0]
                md = {k: v for k, v in base.items() if not k.startswith("//")}
                md[key] = base[exkey]
                if key == "externalFlow":
                    md.pop("domain")
                with self.subTest(example=exkey):
                    q = os.path.join(d, "x.json")
                    with open(q, "w", encoding="utf-8") as f:
                        json.dump(md, f)
                    warns = []
                    validate_config(load_config(q), warns.append)
                    self.assertEqual(warns, [])


if __name__ == "__main__":
    unittest.main()
