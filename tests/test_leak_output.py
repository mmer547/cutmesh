"""v2.1.0: checkLeaks "error" (exit code 2 after writing the mesh), the leak lines in
CASE/cutmesh_leaks.vtk, the faces failing the tet test in the JSON report, and the hints of
missing files."""
import io
import json
import os
import sys
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.dirname(__file__))

from cutmesh import quality, report                          # noqa: E402
from cutmesh.__main__ import main as cli                     # noqa: E402
from test_thin_gaps import voxel_stl                         # noqa: E402


def read_vtk_lines(path):
    """the line segments [n, 2, 3] of a legacy VTK file written by cutmesh"""
    with open(path) as f:
        words = f.read().split()
    i = words.index("POINTS")
    n = int(words[i + 1])
    P = np.array(words[i + 3:i + 3 + 3 * n], float).reshape(-1, 3)
    j = words.index("LINES")
    m = int(words[j + 1])
    L = np.array(words[j + 3:j + 3 + 3 * m], int).reshape(-1, 3)
    assert (L[:, 0] == 2).all()
    return np.stack([P[L[:, 1]], P[L[:, 2]]], axis=1)


class Leaks(unittest.TestCase):
    """a plate thinner than the cells, kept from vanishing by nothing (fillThinWalls 0): the
    fluid on its two sides is joined"""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.d = cls.tmp.name
        G = np.ones((60, 120, 90), bool)
        G[:, 41:47, 0:60] = False
        voxel_stl(os.path.join(cls.d, "w.stl"), G, 0.0005)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def meshdict(self, name, **kw):
        md = {"domain": "w.stl", "baseCellSize": 0.01, "surfaceRefinement": {"default": 0}, "featureLevel": 0,
              "fillThinWalls": 0, "case": "case_" + name[:-5]}
        md.update(kw)
        p = os.path.join(self.d, name)
        with open(p, "w") as f:
            json.dump(md, f)
        return p, os.path.join(self.d, md["case"])

    def run_cli(self, *args):
        out, err = io.StringIO(), io.StringIO()
        with redirect_stdout(out), redirect_stderr(err):
            rc = cli(list(args) + ["--json"])
        rep = json.loads(out.getvalue())
        self.assertEqual(rep["exitCode"], rc)
        return rc, rep, err.getvalue()

    def check_vtk(self, case, leak):
        self.assertEqual(leak["file"], "cutmesh_leaks.vtk")
        S = read_vtk_lines(os.path.join(case, leak["file"]))
        self.assertEqual(len(S), leak["lines"])
        # the lines are the reported ones: their midpoints are the positions given
        mid = 0.5 * (S[:, 0] + S[:, 1])
        for x in leak["at"]:
            self.assertLess(np.min(np.linalg.norm(mid - np.asarray(x), axis=1)), 1e-8)
        # each line crosses the plate (y from 0.0205 to 0.0235)
        lo, hi = np.minimum(S[:, 0, 1], S[:, 1, 1]), np.maximum(S[:, 0, 1], S[:, 1, 1])
        self.assertTrue(np.all((lo < 0.0235) & (hi > 0.0205)))

    def test_error_stops_with_exit_2(self):
        p, case = self.meshdict("m_error.json", checkLeaks="error")
        rc, rep, err = self.run_cli("mesh", p)
        self.assertEqual(rc, 2, err)
        self.assertEqual(rep["status"], "error")
        self.assertEqual([e["code"] for e in rep["errors"]], ["leak.throughWall"])
        self.assertEqual(rep["errors"][0]["path"], "checkLeaks")
        self.assertIn("leak.throughWall", [w["code"] for w in rep["warnings"]])
        leak = rep["checks"]["leak"]
        self.assertGreater(leak["lines"], 0)
        # the mesh and the report are written for inspection
        self.assertTrue(os.path.isfile(os.path.join(case, "constant", "polyMesh", "owner")))
        with open(os.path.join(case, report.REPORT_FILE)) as f:
            self.assertEqual(json.load(f)["exitCode"], 2)
        self.check_vtk(case, leak)

        # cutmesh check finds the same lines and writes them again
        os.remove(os.path.join(case, leak["file"]))
        rc, rep2, err = self.run_cli("check", p)
        self.assertEqual(rc, 2, err)
        self.assertEqual(rep2["checks"]["leak"]["lines"], leak["lines"])
        self.check_vtk(case, rep2["checks"]["leak"])

    def test_true_warns_and_writes_the_lines(self):
        p, case = self.meshdict("m_warn.json")
        rc, rep, err = self.run_cli("mesh", p)
        self.assertEqual(rc, 0, err)
        self.assertEqual(rep["status"], "warn")
        self.check_vtk(case, rep["checks"]["leak"])

        # the walls kept (fillThinWalls): no leak, the old file removed
        p, case = self.meshdict("m_warn.json", fillThinWalls=3)
        rc, rep, err = self.run_cli("mesh", p)
        self.assertEqual(rc, 0, err)
        self.assertEqual(rep["checks"]["leak"]["lines"], 0)
        self.assertIsNone(rep["checks"]["leak"]["file"])
        self.assertFalse(os.path.exists(os.path.join(case, "cutmesh_leaks.vtk")))

    def test_a_file_of_the_user_is_kept(self):
        from cutmesh.mesher import write_leak_lines
        quiet = lambda s: None                     # noqa: E731
        line = np.array([[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]])
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "cutmesh_leaks.vtk")
            mine = b"# vtk DataFile Version 3.0\nmy own lines\nASCII\nDATASET POLYDATA\nPOINTS 0 double\n"
            with open(p, "wb") as f:
                f.write(mine)
            # without lines: nothing of the user's is removed
            self.assertIsNone(write_leak_lines(d, None, log=quiet))
            self.assertTrue(os.path.exists(p))
            # with lines: the user's file stays as it was, the lines go to the next free name
            name = write_leak_lines(d, line, log=quiet)
            self.assertEqual(name, "cutmesh_leaks_1.vtk")
            with open(p, "rb") as f:
                self.assertEqual(f.read(), mine)
            np.testing.assert_array_equal(read_vtk_lines(os.path.join(d, name)), line)
            # again: the file cutmesh wrote is written over, no new name
            self.assertEqual(write_leak_lines(d, np.concatenate([line, line]), log=quiet), name)
            self.assertEqual(len(read_vtk_lines(os.path.join(d, name))), 2)
            # no lines any more: cutmesh's file is removed, the user's kept
            self.assertIsNone(write_leak_lines(d, None, log=quiet))
            self.assertEqual(sorted(os.listdir(d)), ["cutmesh_leaks.vtk"])
            with open(p, "rb") as f:
                self.assertEqual(f.read(), mine)

    def test_invalid_value(self):
        p, _ = self.meshdict("m_bad.json", checkLeaks="stop")
        rc, rep, err = self.run_cli("validate", p)
        self.assertEqual(rc, 1)
        self.assertEqual([(e["code"], e["path"]) for e in rep["errors"]], [("meshDict.invalid", "checkLeaks")])
        self.assertIn('"error"', rep["errors"][0]["message"])


class BadTets(unittest.TestCase):
    """a prism on a C-shaped section: the centre of its two C faces lies outside them, so
    some triangles from an edge to the face centre turn over"""

    def prism(self):
        poly = np.array([[0, 0], [3, 0], [3, 1], [1, 1], [1, 2], [3, 2], [3, 3], [0, 3]], float)
        n = len(poly)
        P = np.vstack([np.column_stack([poly, np.zeros(n)]), np.column_stack([poly, np.ones(n)])])
        faces = [list(range(n))[::-1], [n + i for i in range(n)]]
        faces += [[i, (i + 1) % n, n + (i + 1) % n, n + i] for i in range(n)]
        return P, faces, np.zeros(len(faces), np.int64), np.zeros(0, np.int64)

    def test_faces_rust_and_numpy(self):
        P, faces, own, nei = self.prism()
        q = quality.check(P, faces, own, nei, log=None)
        f, s, w = q["_badTet"]
        self.assertEqual(q["nBadTetDecomp"], int(np.sum(s == 1) + np.sum(s == 2) + 2 * np.sum(s == 3)))
        self.assertEqual(list(f), [0, 1, 4, 5, 6])     # the two C faces and the three walls inside the C
        self.assertTrue(np.all(w >= 0))
        self.assertEqual(len(q["badTetDecompAt"]), 5)
        core = quality._core

        class NoKernel:
            def __getattr__(self, k):
                if k in ("bad_tet_faces", "quality_metrics"):
                    raise AttributeError(k)
                return getattr(core, k)
        quality._core = NoKernel()
        try:
            q0 = quality.check(P, faces, own, nei, log=None)
        finally:
            quality._core = core
        self.assertEqual(q0["nBadTetDecomp"], q["nBadTetDecomp"])
        for a, b in zip(q0["_badTet"], q["_badTet"]):
            np.testing.assert_array_equal(a, b)
        self.assertEqual(q0["badTetDecompAt"], q["badTetDecompAt"])

    def test_report_by_patch(self):
        P, faces, own, nei = self.prism()
        q = quality.check(P, faces, own, nei, log=None)
        R = {"points": P, "faces": faces, "owner": own, "neighbour": nei, "quality": q,
             "patches": [{"name": "ends", "type": "wall", "startFace": 0, "nFaces": 2},
                         {"name": "sides", "type": "wall", "startFace": 2, "nFaces": 8}]}
        out = report.quality_of(R)
        self.assertEqual(out["badTetDecompWhere"], {"ends": 2, "sides": 3})
        self.assertEqual(out["nBadTetDecomp"], 5)
        json.dumps(report._finite(out))

    def test_none_on_a_cube(self):
        P = np.array([[x, y, z] for z in (0, 1) for y in (0, 1) for x in (0, 1)], float)
        faces = [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]]
        own, nei = np.zeros(6, np.int64), np.zeros(0, np.int64)
        q = quality.check(P, faces, own, nei, log=None)
        self.assertEqual((q["nBadTetDecomp"], q["badTetDecompAt"]), (0, []))
        out = report.quality_of({"points": P, "faces": faces, "owner": own, "neighbour": nei, "quality": q,
                                 "patches": [{"name": "w", "startFace": 0, "nFaces": 6}]})
        self.assertNotIn("badTetDecompWhere", out)


class Hints(unittest.TestCase):
    def run_cli(self, *args):
        out, err = io.StringIO(), io.StringIO()
        with redirect_stdout(out), redirect_stderr(err):
            rc = cli(list(args) + ["--json"])
        return rc, json.loads(out.getvalue())

    def test_missing_files(self):
        with tempfile.TemporaryDirectory() as d:
            rc, rep = self.run_cli("mesh", os.path.join(d, "none.json"))
            self.assertEqual((rc, rep["errors"][0]["code"]), (1, "file.notFound"))
            self.assertIn("current directory", rep["errors"][0]["hint"])
            self.assertNotIn("meshDict's folder", rep["errors"][0]["hint"])

            rc, rep = self.run_cli("check", "-case", os.path.join(d, "nocase"))
            self.assertEqual((rc, rep["errors"][0]["code"]), (1, "file.notFound"))
            self.assertIn("-case DIR is read from the current directory", rep["errors"][0]["hint"])

            p = os.path.join(d, "m.json")
            with open(p, "w") as f:
                json.dump({"domain": "none.stl", "baseCellSize": 0.1}, f)
            rc, rep = self.run_cli("validate", p)
            self.assertEqual(rc, 1)
            e = rep["errors"][0]
            self.assertEqual((e["code"], e["path"]), ("meshDict.invalid", "domain"))
            self.assertIn("read from the meshDict's folder", e["hint"])


if __name__ == "__main__":
    unittest.main()
