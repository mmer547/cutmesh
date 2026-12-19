"""decompose (v1.5.0): the mesh written as a decomposed case.  Each cell in one part, the
parts of equal size, the processor patches in pairs (the same faces in the same order,
reversed on one side), the addressing leading back to the whole mesh, the zones split;
with regions each region cut evenly; the processor directories of an older run removed,
those with results kept (and no decomposed mesh written over them).

python -m unittest discover -s tests
"""
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

from cutmesh import decompose as dcm                              # noqa: E402
from cutmesh.config import ConfigError                            # noqa: E402
from cutmesh.geometry import write_stl_ascii                      # noqa: E402
from cutmesh.mesher import run                                    # noqa: E402
from cutmesh.quality import FlatFaces                             # noqa: E402
from cutmesh.readfoam import read_mesh                            # noqa: E402


def box_tris(lo, hi):
    x0, y0, z0 = lo; x1, y1, z1 = hi
    V = np.array([[x0, y0, z0], [x1, y0, z0], [x1, y1, z0], [x0, y1, z0],
                  [x0, y0, z1], [x1, y0, z1], [x1, y1, z1], [x0, y1, z1]], float)
    F = [(0, 2, 1), (0, 3, 2), (4, 5, 6), (4, 6, 7), (0, 1, 5), (0, 5, 4),
         (1, 2, 6), (1, 6, 5), (2, 3, 7), (2, 7, 6), (3, 0, 4), (3, 4, 7)]
    return V[np.array(F)]


def write_case(d, **md):
    """a duct 1.4 x 0.4 x 0.4 with a heater block (a region) and a sphere-ish obstacle"""
    write_stl_ascii(os.path.join(d, "duct.stl"), [("walls", box_tris([0, 0, 0], [1.4, 0.4, 0.4]))])
    with open(os.path.join(d, "m.json"), "w") as f:
        json.dump(dict({"domain": "duct.stl", "baseCellSize": 0.05, "fillThinGaps": 0, "fillThinWalls": 0,
                        "case": "case",
                        "regions": [{"name": "heater", "box": {"min": [0.32, 0.12, 0.13], "max": [0.58, 0.29, 0.27]},
                                     "surfaceLevel": 1}]}, **md), f)
    return os.path.join(d, "m.json")


class Hilbert(unittest.TestCase):
    def test_curve_visits_neighbours(self):
        # on an 8 x 8 x 8 grid the curve visits each point once, each step to a neighbour
        g = np.stack(np.meshgrid(*[np.arange(8)] * 3, indexing="ij"), -1).reshape(-1, 3).astype(float)
        k = dcm.hilbert_keys(g, bits=3)
        self.assertEqual(len(np.unique(k)), 512)
        P = g[np.argsort(k)]
        self.assertTrue(np.all(np.abs(np.diff(P, axis=0)).sum(1) == 1))


class SmallGroups(unittest.TestCase):
    def test_group_smaller_than_the_parts(self):
        # a region of fewer cells than processors: its cells somewhere, every cell in a part
        C = np.random.default_rng(1).random((100, 3))
        for method in ("rcb", "hilbert"):
            for g in ([5], [5, 17], [5, 17, 40]):
                proc = dcm.partition(C, 4, [np.array(g)], method)
                self.assertTrue(np.all((proc >= 0) & (proc < 4)), (method, g))
                self.assertEqual(np.bincount(proc, minlength=4).sum(), 100)

    def test_no_empty_part(self):
        # every group smaller than the parts (two regions of 2 cells and one of 1 on 4
        # processors): still no processor without cells
        C = np.random.default_rng(2).random((5, 3))
        for method in ("rcb", "hilbert"):
            proc = dcm.partition(C, 4, [np.array([0, 1]), np.array([2, 3]), np.array([4])], method)
            self.assertTrue(np.all(np.bincount(proc, minlength=4) >= 1), (method, proc))

    def test_tiny_region_in_a_mesh(self):
        # a case with a region of one cell, decomposed on 4 processors and written
        with tempfile.TemporaryDirectory() as d:
            md = write_case(d, decompose={"n": 4}, baseCellSize=0.1)
            m = json.loads(Path(md).read_text())
            m["regions"][0]["box"] = {"min": [0.3, 0.1, 0.1], "max": [0.4, 0.2, 0.2]}
            m["regions"][0]["surfaceLevel"] = 0
            Path(md).write_text(json.dumps(m))
            run(md, check=False, log=lambda s: None)
            nz = len(read_mesh(os.path.join(d, "case"))["cell_zones"]["heater"])
            self.assertLess(nz, 4)
            parts = [read_mesh(os.path.join(d, "case", f"processor{p}")) for p in range(4)]
            self.assertTrue(all(len(pm["owner"]) for pm in parts))
            self.assertEqual(sum(len(pm["cell_zones"].get("heater", [])) for pm in parts), nz)


class Decomposed(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        d = cls.tmp.name
        cls.msgs = []
        cls.R = run(write_case(d, decompose={"n": 3}), check=False, log=cls.msgs.append)
        cls.case = os.path.join(d, "case")
        cls.whole = read_mesh(cls.case)
        cls.parts = [read_mesh(os.path.join(cls.case, f"processor{p}")) for p in range(3)]
        cls.addr = []
        for p in range(3):
            pm = os.path.join(cls.case, f"processor{p}", "constant", "polyMesh")
            cls.addr.append({k: _read_labels(os.path.join(pm, k)) for k in
                             ("cellProcAddressing", "faceProcAddressing", "pointProcAddressing",
                              "boundaryProcAddressing")})

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_cells_once_and_balanced(self):
        nC = int(max(self.whole["owner"].max(), self.whole["neighbour"].max())) + 1
        cells = np.concatenate([a["cellProcAddressing"] for a in self.addr])
        self.assertEqual(sorted(cells.tolist()), list(range(nC)))
        # each region (the heater and the rest) cut into parts of equal size
        cz = self.whole["cell_zones"]
        for name in ("heater", "fluid"):
            per = [len(m["cell_zones"][name]) for m in self.parts]
            self.assertLessEqual(max(per) - min(per), 1, (name, per))
            self.assertEqual(sum(per), len(cz[name]))
        self.assertTrue(any(m.startswith("decompose: 3 processors") and "regions balanced" in m
                            for m in self.msgs))
        self.assertTrue(os.path.isfile(os.path.join(self.case, "system", "decomposeParDict")))

    def test_faces_lead_back_to_the_whole_mesh(self):
        W = FlatFaces(self.whole["faces"])
        Pw = self.whole["points"]
        for m, a in zip(self.parts, self.addr):
            ff = FlatFaces(m["faces"])
            fa = a["faceProcAddressing"]
            self.assertEqual(len(fa), len(ff.n))
            g = np.abs(fa) - 1
            for i in range(len(ff.n)):
                loc = a["pointProcAddressing"][ff.v[ff.ptr[i]:ff.ptr[i + 1]]]
                glob = W.v[W.ptr[g[i]]:W.ptr[g[i] + 1]]
                want = glob if fa[i] > 0 else np.concatenate([glob[:1], glob[1:][::-1]])
                np.testing.assert_array_equal(loc, want)
            np.testing.assert_array_equal(m["points"], Pw[a["pointProcAddressing"]])
            # the owner of each face is the right cell (the neighbour's on the reversed side)
            cpa = a["cellProcAddressing"]
            go = np.where(fa > 0, self.whole["owner"][g], -1)
            rev = fa < 0
            go[rev] = self.whole["neighbour"][g[rev]]
            np.testing.assert_array_equal(cpa[m["owner"]], go)

    def test_processor_patches_pair_up(self):
        P = {}
        for p, m in enumerate(self.parts):
            ff = FlatFaces(m["faces"])
            for pt in m["patches"]:
                if pt["type"] != "processor":
                    continue
                q = int(pt["name"].split("to")[1])
                s, k = pt["startFace"], pt["nFaces"]
                fc = np.array([m["points"][ff.v[ff.ptr[i]:ff.ptr[i + 1]]].mean(0) for i in range(s, s + k)])
                P[(p, q)] = fc
        self.assertTrue(P)
        for (p, q), fc in P.items():
            np.testing.assert_allclose(fc, P[(q, p)], atol=1e-12)
        # physical patches on every part, in the order of the whole mesh, then the processor ones
        names = [pt["name"] for pt in self.whole["patches"]]
        for m, a in zip(self.parts, self.addr):
            self.assertEqual([pt["name"] for pt in m["patches"]][:len(names)], names)
            np.testing.assert_array_equal(a["boundaryProcAddressing"][:len(names)], np.arange(len(names)))
            self.assertTrue(np.all(a["boundaryProcAddressing"][len(names):] == -1))
        tot = {pt["name"]: 0 for pt in self.whole["patches"]}
        for m in self.parts:
            for pt in m["patches"][:len(names)]:
                tot[pt["name"]] += pt["nFaces"]
        self.assertEqual(tot, {pt["name"]: pt["nFaces"] for pt in self.whole["patches"]})

    def test_face_zones_split(self):
        fl, flip = self.whole["face_zones"]["heater_interface"]
        n = 0
        for m, a in zip(self.parts, self.addr):
            lf, lflip = m["face_zones"]["heater_interface"]
            fa = a["faceProcAddressing"][lf]
            g = np.abs(fa) - 1
            ref = dict(zip(fl.tolist(), np.asarray(flip, bool).tolist()))
            for gi, fai, li in zip(g.tolist(), fa.tolist(), np.asarray(lflip, bool).tolist()):
                self.assertEqual(li, ref[gi] ^ (fai < 0))      # the flip follows a reversed face
            n += len(lf)
        self.assertGreaterEqual(n, len(fl))                       # faces between parts on both sides


class OlderRuns(unittest.TestCase):
    def test_processor_dirs_tidied_or_kept(self):
        with tempfile.TemporaryDirectory() as d:
            md = write_case(d, decompose={"n": 4}, baseCellSize=0.1)
            run(md, check=False, log=lambda s: None)
            case = os.path.join(d, "case")
            self.assertEqual(len(dcm.processor_dirs(case)), 4)
            # fewer processors: the old ones go
            m = json.loads(Path(md).read_text())
            m["decompose"] = {"n": 2, "method": "hilbert"}
            Path(md).write_text(json.dumps(m))
            run(md, check=False, log=lambda s: None)
            self.assertEqual([i for i, _ in dcm.processor_dirs(case)], [0, 1])
            # results in a processor directory: not written over (before meshing), kept
            os.makedirs(os.path.join(case, "processor0", "100"))
            with self.assertRaises(ConfigError):
                run(md, check=False, log=lambda s: None)
            # without decompose: the mesh-only one cutmesh wrote goes, the one with results stays
            del m["decompose"]; Path(md).write_text(json.dumps(m))
            msgs = []
            run(md, check=False, log=msgs.append)
            self.assertEqual([i for i, _ in dcm.processor_dirs(case)], [0])
            self.assertTrue(any("WARNING: 1 processor directories" in s for s in msgs))

    def test_user_decompose_dict_kept(self):
        with tempfile.TemporaryDirectory() as d:
            md = write_case(d, decompose={"n": 2}, baseCellSize=0.1)
            p = os.path.join(d, "case", "system", "decomposeParDict")
            os.makedirs(os.path.dirname(p))
            with open(p, "w") as f:
                f.write("numberOfSubdomains 2;\nmethod hierarchical;\n")
            msgs = []
            run(md, check=False, log=msgs.append)
            self.assertIn("hierarchical", Path(p).read_text())
            self.assertTrue(any("decomposeParDict kept" in s for s in msgs))


def _read_labels(path):
    """a labelList file (binary or ASCII) as written by polymesh.write_label_list"""
    b = Path(path).read_bytes()
    body = b[b.index(b"// * *"):]
    body = body[body.index(b"\n") + 1:].lstrip()
    nl = body.index(b"\n")
    n = int(body[:nl])
    rest = body[nl + 1:]
    if b"format      binary" in b:
        if n == 0:
            return np.zeros(0, np.int64)
        lab = "<i8" if b"label=64" in b else "<i4"
        w = 8 if lab == "<i8" else 4
        return np.frombuffer(rest[1:1 + w * n], lab).astype(np.int64)
    return np.array(rest[rest.index(b"(") + 1:rest.index(b")")].split(), np.int64)


if __name__ == "__main__":
    unittest.main()
