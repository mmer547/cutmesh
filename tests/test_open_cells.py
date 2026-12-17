"""Open cells (#118): cells whose faces do not close them are found by quality.check (per
cell, the closedness and the edges without a partner), warned of (mesh.openCells), listed
in checks.openCells and break meshQuality; the layers no longer leave them where walls
touch along an edge (a boundary edge of four faces).

python -m unittest discover -s tests
"""
import os
import sys
import unittest

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

from cutmesh import quality, report                                   # noqa: E402
from cutmesh.layers import add_layers                                 # noqa: E402
from cutmesh.mesher import (MeshQualityError, drop_degenerate_faces, open_cell_check,   # noqa: E402
                            quality_report)


def hex_mesh(keep):
    """the hexahedra keep[i, j, k] of a grid of unit cells, all boundary faces on one wall"""
    nx, ny, nz = keep.shape

    def pid(i, j, k):
        return (i * (ny + 1) + j) * (nz + 1) + k

    cells = {c: n for n, c in enumerate(zip(*np.nonzero(keep)))}
    faces = {}
    for (i, j, k), c in cells.items():
        for q in (((i, j, k), (i, j, k + 1), (i, j + 1, k + 1), (i, j + 1, k)),
                  ((i + 1, j, k), (i + 1, j + 1, k), (i + 1, j + 1, k + 1), (i + 1, j, k + 1)),
                  ((i, j, k), (i + 1, j, k), (i + 1, j, k + 1), (i, j, k + 1)),
                  ((i, j + 1, k), (i, j + 1, k + 1), (i + 1, j + 1, k + 1), (i + 1, j + 1, k)),
                  ((i, j, k), (i, j + 1, k), (i + 1, j + 1, k), (i + 1, j, k)),
                  ((i, j, k + 1), (i + 1, j, k + 1), (i + 1, j + 1, k + 1), (i, j + 1, k + 1))):
            faces.setdefault(frozenset(q), []).append((int(c), [pid(*p) for p in q]))
    inner = sorted((min(v)[0], max(v)[0], min(v)[1]) for v in faces.values() if len(v) == 2)
    bnd = sorted((v[0][0], v[0][1]) for v in faces.values() if len(v) == 1)
    used = sorted({p for t in inner for p in t[2]} | {p for t in bnd for p in t[1]})
    ren = {p: n for n, p in enumerate(used)}
    P = np.array([[p // (nz + 1) // (ny + 1), p // (nz + 1) % (ny + 1), p % (nz + 1)] for p in used], float)
    fl = [t[2] for t in inner] + [t[1] for t in bnd]
    return {"points": P, "faces": (np.array([len(f) for f in fl], np.int64),
                                   np.array([ren[p] for f in fl for p in f], np.int64)),
            "owner": np.array([t[0] for t in inner] + [t[0] for t in bnd], np.int64),
            "neighbour": np.array([t[1] for t in inner], np.int64),
            "patches": [{"name": "walls", "type": "wall", "startFace": len(inner), "nFaces": len(bnd)}],
            "cell_zones": {}, "face_zones": {}}


def check(M):
    return quality.check(np.asarray(M["points"]), M["faces"], np.asarray(M["owner"]), np.asarray(M["neighbour"]),
                         log=None)


def pinch():
    """two blocks of 2 x 2 x 2 cells touching along a line (the boundary edges there have
    four faces)"""
    keep = np.zeros((4, 4, 2), bool)
    keep[:2, :2] = True
    keep[2:, 2:] = True
    return hex_mesh(keep)


class Layers(unittest.TestCase):
    def test_walls_touching_along_an_edge(self):
        # minNormalCos -1 extrudes every point, also at the line where the blocks touch:
        # there the side faces of the layers paired the wrong faces and left cells open
        M = pinch()
        self.assertEqual(check(M)["nOpenCells"], 0)
        msgs = []
        L = add_layers(M, {"nLayers": 2, "minNormalCos": -1}, log=msgs.append)
        self.assertTrue(any("2 boundary edges of more than two faces" in m and "3 wall points" in m for m in msgs),
                        msgs)
        q = check(L)
        self.assertEqual(q["nOpenCells"], 0)
        self.assertLess(q["maxClosedness"], 1e-12)
        self.assertEqual(q["openCellEdges"], 0)
        self.assertEqual(q["nNegVol"], 0)
        self.assertEqual(len(L["owner"]) - len(L["neighbour"]), len(M["owner"]) - len(M["neighbour"]))


class DegenerateFaces(unittest.TestCase):
    def test_face_folded_onto_a_line(self):
        # cell 0 of 2 x 2 x 1 cells with a point m on its edge a - b in the -x face, and a
        # face (a, b, m) folded onto that line: the cell is closed with it.  Dropped, the
        # edge a - b of the -y face had no partner (#118); m goes into that face now
        M = hex_mesh(np.ones((2, 2, 1), bool))
        P0 = M["points"]
        a, b = (int(np.flatnonzero((P0 == x).all(1))[0]) for x in ([0, 0, 0], [0, 0, 1]))
        P = np.vstack([P0, [[0, 0, 0.5]]])
        m = len(P) - 1
        n, v = M["faces"]
        st = np.concatenate([[0], np.cumsum(n)])
        F = [v[st[f]:st[f + 1]].tolist() for f in range(len(n))]
        nI = len(M["neighbour"])
        fx = next(f for f in range(nI, len(F)) if M["owner"][f] == 0 and set(F[f]) >= {a, b}
                  and np.all(P[F[f], 0] == 0))
        i = next(k for k in range(4) if {F[fx][k], F[fx][(k + 1) % 4]} == {a, b})
        F[fx].insert(i + 1, m)
        tri = [a, b, m] if F[fx][i] == a else [b, a, m]
        F.append(tri)
        nn = np.array([len(f) for f in F]); vv = np.array([x for f in F for x in f])
        owner = np.append(M["owner"], 0)
        patches = [dict(M["patches"][0], nFaces=M["patches"][0]["nFaces"] + 1)]
        q = check(dict(M, points=P, faces=(nn, vv), owner=owner))
        self.assertEqual((q["nOpenCells"], q["openCellEdges"]), (0, 0))
        nn2, vv2, own2, nei2, p2, nd, nw = drop_degenerate_faces(P, nn, vv, owner, M["neighbour"], patches, 1e-9)
        self.assertEqual((nd, nw), (1, 0))
        self.assertEqual(p2[0]["nFaces"], M["patches"][0]["nFaces"])
        self.assertEqual(int(nn2.sum()), int(nn.sum()) - 3 + 1)
        q = check(dict(M, points=P, faces=(nn2, vv2), owner=own2, neighbour=nei2))
        self.assertEqual((q["nOpenCells"], q["openCellEdges"]), (0, 0))
        self.assertLess(q["maxClosedness"], 1e-12)


class Detection(unittest.TestCase):
    def setUp(self):
        keep = np.ones((2, 2, 1), bool)
        self.M = hex_mesh(keep)

    def test_closed(self):
        q = check(self.M)
        self.assertEqual(q["nOpenCells"], 0)
        rep = open_cell_check(q, log=lambda s: self.fail(s))
        self.assertEqual((rep["count"], rep["items"]), (0, []))

    def test_face_missing(self):
        # a boundary face left out: the cell is open (closedness 1 / 5, the face missing over
        # the five left) and the four edges of that face have no partner
        M = self.M
        n, v = M["faces"]
        nI = len(M["neighbour"])
        st = np.concatenate([[0], np.cumsum(n)])
        f = nI + 2
        c = int(M["owner"][f])
        M = dict(M, faces=(np.delete(n, f), np.delete(v, np.arange(st[f], st[f + 1]))),
                 owner=np.delete(M["owner"], f))
        q = check(M)
        self.assertEqual(q["nOpenCells"], 1)
        msgs = []
        rep = open_cell_check(q, log=msgs.append)
        self.assertEqual((rep["count"], rep["geometric"], rep["topological"]), (1, 1, 0))
        it = rep["items"][0]
        self.assertEqual((it["cell"], it["openEdges"]), (c, 4))
        self.assertAlmostEqual(it["closedness"], 1 / 5, places=12)
        np.testing.assert_allclose(it["at"], q["_C"][c], atol=1e-6)
        (w,) = msgs
        self.assertEqual(report.classify(w)[0], "mesh.openCells")
        self.assertIn("1 with closedness over 1e-06", w)

    def test_edge_not_shared(self):
        # a point added on an edge of one face only (the faces close the cell, but the
        # edge has no partner in it): topologically open
        M = self.M
        P = np.vstack([M["points"], [[0.0, 0.0, 0.5]]])
        n, v = M["faces"]
        st = np.concatenate([[0], np.cumsum(n)])
        a, b = (int(np.flatnonzero((M["points"] == x).all(1))[0]) for x in ([0, 0, 0], [0, 0, 1]))
        new_n, new_v, done = [], [], False
        for f in range(len(n)):
            fv = v[st[f]:st[f + 1]].tolist()
            for i in range(len(fv)):
                if not done and fv[i] == a and fv[(i + 1) % len(fv)] == b:
                    fv.insert(i + 1, len(P) - 1)
                    done = True
                    break
            new_n.append(len(fv)); new_v += fv
        self.assertTrue(done)
        M = dict(M, points=P, faces=(np.array(new_n), np.array(new_v)))
        q = check(M)
        self.assertEqual(q["nOpenCells"], 1)
        rep = open_cell_check(q, log=lambda s: None)
        self.assertEqual((rep["geometric"], rep["topological"]), (0, 1))
        self.assertEqual(rep["items"][0]["openEdges"], 3)
        # no breach of meshQuality (the faces close the cell)
        R = dict(M, quality=q)
        self.assertTrue(quality_report({"meshQuality": {"onViolation": "error"}}, R, log=lambda s: None)["passed"])

    def test_breaks_mesh_quality(self):
        M = self.M
        n, v = M["faces"]
        nI = len(M["neighbour"])
        M = dict(M, faces=(n[:-1], v[:-int(n[-1])]), owner=M["owner"][:-1])
        R = dict(M, quality=check(M))
        msgs = []
        rep = quality_report({"meshQuality": {"maxNonOrtho": 70}}, R, log=msgs.append)
        self.assertFalse(rep["passed"])
        self.assertEqual(rep["nOpenCells"], 1)
        self.assertTrue(any(report.classify(m)[0] == "quality.criteria" for m in msgs))
        with self.assertRaises(MeshQualityError):
            quality_report({"meshQuality": {"onViolation": "error"}}, R, log=lambda s: None)
        self.assertGreater(nI, 0)


if __name__ == "__main__":
    unittest.main()
