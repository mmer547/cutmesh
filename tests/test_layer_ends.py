"""Where the layers end or are thinned (v2.14.0): layers cut below their target (in a narrow
gap, at bad cells) beside a cell outside them many times their volume, and points that are the
only extruded point of a layer face (spikes), get no layers (addLayers.minVolumeRatio,
minEndThickness).  In the DrivAer mesh of #158 such cells, with volume ratios of 0.01 to the
cell outside, were where simpleFoam diverged.

python -m unittest discover -s tests
"""
import json
import os
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

from cutmesh import layers, quality                           # noqa: E402
from cutmesh.geometry import write_stl_ascii                  # noqa: E402
from cutmesh.layers import add_layers                         # noqa: E402
from cutmesh.mesher import generate, load_config              # noqa: E402


def wedge(H, W=0.3):
    """a prism: the triangle (0, 0), (1, 0), (1, H) in x-z, from y = 0 to W (the walls), and
    its two ends"""
    A, B, C = np.array([0, 0.0]), np.array([1, 0.0]), np.array([1, H])

    def P(q, y):
        return [q[0], y, q[1]]
    sides = []
    for p, q in ((A, B), (B, C), (C, A)):
        sides += [[P(p, 0), P(q, 0), P(q, W)], [P(p, 0), P(q, W), P(p, W)]]
    ends = [[P(A, 0), P(C, 0), P(B, 0)], [P(A, W), P(B, W), P(C, W)]]
    return np.array(sides, float), np.array(ends, float)


def outer_ratios(L):
    """volume of the outermost layer cell over that of the cell outside it (or the inverse,
    the smaller over the larger), per layer face"""
    st = L["layer_stats"][0]
    P = np.asarray(L["points"])
    own, nei = np.asarray(L["owner"]), np.asarray(L["neighbour"])
    Cf, Sf = quality.face_geometry(P, quality.FlatFaces(L["faces"]))[:2]
    nC = int(max(own.max(), nei.max())) + 1
    V = quality.cell_geometry(nC, own, nei, Cf, Sf)[1]
    o, la = np.asarray(st["_outer"]), np.asarray(st["_last"])
    return np.minimum(V[o], V[la]) / np.maximum(V[o], V[la])


class LayerEnds(unittest.TestCase):
    _mesh = None

    @classmethod
    def mesh(cls):
        # the walls meet at an angle of 14 deg: near the edge the layers of the two walls are
        # cut to the gap between them, and some are thin beside a cell many times their volume
        if cls._mesh is None:
            with tempfile.TemporaryDirectory() as d:
                S, E = wedge(0.25)
                write_stl_ascii(os.path.join(d, "w.stl"), [("walls", S), ("ends", E)])
                with open(os.path.join(d, "m.json"), "w") as f:
                    json.dump({"domain": "w.stl", "baseCellSize": 0.05, "surfaceRefinement": {"default": 1},
                               "featureLevel": 0, "patchTypes": {"ends": "patch"}}, f)
                cls._mesh = generate(load_config(os.path.join(d, "m.json")), log=lambda s: None)
        return cls._mesh

    def test_thin_layers_beside_large_cells(self):
        R = self.mesh()
        off = add_layers(R, {"patches": ["walls"], "minVolumeRatio": 0, "minEndThickness": 0}, log=lambda s: None)
        self.assertLess(outer_ratios(off).min(), 0.05)
        msgs = []
        on = add_layers(R, {"patches": ["walls"]}, log=msgs.append)
        self.assertGreaterEqual(outer_ratios(on).min(), 0.05)
        self.assertTrue(any("layers too thin beside the cell outside them" in m for m in msgs))
        self.assertTrue(any(m.startswith("addLayers: no layers at wall points: ") and "(minVolumeRatio)" in m for m in msgs))
        q = quality.check(on["points"], on["faces"], on["owner"], on["neighbour"], log=lambda s: None)
        self.assertEqual((q["nNegVol"], q["nBadPyramids"]), (0, 0))
        # only the points there lose their layers
        T = on["layer_thickness"]["T"]
        self.assertGreater((T > 0).mean(), 0.99)

    def test_no_thin_spikes(self):
        # no layer face has one point extruded alone, cut below half its target
        R = self.mesh()
        L = add_layers(R, {"patches": ["walls"]}, log=lambda s: None)
        lt = L["layer_thickness"]
        W, T, Tt = np.asarray(lt["points"]), np.asarray(lt["T"]), np.asarray(lt["T_target"])
        Tp = np.full(len(R["points"]), np.nan)
        Tp[W] = T
        Tq = np.full(len(R["points"]), np.nan)
        Tq[W] = Tt
        nn, vv = (np.asarray(a, np.int64) for a in R["faces"])
        ptr = np.concatenate([[0], np.cumsum(nn)])
        (p,) = [p for p in R["patches"] if p["name"] == "walls"]
        for f in range(p["startFace"], p["startFace"] + p["nFaces"]):
            v = vv[ptr[f]:ptr[f + 1]]
            e = Tp[v] > 0
            if e.sum() == 1:
                self.assertGreaterEqual(Tp[v][e][0], 0.5 * Tq[v][e][0] - 1e-12)


def columns(L, N):
    """per layer face the number of its layer cells (cell numbers from the outermost, _last)"""
    la = np.asarray(L["layer_stats"][0]["_last"])
    nC = int(max(np.asarray(L["owner"]).max(), np.asarray(L["neighbour"]).max())) + 1
    return np.diff(np.append(la, nC))


class MergedEnds(unittest.TestCase):
    """v2.18.0: where the layers end, the nLayers thin wedges of a face become one cell"""

    def quality(self, L):
        return quality.check(np.asarray(L["points"]), quality.FlatFaces(L["faces"]), np.asarray(L["owner"]),
                             np.asarray(L["neighbour"]), log=lambda s: None)

    def test_one_cell_at_the_ends(self):
        R = LayerEnds.mesh()
        spec = {"patches": ["walls"], "nLayers": 4}
        on = add_layers(R, spec, log=lambda s: None)
        with mock.patch.object(layers, "_ends_to_merge", lambda *a, **k: np.zeros(len(a[7]), bool)):
            off = add_layers(R, spec, log=lambda s: None)
        # the same layers: thickness, points and coverage
        np.testing.assert_array_equal(on["layer_thickness"]["T"], off["layer_thickness"]["T"])
        np.testing.assert_array_equal(on["points"], off["points"])
        c1, c0 = columns(on, 4), columns(off, 4)
        self.assertEqual(set(c0.tolist()), {4})
        self.assertEqual(set(c1.tolist()), {1, 4})
        # one cell only at faces with a point without layers
        T, W = on["layer_thickness"]["T"], on["layer_thickness"]["points"]
        zero = np.zeros(len(R["points"]), bool)
        zero[W[T <= 0]] = True
        n, v = R["faces"]
        ptr = np.concatenate([[0], np.cumsum(n)])
        walls = next(p for p in R["patches"] if p["name"] == "walls")
        part = []
        for f in range(walls["startFace"], walls["startFace"] + walls["nFaces"]):
            z = zero[v[ptr[f]:ptr[f + 1]]]
            if not z.all():
                part.append(bool(z.any()))
        part = np.array(part)
        self.assertEqual(len(part), len(c1))
        self.assertFalse((c1[~part] == 1).any())
        # (the others would be over the limits as one cell, near the edge where the walls meet)
        self.assertGreater((c1[part] == 1).mean(), 0.5)
        # the same fluid, a valid mesh
        q1, q0 = self.quality(on), self.quality(off)
        self.assertEqual((q1["nNegVol"], q1["nOpenCells"], q1["nBadPyramids"]), (0, 0, 0))
        self.assertAlmostEqual(q1["totalVol"], q0["totalVol"], places=12)
        self.assertLessEqual(q1["nSkew4"], q0["nSkew4"])
        self.assertEqual(q0["nCells"] - q1["nCells"], 3 * int((c1 == 1).sum()))
        self.assertEqual(on["layer_stats"][0]["layerCells"], int(c1.sum()))

    def test_single_layer(self):
        # one layer: nothing to merge
        R = LayerEnds.mesh()
        lines = []
        L = add_layers(R, {"patches": ["walls"], "nLayers": 1}, log=lines.append)
        self.assertEqual(set(columns(L, 1).tolist()), {1})
        self.assertFalse(any("made one cell each" in s for s in lines))


if __name__ == "__main__":
    unittest.main()
