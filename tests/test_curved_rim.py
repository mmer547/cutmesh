"""A curved wall meeting a flat face along a curved edge (a half sphere on a symmetry plane,
#172): the cut makes no wall faces between the edge and its chords and no dents beside the
vertices snapped onto it, and the layers reach the edge."""
import json
import os
import tempfile
import unittest

import numpy as np

from cutmesh import geometry as G
from cutmesh import layers, mesher, quality

R = 0.5


def half_sphere_box(m=96, k=24, w=1.0):
    """[(solid, triangles)] of the box |x|, |z| < w, 0 < y < w without the half sphere of
    radius R at the origin"""
    # the ring's directions: m around, and those of the box's corners
    ang = np.unique(np.round(np.concatenate([np.arange(m) * 2 * np.pi / m, np.pi / 4 + np.arange(4) * np.pi / 2]), 12))
    u = np.stack([np.cos(ang), np.zeros(len(ang)), np.sin(ang)], 1)
    n = len(ang)
    up = np.array([0.0, 1.0, 0.0])
    lat = np.arange(k + 1) * np.pi / 2 / k
    S = np.array([R * (np.cos(a) * u + np.sin(a) * up) for a in lat])
    S[-1] = R * up
    out = w * u / np.abs(u).max(1)[:, None]
    sph, sym, far = [], [], []
    for i in range(n):
        j = (i + 1) % n
        for a in range(k):
            sph.append([S[a, i], S[a + 1, i], S[a, j]])
            if a < k - 1:
                sph.append([S[a, j], S[a + 1, i], S[a + 1, j]])
        sym += [[S[0, i], S[0, j], out[i]], [out[i], S[0, j], out[j]]]
        far += [[out[i], out[j], out[i] + w * up], [out[i] + w * up, out[j], out[j] + w * up],
                [out[i] + w * up, out[j] + w * up, w * up]]
    return [("sphere", np.array(sph)), ("sym", np.array(sym)), ("far", np.array(far))]


class HalfSphere(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with tempfile.TemporaryDirectory() as d:
            G.write_stl_ascii(os.path.join(d, "s.stl"), half_sphere_box())
            cfg = {"domain": "s.stl", "case": "case", "baseCellSize": 0.125, "surfaceRefinement": {"sphere": 2},
                   "patchTypes": {"sym": "symmetry", "far": "patch"}}
            with open(os.path.join(d, "m.json"), "w") as f:
                json.dump(cfg, f)
            cls.log = []
            cls.mesh = mesher.generate(mesher.load_config(os.path.join(d, "m.json")), log=cls.log.append)

    def test_closed_input(self):
        s = G.Surface(half_sphere_box())
        self.assertEqual((s.repair["openEdges"], s.repair["nonManifoldEdges"], s.repair["inconsistentEdges"]), (0, 0, 0))

    def test_wall_faces_follow_the_sphere(self):
        m = self.mesh
        P, ff = m["points"], quality.FlatFaces(m["faces"])
        ptr = np.concatenate([[0], np.cumsum(ff.n)])
        p = next(p for p in m["patches"] if p["name"] == "sphere")
        self.assertGreater(p["nFaces"], 1000)
        worst = 1.0
        for f in range(p["startFace"], p["startFace"] + p["nFaces"]):
            X = P[ff.v[ptr[f]:ptr[f + 1]]]
            c = X.mean(0)
            a = np.cross(X - c, np.roll(X, -1, 0) - c).sum(0)
            worst = min(worst, -(a @ c) / np.linalg.norm(a) / np.linalg.norm(c))
            self.assertLess(np.abs(np.linalg.norm(X, axis=1) - R).max(), 0.002)
        self.assertGreater(worst, 0.95)

    def test_layers_reach_the_edge(self):
        self.assertFalse([s for s in self.log if "invalid wall slivers" in s])
        log = []
        layers.add_layers(self.mesh, {"patches": ["sphere"], "nLayers": 4, "finalLayerThickness": 0.3}, log=log.append)
        line = next(s for s in log if "wall points with full thickness" in s)
        self.assertIn("none 0.0%", line)


class ChordHook(unittest.TestCase):
    """make_chord_hook in Python and in Rust: the bend at a feature through the face, none
    beside a chord end that lies on the feature"""

    class Ctx:
        def __init__(self, P, phi):
            self.pos = [list(map(float, p)) for p in P]
            self.phi = phi

    def bends(self, seg, P, phi, a, b, poly):
        feat = G.FeatureSet(np.array(seg, float), L=1.0)
        out = []
        for rust in (True, False):
            if not rust:
                self.assertIsNotNone(feat._rs)
                near = feat.closest
                feat = G.FeatureSet(np.array(seg, float), L=1.0)
                feat._rs = None
                feat.closest = near
            out.append(mesher.make_chord_hook(feat)(self.Ctx(P, phi), poly, a, b))
        self.assertEqual(out[0] is None, out[1] is None)
        if out[0] is not None:
            np.testing.assert_allclose(out[0], out[1], atol=1e-12)
        return out[0]

    def test_bend(self):
        # the unit square, kept left of the chord x = 0.5; the feature pierces it at (0.7, 0.5)
        P = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0.5, 0, 0), (0.5, 1, 0)]
        x = self.bends([[(0.7, 0.5, -1), (0.7, 0.5, 1)]], P, [-1, 1, 1, -1, 0, 0], 4, 5, [0, 1, 2, 3])
        np.testing.assert_allclose(x, (0.7, 0.5, 0))

    def test_none_beside_an_end_on_the_feature(self):
        # vertex 1 lies on the feature and off the mean plane of the face: the feature
        # crosses that plane about 0.03 beside the vertex
        P = [(0, 0, 0), (0.5, 0, 0.1), (1, 1, 0), (0, 1, 0), (0.5, 1, 0)]
        seg = [[(0.5, 0, 0.1), (0.52, 0.12, -0.1)]]
        self.assertIsNone(self.bends(seg, P, [-1, 0, 1, -1, 0], 1, 4, [0, 1, 2, 3]))

    def test_another_feature_beside_an_end_on_one(self):
        P = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0.5, 0, 0), (0.5, 1, 0)]
        for x in ((0.7, 0.5, 0), (0.58, 0.04, 0)):           # also close to that end
            seg = [[(0.5, 0, 0), (0.5, 0, 1)], [(x[0], x[1], -1), (x[0], x[1], 1)]]
            np.testing.assert_allclose(self.bends(seg, P, [-1, 1, 1, -1, 0, 0], 4, 5, [0, 1, 2, 3]), x)


if __name__ == "__main__":
    unittest.main()
