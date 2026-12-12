"""Fluid gaps thinner than a cell must stay open, and solid walls thinner than a cell must
not vanish (fillThinGaps / fillThinWalls, the snap guard in mesher.py, diagnose.py).

Two chambers joined by a slot thinner than the cell size:
- between: the slot lies between two vertex planes, so no cell corner is in the fluid
  and the cells along the slot would be dropped (fixed by splitting them)
- centred: a vertex plane runs through the middle of the slot, close enough to both
  walls to be snapped, which would drop the cells too (fixed by the snap guard)

python -m unittest discover -s tests
"""
import json
import os
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

from cutmesh import quality                                   # noqa: E402
from cutmesh.geometry import write_stl_ascii                  # noqa: E402
from cutmesh.mesher import load_config, generate              # noqa: E402
from cutmesh.geometry import Surface, read_stl                # noqa: E402
from cutmesh.diagnose import through_wall                     # noqa: E402
from cutmesh.geometry import FeatureSet                       # noqa: E402


def voxel_stl(path, filled, v):
    """outward boundary of the filled voxels as triangles"""
    F = np.pad(filled, 1)
    tris = []
    for ax in range(3):
        a, b = [d for d in range(3) if d != ax]
        for sgn in (-1, 1):
            face = F & ~np.roll(F, -sgn, axis=ax)
            for i, j, k in np.argwhere(face[1:-1, 1:-1, 1:-1]):
                p = np.array([i, j, k], float)
                if sgn > 0:
                    p[ax] += 1
                q = [p.copy() for _ in range(4)]
                q[1][a] += 1; q[2][a] += 1; q[2][b] += 1; q[3][b] += 1
                if (sgn > 0) != ((a, b) in ((0, 1), (1, 2), (2, 0))):
                    q = q[::-1]
                Q = np.array(q) * v
                tris += [[Q[0], Q[1], Q[2]], [Q[0], Q[2], Q[3]]]
    write_stl_ascii(path, [("walls", np.array(tris))])


def components(own, nei, nC):
    """number of face-connected groups of cells"""
    parent = np.arange(nC)

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    for a, b in zip(own[:len(nei)].tolist(), nei.tolist()):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
    return len({find(i) for i in range(nC)})


def _write_json(path, obj):
    with open(path, "w") as f:
        json.dump(obj, f)


class ThinGaps(unittest.TestCase):
    h = 0.01

    def mesh(self, y_centre, thickness, fill, extra=None):
        h, v = self.h, self.h / 10
        G = np.zeros((60, 60, 90), bool)
        G[:, :, 0:30] = True                    # chamber z in [0, 3h]
        G[:, :, 60:90] = True                   # chamber z in [6h, 9h]
        y0, y1 = int(round((y_centre - thickness / 2) / v)), int(round((y_centre + thickness / 2) / v))
        G[10:50, y0:y1, 30:60] = True           # slot
        with tempfile.TemporaryDirectory() as d:
            voxel_stl(os.path.join(d, "s.stl"), G, v)
            _write_json(os.path.join(d, "m.json"), {"domain": "s.stl", "baseCellSize": h, "surfaceRefinement": {"default": 0},
                       "featureLevel": 0, "fillThinGaps": fill, **(extra or {})})
            R = generate(load_config(os.path.join(d, "m.json")), log=lambda s: None)
        own, nei = R["owner"], R["neighbour"]
        nC = int(max(own.max(), nei.max())) + 1
        q = quality.check(R["points"], R["faces"], own, nei, log=lambda s: None)
        self.assertEqual(q["nNegVol"], 0)
        self.assertEqual(q["nBadPyramids"], 0)
        self.assertEqual(q["openCellEdges"], 0)
        return components(own, nei, nC), q["totalVol"] / (G.sum() * v ** 3)

    def test_slot_between_vertex_planes(self):
        ncomp, vr = self.mesh(2.5 * self.h, 0.4 * self.h, fill=2)
        self.assertEqual(ncomp, 1)
        self.assertAlmostEqual(vr, 1.0, delta=0.01)
        ncomp, _ = self.mesh(2.5 * self.h, 0.4 * self.h, fill=0)
        self.assertEqual(ncomp, 2)              # the slot is lost without the splitting

    def test_auto_gap_refinement(self):
        # a slot a tenth of a cell wide: closed without, three cells across with it
        auto = {"autoGapRefinement": {"cellsAcross": 3, "maxLevel": 4}}
        ncomp, vr = self.mesh(2.55 * self.h, 0.1 * self.h, fill=2, extra=auto)
        self.assertEqual(ncomp, 1)
        self.assertAlmostEqual(vr, 1.0, delta=0.002)
        ncomp, _ = self.mesh(2.55 * self.h, 0.1 * self.h, fill=2)
        self.assertEqual(ncomp, 2)
        # a slot 0.2 cells wide stays open with the cells of fillThinGaps 2 (a quarter of a cell)
        # alone, since the hanging vertices along it no longer follow a parent snapped to the
        # other wall (#101; it closed before)
        ncomp, vr = self.mesh(2.5 * self.h, 0.25 * self.h, fill=2)
        self.assertEqual(ncomp, 1)
        self.assertAlmostEqual(vr, 1.0, delta=0.005)

    def test_isolated_region_removed(self):
        # a small cube of fluid apart from the chamber: removed below minRegionVolume
        h, v = self.h, self.h / 10
        G = np.zeros((60, 60, 90), bool)
        G[:, :, 0:30] = True
        G[24:30, 24:30, 50:56] = True                         # 0.6h cube, 0.15 % of the volume
        for frac, ncomp in ((1e-2, 1), (0, 2)):
            with tempfile.TemporaryDirectory() as d:
                voxel_stl(os.path.join(d, "s.stl"), G, v)
                _write_json(os.path.join(d, "m.json"), {"domain": "s.stl", "baseCellSize": h, "featureLevel": 0,
                           "surfaceRefinement": {"default": 0}, "minRegionVolume": frac})
                R = generate(load_config(os.path.join(d, "m.json")), log=lambda s: None)
            own, nei = R["owner"], R["neighbour"]
            nC = int(max(own.max(), nei.max())) + 1
            self.assertEqual(components(own, nei, nC), ncomp)
            q = quality.check(R["points"], R["faces"], own, nei, log=lambda s: None)
            self.assertEqual(q["openCellEdges"], 0)
            self.assertEqual(q["nNegVol"], 0)

    def test_main_region_kept(self):
        # two equal chambers and a threshold above both: the larger one must stay
        h, v = self.h, self.h / 10
        G = np.zeros((60, 60, 90), bool)
        G[:, :, 0:30] = True
        G[:, :, 60:90] = True
        with tempfile.TemporaryDirectory() as d:
            voxel_stl(os.path.join(d, "s.stl"), G, v)
            _write_json(os.path.join(d, "m.json"), {"domain": "s.stl", "baseCellSize": h, "featureLevel": 0,
                       "surfaceRefinement": {"default": 0}, "minRegionVolume": 0.6})
            R = generate(load_config(os.path.join(d, "m.json")), log=lambda s: None)
        own, nei = R["owner"], R["neighbour"]
        nC = int(max(own.max(), nei.max())) + 1
        self.assertEqual(components(own, nei, nC), 1)
        q = quality.check(R["points"], R["faces"], own, nei, log=lambda s: None)
        self.assertAlmostEqual(q["totalVol"] / (G.sum() * v ** 3), 0.5, delta=0.01)

    def _box(self):
        with tempfile.TemporaryDirectory() as d:
            voxel_stl(os.path.join(d, "b.stl"), np.ones((1, 1, 1), bool), 1.0)
            return Surface(read_stl(os.path.join(d, "b.stl")))

    def test_segment_hits_fallback_exact(self):
        # without Rust a crossing at 1/300 of a long segment is located exactly, not at
        # the middle of a sample interval
        S = self._box()
        a, b = np.array([[0.3, 0.6, 0.99]]), np.array([[0.3, 0.6, 3.99]])
        S._rs, S._nb = None, None
        seg, t, _ = S.segment_hits(a, b)
        self.assertEqual(len(seg), 1)
        self.assertAlmostEqual(t[0], 0.01 / 3.0, delta=1e-12)

    def test_segment_hits_fallback_thin_wall(self):
        # a wall 1/128 of the segment thick, between two of the 64 samples the old fallback
        # took of the inside test: it saw fluid at every sample and missed the wall
        S = self._box()
        a, b = np.array([[0.3, 0.6, -0.5]]), np.array([[0.3, 0.6, 127.5]])
        S._rs, S._nb = None, None
        seg, t, _ = S.segment_hits(a, b)
        self.assertEqual(len(seg), 2)
        self.assertTrue(np.allclose(t, [0.5 / 128, 1.5 / 128], atol=1e-12))

    def test_segment_hits_fallback_bin_boundary(self):
        # y extent [0, 2]: the middle ray-bin boundary is at y = 1, where the face x = 0 of
        # the upper cube starts.  A segment within the tolerance below it crosses the face
        # (as in Rust) although its own box lies in the bin below the face's.
        filled = np.zeros((6, 2, 1), bool)
        filled[0, 1, 0] = filled[5, 0, 0] = True
        with tempfile.TemporaryDirectory() as d:
            voxel_stl(os.path.join(d, "b.stl"), filled, 1.0)
            S = Surface(read_stl(os.path.join(d, "b.stl")))
        a, b = np.array([[-0.5, 1 - 5e-10, 0.3]]), np.array([[0.5, 1 - 5e-10, 0.3]])
        S._rs, S._nb = None, None
        seg, t, _ = S.segment_hits(a, b)
        self.assertEqual(len(seg), 1)
        self.assertAlmostEqual(t[0], 0.5, delta=1e-12)

    def test_segment_hits_fallback_matches_rust(self):
        from cutmesh.geometry import rust_available
        if not rust_available():
            self.skipTest("Rust extension not built")
        S = self._box()
        rng = np.random.default_rng(1)
        a = rng.uniform(-0.5, 1.5, (2000, 3))
        b = a + rng.normal(0.0, 0.6, (2000, 3))
        a[:200, 1] = 1.0                                   # segments in the plane of a face
        b[:200, 1] = 1.0
        ref = S.segment_hits(a, b)
        S._rs, S._nb = None, None
        for chunk in (2_000_000, 7):                       # 7: segments split over chunks
            got = S.segment_hits(a, b, chunk=chunk)
            self.assertTrue(np.array_equal(ref[0], got[0]))
            self.assertTrue(np.array_equal(ref[2], got[2]))
            self.assertTrue(np.allclose(ref[1], got[1], atol=1e-12))

    def test_fluid_side_beyond_inside_shift(self):
        # a probe closer to the wall than inside()'s shift must not pick the solid side
        from cutmesh.mesher import _fluid_side
        S = self._box()
        p = np.array([[0.5, 1.0, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 1.0]])
        n = np.array([[0.0, 1.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, 1.0]])     # outward
        eps = 0.1 * S.inside_shift
        self.assertTrue(np.allclose(_fluid_side(S, p, n, eps), -n))

    def test_slot_centred_on_vertex_plane(self):
        ncomp, vr = self.mesh(3.0 * self.h, 0.5 * self.h, fill=0)
        self.assertEqual(ncomp, 1)
        self.assertAlmostEqual(vr, 1.0, delta=0.01)


class ThinWalls(unittest.TestCase):
    """U-shaped channel around a solid plate thinner than a cell: without care the plate
    vanishes and the fluid on both sides joins through it (a bypass)."""
    h = 0.01

    def mesh(self, thickness, y_centre, fill):
        h, v = self.h, self.h / 20
        G = np.ones((120, 120, 180), bool)                   # 6h x 6h x 9h of fluid
        y0, y1 = int(round((y_centre - thickness / 2) / v)), int(round((y_centre + thickness / 2) / v))
        G[:, y0:y1, 0:120] = False                           # plate, open above z = 6h
        with tempfile.TemporaryDirectory() as d:
            voxel_stl(os.path.join(d, "w.stl"), G, v)
            _write_json(os.path.join(d, "m.json"), {"domain": "w.stl", "baseCellSize": h, "surfaceRefinement": {"default": 0},
                       "featureLevel": 0, "fillThinWalls": fill, "checkLeaks": False})
            R = generate(load_config(os.path.join(d, "m.json")), log=lambda s: None)
            dom = Surface(read_stl(os.path.join(d, "w.stl")))
        q = quality.check(R["points"], R["faces"], R["owner"], R["neighbour"], log=lambda s: None)
        self.assertEqual(q["nNegVol"], 0)
        self.assertEqual(q["nBadPyramids"], 0)
        n, _ = through_wall(dom, R["points"], R["faces"], R["owner"], R["neighbour"])
        return n, q["totalVol"] / (G.sum() * v ** 3)

    def test_plate_off_the_vertex_planes(self):
        n, vr = self.mesh(0.3 * self.h, 2.2 * self.h, fill=3)
        self.assertEqual(n, 0)
        self.assertAlmostEqual(vr, 1.0, delta=0.002)
        n, vr = self.mesh(0.3 * self.h, 2.2 * self.h, fill=0)
        self.assertGreater(n, 0)                              # the leak check sees the bypass
        self.assertGreater(vr, 1.01)

    def test_plate_meeting_floor_and_ceiling(self):
        # a plate thinner than the cells from the floor to the ceiling, open at one end:
        # the cells at the floor and the ceiling have corners in the solid there, but the
        # plate still separates two of their fluid corners (the junction leak of the
        # synthetic thin_walls case).  Around the plate's free end the fluid meets anyway.
        h, v = self.h, self.h / 20
        G = np.ones((120, 120, 155), bool)                   # 6h x 6h x 7.75h of fluid
        y0, y1 = int(round(2.6 * h / v)), int(round((2.6 + 0.3) * h / v))   # 26 leaks without the junction test
        G[:100, y0:y1, :] = False                            # plate, open beyond x = 5h
        with tempfile.TemporaryDirectory() as d:
            voxel_stl(os.path.join(d, "w.stl"), G, v)
            _write_json(os.path.join(d, "m.json"), {"domain": "w.stl", "baseCellSize": h,
                        "surfaceRefinement": {"default": 0}, "featureLevel": 0, "checkLeaks": False})
            R = generate(load_config(os.path.join(d, "m.json")), log=lambda s: None)
            dom = Surface(read_stl(os.path.join(d, "w.stl")))
        ends = FeatureSet(dom.feature_edges(30.0, concave_only=True), L=dom.L)
        st = {}
        n, _ = through_wall(dom, R["points"], R["faces"], R["owner"], R["neighbour"], ends=ends, stats=st)
        self.assertEqual(n, 0, st)

    def test_leak_hint_when_the_passes_run_out(self):
        # one pass leaves cells of 0.5 h, thicker than the plate of 0.3 h: the plate vanishes,
        # and the leak warning names fillThinWalls; with three passes no leak and no hint
        h, v = self.h, self.h / 20
        G = np.ones((120, 120, 180), bool)
        y0, y1 = int(round(2.05 * h / v)), int(round(2.35 * h / v))
        G[:, y0:y1, 0:120] = False
        with tempfile.TemporaryDirectory() as d:
            voxel_stl(os.path.join(d, "w.stl"), G, v)
            logs = {}
            for fill in (1, 3):
                _write_json(os.path.join(d, "m.json"), {"domain": "w.stl", "baseCellSize": h,
                            "surfaceRefinement": {"default": 0}, "featureLevel": 0, "fillThinWalls": fill})
                lines = []
                generate(load_config(os.path.join(d, "m.json")), log=lines.append)
                logs[fill] = [s for s in lines if s.startswith("WARNING: leak check")]
        self.assertEqual(len(logs[1]), 2, logs[1])
        self.assertIn("cross a solid wall", logs[1][0])
        self.assertIn("fillThinWalls (1) used all its passes", logs[1][1])
        self.assertIn("thinner than 0.005 ", logs[1][1])
        self.assertEqual(logs[3], [])

    def test_plate_thinner_than_the_samples(self):
        n, vr = self.mesh(0.15 * self.h, 2.4 * self.h, fill=3)
        self.assertEqual(n, 0)
        self.assertAlmostEqual(vr, 1.0, delta=0.002)


if __name__ == "__main__":
    unittest.main()
