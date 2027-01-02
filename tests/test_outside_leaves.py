"""The leaves outside the domain and far from the STL are left out before the cells are built
(#185): the mesh must stay the same, bit for bit, and the work must follow the fluid."""
import json
import os
import pathlib
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import cutmesh
from cutmesh import mesher
from cutmesh.geometry import Surface, subdivide_triangles, write_stl_ascii
from cutmesh.octree import Octree


def pipe(angle, n=32, r=0.5, length=24.0):
    """a closed pipe of n sides, its axis at the angle [deg] to x in the xy plane"""
    t = 2 * np.pi * np.arange(n) / n
    c, s = np.cos(np.radians(angle)), np.sin(np.radians(angle))
    axis, u, w = np.array([c, s, 0]), np.array([-s, c, 0]), np.array([0, 0, 1.0])
    ring = r * (np.cos(t)[:, None] * u + np.sin(t)[:, None] * w)
    a, b = ring, ring + length * axis
    j = np.roll(np.arange(n), -1)
    o, e = np.broadcast_to(0 * axis, a.shape), np.broadcast_to(length * axis, a.shape)
    wall = np.concatenate([np.stack([a, b, b[j]], 1), np.stack([a, b[j], a[j]], 1)])
    return [("wall", wall), ("inlet", np.stack([o, a, a[j]], 1)), ("outlet", np.stack([e, b[j], b], 1))]


class TestOutsideLeaves(unittest.TestCase):
    def mesh(self, folder, name, **cfg):
        kept = []
        build = Octree.build_cells

        def spy(oc):
            kept.append(len(oc.lev))
            return build(oc)
        with mock.patch.object(Octree, "build_cells", spy):
            path = os.path.join(folder, name + ".json")
            with open(path, "w") as f:
                json.dump(dict(cfg, domain="pipe.stl", case=name), f)
            r = cutmesh.mesh(path, log=lambda s: None)
            self.assertEqual(r.exit_code, 0, r.error)
        poly = os.path.join(folder, name, "constant", "polyMesh")
        return kept[0], {p.name: p.read_bytes() for p in sorted(pathlib.Path(poly).iterdir())}

    def test_same_mesh(self):
        for cfg in (dict(baseCellSize=0.1),
                    # level transitions outside the wall: hanging points and split faces
                    # where leaves are left out
                    dict(baseCellSize=0.4, surfaceRefinement={"default": 2},
                         refinementRegions=[{"box": {"min": [0, 2, -0.5], "max": [1.5, 4, 0.5]}, "level": 2}])):
            with self.subTest(cfg=cfg), tempfile.TemporaryDirectory() as d:
                write_stl_ascii(os.path.join(d, "pipe.stl"), pipe(40.0))
                few, a = self.mesh(d, "a", **cfg)
                with mock.patch.object(Octree, "keep", lambda oc, mask: None):
                    every, b = self.mesh(d, "b", **cfg)
                self.assertEqual(a, b)
                self.assertLess(few, 0.9 * every)

    def test_surface_with_holes(self):
        """without insidePoint the sides are wrong far from the STL as well: every leaf is kept;
        with it they are known"""
        solids = pipe(40.0)
        solids[1] = ("inlet", solids[1][1][1:])
        point = (4 * np.array([np.cos(np.radians(40)), np.sin(np.radians(40)), 0])).tolist()
        with tempfile.TemporaryDirectory() as d:
            write_stl_ascii(os.path.join(d, "pipe.stl"), solids)
            for cfg in (dict(baseCellSize=0.15), dict(baseCellSize=0.15, insidePoint=point)):
                with self.subTest(cfg=cfg):
                    few, a = self.mesh(d, "a", **cfg)
                    with mock.patch.object(Octree, "keep", lambda oc, mask: None):
                        every, b = self.mesh(d, "b", **cfg)
                    self.assertEqual(a, b)
                    (self.assertLess if "insidePoint" in cfg else self.assertEqual)(few, every)

    def test_below_askew_slivers(self):
        """the centroid index gives the distances' answer where the triangles are slivers askew"""
        surf = Surface(pipe(40.0, n=16))
        surf.build_search(0.1)
        rng = np.random.default_rng(3)
        p = surf.bbmin - 0.3 + (surf.bbmax - surf.bbmin + 0.6) * rng.random((1000, 3))
        c = np.unique(np.round(subdivide_triangles(surf.tris, 0.1)[0].mean(1), 12), axis=0)
        d = np.concatenate([np.sqrt(((q[:, None] - c[None]) ** 2).sum(2).min(1)) for q in np.array_split(p, 100)])
        for r in (0.05, 0.2, 1.0):
            clear = np.abs(d - r) > 1e-9
            self.assertTrue((surf.approx_below(p, r) == (d < r))[clear].all())


if __name__ == "__main__":
    unittest.main()
