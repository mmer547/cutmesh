"""#180: joining the wall faces of a cell on a curved wall moves their centres off the surface, so mergeWallFaces joins
only those of flat walls, unless layers are made (they stop at the small faces)."""
import json
import os
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import cutmesh                                                # noqa: E402
from cutmesh import quality                                   # noqa: E402
from cutmesh.geometry import write_stl_ascii                  # noqa: E402
from cutmesh.readfoam import read_mesh                        # noqa: E402

N = 32


def sphere(n=48):
    """a sphere of diameter 1: a cube of n by n squares per side, put on the sphere"""
    u = np.tan(np.linspace(-np.pi / 4, np.pi / 4, n + 1))
    a, b = np.meshgrid(u, u, indexing="ij")
    tris = []
    for k in range(3):
        for s in (1, -1):
            q = np.zeros(a.shape + (3,))
            q[..., k], q[..., (k + 1) % 3], q[..., (k + 2) % 3] = s, a * s, b
            q *= 0.5 / np.linalg.norm(q, axis=-1, keepdims=True)
            p00, p10, p11, p01 = q[:-1, :-1], q[1:, :-1], q[1:, 1:], q[:-1, 1:]
            tris += [np.stack([p00, p10, p11], -2).reshape(-1, 3, 3), np.stack([p00, p11, p01], -2).reshape(-1, 3, 3)]
    return [("wall", np.concatenate(tris))]


class SphereWall(unittest.TestCase):
    def wall(self, **keys):
        """(number of wall faces, the largest distance of their centres from the sphere over h^2/R)"""
        with tempfile.TemporaryDirectory() as d:
            write_stl_ascii(os.path.join(d, "s.stl"), sphere())
            with open(os.path.join(d, "m.json"), "w") as f:
                json.dump(dict({"domain": "s.stl", "case": "case", "baseCellSize": 1 / N,
                                "surfaceRefinement": {"default": 0}}, **keys), f)
            r = cutmesh.mesh(os.path.join(d, "m.json"), log=lambda s: None)
            self.assertTrue(r.ok, r.error)
            m = read_mesh(os.path.join(d, "case"))
        p = m["patches"][0]
        c, _ = quality.face_geometry(m["points"], quality.FlatFaces(m["faces"]))
        c = c[p["startFace"]:p["startFace"] + p["nFaces"]]
        return p["nFaces"], np.abs(np.linalg.norm(c, axis=1) - 0.5).max() * N * N * 0.5

    def test_as_without_joining(self):
        n0, off0 = self.wall(mergeWallFaces=False)
        n1, off1 = self.wall()
        self.assertGreater(n1, 0.97 * n0)       # pieces within one flat triangle of the STL may join
        self.assertLess(off1, 1.01 * off0)

    def test_joined_with_layers(self):
        n0, _ = self.wall()
        n1, _ = self.wall(addLayers={"nLayers": 1})
        self.assertLess(n1, 0.9 * n0)
        n2, _ = self.wall(addLayers={"nLayers": 1}, mergeWallFaces=False)
        self.assertGreaterEqual(n2, n0)


if __name__ == "__main__":
    unittest.main()
