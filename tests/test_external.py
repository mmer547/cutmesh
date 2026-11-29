"""externalFlow (v1.2.0): an outer box with bodies taken out by a mesh boolean.  A building
sunk into the ground: the solid is removed, the box faces become named patches (type
patch unless patchTypes says otherwise), the building's solid a wall; changing only the
box remeshes the same way.  A hollow body: its closed cavity is a second fluid region,
removed by the seed point.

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
from cutmesh.config import ConfigError, validate_config       # noqa: E402
from cutmesh.geometry import write_stl_ascii                  # noqa: E402
from cutmesh.mesher import DEFAULTS, load_config, generate    # noqa: E402

try:
    import manifold3d  # noqa: F401
    HAVE_M3 = True
except ImportError:
    HAVE_M3 = False

NAMES = {"xmin": "inlet", "xmax": "outlet", "zmin": "ground", "ymin": "sides", "ymax": "sides", "zmax": "top"}


def box_tris(lo, hi, inward=False):
    x0, y0, z0 = lo; x1, y1, z1 = hi
    V = np.array([[x0, y0, z0], [x1, y0, z0], [x1, y1, z0], [x0, y1, z0],
                  [x0, y0, z1], [x1, y0, z1], [x1, y1, z1], [x0, y1, z1]], float)
    F = np.array([(0, 2, 1), (0, 3, 2), (4, 5, 6), (4, 6, 7), (0, 1, 5), (0, 5, 4),
                  (1, 2, 6), (1, 6, 5), (2, 3, 7), (2, 7, 6), (3, 0, 4), (3, 4, 7)])
    return V[F[:, ::-1] if inward else F]


def mesh(d, ext, **kw):
    md = dict({"externalFlow": ext, "baseCellSize": 0.2, "fillThinGaps": 0, "fillThinWalls": 0}, **kw)
    with open(os.path.join(d, "m.json"), "w") as f:
        json.dump(md, f)
    msgs = []
    M = generate(load_config(os.path.join(d, "m.json")), log=msgs.append)
    q = quality.check(M["points"], M["faces"], M["owner"], M["neighbour"], log=lambda s: None)
    return M, q, msgs


@unittest.skipUnless(HAVE_M3, "manifold3d is not installed")
class ExternalFlow(unittest.TestCase):
    def test_building_on_the_ground(self):
        with tempfile.TemporaryDirectory() as d:
            # sunk 0.3 into the ground: the part below the box is cut off by the boolean
            write_stl_ascii(os.path.join(d, "bld.stl"), [("building", box_tris([1, 0.6, -0.3], [1.6, 1.4, 1.0]))])
            ext = {"box": {"min": [0, 0, 0], "max": [4, 2, 2]}, "bodies": ["bld.stl"], "names": NAMES}
            M, q, _ = mesh(d, ext, patchTypes={"ground": "wall"})
            types = {p["name"]: p["type"] for p in M["patches"]}
            self.assertEqual(types, {"inlet": "patch", "outlet": "patch", "sides": "patch", "ground": "wall",
                                     "top": "patch", "building": "wall"})
            self.assertTrue(all(p["nFaces"] > 0 for p in M["patches"]))
            self.assertAlmostEqual(q["totalVol"], 16 - 0.6 * 0.8 * 1.0, places=9)
            self.assertEqual(q["nNegVol"], 0)
            # only the box changes: the same patches, the volume of the new box
            ext["box"] = {"min": [-1, 0, 0], "max": [6, 3, 2.5]}
            M2, q2, _ = mesh(d, ext, patchTypes={"ground": "wall"})
            self.assertEqual({p["name"]: p["type"] for p in M2["patches"]}, types)
            self.assertAlmostEqual(q2["totalVol"], 7 * 3 * 2.5 - 0.6 * 0.8 * 1.0, places=9)

    def test_seed_removes_a_closed_cavity(self):
        with tempfile.TemporaryDirectory() as d:
            # a hollow body (outer shell, inner shell turned inwards): its cavity is fluid too
            tris = np.concatenate([box_tris([1, 1, 1], [3, 3, 3]), box_tris([1.4, 1.4, 1.4], [2.6, 2.6, 2.6], True)])
            write_stl_ascii(os.path.join(d, "hollow.stl"), [("body", tris)])
            ext = {"box": {"min": [0, 0, 0], "max": [4, 4, 4]}, "bodies": ["hollow.stl"]}
            outside = 64 - 8
            cavity = 1.2 ** 3
            _, q, msgs = mesh(d, ext, minRegionVolume=0)
            self.assertAlmostEqual(q["totalVol"], outside + cavity, places=9)
            self.assertTrue(any("2 separate regions" in m for m in msgs))
            _, q, msgs = mesh(d, dict(ext, seed=[0.5, 0.5, 0.5]), minRegionVolume=0)
            self.assertAlmostEqual(q["totalVol"], outside, places=9)
            _, q, _ = mesh(d, dict(ext, seed=[2.0, 2.0, 2.0]), minRegionVolume=0)
            self.assertAlmostEqual(q["totalVol"], cavity, places=9)


class SeedCell(unittest.TestCase):
    def test_the_cell_holding_the_seed(self):
        # a big cell [0, 1]^3 and a small one beside it: the seed at x = 0.97 is in the big
        # cell, although the small cell's centre is nearer (as a refined cell across a thin
        # wall can be)
        from cutmesh.mesher import seed_cell

        def faces(lo, hi):
            lo, hi = np.array(lo, float), np.array(hi, float)
            F, S = [], []
            for ax in range(3):
                for s in (-1, 1):
                    f = 0.5 * (lo + hi)
                    f[ax] = lo[ax] if s < 0 else hi[ax]
                    n = np.zeros(3)
                    n[ax] = s
                    F.append(f)
                    S.append(n * np.prod([hi[a] - lo[a] for a in range(3) if a != ax]))
            return np.array(F), np.array(S)

        F0, S0 = faces([0, 0, 0], [1, 1, 1])
        F1, S1 = faces([1, 0, 0], [1.1, 0.1, 0.1])
        Cc = np.array([[0.5, 0.5, 0.5], [1.05, 0.05, 0.05]])
        x = np.array([0.97, 0.05, 0.05])
        self.assertEqual(int(np.argmin(np.linalg.norm(Cc - x, axis=1))), 1)
        c, out = seed_cell(x, Cc, np.concatenate([F0, F1]), np.concatenate([S0, S1]),
                           np.zeros(0, int), np.zeros(0, int), np.array([0] * 6 + [1] * 6))
        self.assertEqual(c, 0)
        self.assertLess(out, 0)


class ExternalFlowInput(unittest.TestCase):
    def test_domain_or_external(self):
        with tempfile.TemporaryDirectory() as d:
            write_stl_ascii(os.path.join(d, "s.stl"), [("walls", box_tris([0, 0, 0], [1, 1, 1]))])
            ext = {"box": {"min": [0, 0, 0], "max": [1, 1, 1]}}
            for extra, msg in (({}, "domain (an STL) or externalFlow"),
                               ({"domain": "s.stl", "externalFlow": ext}, "not both"),
                               ({"externalFlow": {"box": {"min": [0, 0, 0], "max": [1, 0, 1]}}}, "the box is empty"),
                               ({"externalFlow": dict(ext, names={"front": "inlet"})}, "unknown keys"),
                               ({"externalFlow": dict(ext, bodies=["none.stl"])}, "file not found")):
                cfg = dict(DEFAULTS, baseCellSize=0.1, _base=d, **extra)
                with self.assertRaises(ConfigError) as cm:
                    validate_config(cfg, None)
                self.assertIn(msg, str(cm.exception))
            validate_config(dict(DEFAULTS, baseCellSize=0.1, _base=d, externalFlow=ext), None)


if __name__ == "__main__":
    unittest.main()
