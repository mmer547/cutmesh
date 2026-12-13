"""Making the layers again from the mesh before them (v2.2.0): a run with addLayers keeps
CASE/cutmesh_prelayers.npz, and `cutmesh mesh --layers-only` goes on from it.  The mesh
must be the one a full run with the same meshDict makes, and the file must not be used
once the meshDict (other than addLayers, meshQuality and the output) or the STL changed.

python -m unittest discover -s tests
"""
import filecmp
import json
import os
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from cutmesh import prelayers                                 # noqa: E402
from cutmesh.config import ConfigError                        # noqa: E402
from cutmesh.mesher import run                                # noqa: E402
from test_layer_settings import H, channel_stl                # noqa: E402

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")


class LayersOnly(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.d = self.tmp.name
        channel_stl(os.path.join(self.d, "s.stl"))

    def tearDown(self):
        self.tmp.cleanup()

    def mesh(self, case, layers_only=False, **cfg):
        c = {"domain": "s.stl", "baseCellSize": H, "case": case,
             "addLayers": {"patches": ["floor", "ceiling"], "nLayers": 2}}
        c.update(cfg)
        c = {k: v for k, v in c.items() if v is not None}
        p = os.path.join(self.d, "m.json")
        with open(p, "w") as f:
            json.dump(c, f)
        msgs = []
        R = run(p, log=msgs.append, report=False, layers_only=layers_only)
        return R, msgs

    def same_mesh(self, a, b):
        pa, pb = (os.path.join(self.d, x, "constant", "polyMesh") for x in (a, b))
        names = sorted(os.listdir(pa))
        self.assertEqual(names, sorted(os.listdir(pb)))
        match, mismatch, errors = filecmp.cmpfiles(pa, pb, names, shallow=False)
        self.assertEqual((mismatch, errors), ([], []))

    def test_same_mesh_as_a_full_run(self):
        R, msgs = self.mesh("a")
        self.assertTrue(os.path.isfile(os.path.join(self.d, "a", prelayers.FILE)))
        self.assertTrue(any("--layers-only" in m for m in msgs))
        # other layer settings and quality criteria: the layers only, as a full run makes them
        al = {"patches": ["floor"], "nLayers": 3, "expansionRatio": 1.3}
        mq = {"maxNonOrtho": 65}
        Rf, _ = self.mesh("b", addLayers=al, meshQuality=mq)
        Rl, msgs = self.mesh("a", True, addLayers=al, meshQuality=mq)
        self.same_mesh("a", "b")
        self.assertTrue(any(m.startswith("--layers-only: the mesh before the layers") for m in msgs), msgs)
        self.assertNotIn("octree", " ".join(msgs))
        self.assertEqual(Rl["checks"], Rf["checks"])
        self.assertEqual(Rl["layer_report"], Rf["layer_report"])

    def test_changed_input_is_refused(self):
        self.mesh("a")
        with self.assertRaises(ConfigError) as cm:
            self.mesh("a", True, baseCellSize=H / 2)
        self.assertIn("changed", str(cm.exception))
        with open(os.path.join(self.d, "s.stl"), "a") as f:      # the STL file changed
            f.write("\n")
        with self.assertRaises(ConfigError) as cm:
            self.mesh("a", True)
        self.assertIn("changed", str(cm.exception))

    def test_no_file_and_no_layers(self):
        with self.assertRaises(ConfigError) as cm:
            self.mesh("a", True)
        self.assertIn("not found", str(cm.exception))
        self.mesh("a")
        with self.assertRaises(ConfigError) as cm:
            self.mesh("a", True, addLayers=None)
        self.assertIn("no addLayers", str(cm.exception))
        # a full run without layers removes the file of the earlier run
        _, msgs = self.mesh("a", addLayers=None)
        self.assertFalse(os.path.exists(os.path.join(self.d, "a", prelayers.FILE)))
        self.assertTrue(any("removed" in m for m in msgs))

    def test_cli(self):
        self.mesh("a")
        p = os.path.join(self.d, "m.json")
        env = dict(os.environ, PYTHONPATH=ROOT)
        r = subprocess.run([sys.executable, "-m", "cutmesh", "mesh", p, "--layers-only", "--json"],
                           capture_output=True, text=True, env=env)
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertEqual(json.loads(r.stdout)["status"], "ok")
        self.mesh("a", baseCellSize=H)                      # (the same meshDict)
        with open(p) as f:
            c = json.load(f)
        c["baseCellSize"] = H * 0.9
        with open(p, "w") as f:
            json.dump(c, f)
        r = subprocess.run([sys.executable, "-m", "cutmesh", "mesh", p, "--layers-only", "--json"],
                           capture_output=True, text=True, env=env)
        self.assertEqual(r.returncode, 1)
        rep = json.loads(r.stdout)
        self.assertIn("--layers-only", rep["errors"][0]["message"])

    def test_file_has_no_pickles(self):
        import numpy as np
        self.mesh("a")
        with np.load(os.path.join(self.d, "a", prelayers.FILE), allow_pickle=False) as z:
            self.assertTrue(all(z[k].dtype != object for k in z.files))


if __name__ == "__main__":
    unittest.main()
