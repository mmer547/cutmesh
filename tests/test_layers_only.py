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
        # (all but the time the layers took)
        lr = [dict(R_["layer_report"]) for R_ in (Rl, Rf)]
        for r in lr:
            self.assertEqual(set(r.pop("seconds")), {"setup", "iterations", "result"})
        self.assertEqual(lr[0], lr[1])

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

    def test_merge_limit_from_meshquality(self):
        # without mergeMaxNonOrtho, meshQuality.maxNonOrtho is also the limit of the cell
        # merging (before the layers): a change of it needs a full run
        self.mesh("a", meshQuality={"maxNonOrtho": 65})
        with self.assertRaises(ConfigError) as cm:
            self.mesh("a", True, meshQuality={"maxNonOrtho": 40})
        self.assertIn("mergeMaxNonOrtho", str(cm.exception))
        # with mergeMaxNonOrtho set, meshQuality acts on the layers and the checks only
        self.mesh("a", mergeMaxNonOrtho=65, meshQuality={"maxNonOrtho": 65})
        Rf, _ = self.mesh("b", mergeMaxNonOrtho=65, meshQuality={"maxNonOrtho": 40})
        self.mesh("a", True, mergeMaxNonOrtho=65, meshQuality={"maxNonOrtho": 40})
        self.same_mesh("a", "b")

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

    def test_no_leak_check(self):
        # checkLeaks false: no leak lines to keep; the file must still be readable
        self.mesh("a", checkLeaks=False)
        Rf, _ = self.mesh("b", checkLeaks=False, addLayers={"nLayers": 3})
        Rl, _ = self.mesh("a", True, checkLeaks=False, addLayers={"nLayers": 3})
        self.same_mesh("a", "b")
        self.assertIsNone(Rl["leak_lines"])
        self.assertEqual(Rl["checks"], Rf["checks"])

    def test_stl_zone(self):
        # an AMI zone given by an STL: the zone's nearest-point search must be there again
        # for the rims after the layers
        from cutmesh.geometry import read_stl, write_stl_ascii
        from test_ami import cylinder_stl
        cylinder_stl(os.path.join(self.d, "tank.stl"), 0.1, 0.2)
        z = os.path.join(self.d, "z.stl")
        cylinder_stl(z, 0.05, 0.06, n=24)
        write_stl_ascii(z, [(n, t + [0, 0, 0.02]) for n, t in read_stl(z)])
        p = os.path.join(self.d, "m.json")
        env = dict(os.environ, PYTHONPATH=ROOT)
        for case, n, extra in (("a", 2, []), ("b", 3, []), ("a", 3, ["--layers-only"])):
            with open(p, "w") as f:
                json.dump({"domain": "tank.stl", "baseCellSize": 0.025, "case": case,
                           "rotatingZones": [{"name": "rotor", "stl": "z.stl", "origin": [0, 0, 0],
                                              "axis": [0, 0, 1], "ami": True, "surfaceLevel": 1}],
                           "addLayers": {"patches": ["wall"], "nLayers": n}}, f)
            r = subprocess.run([sys.executable, "-m", "cutmesh", "mesh", p, "-noCheck", "--no-report", *extra],
                               capture_output=True, text=True, env=env)
            self.assertEqual(r.returncode, 0, r.stderr[-2000:])
        self.same_mesh("a", "b")

    def test_input_file_of_any_name(self):
        # an STL whose name does not end in .stl is an input all the same
        os.rename(os.path.join(self.d, "s.stl"), os.path.join(self.d, "channel.surface"))
        self.mesh("a", domain="channel.surface")
        with open(os.path.join(self.d, "channel.surface"), "a") as f:
            f.write("\n")
        with self.assertRaises(ConfigError) as cm:
            self.mesh("a", True, domain="channel.surface")
        self.assertIn("changed", str(cm.exception))

    def test_warnings_of_the_meshing_kept(self):
        # a second closed box in the domain STL: two separate fluid regions, a warning of the
        # meshing; --layers-only reports it as the full run does.  A meshDict warning is
        # given from the meshDict as it is now: the typo fixed, it is gone
        from cutmesh import report
        from cutmesh.geometry import read_stl, write_stl_ascii
        import numpy as np
        from test_layer_settings import LX
        V = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]], float)
        V = V * 0.1 + [LX + 0.1, 0, 0]
        Q = [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (2, 3, 7, 6), (1, 2, 6, 5), (0, 4, 7, 3)]
        box = np.array([V[[a, b, c]] for a, b, c, d in Q] + [V[[a, c, d]] for a, b, c, d in Q])
        solids = read_stl(os.path.join(self.d, "s.stl"))
        write_stl_ascii(os.path.join(self.d, "two.stl"), list(solids) + [("box", box)])
        dom = "two.stl"
        al = {"patches": ["floor"], "nLayers": 2}
        Ra, la = self.mesh("a", domain=dom, addLayers=dict(al, nLayer=3))
        wa = [w["code"] for w in report.warnings_of(la)]
        self.assertIn("fluid.separateRegions", wa)
        self.assertIn("meshDict.unknownKey", wa)
        Rf, lf = self.mesh("b", domain=dom, addLayers=al)
        Rl, ll = self.mesh("a", True, domain=dom, addLayers=al)
        self.same_mesh("a", "b")
        wf, wl = report.warnings_of(lf), report.warnings_of(ll)
        self.assertEqual(wl, wf)
        self.assertNotIn("meshDict.unknownKey", [w["code"] for w in wl])
        self.assertEqual(report.build("mesh", ll, R=Rl)["status"], "warn")

    def test_meshdict_validated(self):
        # the edited addLayers is checked as a full run checks it
        self.mesh("a")
        with self.assertRaises(ConfigError) as cm:
            self.mesh("a", True, addLayers={"firstLayerThickness": 0.1, "finalLayerThickness": 0.3})
        self.assertIn("not both", str(cm.exception))

    def test_file_has_no_pickles(self):
        import numpy as np
        self.mesh("a")
        with np.load(os.path.join(self.d, "a", prelayers.FILE), allow_pickle=False) as z:
            self.assertTrue(all(z[k].dtype != object for k in z.files))


if __name__ == "__main__":
    unittest.main()
