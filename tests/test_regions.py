"""regions (v1.3.0): named regions the mesh conforms to, each a cell zone, the rest the
default region, the interfaces face zones, constant/regionProperties for chtMultiRegionFoam.
A heated duct: a heater block (box) and a heater rod (cylinder) in a channel.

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
from cutmesh.mesher import DEFAULTS, load_config, generate, run  # noqa: E402


def box_tris(lo, hi):
    x0, y0, z0 = lo; x1, y1, z1 = hi
    V = np.array([[x0, y0, z0], [x1, y0, z0], [x1, y1, z0], [x0, y1, z0],
                  [x0, y0, z1], [x1, y0, z1], [x1, y1, z1], [x0, y1, z1]], float)
    F = [(0, 2, 1), (0, 3, 2), (4, 5, 6), (4, 6, 7), (0, 1, 5), (0, 5, 4),
         (1, 2, 6), (1, 6, 5), (2, 3, 7), (2, 7, 6), (3, 0, 4), (3, 4, 7)]
    return V[np.array(F)]


BLOCK = {"min": [0.32, 0.12, 0.13], "max": [0.58, 0.29, 0.27]}
ROD = {"point1": [1.0, 0.2, 0.06], "point2": [1.0, 0.2, 0.34], "radius": 0.05}
MD = {"domain": "duct.stl", "baseCellSize": 0.04, "fillThinGaps": 0, "fillThinWalls": 0,
      "regions": [{"name": "heater", "box": BLOCK, "surfaceLevel": 2},
                  {"name": "rod", "cylinder": ROD, "surfaceLevel": 2}]}


def write_case(d, **kw):
    write_stl_ascii(os.path.join(d, "duct.stl"), [("walls", box_tris([0, 0, 0], [1.4, 0.4, 0.4]))])
    with open(os.path.join(d, "m.json"), "w") as f:
        json.dump(dict(MD, **kw), f)
    return os.path.join(d, "m.json")


class Regions(unittest.TestCase):
    def test_heated_duct(self):
        with tempfile.TemporaryDirectory() as d:
            msgs = []
            M = generate(load_config(write_case(d)), log=msgs.append)
        cz, fz = M["cell_zones"], M["face_zones"]
        self.assertEqual(set(cz), {"fluid", "heater", "rod"})
        nC = int(max(M["owner"].max(), M["neighbour"].max())) + 1
        allc = np.concatenate(list(cz.values()))
        self.assertEqual(len(allc), nC)                       # every cell once
        self.assertEqual(len(np.unique(allc)), nC)
        q = quality.check(M["points"], M["faces"], M["owner"], M["neighbour"], log=lambda s: None)
        V = np.abs(q["_V"])
        vb = np.prod(np.subtract(BLOCK["max"], BLOCK["min"]))
        # the region surfaces are cut conformingly; at level 2 (rod radius 5 cells) the box
        # comes out exact and the rod within 1.5 % (its rims are chamfered at cell scale)
        self.assertAlmostEqual(V[cz["heater"]].sum() / vb, 1.0, places=6)
        vr = np.pi * ROD["radius"] ** 2 * 0.28
        self.assertAlmostEqual(V[cz["rod"]].sum() / vr, 1.0, delta=0.015)
        self.assertAlmostEqual(q["totalVol"], 1.4 * 0.4 * 0.4, places=9)
        self.assertEqual(q["nNegVol"], 0)
        # the interface faces lie between a region cell and a fluid cell
        nei = np.asarray(M["neighbour"])
        own = np.asarray(M["owner"])
        for name in ("heater", "rod"):
            faces, flip = fz[name + "_interface"]
            self.assertGreater(len(faces), 0)
            inr = np.zeros(nC, bool)
            inr[cz[name]] = True
            self.assertTrue(np.all(inr[own[faces]] != inr[nei[faces]]))
        self.assertEqual([p["name"] for p in M["patches"]], ["walls"])           # no new patches

    def test_region_properties(self):
        with tempfile.TemporaryDirectory() as d:
            md = write_case(d, defaultRegion="air", case="case")
            md_ = json.load(open(md))
            md_["regions"][1]["type"] = "fluid"
            json.dump(md_, open(md, "w"))
            run(md, check=False, log=lambda s: None)
            txt = open(os.path.join(d, "case", "constant", "regionProperties")).read()
            self.assertIn("fluid       (air rod)", txt)
            self.assertIn("solid       (heater)", txt)
            self.assertFalse(os.path.exists(os.path.join(d, "case", "constant", "MRFProperties")))
            zones = open(os.path.join(d, "case", "constant", "polyMesh", "cellZones"), "rb").read()
            for n in (b"air", b"heater", b"rod"):
                self.assertIn(n, zones)

    def test_region_properties_removed_without_regions(self):
        """remeshed into the same case without regions: the regionProperties cutmesh wrote goes
        (tools would still take the case for a multi-region one); one the user wrote stays"""
        with tempfile.TemporaryDirectory() as d:
            md = write_case(d, case="case", baseCellSize=0.08)
            rp = os.path.join(d, "case", "constant", "regionProperties")
            run(md, check=False, log=lambda s: None)
            self.assertTrue(os.path.exists(rp))
            md_ = json.load(open(md))
            del md_["regions"]
            json.dump(md_, open(md, "w"))
            msgs = []
            run(md, check=False, log=msgs.append)
            self.assertFalse(os.path.exists(rp))
            self.assertTrue(any("regionProperties: removed" in m for m in msgs))
            with open(rp, "w") as f:                       # the user's own file
                f.write("regions ( fluid (air) solid (wall) );\n")
            msgs = []
            run(md, check=False, log=msgs.append)
            self.assertTrue(os.path.exists(rp))
            self.assertTrue(any("WARNING: constant/regionProperties" in m for m in msgs))

    def test_region_properties_kept_when_written_by_hand(self):
        """#82: a regionProperties the user wrote is kept when the mesh is written again with
        regions (a warning names the regions it lacks); the one cutmesh wrote is updated"""
        with tempfile.TemporaryDirectory() as d:
            md = write_case(d, case="case", baseCellSize=0.08)
            rp = os.path.join(d, "case", "constant", "regionProperties")
            run(md, check=False, log=lambda s: None)
            md_ = json.load(open(md))
            md_["regions"][1]["type"] = "fluid"                # cutmesh's own file follows the change
            json.dump(md_, open(md, "w"))
            run(md, check=False, log=lambda s: None)
            self.assertIn("fluid       (fluid rod)", open(rp).read())
            mine = "// my case\nregions ( fluid (fluid) solid (heater) );\n"
            with open(rp, "w") as f:                           # hand-written, without the rod
                f.write(mine)
            msgs = []
            run(md, check=False, log=msgs.append)
            self.assertEqual(open(rp).read(), mine)
            self.assertTrue(any("kept (not written by cutmesh)" in m and "['rod']" in m for m in msgs))
            # the type keyword fluid and names in comments do not count as region names
            with open(rp, "w") as f:
                f.write("// fluid heater rod\nregions ( fluid (air) solid (heater rod) );\n")
            msgs = []
            run(md, check=False, log=msgs.append)
            self.assertTrue(any("kept (not written by cutmesh)" in m and "['fluid']" in m for m in msgs))

    def test_default_region_type_and_no_file(self):
        """#82: defaultRegionType solid (a solid body with channels: the regions are the
        fluids); writeRegionProperties false writes no file"""
        with tempfile.TemporaryDirectory() as d:
            md = write_case(d, case="case", baseCellSize=0.08, defaultRegion="block",
                            defaultRegionType="solid")
            md_ = json.load(open(md))
            for r in md_["regions"]:
                r["type"] = "fluid"
            json.dump(md_, open(md, "w"))
            run(md, check=False, log=lambda s: None)
            txt = open(os.path.join(d, "case", "constant", "regionProperties")).read()
            self.assertIn("fluid       (heater rod)", txt)
            self.assertIn("solid       (block)", txt)
            md2 = write_case(d, case="case2", baseCellSize=0.08, writeRegionProperties=False)
            msgs = []
            run(md2, check=False, log=msgs.append)
            self.assertFalse(os.path.exists(os.path.join(d, "case2", "constant", "regionProperties")))
            self.assertTrue(any("not written (writeRegionProperties false)" in m for m in msgs))

    def test_input_errors(self):
        with tempfile.TemporaryDirectory() as d:
            write_case(d)
            base = dict(DEFAULTS, domain="duct.stl", baseCellSize=0.04, _base=d)
            for extra, msg in (
                    ({"regions": [{"name": "fluid", "box": BLOCK}]}, "used twice"),
                    ({"regions": [{"name": "h", "box": BLOCK, "cylinder": ROD}]}, "one of stl, cylinder or box"),
                    ({"regions": [{"name": "h"}]}, "one of stl, cylinder or box"),
                    ({"regions": [{"name": "h", "box": BLOCK, "type": "gas"}]}, "solid"),
                    # names go into OpenFOAM dictionaries: no directives, spaces or separators
                    ({"regions": [{"name": "h)\n#codeStream", "box": BLOCK}]}, "letters, digits"),
                    ({"regions": [{"name": "my heater", "box": BLOCK}]}, "letters, digits"),
                    ({"regions": [{"name": "1st", "box": BLOCK}]}, "letters, digits"),
                    ({"regions": [{"name": "h", "box": BLOCK}], "defaultRegion": "air;#include \"x\""},
                     "letters, digits"),
                    ({"regions": [{"name": "h", "box": BLOCK}],
                      "rotatingZones": [{"name": "r", "cylinder": ROD}]}, "not supported"),
                    ({"defaultRegionType": "gas"}, "defaultRegionType"),
                    ({"writeRegionProperties": "no"}, "writeRegionProperties")):
                with self.assertRaises(ConfigError) as cm:
                    validate_config(dict(base, **extra), None)
                self.assertIn(msg, str(cm.exception))


if __name__ == "__main__":
    unittest.main()
