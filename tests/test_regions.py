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
from pathlib import Path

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
            md_ = json.loads(Path(md).read_text())
            md_["regions"][1]["type"] = "fluid"
            Path(md).write_text(json.dumps(md_))
            run(md, check=False, log=lambda s: None)
            txt = Path(os.path.join(d, "case", "constant", "regionProperties")).read_text()
            self.assertIn("fluid       (air rod)", txt)
            self.assertIn("solid       (heater)", txt)
            self.assertFalse(os.path.exists(os.path.join(d, "case", "constant", "MRFProperties")))
            zones = Path(os.path.join(d, "case", "constant", "polyMesh", "cellZones")).read_bytes()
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
            md_ = json.loads(Path(md).read_text())
            del md_["regions"]
            Path(md).write_text(json.dumps(md_))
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
            md_ = json.loads(Path(md).read_text())
            md_["regions"][1]["type"] = "fluid"                # cutmesh's own file follows the change
            Path(md).write_text(json.dumps(md_))
            run(md, check=False, log=lambda s: None)
            self.assertIn("fluid       (fluid rod)", Path(rp).read_text())
            mine = "// my case\nregions ( fluid (fluid) solid (heater) );\n"
            with open(rp, "w") as f:                           # hand-written, without the rod
                f.write(mine)
            msgs = []
            run(md, check=False, log=msgs.append)
            self.assertEqual(Path(rp).read_text(), mine)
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
            md_ = json.loads(Path(md).read_text())
            for r in md_["regions"]:
                r["type"] = "fluid"
            Path(md).write_text(json.dumps(md_))
            run(md, check=False, log=lambda s: None)
            txt = Path(os.path.join(d, "case", "constant", "regionProperties")).read_text()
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
                    # MRF zones with regions are allowed (#81); a sliding mesh is not, and the
                    # default region holding the rotating zones must be a fluid
                    ({"regions": [{"name": "h", "box": BLOCK}],
                      "rotatingZones": [{"name": "r", "cylinder": ROD, "ami": True}]}, "not supported"),
                    ({"regions": [{"name": "h", "box": BLOCK}], "defaultRegionType": "solid",
                      "rotatingZones": [{"name": "r", "cylinder": ROD}]}, "must be a fluid"),
                    # a rotating zone named as a region (or the default region) would lose
                    # its cell zone to the region
                    ({"regions": [{"name": "h", "box": BLOCK}],
                      "rotatingZones": [{"name": "h", "cylinder": ROD}]}, "also the name of a region"),
                    ({"regions": [{"name": "h", "box": BLOCK}],
                      "rotatingZones": [{"name": "fluid", "cylinder": ROD}]}, "also the name of a region"),
                    ({"defaultRegionType": "gas"}, "defaultRegionType"),
                    ({"writeRegionProperties": "no"}, "writeRegionProperties")):
                with self.assertRaises(ConfigError) as cm:
                    validate_config(dict(base, **extra), None)
                self.assertIn(msg, str(cm.exception))


# a rotor (MRF) in the fluid between the heater block and the rod
ROTOR = {"point1": [0.78, 0.2, 0.1], "point2": [0.78, 0.2, 0.3], "radius": 0.1}


class RegionsWithMRF(unittest.TestCase):
    """regions and MRF rotating zones together (#81): the regions go to regionZones (the
    rotating cells in the default region), cellZones keeps the rotating zones, so that
    splitMeshRegions -cellZonesFileOnly regionZones leaves the rotor a cell zone of the fluid"""

    @classmethod
    def setUpClass(cls):
        from cutmesh.readfoam import read_mesh, read_cell_zone_file
        cls.tmp = tempfile.TemporaryDirectory()
        d = cls.tmp.name
        cls.msgs = []
        md = write_case(d, case="case", rotatingZones=[{"name": "rotor", "cylinder": ROTOR, "surfaceLevel": 1,
                                                        "omega": 10}],
                        decompose={"n": 3})
        run(md, check=False, log=cls.msgs.append)
        cls.case = os.path.join(d, "case")
        cls.M = read_mesh(cls.case)
        cls.parts = [read_mesh(os.path.join(cls.case, f"processor{p}")) for p in range(3)]
        cls.read_cell_zone_file = staticmethod(read_cell_zone_file)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_zone_files(self):
        cz, rz = self.M["cell_zones"], self.M["region_zones"]
        self.assertEqual(set(cz), {"rotor"})
        self.assertEqual(set(rz), {"fluid", "heater", "rod"})
        nC = int(max(self.M["owner"].max(), self.M["neighbour"].max())) + 1
        allc = np.concatenate(list(rz.values()))
        self.assertEqual(sorted(allc.tolist()), list(range(nC)))           # every cell in one region
        self.assertTrue(np.isin(cz["rotor"], rz["fluid"]).all())            # the rotor in the fluid
        self.assertGreater(len(cz["rotor"]), 100)
        for f in (("MRFProperties",), ("fluid", "MRFProperties")):     # also where the fluid reads it
            txt = Path(os.path.join(self.case, "constant", *f)).read_text()
            self.assertIn("cellZone    rotor;", txt)
        rp = Path(self.case, "constant", "regionProperties").read_text()
        self.assertIn("fluid       (fluid)", rp)
        self.assertTrue(any("-cellZonesFileOnly regionZones" in m for m in self.msgs))

    def test_decomposed(self):
        rz = self.M["region_zones"]
        for name in rz:
            per = [len(m["region_zones"][name]) for m in self.parts]
            self.assertEqual(sum(per), len(rz[name]))
            self.assertLessEqual(max(per) - min(per), 1, (name, per))      # each region cut evenly
        self.assertEqual(sum(len(m["cell_zones"]["rotor"]) for m in self.parts), len(self.M["cell_zones"]["rotor"]))

    def test_decompose_cli_reads_region_zones(self):
        # python -m cutmesh.decompose on the serial case: the regions from regionZones
        import shutil
        from cutmesh import decompose as dcm
        from cutmesh.readfoam import read_mesh
        with tempfile.TemporaryDirectory() as d:
            c = os.path.join(d, "c")
            os.makedirs(os.path.join(c, "constant"))
            shutil.copytree(os.path.join(self.case, "constant", "polyMesh"), os.path.join(c, "constant", "polyMesh"))
            shutil.copy(os.path.join(self.case, "constant", "regionProperties"), os.path.join(c, "constant"))
            self.assertEqual(dcm.main([c, "-n", "2"]), 0)
            parts = [read_mesh(os.path.join(c, f"processor{p}")) for p in range(2)]
            for name, cells in self.M["region_zones"].items():
                per = [len(m["region_zones"][name]) for m in parts]
                self.assertEqual(sum(per), len(cells))
                self.assertLessEqual(max(per) - min(per), 1, (name, per))

    def test_zone_file_with_meta_header(self):
        # splitMeshRegions writes cellZones with a meta {names (...);} block in the header
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "cellZones")
            with open(p, "w") as f:
                f.write('FoamFile\n{\n    version 2.0;\n    format ascii;\n    arch "LSB;label=32;scalar=64";\n'
                        '    class regIOobject;\n    object cellZones;\n    meta\n    {\n        names ( rotor );\n'
                        '    }\n}\n// * * * //\n\n1\n(\nrotor\n{\n    type cellZone;\n'
                        '    cellLabels List<label> 3(4 5 6);\n}\n)\n')
            z = self.read_cell_zone_file(p)
            self.assertEqual(list(z), ["rotor"])
            self.assertEqual(z["rotor"].tolist(), [4, 5, 6])

    def test_zone_file_without_list_type(self):
        # foamFormatConvert writes an ASCII zone file with bare lists: `cellLabels 3 ( 4 5 6 );`
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "cellZones")
            with open(p, "w") as f:
                f.write('FoamFile\n{\n    version 2.0;\n    format ascii;\n    class regIOobject;\n'
                        '    object cellZones;\n}\n\n1\n(\n    rotor\n    {\n        type            cellZone;\n'
                        '        cellLabels      3 ( 4 5 6 );\n    }\n)\n')
            self.assertEqual(self.read_cell_zone_file(p)["rotor"].tolist(), [4, 5, 6])
            from cutmesh.readfoam import _zone_entries
            p = os.path.join(d, "faceZones")
            with open(p, "w") as f:
                f.write('FoamFile\n{\n    version 2.0;\n    format ascii;\n    class regIOobject;\n'
                        '    object faceZones;\n}\n\n1\n(\n    itf\n    {\n        type            faceZone;\n'
                        '        faceLabels      2 ( 7 9 );\n        flipMap         2 ( 1 0 );\n    }\n)\n')
            (name, e), = _zone_entries(p)
            self.assertEqual(e["faceLabels"].tolist(), [7, 9])
            self.assertEqual(e["flipMap"].tolist(), [True, False])

    def test_rotor_in_a_region_refused(self):
        with tempfile.TemporaryDirectory() as d:
            md = write_case(d, rotatingZones=[{"name": "rotor", "cylinder": {"point1": [0.45, 0.2, 0.17],
                                                                              "point2": [0.45, 0.2, 0.23],
                                                                              "radius": 0.03}}])
            with self.assertRaises(ConfigError) as cm:
                run(md, check=False, log=lambda s: None)
            self.assertIn("must lie in the default region", str(cm.exception))


if __name__ == "__main__":
    unittest.main()
