"""A meshDict from a snappyHexMesh case: cutmesh convert and cutmesh mesh -case DIR --snappy
(v2.3.0).  The cases are written here (no OpenFOAM tutorial is copied)."""
import io
import json
import os
import sys
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from cutmesh import report                                    # noqa: E402
from cutmesh.__main__ import main as cli                      # noqa: E402
from cutmesh.config import ConfigError                        # noqa: E402
from cutmesh.geometry import write_stl_ascii                  # noqa: E402
from cutmesh.snappy import convert                            # noqa: E402
from test_refinement_box import box_tris                      # noqa: E402

try:
    import jsonschema
except ImportError:                                           # pragma: no cover
    jsonschema = None

HEAD = "FoamFile { version 2.0; format ascii; class dictionary; object %s; }\n"


def block_mesh(d, lo, hi, n, boundary=""):
    v = [(lo[0], lo[1], lo[2]), (hi[0], lo[1], lo[2]), (hi[0], hi[1], lo[2]), (lo[0], hi[1], lo[2]),
         (lo[0], lo[1], hi[2]), (hi[0], lo[1], hi[2]), (hi[0], hi[1], hi[2]), (lo[0], hi[1], hi[2])]
    with open(os.path.join(d, "system", "blockMeshDict"), "w") as f:
        f.write(HEAD % "blockMeshDict" + "convertToMeters 0.5;\n"
                "nx %d;\nvertices (%s);\n" % (n[0], " ".join("(%g %g %g)" % tuple(2 * x for x in p) for p in v)) +
                "blocks ( hex (0 1 2 3 4 5 6 7) ($nx %d %d) simpleGrading (1 1 1) );\n" % (n[1], n[2]) +
                boundary)


def snappy(d, geometry, refinement_surfaces, location, extra_cmc="", rest=""):
    with open(os.path.join(d, "system", "snappyHexMeshDict"), "w") as f:
        f.write(HEAD % "snappyHexMeshDict" + "castellatedMesh true;\nsnap true;\n" + rest +
                "geometry\n{\n%s\n}\n" % geometry +
                "castellatedMeshControls\n{\n    maxGlobalCells 2000000;\n    nCellsBetweenLevels 2;\n"
                "    refinementSurfaces { %s }\n    locationInMesh %s;\n%s}\n"
                % (refinement_surfaces, location, extra_cmc) +
                "snapControls { nSmoothPatch 3; tolerance 2.0; }\n")


def duct_case(d, layers=True):
    """the inside of a duct 2 x 1 x 1 (solids inlet, outlet, walls), a box and a sphere"""
    os.makedirs(os.path.join(d, "system")), os.makedirs(os.path.join(d, "constant", "triSurface"))
    T = box_tris([0, 0, 0], [2, 1, 1])
    x0 = np.all(np.abs(T[:, :, 0]) < 1e-12, axis=1)
    x1 = np.all(np.abs(T[:, :, 0] - 2) < 1e-12, axis=1)
    write_stl_ascii(os.path.join(d, "constant", "triSurface", "duct.stl"),
                    [("inlet", T[x0]), ("outlet", T[x1]), ("walls", T[~x0 & ~x1])])
    block_mesh(d, (-0.2, -0.2, -0.2), (2.2, 1.2, 1.2), (12, 7, 7))
    rest = ""
    if layers:
        rest = ("addLayers true;\naddLayersControls { relativeSizes true; layers { \"duct_wal.*\" { nSurfaceLayers"
                " 2; } in { nSurfaceLayers 1; expansionRatio 1.1; } } expansionRatio 1.2; finalLayerThickness"
                " 0.4; minThickness 0.1; nGrow 0; }\n"
                "meshQualityControls { #includeEtc \"caseDicts/mesh/generation/meshQualityDict\"\n"
                "    maxNonOrtho 65; maxInternalSkewness 4; maxConcave 80; }\n")
    snappy(d, """    duct.stl { type triSurfaceMesh; name duct; regions { inlet { name in; } } }
    box1 { type searchableBox; min (0.3 0.3 0.3); max (0.7 0.7 0.7); }
    ball { type searchableSphere; centre (1.5 0.5 0.5); radius 0.15; }
    disc { type searchableDisk; origin (0 0 0); normal (0 0 1); radius 0.1; }""",
           "duct { level (1 2); regions { in { level (1 1); patchInfo { type patch; } }"
           " \"out.*\" { level (1 1); patchInfo { type patch; inGroups (ports); } } } }",
           "(1.01 0.51 0.52)",
           """    features ( { file "duct.eMesh"; level 2; } );
    resolveFeatureAngle 35;
    refinementRegions
    {
        box1 { mode inside; levels ((1e15 2)); }
        ball { mode distance; levels ((0.05 2) (0.1 1)); }
        duct { mode distance; levels ((0.1 2)); }
        disc { mode inside; levels ((1 1)); }
    }
""", rest)


def body_case(d):
    """a body (one solid) in the blockMesh box: external flow"""
    os.makedirs(os.path.join(d, "system")), os.makedirs(os.path.join(d, "constant", "triSurface"))
    write_stl_ascii(os.path.join(d, "constant", "triSurface", "body.stl"),
                    [("skin", box_tris([0.8, 0.3, 0.3], [1.2, 0.7, 0.7]))])
    block_mesh(d, (0, 0, 0), (2, 1, 1), (10, 5, 5), """boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    ground { type wall; faces ((0 1 5 4)); }
);
defaultPatch { name sides; type symmetryPlane; }
""")
    snappy(d, "    body.stl { type triSurfaceMesh; name body; }", "body { level (1 1); }", "(0.2 0.1 0.1)")


class Convert(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.d = self.tmp.name

    def tearDown(self):
        self.tmp.cleanup()

    def convert(self, d):
        lines = []
        cfg, notes = convert(d, lines.append)
        return cfg, notes, lines

    def test_duct(self):
        duct_case(self.d)
        cfg, notes, lines = self.convert(self.d)
        self.assertEqual(cfg["domain"], "constant/triSurface/duct.stl")
        self.assertAlmostEqual(cfg["baseCellSize"], 0.2)             # (2.4 x 0.5) / 12 * 2... = 0.2
        # snappyHexMesh's patch names: surface_region, or the region's name in geometry
        self.assertEqual(cfg["patchNames"], {"inlet": "in", "outlet": "duct_outlet", "walls": "duct_walls"})
        self.assertEqual(cfg["patchGroups"], {"duct_outlet": ["ports"]})
        self.assertEqual(cfg["patchTypes"], {"in": "patch", "duct_outlet": "patch"})
        self.assertEqual(cfg["surfaceRefinement"], {"in": 1, "duct_outlet": 1, "duct_walls": 1})
        self.assertEqual(cfg["featureRefinement"], {"duct_walls": 2})
        self.assertEqual(cfg["featureLevel"], 2)
        self.assertEqual(cfg["featureAngle"], 35)
        self.assertEqual(cfg["bufferLayers"], 2)
        self.assertEqual(cfg["refinementRegions"], [
            {"box": {"min": [0.3, 0.3, 0.3], "max": [0.7, 0.7, 0.7]}, "level": 2},
            {"sphere": {"centre": [1.5, 0.5, 0.5], "radius": 0.15}, "level": 2, "mode": "distance", "distance": 0.05},
            {"sphere": {"centre": [1.5, 0.5, 0.5], "radius": 0.15}, "level": 1, "mode": "distance", "distance": 0.1}])
        # a distance from a surface of the boundary: distanceRefinement of its patches
        self.assertEqual(cfg["distanceRefinement"], [{"patches": ["in", "duct_outlet", "duct_walls"],
                                                      "levels": [[0.1, 2]]}])
        self.assertEqual(cfg["addLayers"], {"patches": ["duct_walls", "in"], "relativeSizes": True,
                                            "expansionRatio": 1.2, "finalLayerThickness": 0.4, "minThickness": 0.1,
                                            "nLayers": 2, "patchLayers": {"in": {"nLayers": 1, "expansionRatio": 1.1}}})
        self.assertEqual(cfg["meshQuality"], {"maxNonOrtho": 65.0, "maxSkewness": 4.0})
        # what is not converted, with the file and the line
        lost = [n for n in notes if not n["converted"]]
        self.assertEqual(len(lost), 1)
        self.assertRegex(lost[0]["where"], r"^system/snappyHexMeshDict:\d+ disc$")
        self.assertIn("searchableDisk is not converted", lost[0]["message"])
        self.assertTrue(any(s.startswith("WARNING: convert: system/snappyHexMeshDict:") for s in lines))
        self.assertEqual(report.classify([s for s in lines if "WARNING" in s][0])[0], "convert.notConverted")
        text = " | ".join(cfg["//convert"])
        for s in ("#includeEtc: caseDicts/mesh/generation/meshQualityDict is not read", "maxGlobalCells",
                  "snapControls", "nGrow", "maxConcave", ".eMesh files are not read"):
            self.assertIn(s, text)

    def test_external(self):
        body_case(self.d)
        cfg, notes, _ = self.convert(self.d)
        self.assertNotIn("domain", cfg)
        self.assertEqual(cfg["externalFlow"], {
            "box": {"min": [0, 0, 0], "max": [2, 1, 1]}, "bodies": ["constant/triSurface/body.stl"],
            "seed": [0.2, 0.1, 0.1],
            "names": {"xmin": "inlet", "xmax": "outlet", "ymin": "ground", "ymax": "sides", "zmin": "sides",
                      "zmax": "sides"}})
        self.assertEqual(cfg["patchNames"], {"skin": "body"})
        self.assertEqual(cfg["patchTypes"], {"ground": "wall", "sides": "symmetryPlane"})
        self.assertEqual(cfg["baseCellSize"], 0.2)
        self.assertIs(cfg["keepEmptyPatches"], False)          # as snappyHexMesh (keepPatches false)
        self.assertNotIn("addLayers", cfg)
        self.assertEqual([n for n in notes if not n["converted"]], [])

    def test_external_default_patch_only(self):
        # boundary (): every side of the box is defaultPatch, with its name and type
        body_case(self.d)
        block_mesh(self.d, (0, 0, 0), (2, 1, 1), (10, 5, 5), "boundary ();\ndefaultPatch { name outer; type wall; }\n")
        cfg, _, _ = self.convert(self.d)
        self.assertEqual(cfg["externalFlow"]["names"], {s: "outer" for s in
                                                        ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")})
        self.assertEqual(cfg["patchTypes"], {"outer": "wall"})

    def test_external_box_groups(self):
        # inGroups of the blockMesh patches (and of defaultPatch) become patchGroups
        body_case(self.d)
        block_mesh(self.d, (0, 0, 0), (2, 1, 1), (10, 5, 5), """boundary
(
    inlet { type patch; inGroups (ports); faces ((0 4 7 3)); }
    outlet { type patch; inGroups (ports outflow); faces ((1 2 6 5)); }
);
defaultPatch { name sides; type wall; inGroups (farfield); }
""")
        cfg, notes, _ = self.convert(self.d)
        self.assertEqual(cfg["patchGroups"], {"inlet": ["ports"], "outlet": ["ports", "outflow"],
                                              "sides": ["farfield"]})
        self.assertEqual([n for n in notes if not n["converted"]], [])

    def test_types_and_groups_are_words(self):
        # a type or group that is not a word (it would be written into boundary as it is) is not converted
        duct_case(self.d, layers=False)
        p = os.path.join(self.d, "system", "snappyHexMeshDict")
        with open(p) as f:
            text = f.read()
        text = text.replace('patchInfo { type patch; inGroups (ports); }',
                            'patchInfo { type "patch; #codeStream { code #{ #}; }"; inGroups ("a;b"); }')
        with open(p, "w") as f:
            f.write(text)
        cfg, notes, _ = self.convert(self.d)
        self.assertNotIn("duct_outlet", cfg["patchTypes"])
        self.assertNotIn("patchGroups", cfg)
        lost = [n["message"] for n in notes if not n["converted"]]
        self.assertTrue(any("type 'patch; #codeStream" in m and "is not an OpenFOAM word" in m for m in lost), lost)
        self.assertTrue(any("inGroups 'a;b' of duct_outlet is not an OpenFOAM word" in m for m in lost), lost)

    def test_coupled_surface_patch_not_converted(self):
        # a cyclic patchInfo of a surface needs its neighbour and transform: reported, type patch
        duct_case(self.d, layers=False)
        p = os.path.join(self.d, "system", "snappyHexMeshDict")
        with open(p) as f:
            text = f.read()
        text = text.replace('patchInfo { type patch; inGroups (ports); }',
                            'patchInfo { type cyclic; neighbourPatch in; inGroups (ports); }')
        with open(p, "w") as f:
            f.write(text)
        cfg, notes, _ = self.convert(self.d)
        self.assertEqual(cfg["patchTypes"]["duct_outlet"], "patch")
        lost = [n["message"] for n in notes if not n["converted"]]
        self.assertTrue(any("type cyclic of duct_outlet needs entries that are not converted" in m
                            for m in lost), lost)

    def test_external_domain_not_a_box(self):
        # a skewed block, or curved edges: the box around it is used, with a warning
        body_case(self.d)
        bm = os.path.join(self.d, "system", "blockMeshDict")
        with open(bm) as f:
            text = f.read()
        with open(bm, "w") as f:
            f.write(text.replace("(4 2 0)", "(5 2 0)", 1))
        cfg, notes, _ = self.convert(self.d)
        lost = [n["message"] for n in notes if not n["converted"]]
        self.assertTrue(any("the blockMesh domain is not a box (the blocks fill 0.8333 of their bounding box)" in m for m in lost), lost)
        with open(bm, "w") as f:
            f.write(text.replace("boundary", "edges ( arc 0 1 (1 -0.2 0) );\nboundary", 1))
        cfg, notes, _ = self.convert(self.d)
        lost = [n["message"] for n in notes if not n["converted"]]
        self.assertTrue(any("not a box (edges curves the blocks)" in m for m in lost), lost)
        with open(bm, "w") as f:
            f.write(text)
        cfg, notes, _ = self.convert(self.d)
        self.assertFalse(any("not a box" in n["message"] for n in notes))

    def test_patch_names_are_words(self):
        # a blockMesh patch name that is not a word would go into boundary as it is: an error
        body_case(self.d)
        bm = os.path.join(self.d, "system", "blockMeshDict")
        with open(bm) as f:
            text = f.read()
        with open(bm, "w") as f:
            f.write(text.replace("inlet { type patch;", '"in;let" { type patch;'))
        with self.assertRaisesRegex(ConfigError, "the patch name 'in;let' is not an OpenFOAM word"):
            self.convert(self.d)
        from cutmesh.config import validate_config
        from cutmesh.mesher import DEFAULTS
        cfg = dict(DEFAULTS, externalFlow={"box": {"min": [0, 0, 0], "max": [1, 1, 1]}, "bodies": [],
                                           "seed": [0.5, 0.5, 0.5], "names": {"xmin": "a b"}}, baseCellSize=0.1)
        with self.assertRaisesRegex(ConfigError, "externalFlow.names.xmin must be a patch name"):
            validate_config(cfg)

    def test_body_solid_named_like_box_patch(self):
        # the solid inlet of the body and the blockMesh patch inlet would make one patch
        body_case(self.d)
        write_stl_ascii(os.path.join(self.d, "constant", "triSurface", "body.stl"),
                        [("inlet", box_tris([0.8, 0.3, 0.3], [1.2, 0.7, 0.7]))])
        cfg, notes, _ = self.convert(self.d)
        lost = [n["message"] for n in notes if not n["converted"]]
        self.assertTrue(any("the solid 'inlet' of body (patch body) and the blockMesh patch inlet have one name"
                            in m for m in lost), lost)

    def test_zone_inside_or_not(self):
        # cellZoneInside outside, or an insidePoint outside: the zone is not the inside, not converted
        duct_case(self.d, layers=False)
        p = os.path.join(self.d, "system", "snappyHexMeshDict")
        with open(p) as f:
            text = f.read()
        for zone, region in (("cellZoneInside outside;", False), ("cellZoneInside insidePoint; insidePoint "
                             "(0.5 0.5 0.5);", True), ("cellZoneInside insidePoint; insidePoint (0.1 0.1 0.1);",
                             False), ("cellZoneInside insidePoint; insidePoints ((0.4 0.4 0.4) (0.6 0.6 0.6));",
                             True), ("cellZoneInside insidePoint; insidePoints ((0.4 0.4 0.4) (0.9 0.6 0.6));",
                             False)):
            with open(p, "w") as f:
                f.write(text.replace("refinementSurfaces { ", "refinementSurfaces { box1 { level (1 1); "
                                     "cellZone porous; %s } " % zone))
            cfg, notes, _ = self.convert(self.d)
            self.assertEqual("regions" in cfg, region, zone)
            lost = [n["message"] for n in notes if not n["converted"]]
            if not region:
                self.assertTrue(any("cellZone porous" in m and "not converted" in m for m in lost), lost)

    def test_block_zones_not_converted(self):
        # a cellZone of a blockMesh block has no counterpart: reported
        body_case(self.d)
        bm = os.path.join(self.d, "system", "blockMeshDict")
        with open(bm) as f:
            text = f.read()
        with open(bm, "w") as f:
            f.write(text.replace("hex (0 1 2 3 4 5 6 7) (", "hex (0 1 2 3 4 5 6 7) fluid ("))
        cfg, notes, _ = self.convert(self.d)
        self.assertAlmostEqual(cfg["baseCellSize"], 0.2)
        lost = [n["message"] for n in notes if not n["converted"]]
        self.assertTrue(any("the cellZone fluid of the blocks is not converted" in m for m in lost), lost)

    def test_domain_out_of_skewed_blocks(self):
        # a skewed block: the surface (0..2 x 0..1 x 0..1) within its bounds, clipped by it or not
        duct_case(self.d, layers=False)

        def skewed(x0, x1, k):          # x0 + k y <= x <= x1 + k y, y and z in [-0.2, 1.2]
            v = [((x0, x1)[i] + k * y, y, z) for z in (-0.2, 1.2) for (y, i) in ((-0.2, 0), (-0.2, 1), (1.2, 1), (1.2, 0))]
            with open(os.path.join(self.d, "system", "blockMeshDict"), "w") as f:
                f.write(HEAD % "blockMeshDict" + "vertices (%s);\n" % " ".join("(%g %g %g)" % p for p in v) +
                        "blocks ( hex (0 1 2 3 4 5 6 7) (12 7 7) simpleGrading (1 1 1) );\n")
            cfg, notes, _ = self.convert(self.d)
            return [n["message"] for n in notes if not n["converted"]]
        lost = skewed(-0.2, 2.2, 0.5)                  # at y = 1: 0.3 <= x, the surface reaches x = 0
        self.assertTrue(any("the surface reaches out of the blockMesh blocks (the blocks fill" in m for m in lost), lost)
        lost = skewed(-0.5, 2.3, 0.2)                  # the surface in the block
        self.assertFalse(any("blockMesh b" in m for m in lost), lost)

    def test_domain_beyond_box_and_default_region(self):
        # a domain surface longer than the blockMesh box (snappyHexMesh clips it there): reported
        duct_case(self.d, layers=False)
        block_mesh(self.d, (0.5, -0.2, -0.2), (1.5, 1.2, 1.2), (5, 7, 7))
        cfg, notes, _ = self.convert(self.d)
        lost = [n["message"] for n in notes if not n["converted"]]
        self.assertTrue(any("the surface reaches beyond the blockMesh box" in m for m in lost), lost)
        # a cellZone named fluid: the cells outside the regions get another name
        p = os.path.join(self.d, "system", "snappyHexMeshDict")
        with open(p) as f:
            text = f.read()
        with open(p, "w") as f:
            f.write(text.replace("refinementSurfaces { ", "refinementSurfaces { box1 { level (1 1); cellZone fluid; } "))
        cfg, notes, _ = self.convert(self.d)
        self.assertEqual(cfg["regions"][0]["name"], "fluid")
        self.assertEqual(cfg["defaultRegion"], "fluid0")
        from cutmesh.config import validate_config
        from cutmesh.mesher import DEFAULTS
        cwd = os.getcwd()
        os.chdir(self.d)                              # (the paths of the meshDict are relative to the case)
        try:
            validate_config(dict(DEFAULTS, **{k: v for k, v in cfg.items() if not k.startswith("//")}))
        finally:
            os.chdir(cwd)

    def test_patch_layers_first_and_final(self):
        # a patch entry with firstLayerThickness and finalLayerThickness: firstLayerThickness is used
        duct_case(self.d)
        p = os.path.join(self.d, "system", "snappyHexMeshDict")
        with open(p) as f:
            text = f.read()
        with open(p, "w") as f:
            f.write(text.replace("in { nSurfaceLayers 1; expansionRatio 1.1; }",
                                 "in { nSurfaceLayers 3; firstLayerThickness 0.1; finalLayerThickness 0.4; }"))
        cfg, notes, _ = self.convert(self.d)
        self.assertEqual(cfg["addLayers"]["nLayers"], 3)          # (2 and 3 once each: the more)
        self.assertEqual(cfg["addLayers"]["patchLayers"]["in"], {"firstLayerThickness": 0.1})
        self.assertTrue(any(n["where"].endswith("layers in") and "firstLayerThickness is used" in n["message"]
                            for n in notes), notes)
        from cutmesh.config import validate_config
        from cutmesh.mesher import DEFAULTS
        cwd = os.getcwd()
        os.chdir(self.d)
        try:
            validate_config(dict(DEFAULTS, **{k: v for k, v in cfg.items() if not k.startswith("//")}))
        finally:
            os.chdir(cwd)

    def test_legacy_block_mesh_dict_includes(self):
        # constant/polyMesh/blockMeshDict, with an include from system/: in the case, read
        duct_case(self.d, layers=False)
        os.makedirs(os.path.join(self.d, "constant", "polyMesh"))
        src = os.path.join(self.d, "system", "blockMeshDict")
        with open(src) as f:
            text = f.read()
        os.remove(src)
        with open(os.path.join(self.d, "system", "nx"), "w") as f:
            f.write("nx 12;\n")
        with open(os.path.join(self.d, "constant", "polyMesh", "blockMeshDict"), "w") as f:
            f.write(text.replace("nx 12;\n", '#include "../../system/nx"\n'))
        cfg, notes, _ = self.convert(self.d)
        self.assertAlmostEqual(cfg["baseCellSize"], 0.2)

    def test_single_region_name_false(self):
        # singleRegionName false: surface_region also for a surface of one region
        body_case(self.d)
        snappy(self.d, "    body.stl { type triSurfaceMesh; name body; }", "body { level (1 1); }", "(0.2 0.1 0.1)",
               rest="singleRegionName false;\n")
        cfg, notes, _ = self.convert(self.d)
        self.assertEqual(cfg["patchNames"], {"skin": "body_skin"})
        self.assertEqual(cfg["surfaceRefinement"], {"body_skin": 1})

    def test_surface_file_absolute_in_the_case(self):
        # an absolute name of a file in the case: the meshDict names it relative to the case
        body_case(self.d)
        path = os.path.join(os.path.abspath(self.d), "constant", "triSurface", "body.stl")
        snappy(self.d, "    \"%s\" { type triSurfaceMesh; name body; }" % path, "body { level (1 1); }",
               "(0.2 0.1 0.1)")
        cfg, notes, _ = self.convert(self.d)
        self.assertEqual(cfg["externalFlow"]["bodies"], ["constant/triSurface/body.stl"])

    @unittest.skipUnless(hasattr(os, "symlink") and os.name != "nt", "symbolic links")
    def test_dictionaries_in_the_case(self):
        # system/snappyHexMeshDict or the blockMeshDict a symbolic link out of the case: not read
        case = os.path.join(self.d, "case")
        duct_case(case, layers=False)
        for rel in ("system/snappyHexMeshDict", "system/blockMeshDict"):
            p = os.path.join(case, rel)
            out = os.path.join(self.d, os.path.basename(rel))
            os.replace(p, out)
            os.symlink(out, p)
            with self.assertRaisesRegex(ConfigError, rel + ": the file is outside the case"):
                self.convert(case)
            os.remove(p)
            os.replace(out, p)
        # a link in the case is read
        os.replace(os.path.join(case, "system", "blockMeshDict"), os.path.join(case, "system", "bm"))
        os.symlink("bm", os.path.join(case, "system", "blockMeshDict"))
        self.convert(case)

    def test_surface_files_in_the_case(self):
        # a surface file out of the case (../, or a link) is not read
        body_case(self.d)
        with tempfile.TemporaryDirectory() as out:
            src = os.path.join(self.d, "constant", "triSurface", "body.stl")
            os.replace(src, os.path.join(out, "body.stl"))
            os.symlink(os.path.join(out, "body.stl"), src)
            with self.assertRaisesRegex(ConfigError, "the surface file body.stl is outside the case"):
                self.convert(self.d)
            os.remove(src)
            rel = os.path.relpath(os.path.join(out, "body"), os.path.join(self.d, "constant", "triSurface"))
            snappy(self.d, "    %s.stl { type triSurfaceMesh; name body; }" % rel, "body { level (1 1); }",
                   "(0.2 0.1 0.1)")
            with self.assertRaisesRegex(ConfigError, "is outside the case"):
                self.convert(self.d)

    def test_domain_parts_apart(self):
        # a second closed part beside the duct: only the part around the point is snappyHexMesh's fluid
        duct_case(self.d, layers=False)
        stl = os.path.join(self.d, "constant", "triSurface", "duct.stl")
        with open(stl) as f:
            text = f.read()
        # a part inside the duct (a hole in the fluid) is not apart
        write_stl_ascii(os.path.join(self.d, "x.stl"), [("hole", box_tris([0.2, 0.2, 0.2], [0.4, 0.4, 0.4]))])
        with open(os.path.join(self.d, "x.stl")) as f:
            hole = f.read()
        with open(stl, "w") as f:
            f.write(text + hole)
        cfg, notes, _ = self.convert(self.d)
        self.assertFalse(any("apart from" in n["message"] for n in notes))
        write_stl_ascii(os.path.join(self.d, "x.stl"), [("other", box_tris([0, 1.5, 0], [2, 2.5, 1]))])
        with open(os.path.join(self.d, "x.stl")) as f:
            other = f.read()
        with open(stl, "w") as f:
            f.write(text + other)
        block_mesh(self.d, (-0.2, -0.2, -0.2), (2.2, 2.7, 1.2), (12, 15, 7))
        cfg, notes, _ = self.convert(self.d)
        lost = [n["message"] for n in notes if not n["converted"]]
        self.assertTrue(any("1 closed part(s) of the surface lie apart from the one around locationInMesh" in m
                            for m in lost), lost)

    def test_external_box_sides_not_converted(self):
        # a side split between two patches, and a cyclic pair: reported, not passed on half done
        body_case(self.d)
        with open(os.path.join(self.d, "system", "blockMeshDict"), "w") as f:
            f.write(HEAD % "blockMeshDict" + """vertices ((0 0 0) (2 0 0) (2 0.5 0) (0 0.5 0) (0 0 1) (2 0 1)
    (2 0.5 1) (0 0.5 1) (2 1 0) (0 1 0) (2 1 1) (0 1 1));
blocks ( hex (0 1 2 3 4 5 6 7) (10 3 5) simpleGrading (1 1 1) hex (3 2 8 9 7 6 10 11) (10 2 5) simpleGrading (1 1 1) );
boundary
(
    inletLow { type patch; faces ((0 4 7 3)); }
    inletHigh { type patch; faces ((3 7 11 9)); }
    front { type cyclic; neighbourPatch back; faces ((0 1 5 4)); }
    back { type cyclic; neighbourPatch front; faces ((9 11 10 8)); }
);
defaultPatch { name sides; type wall; }
""")
        cfg, notes, lines = self.convert(self.d)
        names = cfg["externalFlow"]["names"]
        self.assertEqual((names["xmin"], names["ymin"], names["ymax"]), ("inletHigh", "front", "back"))
        self.assertEqual(cfg["patchTypes"], {"sides": "wall"})
        lost = [n["message"] for n in notes if not n["converted"]]
        self.assertEqual(len(lost), 3, lost)
        self.assertIn("the side xmin of the box is split between the patches inletLow, inletHigh: "
                      "here all of it is inletHigh", lost[0])
        self.assertTrue(all("type cyclic needs entries that are not converted" in m for m in lost[1:]))
        self.assertTrue(all(report.classify(s)[0] == "convert.notConverted" for s in lines if "WARNING" in s))
        # the upper half of xmin left to defaultPatch: split too
        bm = os.path.join(self.d, "system", "blockMeshDict")
        with open(bm) as f:
            text = f.read()
        with open(bm, "w") as f:
            f.write(text.replace("    inletHigh { type patch; faces ((3 7 11 9)); }\n", "")
                    .replace("type cyclic; neighbourPatch back;", "type patch;")
                    .replace("type cyclic; neighbourPatch front;", "type patch;"))
        cfg, notes, lines = self.convert(self.d)
        self.assertEqual(cfg["externalFlow"]["names"]["xmin"], "inletLow")
        lost = [n["message"] for n in notes if not n["converted"]]
        self.assertEqual(len(lost), 1, lost)
        self.assertIn("the side xmin of the box is split between the patches inletLow, sides: "
                      "here all of it is inletLow", lost[0])
        # the faces in any order (blockMesh takes a face by its vertices): (0 4 3 7) is (0 4 7 3)
        from cutmesh.snappy import _plane_area
        self.assertAlmostEqual(_plane_area(np.array([[0, 0], [0, 1], [0.5, 0], [0.5, 1]])), 0.5)
        with open(bm) as f:
            text = f.read()
        with open(bm, "w") as f:
            f.write(text.replace("inletLow { type patch; faces ((0 4 7 3)); }",
                                 "inletLow { type patch; faces ((0 4 3 7) (3 7 11 9)); }"))
        cfg, notes, lines = self.convert(self.d)
        self.assertEqual([n for n in notes if not n["converted"]], [])

    def test_region_key_matching_several_geometries(self):
        # a regular-expression key of refinementRegions: every geometry it matches (and no later key)
        duct_case(self.d, layers=False)
        p = os.path.join(self.d, "system", "snappyHexMeshDict")
        with open(p) as f:
            text = f.read()
        text = text.replace("disc { type searchableDisk; origin (0 0 0); normal (0 0 1); radius 0.1; }",
                            "box2 { type searchableBox; min (1.2 0.2 0.2); max (1.4 0.4 0.4); }\n"
                            "    box3 { type searchableBox; min (0.1 0.1 0.1); max (0.2 0.2 0.2); }")
        text = text.replace("box1 { mode inside; levels ((1e15 2)); }",
                            '"box.*" { mode inside; levels ((1e15 2)); } box3 { mode inside; levels ((1e15 1)); }')
        text = text.replace("disc { mode inside; levels ((1 1)); }", "")
        with open(p, "w") as f:
            f.write(text)
        cfg, notes, _ = self.convert(self.d)
        boxes = [r for r in cfg["refinementRegions"] if "box" in r]
        self.assertEqual(boxes, [
            {"box": {"min": [0.3, 0.3, 0.3], "max": [0.7, 0.7, 0.7]}, "level": 2},
            {"box": {"min": [1.2, 0.2, 0.2], "max": [1.4, 0.4, 0.4]}, "level": 2},
            {"box": {"min": [0.1, 0.1, 0.1], "max": [0.2, 0.2, 0.2]}, "level": 1}])
        self.assertEqual([n for n in notes if not n["converted"]], [])
        # a quoted key is a pattern too: a later pattern that matches the name wins over it
        with open(p, "w") as f:
            f.write(text.replace('"box.*" {', '"box1" { mode inside; levels ((1e15 4)); } "box.*" {'))
        cfg, notes, _ = self.convert(self.d)
        levels = [r["level"] for r in cfg["refinementRegions"] if r.get("box", {}).get("min") == [0.3, 0.3, 0.3]]
        self.assertEqual(levels, [2])

    def test_surface_not_closed_around_the_point(self):
        # an open sheet across the box (terrain) and the body: a body too, filled around from
        # locationInMesh (v2.4.0; before, the sheet was left out with a warning)
        body_case(self.d)
        sheet = np.array([[[-1, -1, 0.15], [3, -1, 0.15], [3, 2, 0.15]], [[-1, -1, 0.15], [3, 2, 0.15], [-1, 2, 0.15]]])
        write_stl_ascii(os.path.join(self.d, "constant", "triSurface", "terrain.stl"), [("t", sheet)])
        p = os.path.join(self.d, "system", "snappyHexMeshDict")
        with open(p) as f:
            s = f.read()
        s = s.replace("    body.stl {", "    terrain.stl { type triSurfaceMesh; name terrain; }\n    body.stl {")
        s = s.replace("body { level (1 1); }", "body { level (1 1); } terrain { level (2 2); }")
        with open(p, "w") as f:
            f.write(s)
        cfg, notes, _ = self.convert(self.d)
        self.assertEqual(sorted(cfg["externalFlow"]["bodies"]),
                         ["constant/triSurface/body.stl", "constant/triSurface/terrain.stl"])
        self.assertEqual(cfg["externalFlow"]["method"], "fill")
        self.assertEqual(cfg["externalFlow"]["seed"], [0.2, 0.1, 0.1])
        self.assertEqual(cfg["surfaceRefinement"]["terrain"], 2)
        self.assertEqual([n for n in notes if not n["converted"]], [])
        kept = {n["where"].split()[-1]: n["message"] for n in notes}
        self.assertIn("a body of externalFlow with method fill", kept["terrain"])

    def test_zones_and_surfaces_inside_the_domain(self):
        duct_case(self.d, layers=False)
        write_stl_ascii(os.path.join(self.d, "constant", "triSurface", "rotor.stl"),
                        [("r", box_tris([1.3, 0.3, 0.3], [1.7, 0.7, 0.7]))])
        write_stl_ascii(os.path.join(self.d, "constant", "triSurface", "pin.stl"),
                        [("p", box_tris([0.2, 0.1, 0.1], [0.3, 0.2, 0.2]))])
        write_stl_ascii(os.path.join(self.d, "constant", "triSurface", "baffle.stl"),
                        [("b", box_tris([0.5, 0.1, 0.1], [0.6, 0.2, 0.2]))])
        p = os.path.join(self.d, "system", "snappyHexMeshDict")
        with open(p) as f:
            s = f.read()
        s = s.replace("    duct.stl {", "    rotor.stl { type triSurfaceMesh; name rotor; }\n"
                      "    pin.stl { type triSurfaceMesh; name pin; }\n"
                      "    baffle.stl { type triSurfaceMesh; name baffle; }\n    duct.stl {")
        s = s.replace("refinementSurfaces { ", "refinementSurfaces { rotor { level (1 1); faceZone rotor; cellZone"
                      " rotor; cellZoneInside inside; } pin { level (2 2); } baffle { level (1 1); faceZone b; } "
                      "box1 { level (2 3); cellZone porous; } ball { level (1 1); cellZone bead; } ")
        with open(p, "w") as f:
            f.write(s)
        cfg, notes, _ = self.convert(self.d)
        # the regions keep the level of their surface (the min); a sphere is not a region shape
        self.assertEqual(cfg["regions"], [
            {"name": "rotor", "stl": "constant/triSurface/rotor.stl", "surfaceLevel": 1},
            {"name": "porous", "box": {"min": [0.3, 0.3, 0.3], "max": [0.7, 0.7, 0.7]}, "surfaceLevel": 2}])
        lost = {n["where"].split()[-1]: n["message"] for n in notes if not n["converted"]}
        self.assertIn("the cellZone bead of a searchableSphere is not converted", lost["ball"])
        # the faceZone of a region is rotor_interface in cutmesh: another name is reported
        self.assertIn("the faceZone rotor of the cellZone rotor is named rotor_interface here", lost["rotor"])
        # two surfaces of one cellZone: the second is reported, one region
        with open(p) as f:
            s2 = f.read()
        with open(p, "w") as f:
            f.write(s2.replace("pin { level (2 2); }", "pin { level (2 2); cellZone rotor; }"))
        cfg, notes, _ = self.convert(self.d)
        self.assertEqual([r["name"] for r in cfg["regions"]], ["rotor", "porous"])
        lost = {n["where"].split()[-1]: n["message"] for n in notes if not n["converted"]}
        self.assertIn("the cellZone rotor is also that of another surface", lost["pin"])
        with open(p, "w") as f:
            f.write(s2)
        # faceType baffle / boundary: the faces of a region are internal here
        with open(p) as f:
            s2 = f.read()
        with open(p, "w") as f:
            f.write(s2.replace("faceZone rotor; cellZone rotor;", "faceZone rotor_interface; faceType baffle; "
                               "cellZone rotor;"))
        cfg, notes, _ = self.convert(self.d)
        lost = {n["where"].split()[-1]: n["message"] for n in notes if not n["converted"]}
        self.assertIn("faceType baffle of the faceZone rotor_interface is not converted", lost["rotor"])
        self.assertIn("a baffle", lost["baffle"])
        self.assertIn("inside the domain surface duct", lost["pin"])
        self.assertNotIn("pin", cfg["surfaceRefinement"])

    def test_errors(self):
        with self.assertRaisesRegex(ConfigError, "no system/snappyHexMeshDict"):
            convert(self.d, lambda s: None)
        duct_case(self.d)
        os.remove(os.path.join(self.d, "system", "blockMeshDict"))
        with self.assertRaisesRegex(ConfigError, "no system/blockMeshDict"):
            convert(self.d, lambda s: None)
        block_mesh(self.d, (-0.2, -0.2, -0.2), (2.2, 1.2, 1.2), (12, 7, 7))
        os.rename(os.path.join(self.d, "constant", "triSurface", "duct.stl"),
                  os.path.join(self.d, "constant", "triSurface", "duct2.stl"))
        with self.assertRaisesRegex(ConfigError, r"snappyHexMeshDict:\d+ duct.stl: no file duct.stl in "
                                                 r"constant/triSurface"):
            convert(self.d, lambda s: None)
        # an OpenFOAM dictionary that cannot be read: its file and line
        with open(os.path.join(self.d, "system", "snappyHexMeshDict"), "a") as f:
            f.write("\nx #calc \"1 + 2\";\n")
        with self.assertRaisesRegex(ConfigError, r"snappyHexMeshDict:\d+: #calc is not supported"):
            convert(self.d, lambda s: None)


def run_cli(*args):
    out, err = io.StringIO(), io.StringIO()
    with redirect_stdout(out), redirect_stderr(err):
        rc = cli(list(args))
    return rc, out.getvalue(), err.getvalue()


class CLI(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.d = self.tmp.name

    def tearDown(self):
        self.tmp.cleanup()

    def json_of(self, *args):
        rc, out, err = run_cli(*args, "--json")
        rep = json.loads(out)
        self.assertEqual(rep["exitCode"], rc, err)
        if jsonschema is not None:
            jsonschema.validate(rep, report.REPORT_SCHEMA)
        return rc, rep

    def test_convert_and_mesh(self):
        case = os.path.join(self.d, "case")
        duct_case(case)
        rc, rep = self.json_of("convert", "-case", case)
        self.assertEqual(rc, 0)
        self.assertEqual(rep["command"], "convert")
        self.assertEqual(rep["status"], "warn")                 # the disc
        self.assertEqual([w["code"] for w in rep["warnings"]], ["convert.notConverted"])
        md = os.path.join(case, "meshDict.json")
        self.assertEqual(rep["convert"]["file"], os.path.abspath(md))
        with open(md) as f:
            written = json.load(f)
        self.assertEqual(written, rep["convert"]["meshDict"])
        # not over an existing file without --force
        rc, rep = self.json_of("convert", "-case", case)
        self.assertEqual(rc, 1)
        self.assertIn("exists", rep["errors"][0]["message"])
        # mesh --snappy: the same mesh as meshing the meshDict convert writes, with the snappyHexMesh
        # patch names
        rc, rep = self.json_of("mesh", "-case", case, "--snappy", "--no-report")
        self.assertEqual(rc, 0)
        self.assertEqual([p["name"] for p in rep["mesh"]["patches"]], ["in", "duct_outlet", "duct_walls"])
        self.assertEqual([p["type"] for p in rep["mesh"]["patches"]], ["patch", "patch", "wall"])
        self.assertEqual(rep["quality"]["nNegVol"], 0)
        self.assertEqual(rep["convert"]["meshDict"], written)
        self.assertIn("convert.notConverted", [w["code"] for w in rep["warnings"]])
        self.assertEqual(rep["layers"]["patches"]["duct_walls"]["coverage"]["full"] > 0.9, True)
        mesh_files = ("points", "faces", "owner", "neighbour", "boundary")
        before = {}
        for fn in mesh_files:
            with open(os.path.join(case, "constant", "polyMesh", fn), "rb") as f:
                before[fn] = f.read()
        rc2, out, err = run_cli("mesh", md, "--no-report")
        self.assertEqual(rc2, 0, err)
        for fn in mesh_files:
            with open(os.path.join(case, "constant", "polyMesh", fn), "rb") as f:
                self.assertEqual(f.read(), before[fn], fn)

    @unittest.skipUnless(hasattr(os, "symlink") and os.name != "nt", "symbolic links")
    def test_output_symlink_not_followed(self):
        # CASE/meshDict.json a symbolic link (to a file, or dangling): not written, the target unchanged
        case = os.path.join(self.d, "case")
        body_case(case)
        md = os.path.join(case, "meshDict.json")
        target = os.path.join(self.d, "victim.txt")
        with open(target, "w") as f:
            f.write("keep")
        os.symlink(target, md)
        for force in ((), ("--force",)):
            rc, rep = self.json_of("convert", "-case", case, *force)
            self.assertEqual(rc, 1)
            self.assertIn("symbolic link", rep["errors"][0]["message"])
        with open(target) as f:
            self.assertEqual(f.read(), "keep")
        os.remove(md)
        dangling = os.path.join(self.d, "made.txt")
        os.symlink(dangling, md)
        rc, rep = self.json_of("convert", "-case", case)
        self.assertEqual(rc, 1)
        self.assertFalse(os.path.exists(dangling))
        # a plain file: written over with --force, and no temporary file left
        os.remove(md)
        rc, rep = self.json_of("convert", "-case", case)
        self.assertEqual(rc, 0)
        rc, rep = self.json_of("convert", "-case", case, "--force")
        self.assertEqual(rc, 0)
        self.assertFalse(os.path.islink(md))
        self.assertEqual([f for f in os.listdir(case) if f.endswith(".tmp")], [])

    def test_output_elsewhere(self):
        case = os.path.join(self.d, "case")
        body_case(case)
        out = os.path.join(self.d, "other", "m.json")
        rc, _, err = run_cli("convert", "-case", case, "-o", out)
        self.assertEqual(rc, 0, err)
        with open(out) as f:
            cfg = json.load(f)
        self.assertEqual(cfg["externalFlow"]["bodies"], ["../case/constant/triSurface/body.stl"])
        self.assertEqual(cfg["case"], "../case")
        rc, rep = self.json_of("validate", out)
        self.assertEqual(rc, 0)

    def test_usage(self):
        rc, _, err = run_cli("convert")
        self.assertEqual(rc, 1)
        self.assertIn("give -case DIR", err)
        rc, _, err = run_cli("mesh", "m.json", "--snappy", "-case", self.d)
        self.assertEqual(rc, 1)
        self.assertIn("--snappy meshes the snappyHexMesh case", err)
        rc, rep = self.json_of("mesh", "-case", self.d, "--snappy")
        self.assertEqual(rc, 1)
        self.assertIn("no system/snappyHexMeshDict", rep["errors"][0]["message"])


if __name__ == "__main__":
    unittest.main()
