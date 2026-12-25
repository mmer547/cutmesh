"""Surface files other than STL (v2.3.0): Wavefront OBJ, legacy VTK polydata and gzipped
files, read by geometry.read_surface for the domain, externalFlow bodies, refinementRegions,
rotatingZones and regions."""
import gzip
import json
import os
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from cutmesh.geometry import STLError, read_surface, write_stl_ascii   # noqa: E402
from cutmesh.mesher import generate, load_config                      # noqa: E402
from test_refinement_box import box_tris                              # noqa: E402

# a square (two triangles) and a triangle
SQUARE = np.array([[[0, 0, 0], [1, 0, 0], [1, 1, 0]], [[0, 0, 0], [1, 1, 0], [0, 1, 0]]], float)
TRI = np.array([[[0, 0, 1], [1, 0, 1], [0, 1, 1]]], float)


def write(d, name, data):
    p = os.path.join(d, name)
    with open(p, "wb") as f:
        f.write(data.encode() if isinstance(data, str) else data)
    return p


def obj_text(solids):
    """an OBJ with one shared point list and a group per solid"""
    P, idx, out = [], {}, []
    for nm, T in solids:
        out.append(f"g {nm}")
        for t in T:
            ids = []
            for v in t:
                k = tuple(float(x) for x in v)
                if k not in idx:
                    idx[k] = len(P) + 1
                    P.append(k)
                ids.append(idx[k])
            out.append("f " + " ".join(map(str, ids)))
    return "\n".join(["# made by the test"] + [f"v {x!r} {y!r} {z!r}" for x, y, z in P] + out) + "\n"


def vtk_binary(solids, field="SCALARS"):
    """legacy binary VTK polydata, the solids by a cell array region"""
    P = np.concatenate([T.reshape(-1, 3) for _, T in solids])
    n = len(P) // 3
    reg = np.concatenate([np.full(len(T), i) for i, (_, T) in enumerate(solids)])
    con = np.column_stack([np.full(n, 3), np.arange(3 * n).reshape(n, 3)]).astype(">i4")
    b = b"# vtk DataFile Version 3.0\nsurface\nBINARY\nDATASET POLYDATA\n"
    b += f"POINTS {len(P)} float\n".encode() + P.astype(">f4").tobytes() + b"\n"
    b += f"POLYGONS {n} {4 * n}\n".encode() + con.tobytes() + b"\n"
    b += f"CELL_DATA {n}\n".encode()
    if field == "SCALARS":
        b += b"SCALARS region int 1\nLOOKUP_TABLE default\n"
    else:
        b += f"FIELD attributes 1\nregion 1 {n} int\n".encode()
    return b + reg.astype(">i4").tobytes() + b"\n"


class OBJ(unittest.TestCase):
    def test_groups(self):
        with tempfile.TemporaryDirectory() as d:
            p = write(d, "s.obj", """# comment
o thing
v 0 0 0
v 1 0 0
v 1 1 0
v 0 1 0
vt 0 0
vn 0 0 1
v 0 0 1
v 1 0 1
v 0 1 1
g bottom
f 1/1/1 2/1/1 3/1/1 4/1/1   # a quad: two triangles
g top
f -3//1 -2//1 -1//1
g bottom
f 1 2 3
""")
            S = read_surface(p)
        self.assertEqual([nm for nm, _ in S], ["bottom", "top"])
        np.testing.assert_array_equal(S[0][1][:2], SQUARE)
        self.assertEqual(len(S[0][1]), 3)                  # the groups of one name merge
        np.testing.assert_array_equal(S[1][1], TRI)

    def test_no_group(self):
        with tempfile.TemporaryDirectory() as d:
            S = read_surface(write(d, "s.OBJ", "v 0 0 0\nv 1 0 0\nv 0 1 0\nf 1 2 3\n"))
        self.assertEqual([nm for nm, _ in S], ["walls"])

    def test_errors(self):
        with tempfile.TemporaryDirectory() as d:
            for text, msg in [("v 0 0 0\nv 1 0 0\nv 0 1 0\nf 1 2 4\n", "a point that is not there"),
                              ("v 0 0\n", r"s.obj:1: bad vertex line"),
                              ("v 0 0 0\nf 1 x 2\n", r"s.obj:2: bad face line"),
                              ("v 0 0 0\nf 1 1\n", "3 or more points"),
                              ("v 0 0 0\n", "no triangles"),
                              ("v 0 0 nan\nv 1 0 0\nv 0 1 0\nf 1 2 3\n", "non-finite")]:
                with self.assertRaisesRegex(STLError, msg):
                    read_surface(write(d, "s.obj", text))


class VTK(unittest.TestCase):
    def test_ascii_field(self):
        text = """# vtk DataFile Version 2.0
surface
ASCII
DATASET POLYDATA
POINTS 6 double
0 0 0 1 0 0 1 1 0 0 1 0
0 0 1 1 0 1
VERTICES 1 2
1 5
POLYGONS 2 9
4 0 1 2 3
3 4 5 3
CELL_DATA 3
FIELD attributes 2
other 1 3 float
0.5 0.5 0.5
region 1 3 int
9 0 1
"""
        with tempfile.TemporaryDirectory() as d:
            S = read_surface(write(d, "s.vtk", text))
            # a VTK file with point data first, and no region array: one solid
            t2 = text.replace("CELL_DATA 3", "POINT_DATA 6\nSCALARS t float\nLOOKUP_TABLE default\n"
                              "1 2 3 4 5 6\nCELL_DATA 3").replace("region 1 3", "reg 1 3")
            S2 = read_surface(write(d, "t.vtk", t2))
        # the vertex cell comes first in the cell data
        self.assertEqual([nm for nm, _ in S], ["region0", "region1"])
        np.testing.assert_array_equal(S[0][1], SQUARE)
        np.testing.assert_array_equal(S[1][1], [[[0, 0, 1], [1, 0, 1], [0, 1, 0]]])
        self.assertEqual([nm for nm, _ in S2], ["walls"])
        self.assertEqual(len(S2[0][1]), 3)

    def test_version_51(self):
        text = """# vtk DataFile Version 5.1
vtk output
ASCII
DATASET POLYDATA
POINTS 4 float
0 0 0 1 0 0 1 1 0 0 1 0
POLYGONS 3 6
OFFSETS vtktypeint64
0 3 6
CONNECTIVITY vtktypeint64
0 1 2 0 2 3
CELL_DATA 2
SCALARS STLSolidLabeling int 1
LOOKUP_TABLE default
4 4
"""
        with tempfile.TemporaryDirectory() as d:
            S = read_surface(write(d, "s.vtk", text))
        self.assertEqual([nm for nm, _ in S], ["region4"])
        np.testing.assert_array_equal(S[0][1], SQUARE)

    def test_binary(self):
        with tempfile.TemporaryDirectory() as d:
            for field in ("SCALARS", "FIELD"):
                S = read_surface(write(d, "s.vtk", vtk_binary([("a", SQUARE), ("b", TRI)], field)))
                self.assertEqual([nm for nm, _ in S], ["region0", "region1"])
                np.testing.assert_array_equal(S[0][1], SQUARE)
                np.testing.assert_array_equal(S[1][1], TRI)

    def test_errors(self):
        with tempfile.TemporaryDirectory() as d:
            head = "# vtk DataFile Version 2.0\nx\nASCII\nDATASET POLYDATA\n"
            for text, msg in [("hello\n", "not a legacy VTK file"),
                              (head.replace("POLYDATA", "UNSTRUCTURED_GRID"), "only VTK POLYDATA"),
                              (head + "POLYGONS 1 4\n3 0 1 2\n", "no POINTS"),
                              (head + "POINTS 3 float\n0 0 0 1 0 0 0 1 0\nPOLYGONS 1 4\n3 0 1 5\n",
                               "a point that is not there"),
                              (head + "POINTS 3 float\n0 0 0 1 0 0 0 1 0\nTRIANGLE_STRIPS 1 4\n3 0 1 2\n",
                               "TRIANGLE_STRIPS are not read"),
                              (head + "POINTS 3 float\n0 0 0 1 0 0 0 1 0\n", "no triangles")]:
                with self.assertRaisesRegex(STLError, msg):
                    read_surface(write(d, "s.vtk", text))
            b = vtk_binary([("a", SQUARE)])
            with self.assertRaisesRegex(STLError, "truncated"):
                read_surface(write(d, "s.vtk", b[:80]))


# a U-shaped section (7 m2, concave), extruded 1 m: the caps as polygons of 8 points
U = [(0, 0), (3, 0), (3, 3), (2, 3), (2, 1), (1, 1), (1, 3), (0, 3)]


def u_polygons(start):
    """points and faces (0-based) of the extruded U, the caps' point lists from point start"""
    P = [(x, y, 0.0) for x, y in U] + [(x, y, 1.0) for x, y in U]
    ring = [(start + k) % 8 for k in range(8)]
    faces = [[8 + i for i in ring], [ring[0]] + ring[:0:-1]]                 # top (+z), bottom (-z)
    faces += [[k, (k + 1) % 8, 8 + (k + 1) % 8, 8 + k] for k in range(8)]    # the sides, outward
    return P, faces


def area(T):
    return float(np.linalg.norm(np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0]), axis=1).sum() / 2)


class Polygons(unittest.TestCase):
    """concave polygons are split inside themselves, whatever point they start from"""

    def test_concave_caps(self):
        cap = [(1, 2, 3), (1, 3, 4), (0, 1, 4), (0, 4, 5), (7, 0, 5), (5, 6, 7)]     # a triangulation
        meshes = []
        with tempfile.TemporaryDirectory() as d:
            P, faces = u_polygons(0)
            tris = [[8 + a, 8 + b, 8 + c] for a, b, c in cap] + [[a, c, b] for a, b, c in cap]
            tris += [t for f in faces[2:] for t in ([f[0], f[1], f[2]], [f[0], f[2], f[3]])]
            write_stl_ascii(os.path.join(d, "ref.stl"), [("walls", np.array(P)[np.array(tris)])])
            names = ["ref.stl"]
            for start in (0, 4):
                P, faces = u_polygons(start)
                v = "\n".join(f"v {x} {y} {z}" for x, y, z in P)
                write(d, f"u{start}.obj", v + "\n" + "\n".join("f " + " ".join(str(i + 1) for i in f) for f in faces))
                n = sum(len(f) + 1 for f in faces)
                write(d, f"u{start}.vtk", "# vtk DataFile Version 3.0\nu\nASCII\nDATASET POLYDATA\n"
                      f"POINTS 16 float\n" + "\n".join(f"{x} {y} {z}" for x, y, z in P) +
                      f"\nPOLYGONS {len(faces)} {n}\n" + "\n".join(f"{len(f)} " + " ".join(map(str, f)) for f in faces))
                names += [f"u{start}.obj", f"u{start}.vtk"]
            for nm in names:
                (_, T), = read_surface(os.path.join(d, nm))
                self.assertAlmostEqual(area(T), 2 * 7 + 16, msg=nm)          # caps and sides, nothing more
                p = os.path.join(d, "m.json")
                with open(p, "w") as f:
                    json.dump({"domain": nm, "baseCellSize": 0.25}, f)
                meshes.append(generate(load_config(p), log=lambda s: None))
        a = meshes[0]
        for b in meshes[1:]:
            self.assertEqual(len(b["owner"]), len(a["owner"]))
            np.testing.assert_allclose(b["points"], a["points"], atol=1e-9)

    def test_far_from_origin(self):
        # the same U a long way off: split the same (the normal is not lost to cancellation)
        P, faces = u_polygons(4)
        v = "\n".join(f"v {x + 1e9!r} {y + 1e9!r} {z!r}" for x, y, z in P)
        with tempfile.TemporaryDirectory() as d:
            (_, T), = read_surface(write(d, "far.obj", v + "\n" + "\n".join(
                "f " + " ".join(str(i + 1) for i in f) for f in faces)))
        self.assertAlmostEqual(area(T), 2 * 7 + 16)

    def test_self_crossing(self):
        star = np.deg2rad(90 + 72 * np.array([0, 2, 4, 1, 3]))
        v = "\n".join(f"v {float(np.cos(a))!r} {float(np.sin(a))!r} 0" for a in star)
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaisesRegex(STLError, r"s.obj: line 7: a polygon of 5 points that cannot be split"):
                read_surface(write(d, "s.obj", v + "\n\nf 1 2 3 4 5\n"))


class Gzip(unittest.TestCase):
    def test_gz(self):
        with tempfile.TemporaryDirectory() as d:
            a = read_surface(write(d, "s.obj.gz", gzip.compress(obj_text([("w", SQUARE)]).encode())))
            write_stl_ascii(os.path.join(d, "t.stl"), [("w", SQUARE)])
            with open(os.path.join(d, "t.stl"), "rb") as f:
                b = read_surface(write(d, "t.stl.gz", gzip.compress(f.read())))
            with self.assertRaisesRegex(STLError, "not a gzip file"):
                read_surface(write(d, "u.stl.gz", "solid x\nendsolid x\n"))
        self.assertEqual(a[0][0], "w")
        np.testing.assert_array_equal(a[0][1], SQUARE)
        self.assertEqual(b[0][0], "w")
        np.testing.assert_allclose(b[0][1], SQUARE)


class SameMesh(unittest.TestCase):
    """the same surface as STL, OBJ and VTK gives the same mesh"""

    def test_domain_and_region(self):
        T = box_tris([0, 0, 0], [2, 1, 1])
        floor = np.all(np.abs(T[:, :, 2]) < 1e-12, axis=1)
        solids = [("walls", T[~floor]), ("floor", T[floor])]
        inner = [("zone", box_tris([0.4, 0.3, 0.3], [0.9, 0.7, 0.6]))]
        meshes = []
        with tempfile.TemporaryDirectory() as d:
            write_stl_ascii(os.path.join(d, "s.stl"), solids)
            write_stl_ascii(os.path.join(d, "r.stl"), inner)
            write(d, "s.obj", obj_text(solids))
            write(d, "r.obj", obj_text(inner))
            # in VTK the solids are region0, region1: patchNames gives them their names
            write(d, "s.vtk", vtk_binary(solids))
            write(d, "r.vtk.gz", gzip.compress(vtk_binary(inner)))
            for dom, reg, extra in [("s.stl", "r.stl", {}), ("s.obj", "r.obj", {}),
                                    ("s.vtk", "r.vtk.gz", {"patchNames": {"region0": "walls",
                                                                          "region1": "floor"}})]:
                p = os.path.join(d, "m.json")
                with open(p, "w") as f:
                    json.dump(dict({"domain": dom, "baseCellSize": 0.1, "surfaceRefinement": {"floor": 1},
                                    "refinementRegions": [{"stl": reg, "level": 2}]}, **extra), f)
                meshes.append(generate(load_config(p), log=lambda s: None))
        a = meshes[0]
        self.assertEqual([p["name"] for p in a["patches"]], ["walls", "floor"])
        for b in meshes[1:]:
            np.testing.assert_allclose(b["points"], a["points"], atol=1e-6)
            self.assertEqual(len(b["faces"]), len(a["faces"]))
            np.testing.assert_array_equal(b["owner"], a["owner"])
            np.testing.assert_array_equal(b["neighbour"], a["neighbour"])
            self.assertEqual([(p["name"], p["nFaces"]) for p in b["patches"]],
                             [(p["name"], p["nFaces"]) for p in a["patches"]])


class DomainFiles(unittest.TestCase):
    """domain as a list of files, one per boundary (v2.13.0): the same mesh as one STL with
    the solids; a file with one solid names its patch by the file name, one with several
    keeps the solid names, and solids of one name make one patch"""

    def solids(self):
        T = box_tris([0, 0, 0], [2, 1, 1])
        x = T[:, :, 0]
        inlet, outlet = np.all(x < 1e-12, axis=1), np.all(x > 2 - 1e-12, axis=1)
        floor = np.all(np.abs(T[:, :, 2]) < 1e-12, axis=1)
        return T[inlet], T[outlet], T[floor], T[~(inlet | outlet | floor)]

    def run_mesh(self, d, dom):
        p = os.path.join(d, "m.json")
        with open(p, "w") as f:
            json.dump({"domain": dom, "baseCellSize": 0.1, "surfaceRefinement": {"inlet": 1}}, f)
        return generate(load_config(p), log=lambda s: None)

    def test_same_mesh(self):
        inlet, outlet, floor, walls = self.solids()
        with tempfile.TemporaryDirectory() as d:
            write_stl_ascii(os.path.join(d, "all.stl"), [("inlet", inlet), ("outlet", outlet),
                                                          ("walls", np.concatenate([walls, floor]))])
            # the solid names in the files are not the patch names: the file names are
            write_stl_ascii(os.path.join(d, "inlet.stl"), [("ascii", inlet)])
            write_stl_ascii(os.path.join(d, "o.stl"), [("solid0", outlet)])
            with open(os.path.join(d, "o.stl"), "rb") as f:
                write(d, "outlet.stl.gz", gzip.compress(f.read()))
            write_stl_ascii(os.path.join(d, "walls.stl"), [("walls", walls)])
            # files of one name make one patch: the floor joins the walls
            os.mkdir(os.path.join(d, "floor"))
            write_stl_ascii(os.path.join(d, "floor", "walls.stl"), [("floor", floor)])
            a = self.run_mesh(d, "all.stl")
            b = self.run_mesh(d, ["inlet.stl", "outlet.stl.gz", "walls.stl", "floor/walls.stl"])
        self.assertEqual([p["name"] for p in a["patches"]], ["inlet", "outlet", "walls"])
        np.testing.assert_allclose(b["points"], a["points"], atol=1e-6)
        np.testing.assert_array_equal(b["owner"], a["owner"])
        np.testing.assert_array_equal(b["neighbour"], a["neighbour"])
        self.assertEqual([(p["name"], p["nFaces"]) for p in b["patches"]],
                         [(p["name"], p["nFaces"]) for p in a["patches"]])

    def test_several_solids(self):
        from cutmesh.external import read_domain
        inlet, outlet, floor, walls = self.solids()
        with tempfile.TemporaryDirectory() as d:
            write_stl_ascii(os.path.join(d, "ends.stl"), [("inlet", inlet), ("outlet", outlet)])
            write_stl_ascii(os.path.join(d, "sides.stl"), [("floor", floor), ("walls", walls)])
            # blocks of one name are one solid: the file name names the patch
            write_stl_ascii(os.path.join(d, "top.stl"), [("ascii", walls[:2]), ("ascii", walls[2:4])])
            S = read_domain({"_base": d}, ["ends.stl", "sides.stl", "top.stl"])
        self.assertEqual([n for n, _ in S], ["inlet", "outlet", "floor", "walls", "top"])
        self.assertEqual(len(S[-1][1]), 4)

    def test_validate(self):
        from cutmesh.config import ConfigError, validate_config
        from cutmesh.mesher import DEFAULTS
        inlet = self.solids()[0]

        def errors(dom):
            try:
                validate_config(dict(DEFAULTS, domain=dom, baseCellSize=0.1, _base=d))
            except ConfigError as e:
                return str(e)
            return ""
        with tempfile.TemporaryDirectory() as d:
            write_stl_ascii(os.path.join(d, "inlet.stl"), [("inlet", inlet)])
            for dom, want in [([], "the list of surface files is empty"),
                              (["inlet.stl", "nope.stl"], "domain[1]: file not found"),
                              (["inlet.stl", "inlet.stl"], "inlet.stl given more than once"),
                              (["inlet.stl", 3], "domain[1] must be a file name")]:
                self.assertIn(want, errors(dom), dom)
            self.assertEqual(errors(["inlet.stl"]), "")

if __name__ == "__main__":
    unittest.main()
