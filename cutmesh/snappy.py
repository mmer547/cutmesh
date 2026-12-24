"""A meshDict from a snappyHexMesh case (v2.3.0): cutmesh convert -case DIR writes it, and
cutmesh mesh -case DIR --snappy meshes with it.

    cfg, notes = convert("case")      # system/snappyHexMeshDict and system/blockMeshDict

What is read, and what it becomes:

    blockMeshDict             the box (externalFlow.box, its faces named after the blockMesh
                              patches; blocks that are not a box give the box around them) and
                              baseCellSize (the cube root of a block cell's volume)
    geometry                  triSurfaceMesh (constant/triSurface or constant/geometry: STL,
                              OBJ, VTK, also .gz), searchableBox, searchableCylinder,
                              searchableSphere, searchableCone
    locationInMesh            inside a closed surface: that surface is the domain; outside them
                              all: externalFlow (the box with the surfaces taken out, seed there;
                              with a surface that is not closed, method fill)
    refinementSurfaces        level (min max): surfaceRefinement min, featureRefinement max
                              (where max > min); regions, patchInfo type (patchTypes) and inGroups
                              (patchGroups), gapLevel (autoGapRefinement) and curvatureLevel
                              (curvatureRefinement), per patch (a region's overrides the
                              surface's); the
                              other keys are listed as not converted; a cellZone of a closed
                              surface, a box or a cylinder becomes a region (surfaceLevel: the min
                              of level)
    refinementRegions         inside / outside: the shape's refinementRegions entry at the
                              highest level; distance: one entry per (distance level), or
                              distanceRefinement for a surface of the boundary
    features                  featureLevel (cutmesh finds the feature edges itself: the .eMesh
                              files are not read)
    resolveFeatureAngle       featureAngle
    nCellsBetweenLevels       bufferLayers
    addLayers, addLayersControls   addLayers (patches, nLayers and the rest per patch)
    meshQualityControls       meshQuality maxNonOrtho, maxSkewness (maxInternalSkewness)

Patches are named as snappyHexMesh names them: the surface's name (a surface of one region),
surface_region, or the name a region is given in geometry (patchNames renames the solids).  The rest (snapControls, most of meshQualityControls,
maxGlobalCells, ...) has no counterpart: each such entry is listed in the notes.  Entries that
change the mesh's boundary or zones and cannot be converted (baffles, other searchable shapes,
bodies inside the domain surface) are WARNING lines (code convert.notConverted).
"""
import os

import numpy as np

from . import foamdict
from .config import ConfigError, FOAM_WORD
from .geometry import read_surface

SNAPPY = "system/snappyHexMeshDict"
# the searchable shapes cutmesh has, by their names in OpenFOAM (the short ones since v1906)
SHAPES = {"searchableBox": "box", "box": "box", "searchableCylinder": "cylinder", "cylinder": "cylinder",
          "searchableSphere": "sphere", "sphere": "sphere", "searchableCone": "cone", "cone": "cone"}


class _Notes:
    def __init__(self, log):
        self.items, self.log = [], log

    def note(self, where, msg):
        self.items.append({"where": where, "message": msg, "converted": True})
        self.log(f"convert: {where}: {msg}")

    def lost(self, where, msg):
        self.items.append({"where": where, "message": msg, "converted": False})
        self.log(f"WARNING: convert: {where}: {msg}")


def _where(d, key, rel):
    w = d.where.get(key, "") if isinstance(d, foamdict.FoamDict) else ""
    if not w:
        return f"{rel} {key}"
    path, line = w.rsplit(":", 1)
    return f"{rel}:{line} {key}"


def _vec(v, what):
    try:
        a = [float(x) for x in v]
    except (TypeError, ValueError):
        a = []
    if len(a) != 3:
        raise ConfigError(f"{what}: a vector (x y z) was expected, got {v!r}")
    return a


def _num(v, what):
    if isinstance(v, bool) or not isinstance(v, (int, float)):
        raise ConfigError(f"{what}: a number was expected, got {v!r}")
    return v


def _flag(v):
    return str(v).lower() in ("true", "on", "yes", "1")


def _lookup(d, name):
    return d.lookup(name) if isinstance(d, foamdict.FoamDict) else None


# --------------------------------------------------------------------------- blockMesh
def _flat(v):
    return [y for x in v for y in _flat(x)] if isinstance(v, list) else [v]


def _block_mesh(case, notes):
    for rel in ("system/blockMeshDict", "constant/polyMesh/blockMeshDict"):
        p = os.path.join(case, rel)
        if os.path.isfile(p):
            break
    else:
        raise ConfigError(f"{case}: no system/blockMeshDict (cutmesh takes the base cell size and the box from it)")
    _in_case(p, case, rel)
    d = foamdict.read(p, case)                  # (constant/polyMesh/blockMeshDict is a level deeper)
    scale = d.get("convertToMeters", d.get("scale", 1))
    scale = _num(scale, f"{rel}: scale")
    V, raw, i = [], d.get("vertices"), 0
    try:
        while i < len(raw):                           # (x y z), name n (x y z), project (x y z) (surfaces)
            w = raw[i]
            if w == "name":
                i += 2
                continue
            if w == "project":
                V.append([float(x) for x in raw[i + 1]])
                i += 3
                continue
            V.append([float(x) for x in w])
            i += 1
        V = np.array(V) * scale
    except (TypeError, ValueError, IndexError):
        raise ConfigError(f"{rel}: vertices: a list of points (x y z) was expected") from None
    if V.ndim != 2 or V.shape[1] != 3 or len(V) < 8:
        raise ConfigError(f"{rel}: vertices: 8 or more points (x y z) were expected")
    blocks = d.get("blocks")
    if not isinstance(blocks, list):
        raise ConfigError(f"{rel}: blocks: a list of hex blocks was expected")
    sizes, vol, zones, hexes = [], 0.0, [], []
    for i, w in enumerate(blocks):
        if w == "hex":
            # hex (vertices) [zone] (nx ny nz) [simpleGrading | edgeGrading (...)]
            j = i + 2 + (i + 2 < len(blocks) and isinstance(blocks[i + 2], str))
            if j == i + 3 and blocks[i + 2] not in zones:
                zones.append(blocks[i + 2])
            idx, n = blocks[i + 1], blocks[j] if j < len(blocks) else None
            grading = [1]
            if j + 2 < len(blocks) and blocks[j + 1] in ("simpleGrading", "edgeGrading"):
                grading = blocks[j + 2]
            try:
                P = V[[int(j) for j in idx]]
                n = [int(x) for x in n]
            except (TypeError, ValueError, IndexError):
                raise ConfigError(f"{rel}: blocks: hex (8 vertex numbers) (nx ny nz) was expected") from None
            ext = np.array([np.linalg.norm(P[1] - P[0]), np.linalg.norm(P[3] - P[0]),
                            np.linalg.norm(P[4] - P[0])]) / np.array(n, float)
            sizes.append(ext)
            vol += _hex_volume(P)
            hexes.append(P)
            if any(g != 1 for g in _flat(grading) if isinstance(g, (int, float))):
                notes.note(f"{rel} blocks", "the grading is not read: cutmesh's base cells are cubes")
    if not sizes:
        raise ConfigError(f"{rel}: blocks: no hex block")
    ext = sizes[0]
    h = float(np.prod(ext) ** (1 / 3))
    if ext.max() > 1.1 * ext.min():
        notes.note(f"{rel} blocks", f"the block cells are {ext[0]:.4g} x {ext[1]:.4g} x {ext[2]:.4g}: "
                   f"baseCellSize {h:.4g} (cubes of the same volume)")
    if len(sizes) > 1:
        notes.note(f"{rel} blocks", f"{len(sizes)} blocks: baseCellSize from the first, the box from all")
    lo, hi = V.min(0), V.max(0)
    # not a box: blocks that do not fill their bounds (skewed, an L shape, ...), curved edges or faces
    box = []
    if abs(vol - np.prod(hi - lo)) > 1e-6 * np.prod(hi - lo):
        box.append(f"the blocks fill {vol / np.prod(hi - lo):.4g} of their bounding box")
    for k in ("edges", "faces"):
        if isinstance(d.get(k), list) and d[k]:
            box.append(f"{k} curves the blocks")
    if any(w == "project" for w in raw):
        box.append("vertices are projected on surfaces")
    # the box faces of the blockMesh patches
    tol = 1e-9 * float(np.linalg.norm(hi - lo))
    names, types, split, groups, area = {}, {}, {}, {}, {}
    bnd = d.get("boundary")
    entries = []
    if isinstance(bnd, list):
        for j in range(0, len(bnd) - 1, 2):
            if isinstance(bnd[j], str) and isinstance(bnd[j + 1], dict):
                entries.append((bnd[j], bnd[j + 1].get("type", "patch"), bnd[j + 1].get("faces", [])))
                grp = bnd[j + 1].get("inGroups")
                grp = [str(x) for x in (grp if isinstance(grp, list) else [grp] if grp else [])]
                if grp:
                    groups[bnd[j]] = grp
    elif isinstance(d.get("patches"), list):          # the old form: type name (faces)
        pl = d["patches"]
        for j in range(0, len(pl) - 2, 3):
            entries.append((pl[j + 1], pl[j], pl[j + 2]))
    for nm, typ, faces in entries:
        for f in faces if isinstance(faces, list) else []:
            try:
                Q = V[[int(j) for j in f]]
            except (TypeError, ValueError, IndexError):
                continue
            for ax, a in enumerate("xyz"):
                for side, val in (("min", lo[ax]), ("max", hi[ax])):
                    if np.all(np.abs(Q[:, ax] - val) <= tol):
                        names[a + side] = nm
                        area[a + side] = area.get(a + side, 0.0) + _plane_area(np.delete(Q, ax, axis=1))
                        if nm not in split.setdefault(a + side, []):
                            split[a + side].append(nm)
        types[nm] = typ
    named = bool(names)
    # a side only partly named: the rest of it is the defaultPatch's
    part = []
    for ax, a in enumerate("xyz"):
        full = float(np.prod(np.delete(hi - lo, ax)))
        for side in ("min", "max"):
            if a + side in names and area.get(a + side, 0.0) < (1 - 1e-6) * full:
                part.append(a + side)
    if len(names) < 6 or part:                        # the other faces (all, with boundary ()): defaultPatch
        dp = d.get("defaultPatch") if isinstance(d.get("defaultPatch"), dict) else {}
        nm, typ = str(dp.get("name", "defaultFaces")), str(dp.get("type", "empty"))
        if typ == "empty":
            if dp or named:                           # (not for the default of a box no face of which is named)
                notes.note(f"{rel} defaultPatch", f"{nm} is of type empty in blockMesh (a 2D case): type patch here")
            typ = "patch"
        grp = dp.get("inGroups")
        grp = [str(x) for x in (grp if isinstance(grp, list) else [grp] if grp else [])]
        if grp:
            groups[nm] = grp
        for a in "xyz":
            for side in ("min", "max"):
                if a + side not in names:
                    names[a + side] = nm
                    types[nm] = typ
                elif a + side in part and nm not in split.setdefault(a + side, []):
                    split[a + side].append(nm)
    return {"min": lo.tolist(), "max": hi.tolist(), "h": h, "names": names, "types": types, "file": rel,
            "split": {k: v for k, v in split.items() if len(v) > 1}, "groups": groups, "notBox": box,
            "zones": zones, "hexes": hexes}


def _plane_area(q):
    """the area of a block face given by its points (x y) in its plane, in any order (blockMesh takes
    a face by its vertices)"""
    c = q.mean(0)
    q = q[np.argsort(np.arctan2(q[:, 1] - c[1], q[:, 0] - c[0]))]
    x, y = q[:, 0], q[:, 1]
    return 0.5 * abs(float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1))))


def _in_case(p, case, rel):
    """ConfigError unless the file p (symbolic links followed) is in the case"""
    if not foamdict._within(p, case):
        raise ConfigError(f"{rel}: the file is outside the case {case} (a symbolic link out of it?): not read "
                          "(copy it into the case)")


_HEX_TETS = ((0, 1, 2), (0, 2, 3), (0, 3, 7), (0, 7, 4), (0, 4, 5), (0, 5, 1))   # with the vertex 6


def _hex_volume(P):
    """the volume of a hex block (OpenFOAM's vertex order): 6 tets about the diagonal 0-6"""
    return abs(sum(np.dot(np.cross(P[b] - P[a], P[c] - P[a]), P[6] - P[a]) for a, b, c in _HEX_TETS) / 6)


def _outside_blocks(X, hexes, tol):
    """the points of X in none of the hex blocks (straight edges: 6 tets about the diagonal 0-6 each)"""
    out = np.ones(len(X), bool)
    for P in hexes:
        for a, b, c in _HEX_TETS:
            idx = np.flatnonzero(out)
            if not len(idx):
                return out
            M = np.stack([P[b] - P[a], P[c] - P[a], P[6] - P[a]], axis=1)
            if abs(np.linalg.det(M)) <= 1e-300:
                continue
            lam = np.linalg.solve(M, (X[idx] - P[a]).T).T          # barycentric (b, c, 6)
            scale = tol / max(float(np.linalg.norm(M, axis=0).min()), 1e-300)
            inside = np.all(lam >= -scale, axis=1) & (lam.sum(1) <= 1 + scale)
            out[idx[inside]] = False
    return out


# patch types that need more than a type (a neighbour patch, a transform, a mapping)
_COUPLED = ("cyclic", "processor", "mapped", "nonConformal", "nonConformalCyclic")


# --------------------------------------------------------------------------- geometry
def _surface_file(case, f):
    for sub in ("constant/triSurface", "constant/geometry"):
        for g in (f, f + ".gz"):                       # (OpenFOAM reads x.obj.gz for x.obj too)
            p = os.path.join(case, sub, g)
            if os.path.isfile(p):
                if not foamdict._within(p, case):        # (../, an absolute path or a link out of the case)
                    raise ConfigError(f"geometry: the surface file {f} is outside the case {case}: not read "
                                      "(copy it into constant/triSurface)")
                # (relative to the case: also for an absolute name, or one with ../ that stays in the case)
                return os.path.relpath(os.path.abspath(p), os.path.abspath(case)).replace(os.sep, "/")
    return None


# rays of the inside test: a surface that is not closed around the point (an open surface,
# interfaces between regions, a hole) gives them different parities
_RAYS = np.array([[0.578, 0.579, 0.5774], [-0.31, 0.82, -0.47], [0.71, -0.33, -0.62], [-0.6, -0.5, 0.62]])


def _parts(tris):
    """the connected parts of a surface (triangles that share vertices), as triangle arrays"""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    _, inv = np.unique(np.round(tris.reshape(-1, 3), 12), axis=0, return_inverse=True)
    v = inv.reshape(-1, 3)
    n = len(tris)
    rows = np.concatenate([np.arange(n)] * 3)
    g = coo_matrix((np.ones(3 * n), (rows, n + v.T.ravel())), shape=(n + v.max() + 1,) * 2)
    _, lab = connected_components(g, directed=False)
    lab = lab[:n]
    return [tris[lab == k] for k in np.unique(lab)]


def _in_zone(g, p):
    """True if p is inside the surface or the box / cylinder g"""
    if g["kind"] == "stl":
        return _inside(g["tris"], p) is True
    if "box" in g["shape"]:
        b = g["shape"]["box"]
        return bool(np.all(p >= b["min"]) and np.all(p <= b["max"]))
    c = g["shape"]["cylinder"]
    a, b = np.array(c["point1"]), np.array(c["point2"])
    ax = b - a
    t = np.dot(p - a, ax) / np.dot(ax, ax)
    return bool(0 <= t <= 1 and np.linalg.norm(p - a - t * ax) <= c["radius"])


def _inside(tris, p):
    """True if p is inside the surface tris (an odd number of crossings on every ray), False
    if outside (even on every ray), None if the rays disagree (not closed around p)"""
    odd = {_crossings(tris, p, d / np.linalg.norm(d)) % 2 for d in _RAYS}
    return bool(odd.pop()) if len(odd) == 1 else None


def _crossings(tris, p, d):
    a, b, c = tris[:, 0], tris[:, 1], tris[:, 2]
    e1, e2 = b - a, c - a
    q = np.cross(d, e2)
    det = np.einsum("ij,ij->i", e1, q)
    ok = np.abs(det) > 1e-30
    inv = np.where(ok, 1 / np.where(ok, det, 1), 0)
    s = p - a
    u = np.einsum("ij,ij->i", s, q) * inv
    r = np.cross(s, e1)
    v = (r @ d) * inv
    t = np.einsum("ij,ij->i", e2, r) * inv
    hit = ok & (u >= 0) & (v >= 0) & (u + v <= 1) & (t > 0)
    return int(hit.sum())


def _geometry(case, snappy, notes):
    geo = snappy.get("geometry")
    if not isinstance(geo, dict):
        raise ConfigError(f"{SNAPPY}: no geometry dictionary")
    out = {}
    for key, g in geo.items():
        where = _where(geo, key, SNAPPY)
        if not isinstance(g, dict):
            continue
        typ = g.get("type")
        name = str(g.get("name", key))
        if typ in ("triSurfaceMesh", "distributedTriSurfaceMesh", "closedTriSurfaceMesh", "triSurface"):
            f = str(g.get("file", key))
            rel = _surface_file(case, f)
            if rel is None:
                raise ConfigError(f"{where}: no file {f} in constant/triSurface (or constant/geometry)")
            solids = read_surface(os.path.join(case, rel))
            regs = g.get("regions") if isinstance(g.get("regions"), dict) else {}
            if g.get("scale", 1) != 1 or "transform" in g:
                notes.lost(where, "scale / transform is not converted: scale the surface file")
            out[name] = {"kind": "stl", "file": rel, "solids": [s for s, _ in solids],
                         "tris": np.concatenate([t for _, t in solids]),
                         "regionNames": {r: str(v["name"]) for r, v in regs.items()
                                         if isinstance(v, dict) and "name" in v},
                         "where": where}
        elif typ in SHAPES:
            kind = SHAPES[typ]
            try:
                if kind == "box":
                    shape = {"box": {"min": _vec(g["min"], where), "max": _vec(g["max"], where)}}
                elif kind == "cylinder":
                    shape = {"cylinder": {"point1": _vec(g["point1"], where), "point2": _vec(g["point2"], where),
                                          "radius": _num(g["radius"], where)}}
                elif kind == "sphere":
                    r = g.get("radius")
                    if isinstance(r, list):
                        notes.lost(where, "a sphere with three radii (an ellipsoid) is converted as a sphere of"
                                   " the largest one")
                        r = max(r)
                    shape = {"sphere": {"centre": _vec(g.get("centre", g.get("origin")), where),
                                        "radius": _num(r, where)}}
                else:
                    shape = {"cone": {"point1": _vec(g["point1"], where), "point2": _vec(g["point2"], where),
                                      "radius1": _num(g["radius1"], where), "radius2": _num(g["radius2"], where)}}
                    for k in ("innerRadius1", "innerRadius2"):
                        if g.get(k):
                            shape["cone"][k] = _num(g[k], where)
            except KeyError as e:
                raise ConfigError(f"{where}: {typ} needs {e.args[0]}") from None
            out[name] = {"kind": "shape", "shape": shape, "type": typ, "where": where}
        else:
            out[name] = {"kind": "other", "type": typ, "where": where}
    return out


def _patches(name, geom):
    """solid -> patch name as snappyHexMesh names them: the name the region is given in
    geometry, else the surface's name for a surface of one region (unless singleRegionName
    false), else surface_region"""
    one = len(geom["solids"]) == 1 and geom.get("singleRegionName", True)
    return {s: geom["regionNames"].get(s, name if one else f"{name}_{s}") for s in geom["solids"]}


def _levels(v, where):
    if isinstance(v, list) and len(v) == 2 and all(isinstance(x, int) for x in v):
        return v
    if isinstance(v, int):
        return [v, v]
    raise ConfigError(f"{where}: level (min max) was expected, got {v!r}")


# --------------------------------------------------------------------------- convert
def convert(case, log=print):
    """(meshDict, notes) of the snappyHexMesh case in the folder case; the paths of the meshDict
    are relative to case (write it there)"""
    p = os.path.join(case, SNAPPY)
    if not os.path.isfile(p):
        raise ConfigError(f"{case}: no {SNAPPY}")
    _in_case(p, case, SNAPPY)
    sd = foamdict.read(p, case)
    N = _Notes(log)
    bm = _block_mesh(case, N)
    geo = _geometry(case, sd, N)
    if str(sd.get("singleRegionName", "true")).lower() in ("false", "off", "no", "0"):
        for g in geo.values():                        # surface_region also for a surface of one region
            g["singleRegionName"] = False
    cmc = sd.get("castellatedMeshControls")
    if not isinstance(cmc, dict):
        raise ConfigError(f"{SNAPPY}: no castellatedMeshControls")
    cfg = {"//": f"converted from a snappyHexMesh case by cutmesh convert ({SNAPPY}, {bm['file']})"}
    for z in bm["zones"]:
        N.lost(f"{bm['file']} blocks", f"the cellZone {z} of the blocks is not converted (a region is a surface "
               "file, a cylinder or a box)")
    for f in sd.etc:
        N.note(f"{SNAPPY} #includeEtc", f"{f} is not read (the settings it holds have no counterpart, "
                                        "or cutmesh's defaults are used)")

    # ---- the point in the mesh
    loc = cmc.get("locationInMesh")
    if loc is None and isinstance(cmc.get("locationsInMesh"), list) and cmc["locationsInMesh"]:
        first = cmc["locationsInMesh"][0]
        loc = first[0] if isinstance(first, list) and isinstance(first[0], list) else first
        if len(cmc["locationsInMesh"]) > 1:
            N.lost(_where(cmc, "locationsInMesh", SNAPPY), "only the first point is used (cutmesh meshes one "
                   "fluid; use regions for the others)")
    if loc is None:
        raise ConfigError(f"{SNAPPY}: castellatedMeshControls: no locationInMesh")
    loc = np.array(_vec(loc, "locationInMesh"))
    for k in ("locationsOutsideMesh", "faceZoneControls"):
        if k in cmc:
            N.lost(_where(cmc, k, SNAPPY), "not converted")

    # ---- the surfaces of the boundary and their patches
    rs = cmc.get("refinementSurfaces") or foamdict.FoamDict()
    patch_names, patch_types, surf_level, feat_level, patch_groups = {}, {}, {}, {}, {}
    boundary, regions_out = [], []
    curv = {}                                         # surface -> its curvatureRefinement entries
    gaps = {}                                         # surface -> {(cellsAcross, maxLevel): patches}

    def curvature(cl, where):
        """(angle, maxLevel) of a curvatureLevel (numCells minLevel maxLevel distance), or None"""
        if (isinstance(cl, list) and len(cl) == 4 and all(isinstance(x, (int, float)) for x in cl)
                and cl[0] > 0 and int(cl[2]) == cl[2] and cl[2] >= 0):
            ang = float(f"{np.degrees(1.0 / cl[0]):.6g}")
            N.note(where, f"curvatureLevel {cl}: curvatureRefinement (angle {ang:g} deg: {cl[0]:g} cells per "
                   f"radius, maxLevel {int(cl[2])}; the min level is the surface's level, and the distance "
                   f"{cl[3]:g} is not converted: the cells at the curved triangles are refined)")
            return ang, int(cl[2])
        N.lost(where, f"curvatureLevel {cl!r} not understood (numCells minLevel maxLevel distance)")
        return None

    def gap_level(gl, where):
        """(cellsAcross, maxLevel) of a gapLevel (numCells minLevel maxLevel), or None"""
        if (isinstance(gl, list) and len(gl) == 3 and all(isinstance(x, (int, float)) for x in gl)
                and gl[0] > 0 and int(gl[2]) == gl[2] and gl[2] >= 0):
            n = int(gl[0]) if int(gl[0]) == gl[0] else float(gl[0])
            N.note(where, f"gapLevel {gl}: autoGapRefinement of its patches (cellsAcross {n:g}, maxLevel"
                   f" {int(gl[2])}; the min level {gl[1]:g} is not converted: the gaps are measured from the"
                   " surface's level)")
            return n, int(gl[2])
        N.lost(where, f"gapLevel {gl!r} not understood (numCells minLevel maxLevel)")
        return None

    def unknown_keys(d, known, where):
        for k in d:
            if k not in known:
                N.lost(where, f"{k} is not converted")

    def words(where, pn, what, ws):
        """True if ws are OpenFOAM words (they go into the boundary file as they are)"""
        bad = [w for w in ws if not FOAM_WORD.fullmatch(str(w))]
        if bad:
            N.lost(where, f"{what} {bad[0]!r} of {pn} is not an OpenFOAM word: not converted")
        return not bad

    def zone_free(s, where):
        """False (lost) if another surface already made the region of this cellZone"""
        cz = str(s["cellZone"])
        if any(r["name"] == cz for r in regions_out):
            N.lost(where, f"the cellZone {cz} is also that of another surface: not converted here (a region is "
                   "one surface or shape)")
            return False
        return True

    def face_zone(s, where):
        """the faceZone of a region is <cellZone>_interface in cutmesh: another name is lost; its
        faces are internal faces (faceType internal)"""
        fz, cz = s.get("faceZone"), str(s["cellZone"])
        ft = str(s.get("faceType", "internal"))
        if fz and ft != "internal":
            N.lost(where, f"faceType {ft} of the faceZone {fz} is not converted: here its faces are internal faces "
                   "(no baffle or boundary patches between the region and the rest)")
        if fz and str(fz) != cz + "_interface":
            N.lost(where, f"the faceZone {fz} of the cellZone {cz} is named {cz}_interface here (cutmesh names "
                   f"the faceZone of a region so): settings that name {fz} need the new name")

    def zone_level(s, where):
        """the surfaceLevel of a region from the level (min max) of its surface"""
        lz = _levels(s.get("level", [0, 0]), where)
        if lz[1] > lz[0]:
            N.note(where, f"level ({lz[0]} {lz[1]}): surfaceLevel {lz[0]} of the region (the max is not "
                   "converted for a region)")
        return {"surfaceLevel": lz[0]} if lz[0] > 0 else {}

    def zone_inside(s, g, where):
        """True if the cellZone of s is the inside of g (cellZoneInside inside, or insidePoint in it);
        else it is lost (a region is the inside of its surface or shape)"""
        mode = str(s.get("cellZoneInside", "inside"))
        if mode == "inside":
            return True
        pts = [s["insidePoint"]] if "insidePoint" in s else s.get("insidePoints")
        if mode == "insidePoint" and isinstance(pts, list) and pts:
            if all(_in_zone(g, np.array(_vec(p, where))) for p in pts):
                return True
            N.lost(where, f"an insidePoint of the cellZone {s['cellZone']} is outside the {name}: the zone outside "
                   "it is not converted (a region is the inside of its surface or shape)")
            return False
        N.lost(where, f"cellZoneInside {mode} of the cellZone {s['cellZone']} is not converted (a region is the "
               "inside of its surface or shape)")
        return False

    for name, g in geo.items():
        s = _lookup(rs, name)
        if s is None:
            continue
        where = f"{SNAPPY} refinementSurfaces {name}"
        if g["kind"] != "stl":
            if g["kind"] == "shape" and isinstance(s, dict) and s.get("cellZone"):
                if set(g["shape"]) & {"box", "cylinder"}:
                    if not zone_inside(s, g, where) or not zone_free(s, where):
                        continue
                    regions_out.append({"name": str(s["cellZone"]), **g["shape"], **zone_level(s, where)})
                    face_zone(s, where)
                    N.note(where, f"cellZone {s['cellZone']} becomes the region {s['cellZone']} (regions; for a "
                           "rotating zone use rotatingZones instead)")
                else:
                    N.lost(where, f"the cellZone {s['cellZone']} of a {g.get('type')} is not converted "
                           "(a region is a surface file, a cylinder or a box)")
            else:
                N.lost(where, f"a {g.get('type')} as a boundary is not converted (only surface files are)")
            continue
        if not isinstance(s, dict):
            s = foamdict.FoamDict()
        if s.get("faceZone") or s.get("cellZone"):
            if s.get("cellZone"):
                if not zone_inside(s, g, where) or not zone_free(s, where):
                    continue
                regions_out.append({"name": str(s["cellZone"]), "stl": g["file"], **zone_level(s, where)})
                face_zone(s, where)
                N.note(where, f"cellZone {s['cellZone']} becomes the region {s['cellZone']} (regions; for a "
                       "rotating zone use rotatingZones instead)")
            else:
                N.lost(where, "a faceZone without a cellZone inside (a baffle) is not converted")
            continue
        lv = _levels(s.get("level", [0, 0]), where)
        pinfo = s.get("patchInfo") if isinstance(s.get("patchInfo"), dict) else {}
        per = s.get("regions") if isinstance(s.get("regions"), dict) else foamdict.FoamDict()
        names = _patches(name, g)
        unknown_keys(s, ("level", "patchInfo", "regions", "curvatureLevel", "gapLevel"), where)
        # curvatureLevel of the surface, overridden by that of a region (as snappyHexMesh does)
        cs = curvature(s["curvatureLevel"], where) if "curvatureLevel" in s else None
        # gapLevel the same way: per region, the surface's where the region has none (#122)
        gs = gap_level(s["gapLevel"], where) if "gapLevel" in s else None
        cpatch, gpatch = {}, {}
        for solid, pn in names.items():
            r = _lookup(per, g["regionNames"].get(solid, solid))      # the region's new name, or its own
            if not isinstance(r, dict):
                r = _lookup(per, solid)
            r = r if isinstance(r, dict) else {}
            rw = f"{where} regions {solid}"
            unknown_keys(r, ("level", "patchInfo", "curvatureLevel", "gapLevel"), rw)
            c = curvature(r["curvatureLevel"], rw) if "curvatureLevel" in r else cs
            if c is not None:
                cpatch.setdefault(c, []).append(pn)
            gl = gap_level(r["gapLevel"], rw) if "gapLevel" in r else gs
            if gl is not None:
                gpatch.setdefault(gl, []).append(pn)
            lr = _levels(r["level"], rw) if "level" in r else lv
            surf_level[pn] = lr[0]
            if lr[1] > lr[0]:
                feat_level[pn] = lr[1]
            info = r.get("patchInfo") if isinstance(r.get("patchInfo"), dict) else pinfo
            typ = str(info.get("type", "wall"))
            if typ.startswith(_COUPLED):
                N.lost(f"{where} patchInfo", f"type {typ} of {pn} needs entries that are not converted "
                       "(neighbourPatch, transform, ...): type patch here")
                patch_types[pn] = "patch"
            elif typ != "wall" and words(f"{where} patchInfo", pn, "type", [typ]):
                patch_types[pn] = typ
            grp = info.get("inGroups")
            grp = [str(x) for x in (grp if isinstance(grp, list) else [grp] if grp else [])]
            if grp and words(f"{where} patchInfo", pn, "inGroups", grp):
                patch_groups[pn] = grp
            if solid != pn:
                patch_names[solid] = pn
        if cpatch:
            curv[name] = [{"patches": sorted(set(ps)), "angle": c[0], "maxLevel": c[1]} for c, ps in cpatch.items()]
        if gpatch:
            gaps[name] = gpatch
        boundary.append(name)

    seen = {}
    for name in boundary:
        for solid in geo[name]["solids"]:
            if solid in seen and seen[solid] != name:
                N.lost(f"{SNAPPY} refinementSurfaces", f"the solid {solid!r} is in {seen[solid]} and {name}: in "
                       "cutmesh they make one patch (rename the solid in one of the files)")
            seen[solid] = name

    # ---- domain or external flow
    def drop(n):                                      # a surface left out: its patches' settings too
        curv.pop(n, None)
        gaps.pop(n, None)
        for solid in geo[n]["solids"]:
            pn = patch_names.pop(solid, solid)
            for m in (surf_level, feat_level, patch_types, patch_groups):
                m.pop(pn, None)

    side = {n: _inside(geo[n]["tris"], loc) for n in boundary}
    open_ = [n for n in boundary if side[n] is None]
    if any(side[n] for n in boundary):
        for n in open_:
            # inside along some rays, outside along others: interfaces between regions, or a hole
            N.lost(f"{SNAPPY} refinementSurfaces {n}", "the surface is not closed around locationInMesh (rays from it "
                   "cross it an odd number of times in some directions, even in others: an open surface, interfaces "
                   "between regions, or a hole), inside the domain surface: not converted; give the fluid a closed "
                   "surface, and each other region one (regions)")
            boundary.remove(n)
            drop(n)
        open_ = []
    for n in open_:
        # outside every closed surface: a body of externalFlow, filled around from locationInMesh
        N.note(f"{SNAPPY} refinementSurfaces {n}", "the surface is not closed (rays from locationInMesh cross it an "
               "odd number of times in some directions, even in others): a body of externalFlow with method fill (the "
               "fluid filled from locationInMesh without crossing the surfaces, as snappyHexMesh keeps the region of "
               "the point); a sheet with fluid on both sides makes no faces (baffles are not converted)")
    inside = [n for n in boundary if side[n]]
    if len(inside) > 1:
        raise ConfigError(f"{SNAPPY}: locationInMesh is inside {', '.join(inside)}: cutmesh meshes the inside of"
                          " one closed surface or the outside of all")
    if inside:
        dom = inside[0]
        cfg["domain"] = geo[dom]["file"]
        rest = [n for n in boundary if n != dom]
        for n in rest:
            N.lost(f"{SNAPPY} refinementSurfaces {n}", f"a surface inside the domain surface {dom} is not "
                   "converted: cutmesh meshes the inside of one closed surface (make one surface file with it "
                   "as a hole)")
        for n in rest:
            drop(n)
        # parts of the surface apart from the one around locationInMesh (not holes in it): snappyHexMesh
        # keeps the fluid around the point only, cutmesh keeps every part (above minRegionVolume)
        parts = _parts(geo[dom]["tris"])
        if len(parts) > 1:
            around = [P for P in parts if _inside(P, loc)]
            apart = [P for P in parts if not any(P is O for O in around)
                     and not any(_inside(O, P[0, 0]) for O in around)]
            if apart:
                N.lost(f"{SNAPPY} refinementSurfaces {dom}", f"{len(apart)} closed part(s) of the surface lie apart from "
                       "the one around locationInMesh: snappyHexMesh meshes only the fluid around the point, here every "
                       "part is meshed (remove the other parts from the surface file)")
        # snappyHexMesh meshes the blockMesh box only: a surface beyond it is clipped by the box sides
        T = geo[dom]["tris"].reshape(-1, 3)
        lo, hi = np.array(bm["min"]), np.array(bm["max"])
        tol = 1e-6 * float(np.linalg.norm(hi - lo))
        if np.any(T.min(0) < lo - tol) or np.any(T.max(0) > hi + tol):
            N.lost(f"{SNAPPY} refinementSurfaces {dom}", f"the surface reaches beyond the blockMesh box {bm['min']} - "
                   f"{bm['max']}, which clips it in snappyHexMesh (with the box patches there): here the whole surface "
                   "is meshed (cut the surface to the box)")
        elif bm["notBox"]:
            # blocks that do not fill their bounds: the surface's points (corners, edge midpoints, centres) in them
            # (curved edges and faces taken straight)
            tr = geo[dom]["tris"]
            X = np.concatenate([T, tr.mean(1), (tr + np.roll(tr, -1, axis=1)).reshape(-1, 3) / 2])
            if _outside_blocks(X, bm["hexes"], tol).any():
                N.lost(f"{SNAPPY} refinementSurfaces {dom}", f"the surface reaches out of the blockMesh blocks "
                       f"({'; '.join(bm['notBox'])}), which clip it in snappyHexMesh (with the block patches there): "
                       "here the whole surface is meshed (cut the surface to the blocks)")
    else:
        ext = {"box": {"min": bm["min"], "max": bm["max"]}, "bodies": [geo[n]["file"] for n in boundary],
               "seed": loc.tolist()}
        if open_:
            ext["method"] = "fill"
        if bm["notBox"]:
            N.lost(f"{bm['file']} blocks", f"the blockMesh domain is not a box ({'; '.join(bm['notBox'])}): "
                   f"here the box {bm['min']} - {bm['max']} around it")
        if bm["names"]:
            ext["names"] = bm["names"]
        # a body solid named like a box patch (or renamed so): one patch in cutmesh
        box_names = set(bm["names"].values())
        for n in boundary:
            for solid in geo[n]["solids"]:
                pn = patch_names.get(solid, solid)
                hit = solid if solid in box_names else pn if pn in box_names else None
                if hit:
                    N.lost(f"{SNAPPY} refinementSurfaces {n}", f"the solid {solid!r} of {n} (patch {pn}) and the "
                           f"blockMesh patch {hit} have one name: in cutmesh they make one patch (rename the solid "
                           "in the surface file)")
        # a side of the box is one patch here: a side shared by several patches is lost but for one
        for side, nms in bm["split"].items():
            N.lost(f"{bm['file']} boundary", f"the side {side} of the box is split between the patches "
                   f"{', '.join(nms)}: here all of it is {bm['names'][side]} (cutmesh makes each side of the box "
                   "one patch)")
        for nm, grp in bm["groups"].items():
            if nm in bm["names"].values() and words(f"{bm['file']} boundary {nm}", nm, "inGroups", grp):
                patch_groups[nm] = grp
        for nm, typ in bm["types"].items():
            if typ == "patch" or nm not in bm["names"].values():
                continue
            if str(typ).startswith(_COUPLED):
                N.lost(f"{bm['file']} boundary {nm}", f"type {typ} needs entries that are not converted "
                       "(neighbourPatch, transform, ...): type patch here")
                continue
            if words(f"{bm['file']} boundary {nm}", nm, "type", [typ]):
                patch_types[nm] = str(typ)
        cfg["externalFlow"] = ext
        if not boundary:
            N.note(f"{SNAPPY} refinementSurfaces", "no surface: the mesh is the blockMesh box")
    # the patch names go into the boundary file as they are: OpenFOAM words only
    names = {pn: f"{SNAPPY} refinementSurfaces" for pn in surf_level}
    names.update({nm: f"{bm['file']} boundary" for nm in (cfg.get("externalFlow") or {}).get("names", {}).values()})
    for pn, where in names.items():
        if not FOAM_WORD.fullmatch(pn):
            raise ConfigError(f"{where}: the patch name {pn!r} is not an OpenFOAM word (no spaces, quotes, /, ;, "
                              "braces or brackets, $ or #): rename it in the case")
    # snappyHexMesh leaves out the patches without faces (unless keepPatches)
    if str(sd.get("keepPatches", "false")).lower() not in ("true", "on", "yes", "1"):
        cfg["keepEmptyPatches"] = False
    cfg["baseCellSize"] = float(f"{bm['h']:.12g}")
    cfg["case"] = "."
    if patch_names:
        cfg["patchNames"] = patch_names
    if patch_types:
        cfg["patchTypes"] = patch_types
    if patch_groups:
        cfg["patchGroups"] = patch_groups
    if surf_level:
        cfg["surfaceRefinement"] = surf_level
    if feat_level:
        cfg["featureRefinement"] = feat_level
    if gaps:
        # one entry per (cellsAcross, maxLevel), in that order: the same whatever the order of the
        # solids in the STLs (#122)
        gp = {}
        for n in boundary:
            for k, ps in gaps.get(n, {}).items():
                gp.setdefault(k, set()).update(ps)
        cfg["autoGapRefinement"] = [{"patches": sorted(gp[k]), "cellsAcross": k[0], "maxLevel": k[1]}
                                    for k in sorted(gp)]
    if curv:
        cfg["curvatureRefinement"] = [e for n in boundary if n in curv for e in curv[n]]

    # ---- features, angles, buffer layers
    feats = cmc.get("features")
    if isinstance(feats, list) and feats:
        lv = [f.get("level") for f in feats if isinstance(f, dict) and isinstance(f.get("level"), int)]
        if lv:
            cfg["featureLevel"] = max(lv)
        N.note(_where(cmc, "features", SNAPPY), "featureLevel " + (str(max(lv)) if lv else "(none)") +
               ": cutmesh finds the feature edges itself (featureAngle); the .eMesh files are not read")
    if isinstance(cmc.get("resolveFeatureAngle"), (int, float)):
        a = float(cmc["resolveFeatureAngle"])
        if 0 < a < 180:
            cfg["featureAngle"] = a
    if isinstance(cmc.get("nCellsBetweenLevels"), int):
        cfg["bufferLayers"] = max(cmc["nCellsBetweenLevels"], 0)

    # ---- refinement regions
    rr = cmc.get("refinementRegions") or {}
    out_r, out_d = [], []
    boundary_patches = {n: list(_patches(n, geo[n]).values()) for n in boundary}
    for key, r in rr.items():
        where = _where(rr, key, SNAPPY)
        # the geometries of this entry: its name, or those a regular expression key matches (and no later key)
        matches = [n for n in geo if rr.lookup(n) is r]   # (the entry that applies: a later pattern wins)
        if not matches:
            N.lost(where, "no geometry of this name")
            continue
        if not isinstance(r, dict):
            continue
        mode = str(r.get("mode", "inside"))
        levels = r.get("levels", [])
        if not (isinstance(levels, list) and all(isinstance(x, list) and len(x) == 2 for x in levels) and levels):
            N.lost(where, f"levels {levels!r} not understood")
            continue
        for k in ("levelIncrement", "gapLevel", "gapMode", "cellZone"):
            if k in r:
                N.lost(where, f"{k} is not converted")
        if mode not in ("inside", "outside", "distance"):
            N.lost(where, f"mode {mode} is not converted")
            continue
        for name in matches:
            g = geo[name]
            if g["kind"] == "stl":
                shape = {"stl": g["file"]}
            elif g["kind"] == "shape":
                shape = g["shape"]
            else:
                N.lost(where, f"{name}: a {g.get('type')} is not converted "
                       "(box, cylinder, sphere, cone and surface files are)")
                continue
            if mode in ("inside", "outside"):
                lv = max(int(x[1]) for x in levels)
                out_r.append({**shape, "level": lv, **({"mode": "outside"} if mode == "outside" else {})})
            elif name in boundary_patches:
                out_d.append({"patches": boundary_patches[name],
                              "levels": [[float(x[0]), int(x[1])] for x in levels]})
            else:
                for dist, lv in levels:
                    out_r.append({**shape, "level": int(lv), "mode": "distance", "distance": float(dist)})
    if out_r:
        cfg["refinementRegions"] = out_r
    if out_d:
        cfg["distanceRefinement"] = out_d
    if regions_out:
        cfg["regions"] = regions_out
        # the cells outside the regions: a name that no cellZone has (cutmesh's default is fluid)
        taken = {r["name"] for r in regions_out}
        if "fluid" in taken:
            cfg["defaultRegion"] = next(n for n in ("fluid0", "fluid1", "fluid2", "domain0")
                                        + tuple(f"default{i}" for i in range(len(taken) + 1)) if n not in taken)
            N.note(f"{SNAPPY} refinementSurfaces", f"the cells outside the cellZones are the region "
                   f"{cfg['defaultRegion']} (defaultRegion: a cellZone is named fluid)")

    ignored = [k for k in ("maxLocalCells", "maxGlobalCells", "minRefinementCells", "maxLoadUnbalance",
                           "allowFreeStandingZoneFaces", "planarAngle", "useTopologicalSnapDetection",
                           "handleSnapProblems", "interfaceRefine", "nCellZoneErodeIter")
               if k in cmc]
    if ignored:
        N.note(f"{SNAPPY} castellatedMeshControls", "no counterpart, not read: " + ", ".join(ignored))
    if _flag(sd.get("snap", "true")) and isinstance(sd.get("snapControls"), dict) and sd["snapControls"]:
        N.note(f"{SNAPPY} snapControls", "no counterpart, not read: cutmesh cuts the cells with the surface "
               "(snapTolerance and featureSnapTolerance set how far points move to it)")

    # ---- layers
    alc = sd.get("addLayersControls") if isinstance(sd.get("addLayersControls"), dict) else foamdict.FoamDict()
    if _flag(sd.get("addLayers", "false")):
        cfg["addLayers"] = _layers(alc, cfg, geo, boundary, bm, N)
    # ---- quality
    mq = sd.get("meshQualityControls") if isinstance(sd.get("meshQualityControls"), dict) else None
    if mq is not None:
        q = {}
        if isinstance(mq.get("maxNonOrtho"), (int, float)) and 0 < mq["maxNonOrtho"] <= 90:
            q["maxNonOrtho"] = float(mq["maxNonOrtho"])
        if isinstance(mq.get("maxInternalSkewness"), (int, float)) and mq["maxInternalSkewness"] > 0:
            q["maxSkewness"] = float(mq["maxInternalSkewness"])
        rel = mq.get("relaxed")
        if isinstance(rel, dict):
            rq = {}
            if isinstance(rel.get("maxNonOrtho"), (int, float)) and 0 < rel["maxNonOrtho"] <= 90:
                rq["maxNonOrtho"] = float(rel["maxNonOrtho"])
            if isinstance(rel.get("maxInternalSkewness"), (int, float)) and rel["maxInternalSkewness"] > 0:
                rq["maxSkewness"] = float(rel["maxInternalSkewness"])
            if rq and q:
                q["relaxed"] = rq
        if q:
            cfg["meshQuality"] = q
        rest = [k for k in mq if k not in ("maxNonOrtho", "maxInternalSkewness", "relaxed", "FoamFile")]
        if rest:
            N.note(f"{SNAPPY} meshQualityControls", "no counterpart, not read: " + ", ".join(rest))
    cfg["//convert"] = [f"{n['where']}: {n['message']}" for n in N.items]
    return cfg, N.items


def _layers(alc, cfg, geo, boundary, bm, N):
    """addLayers of addLayersControls"""
    where = f"{SNAPPY} addLayersControls"
    patches = set(cfg.get("surfaceRefinement", {}))
    patches |= set((cfg.get("externalFlow") or {}).get("names", {}).values())
    lay = alc.get("layers") if isinstance(alc.get("layers"), dict) else foamdict.FoamDict()
    out = {"patches": [], "relativeSizes": _flag(alc.get("relativeSizes", "true"))}
    glob = {}
    for k, nk in (("expansionRatio", "expansionRatio"), ("finalLayerThickness", "finalLayerThickness"),
                  ("firstLayerThickness", "firstLayerThickness"), ("minThickness", "minThickness")):
        if isinstance(alc.get(k), (int, float)) and alc[k] > 0:
            glob[nk] = float(alc[k])
    if "thickness" in alc:
        N.lost(where, "thickness (the total) is not converted: give finalLayerThickness or firstLayerThickness")
    if "firstLayerThickness" in glob and "finalLayerThickness" in glob:
        del glob["finalLayerThickness"]
        N.note(where, "firstLayerThickness and finalLayerThickness: firstLayerThickness is used")
    out.update(glob)
    per, counts = {}, []
    for pn in sorted(patches):
        e = _lookup(lay, pn)
        if not isinstance(e, dict) or not isinstance(e.get("nSurfaceLayers"), int) or e["nSurfaceLayers"] < 1:
            continue
        out["patches"].append(pn)
        counts.append(e["nSurfaceLayers"])
        p = {"nLayers": e["nSurfaceLayers"]}
        given = {k: float(e[k]) for k in ("expansionRatio", "finalLayerThickness", "firstLayerThickness")
                 if isinstance(e.get(k), (int, float)) and e[k] > 0}
        if "firstLayerThickness" in given and "finalLayerThickness" in given:
            del given["finalLayerThickness"]
            N.note(f"{where} layers {pn}", "firstLayerThickness and finalLayerThickness: firstLayerThickness is used")
        for k, v in given.items():
            if v != glob.get(k):
                p[k] = v
        per[pn] = p
    if not out["patches"]:
        N.lost(where, "addLayers true, but no patch has nSurfaceLayers: no layers")
        return None
    n0 = max(set(counts), key=lambda c: (counts.count(c), c))      # the most common, else the most
    out["nLayers"] = n0
    per = {k: {kk: vv for kk, vv in v.items() if not (kk == "nLayers" and vv == n0)} for k, v in per.items()}
    per = {k: v for k, v in per.items() if v}
    if per:
        out["patchLayers"] = per
    rest = [k for k in alc if k not in ("layers", "relativeSizes", "expansionRatio", "finalLayerThickness",
                                        "firstLayerThickness", "minThickness", "thickness")]
    if rest:
        N.note(where, "no counterpart, not read: " + ", ".join(rest))
    return out


def dumps(v, indent=0, width=110):
    """JSON with short lists and objects on one line (as examples/all_options)"""
    import json
    flat = json.dumps(v, ensure_ascii=False)
    if not isinstance(v, (dict, list)) or len(flat) + indent <= width:
        return flat
    pad = " " * (indent + 2)
    if isinstance(v, list):
        return "[\n" + ",\n".join(pad + dumps(x, indent + 2, width) for x in v) + "\n" + " " * indent + "]"
    items = [pad + json.dumps(k, ensure_ascii=False) + ": " + dumps(x, indent + 2, width) for k, x in v.items()]
    return "{\n" + ",\n".join(items) + "\n" + " " * indent + "}"


def relocate(cfg, case, folder):
    """the meshDict with its paths (relative to the case) made relative to folder, where it is
    written"""
    case, folder = os.path.abspath(case), os.path.abspath(folder)
    if case == folder:
        return cfg

    def mv(p):
        return os.path.relpath(os.path.join(case, p), folder).replace(os.sep, "/")
    cfg = dict(cfg)
    if "domain" in cfg:
        d = cfg["domain"]
        cfg["domain"] = [mv(p) for p in d] if isinstance(d, list) else mv(d)
    if cfg.get("externalFlow"):
        cfg["externalFlow"] = dict(cfg["externalFlow"], bodies=[mv(b) for b in cfg["externalFlow"]["bodies"]])
    for k in ("refinementRegions", "regions"):
        if cfg.get(k):
            cfg[k] = [dict(r, stl=mv(r["stl"])) if "stl" in r else r for r in cfg[k]]
    cfg["case"] = mv(".")
    return cfg
