"""The JSON report of a run: what `cutmesh ... --json` prints and run() writes to
CASE/cutmesh_report.json, for scripts and AI agents.

    {"cutmesh": "2.0.0", "reportVersion": 1, "command": "mesh", "status": "ok" | "warn" | "error",
     "exitCode": 0, "case": ..., "mesh": {cells, faces, points, patches, cellZones, faceZones},
     "quality": {...}, "checks": {leak, volume, fluidRegions, boundaryDistance},
     "warnings": [{code, message, hint}], "errors": [{code, path, message, hint}],
     "timings": {stage: seconds}, "memory": {peakGB, stagePeakGB: {stage: GB}}, "seconds": total}

REPORT_SCHEMA is the JSON schema of the report (`cutmesh schema --report`).  Every WARNING
line of the log gets a stable code from WARNING_CODES (the message text may change between
versions, the code does not) and a hint how to act on it; the table is also the list in
AGENTS.md.  Exit codes: EXIT_OK 0, EXIT_INPUT 1 (the meshDict, an STL or a file is wrong),
EXIT_QUALITY 2 (meshQuality onViolation "error"), EXIT_FAILED 3 (anything else),
EXIT_CANCELLED 130 (Ctrl-C)."""
import json
import os
import re

from . import __version__

REPORT_VERSION = 1
REPORT_FILE = "cutmesh_report.json"
EXIT_OK, EXIT_INPUT, EXIT_QUALITY, EXIT_FAILED = 0, 1, 2, 3
EXIT_CANCELLED = 130                 # as shells give for a command that Ctrl-C stopped

# (code, regular expression searched in the WARNING line, hint)
WARNING_CODES = [
    ("meshDict.unknownKey", r"meshDict: unknown key",
     "The key is ignored: fix its spelling (the message names the closest known key) or remove it."),
    ("meshDict.duplicateKey", r"meshDict: key .* is given more than once",
     "Only the last value of the key is used: remove the others."),
    ("meshDict.deprecated", r"meshDict: .* is deprecated",
     "Use the key the message names instead; the old one goes in the next major version."),
    ("meshDict.snapTolerance", r"meshDict: snapTolerance",
     "Keep snapTolerance within 0.2 to 0.45 (default 0.3)."),
    ("meshDict.unknownSolid", r"not a solid of the domain STL",
     "Use the solid names of the domain STL (the log line 'domain: ... regions [...]' lists them)."),
    ("stl.openEdges", r"open edges",
     "Close the STL (watertight surface), or give insidePoint (a point in the fluid) to mesh it with its holes;"
     " without it inside/outside may be wrong near them. strictInput true stops here."),
    ("stl.nonManifoldEdges", r"non-manifold edges",
     "Repair the STL so that each edge has two triangles; strictInput true stops here."),
    ("stl.inconsistentOrientation", r"disagree on orientation",
     "Orient all triangles of the STL consistently (normals out of the fluid); the volume check is skipped."),
    ("size.memory", r"the settings ask for at least|: the fill from it needs about",
     "Lower the refinement levels or raise baseCellSize, or mesh on a machine with more memory."),
    ("size.cellsLargerThanDomain", r"the smallest cell \(.*\) is larger than the domain",
     "Lower baseCellSize, or refine the surfaces (surfaceRefinement), to at least 3 cells across the fluid"
     " (one for a 2D mesh); check the unit of the STL (metres)."),
    ("cylindricalBase.cartesianOnly", r"work on a Cartesian base only",
     "Remove fillThinGaps / fillThinWalls / thinCutCells, or refine the surfaces one level more (see the manual)."),
    ("cylindricalBase.stlClipped", r"baseMesh: outer radius",
     "Raise baseMesh.rOuter (or the outer block radius) to cover the STL."),
    ("distanceRefinement.noPatch", r"distanceRefinement: none of the patches",
     "Name patches (solids) of the domain STL in distanceRefinement.patches."),
    ("mesh.facesSharedByMoreThanTwoCells", r"faces shared by more than two cells",
     "Internal error of the cut: report it with the STL and the meshDict."),
    ("externalFlow.seedOutside", r"the seed point is in no cell",
     "Move externalFlow.seed into the fluid (outside the bodies, inside the box)."),
    ("fluid.separateRegions", r"the fluid has \d+ separate regions",
     "Check for gaps closed by the mesh: refine there (gapRefinement, autoGapRefinement) or check the STL."),
    ("fluid.bothSides", r"the fluid is on both sides of",
     "The mesh has no wall where the fluid is on both sides of the surface: put insidePoint (externalFlow.seed)"
     " in the fluid, not in a body, and close the holes of the solids the message names (a hole larger than about"
     " 1.5 cells of the surface level lets the fluid in). A plate must have a thickness."),
    ("volume.mismatch", r"mesh volume differs from the STL volume",
     "Check that the STL is closed and not self-intersecting, or refine where fluid thinner than the cells was lost."),
    ("boundary.farFromSTL", r"boundary faces far from the STL",
     "The STL is probably not watertight: close it."),
    ("boundary.solidLost", r"touch the fluid but got no faces in the mesh",
     "Refine the solids the message names (surfaceRefinement) to cells smaller than they are, or take them out"
     " of the STL if the mesh does not need them."),
    ("boundary.symmetryPlaneNotPlanar", r"of type symmetryPlane is not planar",
     "Refine where the log says (a body, or a feature thinner than the cells, meets the plane and bends its faces),"
     " or give the patch the type symmetry."),
    ("leak.throughWall", r"leak check: \d+ lines within cells cross a solid wall",
     "Fluid on both sides of a solid wall is joined: refine that solid at the positions given (surfaceRefinement of"
     " that solid, refinementRegions) to cells about as thick as the wall. Raise fillThinWalls only when"
     " leak.fillThinWallsExhausted is reported too."),
    ("leak.fillThinWallsExhausted", r"fillThinWalls \(\d+\) used all its passes",
     "Raise fillThinWalls, or refine the thin walls."),
    ("mesh.wallPockets", r"pockets of small cells at a wall joined to the fluid through one cell only",
     "Tiny cells against a wall that only one cell joins to the fluid can give extreme pressures in the solver:"
     " look at them (checks.wallPockets gives their cells and where) before running it. A refinementRegions"
     " entry around one removes it, but the mesh changes elsewhere too and others can appear: check the"
     " warning again."),
    ("mesh.openCells", r"open cells: their faces do not close them",
     "Cells whose faces do not close them: checkMesh fails on those with closedness over 1e-6, and solvers"
     " can diverge there. Look at them (checks.openCells gives the cells and where): from the layers, mesh"
     " again without addLayers to see if the mesh before the layers has them; report them with the STL and"
     " the meshDict."),
    ("zone.notRevolution", r"is not a surface of revolution",
     "Check the rotating zone's origin and axis (a sliding zone must be a surface of revolution about them)."),
    ("zone.foreignDictionary", r"\(not written by this run\) names cellZone",
     "A dictionary written by hand names a zone this mesh does not have: update or remove it."),
    ("quality.criteria", r"meshQuality: the mesh breaks the criteria",
     "Faces break meshQuality: refine where the log lists the worst faces. Do not relax the limits to make a mesh"
     " pass: that is for whoever set them to decide."),
    ("mesh.facePyramids", r"faces with an inverted face pyramid",
     "Faces whose pyramid to a cell centre is inverted: checkMesh fails on them and solvers can diverge"
     " there (checks.checkMeshLimits.facePyramids counts them as openfoam.org and openfoam.com compute"
     " warped faces). Report them with the STL and the meshDict; from the layers, lower the layer"
     " thickness or the number of layers."),
    ("quality.checkMeshLimits", r"faces over checkMesh's limits",
     "Faces over OpenFOAM's checkMesh limits (non-orthogonality 70, skewness 4; checks.checkMeshLimits gives the"
     " worst and where): refine there (refinementRegions), or, if the solver settings allow them (non-orthogonal"
     " correctors), put the limits that the user of the mesh accepts in meshQuality."),
    ("regions.regionPropertiesStale", r"constant/regionProperties \(not written by cutmesh\) is in the case",
     "Update or remove the hand-written constant/regionProperties."),
    ("regions.regionPropertiesMissing", r"does not name the regions",
     "Add the regions the message lists to the hand-written constant/regionProperties."),
    ("decompose.staleProcessors", r"processor directories .* hold an older mesh",
     "Remove the processor directories left from an earlier mesh or run."),
    ("layers.invalidCells", r"addLayers: WARNING",
     "Lower the layer thickness or the number of layers. Do not relax meshQuality to keep them: that is for whoever"
     " set the limits to decide."),
    ("convert.notConverted", r"WARNING: convert: ",
     "The snappyHexMesh entry the message names is not in the meshDict: add its effect by hand (or change the"
     " case as the message says), or keep it out if the mesh does not need it."),
]
_COMPILED = [(c, re.compile(p), h) for c, p, h in WARNING_CODES]


def codes_markdown():
    """the warning codes and hints as a Markdown table (AGENTS.md and the Agent Skill hold it;
    a test keeps them equal)"""
    return "\n".join(["| Code | What to do |", "|---|---|"]
                     + [f"| `{c}` | {h} |" for c, _, h in WARNING_CODES]) + "\n"


def is_warning(line):
    return "WARNING" in line


def classify(line):
    """(code, hint) of a WARNING line; ("other", None) if no entry matches"""
    for code, rx, hint in _COMPILED:
        if rx.search(line):
            return code, hint
    return "other", None


def warnings_of(lines):
    out = []
    for s in lines:
        if is_warning(s):
            code, hint = classify(s)
            msg = re.sub(r"^\s*(?:addLayers: )?WARNING:?\s*", "", s)
            out.append({"code": code, "message": msg, "hint": hint})
    return out


_PATH = re.compile(r"([A-Za-z_]\w*(?:\[\d+\])?(?:\.[A-Za-z_]\w*(?:\[\d+\])?)*)")
_REQUIRED = re.compile(r":\s+([A-Za-z_]\w*)(?: \([^)]*\))? (?:is required|must )")


def error_path(problem):
    """the meshDict key a problem of validate_config names, as "rotatingZones[0].cylinder.radius";
    None when it names none (a file name, a sentence about two keys)"""
    from .schema import meshdict_schema
    p = re.sub(r" \('[^']*'\)", "", problem)          # rotatingZones[0] ('rotor').cylinder
    m = _PATH.match(p)
    if not m:
        return None
    path = m.group(1)
    if re.split(r"[.\[]", path)[0] not in meshdict_schema()["properties"]:
        return None
    r = _REQUIRED.match(p[m.end():])                   # "...cylinder: radius is required"
    return path + "." + r.group(1) if r else path


def errors_of(exc):
    """the error entries of an exception: one per meshDict problem for a ConfigError"""
    from .config import ConfigError
    from .geometry import STLError
    if isinstance(exc, KeyboardInterrupt):
        return [{"code": "cancelled", "path": None, "message": "interrupted before the end",
                 "hint": "Run it again. The mesh in the case may be missing, incomplete or from an earlier run:"
                         " do not use it."}]
    if isinstance(exc, ConfigError):
        out = []
        for p in exc.problems:
            path = error_path(p)
            if "did you mean" in p:
                hint = p[p.index("did you mean"):].strip(" ()?") + "?"
            elif "file not found" in p:
                hint = ("Check the file name: paths in the meshDict are read from the meshDict's folder"
                        " (or are absolute).")
            else:
                hint = ("Fix the setting the path names; `cutmesh schema` gives the keys and the values"
                        " they take.")
            out.append({"code": "meshDict.invalid", "path": path, "message": p, "hint": hint})
        return out
    if isinstance(exc, STLError) and "pip install" in str(exc):     # externalFlow without manifold3d
        return [{"code": "dependency.missing", "path": None, "message": str(exc),
                 "hint": "Install the package: " + str(exc)[str(exc).index("pip install"):].strip() + "."}]
    from .flood import OpenSurfaceLeak
    if isinstance(exc, OpenSurfaceLeak):
        return [{"code": "insidePoint.leak", "path": "insidePoint", "message": str(exc),
                 "at": [float(v) for v in exc.near], "file": getattr(exc, "file", None),
                 "hint": "The fill from insidePoint leaves the surface through a hole near `at` (the path out is"
                         " in `file`, VTK for ParaView): close the hole in the STL; or, if coarser cells"
                         " are acceptable there, lower that solid's surfaceRefinement level until the hole is"
                         " smaller than about 1.5 cells (refining makes the cells smaller and the hole larger in"
                         " cells); check that insidePoint is in the fluid."}]
    if isinstance(exc, STLError):
        return [{"code": "stl.invalid", "path": None, "message": str(exc),
                 "hint": ("Check the surface file: it must be a closed surface of triangles (STL, ASCII or"
                          " binary, OBJ or legacy VTK).")}]
    if isinstance(exc, FileNotFoundError):
        if str(exc).startswith("no mesh in"):
            hint = ("Mesh the case first (cutmesh mesh), or check the case: -case DIR is read from the current"
                    " directory, the meshDict's case from the meshDict's folder.")
        else:
            hint = "Check the path: the meshDict on the command line is read from the current directory."
        return [{"code": "file.notFound", "path": None, "message": str(exc), "hint": hint}]
    from .mesher import LeakError, MeshQualityError
    if isinstance(exc, LeakError):
        return [{"code": "leak.throughWall", "path": "checkLeaks", "message": str(exc),
                 "hint": "The mesh was written for inspection: refine that solid at the positions of"
                         " checks.leak.at (the lines are in checks.leak.file) with surfaceRefinement of that solid"
                         " or refinementRegions, to cells about as thick as the wall. Raise fillThinWalls only"
                         " when leak.fillThinWallsExhausted is reported too."}]
    if isinstance(exc, MeshQualityError):
        return [{"code": "quality.criteria", "path": "meshQuality", "message": str(exc),
                 "hint": "The mesh was written for inspection: refine where the worst faces are. Do not relax"
                         " meshQuality to make it pass: that is for whoever set the limits to decide."}]
    return [{"code": "failed", "path": None, "message": f"{type(exc).__name__}: {exc}",
             "hint": "Unexpected failure: report it with the STL and the meshDict."}]


def exit_code(exc):
    from .config import ConfigError
    from .geometry import STLError
    from .mesher import MeshQualityError
    if exc is None:
        return EXIT_OK
    if isinstance(exc, KeyboardInterrupt):
        return EXIT_CANCELLED
    if isinstance(exc, MeshQualityError):
        return EXIT_QUALITY
    if isinstance(exc, (ConfigError, STLError, FileNotFoundError)):
        return EXIT_INPUT
    return EXIT_FAILED


def _plain(v):
    import numpy as np
    if isinstance(v, (bool, np.bool_)):
        return bool(v)
    if isinstance(v, (int, np.integer)):
        return int(v)
    if isinstance(v, (float, np.floating)):
        return float(v)
    return v


def bad_tet_where(faces, R):
    """the faces failing the tet test by where they are: "internal" or the patch name"""
    import numpy as np
    faces = np.asarray(faces, np.int64)
    out = {}
    n = int(np.sum(faces < len(R["neighbour"])))
    if n:
        out["internal"] = n
    for p in R.get("patches") or ():
        k = int(np.sum((faces >= p["startFace"]) & (faces < p["startFace"] + p["nFaces"])))
        if k:
            out[p["name"]] = out.get(p["name"], 0) + k
    return out


def quality_of(R):
    q = R.get("quality")
    if not q:
        return None
    out = {k: _plain(v) for k, v in q.items() if not k.startswith("_")}
    if q.get("_badTet") is not None:
        out["badTetDecompWhere"] = bad_tet_where(q["_badTet"][0], R)
    if R.get("quality_report") is not None:
        out["criteria"] = R["quality_report"]
    return out


def mesh_of(R):
    nei = R["neighbour"]
    nC = int(max(R["owner"].max(), nei.max() if len(nei) else 0)) + 1
    return {"cells": nC, "faces": int(len(R["owner"])), "internalFaces": int(len(nei)),
            "points": int(len(R["points"])),
            "patches": [{"name": p["name"], "type": p.get("type", "patch"), "faces": int(p["nFaces"])}
                        for p in R["patches"]],
            "cellZones": {k: int(len(v)) for k, v in (R.get("cell_zones") or {}).items()},
            "faceZones": {k: int(len(v[0])) for k, v in (R.get("face_zones") or {}).items()},
            "regionZones": {k: int(len(v)) for k, v in (R.get("region_zones") or {}).items()} or None}


def build(command, lines, *, R=None, case=None, exc=None, seconds=None, extra=None):
    """the report of a command: R the mesh (mesher.run's result) if there is one, lines the
    log lines, exc the exception that stopped it"""
    warns = warnings_of(lines)
    errs = errors_of(exc) if exc is not None else []
    code = exit_code(exc)
    status = "error" if exc is not None else ("warn" if warns else "ok")
    rep = {"cutmesh": __version__, "reportVersion": REPORT_VERSION, "command": command, "status": status,
           "exitCode": code, "case": os.path.abspath(case) if case else None}
    if R is not None and "owner" in R:
        rep["mesh"] = mesh_of(R)
        rep["quality"] = quality_of(R)
        rep["checks"] = R.get("checks") or {}
        lay = dict(R.get("layer_report") or {})
        if R.get("layer_yplus"):
            lay["yPlus"] = [_plain(y) for y in R["layer_yplus"]]
        if lay:
            rep["layers"] = lay
        T = R.get("timer")
        if T is not None and getattr(T, "steps", None):
            tm = {}
            for k, v in T.steps:
                tm[k] = round(tm.get(k, 0.0) + float(v), 3)
            rep["timings"] = tm
        if T is not None and getattr(T, "memory", None):
            gb = 1024 ** 3
            st = {}
            for k, v in T.memory:
                if v is not None:
                    st[k] = round(max(st.get(k, 0.0), v / gb), 3)
            pk = T.peak() if hasattr(T, "peak") else None
            if st or pk is not None:
                rep["memory"] = {"peakGB": None if pk is None else round(pk / gb, 3), "stagePeakGB": st}
    rep["warnings"] = warns
    rep["errors"] = errs
    if seconds is not None:
        rep["seconds"] = round(float(seconds), 3)
    if extra:
        rep.update(extra)
    return rep


def dumps(rep, ascii=False):
    """ascii True: non-ASCII characters escaped (stdout on a console that cannot print them)"""
    return json.dumps(_finite(rep), indent=1, ensure_ascii=ascii, default=_default, allow_nan=False) + "\n"


def _finite(v):
    """NaN and infinities as null (they are not JSON)"""
    import math
    import numpy as np
    if isinstance(v, dict):
        return {k: _finite(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_finite(x) for x in v]
    if isinstance(v, np.ndarray):
        return _finite(v.tolist())
    if isinstance(v, (float, np.floating)) and not math.isfinite(v):
        return None
    return v


def _default(o):
    import numpy as np
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    raise TypeError(f"not JSON serializable: {type(o).__name__}")


def write(case_dir, rep):
    path = os.path.join(case_dir, REPORT_FILE)
    with open(path, "w", encoding="utf-8") as f:
        f.write(dumps(rep))
    return path


_ENTRY = {"type": "object", "required": ["code", "message"],
          "properties": {"code": {"type": "string"}, "message": {"type": "string"},
                         "hint": {"type": ["string", "null"]}, "path": {"type": ["string", "null"]},
                         "at": {"type": "array", "items": {"type": "number"},
                                "description": "insidePoint.leak: the point of the path out closest to the surface"},
                         "file": {"type": ["string", "null"],
                                  "description": "insidePoint.leak: the path out of the surface (VTK)"}}}
_COVERAGE = {"type": "object", "description": "the wall points (wallPoints) with layers of full thickness"
              " (full), reduced ones (reduced) and none (none), as fractions; as the log's 'wall points with full"
              " thickness'", "properties": {"wallPoints": {"type": "integer"}, "full": {"type": "number"},
                                            "reduced": {"type": "number"}, "none": {"type": "number"}}}
_RATIO = {"type": ["object", "null"], "description": "at each layer face, the thickness of the cell outside the"
          " layers over that of the outermost layer cell (twice the distance of each centre from the face, along"
          " its normal; about expansionRatio is a smooth transition): the faces, median, 95th percentile (p95),"
          " largest (max) and where it is (maxAt), the faces over 10, 100 and 1000 (over), and in all (not per"
          " patch) the 10 faces of the largest ratios (worst: the ratio, where, the patch, the cells outside and"
          " of the outermost layer, their thicknesses and the volume of the layer cell over the outside one; a"
          " large ratio is a jump from the layers to the cells outside, also where layers taper off; over and"
          " worst since v2.4.1); not with -noCheck",
          "properties": {"faces": {"type": "integer"}, "median": {"type": "number"}, "p95": {"type": "number"},
                         "max": {"type": "number"}, "maxAt": {"type": "array", "items": {"type": "number"}},
                         "over": {"type": "object", "additionalProperties": {"type": "integer"}},
                         "worst": {"type": "array", "items": {"type": "object", "properties": {
                             "ratio": {"type": "number"}, "at": {"type": "array", "items": {"type": "number"}},
                             "patch": {"type": "string"}, "cells": {"type": "array", "items": {"type": "integer"}},
                             "thickness": {"type": "array", "items": {"type": "number"}},
                             "volumeRatio": {"type": ["number", "null"]}}}}}}

_LIMIT_FACES = {"type": "object", "properties": {
    "limit": {"type": "number"}, "over": {"type": "integer"},
    "worst": {"type": "array", "items": {"type": "array"}}}}

REPORT_SCHEMA = {
    "$schema": "https://json-schema.org/draft/2020-12/schema",
    "title": "cutmesh report",
    "description": "What `cutmesh <command> --json` prints and `cutmesh mesh` writes to CASE/cutmesh_report.json.",
    "type": "object",
    "required": ["cutmesh", "reportVersion", "command", "status", "exitCode", "warnings", "errors"],
    "properties": {
        "cutmesh": {"type": "string", "description": "version of cutmesh"},
        "reportVersion": {"const": REPORT_VERSION},
        "command": {"enum": ["mesh", "validate", "check", "convert"]},
        "status": {"enum": ["ok", "warn", "error"]},
        "exitCode": {"enum": [EXIT_OK, EXIT_INPUT, EXIT_QUALITY, EXIT_FAILED, EXIT_CANCELLED],
                     "description": "0 ok, 1 input error, 2 meshQuality error (mesh written), 3 failure,"
                     " 130 interrupted (Ctrl-C)"},
        "case": {"type": ["string", "null"]},
        "mesh": {"type": "object", "required": ["cells", "faces", "points", "patches"],
                 "properties": {"cells": {"type": "integer"}, "faces": {"type": "integer"},
                                "internalFaces": {"type": "integer"}, "points": {"type": "integer"},
                                "patches": {"type": "array", "items": {
                                    "type": "object", "required": ["name", "type", "faces"],
                                    "properties": {"name": {"type": "string"}, "type": {"type": "string"},
                                                   "faces": {"type": "integer"}}}},
                                "cellZones": {"type": "object", "additionalProperties": {"type": "integer"}},
                                "faceZones": {"type": "object", "additionalProperties": {"type": "integer"}},
                                "regionZones": {"type": ["object", "null"],
                                                "additionalProperties": {"type": "integer"}}}},
        "quality": {"type": ["object", "null"], "description": "the checkMesh-like figures (maxNonOrth,"
                    " maxSkewness, nNegVol, ...) and with meshQuality the faces over its criteria",
                    "properties": {
                        "nOpenCells": {"type": "integer", "description": "cells whose faces do not close them:"
                                       " closedness over 1e-6, or edges of their faces without a partner"
                                       " (checks.openCells; since v2.5.0)"},
                        "nBadTetDecomp": {"type": "integer", "description": "face-triangle tets of"
                                          " non-positive volume (the tet decomposition of particle tracking"
                                          " and sampling; finite-volume solvers do not use it)"},
                        "badTetDecompAt": {"type": "array", "description": "where the worst of them are"
                                           " (face centres, up to 5; since v2.1.0)"},
                        "badTetDecompWhere": {"type": "object", "additionalProperties": {"type": "integer"},
                                              "description": "the faces by where they are: internal or the"
                                              " patch (since v2.1.0)"}}},
        "checks": {"type": "object", "properties": {
            "leak": {"type": "object", "properties": {"lines": {"type": "integer"},
                                                      "at": {"type": "array"},
                                                      "atWallEnds": {"type": "integer"},
                                                      "file": {"type": ["string", "null"],
                                                               "description": "the leak lines (VTK) in the"
                                                               " case: cutmesh_leaks.vtk, or cutmesh_leaks_<k>.vtk"
                                                               " when a file of that name is not cutmesh's;"
                                                               " null without leaks (since v2.1.0)"}}},
            "volume": {"type": "object", "properties": {"mesh": {"type": "number"},
                                                        "stl": {"type": ["number", "null"]},
                                                        "difference": {"type": ["number", "null"]}}},
            "fluidRegions": {"type": "integer"},
            "boundaryDistance": {"type": "object"},
            "wallPockets": {"type": "object", "description": "groups of cells below ratio x the volume of their"
                            " largest neighbour, against a wall, that only one cell (joinedTo) joins to the rest"
                            " of the mesh, before the layers (since v2.4.1): their number and up to 10, the smallest"
                            " volumeRatio (of the group over joinedTo) first; the cell numbers are those of the"
                            " written mesh", "properties": {
                "count": {"type": "integer"}, "ratio": {"type": "number"},
                "items": {"type": "array", "items": {"type": "object", "properties": {
                    "cells": {"type": "array", "items": {"type": "integer"}},
                    "joinedTo": {"type": "integer"}, "volume": {"type": "number"},
                    "volumeRatio": {"type": "number"},
                    "patches": {"type": "array", "items": {"type": "string"}},
                    "at": {"type": "array", "items": {"type": "number"}}}}}}},
            "openCells": {"type": "object", "description": "the cells whose faces do not close them (since v2.5.0):"
                          " geometric, closedness |sum Sf| / sum |Sf| over 1e-6 (checkMesh's open cells; with"
                          " meshQuality a breach of the criteria), and topological, edges of their faces without"
                          " a partner in the cell while the faces close it numerically; up to 10, the worst first",
                          "properties": {
                "count": {"type": "integer"}, "geometric": {"type": "integer"},
                "topological": {"type": "integer"}, "maxClosedness": {"type": "number"},
                "items": {"type": "array", "items": {"type": "object", "properties": {
                    "cell": {"type": "integer"}, "closedness": {"type": "number"},
                    "openEdges": {"type": "integer"},
                    "at": {"type": "array", "items": {"type": "number"}}}}}}},
            "checkMeshLimits": {"type": "object", "description": "the faces over OpenFOAM checkMesh's limits"
                                " (since v2.11.0): per limit (maxNonOrtho 70, maxSkewness 4) the limit, the faces"
                                " over it and up to 3 worst [value, owner cell centre]; checked: the limits"
                                " meshQuality does not set, which give the warning quality.checkMeshLimits",
                                "properties": {
                "checked": {"type": "array", "items": {"type": "string"}},
                "maxNonOrtho": _LIMIT_FACES, "maxSkewness": _LIMIT_FACES,
                "facePyramids": {"type": "object", "description": "the faces with an inverted face pyramid,"
                                 " as openfoam.org (org) and openfoam.com (com) compute warped faces' centres"
                                 " (since v2.12.0)", "properties": {"org": {"type": "integer"},
                                                                     "com": {"type": "integer"}}}}}}},
        "layers": {"type": "object", "description": "the boundary layers (addLayers; since v2.2.0)", "properties": {
            "yPlus": {"type": "array", "description": "per group of patches with addLayers.yPlus: the patches,"
                      " the target y+, velocity, length and nu given, Re, Cf (turbulent flat plate), uTau, the"
                      " distance of the first cell centre from the wall (wallDistance) and the first layer's"
                      " thickness (firstLayerThickness), in metres",
                      "items": {"type": "object", "properties": {
                          "patches": {"type": "array", "items": {"type": "string"}},
                          "target": {"type": "number"}, "velocity": {"type": "number"},
                          "length": {"type": "number"}, "nu": {"type": "number"}, "Re": {"type": "number"},
                          "Cf": {"type": "number"}, "uTau": {"type": "number"},
                          "wallDistance": {"type": "number"}, "firstLayerThickness": {"type": "number"}}}},
            "layerCells": {"type": "integer", "description": "the cells of the layers"},
            "seconds": {"type": "object", "description": "the time of the layers (since v2.7.0): before the"
                        " validity iterations (setup), the iterations, and the mesh with the layers (result),"
                        " summed over the groups of patches", "properties": {
                "setup": {"type": "number"}, "iterations": {"type": "number"}, "result": {"type": "number"}}},
            "iterations": {"type": "integer", "description": "the validity iterations (since v2.7.0)"},
            "coverage": _COVERAGE,
            "thicknessRatio": _RATIO,
            "patches": {"type": "object", "description": "per patch with layers", "additionalProperties": {
                "type": "object", "properties": {"nLayers": {"type": "integer"}, "coverage": _COVERAGE,
                                                 "thicknessRatio": _RATIO}}}}},
        "input": {"type": "object", "description": "validate: what the input gives (STL, levels, cells)"},
        "warnings": {"type": "array", "items": _ENTRY},
        "errors": {"type": "array", "items": _ENTRY},
        "timings": {"type": "object", "additionalProperties": {"type": "number"}},
        "memory": {"type": "object", "description": "resident memory in GB (2^30 bytes; since v2.7.0): the peak"
                   " of the process (peakGB; null where it cannot be read) and the peak during each stage of"
                   " timings (stagePeakGB): exact where the stage raised the peak of the process, else the"
                   " largest of samples every 0.05 s (Linux, Windows; on macOS only the stages that raised"
                   " the peak)", "properties": {
            "peakGB": {"type": ["number", "null"]},
            "stagePeakGB": {"type": "object", "additionalProperties": {"type": "number"}}}},
        "seconds": {"type": "number"},
        "convert": {"type": "object", "description": "cutmesh convert, and cutmesh mesh --snappy: the meshDict made"
                    " from the snappyHexMesh case (since v2.3.0)", "properties": {
            "file": {"type": ["string", "null"], "description": "the meshDict written (convert)"},
            "meshDict": {"type": ["object", "null"], "description": "null when convert stopped before it"},
            "notes": {"type": "array", "items": {
                "type": "object", "required": ["where", "message", "converted"],
                "properties": {"where": {"type": "string", "description": "file:line and key"},
                               "message": {"type": "string"},
                               "converted": {"type": "boolean", "description": "false: the entry is not in"
                                             " the meshDict (a WARNING convert.notConverted)"}}}}}},
    },
}
