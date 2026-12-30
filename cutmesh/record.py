"""Runs with a record: `cutmesh run request.json`, and validate and check of a request.

A request (schemas/request.schema.json) names a case and a run, holds the meshDict as its
parameters and says where the run goes (output_dir, read from the folder of the request).
execute() carries it out through the same functions as the other commands (api.py) and leaves in
output_dir, which must be new or empty:

    request.json           the request as it was received
    resolved_input.json    the meshDict that was used, for `cutmesh mesh` with the same version
    effective_values.json  the values of the settings the meshDict leaves out, and where they come from
    run.log                the log
    progress.json          the last stage that ended and the time so far, while the run is on
    case/                  run: the OpenFOAM case, with cutmesh_report.json
    manifest.json          when, where, with what and from what the run was made
    evidence.json          the checks and their results, the reasons, the SHA-256 of the files
    report.json            the result; written last: a folder without it is of a run that is on or was killed

A run can name the run it comes from (parent, its output_dir) and why it is made (reason): the
manifest then lists what differs, and evidence.json names that run.  make_request() writes the
request of a run from a meshDict or from an earlier run, with settings changed.

Only this module knows the common format (the schemas in cutmesh/schemas, versions 1.0 and 1.1);
its contents all come from the report of the command (report.py).  A mesh is not a solution: there
is no convergence to report, nothing is compared with measurements, and no run is ever eligible
for a ranking.
"""
import datetime
import hashlib
import json
import math
import os
import platform
import re
import sys
import threading
import time
import traceback

from . import __version__
from . import report as rpt
from .config import ConfigError

TOOL = "cutmesh"
CORE_VERSION, EXTRA_VERSION = "1.0", "1.1"      # request, report, manifest / the other documents
# the files of cutmesh/schemas (MIT, LICENSE.schemas.txt), from the commit
# 5a2ca851d5a3de67c54099c089c34ef0fb13a89d of the common specification; not to be edited here
SCHEMAS = ("request", "report", "manifest", "capabilities", "progress", "evidence", "intake_error",
           "preprocessor-report")
OPERATIONS = ("run", "validate", "check")

_ID = re.compile(r"[a-zA-Z0-9][a-zA-Z0-9_.-]*")
_REQUEST_KEYS = ("schema_version", "tool", "case_id", "run_id", "operation", "parameters", "output_dir")
_HINT = "See the message and run.log."


# ------------------------------------------------------------------ what cutmesh offers
def get_schema(name, lang="ja"):
    """a JSON Schema as a dict: "parameters" (the meshDict; lang "ja" or "en"), "native-report"
    (cutmesh_report.json and --json), or one of SCHEMAS"""
    if name == "parameters":
        from .schema import meshdict_schema
        return meshdict_schema(lang)
    if name == "native-report":
        return json.loads(json.dumps(rpt.REPORT_SCHEMA))
    if name not in SCHEMAS:
        raise ValueError(f"no schema {name!r}; schemas: {', '.join(schema_names())}")
    return json.loads(schema_text(name))


def schema_names():
    return ("parameters",) + SCHEMAS + ("native-report",)


def schema_text(name):
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "schemas", name + ".schema.json"),
              encoding="utf-8") as f:
        return f.read()


def capabilities():
    """what this version can do, how to get its schemas and what it does not do"""
    return {
        "schema_version": EXTRA_VERSION, "tool": TOOL, "tool_version": __version__,
        "core_schema_versions": [CORE_VERSION], "operations": list(OPERATIONS),
        "schemas": {n: f"cutmesh schema {n}" + (" --lang en" if n == "parameters" else "") for n in schema_names()},
        "features": ["intake_error", "progress", "evidence", "preprocessor-report", "sha256", "tracking_id", "lineage"],
        "limitations": [
            "Meshes only: no flow is solved (convergence_status is always not_applicable), nothing is compared with"
            " measurements (validation_status is always not_evaluated), and no run is eligible for a ranking.",
            "No graphical interface: cutmesh is a mesher for the command line and Python. The meshDict form of the"
            " documentation site edits the settings, and ParaView shows the mesh.",
            "Whether a mesh suits a simulation is not judged: see the warnings, and the checks of evidence.json.",
            "quality_status is passed only with maxNonOrtho or maxSkewness in parameters.meshQuality, and failed"
            " when a required check fails, also with onViolation \"warn\".",
            "Lengths are the coordinates of the STL files, taken as metres without conversion; x-unit in the"
            " parameters schema gives the unit of each number.",
            "output_dir must be new or empty; it and the paths in parameters are read from the folder of the request.",
            "run writes the mesh to output_dir/case: parameters.case is not needed (that of the templates is accepted)."
            " check needs parameters.case, the"
            " case directory of the mesh to check.",
            "resolved_input.json gives the same mesh with the same version of cutmesh on the same machine; another"
            " machine may give slightly different numbers.",
            "A changed setting or surface file needs a new case_id; the same run again keeps the case_id and takes a"
            " new run_id. run --parent refuses what breaks this. Studies are not managed: examples/study shows one.",
            "progress.json names the last stage that ended; the result is in report.json. A killed process leaves"
            " no report.json.",
            "validate and check also take a plain meshDict and then answer in the format of native-report; a file"
            " that is not JSON gets an intake_error there only with --tracking-id.",
        ],
        "examples": [
            "cutmesh capabilities --json",
            "cutmesh schema request",
            "cutmesh request meshDict.json --case-id case01 --run-id r001 -o r001.json",
            "cutmesh validate meshDict.json --json",
            "cutmesh run r001.json --json",
            "cutmesh request runs/r001 --case-id case02 --run-id r002 --set surfaceRefinement.default=2 -o r002.json",
            "cutmesh run r002.json --parent runs/r001 --reason \"finer walls\" --json",
            json.dumps({"schema_version": CORE_VERSION, "tool": TOOL, "case_id": "case01", "run_id": "r001",
                        "operation": "run", "output_dir": "runs/r001",
                        "parameters": {"domain": "model.stl", "baseCellSize": 0.01,
                                       "surfaceRefinement": {"default": 1},
                                       "meshQuality": {"maxNonOrtho": 65, "maxSkewness": 4}}}),
        ]}


# ------------------------------------------------------------------ the request
class IntakeError(Exception):
    """a request that cannot be read, or that does not say which run it is: there is no report for
    it, only an intake_error"""

    def __init__(self, code, message, hint):
        super().__init__(message)
        self.code, self.hint = code, hint

    def document(self, tracking_id=None):
        return {"schema_version": EXTRA_VERSION, "kind": "intake_error", "tool": TOOL, "tracking_id": tracking_id,
                "exit_code": rpt.EXIT_INPUT, "code": self.code, "message": str(self), "hint": self.hint,
                "retryable": False}


def check_id(s, what):
    if not isinstance(s, str) or not _ID.fullmatch(s):
        raise ValueError(f"{what} must be letters, digits, _, . and -, starting with a letter or a digit, got {s!r}")
    return s


def _strict_json(raw):
    """the JSON of the bytes raw: UTF-8, no key twice in an object, no NaN or infinity"""
    def pairs(kv):
        d = dict(kv)
        if len(d) < len(kv):
            seen = set()
            raise ValueError(f"the key {next(k for k, _ in kv if k in seen or seen.add(k))!r} is given more than once")
        return d

    def number(s):
        v = float(s)
        if not math.isfinite(v):
            raise ValueError(f"the number {s} is not finite")
        return v
    v = json.loads(raw.decode("utf-8-sig"), object_pairs_hook=pairs, parse_float=number, parse_constant=number)
    json.dumps(v, ensure_ascii=False).encode("utf-8")        # (half a surrogate pair cannot be written again)
    return v


def _read(source):
    """(the request, its bytes, its folder) of a path or a dict (the paths of a dict are read from
    the current directory)"""
    if isinstance(source, dict):
        try:
            raw = (json.dumps(source, ensure_ascii=False, indent=1, default=rpt._default) + "\n").encode("utf-8")
        except (TypeError, ValueError, RecursionError) as e:
            raise IntakeError("request.invalid_json", f"the request cannot be written as JSON: {e}",
                              "Give plain JSON values.") from None
        base = os.getcwd()
    else:
        try:
            with open(source, "rb") as f:
                raw = f.read()
        except OSError as e:
            raise IntakeError("request.not_readable", f"the request cannot be read: {e}",
                              "Check the path: it is read from the current directory.") from None
        base = os.path.dirname(os.path.abspath(source))
    try:
        return _strict_json(raw), raw, base
    except (ValueError, RecursionError) as e:
        raise IntakeError("request.invalid_json", f"the request is not valid JSON: {e}",
                          "Write it as UTF-8 JSON, each key once in an object and every number finite.") from None


def is_request(source, tracking_id=None):
    """is the file or dict given to validate or check a request (not a meshDict)?  A file that is
    not JSON counts as one when there is a tracking_id"""
    if not isinstance(source, dict):
        try:
            with open(source, encoding="utf-8-sig") as f:
                source = json.load(f)
        except (OSError, ValueError, RecursionError):
            return tracking_id is not None
    return isinstance(source, dict) and "schema_version" in source and "parameters" in source


def _identify(req):
    """stop with an IntakeError unless the request says which run of cutmesh it is"""
    if not isinstance(req, dict):
        raise IntakeError("request.invalid", f"a request is a JSON object, got {type(req).__name__}",
                          "`cutmesh schema request` gives its keys.")
    if req.get("schema_version") != CORE_VERSION:
        raise IntakeError("request.unsupported_version", f"schema_version must be {CORE_VERSION!r}, got"
                          f" {req.get('schema_version')!r}", "`cutmesh capabilities` lists the versions it reads.")
    if req.get("tool") != TOOL:
        raise IntakeError("request.wrong_tool", f"tool must be {TOOL!r}, got {req.get('tool')!r}",
                          "Send the request to the tool it names, or correct tool.")
    try:
        check_id(req.get("case_id"), "case_id")
        check_id(req.get("run_id"), "run_id")
        if req.get("operation") not in OPERATIONS:
            raise ValueError(f"operation must be one of {', '.join(OPERATIONS)}, got {req.get('operation')!r}")
    except ValueError as e:
        raise IntakeError("request.unidentified", str(e), "`cutmesh schema request` gives the keys and their"
                          " values.") from None


# ------------------------------------------------------------------ entries of the report
def _entry(code, message, path=None, hint=None, retryable=False):
    return {"code": code, "message": message or code, "path": path, "hint": hint or _HINT, "retryable": retryable}


def pointer(path):
    """the JSON Pointer into the request of a meshDict key as report.py writes it
    (rotatingZones[0].cylinder.radius)"""
    if not path:
        return None
    path = re.sub(r" \('[^']*'\)", "", path)              # rotatingZones[0] ('rotor').cylinder
    return "/parameters/" + "/".join(s.replace("~", "~0").replace("/", "~1")
                                     for s in re.findall(r"[^.\[\]]+", path))


def _entries(native):
    """the warnings or errors of a native report as those of the common one"""
    return [_entry(e["code"], e["message"], pointer(e.get("path")), e.get("hint"), e["code"] == "cancelled")
            for e in native]


_UNKNOWN = re.compile(r"unknown key (?:in (.+): )?'(.*)' is ignored")


def _unknown_keys(lines):
    """an error for each key that validate_config warned it does not know: the commands ignore such
    a key, a request must follow the schema"""
    out = []
    for s in lines:
        m = _UNKNOWN.search(s) if rpt.classify(s)[0] == "meshDict.unknownKey" else None
        if m:
            where = "/parameters" if m.group(1) is None else pointer(m.group(1))
            key = m.group(2).replace("~", "~0").replace("/", "~1")
            out.append(_entry("meshDict.unknownKey", rpt.warnings_of([s])[0]["message"].replace(" is ignored", ""),
                              f"{where}/{key}", "Correct its spelling or remove it; `cutmesh schema parameters` gives"
                              " the keys."))
    return out


class Rejected(Exception):
    """a request that is not carried out: entries, its errors"""

    def __init__(self, entries):
        super().__init__("; ".join(e["message"] for e in entries))
        self.entries = entries


# ------------------------------------------------------------------ the meshDict
def _map_files(md, f):
    """a copy of the meshDict md with f(path) for each file it names"""
    def g(p):                                # (make_request: before the meshDict is checked)
        return [g(x) for x in p] if isinstance(p, list) else f(p) if isinstance(p, str) else p

    def h(v, key):
        return dict(v, **{key: g(v[key])}) if isinstance(v, dict) and key in v else v
    md = h(md, "domain")
    if "externalFlow" in md:
        md = dict(md, externalFlow=h(md["externalFlow"], "bodies"))
    for k in ("refinementRegions", "regions", "rotatingZones"):
        if isinstance(md.get(k), list):
            md = dict(md, **{k: [h(r, "stl") for r in md[k]]})
    return md


def _relative(path, folder):
    """path from folder (as / separated text), or the absolute path where there is no such way
    (another drive).  Between the real folders: .. leads out of those, not out of a link or a short
    (8.3) name; a link to the file itself keeps its name"""
    path = os.path.abspath(path)
    path = os.path.join(os.path.realpath(os.path.dirname(path)), os.path.basename(path))
    try:
        return os.path.relpath(path, os.path.realpath(folder)).replace(os.sep, "/")
    except ValueError:
        return path.replace(os.sep, "/")


# ------------------------------------------------------------------ the run before
class _Parent:
    """the run in folder that another one comes from: its names, version and input"""

    def __init__(self, folder):
        def no(why):
            raise Rejected([_entry("request.parent", f"--parent {folder}: {why}", None, "Give the output_dir of a"
                                   " run whose record is whole (manifest.json, resolved_input.json, evidence.json).")])
        folder = os.fspath(folder)
        docs = {}
        for n in ("evidence", "manifest", "resolved_input"):
            try:
                with open(os.path.join(folder, n + ".json"), "rb") as f:
                    raw = f.read()
                docs[n] = _strict_json(raw)
                if n != "evidence" and {"path": n + ".json", "sha256": hashlib.sha256(raw).hexdigest()} \
                        not in docs["evidence"]["files"]:
                    no(f"{n}.json was changed after the run")
            except OSError as e:
                no(f"no record of a run ({e})")
            except (ValueError, KeyError, TypeError, RecursionError) as e:
                no(f"{n}.json cannot be read: {e}")
        m = docs["manifest"]
        try:
            if (m["tool"], m["schema_version"], m["operation"]) != (TOOL, CORE_VERSION, "run"):
                no("not a run of cutmesh with schema_version " + CORE_VERSION)
            self.case_id, self.run_id, self.version = m["case_id"], m["run_id"], m["tool_version"]
            self.input = _with_checksums(docs["resolved_input"], m["dependencies"])
        except (KeyError, TypeError) as e:
            no(f"manifest.json cannot be read: {type(e).__name__}: {e}")
        self.folder = os.path.realpath(folder)


def _with_checksums(md, dependencies):
    """the meshDict md with {path, sha256} for each file it names"""
    rev = {d["path"]: d["revision"] for d in dependencies}
    return _map_files(md, lambda p: {"path": p, "sha256": rev[p].replace("sha256:", "", 1)})


_OMITTED = {"omitted": True}                 # (a key that one side does not have; null is a value)


def _differences(a, b, path=""):
    """[(JSON pointer, value in a, value in b)] of what differs.  A file is the same when its name
    and contents are, wherever it is (the name can be that of a patch)"""
    if isinstance(a, dict) and isinstance(b, dict):
        if a.keys() == b.keys() == {"path", "sha256"}:
            same = a["sha256"] == b["sha256"] and a["path"].rsplit("/", 1)[-1] == b["path"].rsplit("/", 1)[-1]
            return [] if same else [(path, a, b)]
        out = []
        for k in list(a) + [k for k in b if k not in a]:
            p = path + "/" + k.replace("~", "~0").replace("/", "~1")
            if k in a and k in b:
                out += _differences(a[k], b[k], p)
            else:
                out.append((p, a.get(k, _OMITTED), b.get(k, _OMITTED)))
        return out
    if isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        out = [d for i, (x, y) in enumerate(zip(a, b)) for d in _differences(x, y, f"{path}/{i}")]
        # (a point or a list of names as a whole)
        return [(path, a, b)] if out and not any(isinstance(x, (dict, list)) for x in a + b) else out
    return [] if a == b and isinstance(a, bool) == isinstance(b, bool) else [(path, a, b)]


def effective_values(cfg, levels):
    """the settings the meshDict cfg (as load_config gives it) leaves out, with the values used and
    where each comes from: [{path, value, source, note}].  Only to read: written into the meshDict
    they can change the mesh (a key given and one left out are not the same for some settings).
    levels: those that follow from the surfaces, once they are read (mesher.run)"""
    from .layers import DEFAULTS as LD
    from .mesher import DEFAULTS, layer_spec, quality_limit
    given, mq = set(cfg["_given"]), cfg.get("meshQuality") or {}
    out = []

    def add(path, value, source="default", note=None):
        out.append({"path": path, "value": value, "source": source, "note": note})
    for k, v in DEFAULTS.items():
        if k in given:
            continue
        if k == "mergeMaxNonOrtho" and "maxNonOrtho" in mq:
            add("/" + k, quality_limit(cfg, "maxNonOrtho", k), "meshQuality", "meshQuality.maxNonOrtho")
        elif k == "featureLevel":
            add("/" + k, levels.get(k, v), "derived" if k in levels else "default", "the highest level of the surfaces"
                + (", or the default of featureRefinement" if cfg.get("featureRefinement") else ""))
        elif k == "patchTypes":
            add("/" + k, v, "default", "a patch that is not named is of type wall (the box of externalFlow has"
                " types of its own)")
        else:
            add("/" + k, v)
    if mq and "onViolation" not in mq:
        add("/meshQuality/onViolation", "warn")
    if cfg.get("addLayers") is not None:
        spec, asked = layer_spec(cfg), cfg["addLayers"]
        for k, v in LD.items():
            if k in asked:
                continue
            if k in spec:
                add("/addLayers/" + k, spec[k], "meshQuality", f"meshQuality.{k}")
            elif k == "finalLayerThickness" and (asked.get("firstLayerThickness") or asked.get("yPlus")):
                add("/addLayers/" + k, None, "derived", "from the thickness of the layer at the wall")
            elif k == "minThickness":
                add("/addLayers/" + k, v, "default", "times the local cell size, whatever relativeSizes is")
            else:
                add("/addLayers/" + k, v, "default", "all patches of type wall" if k == "patches" else None)
    return out


# ------------------------------------------------------------------ the checks
def _plan(cfg, operation):
    """the checks of a mesh of the meshDict cfg, before there is one: [{code, required, status, detail}]"""
    mq = cfg.get("meshQuality") or {}
    rows = [("positive_volume", True), ("closed_cells", True), ("face_pyramids", True)]
    rows += [(c, True) for c, k in _LIMITS if k in mq]
    rows += [("leak", cfg["checkLeaks"] == "error"), ("checkmesh_limits", False)]
    if operation != "check":
        rows += [("volume_difference", False), ("fluid_regions", False)]
        if cfg.get("addLayers") is not None:
            rows += [("layer_coverage", False)]
    why = ("needs the mesh: `cutmesh run` carries it out" if operation == "validate" else
           f"not carried out: the {operation} did not get to it")
    return [{"code": c, "required": r, "status": "not_evaluated", "detail": why} for c, r in rows]


_LIMITS = (("max_non_orthogonality", "maxNonOrtho"), ("max_skewness", "maxSkewness"))
_LIMIT_HINT = ("Refine where the log lists the worst faces. Do not relax meshQuality to make the mesh pass: that is for"
               " whoever set the limits to decide.")
_CHECK_HINTS = {
    "positive_volume": "Refine there or lower the layer thickness; do not use the mesh.",
    "closed_cells": "See the warning mesh.openCells; do not use the mesh.",
    "face_pyramids": "See the warning mesh.facePyramids; do not use the mesh.",
    "max_non_orthogonality": _LIMIT_HINT,
    "max_skewness": _LIMIT_HINT,
    "leak": "Refine the solid at the positions given, to cells about as thick as the wall.",
}
_CHECK_PATHS = {"max_non_orthogonality": "/parameters/meshQuality/maxNonOrtho",
                "max_skewness": "/parameters/meshQuality/maxSkewness", "leak": "/parameters/checkLeaks"}


def _judge(plan, native, cfg):
    """fill the results into the checks of _plan, from the native report of the mesh"""
    q, ch = native.get("quality") or {}, native.get("checks") or {}
    crit = (q.get("criteria") or {}).get("criteria") or {}
    done = {}

    def put(code, ok, detail):
        done[code] = ("not_evaluated" if ok is None else "passed" if ok else "failed", detail)
    if "nNegVol" in q:
        put("positive_volume", q["nNegVol"] == 0, f"{q['nNegVol']} cells of volume <= 0")
    if "nBadPyramids" in q:
        put("face_pyramids", q["nBadPyramids"] == 0, f"{q['nBadPyramids']} faces with an inverted face pyramid")
    if ch.get("openCells"):
        n = ch["openCells"]["geometric"]
        put("closed_cells", n == 0, f"{n} open cells (closedness over 1e-6)")
    for code, key in _LIMITS:
        c = crit.get(key)
        if c:
            put(code, c["overRelaxed"] == 0, f"{c['over']} faces over {c['limit']:g}"
                + (f", {c['overRelaxed']} over the relaxed limit {c['relaxedLimit']:g}"
                   if c["relaxedLimit"] != c["limit"] else "") + f"; largest {q[_NATIVE_MAX[key]]:.6g}"
                + ("; worst at " + ", ".join(f"({x[0]:.4g} {x[1]:.4g} {x[2]:.4g})" for _, x in c["worst"])
                   if c["worst"] else ""))
    if ch.get("leak"):
        n = ch["leak"]["lines"]
        put("leak", n == 0, f"{n} lines within cells cross a solid wall"
            + (", e.g. at " + ", ".join(f"({x[0]:.4g} {x[1]:.4g} {x[2]:.4g})" for x in ch["leak"]["at"][:3])
               if n else ""))
    elif cfg["checkLeaks"] is False:
        put("leak", None, "switched off (checkLeaks false)")
    if ch.get("checkMeshLimits"):
        c = ch["checkMeshLimits"]
        n = [(c.get(k) or {}).get("over", 0) for _, k in _LIMITS]
        put("checkmesh_limits", not any(n), f"{n[0]} faces over 70 degrees non-orthogonality, {n[1]} over skewness 4")
    v = ch.get("volume")
    if v:
        d, tol = v["difference"], float(cfg["volumeCheckTolerance"])
        put("volume_difference", None if d is None else abs(d) <= tol, "the STL gives no volume to compare with"
            if d is None else f"mesh volume {d:+.3%} from that of the STL, tolerance {tol:.3%}")
    if ch.get("fluidRegions") is not None:
        put("fluid_regions", ch["fluidRegions"] == 1, f"{ch['fluidRegions']} separate regions of fluid, 1 expected")
    cov = (native.get("layers") or {}).get("coverage")
    if cov:
        put("layer_coverage", None, f"no limit is set; wall points with layers of full thickness {cov['full']:.1%},"
            f" reduced {cov['reduced']:.1%}, none {cov['none']:.1%}")
    return [dict(c, status=done[c["code"]][0], detail=done[c["code"]][1]) if c["code"] in done else c for c in plan]


_NATIVE_MAX = {"maxNonOrtho": "maxNonOrth", "maxSkewness": "maxSkewness"}
# (name, where it is in the native report, unit, definition)
_METRICS = [
    ("cells", ("mesh", "cells"), "1", "number of cells"),
    ("faces", ("mesh", "faces"), "1", "number of faces"),
    ("points", ("mesh", "points"), "1", "number of points"),
    ("max_non_orthogonality", ("quality", "maxNonOrth"), "deg", "largest angle between the normal of an internal"
     " face and the line joining the centres of its cells"),
    ("max_skewness", ("quality", "maxSkewness"), "1", "largest face skewness, defined as in OpenFOAM's checkMesh"),
    ("non_positive_volume_cells", ("quality", "nNegVol"), "1", "number of cells of volume <= 0"),
    ("mesh_volume", ("checks", "volume", "mesh"), "m^3", "volume enclosed by the boundary faces"),
    ("volume_difference", ("checks", "volume", "difference"), "1", "mesh volume / STL volume - 1"),
    ("fluid_regions", ("checks", "fluidRegions"), "1", "number of separate regions of fluid"),
    ("leak_lines", ("checks", "leak", "lines"), "1", "number of lines within cells that cross a solid wall"),
    ("layer_coverage_full", ("layers", "coverage", "full"), "1", "fraction of the wall points with layers of full"
     " thickness"),
    ("min_cells", ("input", "minCells"), "1", "lower bound of the number of cells, from the input"),
    ("max_level", ("input", "maxLevel"), "1", "highest refinement level"),
    ("smallest_cell", ("input", "smallestCell"), "m", "edge of a cell of the highest level"),
]


def _metrics(native):
    out = {}
    for name, where, unit, definition in _METRICS:
        v = native
        for k in where:
            v = v.get(k) if isinstance(v, dict) else None
        if isinstance(v, (int, float)) and math.isfinite(v):
            out[name] = {"value": v, "unit": unit, "definition": definition}
    return out


# ------------------------------------------------------------------ files
def _write_json(path, v, wait=5.0):
    """write v to path through a file beside it: a reader sees the old or the new file, never a part.
    On Windows a file that another process has open (a virus scanner, a reader) cannot be replaced:
    try again for wait seconds"""
    tmp = path + ".tmp"
    end = time.monotonic() + wait
    try:
        with open(tmp, "w", encoding="utf-8", newline="\n") as f:
            f.write(rpt.dumps(v))
        while True:
            try:
                os.replace(tmp, path)
                return
            except PermissionError:
                if os.name != "nt" or time.monotonic() >= end:
                    raise
                time.sleep(0.02)
    except BaseException:
        try:
            os.remove(tmp)
        except OSError:
            pass
        raise


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _files_under(folder):
    """the files under folder as / separated paths from it, sorted"""
    return sorted(os.path.relpath(os.path.join(d, n), folder).replace(os.sep, "/")
                  for d, _, names in os.walk(folder) for n in names)


class _Progress:
    """progress.json: the last stage that ended, and the time so far (written anew every second)"""

    def __init__(self, path, ids, t0):
        self.path, self.ids, self.t0 = path, ids, t0
        self.stage = "started"
        self._lock, self._stop = threading.Lock(), threading.Event()
        self._write()
        self._thread = threading.Thread(target=self._run, name="cutmesh-progress", daemon=True)
        self._thread.start()

    def _run(self):
        while not self._stop.wait(1.0):
            self._write()

    def _write(self):
        with self._lock:
            try:
                _write_json(self.path, dict({"schema_version": EXTRA_VERSION, "tool": TOOL}, **self.ids,
                                            stage=self.stage, elapsed_s=round(max(time.time() - self.t0, 0.0), 3),
                                            iteration=None, monitors={}), wait=0.0)
                return True
            except OSError:              # (on Windows, while a reader has the file open: the next one does it)
                return False

    def __call__(self, name):
        """the stage name (of the log) ended"""
        self.stage = re.sub(r"[^a-zA-Z0-9.-]+", "_", name).strip("_.-") or "stage"
        self._write()

    def close(self):
        self._stop.set()
        self._thread.join()
        self.stage = "finished"
        for _ in range(20):
            if self._write():
                break
            time.sleep(0.05)


# ------------------------------------------------------------------ a run
class _Run:
    """one request on its way: the steps of execute(), and what is known so far"""

    def __init__(self, req, raw, base, invocation, log, parent=None, reason=None):
        self.parent_folder, self.reason = parent, reason
        self.parent, self.parent_case_id, self.changes = None, None, []
        self.req, self.raw, self.base, self.invocation, self.user_log = req, raw, base, invocation, log
        self.t0, self.started = time.time(), datetime.datetime.now().astimezone()
        self.ids = {"case_id": req["case_id"], "run_id": req["run_id"]}
        self.operation = req["operation"]
        self.out = None                      # output_dir, once it is this run's
        self.logfile = self.progress = None
        self.cfg = self.resolved = None      # the meshDict in effect, and the path of its file
        self.dependencies, self.checks, self.native = [], [], {}
        self.errors, self.warnings = [], []
        self.exit_code, self.stop_reason = rpt.EXIT_FAILED, "failed"
        self.error = self.traceback = None

    def log(self, s):
        if self.logfile is not None:
            self.logfile.write(f"{s}\n")
        if self.user_log is not None:
            self.user_log(s)

    # -------------------------------------------------- before the mesh
    def check_operation(self, operation):
        if self.operation != operation:
            raise Rejected([_entry("request.operation", f"the operation of the request is {self.operation!r}, not"
                                   f" {operation!r}", "/operation", f"Use `cutmesh {self.operation} request.json`; for {operation}"
                                   f" make another one: `cutmesh request request.json --operation {operation}` with a"
                                   " run_id of its own.")])

    def check_parent(self):
        """read the run this one comes from, if one is given"""
        if self.parent_folder is None and self.reason is None:
            return
        if self.parent_folder is None or self.reason is None:
            raise Rejected([_entry("request.parent", "--parent and --reason go together", None,
                                   "Give the output_dir of the run before, and why this one is made.")])
        if not isinstance(self.reason, str) or not self.reason.strip():
            raise Rejected([_entry("request.parent", "--reason is empty", None, "Say why this run is made.")])
        p = _Parent(self.parent_folder)
        if p.run_id == self.req["run_id"]:
            raise Rejected([_entry("request.parent", f"the run and its parent have the same run_id {p.run_id!r}",
                                   "/run_id", "Give each run a run_id of its own.")])
        self.parent = p

    def compare_with_parent(self, md):
        """what the meshDict md changes: a new case with its changes, or the same case run again"""
        p = self.parent
        if p is None:
            return
        diff = [("/parameters" + path, a, b)
                for path, a, b in _differences(p.input, _with_checksums(md, self.dependencies))]
        same_case = p.case_id == self.req["case_id"]
        if diff and same_case:
            raise Rejected([_entry("request.caseId", f"case_id is that of the parent, {p.case_id!r}, but "
                                   + ", ".join(d[0] for d in diff[:5]) + (", ..." if len(diff) > 5 else "")
                                   + " changed", "/case_id", "Give a changed case a new case_id.")])
        if p.version != __version__:
            diff.append(("/tool_version", p.version, __version__))
            self.warnings.append(_entry("lineage.versionChanged", f"the parent was made with cutmesh {p.version},"
                                        f" this run with {__version__}", None, "The mesh can differ for that alone: run"
                                        " the parent again with this version to compare them."))
        if not diff and not same_case:
            raise Rejected([_entry("request.caseId", f"nothing changed from the parent, but its case_id is"
                                   f" {p.case_id!r}", "/case_id", "Keep the case_id for the same run again, or change"
                                   " a setting.")])
        if not same_case:
            self.parent_case_id = p.case_id
            self.changes = [{"path": path, "before": a, "after": b, "reason": self.reason} for path, a, b in diff]
        self.log(f"parent: run {p.run_id} of case {p.case_id}, {len(self.changes)} changes: {self.reason}")

    def prepare(self):
        """take output_dir for this run: made here, or empty"""
        def no(message, hint="Give each run an output_dir of its own; nothing in it was changed."):
            raise Rejected([_entry("request.outputDir", message, "/output_dir", hint)])
        d = self.req.get("output_dir")
        if not isinstance(d, str) or not d or "\0" in d:
            no(f"output_dir must be the name of a directory, got {d!r}", "Add output_dir, such as runs/r001.")
        out = os.path.join(self.base, d)
        try:
            os.makedirs(out, exist_ok=True)
            if os.listdir(out):
                no(f"output_dir {d!r} is not empty")
            # of two runs that find it empty only one makes this file
            self.logfile = open(os.path.join(out, "run.log"), "x", encoding="utf-8", errors="backslashreplace",
                                newline="\n", buffering=1)
        except FileExistsError:
            no(f"output_dir {d!r} is a file, or another run has taken it")
        except OSError as e:
            no(f"output_dir {d!r} cannot be used: {e}", "Give a directory that can be written.")
        self.out = os.path.abspath(out)
        with open(os.path.join(self.out, "request.json"), "wb") as f:
            f.write(self.raw)
        self.progress = _Progress(os.path.join(self.out, "progress.json"), self.ids, self.t0)

    def envelope(self):
        """the errors of the request itself but for output_dir (prepare)"""
        out = [_entry("request.unknownKey", f"unknown key {k!r}", "/" + k.replace("~", "~0").replace("/", "~1"),
                      f"A request has the keys {', '.join(_REQUEST_KEYS)}.") for k in self.req if k not in _REQUEST_KEYS]
        if not isinstance(self.req.get("parameters"), dict):
            out.append(_entry("request.parameters", "parameters must be an object, the meshDict", "/parameters",
                              "`cutmesh schema parameters` gives its keys."))
        return out

    def resolve(self):
        """check the meshDict and write the one in effect: the keys that were given and no others, with
        the paths from output_dir"""
        from .config import upgrade_keys, validate_config
        from .mesher import load_config
        bad = self.envelope()
        if bad:
            raise Rejected(bad)
        params, lines = self.req["parameters"], []

        def log(s):
            lines.append(str(s))
        try:
            validate_config(load_config(dict(params, _base=self.base)), log)
        except ConfigError as e:
            bad = _entries(rpt.errors_of(e))
        bad += _unknown_keys(lines)
        if self.operation == "check" and "case" not in params:
            bad.append(_entry("request.case", "case is required to check a mesh", "/parameters/case",
                              "Give the case directory of the mesh, such as runs/r001/case."))
        if self.operation == "run" and isinstance(params.get("case"), str):
            mine = os.path.realpath(os.path.join(self.out, "case"))
            if not any(os.path.normcase(os.path.realpath(os.path.join(d, params["case"]))) == os.path.normcase(mine)
                       for d in (self.out, self.base)):
                bad.append(_entry("request.case", f"case {params['case']!r} is not where a run writes its mesh"
                                  " (output_dir/case)", "/parameters/case", "Remove case from parameters."))
        if bad:
            raise Rejected(bad)

        def path(p):
            return _relative(os.path.join(self.base, p), self.out)
        md = {k: v for k, v in upgrade_keys(params)[0].items() if not k.startswith(("_", "//")) and k != "case"}
        md = _map_files(md, path)
        if self.operation == "check":
            md["case"] = path(params["case"])
        files = []
        _map_files(md, files.append)
        self.dependencies = [{"path": p, "revision": "sha256:" + sha256(os.path.join(self.out, p))}
                             for p in dict.fromkeys(files)]
        self.compare_with_parent(md)
        resolved = os.path.join(self.out, "resolved_input.json")
        _write_json(resolved, md)
        # from here on the file is what is used: a run from it is the same run
        self.cfg = load_config(resolved)
        self.write_effective_values()
        self.resolved = resolved
        self.checks = _plan(self.cfg, self.operation)

    def write_effective_values(self, levels=()):
        _write_json(os.path.join(self.out, "effective_values.json"),
                    {"tool": TOOL, "tool_version": __version__, "values": effective_values(self.cfg, dict(levels))})

    # -------------------------------------------------- the work
    def compute(self):
        from . import api
        levels = {}
        if self.operation == "run":
            r = api._mesh(self.resolved, os.path.join(self.out, "case"), log=self.log, progress=self.progress,
                          levels=levels)
        elif self.operation == "validate":
            r = api._validate(self.resolved, log=self.log, levels=levels)
        else:
            self.compare_with_its_run()
            r = api._check(self.resolved, log=self.log, leak_dir=self.out)
        if levels:
            self.write_effective_values(levels)
        self.native = r.report
        self.warnings += _entries(r.report["warnings"])
        if r.exit_code in (rpt.EXIT_INPUT, rpt.EXIT_FAILED):
            self.stop(r.exit_code, "input_rejected" if r.exit_code == rpt.EXIT_INPUT else "failed",
                      _entries(r.report["errors"]), r.error, r.traceback)
            return
        if self.operation == "validate":
            self.checks.insert(0, {"code": "input", "required": True, "status": "passed", "detail": "the meshDict, the"
                                   " surface files, the names and the refinement levels"})
            self.stop(rpt.EXIT_OK, "input_valid")
            return
        self.checks = _judge(self.checks, self.native, self.cfg)
        failed = [c for c in self.checks if c["required"] and c["status"] == "failed"]
        if failed:
            self.stop(rpt.EXIT_QUALITY, "quality_failed",
                      [_entry("quality." + c["code"], c["detail"], _CHECK_PATHS.get(c["code"]), _CHECK_HINTS[c["code"]])
                       for c in failed])
        elif self.operation == "run" and r.exit_code != rpt.EXIT_OK:     # (a criterion that _judge does not know)
            self.stop(r.exit_code, "quality_failed", _entries(r.report["errors"]), r.error)
        else:
            self.stop(rpt.EXIT_OK, "mesh_written" if self.operation == "run" else "check_finished")
            if self.quality_status() == "not_evaluated":
                code, message = self.why_not_evaluated()
                self.warnings.append(_entry("quality.criteriaMissing" if code == "criteria_missing" else
                                            "quality.notEvaluated", message, "/parameters/meshQuality",
                                            "Give the limits the mesh must keep in meshQuality (maxNonOrtho,"
                                            " maxSkewness), and look at the checks before using it."))

    def compare_with_its_run(self):
        """check: the files of the mesh as dependencies, and whether they are still those of the run
        that made it (its evidence.json, beside the case)"""
        case = self.case() or os.path.join(self.out, self.cfg["case"])
        poly = os.path.join(case, "constant", "polyMesh")
        now = {n: sha256(os.path.join(poly, n)) for n in (_files_under(poly) if os.path.isdir(poly) else ())}
        self.dependencies += [{"path": _relative(os.path.join(poly, n), self.out), "revision": "sha256:" + h}
                              for n, h in now.items()]
        status, detail = "not_evaluated", "no evidence.json of a run beside the case"
        prefix = os.path.basename(case) + "/constant/polyMesh/"
        try:
            with open(os.path.join(os.path.dirname(case), "evidence.json"), encoding="utf-8") as f:
                ev = json.load(f)
            was = {x["path"][len(prefix):]: x["sha256"] for x in ev["files"] if x["path"].startswith(prefix)}
            run_id = ev["run_id"]
        except (OSError, ValueError, KeyError, TypeError, AttributeError):
            was = None
        if was and now:
            same = was == now
            status = "passed" if same else "failed"
            detail = f"the files of polyMesh are {'' if same else 'not '}those of the run {run_id}"
            if not same:
                self.warnings.append(_entry("check.meshChanged", detail, "/parameters/case", "The mesh was changed after"
                                            " its run: its record does not describe it."))
        self.checks.append({"code": "mesh_unchanged", "required": False, "status": status, "detail": detail})

    def stop(self, exit_code, stop_reason, errors=(), error=None, trace=None):
        self.exit_code, self.stop_reason, self.errors = exit_code, stop_reason, list(errors)
        self.error = error or "; ".join(e["message"] for e in self.errors) or None
        self.traceback = trace

    def fail(self, e):
        """an exception that is not a result: in this module, or in writing the record"""
        self.stop(rpt.EXIT_FAILED, "failed", _entries(rpt.errors_of(e)), str(e) or type(e).__name__,
                  "".join(traceback.format_exception(type(e), e, e.__traceback__)))

    def cancel(self, e):
        rep = getattr(e, "report", None)
        if rep:
            self.native = rep
            self.warnings += _entries(rep["warnings"])
        self.stop(rpt.EXIT_CANCELLED, "cancelled", _entries(rpt.errors_of(e)))

    # -------------------------------------------------- the record
    def quality_status(self):
        if self.operation == "validate" or self.exit_code not in (rpt.EXIT_OK, rpt.EXIT_QUALITY):
            return "not_evaluated"
        if self.exit_code == rpt.EXIT_QUALITY:
            return "failed"
        limits = {c for c, _ in _LIMITS}
        need = [c for c in self.checks if c["required"]]
        if any(c["code"] in limits for c in need) and all(c["status"] == "passed" for c in need):
            return "passed"
        return "not_evaluated"

    def why_not_evaluated(self):
        """(code, message)"""
        if self.exit_code != rpt.EXIT_OK:
            return self.stop_reason, "the operation did not end: " + self.stop_reason.replace("_", " ")
        if self.operation == "validate":
            return "not_meshed", "validate reads the input only: there is no mesh to judge"
        left = [c["code"] for c in self.checks if c["required"] and c["status"] == "not_evaluated"]
        if left:
            return "check_missing", "required checks were not carried out: " + ", ".join(left)
        return "criteria_missing", "meshQuality gives no limit (maxNonOrtho, maxSkewness): the quality is not judged"

    def case(self):
        """the directory of the case that was meshed or checked, None if there is none"""
        if self.cfg is None or self.operation == "validate":
            return None
        d = os.path.normpath(os.path.join(self.out, self.cfg["case"] if self.operation == "check" else "case"))
        return d if os.path.isdir(d) else None

    def has(self, name):
        return self.out is not None and os.path.exists(os.path.join(self.out, *name.split("/")))

    def report(self):
        status = {rpt.EXIT_INPUT: "rejected", rpt.EXIT_FAILED: "failed", rpt.EXIT_CANCELLED: "cancelled"}
        art = [(role, name) for role, name in (
            ("request", "request.json"), ("resolved_input", "resolved_input.json"),
            ("effective_values", "effective_values.json"), ("manifest", "manifest.json"),
            ("evidence", "evidence.json"), ("log", "run.log"), ("progress", "progress.json"),
            ("native_report", "case/cutmesh_report.json"), ("leak_lines", "case/cutmesh_leaks.vtk"),
            ("leak_lines", "cutmesh_leaks.vtk")) if self.has(name)]
        if self.operation == "run" and self.native.get("mesh") and self.has("case/constant/polyMesh"):
            art.insert(0, ("mesh", "case/constant/polyMesh"))
        return {"schema_version": CORE_VERSION, "tool": TOOL, **self.ids, "operation": self.operation,
                "tool_version": __version__, "exit_code": self.exit_code,
                "execution_status": status.get(self.exit_code, "completed"), "stop_reason": self.stop_reason,
                "convergence_status": "not_applicable", "validation_status": "not_evaluated",
                "quality_status": self.quality_status(), "eligible_for_ranking": False,
                "metrics": _metrics(self.native), "warnings": self.warnings, "errors": self.errors,
                "artifacts": [{"role": r, "path": p} for r, p in art]}

    def manifest(self):
        from .geometry import _core
        return {"schema_version": CORE_VERSION, "tool": TOOL, **self.ids, "operation": self.operation,
                "tool_version": __version__, "started_at": self.started.isoformat(timespec="milliseconds"),
                "duration_s": round(max(time.time() - self.t0, 0.0), 3), "invocation": self.invocation,
                "environment": "; ".join([f"{platform.platform()} {platform.machine()}",
                                          f"Python {platform.python_version()}"] + self.packages()),
                "solver": "not_applicable", "parallelism": int(_core.num_threads()), "seed": None,
                "parent_case_id": self.parent_case_id, "changes": self.changes,
                "request": "request.json", "resolved_input": "resolved_input.json", "report": "report.json",
                "log": "run.log", "coordinate_system": "that of the surface files (right-handed), not transformed",
                "unit_system": "SI: the coordinates of the surface files are taken as metres, without conversion;"
                               " angles in degrees",
                "dependencies": self.dependencies, "criteria": self.criteria()}

    def packages(self):
        """the packages the mesh depends on, with their versions (manifold3d: externalFlow's boolean)"""
        from importlib import metadata
        out = []
        for name in ["numpy", "scipy"] + (["manifold3d"] if self.cfg.get("externalFlow") else []):
            try:
                out.append(f"{name} {metadata.version(name)}")
            except metadata.PackageNotFoundError:
                out.append(f"{name} not installed")
        return out

    def criteria(self):
        """the required checks that were carried out, and whether the user gave limits"""
        if self.operation == "validate":
            return ["input only: the meshDict, the surface files, the names and the refinement levels"]
        mq = self.cfg.get("meshQuality") or {}
        text = {"positive_volume": "cell_volume > 0", "closed_cells": "cell closedness <= 1e-6",
                "face_pyramids": "no inverted face pyramid", "leak": "no line through a solid wall (checkLeaks error)"}
        rx = mq.get("relaxed") or {}
        for code, key in _LIMITS:
            if key in mq:
                text[code] = f"{key} <= {float(rx.get(key, mq[key])):g}" + (
                    f" (relaxed from {float(mq[key]):g})" if key in rx else "")
        out = [] if any(k in mq for _, k in _LIMITS) else ["meshQuality: not_specified"]
        out += [text[c["code"]] for c in self.checks if c["required"] and c["status"] != "not_evaluated"]
        return out or ["no check was carried out"]

    def evidence(self):
        reasons = [("convergence_status", "no_solver", "cutmesh makes meshes: no equations are solved"),
                   ("validation_status", "not_compared", "nothing was compared with measurements"),
                   ("eligible_for_ranking", "preprocessor", "a mesh is an input of a simulation, not a result to rank")]
        if self.quality_status() == "not_evaluated":
            reasons.append(("quality_status", *self.why_not_evaluated()))
        parent = {} if self.parent is None else {"parent_run_id": self.parent.run_id}
        skip = {"evidence.json", "progress.json", "progress.json.tmp", "report.json"}
        return {"schema_version": EXTRA_VERSION, "tool": TOOL, **self.ids, "native_exit_code": None,
                "reasons": [{"field": f, "code": c, "message": m} for f, c, m in reasons], "checks": self.checks,
                "files": [{"path": p, "sha256": sha256(os.path.join(self.out, p))}
                          for p in _files_under(self.out) if p not in skip], **parent}

    def finish(self):
        """write the record -> the report.  The report comes last, when what it names is there"""
        if self.out is None:
            return self.report()
        if self.logfile is not None:
            if self.traceback:
                self.logfile.write(self.traceback)
            elif self.error:
                self.logfile.write(f"ERROR: {self.error}\n")
            self.logfile.close()
            self.logfile = None
        if self.progress is not None:
            self.progress.close()
        if self.resolved is not None:
            _write_json(os.path.join(self.out, "manifest.json"), self.manifest())
        _write_json(os.path.join(self.out, "evidence.json"), self.evidence())
        rep = self.report()
        _write_json(os.path.join(self.out, "report.json"), rep)
        return rep

    def close(self):
        if self.logfile is not None:
            self.logfile.close()
        if self.progress is not None:
            self.progress._stop.set()


def execute(source, operation, *, log=None, tracking_id=None, invocation=None, parent=None, reason=None):
    """carry out a request (parent, reason: of a run) -> (its report or an intake_error, the message of
    what stopped it or None, the traceback of an unexpected failure or None, the output directory or
    None, the case or None: the arguments of api.Result).  A KeyboardInterrupt is raised on, with the
    report as its .report"""
    if tracking_id is not None:
        check_id(tracking_id, "tracking_id")
    try:
        req, raw, base = _read(source)
        _identify(req)
    except IntakeError as e:
        return e.document(tracking_id), str(e), None, None, None
    if invocation is None:
        invocation = f"cutmesh.{operation}({'<dict>' if isinstance(source, dict) else os.fspath(source)!r})"
    run, interrupt = _Run(req, raw, base, invocation, log, parent, reason), None
    try:
        try:
            run.check_operation(operation)
            run.check_parent()
            run.prepare()
            run.resolve()
            run.compute()
        except Rejected as e:
            run.stop(rpt.EXIT_INPUT, "request_rejected", e.entries)
        except Exception as e:                       # noqa: BLE001
            run.fail(e)
        except KeyboardInterrupt as e:
            interrupt = e
            run.cancel(e)
        try:
            rep = run.finish()
        except KeyboardInterrupt as e:               # while the record is written: write that it was cancelled
            interrupt = e
            run.cancel(e)
            rep = run.finish()
        except Exception as e:                       # noqa: BLE001  (a full disk, a folder taken away)
            run.fail(e)
            rep = run.report()
    finally:
        run.close()
    if interrupt is not None:
        interrupt.report = rep
        raise interrupt
    return rep, run.error, run.traceback, run.out, run.case()


# ------------------------------------------------------------------ making a request
def _set(md, key, value):
    """set the setting key (surfaceRefinement.walls, refinementRegions[0].level, or a JSON Pointer)
    of the meshDict md"""
    if key.startswith("/"):
        parts = [p.replace("~1", "/").replace("~0", "~") for p in key[1:].split("/")]
    else:
        parts = re.findall(r"[^.\[\]]+", key)
    if not parts:
        raise ConfigError(f"--set {key!r}: no key")
    at = md
    for i, p in enumerate(parts):
        last = i == len(parts) - 1
        if isinstance(at, list):
            if not p.isdigit() or int(p) >= len(at):
                raise ConfigError(f"--set {key}: the list has the items 0 to {len(at) - 1}, not {p!r}")
            p = int(p)
        elif not isinstance(at, dict):
            raise ConfigError(f"--set {key}: {'.'.join(parts[:i])} is not an object or a list")
        elif not last and at.get(p) is None:
            at[p] = {}
        if last:
            at[p] = value
        else:
            at = at[p]


def make_request(source, case_id, run_id, *, settings=(), operation="run", output_dir=None, folder="."):
    """a request made of source: a meshDict, a request, or the output_dir of a run.  settings: (key,
    value) pairs that change the meshDict (_set).  folder: where the request will be, from which
    its paths are written.  Raises a ConfigError when the meshDict is not valid"""
    from .config import validate_config
    from .mesher import load_config
    check_id(case_id, "--case-id")
    check_id(run_id, "--run-id")
    is_run = os.path.isdir(source)
    path = os.path.join(source, "resolved_input.json") if is_run else source
    try:
        with open(path, "rb") as f:
            md = _strict_json(f.read())
    except (ValueError, RecursionError) as e:
        raise ConfigError(f"{path}: not valid JSON: {e}") from None
    ran_to = None
    if is_request(md):
        if md.get("operation") == "run" and isinstance(md.get("output_dir"), str):
            ran_to = os.path.join(md["output_dir"], "case")
        md = md["parameters"]
    if not isinstance(md, dict):
        raise ConfigError(f"{path}: a meshDict is a JSON object, got {type(md).__name__}")
    base = os.path.dirname(os.path.abspath(path))

    def move(p):
        return _relative(os.path.join(base, p), folder)
    case = ran_to or md.get("case", "case" if is_run else ".")      # (for a check: where the mesh is)
    md = _map_files({k: v for k, v in md.items() if not k.startswith(("_", "//")) and k != "case"}, move)
    if operation == "check" and isinstance(case, str):
        md["case"] = move(case)
    for key, value in settings:
        _set(md, key, value)
    lines, there = [], md
    if not os.path.isdir(folder):            # (not made yet: no way through it with .. but on Windows)
        there = _map_files(md, lambda p: os.path.normpath(os.path.join(os.path.realpath(folder), p)))
    validate_config(load_config(dict(there, _base=folder)), lines.append)
    bad = _unknown_keys(lines)
    if bad:
        raise ConfigError("\n".join(e["message"] for e in bad))
    return {"schema_version": CORE_VERSION, "tool": TOOL, "case_id": case_id, "run_id": run_id,
            "operation": operation, "output_dir": output_dir or f"runs/{run_id}", "parameters": md}


def command_line(argv):
    """the command as text, for the manifest"""
    if sys.platform == "win32":
        import subprocess
        return subprocess.list2cmdline(["cutmesh"] + argv)
    import shlex
    return "cutmesh " + " ".join(shlex.quote(a) for a in argv)
