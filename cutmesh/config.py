"""Checks of a meshDict before meshing.

validate_config(cfg, log): types and ranges of the settings, required keys, input files.
    Every problem found is collected and raised together as one ConfigError; keys that
    cutmesh does not know (usually a typo: the setting would be ignored silently) are
    logged as WARNING lines, with the closest known key.
check_names(cfg, names, log): names that should be solids of the domain STL
    (surfaceRefinement, patchTypes, nonRotatingPatches, addLayers.patches) but are not.
upgrade_keys(cfg): top-level keys renamed or retired (DEPRECATED_KEYS) read as their
    replacement; validate_config logs a WARNING for each.

Keys starting with "_" or "//" are comments and are not checked.
"""
import difflib
import functools
import json
import math
import os
import re

from .schema import FOAM_WORD as _FOAM_WORD, REGION_NAME

# a word in an OpenFOAM dictionary (patch names, types and groups in constant/polyMesh/boundary):
# nothing that ends or opens an entry, a list, a string, a comment, a variable or a directive
FOAM_WORD = re.compile(_FOAM_WORD[1:-1])


class ConfigError(ValueError):
    """meshDict settings that cannot be used (all problems found, one per line).
    problems: the problems one by one (for the JSON report), when known."""

    def __init__(self, msg, problems=None):
        super().__init__(msg)
        self.problems = list(problems) if problems else [msg]


# Top-level meshDict keys renamed or retired, with the version that did it:
#   old key -> (new key, or None when the setting is gone, version, note)
# Compatibility (the manual's "meshDict compatibility"): a key leaves the meshDict only
# through this table.  It keeps being read (as the new key) with a WARNING for at least one
# minor version, and is removed from the table at the next major version.
DEPRECATED_KEYS = {}


def upgrade_keys(cfg):
    """cfg (a meshDict as read) with the deprecated keys read as their replacement:
    (new dict, [(old, new, version, note)] for the keys found).  A replacement given in
    cfg as well wins over the old key."""
    out, found = {}, []
    for k, v in cfg.items():
        if k in DEPRECATED_KEYS:
            new, ver, note = DEPRECATED_KEYS[k]
            found.append((k, new, ver, note))
            if new is not None and new not in cfg:
                out[new] = v
        else:
            out[k] = v
    return out, found


# keys read by the mesher besides DEFAULTS (cutmesh/mesher.py)
OTHER_KEYS = {"domain", "externalFlow", "baseCellSize", "gapRefinement", "autoGapRefinement", "case",
              "addLayers", "baseMesh"}
REGION_KEYS = {"name", "stl", "cylinder", "box", "type", "surfaceLevel", "volumeLevel"}
REGION_NAME_RULE = "letters, digits, _ and -, starting with a letter or _"   # REGION_NAME (schema)
ZONE_KEYS = {"name", "cylinder", "stl", "origin", "axis", "surfaceLevel", "volumeLevel", "omega",
             "nonRotatingPatches", "wallProximity", "conforming", "ami"}
CYLINDER_KEYS = {"point1", "point2", "radius", "origin"}
BOX_KEYS = {"min", "max"}
SPHERE_KEYS = {"centre", "radius"}
CONE_KEYS = {"point1", "point2", "radius1", "radius2", "innerRadius1", "innerRadius2"}
LINE_KEYS = {"points", "radius"}
# the shapes of a refinement region (v2.3.0: sphere, cone, line and stl)
REFINE_SHAPES = ("box", "cylinder", "sphere", "cone", "line", "stl")
BASEMESH_KEYS = {"type", "origin", "axis", "zRange", "nz", "dz", "core", "blocks", "maxSizeRatio",
                 "rOuter", "cellSize"}


def _is_comment(k):
    return isinstance(k, str) and (k.startswith("_") or k.startswith("//"))


def read_json(f):
    """the JSON of the open file f, and the keys given more than once in an object of it (JSON keeps
    the last value), as "rotatingZones[0].name"; comment keys and what is in them do not count"""
    twice = []                                       # (object, its keys given more than once)

    def pairs(kv):
        d = dict(kv)
        if len(d) < len(kv):
            seen = set()
            twice.append((d, sorted({k for k, _ in kv if k in seen or seen.add(k)})))
        return d
    v = json.load(f, object_pairs_hook=pairs)
    keys = {id(d): ks for d, ks in twice}
    out = []

    def walk(x, path):
        if isinstance(x, dict):
            dot = path + "." if path else ""
            out.extend(dot + k for k in keys.get(id(x), ()) if not _is_comment(k))
            for k, y in x.items():
                if not _is_comment(k):
                    walk(y, dot + k)
        elif isinstance(x, list):
            for i, y in enumerate(x):
                walk(y, f"{path}[{i}]")
    if keys:
        walk(v, "")
    return v, out


def _is_int(v):
    """an integer; a float with an integer value (3.0) counts, as in JSON schema"""
    if isinstance(v, float):
        return math.isfinite(v) and v.is_integer()
    return isinstance(v, int) and not isinstance(v, bool)


def _is_num(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)


_TYPE_OK = {
    "integer": _is_int,
    "number": _is_num,
    "boolean": lambda v: isinstance(v, bool),
    "string": lambda v: isinstance(v, str),
    "array": lambda v: isinstance(v, list),
    "object": lambda v: isinstance(v, dict),
    "null": lambda v: v is None,
}
_TYPE_WORD = {"integer": "an integer", "number": "a number", "boolean": "true or false", "string": "a string",
              "array": "a list [...]", "object": "an object {...}", "null": "null"}


def _type_words(types):
    w = [_TYPE_WORD[t] for t in types]
    return w[0] if len(w) == 1 else ", ".join(w[:-1]) + " or " + w[-1]


@functools.lru_cache(maxsize=1)
def _schema():
    from .schema import meshdict_schema
    return meshdict_schema("en")


def _schema_props(key):
    """the property schemas of the top-level object key (cutmesh/schema.py)"""
    return _schema()["properties"][key]["properties"]


def _ints(v, p):
    """v with the floats of integer value (3.0) turned into int where the schema p wants an
    integer (the mesher uses them as counts)"""
    if not isinstance(p, dict):
        return v
    t = p.get("type")
    types = t if isinstance(t, list) else [t]
    if isinstance(v, float) and "integer" in types and "number" not in types and v.is_integer():
        return int(v)
    if isinstance(v, list) and isinstance(p.get("items"), dict):
        return [_ints(x, p["items"]) for x in v]
    if isinstance(v, dict):
        props = p.get("properties", {})
        extra = p.get("additionalProperties")
        return {k: _ints(x, props.get(k, extra)) for k, x in v.items()}
    return v


class _Checker:
    def __init__(self, log):
        self.errors = []
        self.log = log

    def err(self, msg):
        self.errors.append(msg)

    def warn(self, msg):
        if self.log:
            self.log(f"WARNING: meshDict: {msg}")

    def unknown(self, d, known, where):
        for k in d:
            if k in known or _is_comment(k):
                continue
            close = difflib.get_close_matches(str(k), sorted(known), n=1, cutoff=0.6)
            hint = f" (did you mean {close[0]!r}?)" if close else ""
            self.warn(f"unknown key {where}{k!r} is ignored{hint}")

    # ---- value checks: each returns True when the value is usable
    def int_(self, v, name, lo=0):
        if not _is_int(v) or v < lo:
            self.err(f"{name} must be an integer >= {lo}, got {v!r}")
            return False
        return True

    def num(self, v, name, lo=None, hi=None, lo_open=False, hi_open=False):
        if not _is_num(v):
            self.err(f"{name} must be a number, got {v!r}")
            return False
        bad = ((lo is not None and (v <= lo if lo_open else v < lo))
               or (hi is not None and (v >= hi if hi_open else v > hi)))
        if bad:
            rng = (("(" if lo_open else "[") + ("-inf" if lo is None else f"{lo:g}") + ", "
                   + ("inf" if hi is None else f"{hi:g}") + (")" if hi_open else "]"))
            self.err(f"{name} must be in {rng}, got {v!r}")
            return False
        return True

    def by_schema(self, v, p, name):
        """v against the property schema p (cutmesh/schema.py): type, allowed values, bounds,
        items, nested objects (required keys, unknown keys).  True when usable."""
        t = p.get("type")
        types = t if isinstance(t, list) else ([t] if t else [])
        if types and not any(_TYPE_OK[x](v) for x in types):
            self.err(f"{name} must be {_type_words(types)}, got {v!r}")
            return False
        if v is None:
            return True
        if "enum" in p and not any(v == e and isinstance(v, bool) == isinstance(e, bool) for e in p["enum"]):
            self.err(f"{name} must be one of {', '.join(json.dumps(e) for e in p['enum'])}, got {v!r}")
            return False
        if _is_num(v):
            lo, lo_open = (p["exclusiveMinimum"], True) if "exclusiveMinimum" in p else (p.get("minimum"), False)
            hi, hi_open = (p["exclusiveMaximum"], True) if "exclusiveMaximum" in p else (p.get("maximum"), False)
            if (lo is not None or hi is not None) and not self.num(v, name, lo, hi, lo_open, hi_open):
                return False
        if isinstance(v, list):
            n = len(v)
            if n < p.get("minItems", 0) or n > p.get("maxItems", n):
                want = (f"{p['minItems']}" if p.get("minItems") == p.get("maxItems")
                        else f"{p.get('minItems', 0)} to {p.get('maxItems', 'any number of')}")
                self.err(f"{name} must have {want} items, got {v!r}")
                return False
            if isinstance(p.get("items"), dict):
                return all([self.by_schema(x, p["items"], f"{name}[{i}]") for i, x in enumerate(v)])
        if isinstance(v, dict) and "enum" in (p.get("propertyNames") or {}):
            bad = [k for k in v if k not in p["propertyNames"]["enum"]]
            if bad:
                self.err(f"{name}: unknown keys {bad} (one of {', '.join(p['propertyNames']['enum'])})")
                return False
        if isinstance(v, dict) and isinstance(p.get("additionalProperties"), dict) and "properties" not in p:
            return all([self.by_schema(x, p["additionalProperties"], f"{name}.{k}") for k, x in v.items()])
        if isinstance(v, dict) and "properties" in p:
            ok = True
            for k in p.get("required", []):
                if k not in v:
                    self.err(f"{name}: {k} is required")
                    ok = False
            self.unknown(v, set(p["properties"]), f"in {name}: ")
            for k, x in v.items():
                if k in p["properties"]:
                    ok = self.by_schema(x, p["properties"][k], f"{name}.{k}") and ok
            return ok
        return True

    def bool_(self, v, name, also=None):
        if not isinstance(v, bool):
            self.err(f"{name} must be true or false" + (f" or {also}" if also else "") + f", got {v!r}")
            return False
        return True

    def vec3(self, v, name):
        if not (isinstance(v, (list, tuple)) and len(v) == 3 and all(_is_num(x) for x in v)):
            self.err(f"{name} must be a list of 3 numbers, got {v!r}")
            return False
        return True

    def dict_(self, v, name):
        if not isinstance(v, dict):
            self.err(f"{name} must be an object {{...}}, got {v!r}")
            return False
        return True

    def list_(self, v, name):
        if not isinstance(v, list):
            self.err(f"{name} must be a list [...], got {v!r}")
            return False
        return True

    def file(self, cfg, p, name):
        if not isinstance(p, str) or not p:
            self.err(f"{name} must be a file name, got {p!r}")
            return False
        full = p if os.path.isabs(p) else os.path.join(cfg.get("_base", "."), p)
        if not os.path.isfile(full):
            self.err(f"{name}: file not found: {full}")
            return False
        return True

    def box(self, b, name):
        if not self.dict_(b, name):
            return
        self.unknown(b, BOX_KEYS, f"in {name}: ")
        for k in ("min", "max"):
            if k not in b:
                self.err(f"{name}: {k} is required")
        ok = all(self.vec3(b[k], f"{name}.{k}") for k in ("min", "max") if k in b)
        if ok and "min" in b and "max" in b and not all(hi > lo for lo, hi in zip(b["min"], b["max"])):
            self.err(f"{name}: each component of max must be greater than in min (the box is empty)")

    def sphere(self, c, name):
        if not self.dict_(c, name):
            return
        self.unknown(c, SPHERE_KEYS, f"in {name}: ")
        for k in sorted(SPHERE_KEYS):
            if k not in c:
                self.err(f"{name}: {k} is required")
        if "centre" in c:
            self.vec3(c["centre"], f"{name}.centre")
        if "radius" in c:
            self.num(c["radius"], f"{name}.radius", lo=0, lo_open=True)

    def cone(self, c, name):
        if not self.dict_(c, name):
            return
        self.unknown(c, CONE_KEYS, f"in {name}: ")
        for k in ("point1", "point2", "radius1", "radius2"):
            if k not in c:
                self.err(f"{name}: {k} is required")
        ok = all(self.vec3(c[k], f"{name}.{k}") for k in ("point1", "point2") if k in c)
        if ok and "point1" in c and "point2" in c and list(c["point1"]) == list(c["point2"]):
            self.err(f"{name}: point1 and point2 must differ (the axis has length 0)")
        r = {}
        for k in ("radius1", "radius2", "innerRadius1", "innerRadius2"):
            if k in c and self.num(c[k], f"{name}.{k}", lo=0):
                r[k] = c[k]
        if r.get("radius1") == 0 and r.get("radius2") == 0:
            self.err(f"{name}: radius1 and radius2 must not both be 0")
        for i in "12":
            if f"innerRadius{i}" in r and f"radius{i}" in r and r[f"innerRadius{i}"] >= r[f"radius{i}"] > 0:
                self.err(f"{name}: innerRadius{i} must be less than radius{i}")

    def line(self, c, name):
        if not self.dict_(c, name):
            return
        self.unknown(c, LINE_KEYS, f"in {name}: ")
        for k in sorted(LINE_KEYS):
            if k not in c:
                self.err(f"{name}: {k} is required")
        pts = c.get("points")
        if "points" in c:
            if not (isinstance(pts, list) and len(pts) >= 2):
                self.err(f"{name}.points must be a list of 2 or more points [x, y, z], got {pts!r}")
            elif all(self.vec3(q, f"{name}.points[{j}]") for j, q in enumerate(pts)):
                if any(list(a) == list(b) for a, b in zip(pts[:-1], pts[1:])):
                    self.err(f"{name}.points: successive points must differ")
        if "radius" in c:
            self.num(c["radius"], f"{name}.radius", lo=0, lo_open=True)

    def cylinder(self, c, name):
        if not self.dict_(c, name):
            return
        self.unknown(c, CYLINDER_KEYS, f"in {name}: ")
        for k in ("point1", "point2", "radius"):
            if k not in c:
                self.err(f"{name}: {k} is required")
        ok = all(self.vec3(c[k], f"{name}.{k}") for k in ("point1", "point2") if k in c)
        if ok and "point1" in c and "point2" in c and list(c["point1"]) == list(c["point2"]):
            self.err(f"{name}: point1 and point2 must differ (the axis has length 0)")
        if "radius" in c:
            self.num(c["radius"], f"{name}.radius", lo=0, lo_open=True)
        if "origin" in c:
            self.vec3(c["origin"], f"{name}.origin")


def validate_config(cfg, log=None, layer_keys=None):
    """Check a meshDict as returned by mesher.load_config (DEFAULTS merged in).
    Raises ConfigError with every problem; logs WARNING lines for unknown keys."""
    from .mesher import DEFAULTS                     # (mesher imports this module)
    if layer_keys is None:
        from .layers import DEFAULTS as LD
        layer_keys = set(LD)
    c = _Checker(log)
    for k in cfg.get("_duplicates", ()):
        c.warn(f"key {k!r} is given more than once: only the last value is used")
    for old, new, ver, note in cfg.get("_deprecated", ()):
        c.warn(f"{old!r} is deprecated since {ver}" + (f": read as {new!r}" if new else ": it is ignored")
               + (f" ({note})" if note else "") + "; it will be removed in the next major version")
    c.unknown({k: v for k, v in cfg.items() if k not in ("_base", "_deprecated")}, set(DEFAULTS) | OTHER_KEYS, "")

    if "baseCellSize" not in cfg:
        c.err("baseCellSize is required")
    ext = cfg.get("externalFlow")
    if "domain" not in cfg and ext is None:
        c.err("domain (an STL) or externalFlow (a box with bodies) is required")
    if "domain" in cfg and ext is not None:
        c.err("give domain or externalFlow, not both")
    if "domain" in cfg:
        d = cfg["domain"]
        if isinstance(d, list):
            # one surface file per patch (v2.13.0)
            if not d:
                c.err("domain: the list of surface files is empty")
            for i, p in enumerate(d):
                c.file(cfg, p, f"domain[{i}]")
            dup = sorted({p for p in d if isinstance(p, str) and d.count(p) > 1})
            if dup:
                c.err(f"domain: {', '.join(dup)} given more than once")
        else:
            c.file(cfg, d, "domain")
    if ext is not None and c.by_schema(ext, _schema()["properties"]["externalFlow"], "externalFlow"):
        b = ext.get("box")
        if isinstance(b, dict):
            c.box(b, "externalFlow.box")
        for i, f in enumerate(ext.get("bodies", [])):
            c.file(cfg, f, f"externalFlow.bodies[{i}]")
        for k, v in (ext.get("names") or {}).items():
            if not _is_comment(k) and isinstance(v, str) and not FOAM_WORD.fullmatch(v):
                c.err(f"externalFlow.names.{k} must be a patch name (a word: no spaces, quotes, /, ;, braces or "
                      f"brackets, $ or #), got {v!r}")
    ip = cfg.get("insidePoint")
    if ip is not None and c.vec3(ip, "insidePoint") and ext is not None:
        c.err("insidePoint is for a domain STL; externalFlow keeps the fluid of externalFlow.seed")
    if "baseCellSize" in cfg:
        c.num(cfg["baseCellSize"], "baseCellSize", lo=0, lo_open=True)
    if not isinstance(cfg.get("case", "."), str):
        c.err(f"case must be a directory name, got {cfg['case']!r}")
    # (that the case is not a file is checked by mesher.run on the directory actually used:
    # -case overrides it)

    for k in ("bufferLayers", "padding", "fillThinGaps", "fillThinWalls", "thinCutCells"):
        c.int_(cfg[k], k)
    if cfg["featureLevel"] is not None:
        c.int_(cfg["featureLevel"], "featureLevel")
    c.num(cfg["featureAngle"], "featureAngle", lo=0, hi=180, lo_open=True, hi_open=True)
    for k in ("snapTolerance", "featureSnapTolerance", "featureSnapMax", "concaveSnapMax",
              "volumeCheckTolerance"):
        c.num(cfg[k], k, lo=0)
    st = cfg["snapTolerance"]
    if _is_num(st) and st >= 0 and not 0.2 <= st <= 0.45:
        # measured on the benchmark suites (34 cases): only 0.2 to 0.45 keep (nearly) every
        # face below checkMesh's skewness limit; the stages after snapping are tuned for 0.3
        c.warn(f"snapTolerance {st:g} is outside 0.2 to 0.45: the mesh may get faces skewed over 4,"
               " which checkMesh fails (the default 0.3 has none on the examples)")
    c.num(cfg["mergeRatio"], "mergeRatio", lo=0, hi=1, hi_open=True)
    c.num(cfg["mergeMaxNonOrtho"], "mergeMaxNonOrtho", lo=0, hi=90, lo_open=True)
    c.num(cfg["thinCutFraction"], "thinCutFraction", lo=0, hi=1, lo_open=True, hi_open=True)
    c.num(cfg["minRegionVolume"], "minRegionVolume", lo=0, hi=1, hi_open=True)
    if cfg["checkLeaks"] != "error":
        c.bool_(cfg["checkLeaks"], "checkLeaks", also='"error"')
    for k in ("strictInput", "writeMRFProperties", "mergeWallFaces", "writeDynamicMeshDict",
              "exactFeatureCut", "amiExactRims", "writeRegionProperties", "keepEmptyPatches"):
        c.bool_(cfg[k], k)
    if cfg["defaultRegionType"] not in ("fluid", "solid"):
        c.err(f"defaultRegionType must be \"fluid\" or \"solid\", got {cfg['defaultRegionType']!r}")
    if cfg["hangingSnap"] not in ("free", "constrained"):
        c.err(f"hangingSnap must be \"free\" or \"constrained\", got {cfg['hangingSnap']!r}")
    if cfg["openfoam"] not in ("com", "org10", "org11", "org12"):
        c.err(f"openfoam must be \"com\" (openfoam.com) or \"org10\", \"org11\", \"org12\""
              f" (openfoam.org), got {cfg['openfoam']!r}")
    if cfg["writeFormat"] not in ("binary", "ascii"):
        c.err(f"writeFormat must be \"binary\" or \"ascii\", got {cfg['writeFormat']!r}")
    fc = cfg["featureCaps"]
    if not (fc is None or isinstance(fc, bool) or (isinstance(fc, str) and fc in ("domain", "zone", "both"))):
        c.err(f"featureCaps must be \"domain\", \"zone\", \"both\" or false, got {cfg['featureCaps']!r}")

    sr = cfg["surfaceRefinement"]
    if c.dict_(sr, "surfaceRefinement"):
        for k, v in sr.items():
            if not _is_comment(k):
                c.int_(v, f"surfaceRefinement.{k}")
    dc = cfg.get("decompose")
    if dc is not None:
        c.by_schema(dc, _schema()["properties"]["decompose"], "decompose")
        if isinstance(dc, dict) and "n" not in dc:
            c.err("decompose: n (the number of processors) is required")
    mq = cfg.get("meshQuality")
    if mq is not None:
        c.by_schema(mq, _schema()["properties"]["meshQuality"], "meshQuality")
    fr = cfg["featureRefinement"]
    if c.dict_(fr, "featureRefinement"):
        for k, v in fr.items():
            if not _is_comment(k):
                c.int_(v, f"featureRefinement.{k}")
                if k != "default" and (k.count("/") > 1 or any(not p for p in k.split("/"))):
                    c.err(f"featureRefinement: {k!r} must be a solid name or two names as \"solidA/solidB\"")
    pt = cfg["patchTypes"]
    if c.dict_(pt, "patchTypes"):
        for k, v in pt.items():
            if not _is_comment(k) and (not isinstance(v, str) or not FOAM_WORD.fullmatch(v)):
                c.err(f"patchTypes.{k} must be a patch type name (wall, patch, ...: a word), got {v!r}")
    pn = cfg.get("patchNames", {})
    if c.dict_(pn, "patchNames"):
        for k, v in pn.items():
            if not _is_comment(k) and (not isinstance(v, str) or not FOAM_WORD.fullmatch(v)):
                c.err(f"patchNames.{k} must be a patch name (a word: no spaces, quotes, /, ;, braces or "
                      f"brackets, $ or #), got {v!r}")
    pg = cfg.get("patchGroups", {})
    if c.dict_(pg, "patchGroups"):
        for k, v in pg.items():
            if not _is_comment(k) and (not isinstance(v, list) or not all(
                    isinstance(x, str) and FOAM_WORD.fullmatch(x) for x in v)):
                c.err(f"patchGroups.{k} must be a list of group names (words), got {v!r}")

    gr = cfg.get("gapRefinement")
    if gr is not None and c.dict_(gr, "gapRefinement"):
        c.unknown(gr, {"thickness", "level"}, "in gapRefinement: ")
        for k in ("thickness", "level"):
            if k not in gr:
                c.err(f"gapRefinement: {k} is required")
        if "thickness" in gr:
            c.num(gr["thickness"], "gapRefinement.thickness", lo=0, lo_open=True)
        if "level" in gr:
            c.int_(gr["level"], "gapRefinement.level")
    ag = cfg.get("autoGapRefinement")
    if isinstance(ag, list):
        # a list of entries, each for its patches (v2.6.0, #122)
        for i, e in enumerate(ag):
            nm = f"autoGapRefinement[{i}]"
            if not c.dict_(e, nm):
                continue
            c.unknown(e, {"patches", "cellsAcross", "maxLevel"}, f"in {nm}: ")
            p = e.get("patches")
            if "patches" in e and not (isinstance(p, list) and p and all(isinstance(x, str) and x for x in p)):
                c.err(f"{nm}.patches must be a non-empty list of patch names, got {p!r}")
            if "cellsAcross" in e:
                c.num(e["cellsAcross"], f"{nm}.cellsAcross", lo=0, lo_open=True)
            if "maxLevel" in e:
                c.int_(e["maxLevel"], f"{nm}.maxLevel")
    elif ag is not None and not isinstance(ag, (bool, dict)):
        c.err(f"autoGapRefinement must be true, an object {{...}} or a list [...], got {ag!r}")
    elif isinstance(ag, dict):
        c.unknown(ag, {"cellsAcross", "maxLevel"}, "in autoGapRefinement: ")
        if "cellsAcross" in ag:
            c.num(ag["cellsAcross"], "autoGapRefinement.cellsAcross", lo=0, lo_open=True)
        if "maxLevel" in ag:
            c.int_(ag["maxLevel"], "autoGapRefinement.maxLevel")

    rr = cfg["refinementRegions"]
    if c.list_(rr, "refinementRegions"):
        for i, r in enumerate(rr):
            nm = f"refinementRegions[{i}]"
            if not c.dict_(r, nm):
                continue
            c.unknown(r, set(REFINE_SHAPES) | {"level", "mode", "distance"}, f"in {nm}: ")
            if not any(k in r for k in REFINE_SHAPES):
                c.err(f"{nm}: one of {', '.join(REFINE_SHAPES)} is required")
            if "cylinder" in r:
                c.cylinder(r["cylinder"], f"{nm}.cylinder")
            if "box" in r:
                c.box(r["box"], f"{nm}.box")
            if "sphere" in r:
                c.sphere(r["sphere"], f"{nm}.sphere")
            if "cone" in r:
                c.cone(r["cone"], f"{nm}.cone")
            if "line" in r:
                c.line(r["line"], f"{nm}.line")
            if "stl" in r:
                c.file(cfg, r["stl"], f"{nm}.stl")
            mode = r.get("mode", "inside")
            if mode not in ("inside", "outside", "distance"):
                c.err(f"{nm}.mode must be \"inside\", \"outside\" or \"distance\", got {mode!r}")
            elif mode == "distance":
                if "distance" not in r:
                    c.err(f"{nm}: distance is required with mode \"distance\"")
                else:
                    c.num(r["distance"], f"{nm}.distance", lo=0, lo_open=True)
            elif "distance" in r:
                c.err(f"{nm}: distance is for mode \"distance\" only (mode is {mode!r})")
            if "level" not in r:
                c.err(f"{nm}: level is required")
            else:
                c.int_(r["level"], f"{nm}.level")

    crs = cfg["curvatureRefinement"]
    if c.list_(crs, "curvatureRefinement"):
        for i, cr in enumerate(crs):
            nm = f"curvatureRefinement[{i}]"
            if not c.dict_(cr, nm):
                continue
            c.unknown(cr, {"patches", "angle", "maxLevel"}, f"in {nm}: ")
            for k in ("angle", "maxLevel"):
                if k not in cr:
                    c.err(f"{nm}: {k} is required")
            p = cr.get("patches")
            if "patches" in cr and not (isinstance(p, list) and p and all(isinstance(x, str) and x for x in p)):
                c.err(f"{nm}.patches must be a non-empty list of patch names, got {p!r}")
            if "angle" in cr:
                c.num(cr["angle"], f"{nm}.angle", lo=0, hi=90, lo_open=True)
            if "maxLevel" in cr:
                c.int_(cr["maxLevel"], f"{nm}.maxLevel")
    drs = cfg["distanceRefinement"]
    if c.list_(drs, "distanceRefinement"):
        for i, dr in enumerate(drs):
            nm = f"distanceRefinement[{i}]"
            if not c.dict_(dr, nm):
                continue
            c.unknown(dr, {"patches", "levels"}, f"in {nm}: ")
            for k in ("patches", "levels"):
                if k not in dr:
                    c.err(f"{nm}: {k} is required")
            p = dr.get("patches")
            if p is not None and not (isinstance(p, list) and p and all(isinstance(x, str) and x for x in p)):
                c.err(f"{nm}.patches must be a non-empty list of patch names, got {p!r}")
            lv = dr.get("levels")
            if lv is not None:
                if not (isinstance(lv, list) and lv):
                    c.err(f"{nm}.levels must be a non-empty list of [distance, level] pairs, got {lv!r}")
                else:
                    for j, pair in enumerate(lv):
                        if not (isinstance(pair, list) and len(pair) == 2):
                            c.err(f"{nm}.levels[{j}] must be [distance, level], got {pair!r}")
                            continue
                        c.num(pair[0], f"{nm}.levels[{j}] distance", lo=0, lo_open=True)
                        if c.int_(pair[1], f"{nm}.levels[{j}] level"):
                            pair[1] = int(pair[1])

    dflt = cfg.get("defaultRegion", "fluid")
    if not isinstance(dflt, str) or not re.fullmatch(REGION_NAME, dflt):
        c.err(f"defaultRegion must be a name of {REGION_NAME_RULE}, got {dflt!r}")
        dflt = "fluid"
    rg = cfg.get("regions", [])
    region_names = set()                 # with regions: theirs and the defaultRegion
    if c.list_(rg, "regions"):
        rz = cfg.get("rotatingZones") or []
        if rg and rz:
            # MRF zones in the default region (#81): the regions are written to regionZones
            # and the rotating zones stay cell zones of the default region after the split
            ami_z = [z.get("name", f"rotatingZones[{i}]") for i, z in enumerate(rz)
                     if isinstance(z, dict) and z.get("ami")]
            if ami_z:
                c.err(f"regions and sliding-mesh rotating zones (ami) together are not supported ({ami_z});"
                      " with regions a rotating zone must be MRF (ami false)")
            if cfg.get("defaultRegionType", "fluid") != "fluid":
                c.err("regions with rotatingZones: the rotating zones lie in the default region, which must"
                      " be a fluid (defaultRegionType \"fluid\")")
        seen = {dflt}
        if rg:
            region_names = seen
        for i, r in enumerate(rg):
            nm = f"regions[{i}]"
            if not c.dict_(r, nm):
                continue
            c.unknown(r, REGION_KEYS, f"in {nm}: ")
            name = r.get("name")
            if not isinstance(name, str) or not name:
                c.err(f"{nm}: name is required")
            elif not re.fullmatch(REGION_NAME, name):
                c.err(f"{nm}: name must be {REGION_NAME_RULE}, got {name!r}")
            elif name in seen:
                c.err(f"{nm}: region name {name!r} is used twice (or is the defaultRegion)")
            else:
                seen.add(name)
                nm = f"regions[{i}] ({name!r})"
            shapes = [k for k in ("stl", "cylinder", "box") if k in r]
            if len(shapes) != 1:
                c.err(f"{nm}: give one of stl, cylinder or box")
            elif shapes[0] == "stl":
                c.file(cfg, r["stl"], f"{nm}.stl")
            elif shapes[0] == "cylinder":
                c.cylinder(r["cylinder"], f"{nm}.cylinder")
            else:
                c.box(r["box"], f"{nm}.box")
            if "type" in r and r["type"] not in ("solid", "fluid"):
                c.err(f"{nm}.type must be \"solid\" or \"fluid\", got {r['type']!r}")
            for k in ("surfaceLevel", "volumeLevel"):
                if k in r:
                    c.int_(r[k], f"{nm}.{k}")

    zs = cfg["rotatingZones"]
    if c.list_(zs, "rotatingZones"):
        seen = set()
        for i, z in enumerate(zs):
            nm = f"rotatingZones[{i}]"
            if not c.dict_(z, nm):
                continue
            c.unknown(z, ZONE_KEYS, f"in {nm}: ")
            name = z.get("name")
            if not isinstance(name, str) or not name:
                c.err(f"{nm}: name is required")
            elif name in seen:
                c.err(f"{nm}: zone name {name!r} is used twice")
            elif name in region_names:
                # a region of that name would replace the rotating zone's cell zone
                c.err(f"{nm}: zone name {name!r} is also the name of a region (or the defaultRegion)")
            else:
                seen.add(name)
                nm = f"rotatingZones[{i}] ({name!r})"
            if ("cylinder" in z) == ("stl" in z):
                c.err(f"{nm}: give either cylinder or stl")
            elif "cylinder" in z:
                c.cylinder(z["cylinder"], f"{nm}.cylinder")
            else:
                c.file(cfg, z["stl"], f"{nm}.stl")
            for k in ("surfaceLevel", "volumeLevel"):
                if k in z:
                    c.int_(z[k], f"{nm}.{k}")
            for k in ("origin", "axis"):
                if k in z and c.vec3(z[k], f"{nm}.{k}") and k == "axis" and not any(z[k]):
                    c.err(f"{nm}.axis must not be zero")
            if "omega" in z:
                c.num(z["omega"], f"{nm}.omega")
            if "conforming" in z:
                c.bool_(z["conforming"], f"{nm}.conforming")
            if "ami" in z:
                c.bool_(z["ami"], f"{nm}.ami")
                if z["ami"] is True and z.get("conforming", True) is False:
                    c.err(f"{nm}: \"ami\": true needs a conforming interface (\"conforming\": false"
                          " only selects cells by their centre)")
            nr = z.get("nonRotatingPatches", [])
            if c.list_(nr, f"{nm}.nonRotatingPatches") and not all(isinstance(p, str) for p in nr):
                c.err(f"{nm}.nonRotatingPatches must be a list of patch names, got {nr!r}")
            wp = z.get("wallProximity")
            if wp is not None and c.dict_(wp, f"{nm}.wallProximity"):
                c.unknown(wp, {"distance", "level", "bufferLayers"}, f"in {nm}.wallProximity: ")
                for k in ("distance", "level"):
                    if k not in wp:
                        c.err(f"{nm}.wallProximity: {k} is required")
                if "distance" in wp:
                    c.num(wp["distance"], f"{nm}.wallProximity.distance", lo=0, lo_open=True)
                if "level" in wp:
                    c.int_(wp["level"], f"{nm}.wallProximity.level")
                if "bufferLayers" in wp:
                    c.int_(wp["bufferLayers"], f"{nm}.wallProximity.bufferLayers")

    al = cfg.get("addLayers")
    if al is not None and c.dict_(al, "addLayers"):
        c.unknown(al, layer_keys, "in addLayers: ")
        p = al.get("patches")
        if p is not None and (not isinstance(p, list) or not all(isinstance(x, str) for x in p)):
            c.err(f"addLayers.patches must be a list of patch names, got {p!r}")
        props = _schema_props("addLayers")
        for k, v in al.items():
            if k in props and k != "patches":
                c.by_schema(v, props[k], "addLayers." + k)
        both = "give finalLayerThickness or firstLayerThickness, not both (one sets the other)"
        both_y = "give yPlus or {}, not both (yPlus sets the layer at the wall)"
        if al.get("firstLayerThickness") is not None and "finalLayerThickness" in al:
            c.err(f"addLayers: {both}")
        for k in ("finalLayerThickness", "firstLayerThickness"):
            if al.get("yPlus") is not None and al.get(k) is not None:
                c.err(f"addLayers: {both_y.format(k)}")
        pl = al.get("patchLayers")
        if isinstance(pl, dict):
            for n, e in pl.items():
                if not isinstance(e, dict):
                    continue
                if "firstLayerThickness" in e and "finalLayerThickness" in e:
                    c.err(f"addLayers.patchLayers.{n}: {both}")
                for k in ("finalLayerThickness", "firstLayerThickness"):
                    if "yPlus" in e and k in e:
                        c.err(f"addLayers.patchLayers.{n}: {both_y.format(k)}")
                yp = e.get("yPlus")
                if isinstance(yp, dict) and not isinstance(al.get("yPlus"), dict):
                    miss = [k for k in ("target", "velocity", "length", "nu") if k not in yp]
                    if miss:
                        c.err(f"addLayers.patchLayers.{n}.yPlus: give {', '.join(miss)} too (addLayers has no"
                              " yPlus to take them from)")
        # Re of each yPlus in effect (an entry's values over those of addLayers)
        from .layers import YPLUS_MIN_RE
        by = al.get("yPlus") if isinstance(al.get("yPlus"), dict) else {}
        eff = [("addLayers.yPlus", by)] if by else []
        for n, e in (pl.items() if isinstance(pl, dict) else ()):
            if isinstance(e, dict) and isinstance(e.get("yPlus"), dict):
                eff.append((f"addLayers.patchLayers.{n}.yPlus", dict(by, **e["yPlus"])))
        for path, yp in eff:
            v = [yp.get(k) for k in ("velocity", "length", "nu")]
            if all(isinstance(x, (int, float)) and not isinstance(x, bool) and x > 0 for x in v):
                re_ = v[0] * v[1] / v[2]
                if re_ < YPLUS_MIN_RE:
                    c.err(f"{path}: Re = velocity length / nu is {re_:.3g}; the turbulent flat-plate formula"
                          f" needs Re of at least {YPLUS_MIN_RE:g} (give firstLayerThickness instead)")

    bm = cfg.get("baseMesh")
    if bm is not None and c.dict_(bm, "baseMesh"):
        c.unknown(bm, BASEMESH_KEYS, "in baseMesh: ")
        props = _schema_props("baseMesh")
        ok = {k: c.by_schema(v, props[k], "baseMesh." + k) for k, v in bm.items() if k in props}
        if ok.get("axis") and not any(bm["axis"]):
            c.err("baseMesh.axis must not be zero")
        if ok.get("maxSizeRatio") and bm["maxSizeRatio"] <= 1:
            # the cells across a block face halve in size: a ratio up to 1 is never met (it
            # refined without end)
            c.err(f"baseMesh.maxSizeRatio must be greater than 1, got {bm['maxSizeRatio']!r}")
        if ok.get("zRange") and not bm["zRange"][0] < bm["zRange"][1]:
            c.err(f"baseMesh.zRange must be [low, high] with low < high, got {bm['zRange']!r}")
        if bm.get("type") == "cylindrical":
            if ("core" in bm) != ("blocks" in bm):
                c.err("baseMesh: give both core and blocks, or neither (automatic layout)")
            if "core" in bm and ("rOuter" in bm or "cellSize" in bm):
                c.err("baseMesh: rOuter and cellSize are for the automatic layout (without core and blocks)")

    if c.errors:
        raise ConfigError("meshDict: " + str(len(c.errors)) + " problem(s):\n  "
                          + "\n  ".join(c.errors), c.errors)
    # counts given as 3.0 (valid JSON schema integers) are used as int
    props = _schema()["properties"]
    for k in list(cfg):
        if k in props:
            cfg[k] = _ints(cfg[k], props[k])


def check_names(cfg, names, log):
    """WARNING lines for names that should be solids (patches) of the domain STL."""
    have = set(names)

    def warn(where, k):
        close = difflib.get_close_matches(str(k), sorted(have), n=1, cutoff=0.6)
        hint = f" (did you mean {close[0]!r}?)" if close else ""
        log(f"WARNING: meshDict: {where} names {k!r}, which is not a solid of the domain STL"
            f" (solids: {', '.join(names)}); it is ignored{hint}")

    for k in cfg["surfaceRefinement"]:
        if k != "default" and k not in have and not _is_comment(k):
            warn("surfaceRefinement", k)
    for k in cfg.get("featureRefinement") or {}:
        if k != "default" and not _is_comment(k):
            for p in k.split("/"):
                if p and p not in have:
                    warn("featureRefinement", p)
    for k in cfg["patchTypes"]:
        if k not in have and not _is_comment(k):
            warn("patchTypes", k)
    for z in cfg["rotatingZones"]:
        for k in z.get("nonRotatingPatches", []):
            if k not in have:
                warn(f"rotating zone {z['name']!r} nonRotatingPatches", k)
    al = cfg.get("addLayers") or {}
    for k in al.get("patches") or []:
        if k not in have:
            warn("addLayers.patches", k)
    for k in al.get("patchLayers") or {}:
        if k not in have:
            warn("addLayers.patchLayers", k)
    for dr in cfg.get("distanceRefinement") or []:
        for k in dr.get("patches") or []:
            if k not in have:
                warn("distanceRefinement.patches", k)
    for cr in cfg.get("curvatureRefinement") or []:
        for k in cr.get("patches") or []:
            if k not in have:
                warn("curvatureRefinement.patches", k)
    ag = cfg.get("autoGapRefinement")
    for e in ag if isinstance(ag, list) else []:
        for k in (e.get("patches") or []) if isinstance(e, dict) else []:
            if k not in have:
                warn("autoGapRefinement.patches", k)
