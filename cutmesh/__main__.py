"""cutmesh mesh meshDict.json [-case DIR] [-noCheck] [--json] [--no-report] [--layers-only]
cutmesh mesh -case DIR --snappy [-noCheck] [--json] [--no-report] [--layers-only]
cutmesh convert -case DIR [-o meshDict.json] [--force] [--json]
cutmesh validate meshDict.json [--json]
cutmesh check [meshDict.json] [-case DIR] [--json]
cutmesh schema [--lang ja|en] [--report]
cutmesh templates [--json]
cutmesh init --template NAME [-o meshDict.json] [--force]
cutmesh --version

  mesh      mesh the case (`cutmesh meshDict.json ...` without the word means the same);
            writes CASE/cutmesh_report.json (--no-report: not); with addLayers also
            CASE/cutmesh_prelayers.npz, the mesh before the layers, from which
            --layers-only makes the layers again (after a change of addLayers or meshQuality);
            --snappy: the snappyHexMesh case DIR (system/snappyHexMeshDict, blockMeshDict)
            meshed with the meshDict convert makes of it
  convert   write a meshDict from a snappyHexMesh case (-o: the file, default
            DIR/meshDict.json; --force: over an existing file); what has no counterpart
            is listed in the log and in the meshDict's "//convert"
  validate  check the input without meshing: the meshDict, the STL files, the names,
            the refinement levels and a lower bound of the cell count
  check     check a written mesh (CASE, or the meshDict's case): the checkMesh-like figures,
            with a meshDict also its meshQuality criteria and the leak check
  schema    the JSON schema of the meshDict (--report: of the JSON report)
  templates list the meshDict templates (internal flow, external flow, MRF, ...)
  init      write a meshDict from a template (-o: the file, default meshDict.json;
            --force: over an existing file)

  --json    print the result as one JSON object on stdout (the log goes to stderr)

exit codes: 0 ok, 1 the input is wrong (meshDict, STL, files, command line), 2 the mesh breaks
its quality criteria (mesh: meshQuality onViolation "error" or checkLeaks "error", the mesh is written; check: negative
volumes, meshQuality or the leak check), 3 any other failure
(or python -m cutmesh ...; `pip install -e .` once makes both work from any folder)"""
import os
import sys
import time
import traceback

from . import __version__
from . import report as rpt
from .config import ConfigError
from .geometry import STLError
from .mesher import MeshQualityError

COMMANDS = ("mesh", "convert", "validate", "check", "schema", "templates", "init")
_OPTIONS = {  # command: (options with a value, flags)
    "mesh": ({"-case"}, {"-noCheck", "--json", "--no-report", "--layers-only", "--snappy"}),
    "convert": ({"-case", "-o"}, {"--force", "--json"}),
    "validate": (set(), {"--json"}),
    "check": ({"-case"}, {"--json"}),
    "schema": ({"--lang"}, {"--report"}),
    "templates": (set(), {"--json"}),
    "init": ({"--template", "-o"}, {"--force"}),
}


class UsageError(Exception):
    pass


def _parse(cmd, argv):
    with_value, flags = _OPTIONS[cmd]
    opts, files, i = {}, [], 0
    while i < len(argv):
        a = argv[i]
        if a in with_value:
            if i + 1 >= len(argv) or argv[i + 1].startswith("-"):
                raise UsageError(f"{a} needs a value")
            opts[a] = argv[i + 1]
            i += 2
            continue
        if a in flags:
            opts[a] = True
        elif a.startswith("-"):
            raise UsageError(f"unknown option {a!r} for {cmd}")
        else:
            files.append(a)
        i += 1
    return opts, files


def _one_file(files, optional=False):
    if optional and not files:
        return None
    if len(files) != 1:
        raise UsageError("give one meshDict.json" if not files else
                         f"one meshDict.json expected, got {len(files)}: {' '.join(files)}")
    return files[0]


def _emit(rep, as_json):
    if as_json:
        sys.stdout.write(rpt.dumps(rep, ascii=True))
        sys.stdout.flush()
    return rep["exitCode"]


def _fail(e, as_json):
    """the message of an exception that stopped a command (the traceback for an unexpected one)"""
    if rpt.exit_code(e) == rpt.EXIT_FAILED:
        traceback.print_exc(file=sys.stderr)
    else:
        print(f"ERROR: {e}", file=sys.stderr)


def cmd_mesh(argv):
    from .mesher import run
    opts, files = _parse("mesh", argv)
    snappy = bool(opts.get("--snappy"))
    if snappy and (files or not opts.get("-case")):
        raise UsageError("--snappy meshes the snappyHexMesh case of -case DIR: give -case DIR and no meshDict")
    path = None if snappy else _one_file(files)
    as_json = bool(opts.get("--json"))
    log = (lambda s: print(s, file=sys.stderr)) if as_json else print
    try:
        R = run(path, opts.get("-case"), log=log, check=not opts.get("-noCheck"),
                report=not opts.get("--no-report"), layers_only=bool(opts.get("--layers-only")), snappy=snappy)
    except Exception as e:
        _fail(e, as_json)
        rep = getattr(e, "report", None) or rpt.build("mesh", [], exc=e)
        return _emit(rep, as_json)
    return _emit(R["report"], as_json)


def _write_new(path, text):
    """write text to path through a new file in its folder, which then replaces path: a symbolic link
    put at path meanwhile is replaced, and the file it points to is not changed"""
    import tempfile
    fd, tmp = tempfile.mkstemp(prefix=".cutmesh-", suffix=".tmp", dir=os.path.dirname(os.path.abspath(path)))
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as f:
            f.write(text)
        os.chmod(tmp, 0o666 & ~_umask())
        os.replace(tmp, path)
    except BaseException:
        if os.path.exists(tmp):
            os.remove(tmp)
        raise


def _umask():
    m = os.umask(0)
    os.umask(m)
    return m


def cmd_convert(argv):
    from .config import validate_config
    from .mesher import load_config
    from .snappy import convert, dumps, relocate
    opts, files = _parse("convert", argv)
    case = opts.get("-case")
    if files or not case:
        raise UsageError("give -case DIR (the snappyHexMesh case)")
    out = opts.get("-o") or os.path.join(case, "meshDict.json")
    as_json = bool(opts.get("--json"))
    lines = []

    def log(s):
        lines.append(str(s))
        print(s, file=sys.stderr if as_json else sys.stdout)
    cfg, notes = None, []
    try:
        if os.path.islink(out):               # (it could point out of the case: a file there is not changed)
            raise ConfigError(f"{out} is a symbolic link: not written (remove it, or give -o FILE)")
        if os.path.exists(out) and not opts.get("--force"):
            raise ConfigError(f"{out} exists (--force writes over it)")
        cfg, notes = convert(case, log)
        folder = os.path.dirname(os.path.abspath(out))
        cfg = relocate(cfg, case, folder)
        os.makedirs(folder, exist_ok=True)
        # the meshDict as cutmesh validate reads it (an error here is one of convert)
        validate_config(load_config(dict(cfg, _base=folder)), log)
        _write_new(out, dumps(cfg) + "\n")
        n = sum(1 for x in notes if not x["converted"])
        log(f"wrote {out}" + (f" ({n} {'entry' if n == 1 else 'entries'} of the case not in it: see above)"
                              if n else "") +
            f"\nthen: cutmesh validate {out}, cutmesh mesh {out}")
        rep = rpt.build("convert", lines, case=case,
                        extra={"convert": {"file": os.path.abspath(out), "meshDict": cfg, "notes": notes}})
    except Exception as e:
        _fail(e, as_json)
        rep = rpt.build("convert", lines, case=case, exc=e,
                        extra={"convert": {"file": None, "meshDict": cfg, "notes": notes}})
    return _emit(rep, as_json)


def _input_summary(cfg, I):
    dom = I["dom"]
    rp = dom.repair
    return {"domain": {"triangles": int(len(dom.tris)), "solids": list(dom.names),
                       "patchTypes": {n: (cfg.get("patchTypes") or {}).get(n, I["dom_types"].get(n, "wall"))
                                      for n in dom.names},
                       "openEdges": int(rp["openEdges"]), "nonManifoldEdges": int(rp["nonManifoldEdges"]),
                       "boundingBox": [[float(x) for x in dom.bbmin], [float(x) for x in dom.bbmax]]},
            "baseCellSize": float(I["h0"]), "maxLevel": int(I["Lmax"]), "smallestCell": float(I["hmin"]),
            "zones": [z["name"] for z in I["zones"]],
            "minCells": int(I["n_min"]),
            "baseMesh": (cfg.get("baseMesh") or {}).get("type", "cartesian")}


def cmd_validate(argv):
    from .mesher import load_config, read_input
    opts, files = _parse("validate", argv)
    path = _one_file(files)
    as_json = bool(opts.get("--json"))
    lines, t0 = [], time.time()

    def log(s):
        lines.append(str(s))
        print(s, file=sys.stderr if as_json else sys.stdout)
    try:
        cfg = load_config(path)
        I = read_input(cfg, log)
        extra = {"input": _input_summary(cfg, I)}
    except Exception as e:
        _fail(e, as_json)
        return _emit(rpt.build("validate", lines, exc=e, seconds=time.time() - t0), as_json)
    rep = rpt.build("validate", lines, seconds=time.time() - t0, extra=extra)
    if not as_json:
        n = extra["input"]["minCells"]
        print(f"input ok: max level {extra['input']['maxLevel']}, at least {n:.3g} cells"
              + (f", {len(rep['warnings'])} warnings" if rep["warnings"] else ""))
    return _emit(rep, as_json)


def check_case(case, cfg=None, log=print):
    """the report figures of a written mesh: (R-like dict with quality, checks, problems)"""
    import numpy as np
    from . import quality
    from .readfoam import read_mesh
    m = read_mesh(case)
    ff = quality.FlatFaces(m["faces"])
    m["quality"] = quality.check(m["points"], ff, m["owner"], m["neighbour"], log=log)
    quality.symmetry_planes(m["patches"], m["quality"]["_Cf"], m["quality"]["_Sf"], log)
    problems = []
    if m["quality"]["nNegVol"] > 0:
        problems.append(f"{m['quality']['nNegVol']} cells with no positive volume")
    from .mesher import checkmesh_limits_check, open_cell_check
    checks = {"openCells": open_cell_check(m["quality"], log),
              "checkMeshLimits": checkmesh_limits_check(m["quality"], m["owner"],
                                                        (cfg or {}).get("meshQuality"), log)}
    if checks["openCells"]["geometric"]:
        problems.append(f"{checks['openCells']['geometric']} open cells")
    if m["quality"]["nBadPyramids"]:
        problems.append(f"{m['quality']['nBadPyramids']} faces with an inverted face pyramid")
    if cfg is not None:
        if cfg.get("meshQuality"):
            from .mesher import quality_report
            c = dict(cfg, meshQuality=dict(cfg["meshQuality"], onViolation="warn"))
            m["quality_report"] = quality_report(c, m, log)
            if not m["quality_report"]["passed"]:
                problems.append("the mesh breaks meshQuality")
        from .diagnose import through_wall, wall_ends
        from .mesher import write_leak_lines
        from .mesher import domain_surface
        dom = domain_surface(cfg, log)
        st = {}
        n, X, S = through_wall(dom, m["points"], m["faces"], m["owner"], m["neighbour"],
                               ends=wall_ends(dom, cfg["featureAngle"]), stats=st, segments=True)
        checks["leak"] = {"lines": int(n), "at": [[float(v) for v in x] for x in np.asarray(X)[:5]],
                          "atWallEnds": int(st.get("atWallEnds", 0)),
                          "file": write_leak_lines(case, S if n else None, log)}
        if n:
            log(f"WARNING: leak check: {n} lines within cells cross a solid wall, e.g. at "
                + ", ".join(f"({x[0]:.4g} {x[1]:.4g} {x[2]:.4g})" for x in np.asarray(X)[:3]))
            problems.append("fluid joined through a solid wall")
        else:
            log("leak check: no fluid connection through a solid wall")
    m["checks"] = checks
    return m, problems


def cmd_check(argv):
    from .mesher import load_config, validate_config, _rel
    opts, files = _parse("check", argv)
    path = _one_file(files, optional=True)
    as_json = bool(opts.get("--json"))
    lines, t0 = [], time.time()

    def log(s):
        lines.append(str(s))
        print(s, file=sys.stderr if as_json else sys.stdout)
    case = opts.get("-case")
    try:
        cfg = None
        if path is not None:
            cfg = load_config(path)
            validate_config(cfg, log)
            case = case or _rel(cfg, cfg.get("case", "."))
        if case is None:
            raise UsageError("give a meshDict.json or -case DIR")
        if not os.path.isfile(os.path.join(case, "constant", "polyMesh", "owner")):
            raise FileNotFoundError(f"no mesh in {case} (constant/polyMesh/owner)")
        m, problems = check_case(case, cfg, log)
    except UsageError:
        raise
    except Exception as e:
        _fail(e, as_json)
        return _emit(rpt.build("check", lines, case=case, exc=e, seconds=time.time() - t0), as_json)
    rep = rpt.build("check", lines, R=m, case=case, seconds=time.time() - t0)
    if problems:
        rep["status"] = "error"
        rep["exitCode"] = rpt.EXIT_QUALITY
        rep["errors"] = [{"code": "check.failed", "path": None, "message": p, "hint": None} for p in problems]
        print("ERROR: " + "; ".join(problems), file=sys.stderr)
    elif not as_json:
        print("mesh ok" + (f", {len(rep['warnings'])} warnings" if rep["warnings"] else ""))
    return _emit(rep, as_json)


def cmd_schema(argv):
    opts, files = _parse("schema", argv)
    if files:
        raise UsageError(f"schema takes no files: {' '.join(files)}")
    if opts.get("--report"):
        import json
        sys.stdout.write(json.dumps(rpt.REPORT_SCHEMA, indent=1) + "\n")
        return 0
    lang = opts.get("--lang", "ja")
    if lang not in ("ja", "en"):
        raise UsageError(f"--lang {lang!r}: 'ja' or 'en'")
    from .schema import schema_json
    sys.stdout.write(schema_json(language=lang))
    return 0


def cmd_templates(argv):
    import json
    from . import templates
    opts, files = _parse("templates", argv)
    if files:
        raise UsageError(f"templates takes no files: {' '.join(files)}")
    info = templates.all_info()
    if opts.get("--json"):
        sys.stdout.write(json.dumps({"templates": info}, indent=1) + "\n")
        return 0
    w = max(len(t["name"]) for t in info)
    for t in info:
        print(f"{t['name']:{w}s}  {t['summary']}")
    print("\ncutmesh init --template NAME [-o meshDict.json] writes one; cutmesh templates --json gives the"
          " files each reads and what to edit")
    return 0


def cmd_init(argv):
    from . import templates
    opts, files = _parse("init", argv)
    name = opts.get("--template")
    if name is None and len(files) == 1:          # cutmesh init NAME
        name, files = files[0], []
    if name is None or files:
        raise UsageError("give --template NAME (cutmesh templates lists them)")
    if name not in templates.NAMES:
        raise UsageError(f"no template {name!r}; templates: {', '.join(templates.NAMES)}")
    out = opts.get("-o", "meshDict.json")
    if os.path.exists(out) and not opts.get("--force"):
        print(f"ERROR: {out} exists (--force writes over it)", file=sys.stderr)
        return rpt.EXIT_INPUT
    d = os.path.dirname(os.path.abspath(out))
    os.makedirs(d, exist_ok=True)
    with open(out, "w", encoding="utf-8", newline="\n") as f:
        f.write(templates.text(name))
    t = templates.info(name)
    print(f"wrote {out} (template {name}: {t['summary']})\n"
          f"  files: {t['files']}\n"
          f"  edit:  {t['edit']}\n"
          f"then: cutmesh validate {out}, cutmesh mesh {out}")
    return 0


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv or argv[0] in ("-h", "--help", "help"):
        print(__doc__)
        return 0
    if argv[0] in ("--version", "-version"):
        print(f"cutmesh {__version__}")
        return 0
    cmd, rest = (argv[0], argv[1:]) if argv[0] in COMMANDS else ("mesh", argv)
    if any(a in ("-h", "--help") for a in rest):
        print(__doc__)
        return 0
    try:
        return {"mesh": cmd_mesh, "convert": cmd_convert, "validate": cmd_validate, "check": cmd_check, "schema": cmd_schema,
                "templates": cmd_templates, "init": cmd_init}[cmd](rest)
    except UsageError as e:
        usage = __doc__.split("\n\n")[0].splitlines()
        print(f"cutmesh {cmd}: {e}\nusage:\n  " + "\n  ".join(usage), file=sys.stderr)
        if "--json" in rest and cmd in ("mesh", "convert", "validate", "check"):
            rep = rpt.build(cmd, [], exc=e)
            rep["errors"] = [{"code": "usage", "path": None, "message": str(e), "hint": "cutmesh --help"}]
            rep["exitCode"] = rpt.EXIT_INPUT
            sys.stdout.write(rpt.dumps(rep, ascii=True))
        return rpt.EXIT_INPUT


if __name__ == "__main__":
    sys.exit(main())
