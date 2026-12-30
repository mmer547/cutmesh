"""cutmesh mesh meshDict.json [-case DIR] [-noCheck] [--json] [--no-report] [--layers-only]
cutmesh mesh -case DIR --snappy [-noCheck] [--json] [--no-report] [--layers-only]
cutmesh convert -case DIR [-o meshDict.json] [--force] [--json]
cutmesh request SOURCE --case-id ID --run-id ID [--set KEY=VALUE ...] [--operation run|validate|check]
                [--output-dir DIR] [-o request.json] [--force] [--json]
cutmesh run request.json [--parent DIR --reason TEXT] [--tracking-id ID] [--json]
cutmesh validate meshDict.json|request.json [--tracking-id ID] [--json]
cutmesh check [meshDict.json|request.json] [-case DIR] [--tracking-id ID] [--json]
cutmesh capabilities [--json]
cutmesh schema [NAME] [--lang ja|en] [--report]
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
  request   write a request (-o: the file, default request.json; --force: over an existing file) from
            SOURCE: a meshDict, a request, or the output_dir of a run.  --set changes a setting
            (surfaceRefinement.walls=2, refinementRegions[0].level=3; VALUE is JSON, or else text;
            a path is read from the folder of the request).  --output-dir: default runs/RUN_ID
  run       carry out a request (schema request: a meshDict with the names of the case and of
            the run, and output_dir, a new directory): the mesh goes to output_dir/case, and
            the input in effect, the result, the checks, the versions and the checksums beside it.
            --parent, --reason: the output_dir of the run it comes from, and why it is made: what
            changed is recorded (a changed case has a new case_id, the same one again keeps it)
  validate  check the input without meshing: the meshDict, the STL files, the names,
            the refinement levels and a lower bound of the cell count
  check     check a written mesh (CASE, or the meshDict's case): the checkMesh-like figures,
            with a meshDict also its meshQuality criteria and the leak check
            (validate and check of a request leave a record as run does)
  capabilities  what this version can do, as JSON
  schema    the JSON schema of the meshDict (--report: of the JSON report), or of NAME: parameters
            (the meshDict), request, report, manifest, evidence, progress, capabilities,
            intake_error, preprocessor-report, native-report (the same as --report)
  templates list the meshDict templates (internal flow, external flow, MRF, ...)
  init      write a meshDict from a template (-o: the file, default meshDict.json;
            --force: over an existing file)

  -case     the case directory (default: the meshDict's case)
  -noCheck  leave out the quality figures
  --json    print the result as one JSON object on stdout (the log goes to stderr)
  --tracking-id  an id of the caller's, given back in the answer to a request that cannot be read

exit codes: 0 ok, 1 the input is wrong (meshDict, STL, files, command line), 2 the mesh breaks
its quality criteria (mesh: meshQuality onViolation "error" or checkLeaks "error", the mesh is written; check: negative
volumes, meshQuality or the leak check; run: a required check, also with onViolation "warn"), 3 any other failure, 130 interrupted (Ctrl-C)
(or python -m cutmesh ...; `pip install -e .` once makes both work from any folder)"""
import os
import re
import sys
import traceback

from . import __version__
from . import report as rpt
from .config import ConfigError

COMMANDS = ("mesh", "convert", "request", "run", "validate", "check", "capabilities", "schema", "templates", "init")
_OPTIONS = {  # command: (options with a value, flags)
    "mesh": ({"-case"}, {"-noCheck", "--json", "--no-report", "--layers-only", "--snappy"}),
    "convert": ({"-case", "-o"}, {"--force", "--json"}),
    "request": ({"--case-id", "--run-id", "--set", "--operation", "--output-dir", "-o"}, {"--force", "--json"}),
    "run": ({"--parent", "--reason", "--tracking-id"}, {"--json"}),
    "validate": ({"--tracking-id"}, {"--json"}),
    "check": ({"-case", "--tracking-id"}, {"--json"}),
    "capabilities": (set(), {"--json"}),
    "schema": ({"--lang"}, {"--report"}),
    "templates": (set(), {"--json"}),
    "init": ({"--template", "-o"}, {"--force"}),
}


class UsageError(Exception):
    pass


def _help(cmd):
    """the part of __doc__ about one command: its usage, what it does, its options, the exit codes"""
    usage, commands, options, codes = __doc__.split("\n\n")

    def block(text, start):
        """the lines of the entry that begins with start, and those further in that go on with it"""
        out, on = [], False
        for s in text.splitlines():
            if s.startswith(start + " "):
                on = True
            elif s[:len(start) - len(start.lstrip()) + 1].strip():
                on = False
            if on:
                out.append(s)
        return out
    opts = [s for o in sorted(_OPTIONS[cmd][0] | _OPTIONS[cmd][1]) for s in block(options, "  " + o)]
    return "\n".join(["usage:"] + ["  " + s for s in block(usage, "cutmesh " + cmd)]
                     + ["", *block(commands, "  " + cmd)] + ([""] + opts if opts else [])
                     + ["", *codes.split("\n(or python")[0].splitlines(), "", "cutmesh --help lists all the commands"])


def _parse(cmd, argv):
    with_value, flags = _OPTIONS[cmd]
    opts, files, i = {}, [], 0
    while i < len(argv):
        a = argv[i]
        if a in with_value:
            if i + 1 >= len(argv) or argv[i + 1].startswith("-"):
                raise UsageError(f"{a} needs a value")
            if a == "--set":
                opts.setdefault(a, []).append(argv[i + 1])
            else:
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
    return rep["exitCode"] if "exitCode" in rep else rep["exit_code"]


def _fail(e, as_json):
    """the message of an exception that stopped a command (the traceback for an unexpected one)"""
    if rpt.exit_code(e) == rpt.EXIT_FAILED:
        traceback.print_exc(file=sys.stderr)
    else:
        print(f"ERROR: {e}", file=sys.stderr)


def _log(as_json):
    """where the log of a command goes: stdout, or stderr with --json"""
    return (lambda s: print(s, file=sys.stderr)) if as_json else print


def _end(r, as_json):
    """print what stopped the run of an api.Result, and the report with --json -> the exit code"""
    if r.traceback:
        sys.stderr.write(r.traceback)
    elif r.error:
        print(f"ERROR: {r.error}", file=sys.stderr)
    return _emit(r.report, as_json)


def cmd_mesh(argv):
    from . import api
    opts, files = _parse("mesh", argv)
    snappy = bool(opts.get("--snappy"))
    if snappy and (files or not opts.get("-case")):
        raise UsageError("--snappy meshes the snappyHexMesh case of -case DIR: give -case DIR and no meshDict")
    path = None if snappy else _one_file(files)
    as_json = bool(opts.get("--json"))
    r = api.mesh(path, opts.get("-case"), log=_log(as_json), check=not opts.get("-noCheck"),
                 write_report=not opts.get("--no-report"), layers_only=bool(opts.get("--layers-only")),
                 snappy=snappy)
    return _end(r, as_json)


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


def _request(cmd, path, opts, argv):
    """carry out a request: the log and the outcome as the other commands give them"""
    from . import api
    from .record import command_line
    as_json = bool(opts.get("--json"))
    more = {k: opts.get("--" + k) for k in ("parent", "reason")} if cmd == "run" else {}
    r = api._request(path, cmd, _log(as_json), opts.get("--tracking-id"), invocation=command_line([cmd] + argv), **more)
    if not as_json and "operation" in r.report:
        print(f"{cmd} {r.report['run_id']}: {r.report['execution_status']}, quality {r.report['quality_status']}"
              + (f"; the record is in {r.output_dir}" if r.output_dir else ""))
    return _end(r, as_json)


def _tracking_id(opts):
    from .record import check_id
    try:
        return None if opts.get("--tracking-id") is None else check_id(opts["--tracking-id"], "--tracking-id")
    except ValueError as e:
        raise UsageError(str(e))


def cmd_request(argv):
    """write a request; with --json print it (an intake_error if it cannot be made)"""
    from .config import ConfigError
    from .record import OPERATIONS, IntakeError, _strict_json, make_request
    opts, files = _parse("request", argv)
    if len(files) != 1:
        raise UsageError("give one SOURCE: a meshDict, a request, or the output_dir of a run")
    for a in ("--case-id", "--run-id"):
        if a not in opts:
            raise UsageError(f"{a} is required")
    op = opts.get("--operation", "run")
    if op not in OPERATIONS:
        raise UsageError(f"--operation {op!r}: one of {', '.join(OPERATIONS)}")
    settings = []
    for s in opts.get("--set", ()):
        key, eq, v = s.partition("=")
        if not eq or not key.strip():
            raise UsageError(f"--set {s!r}: give KEY=VALUE")
        try:
            v = _strict_json(v.encode("utf-8"))
        except ValueError:
            pass                                     # text
        settings.append((key.strip(), v))
    out = opts.get("-o", "request.json")
    folder = os.path.dirname(os.path.abspath(out))
    try:
        if os.path.exists(out) and not opts.get("--force"):
            raise ConfigError(f"{out} exists (--force writes over it)")
        req = make_request(files[0], opts["--case-id"], opts["--run-id"], settings=settings, operation=op,
                           output_dir=opts.get("--output-dir"), folder=folder)
        os.makedirs(folder, exist_ok=True)
        _write_new(out, rpt.dumps(req))
    except (ValueError, OSError) as e:               # (ConfigError is a ValueError)
        print(f"ERROR: {e}", file=sys.stderr)
        return _emit(IntakeError("request.invalid", str(e), "Correct the source or --set; `cutmesh schema parameters`"
                                 " gives the keys of the meshDict.").document(), opts.get("--json"))
    print(f"wrote {out}: then cutmesh {op} {out}" + (" (--parent and --reason: the run it comes from)"
                                                     if op == "run" and os.path.isdir(files[0]) else ""), file=sys.stderr)
    if opts.get("--json"):
        sys.stdout.write(rpt.dumps(req, ascii=True))
    return 0


def cmd_run(argv):
    opts, files = _parse("run", argv)
    if len(files) != 1:
        raise UsageError("give one request.json")
    _tracking_id(opts)
    return _request("run", files[0], opts, argv)


def cmd_validate(argv):
    from . import api
    from .record import is_request
    opts, files = _parse("validate", argv)
    path = _one_file(files)
    as_json = bool(opts.get("--json"))
    if is_request(path, _tracking_id(opts)):
        return _request("validate", path, opts, argv)
    r = api.validate(path, log=_log(as_json))
    if r.ok and not as_json:
        i, n = r.report["input"], len(r.report["warnings"])
        print(f"input ok: max level {i['maxLevel']}, at least {i['minCells']:.3g} cells"
              + (f", {n} warnings" if n else ""))
    return _end(r, as_json)


def cmd_check(argv):
    from . import api
    from .record import is_request
    opts, files = _parse("check", argv)
    path = _one_file(files, optional=True)
    as_json = bool(opts.get("--json"))
    if path is None and opts.get("-case") is None:
        raise UsageError("give a meshDict.json or -case DIR")
    if path is not None and is_request(path, _tracking_id(opts)):
        if opts.get("-case") is not None:
            raise UsageError("a request names the case to check in its parameters: no -case")
        return _request("check", path, opts, argv)
    r = api.check(path, opts.get("-case"), log=_log(as_json))
    if r.ok and not as_json:
        n = len(r.report["warnings"])
        print("mesh ok" + (f", {n} warnings" if n else ""))
    return _end(r, as_json)


def cmd_capabilities(argv):
    from .record import capabilities
    _, files = _parse("capabilities", argv)
    if files:
        raise UsageError(f"capabilities takes no files: {' '.join(files)}")
    sys.stdout.write(rpt.dumps(capabilities(), ascii=True))
    return 0


def _print_text(s):
    """s, a JSON text, with \\u escapes where stdout cannot write its characters"""
    import json
    try:
        s.encode(sys.stdout.encoding or "utf-8")
    except (UnicodeEncodeError, LookupError):
        s = json.dumps(json.loads(s), indent=1) + "\n"
    sys.stdout.write(s)


def cmd_schema(argv):
    from .record import schema_names, schema_text
    opts, files = _parse("schema", argv)
    if len(files) > 1 or files and files[0] not in schema_names():
        raise UsageError(f"schema {' '.join(files)}: give one of {', '.join(schema_names())}")
    name = files[0] if files else "native-report" if opts.get("--report") else "parameters"
    if opts.get("--report") and name != "native-report":
        raise UsageError(f"schema {name} --report: give one of the two")
    if name not in ("parameters", "native-report"):
        sys.stdout.write(schema_text(name))
        return 0
    if name == "native-report":
        import json
        sys.stdout.write(json.dumps(rpt.REPORT_SCHEMA, indent=1) + "\n")
        return 0
    lang = opts.get("--lang", "ja")
    if lang not in ("ja", "en"):
        raise UsageError(f"--lang {lang!r}: 'ja' or 'en'")
    from .schema import schema_json
    _print_text(schema_json(language=lang))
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
    try:
        # a word that is no command and no file (cutmesh study, cutmesh version)
        if argv[0] not in COMMANDS and re.fullmatch(r"\w+", argv[0]) and not os.path.exists(argv[0]):
            raise UsageError(f"no command and no file {argv[0]!r}; commands: {', '.join(COMMANDS)}")
        if any(a in ("-h", "--help") for a in rest):
            print(_help(cmd))
            return 0
        return {"mesh": cmd_mesh, "convert": cmd_convert, "request": cmd_request, "run": cmd_run,
                "validate": cmd_validate, "check": cmd_check, "capabilities": cmd_capabilities, "schema": cmd_schema,
                "templates": cmd_templates, "init": cmd_init}[cmd](rest)
    except UsageError as e:
        usage = __doc__.split("\n\n")[0].splitlines()
        print(f"cutmesh {cmd}: {e}\nusage:\n  " + "\n  ".join(usage), file=sys.stderr)
        if "--json" in rest and cmd in ("request", "run"):
            from .record import IntakeError
            _emit(IntakeError("usage", str(e), "cutmesh --help").document(), True)
        elif "--json" in rest and cmd in ("mesh", "convert", "validate", "check"):
            rep = rpt.build(cmd, [], exc=e)
            rep["errors"] = [{"code": "usage", "path": None, "message": str(e), "hint": "cutmesh --help"}]
            rep["exitCode"] = rpt.EXIT_INPUT
            sys.stdout.write(rpt.dumps(rep, ascii=True))
        return rpt.EXIT_INPUT
    except KeyboardInterrupt as e:
        print(f"cutmesh {cmd}: interrupted", file=sys.stderr)
        rep = getattr(e, "report", None)
        if rep is None and cmd in ("mesh", "convert", "validate", "check"):
            rep = rpt.build(cmd, [], exc=e)
        if "--json" in rest and rep is not None:
            _emit(rep, True)
        return rpt.EXIT_CANCELLED


if __name__ == "__main__":
    sys.exit(main())
