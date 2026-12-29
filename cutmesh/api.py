"""The public Python API: cutmesh.validate, cutmesh.mesh and cutmesh.check, which the commands of
the same names call as well.

    import cutmesh
    r = cutmesh.mesh("meshDict.json", case="case01", log=print)
    if r.ok:
        print(r.report["mesh"]["cells"], r.report["quality"]["maxNonOrth"])

Each returns a Result, also when the input is wrong, the mesh breaks its criteria or the run
fails: exit_code is the exit code of the command and report the JSON object it prints with --json.
raise_for_status() raises a CutmeshError for those who want an exception.  Ctrl-C
(KeyboardInterrupt) is raised on, with the report so far as its .report.

The public names are those of cutmesh.__all__; everything else in the package is internal and
may change in any version.
"""
import json
import os
import time
import traceback

from . import report as rpt


class CutmeshError(Exception):
    """a run that did not end with exit code 0 (Result.raise_for_status); result: its Result"""

    def __init__(self, result):
        super().__init__(result)
        self.result = result

    def __str__(self):
        return self.result.error or f"exit code {self.result.exit_code}"


class Result:
    """what validate, mesh and check return.  It holds no mesh arrays: read those from the case.

    exit_code  0 ok, 1 the input is wrong, 2 the mesh breaks its quality criteria, 3 another failure
    ok         exit_code is 0 (there may be warnings: report["warnings"])
    case       the case directory (an absolute path), None if it is not known
    report     the report (cutmesh schema --report): what the command prints with --json
    error      the message of what stopped the run, None if ok
    traceback  the traceback of an unexpected failure (exit code 3) as text, else None"""

    def __init__(self, report, error=None, traceback=None):
        self.report = json.loads(rpt.dumps(report))       # (plain JSON values, as a script reads them)
        self.error = error
        self.traceback = traceback

    @property
    def exit_code(self):
        return self.report["exitCode"]

    @property
    def ok(self):
        return self.exit_code == rpt.EXIT_OK

    @property
    def case(self):
        return self.report.get("case")

    def raise_for_status(self):
        """raise a CutmeshError unless ok; returns the result itself"""
        if not self.ok:
            raise CutmeshError(self)
        return self

    def __repr__(self):
        return (f"<cutmesh.Result {self.report['command']}: exit_code {self.exit_code}, case {self.case!r},"
                f" {len(self.report['warnings'])} warnings>")


def _source(meshdict):
    """the meshDict for mesher.load_config: a path as text, or a dict (its paths are read from the
    current directory) as the JSON file of it would be read"""
    if not isinstance(meshdict, dict):
        return os.fspath(meshdict)
    from .config import ConfigError
    try:
        cfg = json.loads(json.dumps(meshdict, default=rpt._default))
    except (TypeError, ValueError) as e:
        raise ConfigError(f"the meshDict cannot be written as JSON: {e}") from None
    return dict(cfg, _base=os.getcwd())


def _stopped(e, command, lines=(), case=None, seconds=None):
    """the Result of a run that the exception e stopped; a KeyboardInterrupt is raised on"""
    rep = getattr(e, "report", None) or rpt.build(command, lines, case=case, exc=e, seconds=seconds)
    if isinstance(e, KeyboardInterrupt):
        e.report = rep
        raise e
    # the text of the traceback only: the exception would keep the arrays of the mesh
    return Result(rep, str(e), traceback.format_exc() if rep["exitCode"] == rpt.EXIT_FAILED else None)


def _logger(log):
    """(the log lines so far, the function that adds one and passes it on to log)"""
    lines = []

    def add(s):
        lines.append(str(s))
        if log is not None:
            log(s)
    return lines, add


def validate(meshdict, *, log=None):
    """check the input without meshing: the meshDict (a path, or a dict, whose paths are read from
    the current directory), the STL files, the names, the levels; report["input"] sums it up.
    log: a function that gets each line of the log (such as print)"""
    from .mesher import load_config, read_input
    t0 = time.time()
    lines, add = _logger(log)
    try:
        cfg = load_config(_source(meshdict))
        extra = {"input": _input_summary(cfg, read_input(cfg, add))}
    except (Exception, KeyboardInterrupt) as e:
        return _stopped(e, "validate", lines, seconds=time.time() - t0)
    return Result(rpt.build("validate", lines, seconds=time.time() - t0, extra=extra))


def mesh(meshdict=None, case=None, *, log=None, check=True, write_report=True, layers_only=False, snappy=False):
    """mesh a case and write it to case (default: the meshDict's case), with cutmesh_report.json
    (write_report False: not).  meshdict, log: as validate.  check False: without the quality
    figures.  layers_only: only make the layers again, from the mesh before them that an earlier
    run kept in the case.  snappy: mesh the snappyHexMesh case of case, without a meshdict"""
    from .mesher import run
    if snappy and (meshdict is not None or case is None):
        raise TypeError("snappy meshes the snappyHexMesh case of case: give case and no meshdict")
    if not snappy and meshdict is None:
        raise TypeError("give a meshdict (a path or a dict)")
    try:
        R = run(None if snappy else _source(meshdict), None if case is None else os.fspath(case),
                log=log or (lambda s: None), check=check, report=write_report, layers_only=layers_only,
                snappy=snappy)
        return Result(R["report"])
    except (Exception, KeyboardInterrupt) as e:
        return _stopped(e, "mesh")


def check(meshdict=None, case=None, *, log=None):
    """check a written mesh: that of case (default: the meshDict's case).  With a meshdict also its
    meshQuality criteria and the leak check.  meshdict, log: as validate"""
    from .mesher import load_config, validate_config, _rel
    if meshdict is None and case is None:
        raise TypeError("give a meshdict or a case")
    t0 = time.time()
    lines, add = _logger(log)
    case = None if case is None else os.fspath(case)
    try:
        cfg = None
        if meshdict is not None:
            cfg = load_config(_source(meshdict))
            validate_config(cfg, add)
            case = case or _rel(cfg, cfg.get("case", "."))
        if not os.path.isfile(os.path.join(case, "constant", "polyMesh", "owner")):
            raise FileNotFoundError(f"no mesh in {case} (constant/polyMesh/owner)")
        m, problems = check_case(case, cfg, add)
        rep = rpt.build("check", lines, R=m, case=case, seconds=time.time() - t0)
    except (Exception, KeyboardInterrupt) as e:
        return _stopped(e, "check", lines, case, time.time() - t0)
    if problems:
        rep["status"] = "error"
        rep["exitCode"] = rpt.EXIT_QUALITY
        rep["errors"] = [{"code": "check.failed", "path": None, "message": p, "hint": None} for p in problems]
    return Result(rep, "; ".join(problems) or None)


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
