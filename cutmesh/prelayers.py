"""The mesh before the boundary layers, kept in the case (v2.2.0), so that the layers alone
can be made again with other addLayers settings (cutmesh mesh --layers-only).

A run with addLayers writes CASE/cutmesh_prelayers.npz: the arrays of the mesh as
generate() leaves it (points, faces, cells and zones) and, as JSON, the patches, the checks,
the WARNING lines of the meshing and a signature of what made it: the cutmesh version, the
meshDict without the keys that act only after the layers' input is made (addLayers,
meshQuality, writing, decomposing; but with the limit of the cell merging, which is
meshQuality's maxNonOrtho when mergeMaxNonOrtho is not set) and the contents of the files it names (the STL files,
whatever their names end in).  --layers-only reads it back when the signature still holds
and goes on from there, so the mesh is the one a full run would make.

The file holds only numbers and JSON text (no pickled objects); it is read with
allow_pickle=False.
"""
import hashlib
import json
import os

import numpy as np

from . import __version__
from .config import ConfigError

FILE = "cutmesh_prelayers.npz"
FORMAT = 1

# keys of the meshDict that do not change the mesh before the layers
POST_KEYS = ("addLayers", "meshQuality", "writeFormat", "decompose", "writeMRFProperties",
             "writeDynamicMeshDict", "writeRegionProperties", "amiExactRims", "openfoam", "defaultRegionType",
             "case", "patchGroups",
             "keepEmptyPatches")


class PreLayersError(ConfigError):
    """no usable mesh before the layers in the case (an input error: exit 1)"""


def path_of(case_dir):
    return os.path.join(case_dir, FILE)


def _strings(v, out):
    """the strings in v (nested dicts and lists)"""
    if isinstance(v, dict):
        for x in v.values():
            _strings(x, out)
    elif isinstance(v, (list, tuple)):
        for x in v:
            _strings(x, out)
    elif isinstance(v, str):
        out.append(v)
    return out


def signature(cfg):
    """a hash of what makes the mesh before the layers"""
    keep = {k: v for k, v in cfg.items()
            if k not in POST_KEYS and not k.startswith(("_", "//"))}
    keep["_given"] = [k for k in cfg.get("_given", ()) if k not in POST_KEYS]
    # meshQuality's maxNonOrtho is also the limit of the cell merging, where the meshDict
    # does not set mergeMaxNonOrtho: the limit in effect belongs to the mesh before the layers
    from .mesher import quality_limit
    keep["_mergeLimit"] = float(quality_limit(cfg, "maxNonOrtho", "mergeMaxNonOrtho"))
    h = hashlib.sha256()
    h.update(f"cutmesh {__version__} prelayers {FORMAT}\n".encode())
    h.update(json.dumps(keep, sort_keys=True, default=str).encode())
    # every string that names a file is taken as an input file (the STL files of domain,
    # externalFlow, zones, regions, ...: by what they are, not by how their names end)
    for name in sorted(set(_strings(keep, []))):
        p = name if os.path.isabs(name) else os.path.join(cfg["_base"], name)
        if not os.path.isfile(p):
            continue
        h.update(f"\n{name}\n".encode())
        with open(p, "rb") as f:
            for block in iter(lambda: f.read(1 << 20), b""):
                h.update(block)
    return h.hexdigest()


def _plain(v):
    if isinstance(v, dict):
        return {str(k): _plain(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_plain(x) for x in v]
    if isinstance(v, np.ndarray):
        return _plain(v.tolist())
    if isinstance(v, np.bool_):
        return bool(v)
    if isinstance(v, np.integer):
        return int(v)
    if isinstance(v, np.floating):
        return float(v)
    return v


def save(case_dir, R, cfg, warnings=(), log=print):
    """write the mesh R of generate() (before the layers) to the case, with the WARNING lines
    of its log"""
    os.makedirs(case_dir, exist_ok=True)
    leak = R.get("leak_lines")                # None: no leak check (checkLeaks false)
    arr = {"points": R["points"], "faces_n": R["faces"][0], "faces_v": R["faces"][1],
           "owner": R["owner"], "neighbour": R["neighbour"], "cell_zone": R["cell_zone"],
           "leak_lines": np.zeros((0, 2, 3)) if leak is None else leak}
    cz = list(R["cell_zones"])
    fz = list(R["face_zones"])
    rz = list(R["region_zones"]) if R.get("region_zones") is not None else None
    for i, n in enumerate(cz):
        arr[f"cz{i}"] = R["cell_zones"][n]
    for i, n in enumerate(fz):
        arr[f"fz{i}"], arr[f"fzflip{i}"] = R["face_zones"][n]
    for i, n in enumerate(rz or ()):
        arr[f"rz{i}"] = R["region_zones"][n]
    meta = {"format": FORMAT, "cutmesh": __version__, "signature": signature(cfg),
            "patches": _plain(R["patches"]), "cellZones": cz, "faceZones": fz, "regionZones": rz,
            "leaves": int(R["leaves"]), "checks": _plain(R["checks"]), "leakLines": leak is not None,
            "warnings": [str(w) for w in warnings],
            # the spacing of the nearest-point search of each zone's STL (None for a cylinder):
            # the AMI rims and the axisymmetry check after the layers search these surfaces
            "zoneSearch": [getattr(getattr(z["geom"], "s", None), "_kd_spacing", None)
                           for z in R.get("zones", ())]}
    arr["meta"] = np.array(json.dumps(meta))
    p = path_of(case_dir)
    tmp = p + ".tmp.npz"
    np.savez(tmp, **{k: np.asarray(v) for k, v in arr.items()})
    os.replace(tmp, p)
    log(f"addLayers: the mesh before the layers is in {p} (cutmesh mesh --layers-only makes the layers again"
        f" from it, {os.path.getsize(p) / 2 ** 20:.1f} MB)")


def load(case_dir, cfg):
    """the mesh of generate() saved in the case, for cfg (raises PreLayersError when there is
    none, or when the meshDict or the STL files changed since it was saved)"""
    from .mesher import build_zones
    p = path_of(case_dir)
    if not os.path.isfile(p):
        raise PreLayersError(f"--layers-only: {p} not found; mesh the case once without --layers-only (with"
                             " addLayers) to keep the mesh before the layers")
    try:
        with np.load(p, allow_pickle=False) as z:
            A = {k: z[k] for k in z.files}
        meta = json.loads(str(A.pop("meta")))
    except Exception as e:                      # noqa: BLE001
        raise PreLayersError(f"--layers-only: {p} cannot be read ({type(e).__name__}: {e}); mesh the case"
                             " again without --layers-only") from None
    if meta.get("format") != FORMAT or meta.get("cutmesh") != __version__:
        raise PreLayersError(f"--layers-only: {p} was written by cutmesh {meta.get('cutmesh')}; mesh the case"
                             " again without --layers-only")
    if meta.get("signature") != signature(cfg):
        raise PreLayersError("--layers-only: the meshDict (other than addLayers, meshQuality and the output"
                             " settings; meshQuality.maxNonOrtho counts where it is the limit of the cell"
                             f" merging, without mergeMaxNonOrtho) or its STL files changed since {p} was"
                             " written; mesh the case again without --layers-only")
    R = dict(points=A["points"], faces=(A["faces_n"], A["faces_v"]), owner=A["owner"],
             neighbour=A["neighbour"], patches=meta["patches"],
             cell_zones={n: A[f"cz{i}"] for i, n in enumerate(meta["cellZones"])},
             face_zones={n: (A[f"fz{i}"], A[f"fzflip{i}"]) for i, n in enumerate(meta["faceZones"])},
             region_zones=(None if meta["regionZones"] is None
                           else {n: A[f"rz{i}"] for i, n in enumerate(meta["regionZones"])}),
             zones=build_zones(cfg), cell_zone=A["cell_zone"], leaves=meta["leaves"],
             checks=meta["checks"], leak_lines=A["leak_lines"] if meta["leakLines"] else None,
             _warnings=meta["warnings"])
    # the zones' STL search structures, as generate() left them (the Python search needs them)
    for z, spacing in zip(R["zones"], meta.get("zoneSearch", ())):
        if spacing is not None and hasattr(z["geom"], "s"):
            z["geom"].s.build_search(spacing)
    return R


def replay_warnings(saved, input_warnings, log):
    """log the WARNING lines of the meshing that made the saved mesh, but for those of the
    input (meshDict, STL, size), which this run gave again from the meshDict as it is now"""
    from .report import classify
    left = list(input_warnings)
    rest = []
    for w in saved:
        if w in left:
            left.remove(w)
        elif not classify(w)[0].startswith(("meshDict.", "stl.", "size.")):
            rest.append(w)
    if rest:
        log(f"--layers-only: {len(rest)} warning(s) of the run that made the mesh before the layers:")
        for w in rest:
            log(w)


def remove(case_dir, log=print):
    """remove the file of an earlier run (this run has no layers)"""
    p = path_of(case_dir)
    if os.path.isfile(p):
        os.remove(p)
        log(f"{FILE}: removed (left from an earlier run; this one has no addLayers)")
