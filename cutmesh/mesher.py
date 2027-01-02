"""cutmesh pipeline: STL interior -> octree -> cut cells (STL walls and rotating-zone
walls are both represented exactly by mesh faces) -> OpenFOAM polyMesh."""
import itertools
import json
import os
import re
import time
import numpy as np
from scipy.spatial import cKDTree

from .geometry import (Surface, Cylinder, Box, SurfaceZone, FeatureSet, read_surface,
                       cylinder_features, paused_gc, _core, LevelSet, unique, STLError,
                       Sphere, Cone, Polyline, RegionMode)
from .octree import Octree
from .cylbase import CylindricalBase
from .cutcell import CutContext, split_components
from .external import domain_solids
from .polymesh import write_polymesh
from .featclip import PlaneClip, clip_cell, clipped_face, make_alloc
from .config import (validate_config, check_names, upgrade_keys, read_json,  # noqa: F401
                     ConfigError, _is_comment)
from . import quality, __version__
from . import diagnose
from .collapse import collapse_skewed_faces


# how far off the STL, in cells, the walls may be that the removal of a cell failing only the tet
# decomposition leaves (#183)
TET_SLIVER_DENT = 0.05

# the angle in degrees up to which the wall faces of one cell are joined (mergeWallFaces): only those of
# flat walls, as joining those of a curved wall moves it off the STL (#180).  The layers join those of
# their own patches (layers.LAYER_WALL_ANGLE)
FLAT_WALL_ANGLE = 0.1

DEFAULTS = {
    "bufferLayers": 2,          # cells per level in refinement transitions
    "padding": 1,               # base cells around the STL bounding box
    "featureAngle": 30.0,
    "featureLevel": None,       # None -> max surface level
    "featureRefinement": {},    # level per feature line: {"solid": n, "solidA/solidB": n, "default": n}
    "snapTolerance": 0.3,       # snap vertices within this fraction of h onto surfaces
    "featureSnapTolerance": 0.5,  # snap vertices within this fraction of h onto feature edges
    "featureSnapMax": 0.5,      # experimental: up to this fraction where the octree cells stay valid
    "concaveSnapMax": 0.75,     # concave (re-entrant) feature edges: up to this fraction, where valid
    "mergeRatio": 0.25,         # merge cut cells smaller than this fraction of their hex
    "hangingSnap": "free",      # hanging nodes that cannot slide onto a surface: "free" projection or "constrained" (treated as on-surface)
    "fillThinGaps": 0,          # passes splitting cells with fluid inside but no fluid corner (Cartesian base; 0 = off, the default since v2.15.0)
    "checkLeaks": True,         # check the final mesh for fluid joined through a solid wall
    "strictInput": False,       # stop on open / non-manifold STL edges instead of warning
    "insidePoint": None,        # a point in the fluid of an STL not closed: the sides by a flood fill from it (v2.4.0)
    "volumeCheckTolerance": 0.05,  # warn when the mesh volume differs more from the STL's
    "minRegionVolume": 1e-3,    # remove fluid regions cut off from the rest below this volume fraction
    "fillThinWalls": 3,         # passes splitting cells with solid inside but no solid corner (Cartesian base; 0 = off)
    "thinCutCells": 2,          # passes splitting cut cells keeping < thinCutFraction fluid next to finer cells (Cartesian base; 0 = off)
    "thinCutFraction": 0.35,
    "mergeMaxNonOrtho": 65.0,   # [deg] a merge may not make a face more non-orthogonal than this
    "meshQuality": None,        # {maxNonOrtho, maxSkewness, relaxed: {...}, onViolation}: criteria of the case
    "decompose": None,          # {n, method, balanceRegions}: write processor0..n-1 (a decomposed case)
    "mergeWallFaces": True,     # join coplanar wall pieces of one cell into one face
    "featureCaps": "domain",    # bend the cut along convex feature edges: "domain", "zone", "both" or false
    "exactFeatureCut": True,    # cut the cells at convex feature edges by clipping with the STL planes (featclip)
    "surfaceRefinement": {},
    "refinementRegions": [],
    "distanceRefinement": [],   # [{patches, levels: [[distance, level], ...]}]: bands around patches
    "curvatureRefinement": [],  # [{patches, angle, maxLevel}]: curved surfaces to cells turning them <= angle (v2.4.0)
    "patchTypes": {},
    "patchNames": {},           # solid -> patch name (v2.3.0): renames solids, merges those given one name
    "patchGroups": {},          # patch name -> [group, ...] (v2.3.0): written in the boundary's inGroups
    "keepEmptyPatches": True,   # false: patches without faces are not written (v2.3.0; snappyHexMesh's way)
    "rotatingZones": [],
    "regions": [],              # named regions (solids, heaters): [{name, stl | cylinder | box, type}]
    "defaultRegion": "fluid",   # with regions: the cell zone of the cells outside them
    "defaultRegionType": "fluid",  # its type in constant/regionProperties: "fluid" or "solid"
    "writeRegionProperties": True,  # with regions: write constant/regionProperties (one cutmesh wrote is updated)
    "writeMRFProperties": True,
    "writeFormat": "binary",    # polyMesh points/faces/owner/neighbour: "binary" or "ascii"
    "openfoam": "com",          # sliding-mesh patches and dynamicMeshDict: "com" (ESI) or "org10"/"org11"/"org12"
    "writeDynamicMeshDict": True,   # with "ami" zones: constant/dynamicMeshDict (solid-body rotation)
    "amiExactRims": True,       # with "ami" zones: the interface follows the zone's rims (cells outside a rim cut in two)
}


class Timer:
    """T(name) ends a stage: logs and records its time (steps) and the peak resident memory
    during it (memory: (stage, bytes or None); cutmesh.memory: exact where the stage raised
    the peak of the process, else sampled every 0.05 s).  T.mark(part) inside a stage ends a
    part of it (the time since the stage began or the last mark; a part marked again adds
    up); the parts are logged under the stage line and recorded in parts as (stage, part,
    seconds), the time after the last mark as "other".  T.progress, if set, is called with the
    name of each stage that ended."""

    def __init__(self, log):
        from . import memory
        self.progress = None
        self.t0 = time.time(); self.t = self.t0; self.log = log; self.steps = []
        self.parts = []
        self.memory = []
        self._tm = self.t0
        self._pend = {}
        self._sampler = memory.Sampler()
        self._peak0 = memory.peak_bytes()           # the process peak when the stage began

    def stage_peak(self):
        """the peak resident memory since the stage began (bytes, None: unknown)"""
        from . import memory
        pk = memory.peak_bytes()
        if pk is not None and self._peak0 is not None and pk > self._peak0:
            return pk                               # this stage raised the peak of the process
        m = self._sampler.maximum()
        if m is None and pk is not None and self._peak0 is None:
            return pk
        return m

    def peak(self):
        """the peak resident memory of the process so far (bytes, None: unknown)"""
        from . import memory
        return memory.peak_bytes()

    def mark(self, part):
        now = time.time()
        self._pend[part] = self._pend.get(part, 0.0) + now - self._tm
        self._tm = now

    def __call__(self, name):
        from . import memory
        now = time.time()
        self.steps.append((name, now - self.t))
        pk = self.stage_peak()
        self.memory.append((name, pk))
        self._sampler.reset()
        self._peak0 = memory.peak_bytes()
        mem = "" if pk is None else f", peak {pk / 1024 ** 3:.2f} GB"
        self.log(f"[{now - self.t0:7.2f}s] {name} ({now - self.t:.2f}s{mem})")
        if self._pend:
            if now - self._tm > 0.005:
                self._pend["other"] = self._pend.get("other", 0.0) + now - self._tm
            for part, dt in self._pend.items():
                self.parts.append((name, part, dt))
                self.log(f"            {part}: {dt:.2f}s")
        self._pend = {}
        self.t = self._tm = now
        if self.progress is not None:
            self.progress(name)


def load_config(path):
    """the meshDict of a file, or of a dict with its folder as "_base" (cutmesh mesh --snappy)"""
    if isinstance(path, dict):
        cfg, dup = dict(path), []
        base = os.path.abspath(cfg.pop("_base"))
    else:
        with open(path, encoding="utf-8-sig") as f:      # editors on Windows may add a BOM
            try:
                cfg, dup = read_json(f)
            except json.JSONDecodeError as e:
                raise ConfigError(f"{path}: not valid JSON: {e}") from None
        if not isinstance(cfg, dict):
            raise ConfigError(f"{path}: a meshDict is a JSON object {{...}}, got {type(cfg).__name__}")
        base = os.path.dirname(os.path.abspath(path))
    cfg, dep = upgrade_keys(cfg)           # renamed / retired keys (config.DEPRECATED_KEYS)
    full = dict(DEFAULTS); full.update(cfg)
    full["_base"] = base
    full["_given"] = sorted(k for k in cfg if not k.startswith(("_", "//")))   # keys the meshDict sets
    full["_duplicates"] = dup              # keys given more than once (validate_config warns)
    if dep:
        full["_deprecated"] = dep
    return full


def _rel(cfg, p):
    return p if os.path.isabs(p) else os.path.join(cfg["_base"], p)


def _cgroup_memory(root="/sys/fs/cgroup", proc="/proc/self/cgroup"):
    """(limit, left) in bytes over this process's cgroup and its ancestors (cgroup v2 or v1,
    the process's own group from proc): the smallest limit, and the smallest of limit -
    usage (a parent filled by other processes leaves less than the child's own limit).
    None where there is no limit or it cannot be read."""
    def read(p):
        try:
            with open(p) as f:
                v = f.read().strip()
            return int(v) if v.isdigit() else None
        except OSError:
            return None
    try:
        with open(proc) as f:
            lines = f.read().splitlines()
    except OSError:
        lines = []
    groups = []                         # (directory of the hierarchy, path of the group)
    for s in lines:
        parts = s.split(":", 2)
        if len(parts) != 3:
            continue
        if parts[0] == "0" and parts[1] == "":
            groups.append(("", parts[2]))                                     # v2
        elif "memory" in parts[1].split(","):
            groups.append(("memory", parts[2]))                               # v1
    if not groups:
        groups = [("", "/"), ("memory", "/")]
    limit = left = None
    for sub, path in groups:
        lim, use = ("memory.max", "memory.current") if sub == "" else \
                   ("memory.limit_in_bytes", "memory.usage_in_bytes")
        parts = [q for q in path.split("/") if q]
        for k in range(len(parts), -1, -1):     # the group, then its ancestors up to the root
            d = os.path.join(root, sub, *parts[:k])
            v = read(os.path.join(d, lim))
            if v is None:
                continue
            limit = v if limit is None else min(limit, v)
            u = read(os.path.join(d, use))
            if u is not None:
                rest = max(v - u, 0)
                left = rest if left is None else min(left, rest)
    return limit, left


def _memory():
    """(total, available) memory in bytes of this machine, or of its container where that
    is smaller; None where it cannot be told"""
    total = avail = None
    try:
        total = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
    except (ValueError, OSError, AttributeError):
        pass
    try:
        with open("/proc/meminfo") as f:
            for s in f:
                if s.startswith("MemAvailable:"):
                    avail = int(s.split()[1]) * 1024
    except OSError:
        pass
    limit, left = _cgroup_memory()
    if limit is not None and limit < (total or float("inf")):
        total = limit
        avail = min(x for x in (avail, left, limit) if x is not None)
    elif left is not None:
        avail = min(avail, left) if avail is not None else left
    if total is None and os.name == "nt":
        try:
            import ctypes

            class MS(ctypes.Structure):
                _fields_ = [("dwLength", ctypes.c_ulong), ("dwMemoryLoad", ctypes.c_ulong),
                            ("ullTotalPhys", ctypes.c_ulonglong), ("ullAvailPhys", ctypes.c_ulonglong),
                            ("ullTotalPageFile", ctypes.c_ulonglong), ("ullAvailPageFile", ctypes.c_ulonglong),
                            ("ullTotalVirtual", ctypes.c_ulonglong), ("ullAvailVirtual", ctypes.c_ulonglong),
                            ("ullAvailExtendedVirtual", ctypes.c_ulonglong)]
            m = MS()
            m.dwLength = ctypes.sizeof(MS)
            if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(m)):
                total, avail = int(m.ullTotalPhys), int(m.ullAvailPhys)
        except (OSError, AttributeError):
            pass
    return total, avail


# memory per cell below what a mesh takes (about 1.5 to 2 GB per million cells, README)
_BYTES_PER_CELL = 1000.0
_MAX_CELLS = 1e10            # beyond any machine, whatever its memory


def _min_cells(cfg, dom, zones, regions, h0, region_level, n_axis=32, cartesian=True, tri_level=None):
    """a lower bound of the cell count the settings ask for: each STL region's area in cells
    of its level, and the fluid volume in cells of the finest volume level over it (base
    cells, the rotating zones' volumeLevel, the refinement regions), sampled on an n_axis^3
    lattice over the domain's bounding box (only the fluid is counted, overlaps once, half
    the sampled volume to keep below the true one).  Buffer layers, feature edges, gaps and
    the zones' surfaces are left out, so the mesh has more cells (1.3 to 30 x on the
    examples).  cartesian False (a cylindrical base, whose cells are not baseCellSize):
    only what is refined (levels above 0) counts.  tri_level: the level of each triangle
    (curvatureRefinement), instead of its region's."""
    t = dom.tris
    area = 0.5 * np.linalg.norm(np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0]), axis=1)
    if tri_level is not None:
        ok = tri_level > 0 if not cartesian else np.ones(len(t), bool)
        n = float(np.sum((area / (h0 / 2.0 ** tri_level) ** 2)[ok]))
    else:
        A = np.bincount(dom.region, weights=area, minlength=len(dom.names))
        lv_ok = region_level > 0 if not cartesian else np.ones(len(region_level), bool)
        n = float(np.sum((A / (h0 / 2.0 ** region_level) ** 2)[lv_ok]))
    lo, hi = dom.bbmin, dom.bbmax
    g = [lo[k] + (np.arange(n_axis) + 0.5) * (hi[k] - lo[k]) / n_axis for k in range(3)]
    X = np.stack(np.meshgrid(*g, indexing="ij"), -1).reshape(-1, 3)
    X = X[dom.inside(X)]
    if len(X):
        vols = [(z["geom"], int(z["volumeLevel"])) for z in zones] + list(regions)
        lev = np.zeros(len(X))
        owner = np.full(len(X), -1)                 # the region giving a point its level
        for k, (geom, lv) in enumerate(vols):
            if lv > 0:
                m = geom.inside(X) & (lv > lev)
                lev[m] = lv
                owner[m] = k
        dv = float(np.prod(hi - lo)) / n_axis ** 3
        cells = dv / (h0 / 2.0 ** lev) ** 3
        if cartesian:
            n += 0.5 * float(cells[owner < 0].sum())
        for k, (geom, lv) in enumerate(vols):
            if (owner == k).any():
                # a region smaller than a lattice cell would get the whole cell: at most its
                # own volume counts
                n += 0.5 * min(float(cells[owner == k].sum()), _volume(geom) / (h0 / 2.0 ** lv) ** 3)
    return n


def _volume(geom):
    """the volume of a refinement region or rotating zone (a Cylinder or a closed STL)"""
    if isinstance(geom, RegionMode):
        # outside a shape or near its surface: not bounded by the shape's volume
        return _volume(geom.g) if geom.mode == "inside" else np.inf
    if isinstance(geom, Cylinder):
        return np.pi * geom.R ** 2 * geom.H
    if isinstance(geom, (Box, Sphere, Cone, Polyline)):
        return geom.volume
    t = geom.s.tris
    return abs(float(np.einsum("ij,ij->i", t[:, 0], np.cross(t[:, 1], t[:, 2])).sum()) / 6)


def _check_size(n, log, memory=None):
    """stop before meshing when the settings ask for more cells than this machine can hold
    (n: _min_cells); warn when they may not fit in the free memory"""
    total, avail = memory if memory is not None else _memory()
    need = n * _BYTES_PER_CELL
    gb = lambda b: f"{b / 2 ** 30:.3g} GB"
    hint = " Lower the refinement levels or use a larger baseCellSize."
    if n > _MAX_CELLS or (total and need > total):
        raise ConfigError(f"the settings ask for at least {n:.3g} cells, about {gb(need)} of memory or more"
                          + (f"; this machine has {gb(total)}." if total else ".") + hint)
    if avail is not None and need > avail:            # (0 left is known: no memory free)
        log(f"WARNING: the settings ask for at least {n:.3g} cells, about {gb(need)} of memory or more;"
            f" {gb(avail)} is free now." + hint)


def refinement_regions(cfg, log=None):
    """[(shape, level)] of refinementRegions: each shape of an entry (box, cylinder, sphere,
    cone, line, stl) with its level, taken inside it, outside it or within a distance of its
    surface (mode, v2.3.0)"""
    out = []
    for i, r in enumerate(cfg["refinementRegions"]):
        shapes = []
        if "cylinder" in r:
            c = r["cylinder"]
            shapes.append(Cylinder(c["point1"], c["point2"], c["radius"]))
        if "box" in r:
            shapes.append(Box(r["box"]["min"], r["box"]["max"]))
        if "sphere" in r:
            shapes.append(Sphere(r["sphere"]["centre"], r["sphere"]["radius"]))
        if "cone" in r:
            c = r["cone"]
            shapes.append(Cone(c["point1"], c["point2"], c["radius1"], c["radius2"],
                               c.get("innerRadius1", 0.0), c.get("innerRadius2", 0.0)))
        if "line" in r:
            shapes.append(Polyline(r["line"]["points"], r["line"]["radius"]))
        if "stl" in r:
            shapes.append(SurfaceZone(Surface(read_surface(_rel(cfg, r["stl"])), log=log,
                                              what=f"refinementRegions[{i}] STL")))
        mode = r.get("mode", "inside")
        for g in shapes:
            if mode != "inside" or isinstance(g, SurfaceZone):
                g = RegionMode(g, mode, r.get("distance", 0.0))
            out.append((g, int(r["level"])))
    return out


def build_zones(cfg, log=None):
    zones = []
    for z in cfg["rotatingZones"]:
        if "cylinder" in z:
            c = z["cylinder"]
            g = Cylinder(c["point1"], c["point2"], c["radius"])
            origin = c.get("origin", c["point1"])
            axis = (np.asarray(c["point2"], float) - np.asarray(c["point1"], float))
            axis = axis / np.linalg.norm(axis)
        else:
            s = Surface(read_surface(_rel(cfg, z["stl"])), log=log, what=f"rotating zone {z['name']!r} STL")
            g = SurfaceZone(s)
            origin = z.get("origin", [0, 0, 0])
            axis = z.get("axis", [0, 0, 1])
        zones.append(dict(name=z["name"], geom=g, surfaceLevel=z.get("surfaceLevel", 0),
                          volumeLevel=z.get("volumeLevel", 0), origin=np.asarray(origin, float),
                          axis=np.asarray(axis, float), omega=z.get("omega", 0.0),
                          nonRotatingPatches=z.get("nonRotatingPatches", []),
                          wallProximity=z.get("wallProximity"),
                          conforming=bool(z.get("conforming", True)),
                          ami=bool(z.get("ami", False)), kind="rotating"))
    for r in cfg.get("regions", []):
        # named regions (v1.3.0): static zones whose surface the mesh conforms to
        if "cylinder" in r:
            c = r["cylinder"]
            g = Cylinder(c["point1"], c["point2"], c["radius"])
        elif "box" in r:
            from .external import _box
            V, F, _ = _box(np.asarray(r["box"]["min"], float), np.asarray(r["box"]["max"], float))
            g = SurfaceZone(Surface([(r["name"], V[F])], log=log, what=f"region {r['name']!r} box"))
        else:
            g = SurfaceZone(Surface(read_surface(_rel(cfg, r["stl"])), log=log, what=f"region {r['name']!r} STL"))
        zones.append(dict(name=r["name"], geom=g, surfaceLevel=r.get("surfaceLevel", 0),
                          volumeLevel=r.get("volumeLevel", 0), origin=np.zeros(3), axis=np.array([0, 0, 1.0]),
                          omega=0.0, nonRotatingPatches=[], wallProximity=None, conforming=True, ami=False,
                          kind="region", rtype=r.get("type", "solid")))
    return zones


def check_zone_overlap(zones, spacing):
    """ConfigError when two rotating zones overlap (one's surface passes through the
    other's inside, one contains the other, or they coincide).  Surfaces that only
    touch are allowed.  spacing: distance of the surface samples tested."""
    probs = []
    for i, a in enumerate(zones):
        for b in zones[i + 1:]:
            tol = 1e-6 * max(a["geom"].L, b["geom"].L)
            for x, y in ((a, b), (b, a)):
                p, _ = x["geom"].samples(spacing)
                # also points inside x (a coarse grid over its box, off its surface):
                # zones with the same surface have every surface sample on the other's
                # surface, but share their inside
                lo, hi = p.min(0), p.max(0)
                g = np.linspace(0.0, 1.0, 12)[1:-1]
                G = lo + (hi - lo) * np.stack(np.meshgrid(g, g, g, indexing="ij"), -1).reshape(-1, 3)
                G = G[x["geom"].inside(G)]
                if len(G):
                    _, dx, _ = x["geom"].closest(G)
                    G = G[dx > tol]
                p = np.concatenate([p, G])
                p = p[y["geom"].inside(p)]
                if len(p):
                    _, d, _ = y["geom"].closest(p)
                    p = p[d > tol]
                if len(p):
                    q = p[0]
                    kinds = {x.get("kind", "rotating"), y.get("kind", "rotating")}
                    what = ("regions" if kinds == {"region"} else "rotating zones" if kinds == {"rotating"}
                            else "rotating zone and region")
                    probs.append(f"{what} {x['name']!r} and {y['name']!r} overlap"
                                 f" (e.g. at ({q[0]:.6g} {q[1]:.6g} {q[2]:.6g}))"
                                 + (" - a rotating zone must lie in the default region (defaultRegion),"
                                    " outside the regions" if len(kinds) == 2 else ""))
                    break
    if probs:
        raise ConfigError("meshDict: " + "; ".join(probs) + " - rotating zones and regions must not overlap")


def _leaf_at_rim(pc, faces, pts):
    """PlaneClip.at_rim of a cell, within the reach of select_clip_cells"""
    P = pts[sorted(set(int(v) for _, p in faces for v in p))]
    return pc.at_rim(P, 1.5 * float(np.linalg.norm(P - P.mean(0), axis=1).max()))


def _has_depth(pos, comp, walls, depth):
    """a vertex of the piece comp ([(face id, polygon)]; walls: the ids of the faces on the
    walls) is farther than depth from the plane of one of its wall faces"""
    X = np.array([pos[v] for v in sorted(set(v for _, p in comp for v in p))])
    for fid, p in comp:
        if fid in walls:
            Q = np.array([pos[v] for v in p])
            n = _newell(Q)
            if np.abs((X - Q.mean(0)) @ n).max() > depth * np.linalg.norm(n):
                return True
    return False


def _newell(P):
    return np.cross(P, np.roll(P, -1, 0)).sum(0)


def make_chord_hook(feat):
    """Face refinement: where a sharp feature pierces a face that the level set
    splits, return the piercing point so the face's cut chord bends through it.
    Only convex corners of the kept (phi < 0) side: bending the chord into the kept
    side would make the cell non-convex."""
    if feat is None or feat._kd is None:
        return None
    if getattr(feat, "_rs", None) is not None:
        def chord_rs(ctx, poly, a, b):
            pos, phi = ctx.pos, ctx.phi
            x = feat._rs.pierce([pos[v] for v in poly], pos[a], pos[b],
                                [pos[v] for v in poly if phi[v] < 0])
            return None if x is None else list(x)
        chord_rs.feat = feat                 # the Rust cut kernel pierces itself
        return chord_rs

    def chord(ctx, poly, a, b):
        pos = ctx.pos
        V = np.array([pos[v] for v in poly])
        A = np.array(pos[a]); B = np.array(pos[b])
        mid = 0.5 * (A + B)
        diam = float(np.ptp(V, 0).max())
        idx = feat._kd.query_ball_point(mid, diam + feat._half)
        if not idx:
            return None
        n = _newell(V)
        nn = np.linalg.norm(n)
        if nn == 0:
            return None
        n /= nn
        c0 = V.mean(0)
        S = feat.seg[idx]
        sA = (S[:, 0] - c0) @ n
        sB = (S[:, 1] - c0) @ n
        ok = (sA * sB <= 0) & (sA != sB)
        if not ok.any():
            return None
        t = sA[ok] / (sA[ok] - sB[ok])
        X0 = S[ok, 0] + t[:, None] * (S[ok, 1] - S[ok, 0])
        X = X0 - ((X0 - c0) @ n)[:, None] * n
        E = np.roll(V, -1, 0) - V
        side = np.einsum("kj,j->k", np.cross(E[None], X[:, None] - V[None]).reshape(-1, 3), n).reshape(len(X), -1)
        inside = (side >= -1e-9 * diam * diam).all(1)
        u = B - A
        L = float(np.linalg.norm(u))
        if L == 0:
            return None
        dl = np.linalg.norm(np.cross(X - A, u), axis=1) / L
        good = inside & (dl > 1e-3 * diam) & (dl < L)
        if not good.any():
            return None
        X, X0 = X[good], X0[good]
        # side of the chord: the kept vertices on one side, a convex corner on the other
        neg = [k for k, v in enumerate(poly) if ctx.phi[v] < 0]
        sn = np.cross(u, V[neg] - A) @ n
        sx = np.cross(u, X - A) @ n
        good = sx * sn.mean() < 0
        X, X0 = X[good], X0[good]
        # a chord end on a feature: the feature passes the face there, and seems to pierce
        # the mean plane of a warped face beside that end (halfway between the two is on that
        # feature; between two features it is half their distance off both)
        for Q in (A, B):
            if len(X) and feat.closest(Q[None])[1][0] < 1e-6 * diam:
                good = feat.closest(0.5 * (Q + X0))[1] >= 0.2 * np.linalg.norm(X0 - Q, axis=1)
                X, X0 = X[good], X0[good]
        if not len(X):
            return None
        return X[np.argmin(np.linalg.norm(X - mid, axis=1))].tolist()

    return chord


def make_pinch_hook(dom, ccv, h_of_vertex):
    """A face cut by a straight chord a-b next to a concave edge: a surface vertex of the
    kept part beyond the chord (the tip of the wedge of solid, a vertex on the edge)
    with solid between it and the chord.  The chord bends through it: the kept part of
    the face splits in two there (the cell splits along the edge, cutcell.cut)."""
    def hook(ctx, poly, a, b, cand):
        pos = ctx.pos
        A = np.array(pos[a]); B = np.array(pos[b])
        V = np.array([pos[v] for v in poly])
        n = _newell(V - V.mean(0))
        nn = np.linalg.norm(n)
        u = B - A
        L = np.linalg.norm(u)
        if nn == 0 or L == 0:
            return None
        n /= nn
        side = np.cross(u, n)                   # in the face plane, normal to the chord
        neg = [pos[v] for v in poly if ctx.phi[v] < 0]
        if not neg:
            return None
        sk = np.sign(np.dot(np.mean(neg, 0) - A, side))   # the kept side
        X = np.array([pos[v] for v in cand])
        dist = sk * (X - A) @ side / L
        h = float(min(h_of_vertex(a), h_of_vertex(b)))
        ok = dist > 0.02 * h
        if not ok.any():
            return None
        # beyond the chord, within the face span along it
        t = (X - A) @ u / (L * L)
        ok &= (t > 0) & (t < 1)
        if not ok.any():
            return None
        k = np.nonzero(ok)[0]
        # on (or next to) a concave edge
        _, de = ccv.closest(X[k])
        k = k[de < 0.25 * h]
        k = k[np.argsort(-dist[k])]
        for j in k[:2].tolist():
            T = X[j]
            # solid between the chord and the vertex, fluid beyond the vertex
            q = np.array([(A + B + T) / 3, T + 0.1 * (T - 0.5 * (A + B))])
            sd = dom.sdf(q)
            if sd[0] > 0.01 * h and sd[1] < 0:
                return cand[j]
        return None
    return hook


def _split_on_features(ctx, loop, feat, h, tol=0.05, reach=0.75, depth=4):
    """Split a cap loop along the feature edges through the cell: from loop vertex to
    loop vertex on the feature (entry/exit points), or spokes to a feature corner inside
    the cell.  Curved features are followed by recursive midpoint projection.
    Returns the list of polygons or None."""
    m = len(loop)
    pos = ctx.pos
    P = np.array([pos[v] for v in loop])
    _, dv = feat.closest(P)
    F = [k for k, v in enumerate(loop) if v in ctx.onfeat or dv[k] < 1e-6 * h]
    if len(F) < 2:
        return None
    amin = 1e-3 * h * h

    def path(A, B, lev=0):
        """points strictly between A and B along the feature, or None"""
        M = 0.5 * (A + B)
        cp, d = feat.closest(M[None])
        if d[0] < tol * h:
            return []
        if lev >= depth or d[0] > 0.5 * np.linalg.norm(B - A):
            return None
        l = path(A, cp[0], lev + 1)
        r = path(cp[0], B, lev + 1) if l is not None else None
        if r is None:
            return None
        return l + [cp[0]] + r

    def area_ok(polys):
        """non-degenerate pieces that fold convexly (outward normals, kept side inside)"""
        N, Cc = [], []
        for Q in polys:
            Q = np.asarray(Q)
            nq = _newell(Q - Q.mean(0))
            if len(Q) < 3 or np.linalg.norm(nq) < 2 * amin:
                return False
            N.append(nq / np.linalg.norm(nq)); Cc.append(Q.mean(0))
        for i in range(len(polys)):
            for j in range(len(polys)):
                if i != j and np.dot(Cc[j] - Cc[i], N[i]) > 1e-3 * h:
                    return False
        return True

    def follows(ids):
        """the loop runs along the feature from the first to the last of these vertices"""
        if not all(v in along for v in ids):
            return False
        Q = np.array([lpos[v] for v in ids])
        return bool((feat.closest(0.5 * (Q[1:] + Q[:-1]))[1] < tol * h).all())

    def add(X):
        vid = len(pos)
        pos.append(list(X)); ctx.phi.append(0.0)
        ctx.new_vertices.append(vid); ctx.new_parents.append((-1, -1))
        ctx.onfeat.add(vid)
        return vid

    # feature corner inside the cell: spokes from the corner to the entry points
    if len(F) >= 3 and len(feat.corners):
        dc = np.linalg.norm(feat.corners - P.mean(0), axis=1)
        j = int(np.argmin(dc))
        X = feat.corners[j]
        if dc[j] < reach * h and np.min(np.linalg.norm(P - X, axis=1)) > 1e-6 * h:
            spk, sp = [], {}
            for k in F:
                t = path(P[k], X)
                if t is not None:
                    spk.append(k); sp[k] = t
            if len(spk) >= 2:
                sect = []
                for i in range(len(spk)):
                    s0, s1 = spk[i], spk[(i + 1) % len(spk)]
                    q = [(s0 + k) % m for k in range(((s1 - s0) % m or m) + 1)]
                    sect.append((q, sp[s1], sp[s0]))
                geo = [[P[k] for k in q] + t1 + [X] + t0[::-1] for q, t1, t0 in sect]
                if area_ok(geo):
                    vx = add(X)
                    ids = {k: [add(x) for x in sp[k]] for k in spk}
                    return [[loop[k] for k in q] + ids[s1] + [vx] + ids[s0][::-1]
                            for (q, _, _), s0, s1 in zip(sect, spk, spk[1:] + spk[:1])]
    # entry point -> exit point along the feature; accept non-crossing splits
    polys = [list(loop)]
    used = 0
    lpos = {v: P[k] for k, v in enumerate(loop)}
    along = set(loop[k] for k in F)
    for a_ in range(len(F)):
        for b_ in range(a_ + 1, len(F)):
            vi, vj = loop[F[a_]], loop[F[b_]]
            for pi, q in enumerate(polys):
                if vi not in q or vj not in q:
                    continue
                i, j = sorted((q.index(vi), q.index(vj)))
                if j - i == 1 or (i == 0 and j == len(q) - 1):
                    break
                if follows(q[i:j + 1]) or follows(q[j:] + q[:i + 1]):
                    break        # (a piece between a curved edge and its chord is no wall)
                t = path(lpos[vi], lpos[vj])
                if t is None:
                    break
                g = lambda ids: [lpos[v] if v in lpos else np.asarray(pos[v]) for v in ids]
                g1 = g(q[i:j + 1]) + t[::-1]
                g2 = g(q[j:] + q[:i + 1]) + t
                if area_ok([g1, g2]):
                    tid = [add(x) for x in t]
                    polys[pi:pi + 1] = [q[i:j + 1] + tid[::-1], q[j:] + q[:i + 1] + tid]
                    used += 1
                break
    if not used:
        return None
    return polys


def make_feature_hook(feat, h_of_cell, min_bend=0.03, reach=0.75):
    """Cap refinement: split the cap along the sharp feature edges running through the
    cut cell (entry/exit points come from the face chords).  Otherwise, if a feature
    runs through the cell, insert the feature point into the cap and fan-triangulate,
    so the corner is not chamfered."""
    if feat is None or feat._kd is None:
        return None
    state = {"cell": 0, "n": 0, "split": 0}

    def hook(ctx, loop):
        if len(loop) < 3:
            return [loop]
        h = h_of_cell[state["cell"]]
        if state.get("forbid"):
            return [loop]
        if getattr(feat, "_rs", None) is not None:
            # the same hook in Rust (fhook.rs): the same polygons and new points
            polys, newp, newf, did, fan = _core.feature_hook(
                feat._rs, np.ascontiguousarray(feat.corners, float).reshape(-1, 3), [int(v) for v in loop],
                np.array([ctx.pos[v] for v in loop], float).reshape(-1, 3), [v in ctx.onfeat for v in loop],
                len(ctx.pos), float(h), float(reach), float(min_bend))
            for x in newp:
                vid = len(ctx.pos)
                ctx.pos.append(list(x)); ctx.phi.append(0.0)
                ctx.new_vertices.append(vid); ctx.new_parents.append((-1, -1))
            for v in newf:
                ctx.onfeat.add(v)
            state["n"] += int(fan)
            if did:
                state["did"] = True
            return polys
        sp = _split_on_features(ctx, loop, feat, h)
        if sp is not None:
            state["did"] = True
            return sp
        P = np.array([ctx.pos[v] for v in loop])
        c = P.mean(0)
        fp, d = feat.closest(c[None])
        fp = fp[0]
        if d[0] > reach * h:
            return [loop]
        # plane of the cap (Newell normal)
        nrm = np.cross(P - c, np.roll(P, -1, 0) - c).sum(0)
        nn = np.linalg.norm(nrm)
        if nn == 0:
            return [loop]
        bend = np.dot(fp - c, nrm / nn)     # > 0: feature bulges out of the kept cell
        if bend < min_bend * h:
            return [loop]                    # flat, or concave corner (keep cell convex)
        # the fan must stay consistently oriented
        tri_n = np.cross(P - fp, np.roll(P, -1, 0) - fp)
        # every fan triangle must keep the orientation and a non-negligible area
        if np.any(tri_n @ (nrm / nn) <= 0.1 * nn / len(loop)):
            return [loop]
        vid = len(ctx.pos)
        ctx.pos.append(fp.tolist()); ctx.phi.append(0.0)
        ctx.new_vertices.append(vid); ctx.new_parents.append((-1, -1))
        state["n"] += 1
        state["did"] = True
        m = len(loop)
        return [[loop[i], loop[(i + 1) % m], vid] for i in range(m)]

    hook.feat, hook.reach = feat, reach      # for the Rust cut kernel's quick test
    hook.min_bend = min_bend                 # and its own copy of the hook (fhook.rs)
    return hook, state


def _leaf_bad(P, leaves, fptr, fverts, cptr, csize, flat_at=None, flat_angle=2.0):
    """octree leaves (with moved vertices) where some face does not clearly see the
    cell centre - non-convex or inverted.  flat_at: vertices (mask) that must also keep
    a face corner (not pushed straight, at flat_angle degrees or less)"""
    return _core.leaf_bad(np.ascontiguousarray(P, float), np.asarray(leaves, np.int64),
                          np.asarray(fptr, np.int64), np.asarray(fverts, np.int64),
                          np.asarray(cptr, np.int64), np.ascontiguousarray(csize, float),
                          None if flat_at is None else np.ascontiguousarray(flat_at, bool),
                          float(np.sin(np.radians(flat_angle))))


def _leaf_bad_py(P, leaves, fptr, fverts, cptr, csize, flat_at=None, flat_angle=2.0):
    """_leaf_bad in NumPy (the reference of the tests)"""
    occs = np.concatenate([np.arange(cptr[c], cptr[c + 1]) for c in leaves.tolist()])
    lens = cptr[leaves + 1] - cptr[leaves]
    owner_ = np.repeat(np.arange(len(leaves)), lens)
    nn_ = fptr[occs + 1] - fptr[occs]
    off = np.repeat(fptr[occs] - np.concatenate([[0], np.cumsum(nn_)[:-1]]), nn_)
    ffl = quality.FlatFaces((nn_, fverts[np.arange(int(nn_.sum())) + off]))
    cf_, sf_ = quality.face_geometry(P, ffl)
    est = np.zeros((len(leaves), 3)); np.add.at(est, owner_, cf_); est /= lens[:, None]
    pv = np.einsum("ij,ij->i", sf_, cf_ - est[owner_])
    vv = np.bincount(owner_, pv, len(leaves))
    cc = np.zeros((len(leaves), 3)); np.add.at(cc, owner_, pv[:, None] * (0.75 * cf_ + 0.25 * est[owner_]))
    cc /= np.where(np.abs(vv) > 0, vv, 1.0)[:, None]
    sp = np.einsum("ij,ij->i", sf_, cf_ - cc[owner_])
    hl = csize[leaves][owner_]
    af = np.linalg.norm(sf_, axis=1)
    badf = (sp < 0.05 * af * hl) | (af < 0.05 * hl * hl)    # collapsed edges give empty faces
    if flat_at is not None:
        # a face corner pushed straight (or past it): the corner vertex no longer bounds
        # the face and the cut breaks the cell (hanging vertices are straight by nature)
        prv = np.empty_like(ffl.nxt); prv[ffl.nxt] = np.arange(len(ffl.nxt))
        Q = P[ffl.v]; e_in = Q - P[ffl.v[prv]]; e_out = P[ffl.v[ffl.nxt]] - Q
        nh = sf_[ffl.fid] / np.maximum(af[ffl.fid], 1e-300)[:, None]
        s_ = np.einsum("ij,ij->i", np.cross(e_in, e_out), nh)
        lin = np.linalg.norm(e_in, axis=1) * np.linalg.norm(e_out, axis=1)
        flat = (s_ < np.sin(np.radians(flat_angle)) * lin) & flat_at[ffl.v]
        badf |= np.bincount(ffl.fid, flat.astype(int), len(af)) > 0
    return (np.bincount(owner_, badf.astype(int), len(leaves)) > 0) | (vv <= 0)


def _wall_skewness(P, faces, cf, sf, cc, limit=None):
    """checkMesh's skewness of each face (vertex lists faces, centres cf, area vectors sf)
    taken as a boundary face of the cell with centre cc (one per face, or one for all):
    the distance of the face centre from the face normal through cc, divided by the
    extent of the face that way (at least 0.4 x the distance of cc from the face plane).
    limit: faces whose bound (that distance / 0.4 x the plane distance) is at most this
    get the bound instead of the exact value (enough to compare with limit)"""
    cf = np.asarray(cf, float); sf = np.asarray(sf, float)
    cpf = cf - np.asarray(cc, float)
    n = sf / np.maximum(np.linalg.norm(sf, axis=1), 1e-300)[:, None]
    d = n * np.einsum("ij,ij->i", n, cpf)[:, None]
    sv = cpf - (np.einsum("ij,ij->i", sf, cpf) / (np.einsum("ij,ij->i", sf, d) + 1e-300))[:, None] * d
    msv = np.linalg.norm(sv, axis=1)
    fd = 0.4 * np.linalg.norm(d, axis=1)
    sk = msv / (fd + 1e-300)
    for i in (range(len(faces)) if limit is None else np.flatnonzero(sk > limit).tolist()):
        svh = sv[i] / (msv[i] + 1e-300)
        sk[i] = msv[i] / (max(fd[i], float(np.abs((P[faces[i][1]] - cf[i]) @ svh).max())) + 1e-300)
    return sk


def _tets_ok(P, faces, cf, cc, vmin, use_rs=True):
    """every (face centre, edge, cell centre) tet has a volume above vmin"""
    if use_rs and len(faces):
        return _core.tets_ok(P, [p for _, p in faces], np.ascontiguousarray(cf, float),
                             np.asarray(cc, float).tolist(), float(vmin))
    for (_, p), c in zip(faces, cf):
        Q = P[p]
        t = np.cross(np.roll(Q, -1, 0) - Q, c - Q) @ (c - cc) / 6.0
        if np.any(t <= vmin):
            return False
    return True


def _merged_face_ok(P, loop, parts, nrms, cmin, flat_tol):
    """the joined face keeps the geometry of its parts: every part normal is within the
    angle acos(cmin) of the joined normal (the pairwise test is transitive across a curved
    wall), all part vertices lie within flat_tol * sqrt(area) of its plane, and the fan
    triangles from both the vertex mean and the area-weighted centre are positive (a
    U-shaped loop has its centre in the notch)"""
    Q = P[loop]
    c0 = Q.mean(0)
    tri = np.cross(Q - c0, np.roll(Q, -1, 0) - c0)
    S = 0.5 * tri.sum(0)
    a = float(np.linalg.norm(S))
    if a <= 0:
        return False
    n = S / a
    if any(float(np.dot(m, n)) <= cmin for m in nrms):
        return False
    vs = np.unique(np.concatenate([np.asarray(q, np.int64) for q in parts]))
    if np.abs((P[vs] - c0) @ n).max() > flat_tol * np.sqrt(a):
        return False
    at = tri @ n
    if np.any(at <= 1e-9 * a):
        return False
    cf = ((at[:, None]) * (Q + np.roll(Q, -1, 0) + c0)).sum(0) / (3.0 * at.sum())
    at = np.cross(Q - cf, np.roll(Q, -1, 0) - cf) @ n
    return bool(np.all(at > 1e-9 * a))


def _join_cell_faces(P, polys, cmin, cpart, flat_tol):
    """merge_coplanar_wall_faces for the boundary faces of one cell in one patch:
    (faces, number of faces joined away)"""
    joined = 0
    nrm = []
    for q in polys:
        Q = P[q]
        s = np.cross(Q - Q.mean(0), np.roll(Q, -1, 0) - Q.mean(0)).sum(0)
        nrm.append(s / max(np.linalg.norm(s), 1e-300))
    par = list(range(len(polys)))

    def fnd(i):
        while par[i] != i:
            par[i] = par[par[i]]; i = par[i]
        return i
    emap = {}
    for i, q in enumerate(polys):
        for k in range(len(q)):
            emap[(q[k], q[(k + 1) % len(q)])] = i
    for (a, b), i in emap.items():
        j = emap.get((b, a))
        if j is not None and j != i and float(np.dot(nrm[i], nrm[j])) > cmin:
            par[fnd(i)] = fnd(j)
    groups = {}
    for i in range(len(polys)):
        groups.setdefault(fnd(i), []).append(i)
    res = []
    for ids in groups.values():
        if len(ids) == 1:
            res.append(polys[ids[0]]); continue
        de = {}
        for i in ids:
            q = polys[i]
            for k in range(len(q)):
                e = (q[k], q[(k + 1) % len(q)])
                de[e] = de.get(e, 0) + 1
        segs = [e for e in de if (e[1], e[0]) not in de]
        nxt = {}
        ok = True
        for a, b in segs:
            if a in nxt:
                ok = False; break
            nxt[a] = b
        loop = []
        a = a0 = None
        if ok and segs:
            a0 = segs[0][0]; a = a0
            for _ in range(len(segs) + 1):
                loop.append(a); a = nxt.get(a)
                if a is None or a == a0:
                    break
        if (ok and a0 is not None and a == a0 and len(loop) == len(segs) and len(loop) >= 3
                and _merged_face_ok(P, loop, [polys[i] for i in ids], [nrm[i] for i in ids],
                                    cpart, flat_tol)):
            res.append(loop); joined += len(ids) - 1
        else:
            res.extend(polys[i] for i in ids)
    return res, joined


def drop_degenerate_faces(P, nn, vv, owner, neighbour, patches, tol, chunk=1 << 20):
    """Faces folded onto a point or a line (their area nil against their size) go: the cells
    stay closed.  Their vertices next to each other and within tol of each other become one,
    in every face (an edge of nil length of the face gone is no edge of another face either).
    Returns (nn, vv, owner, neighbour, patches, number of faces dropped, number of vertices
    joined).  In chunks of faces (memory: the mesh's largest arrays)."""
    nn = np.asarray(nn, np.int64)
    vv = np.asarray(vv, np.int64)
    nF = len(nn)
    if not nF:
        return nn, vv, owner, neighbour, patches, 0, 0
    st = np.concatenate([[0], np.cumsum(nn)])

    def faces(f0, f1):
        """the vertex range of faces f0:f1, each vertex's face and next vertex (local)"""
        a, b = st[f0], st[f1]
        n_ = nn[f0:f1]
        fid = np.repeat(np.arange(f1 - f0), n_)
        nxt = np.arange(b - a) + 1
        e = st[f0 + 1:f1 + 1] - a
        nxt[e - 1] = e - n_
        return a, b, fid, nxt

    good = np.ones(nF, bool)
    pairs = []
    for f0 in range(0, nF, chunk):
        f1 = min(f0 + chunk, nF)
        a, b, fid, nxt = faces(f0, f1)
        v = vv[a:b]
        # the area vector (Newell's sum) against the face's size
        X = P[v] - P[v[st[f0:f1] - a]][fid]
        S = np.add.reduceat(np.cross(X, X[nxt]), st[f0:f1] - a)
        ext = np.maximum.reduceat(np.abs(X).max(1), st[f0:f1] - a)
        g = np.linalg.norm(S, axis=1) > 1e-12 * ext * ext
        good[f0:f1] = g
        if not g.all():
            c = ~g[fid] & (np.abs(P[v] - P[v[nxt]]).max(1) <= tol) & (v != v[nxt])
            if c.any():
                pairs.append(np.stack([v[c], v[nxt][c]], 1))
    if good.all():
        return nn, vv, owner, neighbour, patches, 0, 0
    nw = 0
    w = vv
    if pairs:
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import connected_components
        e = np.concatenate(pairs)
        ids, inv = np.unique(e.ravel(), return_inverse=True)
        inv = inv.reshape(-1, 2)
        ncomp, lab = connected_components(coo_matrix((np.ones(len(e)), (inv[:, 0], inv[:, 1])),
                                                     shape=(len(ids), len(ids))), directed=False)
        rep = np.full(ncomp, np.iinfo(np.int64).max)
        np.minimum.at(rep, lab, ids)
        m = np.arange(int(vv.max()) + 1)
        m[ids] = rep[lab]
        w = m[vv]
        nw = len(ids) - ncomp
    keep = np.ones(len(vv), bool)
    cnt = nn.copy()
    if nw:
        # faces with a joined vertex lose its copies next to it
        for f0 in range(0, nF, chunk):
            f1 = min(f0 + chunk, nF)
            a, b, fid, nxt = faces(f0, f1)
            k = w[a:b] != w[a:b][nxt]
            keep[a:b] = k
            cnt[f0:f1] = np.bincount(fid[k], minlength=f1 - f0)
        good &= cnt >= 3
    vv2 = w[keep & np.repeat(good, nn)]
    nn2 = cnt[good]
    # a face folded onto a line a - m - b leaves the edge a - b of another face of the cell
    # beside the edges a - m and m - b of the others: the faces close the cell, but its
    # edges do not pair up (#118).  The points on the line go into every face with such an
    # edge (they lie on it)
    lines = []
    for f in np.flatnonzero(~good).tolist():
        c = list(dict.fromkeys(w[st[f]:st[f + 1]].tolist()))
        if len(c) >= 3:
            X = P[c]
            i = int(np.argmax(np.linalg.norm(X - X[0], axis=1)))
            d = X[i] - X[0]
            off = np.linalg.norm(np.cross(X - X[0], d), axis=1) / max(float(d @ d), 1e-300)
            if off.max() > 1e-6:
                continue                      # not on one line (a face folded over itself)
            lines.append([c[k] for k in np.argsort((X - X[0]) @ d, kind="stable").tolist()])
    if lines:
        nn2, vv2 = _insert_on_lines(nn2, vv2, lines)
    nI = len(neighbour)
    patches2, start = [], int(good[:nI].sum())
    for p in patches:                                # (the patches follow each other)
        n = int(good[p["startFace"]:p["startFace"] + p["nFaces"]].sum())
        patches2.append(dict(p, startFace=start, nFaces=n))
        start += n
    return (nn2, vv2, np.asarray(owner)[good], np.asarray(neighbour)[good[:nI]], patches2,
            int((~good).sum()), nw)


def _insert_on_lines(nn, vv, lines):
    """lines: chains of points in order along a line.  Every face edge between two points of
    a chain that are not next to each other in it gets the points between them (in the
    edge's direction).  Returns (nn, vv)."""
    seg = {}
    for c in lines:
        for i in range(len(c)):
            for j in range(i + 2, len(c)):
                seg[(c[i], c[j])] = c[i + 1:j]
                seg[(c[j], c[i])] = c[i + 1:j][::-1]
    if not seg:
        return nn, vv
    pts = np.unique(np.array(list(seg.keys()), np.int64))
    st = np.concatenate([[0], np.cumsum(nn)])
    fid = np.repeat(np.arange(len(nn)), nn)
    nxt = np.arange(len(vv)) + 1
    nxt[st[1:] - 1] = st[:-1]
    cand = np.flatnonzero(np.isin(vv, pts) & np.isin(vv[nxt], pts))
    hit = [k for k in cand.tolist() if (int(vv[k]), int(vv[nxt[k]])) in seg]
    if not hit:
        return nn, vv
    nn = nn.copy()
    ins_at, ins_v = [], []
    for k in hit:
        mid = seg[(int(vv[k]), int(vv[nxt[k]]))]
        ins_at += [k + 1] * len(mid)          # after vertex k (np.insert: before index k + 1)
        ins_v += mid
        nn[fid[k]] += len(mid)
    return nn, np.insert(vv, ins_at, ins_v)


def merge_coplanar_wall_faces(P, nn, vv, owner, nI, patches, max_angle=5.0):
    """Join the boundary faces of one cell that lie in one plane (see
    _merge_coplanar_wall_faces_py, the reference of the tests; the Rust kernel gives the
    same faces)."""
    cmin = np.cos(np.radians(max_angle))
    cpart = np.cos(np.radians(0.5 * max_angle))
    flat_tol = 0.25 * np.sin(np.radians(max_angle))
    nn2, vv2, ow2, counts, joined = _core.merge_wall_faces(
        np.ascontiguousarray(P, float), np.ascontiguousarray(nn, np.int64), np.ascontiguousarray(vv, np.int64),
        np.ascontiguousarray(owner, np.int64), int(nI), [int(p["startFace"]) for p in patches],
        [int(p["nFaces"]) for p in patches], float(cmin), float(cpart), float(flat_tol))
    new_p, start = [], nI
    for p, nf in zip(patches, counts):
        new_p.append(dict(p, startFace=start, nFaces=nf))
        start += nf
    return nn2, vv2, ow2, new_p, joined


def join_skewed_wall_faces(P, nn, vv, owner, neighbour, patches, nC, limit=4.0, max_angle=30.0):
    """Join a wall face skewed over limit (checkMesh's skewness, from its cell's centre) to a
    wall face of the same cell and patch it shares an edge with, when the joined face is
    skewed less than limit (#144).  Such a face is a sliver of a faceted wall in the corner of
    a cut cell: a small triangle on the next facet, folded from the cell's main wall face by
    more than merge_coplanar_wall_faces joins (5 degrees; a faceted cylinder's facets fold
    by about 12).  Up to max_angle between them, as _join_cell_faces checks it; the joined face
    then lies within the small face's size of a plane.  Other faces stay as they are.  Only the
    cells with two wall faces or more are looked at (their geometry alone).
    Returns (nn, vv, owner, patches, n_joined)."""
    nn = np.asarray(nn, np.int64); vv = np.asarray(vv, np.int64); owner = np.asarray(owner, np.int64)
    neighbour = np.asarray(neighbour, np.int64)
    nI, nF = len(neighbour), len(nn)
    ob = owner[nI:]
    inS = np.bincount(ob, minlength=nC) >= 2
    if not inS.any():
        return nn, vv, owner, patches, 0
    ptr = np.concatenate([[0], np.cumsum(nn)])
    # the faces of those cells: internal first (cell_geometry's order), then the wall faces
    fi = np.flatnonzero(inS[owner[:nI]] | inS[neighbour])
    fb = nI + np.flatnonzero(inS[ob])
    F = np.concatenate([fi, fb])
    Cf, Sf = quality.face_geometry(P, quality.FlatFaces((nn[F], vv[_cat_ranges(ptr[F], ptr[F + 1])])))
    cells = np.flatnonzero(inS)
    lid = np.full(nC, len(cells), np.int64)          # the other cells: one cell left out
    lid[cells] = np.arange(len(cells))
    Cc, _ = quality.cell_geometry(len(cells) + 1, lid[owner[F]], lid[neighbour[fi]], Cf, Sf)
    k = len(fi) + np.arange(len(fb))
    bound = _wall_skewness(P, [], Cf[k], Sf[k], Cc[lid[owner[fb]]], limit=np.inf)   # >= the skewness
    sel = np.flatnonzero(bound > limit)
    if not len(sel):
        return nn, vv, owner, patches, 0

    def poly(f):
        return vv[ptr[f]:ptr[f + 1]].tolist()
    cand, k = fb[sel], k[sel]
    sk = _wall_skewness(P, [(None, poly(f)) for f in cand], Cf[k], Sf[k], Cc[lid[owner[cand]]])
    cand = cand[sk > limit]
    starts = np.array([p["startFace"] for p in patches])
    cmin, cpart = np.cos(np.radians(max_angle)), np.cos(np.radians(0.5 * max_angle))
    flat_tol = 0.25 * np.sin(np.radians(max_angle))
    new_poly, gone = {}, set()      # face -> joined polygon; faces joined into another
    for f in cand.tolist():
        if f in gone or f in new_poly:
            continue
        r = int(np.searchsorted(starts, f, side="right")) - 1
        s0, s1 = patches[r]["startFace"], patches[r]["startFace"] + patches[r]["nFaces"]
        o = owner[f]
        c = Cc[lid[o]][None]
        # the faces of one cell in a patch are next to each other (sorted by owner)
        lo = s0 + int(np.searchsorted(owner[s0:s1], o, side="left"))
        hi = s0 + int(np.searchsorted(owner[s0:s1], o, side="right"))
        pf = poly(f)
        ef = {(pf[i], pf[(i + 1) % len(pf)]) for i in range(len(pf))}
        best = None
        for g in range(lo, hi):
            if g == f or g in gone:
                continue
            pg = new_poly.get(g) or poly(g)      # a face joined before can take one more
            if not any((pg[(i + 1) % len(pg)], pg[i]) in ef for i in range(len(pg))):
                continue
            joined, nj = _join_cell_faces(P, [pf, pg], cmin, cpart, flat_tol)
            if nj != 1:
                continue
            q = joined[0]
            cq, sq = quality.face_geometry(P, quality.FlatFaces((np.array([len(q)]), np.array(q, np.int64))))
            s_ = _wall_skewness(P, [(None, q)], cq, sq, c)[0]
            if s_ < limit and (best is None or s_ < best[0]):
                best = (s_, g, q)
        if best is not None:
            new_poly[best[1]] = best[2]          # the other face keeps its place, f goes
            gone.add(f)
    if not new_poly:
        return nn, vv, owner, patches, 0
    keep = np.ones(nF, bool)
    keep[list(gone)] = False
    # the vertex lists: the runs of unchanged faces as they are, the joined polygons between
    mod = sorted(new_poly)
    parts, prev = [], 0
    for f in mod:
        parts.append(vv[_cat_ranges(ptr[prev:f][keep[prev:f]], ptr[prev + 1:f + 1][keep[prev:f]])])
        parts.append(np.array(new_poly[f], np.int64))
        prev = f + 1
    parts.append(vv[_cat_ranges(ptr[prev:nF][keep[prev:]], ptr[prev + 1:nF + 1][keep[prev:]])])
    nn2 = nn.copy()
    nn2[mod] = [len(new_poly[f]) for f in mod]
    new_p, start = [], nI
    for p in patches:
        nf = int(keep[p["startFace"]:p["startFace"] + p["nFaces"]].sum())
        new_p.append(dict(p, startFace=start, nFaces=nf))
        start += nf
    return nn2[keep], np.concatenate(parts), owner[keep], new_p, len(gone)


def _merge_coplanar_wall_faces_py(P, nn, vv, owner, nI, patches, max_angle=5.0):
    """Join the boundary faces of one cell that lie in one plane, belong to one patch and
    share edges into a single face.  Cut cells can carry a flat wall split into several
    faces; a piece off to the side of a thin cell has its centre far off the cell
    centre's normal, which becomes a large non-orthogonality once layers are added on top.
    Neighbouring pieces join when their normals are within max_angle; the joined face is
    accepted when every piece is within max_angle / 2 of its normal.  So two pieces of a
    curved wall folded by up to max_angle join (they are never exactly coplanar), while a
    strip that keeps bending is kept apart.  The out-of-plane bound matches: a fold by
    max_angle puts the vertices about 0.24 * max_angle [rad] * sqrt(area) off the plane.
    Returns (nn, vv, owner, patches, n_joined)."""
    ptr = np.concatenate([[0], np.cumsum(nn)])
    cmin = np.cos(np.radians(max_angle))
    cpart = np.cos(np.radians(0.5 * max_angle))
    flat_tol = 0.25 * np.sin(np.radians(max_angle))
    out_n = [nn[:nI]]; out_v = [vv[:ptr[nI]]]; out_o = [owner[:nI]]
    new_p, start, joined = [], nI, 0
    for p in patches:
        f0, nf = p["startFace"], p["nFaces"]
        # runs of faces of one cell: only those with several faces can join; the others
        # are copied as they are, a range of faces at a time
        o = np.asarray(owner[f0:f0 + nf])
        rs = np.flatnonzero(np.concatenate([[True], o[1:] != o[:-1]])) + f0
        re_ = np.concatenate([rs[1:], [f0 + nf]])
        multi = np.flatnonzero(re_ - rs > 1)
        pn, pv, po = [], [], []
        nfo = 0
        prev = f0
        for m in multi.tolist():
            f, g = int(rs[m]), int(re_[m])
            if f > prev:
                pn.append(nn[prev:f]); pv.append(vv[ptr[prev]:ptr[f]]); po.append(owner[prev:f])
                nfo += f - prev
            polys = [vv[ptr[k]:ptr[k + 1]].tolist() for k in range(f, g)]
            polys, nj = _join_cell_faces(P, polys, cmin, cpart, flat_tol)
            joined += nj
            pn.append(np.array([len(q) for q in polys], np.int64))
            pv.append(np.array([v for q in polys for v in q], np.int64))
            po.append(np.full(len(polys), owner[f], np.int64))
            nfo += len(polys)
            prev = g
        if f0 + nf > prev:
            pn.append(nn[prev:f0 + nf]); pv.append(vv[ptr[prev]:ptr[f0 + nf]]); po.append(owner[prev:f0 + nf])
            nfo += f0 + nf - prev
        out_n += [np.asarray(x, np.int64) for x in pn]
        out_v += [np.asarray(x, np.int64) for x in pv]
        out_o += [np.asarray(x, np.int64) for x in po]
        new_p.append(dict(p, startFace=start, nFaces=nfo))
        start += nfo
    return (np.concatenate(out_n), np.concatenate(out_v), np.concatenate(out_o), new_p, joined)


def _piece_volume(pos, comp):
    """volume enclosed by the faces of a piece (outward oriented)"""
    v = 0.0
    for _, p in comp:
        Q = np.array([pos[u] for u in p])
        c = Q.mean(0)
        v += float(np.dot(c, np.cross(Q - c, np.roll(Q, -1, 0) - c).sum(0))) / 6.0
    return v


def _piece_bad(pos, comp, h):
    """some face does not clearly see the centroid (same test as the merging stage)"""
    Cf, Sf = [], []
    for _, p in comp:
        Q = np.array([pos[v] for v in p])
        c = Q.mean(0)
        Cf.append(c); Sf.append(0.5 * np.cross(Q - c, np.roll(Q, -1, 0) - c).sum(0))
    Cf = np.array(Cf); Sf = np.array(Sf)
    est = Cf.mean(0)
    pv = np.einsum("ij,ij->i", Sf, Cf - est)
    if pv.sum() <= 0:
        return True
    cc = (pv[:, None] * (0.75 * Cf + 0.25 * est)).sum(0) / pv.sum()
    return bool(np.any(np.einsum("ij,ij->i", Sf, Cf - cc) < 0.05 * np.linalg.norm(Sf, axis=1) * h))


FACE_FLUID = 2      # CutContext.zero_edge[(face, -1, -1)]: the face's surface vertices count as fluid


def faces_on_plane(dom, feat, pts, phi, signs, fptr, fverts, f_key, f_cell, cls, csize, cptr):
    """Faces lying on a face of the STL where a body meets it (a cylinder through a
    channel's side wall, a body standing on a floor, the face on a grid plane): no vertex
    in the fluid, one in the solid (inside the body) and the others on the surface.  By
    the plain rule such a face is all solid and the cut cell closes along its surface
    vertices, so the body's wall passes through the vertices on the plane, up to a cell
    off (in a mesh one cell thick the cell has no fluid vertex at all and is dropped).
    The surface vertices of these faces count as fluid instead: the face is split along
    the chord between the vertices on the body, and the part on the plane stays a wall
    of the cell on the fluid side.  Taken where the polygon of the surface vertices lies
    on the surface with fluid on one side and solid on the other, and holds a vertex off
    the feature edges (feat: one on the plane only; the vertices on the junction alone
    would only make a sliver along it).

    Returns (face keys, number of cells with no fluid vertex now cut); cls is updated."""
    nneg, npos, nz = signs
    fo = np.flatnonzero((nneg == 0) & (npos > 0) & (nz >= 3))
    if not len(fo):
        return set(), 0
    _, first = np.unique(f_key[fo], return_index=True)
    fo1 = fo[first]
    hf = csize[f_cell[fo1]]
    C, N, ok = np.zeros((len(fo1), 3)), np.zeros((len(fo1), 3)), np.zeros(len(fo1), bool)
    if feat is not None and feat._kd is not None:
        zv = unique(fverts[_cat_ranges(fptr[fo1], fptr[fo1 + 1])])
        zv = zv[phi[zv] == 0]
        _, dz = feat.closest(pts[zv])
        offf = np.zeros(len(pts), bool)
        offf[zv] = dz > 0.05 * np.min(csize)
    else:
        offf = np.ones(len(pts), bool)
    M_ = np.zeros((len(fo1), 3))
    for i, f in enumerate(fo1.tolist()):
        v0 = fverts[fptr[f]:fptr[f + 1]]
        z = phi[v0] == 0
        v = v0[z]
        if not offf[v].any():
            continue
        # the ends of the run of surface vertices: the chord the face is split along
        k = len(v0)
        st = [j for j in range(k) if z[j] and not z[j - 1]]
        if len(st) != 1:
            continue
        e1 = v0[st[0]]
        e2 = v0[(st[0] + int(z.sum()) - 1) % k]
        Q = pts[v]
        c = Q.mean(0)
        nrm = _newell(Q - c)
        a = np.linalg.norm(nrm)
        if a > 1e-3 * hf[i] ** 2:
            C[i], N[i], ok[i] = c, nrm / a, True
            M_[i] = 0.5 * (pts[e1] + pts[e2])
    if not ok.any():
        return set(), 0
    fo1, C, N, hf, M_ = fo1[ok], C[ok], N[ok], hf[ok], M_[ok]
    off = 0.1 * hf[:, None] * N
    sd = dom.sdf(np.concatenate([C, C + off, C - off, M_]))
    m = len(fo1)
    s0, sp, sm, smid = sd[:m], sd[m:2 * m], sd[2 * m:3 * m], sd[3 * m:]
    eps = 1e-3 * hf
    # The chord passes through the solid where the junction bulges into the fluid (a
    # convex body).  Where it bulges into the solid (a hole in the plane, the end of a
    # closed cylinder) the cap hook already bends the cut along the junction, through
    # the vertex on the plane, which keeps the cell convex there.
    good = (np.abs(s0) < 1e-6 * hf) & (np.minimum(sp, sm) < -eps) & (np.maximum(sp, sm) > eps) \
        & (smid > 1e-6 * hf)
    fo1, C, N = fo1[good], C[good], N[good]
    N[sp[good] > 0] *= -1                       # towards the fluid
    keys = f_key[fo1]
    # the cells on the fluid side with no fluid vertex are cut there
    kf = np.zeros(int(f_key.max()) + 1, np.int64) - 1
    kf[keys] = np.arange(len(keys))
    occ = np.flatnonzero(kf[f_key] >= 0)
    lv = f_cell[occ]
    pos_ = cls[lv] > 0
    nre = 0
    if pos_.any():
        occ, lv = occ[pos_], lv[pos_]
        cen = _leaf_centres(pts, lv, cptr, fptr, fverts)
        j = kf[f_key[occ]]
        fl = np.einsum("ij,ij->i", cen - C[j], N[j]) > 0
        cut = np.unique(lv[fl])
        cls[cut] = 0
        nre = len(cut)
    return set(keys.tolist()), nre


def seed_cell(x, Cc, Cf, Sf, own, nei, bown, k=32):
    """the cell holding the point x: of the k cells with centres nearest to x, the one where
    x is farthest inside all its faces (Cf, Sf: internal faces first, then boundary faces,
    Sf pointing out of own) -> (cell, distance outside it: <= 0 inside)"""
    k = min(k, len(Cc))
    _, cand = cKDTree(Cc).query(x, k=k)
    cand = np.atleast_1d(cand)
    nI = len(nei)
    allown = np.concatenate([own, bown])
    worst = np.full(len(cand), -np.inf)
    for j, c in enumerate(cand.tolist()):
        fo = np.flatnonzero(allown == c)                      # faces pointing out of c
        fi = np.flatnonzero(nei == c)                         # internal faces pointing into c
        n = np.concatenate([Sf[fo], -Sf[fi]])
        f = np.concatenate([Cf[fo], Cf[fi]])
        n /= np.maximum(np.linalg.norm(n, axis=1), 1e-300)[:, None]
        worst[j] = float(np.max(np.einsum("ij,ij->i", x - f, n)))
    j = int(np.argmin(worst))
    return int(cand[j]), worst[j]


def surface_contact(dom, pts, phi, cells, faces_of, csize, push=0.2, face_ok=None, csr=None):
    """Faces touching the surface along more than a vertex (vertices with phi == 0,
    typically snapped onto a wall next to a concave edge).  Interpolating phi there
    chamfers the concave edge by up to a cell size, differently at every cell, which
    makes the wall bumpy along the edge.  The side of the surface is sampled just
    inside the face (per face, so both cells agree) or just inside the cell:

    - edges between two phi == 0 vertices (both really on the surface) of a face that is
      cut: +1 if the face is in the solid there, -1 if in the fluid -> CutContext.zero_edge
    - faces lying on the surface (all vertices with phi == 0, centre on the surface):
      dropped from the cells whose side of the face is solid (the cell on the fluid
      side keeps them as walls) -> {cell: {face id}}.  Sampled a little off the face
      into the cell, at the centre and towards every vertex; all must be solid.

    face_ok(ci): flags of the cell's faces that can matter (the others are skipped).
    csr: (cptr, fptr, fverts, f_key, flags per face) of the cells: sampled in Rust."""
    ekeys, esamp, etol, eends = [], [], [], []
    dcell, dfid, dctr, dsamp, dgrp, dtol = [], [], [], [], [], []
    seen = set()
    if csr is not None:
        i64 = lambda a: np.ascontiguousarray(a, np.int64)            # noqa: E731
        cptr, fptr, fverts, f_key, fok = csr
        dcell, dfid, dctr, dtol, dsamp, dgrp, ekeys, esamp, etol, eends = _core.surface_contact_samples(
            np.ascontiguousarray(pts, float), np.ascontiguousarray(phi, float), [int(c) for c in cells],
            i64(cptr), i64(fptr), i64(fverts), i64(f_key), np.ascontiguousarray(csize, float),
            np.ascontiguousarray(fok, bool), float(push))
        cells = ()
    for ci in cells:
        fl = faces_of(ci)
        cc = None
        h = csize[ci]
        ok = face_ok(ci) if face_ok is not None else None
        for j, (fid, p) in enumerate(fl):
            if ok is not None and not ok[j]:
                continue
            ph = phi[p]
            z = ph == 0
            if z.all():
                Q = pts[p]
                cf = Q.mean(0)
                nrm = _newell(Q - cf)
                nn_ = np.linalg.norm(nrm)
                if nn_ == 0:
                    continue
                nrm /= nn_
                if cc is None:
                    cc = pts[[v for _, q in fl for v in q]].mean(0)
                if np.dot(cc - cf, nrm) < 0:
                    nrm = -nrm
                g = len(dcell)
                dcell.append(ci); dfid.append(fid); dctr.append(cf); dtol.append(h)
                off = 0.1 * h * nrm
                for x in [cf] + list(0.5 * (Q + cf)):
                    dsamp.append(x + off); dgrp.append(g)
                continue
            if z.sum() < 2 or not (ph < 0).any() or not (ph > 0).any():
                continue
            cf = None
            m = len(p)
            for k in range(m):
                a, b = p[k], p[(k + 1) % m]
                if not (z[k] and z[(k + 1) % m]):
                    continue
                key = (fid, a, b) if a < b else (fid, b, a)
                if key in seen:
                    continue
                seen.add(key)
                if cf is None:
                    cf = pts[p].mean(0)
                mid = 0.5 * (pts[a] + pts[b])
                ekeys.append(key); esamp.append(mid + push * (cf - mid)); etol.append(h)
                eends.append((a, b))
    zero_edge, drop = {}, {}
    nd, ns = len(dctr), len(dsamp)
    if nd + len(esamp):
        sd = dom.sdf(np.concatenate([np.reshape(x, (-1, 3)) for x in (dctr, dsamp, esamp)]))
        if nd:
            ht = np.array(dtol)
            on = np.abs(sd[:nd]) < 0.02 * ht
            solid = np.ones(nd, bool)
            np.logical_and.at(solid, np.array(dgrp), sd[nd:nd + ns] > 1e-3 * ht[np.array(dgrp)])
            # a face between surface vertices through the solid (the chord across a
            # wedge at a concave edge) is dropped from every cell
            inner = sd[:nd] > 0.02 * ht
            for k in np.nonzero((on & solid) | inner)[0].tolist():
                drop.setdefault(dcell[k], set()).add(dfid[k])
        se = sd[nd + ns:]
        eps = 1e-3 * np.array(etol)
        # only edges between vertices really on the surface (hanging vertices that could
        # not reach the surface also carry phi == 0)
        if eends:
            ev, inv = np.unique(np.array(eends), return_inverse=True)
            _, dv, _ = dom.closest(pts[ev])
            real = (dv[inv.reshape(-1, 2)] < 1e-3 * np.array(etol)[:, None]).all(1)
        for k, key in enumerate(ekeys):
            if real[k] and abs(se[k]) > eps[k]:
                zero_edge[key] = 1 if se[k] > 0 else -1
    return zero_edge, drop


def contact_splits(dom, pts, phi, cells, faces_of, csize, csr=None):
    """Faces partly in the fluid and partly lying on the wall: vertices with phi < 0 and
    a contiguous run of >= 3 surface vertices (phi == 0), e.g. the face on the wall
    plane at a hole rim, between the rim vertices and the wall.  Kept whole, the cell
    below keeps a solid wedge (the rim is chamfered).  They are split along the chord
    between the ends of the run (existing vertices, so both cells agree) into a fluid
    part and a contact part.  Returns {face id: (poly, fluid part, contact part, h)}.
    csr: (cptr, fptr, fverts, f_key) of the cells: the candidates are found in Rust."""
    if csr is not None:
        cptr, fptr, fverts, f_key = csr
        keys, polys, rest, run, hs, ca, cb, wa, wb = _core.contact_candidates(
            np.ascontiguousarray(pts, float), np.ascontiguousarray(phi, float), [int(c) for c in cells],
            np.ascontiguousarray(cptr, np.int64), np.ascontiguousarray(fptr, np.int64),
            np.ascontiguousarray(fverts, np.int64), np.ascontiguousarray(f_key, np.int64),
            np.ascontiguousarray(csize, float))
        if not keys:
            return {}
        h = np.array(hs)
        ends = np.array([[r[0], r[-1]] for r in run])
        sd = dom.sdf(np.concatenate([ca, cb]))
        _, de, _ = dom.closest(pts[ends.ravel()])
        ok = _contact_ok(sd, de, h, np.array(wa), np.array(wb))
        return {f: (p, a, b, x) for f, p, a, b, x, o in zip(keys, polys, rest, run, hs, ok.tolist()) if o}
    cand = {}
    for ci in cells:
        for fid, p in faces_of(ci):
            if fid in cand:
                continue
            ph = phi[p]
            z = ph == 0
            if (ph > 0).any() or not (ph < 0).any() or z.sum() < 3:
                continue
            m = len(p)
            starts = [i for i in range(m) if z[i] and not z[i - 1]]
            if len(starts) != 1:
                continue
            i0 = starts[0]
            k = 0
            while z[(i0 + k) % m]:
                k += 1
            run = [p[(i0 + t) % m] for t in range(k)]
            rest = [p[(i0 + k - 1 + t) % m] for t in range(m - k + 2)]
            cand[fid] = (list(p), rest, run, float(csize[ci]))
    if not cand:
        return {}
    keys = list(cand)
    h = np.array([cand[f][3] for f in keys])
    ca = np.array([pts[cand[f][1]].mean(0) for f in keys])
    cb = np.array([pts[cand[f][2]].mean(0) for f in keys])
    ends = np.array([[cand[f][2][0], cand[f][2][-1]] for f in keys])
    sd = dom.sdf(np.concatenate([ca, cb]))
    _, de, _ = dom.closest(pts[ends.ravel()])
    def width(q):
        """2 x area / longest edge: small for a sliver along the edge"""
        Q = pts[q]
        a = np.linalg.norm(_newell(Q - Q.mean(0))) * 0.5
        return 2.0 * a / max(np.linalg.norm(np.roll(Q, -1, 0) - Q, axis=1).max(), 1e-300)

    wa = np.array([width(cand[f][1]) for f in keys])
    wb = np.array([width(cand[f][2]) for f in keys])
    ok = _contact_ok(sd, de, h, wa, wb)
    return {f: cand[f] for f, o in zip(keys, ok) if o}


def _contact_ok(sd, de, h, wa, wb):
    """contact_splits: the fluid part in the fluid, the contact part on the wall or in the
    solid (the wedge at a concave edge, cut off by the chord through the vertex on the
    edge), both run ends on the wall, and a real contact area (not a sliver along the edge)"""
    n = len(h)
    return (sd[:n] < -1e-3 * h) & ((np.abs(sd[n:]) < 0.02 * h) | (sd[n:] > 0.02 * h)) \
        & (de.reshape(-1, 2) < 1e-3 * h[:, None]).all(1) \
        & (wa > 0.05 * h) & (wb > 0.1 * h)


def _same_orientation(p, q):
    """q is p (cyclically) in the same direction"""
    m = len(p)
    if len(q) != m or p[0] not in q:
        return True
    i = q.index(p[0])
    return q[(i + 1) % m] == p[1]


def _unique_points(p):
    """p with (most) repeated points removed.  The STL samples repeat every subdivision
    vertex once per sub-triangle (about 2.7x the points); a KD-tree over fewer points
    is faster to build and to search, and gives the same nearest distances as long as
    every distinct point is kept.  Rows are sorted by a 64-bit hash of their bits and a
    row equal to the one before it is dropped (a hash collision can only leave a
    repeat in, never drop a distinct point)."""
    p = np.ascontiguousarray(p, float)
    if len(p) < 2:
        return p
    b = p.view(np.uint64)

    def mix(x):                                  # splitmix64 finaliser
        x = (x ^ (x >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
        x = (x ^ (x >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
        return x ^ (x >> np.uint64(31))
    o = np.argsort(mix(mix(mix(b[:, 0]) ^ b[:, 1]) ^ b[:, 2]))
    bs = b[o]
    keep = np.ones(len(p), bool)
    keep[1:] = (bs[1:] != bs[:-1]).any(1)
    return p[o[keep]]


def _hang_follow(pts, idx, par, use_rs=True):
    """hanging vertices idx to the centres of their parents par (face: the four corners,
    edge: par[:, 2] == par[:, 0]), in place; returns where they moved"""
    if (use_rs and pts.flags.c_contiguous
            and pts.dtype == np.float64 and par.shape[1:] == (4,) and (par >= 0).all()):
        return _core.hang_follow(pts, np.ascontiguousarray(idx, np.int64), np.ascontiguousarray(par, np.int64))
    isface = par[:, 2] != par[:, 0]
    newx = np.where(isface[:, None], pts[par].mean(1), 0.5 * (pts[par[:, 0]] + pts[par[:, 1]]))
    ch = np.linalg.norm(newx - pts[idx], axis=1) > 0
    pts[idx] = newx
    return ch


def _side_width(dom, p, hk, side, use_rs=True):
    """Thickness of the fluid (side -1) / solid (side 1) at the points p (cell sizes hk),
    from the nearest wall through the point to the opposite wall if within 1.5 cells
    (else inf).  Only for the points off the wall (mask off); returns (off, nearest wall
    point, direction away from it, width) for those."""
    rs = getattr(dom, "_rs", None) if use_rs else None
    if rs is not None:
        off, cpk, dirk, width = rs.side_width(np.ascontiguousarray(p, float), np.ascontiguousarray(hk, float),
                                              np.linspace(0.05, 1.5, 30).tolist(), side < 0)
        return off, cpk[off], dirk[off], width[off]
    cpk, dk, _ = dom.closest(p)
    # points already on the wall (phi a rounding error off zero) carry nothing and give
    # no direction
    off = dk > 0.01 * hk
    p, cpk, dk, hk = p[off], cpk[off], dk[off], hk[off]
    dirk = (p - cpk) / np.maximum(dk, 1e-300)[:, None]
    width = np.full(len(p), np.inf)
    for t in np.linspace(0.05, 1.5, 30):
        # only the points still without a width are tested (inside() is per point)
        u = np.flatnonzero(np.isinf(width))
        if not len(u):
            break
        q = cpk[u] + (t * hk[u])[:, None] * dirk[u]
        hit = dom.inside(q) != (side < 0)
        width[u[hit]] = t * hk[u[hit]]
    return off, cpk, dirk, width


def _nearest_in(pts, keep, q, cache=None):
    """cKDTree(pts).query(q) over the points of the mask keep only: (distance, index into
    pts).  A tree over all the vertices costs more than the few queries it answers; the
    callers keep every vertex that can be near enough to matter (inf, 0 when none).
    cache (a list): the answer of an earlier call with the same masked points and
    queries is reused (the snapping attempts repeat most of these queries)."""
    q = np.asarray(q, float)
    if len(q):
        # a grid search in Rust (the KD-tree's distances; no cache needed); where several
        # points are equally near, the KD-tree's choice among them
        keep = np.ascontiguousarray(keep, bool)
        if not keep.any():
            return np.full(len(q), np.inf), np.zeros(len(q), np.int64)
        d, gj, u = _core.nearest_kept(np.ascontiguousarray(pts, float), keep,
                                      np.ascontiguousarray(q.reshape(-1, 3), float))
        if not u.all():
            idx = np.flatnonzero(keep)
            dt, jt = cKDTree(pts[idx]).query(q[~u])
            d[~u] = dt
            gj[~u] = idx[jt]
        return d, gj
    idx = np.flatnonzero(keep)
    if not len(idx):
        return np.full(len(q), np.inf), np.zeros(len(q), np.int64)
    P = pts[idx]
    if cache is not None:
        for eidx, eP, eq, ed, ej in cache:
            if (len(eidx) == len(idx) and eq.shape == q.shape and np.array_equal(eidx, idx)
                    and np.array_equal(eq, q) and np.array_equal(eP, P)):
                return ed.copy(), ej.copy()
    d, j = cKDTree(P).query(q)
    gj = idx[j]
    if cache is not None:
        cache.append((idx, P, q.copy(), d.copy(), gj.copy()))
        del cache[:-6]
    return d, gj


class _Inflated:
    """a surface source grown by a distance d: the distance to the geometry minus d (0 within
    d), as the refinement queries it (distanceRefinement)"""

    def __init__(self, src, d):
        self.src, self.d = src, float(d)

    def query(self, c, distance_upper_bound=np.inf, workers=-1):
        dd, _ = self.src.query(c, distance_upper_bound=distance_upper_bound + self.d, workers=workers)
        return np.maximum(np.asarray(dd, float) - self.d, 0.0), None


class _NearSource:
    """A surface source of the refinement without sample points: query(c,
    distance_upper_bound=r) gives the distance to the geometry where it is below r and
    infinity elsewhere, as the query of a KD-tree of points on the geometry would
    (whose distances are those to the nearest sample: up to about half the sample
    spacing longer).  dist_below(c, r) -> distances."""

    def __init__(self, dist_below):
        self._f = dist_below

    def query(self, c, distance_upper_bound=np.inf, workers=-1):
        c = np.ascontiguousarray(c, float)
        if len(c) == 0:
            return np.zeros(0), None
        return self._f(c, float(distance_upper_bound)), None


def _zone_distance_below(g):
    """dist_below(c, r) of a rotating zone's surface (cylinder or STL)"""
    if isinstance(g, SurfaceZone):
        return g.s._rs.distance_below

    def f(c, r):
        d = np.abs(g.sdf(c))
        return np.where(d < r, d, np.inf)
    return f


def _samples_set(geom, spacing):
    """geom.samples(spacing) for a point set only (the order does not matter)"""
    if isinstance(geom, (Surface, SurfaceZone)):
        return geom.samples(spacing, ordered=False)
    return geom.samples(spacing)


def _points_kd(p):
    """KD-tree for nearest-distance queries of the sample points p (distances only).
    Sliding-midpoint splits without shrinking the node boxes build ~2.5x faster than
    the default median splits; the nearest distances are exact either way.  Built in a
    worker thread (the build releases the GIL): the trees of the geometry stage are
    built side by side, and the first query waits for its tree."""
    return _KdFuture(_kd_pool().submit(_build_points_kd, np.ascontiguousarray(p, float)))


def _build_points_kd(p):
    q = _core.unique_points(p)          # the same points, sorted by bits
    return cKDTree(q, balanced_tree=False, compact_nodes=False)


_KD_POOL = []


def _kd_pool():
    if not _KD_POOL:
        from concurrent.futures import ThreadPoolExecutor
        _KD_POOL.append(ThreadPoolExecutor(max_workers=8, thread_name_prefix="cutmesh-kd"))
    return _KD_POOL[0]


class _KdFuture:
    """a cKDTree being built: query() and the rest wait for it"""

    def __init__(self, fut):
        self._fut = fut

    def tree(self):
        return self._fut.result()

    def query(self, *a, **k):
        return self.tree().query(*a, **k)

    def __getattr__(self, name):
        return getattr(self.tree(), name)


class _PosList:
    """CutContext.pos (a list of [x, y, z] that grows) over an array of the first
    positions: a row becomes a list when it is read, instead of the whole array at once
    (pts.tolist() of ten million points takes seconds).  Writes to the first rows go
    into the array, which the caller shares on purpose.  Rows added as an array (the
    cut kernel's new points) stay an array too."""

    def __init__(self, a):
        self.a, self.n0, self.added = a, len(a), []
        a = np.asarray(a)
        self.b = np.zeros((0,) + a.shape[1:], a.dtype)        # rows n0 .. n0 + len(b)

    def _row(self, x):
        return x.tolist()

    def __len__(self):
        return self.n0 + len(self.b) + len(self.added)

    def __getitem__(self, v):
        if isinstance(v, slice):
            return [self[i] for i in range(*v.indices(len(self)))]
        if v < 0:
            v += len(self)
        if v < self.n0:
            return self._row(self.a[v])
        v -= self.n0
        return self._row(self.b[v]) if v < len(self.b) else self.added[v - len(self.b)]

    def __setitem__(self, v, x):
        if v < 0:
            v += len(self)
        if v < self.n0:
            self.a[v] = x
            return
        v -= self.n0
        if v < len(self.b):
            self.b[v] = x
        else:
            self.added[v - len(self.b)] = x

    def append(self, x):
        self.added.append(x)

    def _tail(self):
        return np.array(self.added, self.b.dtype).reshape((-1,) + self.b.shape[1:])

    def extend(self, xs):
        if isinstance(xs, np.ndarray):
            self.b = np.concatenate([self.b, self._tail(), np.asarray(xs, self.b.dtype).reshape((-1,) + self.b.shape[1:])])
            self.added = []
        else:
            self.added.extend(xs)

    def array(self):
        """np.array(positions)"""
        return np.concatenate([np.asarray(self.a, self.b.dtype), self.b, self._tail()])


class _PhiList(_PosList):
    """CutContext.phi (a list of floats that grows) over the level-set array the same
    way (phi.tolist() of ten million values is a third of a second, and the kernel
    turns it back into an array)"""

    def _row(self, x):
        return float(x)


class _ParList(_PosList):
    """CutContext.new_parents (a list of (lo, hi) that grows) the same way, from the
    rows given (the cut kernel's come as an array)"""

    def __init__(self, rows=()):
        super().__init__(np.array(list(rows), np.int64).reshape(-1, 2))

    def _row(self, x):
        return (int(x[0]), int(x[1]))


def _parents_array(par):
    """np.array(ctx.new_parents) as (n, 2)"""
    return par.array() if isinstance(par, _PosList) else np.array(par, np.int64).reshape(-1, 2)


def _crossings_on_edges(dom, P, newv, par, cp, ok, tol=0.01):
    """the closest points cp of the new vertices newv (edge crossings with parents par),
    kept on their edges: a crossing interpolated inside a wall thinner than the cell can be
    nearer the wall's other side, and its closest point lies off its edge (past an end by more
    than tol of the edge).  Two faces of a cell crossing one line on two edges then get two
    points at the same place, and the wall vanishes there (#144: open cells and a leak).
    Those go where their edge crosses the surface (the crossing nearest the interpolated
    point), or stay where they are (ok False) if it does not."""
    e = np.flatnonzero(ok & (par[:, 0] >= 0))
    if not len(e):
        return
    a, b = P[par[e, 0]], P[par[e, 1]]
    ab = b - a
    t = np.einsum("ij,ij->i", cp[e] - a, ab) / np.maximum(np.einsum("ij,ij->i", ab, ab), 1e-300)
    off = (t < -tol) | (t > 1 + tol)
    if not off.any():
        return
    e, a, b = e[off], a[off], b[off]
    t0 = np.einsum("ij,ij->i", P[newv[e]] - a, b - a) / np.maximum(np.einsum("ij,ij->i", b - a, b - a), 1e-300)
    seg, th, _ = dom.segment_hits(a, b)
    seg, th = np.asarray(seg, np.int64), np.asarray(th, float)
    best = np.full(len(e), np.inf)
    hit = np.full(len(e), np.nan)
    for s_, t_ in zip(seg.tolist(), th.tolist()):
        if abs(t_ - t0[s_]) < best[s_]:
            best[s_], hit[s_] = abs(t_ - t0[s_]), t_
    found = np.isfinite(best)
    cp[e[found]] = a[found] + hit[found, None] * (b[found] - a[found])
    ok[e[~found]] = False


class _PosView:
    """positions for a Python hook called from the Rust cut kernel: the vertices it was
    given, and the ones it adds (ids from base on)"""

    def __init__(self, base, known):
        self.base, self.known, self.added = base, known, []

    def __getitem__(self, v):
        return self.known[v] if v < self.base else self.added[v - self.base]

    def __len__(self):
        return self.base + len(self.added)

    def append(self, x):
        self.added.append([float(c) for c in x])


class _OnFeat:
    def __init__(self, s):
        self.s, self.new = set(s), []

    def __contains__(self, v):
        return v in self.s

    def add(self, v):
        self.s.add(v)
        self.new.append(v)


class _HookCtx:
    """what the hooks read from / add to the CutContext"""

    def __init__(self, pos, phi, onfeat=()):
        self.pos, self.phi, self.onfeat = pos, phi, onfeat
        self.new_vertices, self.new_parents = [], []


class _LazyMap:
    """a dict over a Python dict and, for the keys it does not have, a lookup function
    (the Rust kernel's caches): get, [], in and assignment (into the dict)"""

    def __init__(self, d, lookup):
        self.d, self.lookup = d, lookup

    def get(self, k, default=None):
        v = self.d.get(k)
        if v is not None or k in self.d:
            return v
        v = self.lookup(k)
        return default if v is None else v

    def __getitem__(self, k):
        v = self.get(k, _LazyMap)
        if v is _LazyMap:
            raise KeyError(k)
        return v

    def __contains__(self, k):
        return self.get(k, _LazyMap) is not _LazyMap

    def __setitem__(self, k, v):
        self.d[k] = v

    def update(self, other):
        self.d.update(other)


class _LazyOptMap(_LazyMap):
    """_LazyMap whose values may be None (the chord / pinch caches): the lookup says
    whether it has the key, (found, value)"""

    def get(self, k, default=None):
        if k in self.d:
            return self.d[k]
        found, v = self.lookup(k)
        return v if found else default


class _FaceOcc:
    """{face id: [pieces holding it]} (pieces in order, a piece once per face it has)
    looked up in the sorted face ids instead of a dict built over every face"""

    def __init__(self, key, cell):
        o = _argsort_stable(key)
        self.k, self.c = key[o], cell[o]

    def get(self, fid, default=()):
        a = int(np.searchsorted(self.k, fid))
        b = int(np.searchsorted(self.k, fid, side="right"))
        return self.c[a:b].tolist() if b > a else default


def _nonorth_pieces(P, pieces, py_key, py_cell, kb1, kb2, M_nkeys, cptr, fptr, fverts, limit):
    """the pieces with a face more non-orthogonal than limit (degrees: the angle between the
    face's area vector and the line from the piece's centre to the centre of the cell on the
    other side, a piece or an uncut leaf), for the merge to look at as well (#144).  The
    piece centres as piece_geometry has them; a leaf's the mean of its face vertices
    (leaf_mean, near enough to find the faces).  In Rust (faceops.rs)"""
    nP = len(pieces)
    if not nP:
        return np.zeros(0, np.int64)
    # the cell on the other side of each piece face: the other piece holding its id, else
    # the uncut leaf holding it (an octree face key)
    o = _argsort_stable(py_key)
    k_ = py_key[o]
    other = np.full(len(py_key), -1, np.int64)
    pair = np.flatnonzero(k_[1:] == k_[:-1])
    other[o[pair]] = py_cell[o[pair + 1]]
    other[o[pair + 1]] = py_cell[o[pair]]
    del o, k_, pair
    leaf = np.full(len(py_key), -1, np.int64)
    ok = np.flatnonzero((other < 0) & (py_key < M_nkeys))
    kk = py_key[ok]
    leaf[ok] = np.where(kb1[kk] >= 0, kb1[kk], kb2[kk])
    i64 = lambda a: np.ascontiguousarray(a, np.int64)            # noqa: E731
    bad = _core.nonorth_pieces(np.ascontiguousarray(P, float), i64(pieces.fptr), i64(pieces.vptr),
                               i64(pieces.verts), other, leaf, i64(fptr[cptr]), i64(fverts),
                               float(np.cos(np.radians(limit))))
    return np.flatnonzero(bad)


def _argsort_stable(a):
    """np.argsort(a, kind="stable") of an int64 array, sorted on all cores in Rust when
    it is large (a stable sort has one answer)"""
    a = np.asarray(a)
    if len(a) > 100000 and a.dtype == np.int64:
        return _core.argsort_stable(np.ascontiguousarray(a))
    return np.argsort(a, kind="stable")


def _assemble_occurrences_py(fn, fptr, fverts, bsel, p_n, p_verts, leaf_cid, f_cell, piece_cid, py_cell,
                             f_key, py_key):
    """the face occurrences of the uncut leaves (octree faces bsel), then those of the cut
    pieces: (sizes, offsets, vertices, final cell, face key); _core.assemble_occurrences"""
    bn = fn[bsel]
    o_n = np.concatenate([bn, p_n])
    o_ptr = np.concatenate([[0], np.cumsum(o_n)])
    b_off = np.repeat(fptr[bsel] - np.concatenate([[0], np.cumsum(bn)[:-1]]), bn)
    o_verts = np.concatenate([fverts[np.arange(int(bn.sum())) + b_off], p_verts])
    o_cell = np.concatenate([leaf_cid[f_cell[bsel]], piece_cid[py_cell]])
    o_key = np.concatenate([f_key[bsel], py_key])
    return o_n, o_ptr, o_verts, o_cell, o_key


def _pair_faces_py(o_key, o_cell, log):
    """internal faces (a key held by two different cells: the lower cell's occurrence,
    sorted by owner and neighbour) and boundary faces (a key held once) of the face
    occurrences with a cell: (i_occ, i_own, i_nei, b_occ, b_own)"""
    srt = np.nonzero(o_cell >= 0)[0]
    srt = srt[_argsort_stable(o_key[srt])]
    # runs of equal keys in the sorted order (np.unique would sort them again)
    ks_ = o_key[srt]
    st = np.flatnonzero(np.concatenate([[True], ks_[1:] != ks_[:-1]])) if len(ks_) else np.zeros(0, np.int64)
    cnt = np.diff(np.concatenate([st, [len(ks_)]]))
    del ks_
    if (cnt > 2).any():
        log(f"WARNING: {int((cnt > 2).sum())} faces shared by more than two cells")
    two = st[cnt == 2]
    a1, a2 = srt[two], srt[two + 1]
    c1, c2 = o_cell[a1], o_cell[a2]
    keep = c1 != c2
    a1, a2, c1, c2 = a1[keep], a2[keep], c1[keep], c2[keep]
    i_occ = np.where(c1 < c2, a1, a2)
    i_own = np.minimum(c1, c2); i_nei = np.maximum(c1, c2)
    o = np.lexsort((i_nei, i_own))
    b_occ = srt[st[cnt == 1]]
    return i_occ[o], i_own[o], i_nei[o], b_occ, o_cell[b_occ]


def _rust_cut_ok(ctx, hk):
    ch = ctx.chord_hook
    if ch is not None and getattr(getattr(ch, "feat", None), "_rs", None) is None:
        return False
    return not hk or getattr(getattr(hk[0], "feat", None), "_rs", None) is not None


def _cut_with_fallback_rs(ctx, items, shared_cap, hk, csize, P0, max_iter=4, leaf_csr=None):
    """cut_with_fallback with the cuts in the Rust kernel (the same results and ids);
    P0: array of the first len(P0) positions of the context.  The context's state is
    brought up to date afterwards.  leaf_csr: (cptr, fptr, fverts, f_key) for items
    whose faces are None (the leaf's own); the results are then the kernel's arrays
    (item, side, face ptr, face ids, vertex ptr, vertices), not lists."""
    hook = hk[0] if hk else None
    st = hk[1] if hk else {}
    n0 = len(P0)
    Pa = np.concatenate([np.asarray(P0, float), np.array(ctx.pos[n0:], float).reshape(-1, 3)])
    pa = ctx.phi.array() if isinstance(ctx.phi, _PhiList) else np.array(ctx.phi, float)
    pinch_cb = cap_cb = None
    if ctx.pinch_hook is not None:
        ph = ctx.pinch_hook

        def pinch_cb(poly, a, b, cand, pos, phi):
            return ph(_HookCtx(pos, phi), poly, a, b, cand)
    if hook is not None:
        def cap_cb(loop, P, flags, base, leaf, forbid):
            st["cell"] = leaf; st["forbid"] = forbid; st["did"] = False
            c = _HookCtx(_PosView(base, dict(zip(loop, P))), [],
                         _OnFeat(v for v, f in zip(loop, flags) if f))
            polys = hook(c, loop)
            return [list(q) for q in polys], c.pos.added, c.onfeat.new, bool(st["did"])
    ch = ctx.chord_hook
    K = _core.CutKernel(Pa, pa, int(ctx.next_id), bool(shared_cap), ctx.zero_edge, ctx.plain_faces,
                        ctx.onfeat, ctx.cache, ctx.subids, ctx.chord_cache, ctx.pinch_cache,
                        ch.feat._rs if ch is not None else None,
                        hook.feat._rs if hook is not None else None,
                        float(hook.reach) if hook is not None else 0.0,
                        np.ascontiguousarray(csize, float), pinch_cb, cap_cb, float(ctx.pinch_min_area))
    del Pa, pa
    if hook is not None and hasattr(K, "set_rust_hook") and hasattr(hook, "min_bend"):
        # the cap hook in Rust: no callback, and the parallel pass keeps these items
        K.set_rust_hook(np.ascontiguousarray(hook.feat.corners, float).reshape(-1, 3), float(hook.min_bend))
    if leaf_csr is not None and hasattr(K, "set_items_leaves"):
        cptr_, fptr_, fverts_, f_key_ = leaf_csr
        K.set_items_leaves(np.fromiter((ci for _, ci in items), np.int64, count=len(items)),
                           cptr_, fptr_, fverts_, f_key_,
                           [(k, fl) for k, (fl, _) in enumerate(items) if fl is not None])
    elif leaf_csr is not None:
        K.set_items_csr(*_items_csr(items, *leaf_csr))
    else:
        K.set_items(items)
    n = len(items)
    # the first pass in parallel where no Python hook is needed (the same results)
    used = K.cut_all() if hasattr(K, "cut_all") else K.cut(list(range(n)), [False] * n)
    forbid = set()
    nfb = 0
    for _ in range(max_iter):
        bad = K.bad_items([k for k in range(n) if used[k][0] or used[k][1]])
        if not bad:
            break
        redo = set(bad)
        for k in bad:
            forbid.add(k)
            for key in used[k][0]:
                K.forbid_chord(key)
                redo.update(K.items_of_face(key[0]))
        nfb += len(bad)
        ks = sorted(redo)
        for k, u in zip(ks, K.cut(ks, [k in forbid for k in ks])):
            used[k] = u
    nsharp = sum(1 for ch_, did in used if ch_ or did)
    res = K.results_csr(not shared_cap) if leaf_csr is not None else K.results()
    if hasattr(K, "take_caches"):
        # the crossing cache, sub-face ids and chord / pinch caches stay in Rust, looked
        # up when asked for (taken first: no log of the chord / pinch changes then)
        caches = K.take_caches()
        newp, newv, newpar, nid, clog, nf = K.export_lazy()
        ctx.cache = _LazyMap(ctx.cache, caches.cache_get)
        ctx.subids = _LazyMap(ctx.subids, lambda k: caches.subid_get((k[0], list(k[1]))))
        if hasattr(caches, "chord_get"):
            # the kernel's maps started from these dicts and have every entry since
            ctx.chord_cache = _LazyOptMap({}, caches.chord_get)
            ctx.pinch_cache = _LazyOptMap({}, caches.pinch_get)
    else:
        newp, newv, newpar, nid, cd, sd, clog, nf = K.export()
        ctx.cache.update(cd)
        ctx.subids.update(sd)
    del K
    if isinstance(ctx.pos, _PosList):
        ctx.pos.extend(newp)
    else:
        ctx.pos.extend(newp.tolist())
    if isinstance(ctx.phi, _PhiList):
        ctx.phi.extend(np.zeros(len(newp)))
    else:
        ctx.phi.extend([0.0] * len(newp))
    ctx.new_vertices.extend(newv)
    if isinstance(newpar, np.ndarray):
        if not isinstance(ctx.new_parents, _ParList):
            ctx.new_parents = _ParList(ctx.new_parents)
        ctx.new_parents.extend(newpar)
    else:
        ctx.new_parents.extend(newpar)
    ctx.next_id = nid
    for which, key, val in clog:
        (ctx.chord_cache if which == 0 else ctx.pinch_cache)[key] = val
    ctx.onfeat.update(nf)
    return res, nsharp, nfb


def cut_with_fallback(ctx, items, shared_cap, hk, csize, max_iter=4, P0=None, faces_of=None, leaf_csr=None):
    """Cut items [(faces, parent_leaf)].  Cells where the feature refinement (bent face
    chords, split caps) produced a non-convex piece are re-cut without it, together
    with the cells sharing those faces.  Returns ([(neg_comps, pos_comps)], n_sharp,
    n_fallback).  P0 (array of the context's first positions): cut in Rust.
    faces None in an item: the leaf's own faces (faces_of(leaf)); with leaf_csr and the
    Rust kernel the results are flat arrays (_cut_with_fallback_rs)."""
    if P0 is not None and _rust_cut_ok(ctx, hk):
        if leaf_csr is None and faces_of is not None:
            items = [(fl if fl is not None else faces_of(ci), ci) for fl, ci in items]
        return _cut_with_fallback_rs(ctx, items, shared_cap, hk, csize, P0, max_iter, leaf_csr)
    if faces_of is not None:
        items = [(fl if fl is not None else faces_of(ci), ci) for fl, ci in items]
    hook = hk[0] if hk else None
    st = hk[1] if hk else {}
    res = [None] * len(items)
    used = [None] * len(items)
    forbid = set()
    face_items = {}

    def do(k):
        faces, leaf = items[k]
        st["cell"] = leaf; st["forbid"] = k in forbid; st["did"] = False
        neg, pos, _ = ctx.cut(faces, shared_cap=shared_cap, cap_hook=hook)
        res[k] = (split_components(neg, ctx.last_pinch), split_components(pos) if shared_cap else [])
        used[k] = (list(ctx.used_chords), bool(st["did"]))

    for k, (faces, _) in enumerate(items):
        for fid, _ in faces:
            face_items.setdefault(fid, []).append(k)
        do(k)
    nfb = 0
    for _ in range(max_iter):
        bad = []
        for k in range(len(items)):
            ch, did = used[k]
            if not (ch or did):
                continue
            h = csize[items[k][1]]
            if any(_piece_bad(ctx.pos, c, h) for c in res[k][0] + res[k][1]):
                bad.append(k)
        if not bad:
            break
        redo = set(bad)
        for k in bad:
            forbid.add(k)
            for key in used[k][0]:
                ctx.forbid_chord(key)
                redo.update(face_items.get(key[0], ()))
        nfb += len(bad)
        for k in sorted(redo):
            do(k)
    nsharp = sum(1 for ch, did in used if ch or did)
    return res, nsharp, nfb


def _leaf_centres(pts, cells, cptr, fptr, fverts):
    """mean of the vertex occurrences of each leaf's faces (np.add.at column by column,
    i.e. added in order, then divided by their number; Rust: faceops.leaf_mean)"""
    cells = np.asarray(cells, np.int64)
    return _core.leaf_mean(np.ascontiguousarray(pts, float), cells,
                           np.ascontiguousarray(fptr[cptr], np.int64), np.ascontiguousarray(fverts, np.int64))


def _faces_cells(f_key, f_cell, n):
    """cells_of_face(fid) -> the cells holding face fid, in face order (as a stable sort
    by key gives them): a lookup of the first two (Rust first_two) when no face has more"""
    if (not len(f_key) or np.bincount(f_key).max() <= 2):
        k1, k2 = _core.first_two(np.ascontiguousarray(f_key, np.int64), np.ascontiguousarray(f_cell, np.int64), int(n))

        def cells_of_face(fid):
            a, b = int(k1[fid]), int(k2[fid])
            return [] if a < 0 else [a] if b < 0 else [a, b]
        cells_of_face.k12 = (k1, k2)          # for PlaneClipRs.select_cells
        return cells_of_face
    ko = _argsort_stable(f_key)
    ks = f_key[ko]

    def cells_of_face(fid):
        return f_cell[ko[np.searchsorted(ks, fid):np.searchsorted(ks, fid, side="right")]].tolist()
    return cells_of_face


def _cat_ranges(lo, hi):
    """np.concatenate([np.arange(a, b) for a, b in zip(lo, hi)]) without the loop"""
    lo = np.asarray(lo, np.int64); n = np.asarray(hi, np.int64) - lo
    if not len(n):
        return np.zeros(0, np.int64)
    return np.repeat(lo - np.concatenate([[0], np.cumsum(n)[:-1]]), n) + np.arange(int(n.sum()))


def _ptr(counts):
    """offsets of consecutive runs of the given lengths: [0, c0, c0 + c1, ...]"""
    c = np.asarray(counts, np.int64)
    out = np.zeros(len(c) + 1, np.int64)
    np.cumsum(c, out=out[1:])
    return out


class _Pieces:
    """Cut pieces [faces, parent leaf, zone] as flat arrays: piece i has the faces
    fptr[i]..fptr[i+1], face f the id key[f] and the vertices verts[vptr[f]..vptr[f+1]].
    pieces[i] is the [faces, leaf, zone] list of the Python code (built when read), so
    the cut results go from the Rust kernels to the merging and the assembly without a
    Python list per face."""

    def __init__(self, leaf, zone, fptr, key, vptr, verts):
        self.leaf = np.ascontiguousarray(leaf, np.int64)
        self.zone = np.array(np.broadcast_to(np.asarray(zone, np.int64), self.leaf.shape))
        self.fptr, self.key, self.vptr, self.verts = (np.ascontiguousarray(x, np.int64)
                                                      for x in (fptr, key, vptr, verts))

    @classmethod
    def from_lists(cls, lst):
        """from [[faces, leaf, zone], ...]"""
        return cls([pc[1] for pc in lst], [pc[2] for pc in lst], _ptr([len(pc[0]) for pc in lst]),
                   [fid for pc in lst for fid, _ in pc[0]],
                   _ptr([len(p) for pc in lst for _, p in pc[0]]),
                   [v for pc in lst for _, p in pc[0] for v in p])

    @classmethod
    def from_leaves(cls, leaves, zone, cptr, fptr, fverts, f_key):
        """uncut octree leaves (their faces as leaf_faces gives them)"""
        leaves = np.asarray(leaves, np.int64)
        occ = _cat_ranges(cptr[leaves], cptr[leaves + 1])
        return cls(leaves, zone, _ptr(cptr[leaves + 1] - cptr[leaves]), f_key[occ],
                   _ptr(fptr[occ + 1] - fptr[occ]), fverts[_cat_ranges(fptr[occ], fptr[occ + 1])])

    @classmethod
    def from_csr(cls, leaf, zone, csr):
        """from a kernel's (face ptr, face ids, vertex ptr, vertices)"""
        return cls(leaf, zone, *csr)

    def __len__(self):
        return len(self.leaf)

    def faces(self, i):
        a, b = int(self.fptr[i]), int(self.fptr[i + 1])
        vp = self.vptr[a:b + 1].tolist()
        o = vp[0]
        vs = self.verts[o:vp[-1]].tolist()
        return [(k, vs[vp[j] - o:vp[j + 1] - o]) for j, k in enumerate(self.key[a:b].tolist())]

    def __getitem__(self, i):
        return [self.faces(i), int(self.leaf[i]), int(self.zone[i])]

    def __iter__(self):
        for i in range(len(self)):
            yield self[i]

    def csr(self):
        return self.fptr, self.key, self.vptr, self.verts

    def take(self, idx):
        """the pieces idx, in that order"""
        idx = np.asarray(idx, np.int64)
        occ = _cat_ranges(self.fptr[idx], self.fptr[idx + 1])
        return _Pieces(self.leaf[idx], self.zone[idx], _ptr(self.fptr[idx + 1] - self.fptr[idx]),
                       self.key[occ], _ptr(self.vptr[occ + 1] - self.vptr[occ]),
                       self.verts[_cat_ranges(self.vptr[occ], self.vptr[occ + 1])])

    @staticmethod
    def concat(parts):
        parts = [p if isinstance(p, _Pieces) else _Pieces.from_lists(p) for p in parts]
        fo = np.cumsum([0] + [len(p.key) for p in parts])
        vo = np.cumsum([0] + [len(p.verts) for p in parts])
        return _Pieces(np.concatenate([p.leaf for p in parts] + [np.zeros(0, np.int64)]),
                       np.concatenate([p.zone for p in parts] + [np.zeros(0, np.int64)]),
                       np.concatenate([[0]] + [p.fptr[1:] + o for p, o in zip(parts, fo)]),
                       np.concatenate([p.key for p in parts] + [np.zeros(0, np.int64)]),
                       np.concatenate([[0]] + [p.vptr[1:] + o for p, o in zip(parts, vo)]),
                       np.concatenate([p.verts for p in parts] + [np.zeros(0, np.int64)]))

    def renamed(self, alias):
        """with the vertices of alias {id: id} renamed; an edge that loses its length so goes,
        and a face left with less than three vertices"""
        m = np.arange(max(int(self.verts.max(initial=0)), *alias) + 1)
        m[list(alias)] = list(alias.values())
        v = m[self.verts]
        n = np.diff(self.vptr)
        face = np.repeat(np.arange(len(n)), n)
        prev = np.arange(len(v)) - 1
        prev[self.vptr[:-1]] = self.vptr[1:] - 1
        keep = v != v[prev]
        cnt = np.bincount(face[keep], minlength=len(n))
        good = cnt >= 3
        nf = np.add.reduceat(np.append(good, False).astype(np.int64), self.fptr[:-1]) \
            if len(self) else np.zeros(0, np.int64)
        return _Pieces(self.leaf, self.zone, _ptr(nf), self.key[good], _ptr(cnt[good]), v[keep & good[face]])

    def per_vertex(self):
        """piece of each entry of verts"""
        nv = np.diff(self.vptr)
        face_piece = np.repeat(np.arange(len(self), dtype=np.int64), np.diff(self.fptr))
        return np.repeat(face_piece, nv)


def _items_csr(items, cptr, fptr, fverts, f_key):
    """cut items [(faces or None for the leaf's own faces, leaf)] as flat arrays:
    (leaves, face ptr, face ids, vertex ptr, vertices)"""
    leaf = np.fromiter((ci for _, ci in items), np.int64, count=len(items))
    own = np.fromiter((fl is None for fl, _ in items), bool, count=len(items))
    lv = _Pieces.from_leaves(leaf[own], -1, cptr, fptr, fverts, f_key)
    if own.all():
        return leaf, lv.fptr, lv.key, lv.vptr, lv.verts
    ex = _Pieces.from_lists([[fl, ci, -1] for fl, ci in items if fl is not None])
    # interleave the two in item order
    k_own = np.flatnonzero(own); k_ex = np.flatnonzero(~own)
    order = np.argsort(np.concatenate([k_own, k_ex]), kind="stable")
    return leaf, *_Pieces.concat([lv, ex]).take(order).csr()


def select_clip_cells(pc, cand, faces_of, cells_of_face, special, pts):
    """Cells cut by plane clipping (featclip): the candidates whose surroundings are
    convex, grown so that the faces they share with level-set cells come out the same
    both ways (the neighbour joins where its surroundings are convex too).  Returns
    (cells, faces): the faces where that is not so (the neighbour is not convex there)
    are cut by the level-set rule in the clipped cell as well."""
    elig = {}

    def cell_pts(c):
        P = pts[unique(np.concatenate([np.asarray(p, np.int64) for _, p in faces_of(c)]))]
        return P, 1.5 * float(np.linalg.norm(P - P.mean(0), axis=1).max())

    def eligible(c):
        e = elig.get(c)
        if e is None:
            if c in special:
                e = False
            else:
                e, _ = pc.convex_at(*cell_pts(c))
            elig[c] = e
        return e

    # the candidates in one batch (the neighbours reached below go one by one)
    cs = [c for c in dict.fromkeys(cand) if c not in special]
    for c in cand:
        if c in special:
            elig[c] = False
    if cs:
        Pr = [cell_pts(c) for c in cs]
        for c, e in zip(cs, pc.convex_many([P for P, _ in Pr], [r for _, r in Pr])):
            elig[c] = e

    compat, around = {}, {}

    def cells_at(fid):
        r = around.get(fid)
        if r is None:
            r = around[fid] = cells_of_face(fid)
        return r

    def mismatch(fid, poly):
        ok = compat.get(fid)
        if ok is None:
            ok = compat[fid] = pc.ls_compatible(fid, poly)
        return not ok

    E = set(c for c in cand if eligible(c))
    todo = sorted(E)
    while todo:
        c = todo.pop()
        for fid, poly in faces_of(c):
            others = [o for o in cells_at(fid) if o != c and o not in E]
            if others and mismatch(fid, poly) and all(eligible(o) for o in others):
                E.update(others)
                todo.extend(others)
    # Where a clipped cell shares a face with a cell that cannot be clipped and the two
    # cuts differ on it, the level-set cell takes the clipped face (below).  That works
    # for the cells kept out for their own handling (special: wall contact, splits); in a
    # cell whose surroundings are not convex its cut then makes pieces of no or negative
    # volume.  So next to such a cell the clipped cells go back to the level-set cut (the
    # edge is chamfered there as before), until no such face is left.
    dropped = 0
    polys = {}

    def poly_of(c, fid):
        d = polys.get(c)
        if d is None:
            d = polys[c] = dict(faces_of(c))
        return d[fid]

    def is_hard(fid):
        cs = cells_at(fid)
        if not any(o not in E and o not in special for o in cs):
            return False
        return any(c in E and any(o not in E for o in cs if o != c) and mismatch(fid, poly_of(c, fid))
                   for c in cs)

    # A face's state only depends on which of its cells are in E: after a removal only
    # the faces of the removed cells can change (every hard face is one of them).
    hard = set(fid for c in E for fid, _ in faces_of(c) if is_hard(fid))
    while hard:
        bad = set(c for fid in hard for c in cells_at(fid) if c in E)
        E -= bad
        dropped += len(bad)
        hard = set(fid for c in bad for fid, _ in faces_of(c) if is_hard(fid))
    mixed = set(fid for c in E for fid, poly in faces_of(c)
                if any(o not in E for o in cells_at(fid) if o != c) and mismatch(fid, poly))
    return E, mixed, dropped


def _finer_nearby(oc, cand):
    """per candidate leaf: a finer leaf centre within 0.95 of its size.  In the balanced
    tree that is a face neighbour split into finer leaves (Rust: a lookup instead of a
    KD-tree per level)."""
    if not any(oc.periodic):
        return _core.finer_face_neighbour(np.ascontiguousarray(oc.ijk, np.int64), np.ascontiguousarray(oc.lev, np.int64),
                                          [int(v) for v in oc.n], int(oc.Lmax), np.ascontiguousarray(cand, np.int64))
    c, hl = oc.centers(), oc.leaf_sizes()
    fine = np.zeros(len(cand), bool)
    for lv in np.unique(oc.lev[cand]).tolist():
        m_ = oc.lev[cand] == lv
        fl = np.nonzero(oc.lev > lv)[0]
        if not len(fl):
            continue
        hc = float(hl[cand[m_]][0])
        dd, _ = cKDTree(c[fl]).query(c[cand[m_]], distance_upper_bound=0.95 * hc)
        fine[m_] = dd < 0.95 * hc
    return fine


def _signed_distance_signs(dom, q):
    """(sdf(q) < 0, sdf(q) > 0) without the distances: the side by inside(), and a
    point exactly on the STL (distance 0, neither) by a search that stops at once"""
    ins = dom.inside(q)
    on = dom._rs.distance_below(np.ascontiguousarray(q, float), 1e-12 * dom.L) == 0.0
    return ins & ~on, ~ins & ~on


def _fluid_fraction(dom, c, h, n=6, cache=None):
    """Fluid fraction of cells (centres c, sizes h) from the trilinear interpolation of
    the signed distance at their corners, and whether the wall cuts them.
    cache: dom.point_cache() for the corner distances.  With the Rust extension only
    the cut cells' corners get their distances (a cell the wall does not cut is all
    fluid, 1, or none, 0)."""
    corners = np.array(list(itertools.product((-1, 1), repeat=3)), float)
    q = (c[:, None, :] + 0.5 * h[:, None, None] * corners[None]).reshape(-1, 3)
    t = (np.arange(n) + 0.5) / n
    T = np.array(list(itertools.product(t, t, t)))                       # sample points in [0,1]^3
    # trilinear weights of the 8 corners (corner k at (-1|1)^3 -> (0|1)^3)
    cw = (corners + 1) / 2
    W = np.prod(np.where(cw[None, :, :] > 0, T[:, None, :], 1 - T[:, None, :]), axis=2)   # (n^3, 8)
    if cache is not None:
        neg, pos = _signed_distance_signs(dom, q)
        neg, pos = neg.reshape(len(c), 8), pos.reshape(len(c), 8)
        cut = neg.any(1) & pos.any(1)
        fr = neg.any(1).astype(float)          # not cut: phi < 0 everywhere iff a corner is
        ic = np.flatnonzero(cut)
        if len(ic):
            sd = dom.sdf(q.reshape(len(c), 8, 3)[ic].reshape(-1, 3), cache=cache).reshape(len(ic), 8)
            fr[ic] = (sd @ W.T < 0).mean(1)
        return fr, cut
    sd = (dom.sdf(q) if cache is None else dom.sdf(q, cache=cache)).reshape(len(c), 8)
    phi = sd @ W.T
    return (phi < 0).mean(1), (sd.min(1) < 0) & (sd.max(1) > 0)


_CORNERS = np.array(list(itertools.product((-1, 1), repeat=3)), float)
_CUBE_EDGES = [(a, b) for a in range(8) for b in range(a + 1, 8)
               if np.abs(_CORNERS[a] - _CORNERS[b]).sum() == 2]                       # 12
_CORNER_PAIRS = np.array([(a, b) for a in range(8) for b in range(a + 1, 8)])          # 28


def _through_wall_segments(dom, A, B):
    """Segments A-B that enter the solid and leave it again through faces with opposite
    normals (they cross a wall; a corner of the solid gives normals at 90 degrees or less):
    the thickness of the wall there, along its normal (the thickest of a segment's walls;
    0 for the segments that cross none)."""
    out = np.zeros(len(A))
    seg, t, tri = dom.segment_hits(A, B)
    if not len(seg):
        return out
    T = dom.tris
    n = np.cross(T[tri, 1] - T[tri, 0], T[tri, 2] - T[tri, 0])
    n /= np.maximum(np.linalg.norm(n, axis=1), 1e-300)[:, None]
    enter = np.einsum("ij,ij->i", n, (B - A)[seg]) > 0       # outward normal along the line
    # drop repeated crossings (a line through a shared edge or vertex hits two triangles)
    keep = np.ones(len(seg), bool)
    keep[1:] = ~((seg[1:] == seg[:-1]) & (np.abs(t[1:] - t[:-1]) < 1e-9) & (enter[1:] == enter[:-1]))
    seg, n, enter, t = seg[keep], n[keep], enter[keep], t[keep]
    pair = (seg[1:] == seg[:-1]) & enter[:-1] & ~enter[1:] & (np.einsum("ij,ij->i", n[:-1], n[1:]) < -0.5)
    k = np.flatnonzero(pair)
    w = (t[k + 1] - t[k]) * np.abs(np.einsum("ij,ij->i", n[k], (B - A)[seg[k]]))
    np.maximum.at(out, seg[k], np.maximum(w, 1e-300))
    return out


# fillThinWalls: a wall thinner than this fraction of the smallest cell its passes can make is
# not split for (the cut would lose it there too)
THIN_WALL_MIN = 0.25


def _thin_wall_cells(dom, c, h, cache=None):
    """Cells (centres c, sizes h) in which a solid wall would vanish: the thickness of the wall
    (the thickest on the lines below; 0 where none would vanish):
    - no corner in the solid, and on one of 13 lines through the cell the surface is
      entered and left again with opposite normals (the two faces of a wall; a convex
      edge of the solid, poking into the cell, has its face normals at 90 degrees or less
      and does not count), or
    - some corners in the solid, but two fluid corners have such a wall between them:
      joined by fluid cell edges (a thin wall meeting another wall: a fin under a ceiling),
      or apart, on the two sides of a wall with solid corners in it (a curved wall about a
      cell thick: the cut keeps one cell, which spans the wall and joins the two sides, #91).
    cache: dom.point_cache() for the corner distances"""
    D = np.array([d for d in itertools.product((-1, 0, 1), repeat=3)
                  if any(d) and next(x for x in d if x) > 0], float)            # 13
    corners = _CORNERS
    q = (c[:, None, :] + 0.5 * h[:, None, None] * corners[None]).reshape(-1, 3)
    thr = np.repeat(1e-3 * h, 8)
    # a corner in the solid (sdf > thr) / in the fluid (sdf < -thr): its side, and no
    # wall within thr (a search that stops at thr; the distance itself is not needed)
    ins = dom.inside(q)
    off = ~(dom._rs.distance_below_each(np.ascontiguousarray(q, float), np.ascontiguousarray(thr, float)) <= thr)
    solid, fluid = ~ins & off, ins & off
    solid = solid.reshape(len(c), 8)
    # corners on the wall (within thr) are neither: two bodies touching along an edge
    # on a lattice plane would otherwise join their fluid corners through it
    fluid = fluid.reshape(len(c), 8)
    out = np.zeros(len(c))
    # the 13 lines and the corner pairs stay within 0.5 sqrt(3) h of the centre: a cell
    # farther from the STL has no crossing
    near = np.zeros(len(c), bool)
    cand = np.flatnonzero(~solid.all(1))
    if len(cand):
        _, dc, _ = dom.closest(c[cand])
        near[cand[dc <= (0.5 * np.sqrt(3) + 1e-6) * h[cand]]] = True
    idx = np.flatnonzero(near & ~solid.any(1))
    if len(idx):
        A = (c[idx][:, None, :] - 0.5 * h[idx][:, None, None] * D[None]).reshape(-1, 3)
        B = (c[idx][:, None, :] + 0.5 * h[idx][:, None, None] * D[None]).reshape(-1, 3)
        out[idx] = _through_wall_segments(dom, A, B).reshape(len(idx), len(D)).max(1)
    # corners in the solid, but two fluid corners with a wall between them: the cut keeps
    # the fluid of the cell in one cell, whether the two corners are joined by fluid cell
    # edges or apart with solid corners between them
    idx = np.flatnonzero(near & solid.any(1) & (fluid.sum(1) >= 2))
    if not len(idx):
        return out
    fl = fluid[idx]
    ci, cj = _CORNER_PAIRS[:, 0], _CORNER_PAIRS[:, 1]
    sel = fl[:, ci] & fl[:, cj]
    cell, pr = np.nonzero(sel)
    if not len(cell):
        return out
    P = c[idx][cell, None, :] + 0.5 * h[idx][cell, None, None] * corners[_CORNER_PAIRS[pr]]
    np.maximum.at(out, idx[cell], _through_wall_segments(dom, P[:, 0], P[:, 1]))
    return out


def surface_curvature(dom, feature_angle, regions=None):
    """the largest curvature of the surface at each triangle [1/m] (0 where flat), for
    curvatureRefinement.  Each edge between two triangles bends the surface by its dihedral
    angle phi (the edges sharper than feature_angle are feature edges, not curvature, and the
    open ones are left out); phi |e| / 2 e e^T of the edge direction e goes to each of its two
    triangles.  The curvature at a triangle is the largest eigenvalue of the sum of these over
    the triangle and its neighbours, over their area: 1 / R on a sphere or a cylinder of
    radius R, however they are split into triangles (strips of a cylinder, slivers next to
    large triangles).  regions: only the triangles of these regions (the others 0)."""
    T = dom.tris
    nT = len(T)
    tol = 1e-9 * dom.L
    _, vid = np.unique(np.round(T.reshape(-1, 3) / tol).astype(np.int64), axis=0, return_inverse=True)
    vid = vid.reshape(-1, 3)
    e = np.concatenate([vid[:, [0, 1]], vid[:, [1, 2]], vid[:, [2, 0]]])
    et = np.tile(np.arange(nT), 3)
    ea = np.concatenate([T[:, 0], T[:, 1], T[:, 2]])
    eb = np.concatenate([T[:, 1], T[:, 2], T[:, 0]])
    ec = np.concatenate([T[:, 2], T[:, 0], T[:, 1]])
    t = eb - ea
    elen = np.linalg.norm(t, axis=1)
    t /= np.maximum(elen, 1e-300)[:, None]
    dv = ec - ea
    dv -= (dv * t).sum(1)[:, None] * t
    dv /= np.maximum(np.linalg.norm(dv, axis=1), 1e-300)[:, None]
    _, inv, cnt = np.unique(np.sort(e, 1), axis=0, return_inverse=True, return_counts=True)
    inv = inv.ravel()
    o = np.argsort(inv, kind="stable")
    starts = np.searchsorted(inv[o], np.arange(len(cnt)))
    g = np.nonzero(cnt == 2)[0]
    i1, i2 = o[starts[g]], o[starts[g] + 1]
    # the angle between the normals (pi minus the wedge between the in-plane directions away
    # from the edge: whatever the triangles' winding)
    phi = np.pi - np.arccos(np.clip((dv[i1] * dv[i2]).sum(1), -1.0, 1.0))
    ok = (phi < np.radians(feature_angle)) & (et[i1] != et[i2])
    i1, i2, phi = i1[ok], i2[ok], phi[ok]
    w = 0.5 * phi * elen[i1]
    M = np.zeros((nT, 3, 3))
    ee = w[:, None, None] * t[i1][:, :, None] * t[i1][:, None, :]
    np.add.at(M, et[i1], ee)
    np.add.at(M, et[i2], ee)
    area = 0.5 * np.linalg.norm(np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0]), axis=1)
    # with the neighbours across those edges (not across feature edges: a flat face next to a
    # curved one keeps its 0)
    a1, a2 = et[i1], et[i2]
    Ms, As = M.copy(), area.copy()
    np.add.at(Ms, a1, M[a2]); np.add.at(Ms, a2, M[a1])
    np.add.at(As, a1, area[a2]); np.add.at(As, a2, area[a1])
    k = np.zeros(nT)
    sel = np.ones(nT, bool) if regions is None else np.isin(dom.region, regions)
    sel &= As > 0
    if sel.any():
        k[sel] = np.linalg.eigvalsh(Ms[sel] / As[sel, None, None])[:, -1]
    return np.maximum(k, 0.0)


def curvature_levels(cfg, dom, h0):
    """per triangle, the level of curvatureRefinement (0 where none): the cells whose size h
    turns the surface by at most `angle` (h * curvature <= angle in radians), up to maxLevel;
    the entry asking the highest level wins where entries overlap"""
    lv = np.zeros(len(dom.tris), np.int64)
    for c in cfg.get("curvatureRefinement") or []:
        rr = [dom.names.index(n) for n in c.get("patches", dom.names) if n in dom.names]
        if not rr:
            continue
        k = surface_curvature(dom, float(cfg["featureAngle"]), rr)
        th = np.radians(float(c["angle"]))
        with np.errstate(divide="ignore"):
            need = np.ceil(np.log2(np.maximum(h0 * k / th, 1.0)) - 1e-9)
        lv = np.maximum(lv, np.minimum(need, int(c["maxLevel"])).astype(np.int64))
    return lv


def _auto_gap_spec(cfg, sref, names=None):
    """(cells across a gap, highest level) of autoGapRefinement (true = defaults); with a
    list of entries, the highest level of all (of those that refine a patch of names, when
    given); None when no entry refines anything"""
    es = _auto_gap_entries(cfg, sref, names)
    return max(((float(e[0]), int(e[1])) for e in es), key=lambda e: e[1]) if es else None


def _auto_gap_entries(cfg, sref, names=None):
    """[(cells across a gap, highest level, patches or None for all)] of autoGapRefinement:
    true (the defaults), one object for every wall, or a list of entries each for its
    patches (v2.6.0, #122).  With names (the solids of the domain), an entry none of whose
    patches is there is left out: meshDict.unknownSolid says it is ignored, and its maxLevel
    must not set the smallest cell either (#124).  The same for the names of surfaceRefinement
    that the default maxLevel (2 above its highest level) is taken from, and its comments (#134)."""
    ag = cfg["autoGapRefinement"]
    lev = [int(v) for k, v in sref.items()
           if not _is_comment(k) and (k == "default" or names is None or k in names)] or [0]
    out = []
    for e in (ag if isinstance(ag, list) else [{} if ag is True else ag]):
        pn = e.get("patches")
        if pn is not None and names is not None and not any(n in names for n in pn):
            continue
        out.append((float(e.get("cellsAcross", 3)), int(e.get("maxLevel", max(lev) + 2)), pn))
    return out


def _interior_samples(dom, tri, spacing):
    """Centroids of a longest-edge bisection of the triangles tri (every edge <= spacing):
    one point per piece and none on an edge (a point on an edge shared with another wall
    measures a zero-width gap along that wall).  Returns (pts, triangle ids): the points of
    subdivide_triangles(dom.tris[tri], spacing)[0].mean(1), in Rust and in parallel, grouped
    by triangle in the order of tri (the order within a triangle does not depend on the
    other triangles)."""
    return dom._rs.interior_samples(np.ascontiguousarray(tri, np.int64), float(spacing))


def _gap_widths(dom, p, ti, lw, h0, nacross, eps):
    """Gap width w at wall samples p (on triangles ti, surface level lw): from each sample a
    line goes into the fluid along the normal, and the first wall it hits within nacross
    cells of level lw gives w (inf: no wall that close)."""
    wmax = nacross * h0 / 2.0 ** lw                         # wider gaps are resolved anyway
    return dom._rs.gap_widths(p, np.asarray(ti, np.int64), wmax, eps,
                              max(eps, 4.0 * dom.inside_shift))


def _tri_neighbours(dom, tri):
    """tri plus the triangles sharing a vertex with one of them."""
    V = dom.tris.reshape(-1, 3)
    tol = 1e-9 * max(dom.L, 1e-300)
    _, vid = np.unique(np.round(V / tol), axis=0, return_inverse=True)
    vid = vid.reshape(-1, 3)
    mark = np.zeros(vid.max() + 1, bool)
    mark[vid[tri].ravel()] = True
    return np.nonzero(mark[vid].any(1))[0]


def _auto_gap_samples(dom, h0, region_level, nacross, lmax, tri_sel=None):
    """Wall samples of gaps too narrow for nacross cells of the wall's surface level:
    the gap width w at a sample is measured along the wall normal into the fluid (first
    wall hit), and the level whose cells fit nacross times into w is the target (capped
    at lmax).  Returns ([(level, samples, n_unresolved)], n_unresolved): n_unresolved
    samples would need more than lmax.

    Two passes, so that only the walls at a narrow gap are sampled finely: every wall at
    half its own cell size first (a gap narrower than nacross of those cells marks its
    triangle), then the marked triangles and their neighbours at the finest spacing
    h0 / 2^lmax.  Sampling the whole STL that finely took 110 million samples (7 GB) on a
    0.3 m tank with lmax 5.  tri_sel: the triangles to sample (bool per triangle; None: all)
    - the gap is measured to any wall."""
    eps = 1e-3 * h0 / 2 ** lmax
    tri_level = region_level[dom.region]
    cand = []
    finest_coarse = None
    for lv in np.unique(tri_level if tri_sel is None else tri_level[tri_sel]):
        if lv >= lmax:
            continue
        sel = np.nonzero((tri_level == lv) if tri_sel is None else (tri_level == lv) & tri_sel)[0]
        p, ti = _interior_samples(dom, sel, h0 / 2.0 ** lv / 2)
        w = _gap_widths(dom, p, ti, tri_level[ti], h0, nacross, eps)
        cand.append(np.unique(ti[w < nacross * h0 / 2.0 ** lv]))
        if lv + 1 == lmax:
            finest_coarse = ti, w
    cand = np.concatenate(cand) if cand else np.zeros(0, np.int64)
    if not len(cand):
        return [], 0
    cand = _tri_neighbours(dom, np.unique(cand))
    if tri_sel is not None:
        cand = cand[tri_sel[cand]]
    reused = None
    if finest_coarse is not None:
        # Keep only the coarse widths of the fine pass's triangles; drop the rest of the
        # coarse pass (finest spacing over every lmax - 1 wall) before sampling again.
        coarse_ti, coarse_w = finest_coarse
        reused = coarse_w[np.isin(coarse_ti, cand)]
    finest_coarse = coarse_ti = coarse_w = p = ti = w = None
    p, ti = _interior_samples(dom, cand, h0 / 2 ** lmax)
    lw = tri_level[ti]
    if reused is None:
        w = _gap_widths(dom, p, ti, lw, h0, nacross, eps)
    else:
        # Both subdivisions list the pieces triangle by triangle, in ascending triangle
        # order (sel and cand are sorted), each triangle's the same whatever the others.
        # At the same spacing, filtering to their common parents gives identical rows.
        reuse = lw == lmax - 1
        w = np.empty(len(p))
        w[reuse] = reused
        if not reuse.all():
            fresh = ~reuse
            w[fresh] = _gap_widths(dom, p[fresh], ti[fresh], lw[fresh], h0, nacross, eps)
    return _gap_levels(p, lw, w, h0, nacross, lmax)


def _gap_levels(p, lw, w, h0, nacross, lmax):
    """Group the fine wall samples p (surface level lw, gap width w) by target level:
    ([(level, samples, n_unresolved)], n_unresolved), as _auto_gap_samples returns."""
    with np.errstate(divide="ignore"):
        need = np.ceil(np.log2(nacross * h0 / w)).astype(float)
    need = np.where(np.isfinite(w), need, -1)
    out = []
    nun = int(((need > lmax) & (need > lw)).sum())
    lev = np.minimum(need, lmax)
    for L in range(int(lw.min()) + 1, lmax + 1):
        m = (lev == L) & (L > lw)
        if m.any():
            out.append((L, p[m], nun))
    return out, nun


def _wall_into(dom, p, ti, eps):
    """unit normals of the triangles ti at the wall samples p, turned towards the fluid"""
    # unit normals per triangle, then per sample (the same rows as computing them for
    # every sample, without a (samples, 3, 3) array)
    T_ = dom.tris
    nrm = np.cross(T_[:, 1] - T_[:, 0], T_[:, 2] - T_[:, 0])
    nrm /= np.maximum(np.linalg.norm(nrm, axis=1), 1e-300)[:, None]
    nrm = nrm[ti]
    return np.where(dom.inside(p - eps * nrm)[:, None], -nrm, nrm)


def _gap_refinement_samples(dom, spacing, tg, look=None):
    """gapRefinement: the wall samples (every `spacing`) where the fluid is thinner than
    tg: (samples, n_unresolved, number of triangles sampled finely or None).

    A first look every `look` (default 2 tg; a gap up to tg + look wide counts there)
    finds the triangles at a thin gap; only those and their neighbours are sampled
    finely.  They get the samples and answers that sampling every wall finely gives
    them; a thin spot on another triangle, narrower than the first look's spacing, is
    missed.  On a 0.3 m tank with a 1 mm gap, sampling every wall finely took 42 million
    samples and 35 s, for thin samples on 84 of its 3840 triangles."""
    eps = 0.02 * spacing
    look = 2 * tg if look is None else float(look)
    cand = None
    if look >= 2 * spacing:
        p, ti = dom.samples(look, ordered=False)
        thin, _ = _thin_gap(dom, p, _wall_into(dom, p, ti, eps), tg + look, eps)
        if not thin.any():
            return np.zeros((0, 3)), 0, 0
        cand = _tri_neighbours(dom, np.unique(ti[thin]))
        p = ti = thin = None
    p, ti = dom.samples(spacing, ordered=False, triangles=cand)
    thin, nun = _thin_gap(dom, p, _wall_into(dom, p, ti, eps), tg, eps)
    return p[thin], nun, None if cand is None else len(cand)


def _thin_gap(dom, p, into, tg, eps, max_steps=512):
    """wall samples p whose fluid along `into` ends (leaves the domain) within tg.
    Marches by the distance to the STL - no wall can be closer, so none is skipped; a step
    falls back to eps only where the walk grazes another wall, and there the inside test
    still catches any wall thicker than eps.  Returns (mask, n_unresolved)."""
    # per sample, in parallel
    return dom._rs.thin_gap(np.ascontiguousarray(p, float), np.ascontiguousarray(into, float),
                            float(tg), float(eps), int(max_steps))


def _thin_gap_py(dom, p, into, tg, eps, max_steps=512):
    thin = np.zeros(len(p), bool)
    t = np.full(len(p), eps)
    act = np.nonzero(dom.inside(p + eps * into))[0]
    # one query settles most samples: no wall within the ball around the probe segment
    # [eps, tg] (the fixed steps below would all stay inside too)
    r = 0.5 * (tg - eps)
    _, d, _ = dom.closest(p[act] + (eps + r) * into[act])
    act = act[d < r]
    for k in range(1, 9):
        # a fixed step that lands outside has found a wall for sure
        out = ~dom.inside(p[act] + (k * tg / 8) * into[act])
        thin[act[out]] = True
        act = act[~out]
    for _ in range(max_steps):
        if not len(act):
            break
        q = p[act] + t[act, None] * into[act]
        out = ~dom.inside(q)
        thin[act[out]] = True
        act = act[~out]; q = q[~out]
        _, d, _ = dom.closest(q)
        t[act] += np.maximum(d, eps)
        act = act[t[act] < tg]
    return thin, len(act)


def _all_zero_leaves(dom, cls, neg, vptr, pts, fverts):
    """(leaves classified fluid with every vertex on the STL, which of them have the centre in
    the solid).  phi is 0 at every vertex of a leaf lying in a wall exactly a cell thick whose
    two faces pass through its vertices (a curved wall touching the vertex planes):
    classify_leaves keeps it as fluid (no vertex > 0), and in the wall it joins the fluid on
    the two sides (#91).  Such a leaf is solid when its centre is.  neg: per leaf, some
    vertex with phi < 0; vptr, fverts: the leaves' vertices (CSR into pts)"""
    allz = np.flatnonzero((cls < 0) & ~neg)
    if not len(allz):
        return allz, np.zeros(0, bool)
    k = vptr[allz + 1] - vptr[allz]
    occ = np.repeat(vptr[allz], k) + (np.arange(k.sum()) - np.repeat(np.cumsum(k) - k, k))
    cen = np.add.reduceat(pts[fverts[occ]], np.r_[0, np.cumsum(k)[:-1]]) / k[:, None]
    return allz, ~dom.inside(cen)


def domain_surface(cfg, log=print):
    """the domain STL (or externalFlow) as a Surface, with the sides of insidePoint"""
    from .external import domain_solids
    solids = domain_solids(cfg)[0]
    dom = Surface(solids, log=log, what="domain STL", open_ok=fill_point(cfg) is not None)
    set_inside_point(cfg, dom, log)
    return dom


def fill_point(cfg):
    """(point, its key, exclusive) of the fill that decides the sides, or None (the parity):
    insidePoint, or externalFlow.seed with method fill (external.external_solids, after
    domain_solids); exclusive: only the point's region is fluid"""
    if cfg.get("insidePoint") is not None:
        return cfg["insidePoint"], "insidePoint", False
    if cfg.get("_externalFill"):
        return cfg["externalFlow"]["seed"], "externalFlow.seed", True
    return None


def set_inside_point(cfg, dom, log=print, region_level=None):
    """with insidePoint (a surface that is not closed) or externalFlow filled from its seed:
    the sides of dom by a fill from it, down to the cells of each solid's surface level
    (flood.py).  A fill that leaves the surface stops (OpenSurfaceLeak), its path written to
    the case (cfg["_case"])."""
    fp = fill_point(cfg)
    if fp is None:
        return
    ip, what, exclusive = fp
    if region_level is None:
        sref = cfg["surfaceRefinement"]
        region_level = np.array([int(sref.get(n, int(sref.get("default", 0)))) for n in dom.names])
    from .flood import BYTES_PER_LEAF, FloodSign, OpenSurfaceLeak, estimate_leaves, write_path
    h0 = float(cfg["baseCellSize"])
    tl = np.asarray(region_level)[dom.region]
    # (its octree is made before the cell count is checked: the same limits, for its own size)
    n = estimate_leaves(dom, h0, tl)
    total, avail = _memory()
    need = n * BYTES_PER_LEAF
    gb = lambda b: f"{b / 2 ** 30:.3g} GB"
    hint = " Lower the refinement levels or use a larger baseCellSize."
    if n > _MAX_CELLS or (total and need > total):
        raise ConfigError(f"{what}: the fill from it needs about {n:.3g} cells, about {gb(need)} of memory"
                          + (f"; this machine has {gb(total)}." if total else ".") + hint)
    if avail is not None and need > avail:
        log(f"WARNING: {what}: the fill from it needs about {n:.3g} cells, about {gb(need)} of memory;"
            f" {gb(avail)} is free now." + hint)
    try:
        dom.set_flood(FloodSign(dom, ip, h0, tl, log=log, what=what, exclusive=exclusive))
    except OpenSurfaceLeak as e:
        if cfg.get("_case"):
            e.file = write_path(cfg["_case"], e.path, log)
        raise


def _fluid_sides(dom, h, regions=None, n_max=5000):
    """the sides of the solids of dom (all, or the solid ids regions) that are fluid: {solid id:
    (area fraction with fluid on one side, on both)}, from points on either side of the
    centroids of at most n_max triangles of each, weighted by area; h: the cell size of each
    solid id.  One side: by points a thousandth of h off the surface.  Both sides: by points h
    off it that no other surface parts from it: the inside of a tube or plate thinner than the
    cells, open somewhere, is no fluid the mesh could show (and close to the surface the fill
    is not sure of the side).  Solids without area are left out."""
    T = dom.tris
    out = {}
    for r in (range(len(dom.names)) if regions is None else regions):
        t = np.nonzero(dom.region == r)[0]
        t = t[np.linspace(0, len(t) - 1, min(len(t), n_max)).astype(np.int64)] if len(t) else t
        n = np.cross(T[t, 1] - T[t, 0], T[t, 2] - T[t, 0])
        a = np.linalg.norm(n, axis=1)
        t, n, a = t[a > 0], n[a > 0], a[a > 0]
        if not len(t):
            continue
        c, n = T[t].mean(1), n / a[:, None]
        hr = float(h[r])
        d = max(1e-3 * hr, 4 * dom.inside_shift)
        one = dom.inside(c + d * n) != dom.inside(c - d * n)
        both = np.ones(len(t), bool)
        for s in (d, -d):
            far = c + np.sign(s) * hr * n
            both[dom.segment_hits(c + s * n, far)[0]] = False
            both &= dom.inside(far)
        out[int(r)] = (float(a[one].sum() / a.sum()), float(a[both].sum() / a.sum()))
    return out


def _warn_fluid_both_sides(dom, h, log):
    """warn of the solids with fluid on both sides, by the fill of insidePoint / externalFlow.seed
    (the parity of a closed surface cannot give it): the mesh has no wall there (#142).  Under 2%
    of the solid's area it is the ends of open tubes and sheets"""
    lost = [(dom.names[r], both) for r, (_, both) in _fluid_sides(dom, h).items() if both >= 0.02]
    if lost:
        log("WARNING: the fluid is on both sides of " + ", ".join(f"{n!r} ({f:.0%} of its area)" for n, f in lost[:8])
            + (f" and {len(lost) - 8} more solids" if len(lost) > 8 else "") + ": the mesh has no wall there"
            " (the fill went into the body through a hole, or the point is in the body)")


def read_input(cfg, log=print):
    """the input checked and read: the meshDict validated, the domain STL read and repaired, the
    names checked, the zones built, the refinement levels and a lower bound of the cell count
    (stops with ConfigError / STLError where generate would; `cutmesh validate`)"""
    validate_config(cfg, log)
    solids, dom_types = domain_solids(cfg, log)
    ip = fill_point(cfg)
    dom = Surface(solids, log=log, what="domain STL", open_ok=ip is not None)
    del solids
    check_names(cfg, dom.names, log)
    rp = dom.repair
    if cfg["strictInput"] and ((rp["openEdges"] and ip is None) or rp["nonManifoldEdges"]):
        raise STLError(f"strictInput: the domain STL has {rp['openEdges']} open and "
                         f"{rp['nonManifoldEdges']} non-manifold edges (see the log)")
    zones = build_zones(cfg, log)
    h0 = float(cfg["baseCellSize"])
    sref = cfg["surfaceRefinement"]
    default_level = int(sref.get("default", 0))
    region_level = np.array([int(sref.get(n, default_level)) for n in dom.names])
    flevel = cfg["featureLevel"]
    if flevel is None:
        flevel = int(region_level.max())
    frf = feature_refinement(cfg)
    flevel = int(frf.get("default", flevel))          # the lines featureRefinement does not name
    regions = refinement_regions(cfg, log)
    # (an entry of no solid of the domain is ignored, with a warning: it does not set the
    # smallest cell either, #124)
    dist_levels = [int(lv) for dr in cfg["distanceRefinement"] if any(n in dom.names for n in dr["patches"])
                   for _, lv in dr["levels"]]
    frf_levels = [int(v) for k, v in frf.items()
                  if k == "default" or all(p in dom.names for p in k.split("/"))]
    curv_level = None
    if cfg.get("curvatureRefinement"):
        # the triangles curvatureRefinement takes above their surface level
        curv_level = curvature_levels(cfg, dom, h0)
        base = region_level[dom.region]
        for lv in np.unique(curv_level[curv_level > base]).tolist():
            sel = (curv_level == lv) & (curv_level > base)
            log(f"curvature refinement: {int(sel.sum())} triangles of {sorted({dom.names[r] for r in np.unique(dom.region[sel])})}"
                f" -> level {lv}")
        if not (curv_level > base).any():
            log("curvature refinement: no triangle curved enough to go above its surface level")
            curv_level = None
        else:
            curv_level = np.maximum(curv_level, base)
    ag_spec = _auto_gap_spec(cfg, sref, dom.names) if cfg.get("autoGapRefinement") else None
    Lmax = int(max([region_level.max(), flevel] + dist_levels + frf_levels
                   + ([int(curv_level.max())] if curv_level is not None else [])
                   + [max(z["surfaceLevel"], z["volumeLevel"]) for z in zones]
                   + [int(z["wallProximity"]["level"]) for z in zones if z["wallProximity"]]
                   + ([int(cfg["gapRefinement"]["level"])] if cfg.get("gapRefinement") else [])
                   + ([ag_spec[1]] if ag_spec else [])
                   + [lv for _, lv in regions]))
    hmin = h0 / 2 ** Lmax
    set_inside_point(cfg, dom, log, region_level)
    for g, _ in regions:
        if isinstance(getattr(g, "g", None), SurfaceZone):
            g.g.s.build_search(2 * hmin)        # (the cell estimate below measures distances)
    log(f"domain: {len(dom.tris)} triangles, regions {dom.names}")
    log(f"base cell {h0:g}, max level {Lmax} (smallest cell {hmin:g})")
    if dom._flood is not None:
        _warn_fluid_both_sides(dom, h0 / 2.0 ** region_level, log)
    ext = dom.bbmax - dom.bbmin
    if (cfg.get("baseMesh") or {}).get("type", "cartesian") != "cylindrical" and hmin > ext.min() * (1 + 1e-6):
        log(f"WARNING: the smallest cell ({hmin:g}) is larger than the domain in {'xyz'[int(ext.argmin())]}"
            f" ({ext.min():g}): the fluid is lost there, or everywhere")
    n_min = _min_cells(cfg, dom, zones, regions, h0, region_level,
                       cartesian=(cfg.get("baseMesh") or {}).get("type", "cartesian") != "cylindrical",
                       tri_level=curv_level)
    _check_size(n_min, log)
    if cfg.get("_levels") is not None:       # (record.py: the levels that follow from the input)
        cfg["_levels"].update(featureLevel=int(flevel), maxLevel=Lmax)
    return dict(dom=dom, dom_types=dom_types, zones=zones, h0=h0, sref=sref, region_level=region_level,
                flevel=flevel, frf=frf, regions=regions, Lmax=Lmax, hmin=hmin, n_min=n_min,
                curv_level=curv_level)


class _StageData(dict):
    """what the stages of generate() pass on: a stage takes (removes) what it changes or reads
    for the last time, uses (reads) the rest, and puts what later stages read (#120)"""

    def use(self, *names):
        v = tuple(self[n] for n in names)
        return v if len(v) > 1 else v[0]

    def take(self, *names):
        v = tuple(self.pop(n) for n in names)
        return v if len(v) > 1 else v[0]

    def put(self, scope, *names):
        self.update((n, scope[n]) for n in names if n in scope)



def _stage_input(S):
    """the input read and checked (read_input), and the layout of the base mesh"""
    cfg, log = S.use("cfg", "log")
    T = Timer(log)
    T.progress = cfg.get("_progress")
    log(f"cutmesh {__version__}")
    checks = {}                          # results of the checks, for the JSON report (report.py)
    I = read_input(cfg, log)
    T.mark("read and check the input")
    dom, dom_types, zones, h0, sref = I["dom"], I["dom_types"], I["zones"], I["h0"], I["sref"]
    region_level, flevel, frf, regions = I["region_level"], I["flevel"], I["frf"], I["regions"]
    Lmax, hmin = I["Lmax"], I["hmin"]
    curv_level = I["curv_level"]
    del I
    bm = cfg.get("baseMesh") or {}
    cyl = None
    if bm.get("type", "cartesian") == "cylindrical":
        cyls = [(c.p1, c.a, c.R) for c, _ in regions if isinstance(c, Cylinder)] + \
               [(z["geom"].p1, z["geom"].a, z["geom"].R) for z in zones if isinstance(z["geom"], Cylinder)]
        surfs = [z["geom"].s.tris for z in zones if isinstance(z["geom"], SurfaceZone)]
        cyl = CylindricalBase(bm, dom, h0, hmin, Lmax, log=log, cylinders=cyls, surfaces=surfs)
        cart_only = [k for k in ("fillThinGaps", "fillThinWalls", "thinCutCells")
                     if k in cfg.get("_given", ()) and cfg[k]]
        if cart_only:
            # #84: these split cells of the Cartesian base only
            log(f"WARNING: {', '.join(cart_only)} work on a Cartesian base only: ignored with the cylindrical"
                " base (refine narrow gaps and thin walls with surfaceRefinement / gapRefinement instead)")
        if cyl.min_base_size < hmin:
            hmin = cyl.min_base_size
            log(f"smallest cell of the cylindrical base {hmin:g}")
    elif bm.get("type", "cartesian") != "cartesian":
        raise ValueError(f"baseMesh type {bm.get('type')!r}: 'cartesian' or 'cylindrical'")

    T.mark("base mesh layout")
    # ------------------------------------------------------------ search structures
    S.put(locals(), "Lmax", "T", "checks", "curv_level", "cyl", "dom", "dom_types", "flevel", "frf", "h0",
                    "hmin", "region_level", "regions", "sref", "zones")


def _stage_sources(S):
    """search structures of the STL and the zones, and the refinement sources (surface
    levels, curvature, distance bands, narrow gaps, feature edges, zones)"""
    T, cfg, dom, h0, hmin, log, zones = S.use("T", "cfg", "dom", "h0", "hmin", "log", "zones")
    curv_level, flevel, frf, region_level = S.take("curv_level", "flevel", "frf", "region_level")
    regions, sref = S.take("regions", "sref")
    dom.build_search(2 * hmin)
    for z in zones:
        if isinstance(z["geom"], SurfaceZone):
            z["geom"].s.build_search(2 * hmin)
    for g, _ in regions:
        if isinstance(getattr(g, "g", None), SurfaceZone) and g.g.s._kd_spacing != 2 * hmin:
            g.g.s.build_search(2 * hmin)        # (a cylindrical base's smaller cells)
    check_zone_overlap(zones, 2 * hmin)
    T.mark("search structures")
    nbuf = int(cfg["bufferLayers"])
    ssrc, vsrc = [], []
    for r, name in enumerate(dom.names):
        if region_level[r] > 0:
            src = _NearSource(_core.TriMesh(np.ascontiguousarray(dom.tris[dom.region == r])).distance_below)
            ssrc.append((src, int(region_level[r]), nbuf))
    if curv_level is not None:
        # curvatureRefinement: the curved triangles at their level (above their surface's)
        base = region_level[dom.region]
        for lv in np.unique(curv_level[curv_level > base]).tolist():
            sel = np.nonzero((curv_level == lv) & (curv_level > base))[0]
            src = _NearSource(_core.TriMesh(np.ascontiguousarray(dom.tris[sel])).distance_below)
            ssrc.append((src, int(lv), nbuf))
    for dr in cfg["distanceRefinement"]:
        # bands around patches: within each distance, that level
        rr = [dom.names.index(n) for n in dr["patches"] if n in dom.names]
        if not rr:
            log(f"WARNING: distanceRefinement: none of the patches {dr['patches']} is in the domain")
            continue
        sel = np.isin(dom.region, rr)
        src = _NearSource(_core.TriMesh(np.ascontiguousarray(dom.tris[sel])).distance_below)
        for dist, lv in dr["levels"]:
            ssrc.append((_Inflated(src, dist), int(lv), nbuf))
        log(f"distance refinement around {[dom.names[r] for r in rr]}: "
            + ", ".join(f"level {int(lv)} within {float(dist):g}" for dist, lv in dr["levels"]))
    T.mark("surface sources")
    if cfg.get("autoGapRefinement"):
        for nacross, lag, pn in _auto_gap_entries(cfg, sref, dom.names):
            sel, on = None, ""
            if pn is not None:
                rr = [dom.names.index(n) for n in pn if n in dom.names]
                sel = np.isin(dom.region, rr)
                on = f" on {[dom.names[r] for r in rr]}"
            groups, nun = _auto_gap_samples(dom, h0, region_level, nacross, lag, sel)
            for lv, pts_, _ in groups:
                ssrc.append((_points_kd(pts_), lv, nbuf))
                log(f"auto gap refinement{on}: {len(pts_)} wall samples -> level {lv}")
            if nun:
                log(f"auto gap refinement{on}: {nun} wall samples in gaps narrower than {nacross:g} cells"
                    f" of level {lag} (raise maxLevel to resolve them)")
    T.mark("auto gap refinement")
    gr = cfg.get("gapRefinement")
    if gr:
        # fluid thinner than `thickness` (slot tips, narrow channels): refine its walls to `level`
        lg = int(gr["level"])
        tg = float(gr["thickness"])
        p, nun, ncand = _gap_refinement_samples(dom, h0 / 2 ** lg, tg)
        if ncand is not None:
            log(f"gap refinement: walls near fluid thinner than {tg:g} on {ncand} of {len(dom.tris)}"
                f" triangles (a first look every {2 * tg:g})")
        if nun:
            log(f"gap refinement: {nun} wall samples not resolved (walk along a wall)")
        if len(p):
            ssrc.append((_points_kd(p), lg, nbuf))
        log(f"gap refinement: {len(p)} wall samples where the fluid is thinner than {tg:g} -> level {lg}")
    T.mark("gap refinement")
    seg, seg_reg = dom.feature_edges(cfg["featureAngle"], with_regions=True)
    dom_feat = FeatureSet(seg, L=dom.L)
    # Concave edges (the solid juts into the fluid) are chamfered by the cut, unlike convex
    # ones (the chord / cap hooks bend the cut through them, which would make the cell
    # non-convex here).  A vertex snapped onto the edge keeps it: those vertices may come
    # from farther, as long as the octree cells stay valid.
    dom_ccv = FeatureSet(dom.feature_edges(cfg["featureAngle"], concave_only=True), L=dom.L) \
        if float(cfg["concaveSnapMax"]) > float(cfg["featureSnapMax"]) else None
    if len(seg):
        # the level of each line: featureRefinement by its solid ("wing": the sharp edges
        # within it) or its pair of solids ("wing/fuselage": the line between them), else
        # its default (featureLevel)
        seg_lv = np.full(len(seg), flevel, np.int64)
        if frf:
            names = list(dom.names)
            key_lv = {}
            for k, lv in frf.items():
                if k == "default":
                    continue
                parts = k.split("/")
                if len(parts) == 1 and parts[0] in names:
                    key_lv[(names.index(parts[0]),) * 2] = int(lv)
                elif len(parts) == 2 and all(p in names for p in parts):
                    a, b = sorted(names.index(p) for p in parts)
                    key_lv[(a, b)] = int(lv)
            rr = np.sort(seg_reg, axis=1)
            for (a, b), lv in key_lv.items():
                seg_lv[(rr[:, 0] == a) & (rr[:, 1] == b)] = lv
        for lv in sorted(set(seg_lv.tolist()) - {0}):
            s_ = seg[seg_lv == lv]
            src = _NearSource(_core.SegSet(np.ascontiguousarray(s_, float)).distance_below)
            ssrc.append((src, int(lv), nbuf))
            log(f"feature edges: {len(s_)} segments -> level {lv}")
    for z in zones:
        if z["surfaceLevel"] > 0:
            src = _NearSource(_zone_distance_below(z["geom"]))
            ssrc.append((src, z["surfaceLevel"], nbuf))
        wp = z["wallProximity"]
        if wp:
            # the zone surface closer than `distance` to the STL: refine to `level` there only
            # (an interface a fraction of a cell off a wall needs cells finer than the gap)
            lw = int(wp["level"])
            p, _ = _samples_set(z["geom"], h0 / 2 ** lw / 2)
            _, d, _ = dom.closest(p)
            p = p[d < float(wp["distance"])]
            if len(p):
                ssrc.append((_points_kd(p), lw, int(wp.get("bufferLayers", nbuf))))
            log(f"zone '{z['name']}': {len(p)} surface samples within {float(wp['distance']):g} of the STL"
                f" -> level {lw}")
        if z["volumeLevel"] > 0:
            g_ = z["geom"]
            vsrc.append((LevelSet(g_.refine_sdf, g_.refine_below) if isinstance(g_, SurfaceZone) else g_.sdf,
                         z["volumeLevel"], nbuf))
    for g, lv in regions:
        vsrc.append((g.sdf, lv, nbuf))
    T.mark("feature edges and zone sources")
    S.put(locals(), "dom_ccv", "dom_feat", "ssrc", "vsrc")


def _stage_octree(S):
    """the octree refined to the sources (the root grid, then near the STL, thin gaps,
    thin walls and thin cut cells)"""
    T, cfg, dom, h0, log = S.use("T", "cfg", "dom", "h0", "log")
    Lmax, cyl, ssrc, vsrc = S.take("Lmax", "cyl", "ssrc", "vsrc")
    T("geometry / search structures")

    # ------------------------------------------------------------ octree
    def keep_fn(c, hd):
        out = ~dom.inside(c)
        far = ~dom.approx_below(c, np.nextafter(hd + dom._rmax, np.inf))     # approx > hd + rmax
        return ~(out & far)
    # cells split in the last fillThinWalls pass (0: the passes ended before the last one,
    # or none) or not split for a wall too thin: walls may be left that more passes would keep
    # (a hint for the leak check)
    walls_last_pass = 0
    if cyl is not None:
        oc = cyl
        oc.refine(ssrc, vsrc, log=lambda s: log(s), keep_fn=keep_fn, mark=T.mark)
    else:
        pad = int(cfg["padding"])
        lo = dom.bbmin - pad * h0
        n = np.ceil((dom.bbmax - dom.bbmin) / h0 + 2 * pad).astype(int)
        nfill_g = int(cfg["fillThinGaps"])
        nfill_w = int(cfg["fillThinWalls"])
        oc = Octree(lo, h0, n, Lmax + max(1 if nfill_g else 0, nfill_w))
        log(f"root grid {n.tolist()}")
        T.mark("root grid")
        oc.refine(ssrc, vsrc, log=lambda s: log(s), keep_fn=keep_fn, mark=T.mark)
        sgn = np.array(list(itertools.product((-1, 0, 1), repeat=3)), float)   # 27 points
        corner = np.all(sgn != 0, axis=1)
        # The passes below take the signed distance at the corners of cells: neighbouring
        # cells share many of them, bit for bit, and the passes test the same cells
        # again.  Distances kept by point (the same values, fewer queries).
        sd_cache = dom.point_cache()
        # near the STL (approx_below at 0.9 h + rmax), per leaf, kept through the
        # splits: a leaf's answer depends on the leaf alone (-1: not asked yet)
        near_v = None

        def near_leaves(sel):
            """approx_below for the leaves sel, asking only those not asked before"""
            nonlocal near_v
            if near_v is None or len(near_v) != len(oc.lev):
                near_v = np.full(len(oc.lev), -1, np.int8)
            todo = sel[near_v[sel] < 0]
            near_v[todo] = dom.approx_below(oc.centers(todo), 0.9 * oc.leaf_sizes(todo) + dom._rmax)
            return near_v[sel] > 0

        def follow_split():
            """carry near_v over a split (oc.track() before it)"""
            nonlocal near_v
            if near_v is not None:
                nv = np.full(len(oc.lev), -1, np.int8)
                nv[:len(oc.src)] = near_v[oc.src]
                near_v = nv
        too_thin = 0
        n_old = 0      # after a pass: the leaves before this index were tested there, unsplit
        for it in range(max(nfill_g, nfill_w)):
            near = oc.lev < oc.Lmax
            # a leaf tested in the pass before and left unsplit gives the same answer
            # (the tests depend on the cell alone, and they only drop out pass by pass)
            near[:n_old] = False
            ni = np.flatnonzero(near)                 # centres and sizes of these leaves only
            near[ni] = near_leaves(ni)
            T.mark("near the STL")
            mark = np.zeros(len(oc.lev), bool)
            nh = nw = 0
            if it < nfill_g:
                # fluid thinner than the cell between its corners (a gap passing between
                # the vertex planes): no corner is in the fluid, so the cut would drop the
                # cell and close the gap there.  One level beyond Lmax.
                cand = np.nonzero(near & (oc.lev <= Lmax))[0]
                q = (oc.centers(cand)[:, None, :] + 0.5 * oc.leaf_sizes(cand)[:, None, None] * sgn[None]).reshape(-1, 3)
                ins = dom.inside(q).reshape(len(cand), 27)
                hole = ~ins[:, corner].any(1) & ins[:, ~corner].any(1)
                mark[cand[hole]] = True
                nh = int(hole.sum())
                T.mark("thin gaps")
            if it < nfill_w:
                # a solid wall inside the cell with no corner in the solid vanishes: the
                # fluid on both sides joins (a bypass).  Split until a corner lands in it.
                # A wall far thinner than the smallest cell the passes left can make would
                # be lost all the same: splitting for it only leaves tiny, skewed cells
                cand = np.nonzero(near)[0]
                hc = oc.leaf_sizes(cand)
                width = _thin_wall_cells(dom, oc.centers(cand), hc)
                wall = width > THIN_WALL_MIN * hc / 2 ** (nfill_w - it)
                too_thin += int(((width > 0) & ~wall).sum())
                mark[cand[wall]] = True
                nw = int(wall.sum())
                if it == nfill_w - 1:
                    walls_last_pass = nw
                T.mark("thin walls")
            if not mark.any():
                break
            oc.track()
            oc.split(mark)
            oc.balance(lambda s: None)
            n_old = len(oc.src)
            follow_split()
            oc.untrack()
            T.mark("splits")
            log(f"thin gaps / walls: split {nh} cells with fluid inside but no fluid corner,"
                f" {nw} with a solid wall inside but no solid corner")
        if too_thin:
            walls_last_pass += too_thin
            log(f"thin walls: {too_thin} cells not split (the wall in them is thinner than {THIN_WALL_MIN:g} x the"
                " smallest cell fillThinWalls can make: it would vanish there too)")
        n_tc = int(cfg["thinCutCells"])
        thr = float(cfg["thinCutFraction"])
        nsplit = 0
        cand_old = None    # candidates of the pass before (they depend on the cell alone)
        for it in range(n_tc):
            # A cut cell keeping little fluid next to finer cells: its centre sits on the
            # wall, far from the plane of the finer cells' centres, and the faces between
            # them are strongly non-orthogonal.  Split it: the level transition moves off
            # the wall, into whole cells.
            near = oc.lev < Lmax
            if cand_old is not None:
                near[:len(cand_old)] = False           # unsplit leaves: as in the pass before
            ni = np.flatnonzero(near)
            near[ni] = near_leaves(ni)
            T.mark("near the STL")
            cand = np.nonzero(near)[0]
            fr, cut = _fluid_fraction(dom, oc.centers(cand), oc.leaf_sizes(cand), cache=sd_cache)
            cand = cand[cut & (fr > 0) & (fr < thr)]
            if cand_old is not None:                   # the unsplit leaves come first
                cand = np.concatenate([np.flatnonzero(cand_old), cand])
            is_cand = np.zeros(len(oc.lev), bool)
            is_cand[cand] = True
            T.mark("thin cut cells: fluid fraction")
            fine = _finer_nearby(oc, cand)
            T.mark("thin cut cells: finer neighbours")
            mark = np.zeros(len(oc.lev), bool)
            mark[cand[fine]] = True
            if not mark.any():
                break
            nsplit += int(mark.sum())
            oc.track()
            oc.split(mark)
            oc.balance(lambda s: None)
            cand_old = is_cand[oc.src]
            T.mark("splits")
            follow_split()
            oc.untrack()
        if n_tc:
            log(f"thin cut cells at level transitions: split {nsplit}")
        sd_cache = near_v = None
    T(f"octree ({len(oc.lev)} leaves)")
    S.put(locals(), "oc", "walls_last_pass")


def _stage_cells(S):
    """the polyhedral cells of the octree's leaves"""
    T, dom, hmin, log = S.use("T", "dom", "hmin", "log")
    oc = S.take("oc")
    ssrc = vsrc = None                  # done with them (memory: the samples' KD-trees)
    leaves_total = len(oc.lev)
    sides_known = dom._flood is not None or not (dom.repair["openEdges"] or dom.repair["nonManifoldEdges"])
    if type(oc) is Octree and sides_known:
        # The leaves outside the domain and far from the STL make no part of the mesh: left
        # out before their cells are built (a slender pipe askew to the axes fills a few
        # percent of its box, #185).  Kept: every leaf at a vertex that _stage_level_set
        # calls near the STL (within sqrt(3) x the largest cell there, twice this leaf at
        # most, + hmin), which includes the neighbours of all the cells the surface touches.
        # Not on a surface whose rays give wrong sides far from it (through a hole).
        drop = np.flatnonzero(~dom.inside(oc.centers()))
        reach = 1.01 * (2.5 * np.sqrt(3) * oc.leaf_sizes(drop) + hmin) + dom._rmax
        drop = drop[~dom.approx_below(oc.centers(drop), reach)]
        if len(drop):
            keep = np.ones(leaves_total, bool)
            keep[drop] = False
            oc.keep(keep)
            log(f"left out {len(drop)} of {leaves_total} leaves: outside, away from the STL")
        drop = keep = reach = None
        T.mark("leaves outside")
    M = oc.build_cells()
    T.mark("build cells")
    nleaf = len(M["cell_size"])
    pts = M["points"]
    hanging = M["hanging"]
    hang_par = M["hang_par"]
    hang_size = M["hang_size"]
    csize = M["cell_size"]
    cvid = M["corner_vid"]
    f_cell, f_key, fptr, fverts, cptr = (M["face_cell"], M["face_key"], M["fptr"],
                                         M["fverts"], M["cell_fptr"])
    fn = np.diff(fptr)
    cvol = M["cell_volume"]
    vh_min, vh_max = _core.corner_minmax(len(pts), np.ascontiguousarray(cvid, np.int64),
                                         np.ascontiguousarray(csize, float))
    lone = ~np.isfinite(vh_min)       # not a cell corner (vertices added at block interfaces)
    if lone.any():
        fc_ = np.repeat(csize[f_cell], fn)
        m_ = lone[fverts]
        np.minimum.at(vh_min, fverts[m_], fc_[m_])
        np.maximum.at(vh_max, fverts[m_], fc_[m_])
    del cvid, M
    T(f"polyhedral cells ({len(pts)} points)")
    oc = M = cvid = None                # the octree's leaves and the cell build: done
    S.put(locals(), "cptr", "csize", "cvol", "f_cell", "f_key", "fn", "fptr", "fverts", "hang_par",
                    "hang_size", "hanging", "leaves_total", "nleaf", "pts", "vh_max", "vh_min")


def _stage_level_set(S):
    """per-leaf helpers, and the level set of the STL at the points"""
    T, cfg, cptr, dom, f_key, fptr, fverts = S.use("T", "cfg", "cptr", "dom", "f_key", "fptr", "fverts")
    h0, hmin, pts, vh_max = S.use("h0", "hmin", "pts", "vh_max")
    def leaf_faces(ci):
        a, b = int(cptr[ci]), int(cptr[ci + 1])
        fp = fptr[a:b + 1].tolist()              # one conversion per cell, not per face
        o = fp[0]
        vs = fverts[o:fp[-1]].tolist()
        return [(k, vs[fp[j] - o:fp[j + 1] - o]) for j, k in enumerate(f_key[a:b].tolist())]

    def face_signs(phi):
        """per face: the number of vertices with phi < 0, > 0 and == 0"""
        return _core.face_sign_counts(np.ascontiguousarray(phi, float), fptr, fverts)

    def cell_any(m):
        """per leaf: some of its faces in the face mask m"""
        return _core.seg_any(np.ascontiguousarray(m, bool), np.ascontiguousarray(cptr, np.int64))

    def classify_leaves(phi, leaves, signs=None):
        """-1 all vertices <= 0, +1 all >= 0 (and some > 0), 0 straddling.  signs:
        face_signs(phi) if known."""
        nneg, npos, _ = face_signs(phi) if signs is None else signs
        cn = cell_any(nneg > 0)[leaves]
        cp_ = cell_any(npos > 0)[leaves]
        return np.where(~cp_, -1, np.where(~cn, 1, 0))

    # ------------------------------------------------------------ level sets + snapping
    alpha = float(cfg["snapTolerance"])
    free_hang = cfg["hangingSnap"] == "free"
    near = dom.approx_below(pts, np.sqrt(3) * vh_max + dom._rmax + hmin)
    phi_d = dom.sdf(pts, exact_mask=near, far_value=dom.L, exact_within=alpha * h0 + 2 * hmin)
    T.mark("level set of the STL")
    S.put(locals(), "alpha", "cell_any", "classify_leaves", "face_signs", "free_hang", "leaf_faces", "near",
                    "phi_d")


def _stage_snap(S):
    """the points snapped onto the STL, its feature edges and the zones (passes that undo
    the snaps breaking cells)"""
    T, cfg, cptr, csize, dom, dom_ccv = S.use("T", "cfg", "cptr", "csize", "dom", "dom_ccv")
    dom_feat, fptr, fverts, h0, hmin, log = S.use("dom_feat", "fptr", "fverts", "h0", "hmin", "log")
    phi_d, pts, zones = S.use("phi_d", "pts", "zones")
    alpha, free_hang, hang_par, hang_size = S.take("alpha", "free_hang", "hang_par", "hang_size")
    hanging, near, vh_max, vh_min = S.take("hanging", "near", "vh_max", "vh_min")
    movable = ~hanging
    tol_v = alpha * vh_min
    tol_f = float(cfg["featureSnapTolerance"]) * vh_min
    tol_f2 = np.maximum(float(cfg["featureSnapMax"]) * vh_min, tol_f)
    tol_cc = np.maximum(float(cfg["concaveSnapMax"]) * vh_min, tol_f2)
    # not for the parents of hanging vertices: those follow, off the wall, into thin wedges
    hp_ = hang_par[hanging].ravel()
    tol_cc[hp_[hp_ >= 0]] = tol_f2[hp_[hp_ >= 0]]
    snapped = np.zeros(len(pts), bool)
    far_snap = np.zeros(len(pts), bool)    # snapped onto a feature from beyond tol_f
    ccv_far = np.zeros(len(pts), bool)     # of those, onto a concave feature edge
    slide_far = np.zeros(len(pts), bool)   # wall vertices slid onto a concave edge from beyond tol_f
    no_far = np.zeros(len(pts), bool)      # far snaps that broke a cell: not allowed
    free_snap = np.zeros(len(pts), bool)   # hanging vertices projected freely onto a surface
    no_free = np.zeros(len(pts), bool)     # free projections that broke a cell: not allowed
    strip_v = np.zeros(len(pts), bool)     # on a strip between two feature edges: not snapped (#101)
    msgs = []
    leaf_vptr_full = np.ascontiguousarray(fptr[cptr], np.int64)

    def leaf_any(m):
        """per leaf: some vertex of its faces in the mask m"""
        return _core.leaf_any(np.ascontiguousarray(m, bool), leaf_vptr_full, fverts)

    def leaf_lost(a, b, c):
        """leaf_any(a) & ~leaf_any(b) & leaf_any(c)"""
        return _core.leaf_lost(np.ascontiguousarray(a, bool), np.ascontiguousarray(b, bool),
                               np.ascontiguousarray(c, bool), leaf_vptr_full, fverts)

    def leaf_verts(lost, vmask=None):
        """the vertices of the leaves in lost (those in vmask), sorted, once each"""
        return _core.leaf_vertices(np.ascontiguousarray(lost, bool), leaf_vptr_full, fverts,
                                   None if vmask is None else np.ascontiguousarray(vmask, bool))

    def face_lost_verts(a, b, c):
        """the vertices in a of the octree faces with a vertex in a, none in b and one in c"""
        fl = np.flatnonzero(np.logical_or.reduceat(a[fverts], fptr[:-1])
                            & ~np.logical_or.reduceat(b[fverts], fptr[:-1])
                            & np.logical_or.reduceat(c[fverts], fptr[:-1]))
        if not len(fl):
            return np.zeros(0, np.int64)
        v = np.unique(fverts[_cat_ranges(fptr[fl], fptr[fl + 1])])
        return v[a[v]]

    def side_width(kv, side):
        """the thickness of the fluid (side -1) / solid (side 1) at the vertices kv
        (_side_width); returns (off, nearest wall point, direction, width) for the
        vertices off the wall.  For the solid: on a boundary plane (a fin meeting it) the
        samples lie in the plane, where inside / outside is no answer, so a vertex without a
        width is measured again a hair off it (each way along the axes), the least width
        found (#144)"""
        off, cpk, dirk, width = _side_width(dom, pts[kv], vh_min[kv], side)
        re_ = np.flatnonzero(np.isinf(width)) if side > 0 else ()
        for ax in range(6) if len(re_) else ():
            k_ = kv[off][re_]
            q = pts[k_].copy()
            q[:, ax % 3] += (1e-3 if ax < 3 else -1e-3) * vh_min[k_]
            o2, _, _, w2 = _side_width(dom, q, vh_min[k_], side)
            w_ = np.full(len(re_), np.inf)
            w_[o2] = w2
            width[re_] = np.minimum(width[re_], w_)
        return off, cpk, dirk, width

    near_cache = []       # _nearest_in answers, shared by the snapping attempts

    def on_strip(feat, p, cp, d, lim):
        """the points p (feature foot points cp at distances d) on a strip between two
        feature edges narrower than the reach lim: another edge on the other side within
        lim.  On the end face of a wall thinner than the cell, a vertex snapped onto either
        edge takes the strip with it, and the wall's end vanishes into the cell on the other
        side (#101): such a vertex stays (neither onto a feature edge, the surface nor a
        concave feature edge)."""
        u = (cp - p) / np.maximum(d, 1e-300)[:, None]
        c2, _ = feat.closest(p - u * lim[:, None])
        w = c2 - p
        dw = np.linalg.norm(w, axis=1)
        return (d > 1e-9 * hmin) & (dw < lim) & (np.einsum("ij,ij->i", w, u) < -0.5 * dw)

    def snap_features(feat, phi, label, concave=None):
        """corners first, then feature edges, then (farther) the concave feature edges;
        moved vertices get phi = 0.  Returns the ids of the vertices now on the features."""
        nc = 0
        if feat is None or feat._kd is None:
            return np.zeros(0, np.int64)
        phi0 = phi.copy()
        on = []
        lim = np.where(no_far, tol_f, tol_f2)
        if len(feat.corners):
            # a vertex within lim of a corner (on the surface) is within lim of the surface
            d, j = _nearest_in(pts, np.abs(phi) < 2 * float(lim.max()) + hmin, feat.corners, near_cache)
            for ci_, (dd, jj) in enumerate(zip(d.tolist(), j.tolist())):
                if movable[jj] and not snapped[jj] and dd < lim[jj]:
                    far_snap[jj] = dd >= tol_f[jj]
                    pts[jj] = feat.corners[ci_]; phi[jj] = 0.0; snapped[jj] = True; nc += 1
                    on.append(jj)
        sel = np.nonzero(movable & ~snapped & (np.abs(phi) < 2 * tol_f2 + hmin))[0]
        cp, d = feat.closest(pts[sel])
        ok = d < lim[sel]
        sel, cp, d = sel[ok], cp[ok], d[ok]
        if len(sel):
            # (in the solid or on the surface only: at the mouth of a fluid gap the thin-gap
            # rule below keeps the gap open)
            st = on_strip(feat, pts[sel], cp, d, lim[sel]) & (phi[sel] >= 0)
            # a strip narrower than the cell, not only than the reach, in a solid wall thinner
            # than the cell (a fin's end on the floor, 0.6 cells wide: snapped onto one edge,
            # the fin is gone in the cell beyond, #144)
            wide = np.flatnonzero(~st & (phi[sel] > 0))
            if len(wide):
                wide = wide[on_strip(feat, pts[sel[wide]], cp[wide], d[wide], vh_min[sel[wide]])]
            if len(wide):
                o_, _, _, w_ = side_width(sel[wide], 1.0)
                thin_ = np.zeros(len(wide), bool)
                thin_[o_] = np.isfinite(w_)
                st[wide[thin_]] = True
            if feat is dom_feat:
                strip_v[sel[st]] = True
            sel, cp, d = sel[~st], cp[~st], d[~st]
        far_snap[sel] = d >= tol_f[sel]
        pts[sel] = cp; phi[sel] = 0.0; snapped[sel] = True
        msgs.append(f"snapped {nc} vertices to {label} corners, {len(sel)} to {label} feature edges")
        res = [np.array(on, np.int64), sel]
        if concave is not None and concave._kd is not None:
            # the vertex in the solid wedge goes onto its edge (a fluid vertex there would
            # flatten the cell holding the wedge, and the cut would still chamfer it); of
            # the solid vertices only the nearest to its foot point, and none where a
            # vertex lies already, so no two vertices land on one point
            lim = np.where(no_far, tol_f, tol_cc)
            cand = movable & ~snapped & ~strip_v & (phi > 0) & (phi < 2 * tol_cc + hmin)
            c_sel, c_X, c_d = [], [], []
            if len(concave.corners):
                d, j = _nearest_in(pts, np.abs(phi) < 2 * float(lim.max()) + hmin, concave.corners, near_cache)
                for X, dd, jj in zip(concave.corners, d.tolist(), j.tolist()):
                    if cand[jj] and dd < lim[jj]:
                        c_sel.append(jj); c_X.append(X); c_d.append(dd); cand[jj] = False
            c_X = np.reshape(c_X, (-1, 3))
            sel = np.nonzero(cand)[0]
            cp, d = concave.closest(pts[sel])
            ok = d < lim[sel]
            if ok.any():
                dn, _ = cKDTree(pts[sel[ok]]).query(cp[ok])       # nearest solid candidate
                # a vertex there already (or a corner snap of this pass): the nearer of the two
                d0, _ = _nearest_in(pts, np.abs(phi) < hmin, cp[ok], near_cache)
                if len(c_X):
                    d0 = np.minimum(d0, cKDTree(c_X).query(cp[ok])[0])
                ok[ok] = (d[ok] <= dn * (1 + 1e-9)) & (d0 > 1e-6 * hmin)
            sel, cp, d = sel[ok], cp[ok], d[ok]
            _, first = np.unique(np.round(cp / (1e-6 * hmin)).astype(np.int64), axis=0, return_index=True)
            sel = np.concatenate([np.array(c_sel, np.int64), sel[first]])
            cp = np.concatenate([c_X, cp[first]])
            d = np.concatenate([np.array(c_d, float), d[first]])
            # A cell that loses its last solid vertex through these snaps (the earlier
            # feature snaps of this pass included, by the signs before them) keeps no solid:
            # right at a wedge of a thick solid, but a solid thinner than the reach (a post
            # or fin narrower than ~1.5 cells) would vanish there.  Those are not snapped.
            gone = (phi0 > 0) & (phi <= 0)
            gone[sel] = True
            lost = leaf_lost(gone, (phi0 > 0) & ~gone, phi0 < 0)
            nthin = 0
            if lost.any():
                at = np.isin(sel, leaf_verts(lost))
                off, _, _, width = side_width(sel[at], 1.0)
                thin = np.zeros(len(sel), bool)
                thin[np.nonzero(at)[0][off]] = np.isfinite(width)
                sel, cp, d = sel[~thin], cp[~thin], d[~thin]
                nthin = int(thin.sum())
            far_snap[sel] = ccv_far[sel] = d >= tol_f[sel]
            pts[sel] = cp; phi[sel] = 0.0; snapped[sel] = True
            n0 = int(np.isin(sel, c_sel).sum())
            msgs.append(f"snapped {n0} more vertices to the ends and {len(sel) - n0} to the concave"
                        f" {label} feature edges ({nthin} not: the solid there is thinner than 1.5 cells)")
            res.append(sel)
        return np.concatenate(res)

    # Far feature snaps (tol_f .. tol_f2) and free projections of hanging vertices are
    # kept only where the octree cells stay valid after all vertices (including the
    # hanging ones) have moved; otherwise they are forbidden for the vertices of the
    # broken cells, and those vertices and the ones of the cells around them are snapped
    # again (the other vertices keep where the pass put them).
    pts0 = pts.copy(); phi_d0 = phi_d.copy()
    hp2 = np.where(hanging[:, None], hang_par, -1)
    # the hanging vertices by constraint size, coarsest first (ascending ids within a size)
    h_idx = np.flatnonzero(hanging)
    h_idx = h_idx[np.argsort(-hang_size[h_idx], kind="stable")]
    h_lev = np.flatnonzero(np.diff(hang_size[h_idx])) + 1
    h_lev = np.concatenate([[0], h_lev, [len(h_idx)]]).tolist() if len(h_idx) else [0]
    # the features of the conforming zones (the same for every pass)
    zone_feats = []
    for z in zones:
        g = z["geom"]
        if not z["conforming"]:
            zone_feats.append(None)
        elif isinstance(g, Cylinder):
            zone_feats.append(FeatureSet(cylinder_features(g, hmin / 4), L=g.L))
        else:
            zone_feats.append(FeatureSet(g.s.feature_edges(cfg["featureAngle"]), L=g.L))
    movable_all = movable
    redo = None                    # vertices snapped again in this pass (None: all)
    onf_d = np.zeros(len(pts), bool)                       # on the STL features
    onf_z = [np.zeros(len(pts), bool) for _ in zones]      # on the zones' features
    phi_z = None
    nredo = []
    for attempt in range(5):
        if attempt:
            pts[redo] = pts0[redo]; phi_d[redo] = phi_d0[redo]
            for a_ in (snapped, far_snap, free_snap, ccv_far, slide_far, strip_v, onf_d, *onf_z):
                a_[redo] = False
            movable = movable_all & redo
            n_msgs = len(msgs)
        # ---- 1) regular (non-hanging) vertices: features, then surfaces
        onf_d[snap_features(dom_feat, phi_d, "STL", dom_ccv)] = True
        # (a vertex on a strip between two feature edges stays, also off the surface: onto
        # the surface it would go onto one of the edges)
        snap = movable & ~snapped & ~strip_v & (np.abs(phi_d) < tol_v) & (phi_d != 0)
        # A cut cell must keep a vertex on either side.  In a fluid gap (a solid wall)
        # about one cell thick the cell's vertices on that side can all lie near the two
        # walls; snapping them all would leave the cell without fluid (the gap closes) or
        # without solid (the wall vanishes: a bypass).  There they go to the middle instead.
        for side, label in ((-1.0, "fluid vertices to the middle of thin gaps"),
                            (1.0, "solid vertices to the middle of thin walls")):
            on = side * phi_d > 0
            # the vertices that stay on this side: not snapped, and not hanging (a hanging
            # vertex follows its parents and then slides onto a surface within tol_v): it
            # stays only off the surface by tol_v with a parent that stays (#101: at a level
            # transition along a thin wall the hanging vertices of the finer cells, under a
            # snapped parent, ended on the wall too and the wall vanished)
            stay = on & ~snap & ~hanging
            if h_idx.size:
                par = hang_par[h_idx]
                keep_p = (stay[par] & (par >= 0)).any(1)
                stay[h_idx] = on[h_idx] & (np.abs(phi_d[h_idx]) >= tol_v[h_idx]) & keep_p
            lost = leaf_lost(on, stay, -side * phi_d > 0)
            # a face too, across a thin wall, can lose its last solid vertex while its cell
            # keeps one on another face: the wall vanishes in that face (where a fin meets a
            # boundary face: #144); its other vertices may lie on the surface
            fv = face_lost_verts(on, stay, ~on) if side > 0 else np.zeros(0, np.int64)
            if not lost.any() and not len(fv):
                continue
            kv = leaf_verts(lost, on) if lost.any() else np.zeros(0, np.int64)
            if len(fv):
                kv = np.union1d(kv, fv)
            # thickness of this side; where it is not within 1.5 cells, the snap removes a
            # sliver as intended (vertices on the wall: dropping that side is right)
            off, cpk, dirk, width = side_width(kv, side)
            kv = kv[off]
            thin = np.isfinite(width)
            # vertices that would have to move too far are snapped as usual (left close to
            # a wall unsnapped, they cut skewed slivers)
            mid = cpk + 0.5 * np.where(thin, width, 0.0)[:, None] * dirk
            mv = thin & (np.linalg.norm(mid - pts[kv], axis=1) < 0.4 * vh_min[kv])
            if redo is not None:
                mv &= redo[kv]            # the vertices kept from the pass before stay
            j = kv[mv]
            snap[j] = False
            pts[j] = mid[mv]
            phi_d[j] = dom.sdf(pts[j])
            snapped[j] = True
            msgs.append(f"thin gaps / walls: moved {int(mv.sum())} {label}"
                        f" (their cells would lose the last vertex on that side when snapped)")
        cp, _, _ = dom.closest(pts[snap])
        pts[snap] = cp
        phi_d[snap] = 0.0
        snapped |= snap
        msgs.append(f"snapped {int(snap.sum())} vertices onto the domain surface")
        if dom_ccv is not None and dom_ccv._kd is not None:
            # A concave edge with no solid vertex near it (e.g. at a level transition, where
            # its wall vertices belong to finer cells) leaves the wedge of solid between
            # them in a cell without a solid vertex: the cut keeps it, the edge is
            # chamfered.  The nearest wall vertex slides along its wall onto the edge.
            lim = np.where(no_far, tol_f, tol_cc)
            sel = np.nonzero(movable & (phi_d == 0) & ~onf_d)[0]
            cp, d = dom_ccv.closest(pts[sel])
            ok = (d < lim[sel]) & (d > 1e-6 * hmin)
            sel, cp, d = sel[ok], cp[ok], d[ok]
            if len(sel) and len(dom_ccv.corners):
                # not onto an end or a corner of the edges: from a third wall (e.g. the one
                # the edge ends at) a vertex there would twist the cells along the edge
                dc, _ = cKDTree(dom_ccv.corners).query(cp)
                ok = dc > 1e-6 * hmin
                sel, cp, d = sel[ok], cp[ok], d[ok]
            if len(sel):
                # on a wall of the edge, not across a gap: the way there stays on the wall
                ok = np.abs(dom.sdf(0.5 * (pts[sel] + cp))) < 0.02 * vh_min[sel]
                sel, cp, d = sel[ok], cp[ok], d[ok]
            if len(sel):
                dn, _ = cKDTree(pts[sel]).query(cp)               # nearest candidate
                d0, _ = _nearest_in(pts, np.abs(phi_d) < hmin, cp, near_cache)   # a vertex there already
                ok = (d <= dn * (1 + 1e-9)) & (d0 > 1e-6 * hmin)
                sel, cp, d = sel[ok], cp[ok], d[ok]
                _, first = np.unique(np.round(cp / (1e-6 * hmin)).astype(np.int64), axis=0, return_index=True)
                sel, cp, d = sel[first], cp[first], d[first]
                far_snap[sel] = slide_far[sel] = d >= tol_f[sel]
                pts[sel] = cp
                onf_d[sel] = True
            msgs.append(f"slid {len(sel)} wall vertices along their wall onto the concave STL feature edges")
        # the zones' level sets: of every vertex in the first pass, of the vertices
        # snapped again later (the others keep theirs)
        rows = slice(None) if redo is None else np.flatnonzero(redo)
        if phi_z is None:
            phi_z = [None] * len(zones)
        for zi, z in enumerate(zones):
            g = z["geom"]
            q_ = pts[rows]
            if isinstance(g, SurfaceZone):
                nearz = g.s.approx_below(q_, np.sqrt(3) * vh_max[rows] + g.s._rmax + hmin)
                pr = g.sdf(q_, exact_mask=nearz, far_value=g.L)
            else:
                pr = g.sdf(q_)
            if redo is None:
                phi_z[zi] = pr
            else:
                phi_z[zi][rows] = pr
            pz = phi_z[zi]
            if not z["conforming"]:           # cells are assigned by centre later: no snapping
                continue
            zf = zone_feats[zi]
            before = snapped.copy()           # vertices already on the STL are not moved
            onf_z[zi][snap_features(zf, pz, f"zone '{z['name']}'")] = True
            sz = movable & ~snapped & (np.abs(pz) < tol_v) & (pz != 0)
            cp, _, _ = g.closest(pts[sz])
            pts[sz] = cp
            pz[sz] = 0.0
            snapped |= sz
            moved = snapped & ~before
            if moved.any():   # re-evaluate the domain level set where vertices moved
                phi_d[moved] = dom.sdf(pts[moved])
            msgs.append(f"snapped {int(sz.sum())} vertices onto zone '{z['name']}'")

        # ---- 2) hanging vertices, coarsest constraint first: follow the (moved) parents,
        # then slide along the coarse edge / within the coarse face onto a surface.  If the
        # constraint is nearly tangent to the surface, the node is projected freely
        # (hangingSnap "free") or treated as on-surface ("constrained").
        geoms = [(dom, phi_d, None)] + [(z["geom"], phi_z[i], i) for i, z in enumerate(zones)
                                         if z["conforming"]]
        nslide = nvirt = nfree = 0
        for l0, l1 in zip(h_lev[:-1], h_lev[1:]):
            idx = h_idx[l0:l1]
            if redo is not None:
                idx = idx[redo[idx]]
                if not len(idx):
                    continue
            par = hang_par[idx]
            isface = par[:, 2] != par[:, 0]
            # to the face centres / edge midpoints
            ch = _hang_follow(pts, idx, par)
            ci = idx[ch]
            if len(ci):
                phi_d[ci] = dom.sdf(pts[ci])
                for i, z in enumerate(zones):
                    phi_z[i][ci] = z["geom"].sdf(pts[ci])
            # constraint basis, for the vertices that may slide only (near a surface, not
            # snapped: the loop below snaps or zeroes the level set of each it treats, so no
            # vertex joins this set during it)
            tv = tol_v[idx]
            cand = np.zeros(len(idx), bool)
            for geom, phi, zi in geoms:
                ph_ = phi[idx]
                cand |= (np.abs(ph_) < tv) & (ph_ != 0)
            cand &= ~snapped[idx]
            cr = np.flatnonzero(cand)
            pos = np.full(len(idx), -1)
            pos[cr] = np.arange(len(cr))
            pc, fc = par[cr], isface[cr]
            A = pts[pc[:, 1]] - pts[pc[:, 0]]
            B = np.where(fc[:, None], pts[pc[:, 2]] - pts[pc[:, 1]], 0.0)  # other direction
            e1 = A / np.maximum(np.linalg.norm(A, axis=1), 1e-300)[:, None]
            B = B - (B * e1).sum(1)[:, None] * e1
            nb = np.linalg.norm(B, axis=1)
            e2 = np.where((nb > 1e-12 * h0)[:, None], B / np.maximum(nb, 1e-300)[:, None], 0.0)
            for geom, phi, zi in geoms:
                excl = snapped[idx] | ((phi_d[idx] == 0) if zi is not None else False)
                sel = np.nonzero(~excl & (np.abs(phi[idx]) < tv) & (phi[idx] != 0))[0]
                if len(sel) == 0:
                    continue
                j = idx[sel]
                x = pts[j].copy(); ph = phi[j].copy()
                ps = pos[sel]
                assert (ps >= 0).all()
                E1, E2 = e1[ps], e2[ps]
                ok = np.ones(len(j), bool)
                for _ in range(4):
                    cp, d, _ = geom.closest(x)
                    g = (x - cp) / np.maximum(d, 1e-300)[:, None] * np.sign(ph)[:, None]
                    ph = np.sign(ph) * d
                    gf = (g * E1).sum(1)[:, None] * E1 + (g * E2).sum(1)[:, None] * E2
                    gn = (gf ** 2).sum(1)
                    ok &= gn > 0.25
                    x = np.where(ok[:, None], x - (ph / np.maximum(gn, 1e-300))[:, None] * gf, x)
                    ph = geom.sdf(x)
                mv = np.linalg.norm(x - pts[j], axis=1)
                ok &= (np.abs(ph) < 1e-6 * vh_min[j]) & (mv < 0.45 * vh_min[j])
                if free_hang and not ok.all():
                    # the constraint cannot reach the surface (nearly tangent): project
                    # freely, like a regular vertex (the coarse face gets slightly warped
                    # instead of leaving a dent of up to snapTolerance x h in the wall)
                    nf = np.nonzero(~ok & ~no_free[j])[0]
                    cp, d, _ = geom.closest(pts[j[nf]])
                    good = d < tol_v[j[nf]]
                    x[nf[good]] = cp[good]
                    ok[nf[good]] = True
                    free_snap[j[nf[good]]] = True
                    nfree += int(good.sum())
                pts[j[ok]] = x[ok]
                phi[j] = 0.0
                snapped[j[ok]] = True
                if zi is not None and ok.any():
                    phi_d[j[ok]] = dom.sdf(pts[j[ok]])
                if zi is None:
                    for i2, z in enumerate(zones):
                        if ok.any():
                            phi_z[i2][j[ok]] = z["geom"].sdf(pts[j[ok]])
                nslide += int(ok.sum()); nvirt += int((~ok).sum())
        msgs.append(f"hanging nodes: {nslide - nfree} slid onto a surface along their edge/face,"
                    f" {nfree} projected freely, {nvirt} treated as on-surface")
        if attempt:
            del msgs[n_msgs:]                 # the counts of the first pass are logged
            movable = movable_all
        T.mark("snapping again (broken cells)" if attempt else "snapping")
        if not (far_snap.any() or free_snap.any()):
            break
        # the leaves to check: those with a vertex that moved (in a later pass: one that
        # was snapped again; the other leaves are as the pass before left them)
        mv_ = (pts != pts0).any(1) if redo is None else redo
        lk = leaf_any(mv_)
        tl = np.nonzero(lk)[0]
        badl = tl[_leaf_bad(pts, tl, fptr, fverts, cptr, csize)] if len(tl) else tl
        if ccv_far.any():
            # a vertex pushed onto a concave edge must not straighten a face corner either
            tc = np.nonzero(leaf_any(ccv_far) & lk)[0]
            badl = np.union1d(badl, tc[_leaf_bad(pts, tc, fptr, fverts, cptr, csize, flat_at=ccv_far)])
        if slide_far.any():
            # a slid vertex often lands on the line of the wall vertices next to it (the
            # cell becomes a wedge with a straight face corner, still convex and uncut):
            # only a corner pushed clearly past straight breaks the cell
            tc = np.nonzero(leaf_any(slide_far) & lk)[0]
            badl = np.union1d(badl, tc[_leaf_bad(pts, tc, fptr, fverts, cptr, csize, flat_at=slide_far,
                                                 flat_angle=-1.0)])
        T.mark("cell checks")
        if not len(badl):
            break
        fo = np.concatenate([np.arange(cptr[c], cptr[c + 1]) for c in badl.tolist()])
        vb = np.concatenate([fverts[fptr[f]:fptr[f + 1]] for f in fo.tolist()])
        for _ in range(3):          # hanging vertices move with their parents
            p_ = hp2[vb].ravel()
            vb = unique(np.concatenate([vb, p_[p_ >= 0]]))
        resp = vb[far_snap[vb] & ~no_far[vb]]
        respf = vb[free_snap[vb] & ~no_free[vb]]
        if not (len(resp) or len(respf)):
            break
        no_far[resp] = True
        no_free[respf] = True
        # snapped again: the vertices of the leaves around those vertices, and the
        # hanging vertices that follow them
        vm = np.zeros(len(pts), bool)
        vm[vb] = True
        redo = np.zeros(len(pts), bool)
        redo[leaf_verts(leaf_any(vm))] = True
        for _ in range(3):
            ch_ = hanging & (redo[np.maximum(hp2, 0)] & (hp2 >= 0)).any(1)
            if not (ch_ & ~redo).any():
                break
            redo |= ch_
        nredo.append((len(badl), int(redo.sum())))
    for m_ in msgs:
        log(m_)
    for nb_, nv_ in nredo:
        log(f"far snaps that broke {nb_} cells not allowed: {nv_} vertices around them snapped again"
            " (the counts above are those of the first pass)")
    if (tol_cc > tol_f).any():
        log(f"far feature snaps: {int(far_snap.sum())} kept, {int(no_far.sum())} not allowed (cells would break)")
    on_feat_d = np.flatnonzero(onf_d)
    on_feat_z = [np.flatnonzero(m_) for m_ in onf_z]
    phi_d[(phi_d != 0) & (np.abs(phi_d) < 1e-9 * vh_min)] = 0.0
    for pz in phi_z:
        pz[(pz != 0) & (np.abs(pz) < 1e-9 * vh_min)] = 0.0
    moved_any = snapped | (pts != pts0).any(1)
    del pts0, phi_d0
    del vh_min, vh_max, near, movable, tol_v, tol_f, tol_f2, tol_cc
    T("level sets and vertex snapping")
    # done with the hanging-node data and the snap limits; the STL's centroid index
    # (approx_below) is not needed after the snapping (rebuilt if it ever is)
    hp2 = hang_par = hang_size = hanging = hp_ = lim = snapped = None
    dom.release_search()

    # ------------------------------------------------------------ pass 1: domain cut
    # Uncut leaves stay in flat arrays ("bulk"); only cut cells become python pieces.
    S.put(locals(), "leaf_any", "leaf_vptr_full", "moved_any", "on_feat_d", "on_feat_z", "phi_z")


def _stage_classify(S):
    """the leaves classified by the level set, the surface contact and the faces split by it"""
    T, cfg, classify_leaves, cptr, csize, dom = S.use("T", "cfg", "classify_leaves", "cptr", "csize", "dom")
    dom_ccv, dom_feat, f_cell, f_key, fn, fptr = S.use("dom_ccv", "dom_feat", "f_cell", "f_key", "fn", "fptr")
    fverts, hmin, leaf_faces, leaf_vptr_full = S.use("fverts", "hmin", "leaf_faces", "leaf_vptr_full")
    log, nleaf, phi_d, pts = S.use("log", "nleaf", "phi_d", "pts")
    cell_any, face_signs, on_feat_d = S.take("cell_any", "face_signs", "on_feat_d")
    signs_d = face_signs(phi_d)
    cls = classify_leaves(phi_d, np.arange(nleaf), signs_d)
    # a leaf with every vertex on the STL is fluid or solid by its centre (#91)
    allz, in_wall = _all_zero_leaves(dom, cls, cell_any(signs_d[0] > 0), leaf_vptr_full, pts, fverts)
    if in_wall.any():
        cls[allz[in_wall]] = 1
        log(f"cells with every vertex on the STL: {int(in_wall.sum())} with the centre in the solid dropped"
            f" (a wall a cell thick), {int((~in_wall).sum())} kept")
    face_fluid, nre = faces_on_plane(dom, dom_feat, pts, phi_d, signs_d, fptr, fverts, f_key, f_cell, cls, csize,
                                     cptr)
    if face_fluid:
        log(f"faces on a face of the STL where a body meets it: {len(face_fluid)} (their surface"
            f" vertices count as fluid), {nre} cells with no fluid vertex cut there")
    bulk_alive = cls < 0
    bulk_zone = np.full(nleaf, -1, np.int64)
    cut_leaves = np.nonzero(cls == 0)[0]
    positions = _PosList(pts)          # shares pts (both are updated together below)
    ctx = CutContext(positions, _PhiList(phi_d), M_nkeys := int(f_key.max()) + 1)
    fc = cfg["featureCaps"]
    hk = make_feature_hook(dom_feat, csize) if fc in ("both", "domain", True) else None
    if hk:
        ctx.chord_hook = make_chord_hook(dom_feat)
        ctx.onfeat = set(on_feat_d.tolist())
    if dom_ccv is not None and dom_ccv._kd is not None:
        vh_ = _core.vertex_min(len(pts), fptr, fverts, np.ascontiguousarray(csize[f_cell], float))
        ctx.pinch_hook = make_pinch_hook(dom, dom_ccv, lambda v: vh_[v] if v < len(vh_) else hmin)
    pieces = []        # [faces, parent_leaf, zone]
    cl = cut_leaves.tolist()
    cb = []
    if dom_ccv is not None and dom_ccv._kd is not None:
        # Uncut cells at a concave edge: a vertex on the edge and the wall vertices next
        # to it can enclose the wedge of solid (all phi <= 0).  Those faces are split
        # along the chord through the edge vertex and the cell drops the wedge (below).
        zc = signs_d[2]
        fz = (zc >= 3) | (zc == fn)
        cz = cell_any(fz)
        cand_b = np.nonzero(cz & bulk_alive)[0]
        if len(cand_b):
            cen = _leaf_centres(pts, cand_b, cptr, fptr, fverts)
            _, dce = dom_ccv.closest(cen)
            cb = cand_b[dce < csize[cand_b]].tolist()
    # only cells with a face that can matter there (several surface vertices) are visited:
    # the same faces in the same order, without a Python pass over every cut cell
    fz = signs_d[2]
    fneg = signs_d[0] > 0
    fpos = signs_d[1] > 0
    f_sc = (fz == fn) | ((fz >= 2) & fneg & fpos)
    c_sc = cell_any(f_sc)
    c_cs = cell_any(~fpos & fneg & (fz >= 3))
    del fz, fneg, fpos, signs_d
    T.mark("classify and set up")
    ctx.zero_edge, drop = surface_contact(dom, pts, phi_d, [c for c in cl + cb if c_sc[c]], leaf_faces, csize,
                                          face_ok=lambda ci: f_sc[cptr[ci]:cptr[ci + 1]].tolist(),
                                          csr=(cptr, fptr, fverts, f_key, f_sc))
    del f_sc
    log(f"surface contact: {sum(v == 1 for v in ctx.zero_edge.values())} face edges in the solid,"
        f" {sum(len(s) for s in drop.values())} wall faces dropped from solid-side cells")
    T.mark("surface contact")
    # faces partly on the wall: split; the contact part is kept by the fluid-side cell
    splits = contact_splits(dom, pts, phi_d, [c for c in cl + cb if c_cs[c]], leaf_faces, csize,
                            csr=(cptr, fptr, fverts, f_key))
    split_keep = {}
    if splits:
        sk = np.array(list(splits), np.int64)
        mk = np.zeros(M_nkeys, bool)          # a lookup, not np.isin over every face
        mk[sk] = True
        occ_ = np.nonzero(mk[f_key])[0]
        del mk
        sc, sf = f_cell[occ_], f_key[occ_]
        live = (cls[sc] <= 0)
        sc, sf = sc[live], sf[live]
        hh = [splits[fid][3] for fid in sf.tolist()]
        samp = _core.split_samples(np.ascontiguousarray(pts, float), sc.tolist(),
                                   [splits[fid][2] for fid in sf.tolist()], hh,
                                   np.ascontiguousarray(cptr, np.int64), np.ascontiguousarray(fptr, np.int64),
                                   np.ascontiguousarray(fverts, np.int64))
        sd = dom.sdf(np.array(samp))
        for ci, fid, d_, hf in zip(sc.tolist(), sf.tolist(), sd.tolist(), hh):
            # the cell drops the contact part where it is on its solid side (an uncut
            # cell is then cut too, the cut closes it)
            split_keep[(ci, fid)] = not (d_ > 1e-3 * hf)
        split_ids = {fid: (ctx.new_face_id(), ctx.new_face_id()) for fid in splits}

    def apply_splits(ci, fl):
        out = []
        for fid, poly in fl:
            if fid not in splits:
                out.append((fid, poly)); continue
            p0, qa, qb, _ = splits[fid]
            if not _same_orientation(p0, poly):
                qa, qb = qa[::-1], qb[::-1]
            ia, ib = split_ids[fid]
            out.append((ia, qa))
            if split_keep.get((ci, fid), True):
                out.append((ib, qb))
        return out

    split_cells = set(ci for ci, _ in split_keep)
    log(f"surface contact: {len(splits)} faces split into fluid and wall parts")
    T.mark("contact splits")
    # uncut cells dropping a face or a part of one are cut (closed by the cut)
    S.put(locals(), "M_nkeys", "apply_splits", "bulk_alive", "bulk_zone", "cb", "cl", "cls", "ctx",
                    "cut_leaves", "drop", "face_fluid", "fc", "hk", "pieces", "positions", "split_cells",
                    "split_keep")


def _stage_domain_cut(S):
    """the cells cut by the STL (exact feature cut, the cut kernel, clipping)"""
    M_nkeys, T, bulk_alive, cfg, cptr, csize = S.use("M_nkeys", "T", "bulk_alive", "cfg", "cptr", "csize")
    dom, f_cell, f_key, fptr, fverts, h0 = S.use("dom", "f_cell", "f_key", "fptr", "fverts", "h0")
    hmin, leaf_faces, log, nleaf, phi_z, zones = S.use("hmin", "leaf_faces", "log", "nleaf", "phi_z", "zones")
    apply_splits, cb, cl, cls, ctx = S.take("apply_splits", "cb", "cl", "cls", "ctx")
    cut_leaves, dom_ccv, dom_feat, drop = S.take("cut_leaves", "dom_ccv", "dom_feat", "drop")
    face_fluid, hk, leaf_vptr_full, phi_d = S.take("face_fluid", "hk", "leaf_vptr_full", "phi_d")
    pieces, positions, pts, split_cells = S.take("pieces", "positions", "pts", "split_cells")
    split_keep = S.take("split_keep")
    opened = sorted(set(ci for ci in drop if bulk_alive[ci])
                    | set(ci for (ci, _), k in split_keep.items() if not k and bulk_alive[ci]))
    for ci in opened:
        bulk_alive[ci] = False
    cl = cl + opened
    if opened:
        log(f"surface contact: {len(opened)} uncut cells at concave edges drop a wedge of solid")
    items = []                         # (faces, leaf); None: the leaf's own faces
    for ci in cl:
        if ci not in drop and ci not in split_cells:
            items.append((None, ci))
            continue
        fl = leaf_faces(ci)
        if ci in drop:
            fl = [f for f in fl if f[0] not in drop[ci]]
        if ci in split_cells:
            fl = apply_splits(ci, fl)
        items.append((fl, ci))
    # uncut cells sharing a split face become pieces holding both parts
    for ci in sorted(split_cells):
        if bulk_alive[ci]:
            pieces.append([apply_splits(ci, leaf_faces(ci)), ci, -1])
            bulk_alive[ci] = False
    clip, mixed, nback = set(), set(), 0
    if hk and cfg["exactFeatureCut"] and dom_feat._kd is not None:
        # cut and solid-side cells next to a convex feature edge: clipped by the STL planes
        # (the concave edges whether or not vertices are snapped onto them)
        ccv = dom_ccv if dom_ccv is not None else             FeatureSet(dom.feature_edges(cfg["featureAngle"], concave_only=True), L=dom.L)
        pc = PlaneClip(dom, pts, phi_d, hmin, dom_feat, ccv, cfg["featureAngle"],
                       curved_rims=cfg.get("addLayers") is None)
        pc.zero_edge = dict(ctx.zero_edge)
        special = split_cells | set(opened) | set(cb)
        # cells touching the wall keep their own handling, but for those at a curved rim (away
        # from the concave edges): clipped
        special |= set(c for c in drop if not (pc.curved_rims and _leaf_at_rim(pc, leaf_faces(c), pts)))
        mphi = _core.leaf_min(np.ascontiguousarray(phi_d, float), leaf_vptr_full, fverts)
        cnd = np.nonzero((cls >= 0) & (mphi < 0.9 * csize))[0]
        if len(cnd):
            cen = _leaf_centres(pts, cnd, cptr, fptr, fverts)
            _, df = dom_feat.closest(cen)
            ok = df < 0.9 * csize[cnd]
            if ccv._kd is not None:
                _, dcv = ccv.closest(cen)
                ok &= dcv > 1.5 * csize[cnd]
            # wall vertices of these cells a hair off a crease go onto it (as the clip's own
            # points do, make_alloc): left there, the clip keeps a strip of the other wall
            # as narrow as the gap
            cv = unique(fverts[_cat_ranges(fptr[cptr[cnd[ok]]], fptr[cptr[cnd[ok] + 1]])]) \
                if ok.any() else np.zeros(0, np.int64)
            cv = cv[phi_d[cv] == 0]
            if len(cv):
                cpv, dv = dom_feat.closest(pts[cv])
                w = (dv > 0) & (dv < 0.05 * hmin)
                for v, x in zip(cv[w].tolist(), cpv[w]):
                    pts[v] = x                # positions shares pts
                # the zone cuts read the zones' level sets of these vertices later: refresh
                # them (a vertex on a zone surface stays on it, 0.05 hmin is below the snap)
                mv = cv[w]
                for i, z in enumerate(zones):
                    if len(mv) and z["conforming"]:
                        m_ = mv[phi_z[i][mv] != 0]
                        if len(m_):
                            phi_z[i][m_] = z["geom"].sdf(pts[m_])
            pc.attach_rust(_core)              # points and level set are final now
            cells_of_face = _faces_cells(f_key, f_cell, M_nkeys)
            k12 = getattr(cells_of_face, "k12", None)
            # the faces the clipped cells share with level-set cells: cut by the plain rule
            # there (no chord or pinch points), which select_clip_cells checked the clip
            # agrees with
            if k12 is not None and pc._rs is not None:
                # the same selection in Rust (featclip.rs), with those faces
                i64 = lambda a: np.ascontiguousarray(a, np.int64)            # noqa: E731
                clip, mixed, nback, pf_ = pc._rs.select_cells(cnd[ok].tolist(), sorted(int(c) for c in special),
                                                              i64(cptr), i64(fptr), i64(fverts), i64(f_key), *k12)
                clip, mixed, ctx.plain_faces = set(clip), set(mixed), set(pf_)
            else:
                clip, mixed, nback = select_clip_cells(pc, cnd[ok].tolist(), leaf_faces, cells_of_face, special, pts)
                ctx.plain_faces = set(fid for c in clip for fid, _ in leaf_faces(c)
                                      if any(o not in clip for o in cells_of_face(fid)))
        keep = [k for k, (_, ci) in enumerate(items) if ci not in clip]
        items = [items[k] for k in keep]
        cl = [cl[k] for k in keep]
        if clip:
            def feat_closest(x):
                cp, d = dom_feat.closest(np.asarray(x)[None])
                return cp[0], d[0]
            fixed = None
            if pc.curved_rims and not any(_leaf_at_rim(pc, leaf_faces(c), pts) for c in clip):
                pc.set_tolerance(False)
            if pc.curved_rims:
                fixed = sorted(set(int(v) for c in clip for _, p in leaf_faces(c) for v in p if phi_d[v] == 0))
            alloc = make_alloc(ctx, phi_d, feat_closest, pc.tol_same, 0.05 * hmin, fixed)
        if mixed:
            # where the clip differs and the neighbour cannot be clipped (its
            # surroundings are not convex), the neighbour takes the clipped face (on the
            # fluid side or on the wall, it keeps it whole and closes its cut along it)
            pre = {}
            for fid in sorted(mixed):
                c = next(o for o in cells_of_face(fid) if o in clip)
                poly = next(p_ for f_, p_ in leaf_faces(c) if f_ == fid)
                pre[fid] = (poly, clipped_face(pc, ctx, fid, poly, alloc))

            def take_clipped(fl):
                out = []
                for f_, p_ in fl:
                    if f_ not in pre:
                        out.append((f_, p_)); continue
                    poly, kept = pre[f_]
                    if kept is not None:
                        f2, q = kept
                        out.append((f2, list(q) if _same_orientation(poly, p_) else list(q[::-1])))
                return out
            at = {ci: k for k, (_, ci) in enumerate(items)}
            for ci in sorted(set(o for fid in mixed for o in cells_of_face(fid)) - clip):
                if ci in at:
                    k = at[ci]
                    items[k] = (take_clipped(items[k][0] if items[k][0] is not None else leaf_faces(ci)), ci)
                elif bulk_alive[ci]:
                    # an uncut fluid cell: cut, closed along the clipped face
                    bulk_alive[ci] = False
                    items.append((take_clipped(leaf_faces(ci)), ci))
                    cl.append(ci)
    if face_fluid:
        # the faces on a plane where a body meets it, cut by the level set (the clip
        # takes those of its cells exactly)
        if clip:
            face_fluid -= set(fid for c in clip for fid, _ in leaf_faces(c))
        for k_ in face_fluid:
            ctx.zero_edge[(k_, -1, -1)] = FACE_FLUID
    T.mark("exact feature cut: cells")
    res, nsh, nfb = cut_with_fallback(ctx, items, False, hk, csize, P0=pts, faces_of=leaf_faces,
                                      leaf_csr=(cptr, fptr, fverts, f_key))
    del items
    if isinstance(res, tuple):         # the kernel's arrays (negative components)
        kpieces = _Pieces.from_csr(np.asarray(cl, np.int64)[res[0]], -1, res[2:])
    else:
        kpieces = _Pieces.from_lists([[comp, ci, -1] for ci, (negc, _) in zip(cl, res) for comp in negc])
    del res
    T.mark("cut kernel")
    pieces = [pieces, kpieces, []]     # split cells, cut cells, clipped cells (below)
    del kpieces
    if clip:
        hook, st = hk
        nbad = nsl = nfac = ngap = 0
        # volume and convexity of the pieces in Rust (the same arithmetic), on the points
        # as the context holds them
        rs_vb = isinstance(ctx.pos, _PosList)
        for ci in sorted(clip):
            st["cell"] = ci; st["forbid"] = False
            creases, walls = set(), set()
            neg = clip_cell(pc, ctx, leaf_faces(ci), alloc, hook, creases, walls)
            if not neg:
                continue
            bulk_alive[ci] = False
            kept = False
            comps = split_components(neg)
            vb = _core.pieces_volume_bad(ctx.pos.a, ctx.pos.b, ctx.pos.added, comps, float(csize[ci])) \
                if rs_vb else None
            for j, comp in enumerate(comps):
                # faces lying on a wall plane alone (vertices snapped onto it): no volume
                if (vb[j][0] if vb is not None else _piece_volume(ctx.pos, comp)) < 1e-6 * csize[ci] ** 3:
                    continue
                # a sliver in a solid-side cell is kept where its caps lie on the walls
                # (bent over a crease, or in one wall plane); one between a chord and a
                # faceted curved wall only resolves the facets: dropped, the chord is the
                # wall there (as the level-set cut has it; the neighbours keep the shared
                # faces as walls).  The wedge along the rim of a curved wall is no such
                # sliver, though its cap follows no crease (the end wall is a face of the
                # cell, or of its neighbour): it reaches well into the fluid (#184)
                if cls[ci] > 0 and not any(fid in creases for fid, _ in comp) \
                        and not (pc.curved_rims and _leaf_at_rim(pc, leaf_faces(ci), pts)
                                 and _has_depth(ctx.pos, comp, walls, 0.05 * csize[ci])):
                    nfac += 1
                    continue
                # one between two opposite walls that do not meet in the cell (wall faces
                # facing away from each other, no vertex in common - a wedge's meet along
                # the crease) is a thin gap: left to the thin-gap handling (fillThinGaps)
                if cls[ci] > 0:
                    cf = [p for fid, p in comp if fid in walls]
                    nw = [_newell(np.array([ctx.pos[v] for v in p])) for p in cf]
                    nw = [x / max(np.linalg.norm(x), 1e-300) for x in nw]
                    if any(nw[i] @ nw[j] < -0.5 and not set(cf[i]) & set(cf[j])
                           for i in range(len(cf)) for j in range(i + 1, len(cf))):
                        ngap += 1
                        continue
                kept = True
                nbad += vb[j][1] if vb is not None else _piece_bad(ctx.pos, comp, csize[ci])
                pieces[2].append([comp, ci, -1])
            nsl += kept and cls[ci] > 0
        if alloc.alias:
            pieces[1] = pieces[1].renamed(alloc.alias)
        log(f"exact feature cut: {len(clip)} cells clipped by the STL planes ({nsl} solid-side cells"
            f" keeping a sliver, {nfac} slivers along faceted walls and {ngap} in thin gaps dropped,"
            f" {nbad} pieces not convex; {nback} cells left to the level-set cut where a neighbour"
            f" could not be clipped)")
    T.mark("exact feature cut: clipping")
    # the leaves cut exactly at a feature edge (the sliver stage keeps their cells)
    clipped_leaf = np.zeros(nleaf, bool)
    clipped_leaf[list(clip)] = True
    pieces = _Pieces.concat(pieces)
    next_id = ctx.next_id
    log(f"domain cut: {len(cut_leaves)} cut cells, {int(bulk_alive.sum()) + len(pieces)} cells kept"
        + (f", {nsh} cells follow feature edges ({nfb} fell back to chamfers to stay convex)"
           if hk else ""))
    newv = np.array(ctx.new_vertices, np.int64)
    par = _parents_array(ctx.new_parents)
    P = positions.array()
    del positions, ctx
    if len(newv):
        cp, d, _ = dom.closest(P[newv])
        ok = d < 0.5 * h0            # safety: never move a crossing absurdly far
        _crossings_on_edges(dom, P, newv, par, cp, ok)
        P[newv[ok]] = cp[ok]
    on_dom = np.zeros(len(P), bool)
    on_dom[:len(phi_d)] = phi_d == 0
    on_dom[len(phi_d):] = True
    n_orig = len(phi_d)
    T("domain cut")
    k12 = zc = vh_ = phi_d = pts = None   # done with them (memory)
    # the closures that hold the cut context (its Rust caches) and the plane clip's faces
    alloc = pre = take_clipped = hook = st = hk = ccv = feat_closest = cells_of_face = None
    kpieces = items = cl = splits = split_keep = split_ids = clip = mixed = special = None
    cnd = mphi = signs_d = cls = cut_leaves = cb = c_sc = c_cs = f_sc = on_feat_d = zone_feats = None

    # ------------------------------------------------------------ pass 2..: zone cuts
    S.put(locals(), "P", "clipped_leaf", "n_orig", "next_id", "on_dom", "pieces")


def _stage_zone_cuts(S):
    """the cells cut by the zones' surfaces"""
    T, bulk_alive, bulk_zone, cfg, cptr, csize = S.use("T", "bulk_alive", "bulk_zone", "cfg", "cptr", "csize")
    dom, f_key, fptr, fverts, hmin, log = S.use("dom", "f_key", "fptr", "fverts", "hmin", "log")
    zones = S.use("zones")
    P, classify_leaves, fc, n_orig, next_id = S.take("P", "classify_leaves", "fc", "n_orig", "next_id")
    on_dom, on_feat_z, phi_z, pieces = S.take("on_dom", "on_feat_z", "phi_z", "pieces")
    for zi, z in enumerate(zones):
        if not z["conforming"]:
            continue
        g = z["geom"]
        pz = np.zeros(len(P))
        pz[:n_orig] = phi_z[zi]
        extra = np.arange(n_orig, len(P))
        if len(extra):
            pz[extra] = g.sdf(P[extra], exact_mask=None)
            pz[extra[np.abs(pz[extra]) < 1e-9 * hmin]] = 0.0
        # bulk leaves
        al = np.nonzero(bulk_alive)[0]
        czl = classify_leaves(pz[:n_orig], al)
        bulk_zone[al[czl < 0]] = zi
        newcut = al[czl == 0]
        bulk_alive[newcut] = False
        pieces = _Pieces.concat([pieces, _Pieces.from_leaves(newcut, -1, cptr, fptr, fverts, f_key)])
        if isinstance(g, Cylinder):
            zfeat = FeatureSet(cylinder_features(g, hmin / 4), L=g.L)
        else:
            zfeat = FeatureSet(g.s.feature_edges(cfg["featureAngle"]), L=g.L)
        zh = make_feature_hook(zfeat, csize) if fc in ("both", "zone", True) else None
        rust_cut = not zh   # no hooks: whole batch in Rust
        # pieces entirely inside go into the zone, those straddling are cut (CutContext.classify)
        pv_ = pz[pieces.verts]
        pp_ = pieces.per_vertex()
        hasN = np.bincount(pp_, pv_ < 0, len(pieces)) > 0
        hasP = np.bincount(pp_, pv_ > 0, len(pieces)) > 0
        del pv_, pp_
        straddle = hasN & hasP
        pieces.zone[~straddle & ~hasP] = zi
        tocut = pieces.take(np.flatnonzero(straddle))
        kept = pieces.take(np.flatnonzero(~straddle))
        nc = len(tocut)
        T.mark("classify")
        if rust_cut:
            (it, side, *rcsr), newpts, newpar, next_id = _core.cut_batch_csr(P, pz, next_id, *tocut.csr(), True, {})
            zsh = zfb = 0
            newv = np.arange(len(P), len(P) + len(newpts), dtype=np.int64)
            P = np.concatenate([P, newpts])
            par = np.array(newpar, np.int64).reshape(-1, 2)
            cutp = _Pieces.from_csr(tocut.leaf[it], np.where(side == 0, zi, tocut.zone[it]), rcsr)
            del it, side, rcsr
        else:
            positions = _PosList(P)
            ctx = CutContext(positions, pz.tolist(), next_id)
            if zh:
                ctx.chord_hook = make_chord_hook(zfeat)
                ctx.onfeat = set(on_feat_z[zi].tolist())
            tl = list(tocut)
            res, zsh, zfb = cut_with_fallback(ctx, [(pc[0], pc[1]) for pc in tl], True, zh, csize, P0=P)
            next_id = ctx.next_id
            P = positions.array()
            newv = np.array(ctx.new_vertices, np.int64)
            par = _parents_array(ctx.new_parents)
            cutp = _Pieces.from_lists([x for pc, (negc, posc) in zip(tl, res)
                                       for x in [[comp, pc[1], zi] for comp in negc]
                                       + [[comp, pc[1], pc[2]] for comp in posc]])
            del res, tl, positions, ctx
        pieces = _Pieces.concat([kept, cutp])
        del tocut, kept, cutp
        T.mark("cut kernel")
        if len(newv):
            isfeat = par[:, 0] < 0            # feature points: already exact
            on_curve = (~isfeat) & on_dom[np.maximum(par[:, 0], 0)] & on_dom[np.maximum(par[:, 1], 0)]
            cp, _, _ = g.closest(P[newv[~isfeat]])
            P[newv[~isfeat]] = cp
            cv = newv[on_curve]               # on STL and zone surface: alternate projections
            for _ in range(8):
                if len(cv) == 0:
                    break
                c1, _, _ = dom.closest(P[cv])
                c2, _, _ = g.closest(c1)
                P[cv] = c2
            if len(cv):
                c1, _, _ = dom.closest(P[cv]); P[cv] = c1
            on_dom = np.concatenate([on_dom, np.zeros(len(P) - len(on_dom), bool)])
            on_dom[cv] = True
            T.mark("new points onto the surfaces")
        log(f"zone '{z['name']}': {nc} cut cells, total {int(bulk_alive.sum()) + len(pieces)}"
            + (f", {zsh} cells follow the rims ({zfb} fell back to chamfers)" if zh else ""))
        T(f"zone cut '{z['name']}'")

    phi_z = pz = pc = par = phi = None   # the zone cuts are done (memory)

    # ------------------------------------------------------------ distorted uncut cells
    # uncut leaves whose corners were snapped can become non-convex: hand them to the
    # merging stage like cut cells
    S.put(locals(), "P", "pieces")


def _stage_distorted(S):
    """uncut cells the snapping distorted, cut as polyhedra"""
    P, T, bulk_alive, bulk_zone, cptr, csize = S.use("P", "T", "bulk_alive", "bulk_zone", "cptr", "csize")
    f_key, fptr, fverts, log = S.use("f_key", "fptr", "fverts", "log")
    leaf_any, moved_any, pieces = S.take("leaf_any", "moved_any", "pieces")
    touch = leaf_any(moved_any) & bulk_alive
    tl = np.nonzero(touch)[0]
    nbad_bulk = 0
    if len(tl):
        badc = tl[_leaf_bad(P, tl, fptr, fverts, cptr, csize)]
        pieces = _Pieces.concat([pieces, _Pieces.from_leaves(badc, bulk_zone[badc], cptr, fptr, fverts, f_key)])
        bulk_alive[badc] = False
        nbad_bulk = len(badc)
    if nbad_bulk:
        log(f"{nbad_bulk} snapped uncut cells are non-convex -> merge candidates")

    T.mark("distorted uncut cells")
    # ------------------------------------------------------------ small-cell merging
    S.put(locals(), "pieces")


def _stage_merge(S):
    """small cut cells merged into their neighbours, and wall slivers"""
    P, T, bulk_alive, bulk_zone, cfg, dom = S.use("P", "T", "bulk_alive", "bulk_zone", "cfg", "dom")
    dom_types = S.use("dom_types")
    f_cell, f_key, fptr, fverts, log, pieces = S.use("f_cell", "f_key", "fptr", "fverts", "log", "pieces")
    M_nkeys, clipped_leaf, cptr, csize, cvol = S.take("M_nkeys", "clipped_leaf", "cptr", "csize", "cvol")
    leaf_faces = S.take("leaf_faces")
    nP = len(pieces)
    # bulk neighbour of an original octree face key
    bsel = np.nonzero(bulk_alive[f_cell])[0]
    key2bulk = np.full(M_nkeys, -1, np.int64)
    key2bulk[f_key[bsel]] = f_cell[bsel]
    py_key = pieces.key
    py_cell = np.repeat(np.arange(nP, dtype=np.int64), np.diff(pieces.fptr))
    occ = _FaceOcc(py_key, py_cell)       # face id -> pieces holding it, in piece order
    vol = np.zeros(nP)
    p_n = np.zeros(0, np.int64); p_verts = np.zeros(0, np.int64)
    if nP:
        # the same arithmetic per piece, in parallel (faceops.rs)
        p_n, p_verts = np.diff(pieces.vptr), pieces.verts
        vol, bad_piece = _core.piece_geometry(np.ascontiguousarray(P, float), pieces.fptr, pieces.vptr, pieces.verts,
                                              np.ascontiguousarray(csize[pieces.leaf], float))
    elif nP:
        ffp = quality.FlatFaces((np.diff(pieces.vptr), pieces.verts))
        p_n, p_verts = ffp.n, ffp.v
        Cf, Sf = quality.face_geometry(P, ffp)
        cnt_ = np.bincount(py_cell, minlength=nP)
        # np.add.at column by column (bincount adds in the same index order)
        est = np.stack([np.bincount(py_cell, Cf[:, k], nP) for k in range(3)], 1) if nP else np.zeros((0, 3))
        est /= np.maximum(cnt_, 1)[:, None]
        pv = np.einsum("ij,ij->i", Sf, Cf - est[py_cell])
        vol = np.bincount(py_cell, pv, nP) / 3.0
        w_ = pv[:, None] * (0.75 * Cf + 0.25 * est[py_cell])
        cc = np.stack([np.bincount(py_cell, w_[:, k], nP) for k in range(3)], 1)
        del w_
        cc /= np.where(np.abs(vol) > 0, 3.0 * vol, 1.0)[:, None]
        # "bad" pieces: some face does not clearly see the centroid (non-convex cut cell)
        hp = csize[pieces.leaf]
        selfpyr = np.einsum("ij,ij->i", Sf, Cf - cc[py_cell])
        badf = selfpyr < 0.05 * np.linalg.norm(Sf, axis=1) * hp[py_cell]
        bad_piece = np.bincount(py_cell, badf.astype(int), nP) > 0
        del ffp, Cf, Sf, est, pv, cc, selfpyr, badf
    else:
        bad_piece = np.zeros(0, bool)
    hexvol = cvol[pieces.leaf].astype(float)
    ratio = vol / np.maximum(hexvol, 1e-300)
    zone_of = pieces.zone.tolist()
    parent = list(range(nP))           # piece index -> piece index, or nP + bulk leaf

    def find(i):
        while i < nP and parent[i] != i:
            parent[i] = parent[parent[i]] if parent[i] < nP else parent[i]
            i = parent[i]
        return i

    beta = float(cfg["mergeRatio"])
    small = np.nonzero(ratio < beta)[0]
    small = small[np.argsort(ratio[small])]
    nsmall = len(small)
    small = np.concatenate([small, np.nonzero(bad_piece & (ratio >= beta))[0]])
    gvol = vol.copy()
    members = {}                       # root piece -> list of pieces merged into it
    bulk_members = {}                  # bulk leaf -> list of pieces merged into it

    def node_faces(r):
        if r >= nP:
            fl = leaf_faces(r - nP)
            for q in bulk_members.get(r - nP, []):
                fl = fl + pieces[q][0]
            return fl
        fl = list(pieces[r][0])
        for q in members.get(r, []):
            fl = fl + pieces[q][0]
        return fl

    # bulk cells on either side of an original octree face key
    kb1, kb2 = _core.first_two(np.ascontiguousarray(f_key[bsel], np.int64),
                               np.ascontiguousarray(f_cell[bsel], np.int64), int(M_nkeys))
    # pieces with a face over checkMesh's non-orthogonality: merged as well where a merge keeps
    # the union valid and its faces within the merge's limit (#144)
    no_p = _nonorth_pieces(P, pieces, py_key, py_cell, kb1, kb2, M_nkeys, cptr, fptr, fverts,
                           CHECKMESH_LIMITS["maxNonOrtho"])
    no_p = no_p[(ratio[no_p] >= beta) & ~np.asarray(bad_piece, bool)[no_p]]
    small = np.concatenate([small, no_p])
    T.mark("merging: non-orthogonal pieces")

    def face_neighbour(fid, me_set):
        """node on the other side of face fid (or -1 for boundary)"""
        o = occ.get(fid, ())
        for q in o:
            r = find(q)
            if r not in me_set:
                return r
        if fid < M_nkeys:
            for b_ in (kb1[fid], kb2[fid]):
                if b_ >= 0:
                    r = find_bulk(int(b_))
                    if r not in me_set:
                        return r
        return -1

    def find_bulk(leaf):
        return nP + leaf

    def poly_geom(fl):
        cnt = {}
        for fid, _ in fl:
            cnt[fid] = cnt.get(fid, 0) + 1
        keep = [(fid, p) for fid, p in fl if cnt[fid] == 1]
        cf, sf, V, cc = _core.poly_cell(P, [p for _, p in keep])
        return keep, cf, sf, V, cc

    max_no = float(quality_limit(cfg, "maxNonOrtho", "mergeMaxNonOrtho"))
    cos_lim = np.cos(np.radians(max_no))

    T.mark("merging: set up")
    # the greedy merge in Rust (merge.rs): each small piece, in this order, joins the
    # neighbour (same zone) that keeps the union valid with the least non-orthogonality
    # the pieces as flat arrays (flattened above): no conversion of the Python lists
    i64 = lambda a: np.ascontiguousarray(a, np.int64)            # noqa: E731
    p_leaf = pieces.leaf
    par_, mem_, bmem_, gvol_, merged, rejected, moved = _core.merge_cells_csr(
        np.ascontiguousarray(P, float),
        i64(np.concatenate([[0], np.cumsum(np.bincount(py_cell, minlength=nP))])), i64(py_key),
        i64(np.concatenate([[0], np.cumsum(p_n)])), i64(p_verts), i64(zone_of),
        i64(bulk_zone), i64(cptr), i64(fptr), i64(fverts), i64(f_key), kb1, kb2, i64(small), int(nsmall),
        np.ascontiguousarray(gvol, float), np.ascontiguousarray(hexvol, float), beta,
        np.ascontiguousarray(csize[p_leaf], float), float(cos_lim),
        # then a node skewed over checkMesh's limit by a piece merged into it gives it back (#156)
        CHECKMESH_LIMITS["maxSkewness"])
    del p_leaf
    parent[:] = par_
    members.update(mem_)
    bulk_members.update(bmem_)
    gvol[:] = gvol_
    log(f"merged {merged} cut cells ({nsmall} small < {beta:g} of hex volume,"
        f" {len(small) - nsmall - len(no_p)} non-convex"
        + (f", {len(no_p)} with a face over {CHECKMESH_LIMITS['maxNonOrtho']:g} deg non-orthogonal" if len(no_p) else "")
        + f"); {rejected} left as they are (no merge partner keeps the cell valid)"
        + (f"; {moved} merged pieces moved off a face they skewed over {CHECKMESH_LIMITS['maxSkewness']:g}" if moved else ""))
    T.mark("merging")
    # the root of every piece (find for all: parents followed until they stay)
    par_a = np.asarray(parent, np.int64)
    proot = par_a.copy()
    while True:
        inn = np.flatnonzero(proot < nP)
        nxt = par_a[proot[inn]]
        chg = nxt != proot[inn]
        if not chg.any():
            break
        proot[inn[chg]] = nxt[chg]
    del par_a

    # ------------------------------------------------------------ invalid wall slivers
    # Small cells left unmerged whose face triangles do not all see the centre (e.g. a
    # lens between a curved wall and an octree face lying on it) fail checkMesh or its
    # tet decomposition.  If they touch the wall they are removed: their faces become
    # walls of the neighbours.
    # A cell failing only the tet test is removed if the faces it exposes stay on the STL
    # (TET_SLIVER_DENT): checkMesh passes it, and the dent would be worse (#183: 0.34 cells in
    # the wall of a pipe).  A cell with a wall face whose skewness is over checkMesh's limit
    # (a thin slab along a wall, its wall faces far off the centre) may leave a larger one:
    # checkMesh fails such a mesh.
    removed = np.zeros(nP, bool)
    tet_cand = []
    skewed = set()
    pk_cand = []                         # (root, faces, volume) of small valid cells
    roots = np.nonzero(proot == np.arange(nP))[0]
    # the large convex cells are fine, unless small pieces were merged into them (a
    # union of thin slabs along a wall, below a hex in volume, can have its wall faces
    # far off its centre): those are looked at for the skewness only
    has_m = np.zeros(nP, bool)
    has_m[[k for k in members if k < nP]] = True
    big = (gvol[roots] >= beta * hexvol[roots]) & ~np.asarray(bad_piece, bool)[roots]
    skew_only = set(roots[big & has_m[roots] & (gvol[roots] < hexvol[roots])].tolist())
    roots = roots[~big | np.isin(roots, list(skew_only))]
    sk_cells = []                       # (root, faces, centres, area vectors, centre)
    for r in roots.tolist():
        keep_, cf_, sf_, V_, cc_ = poly_geom(node_faces(r))
        if not keep_:                     # every face shared within the node: no cell left
            removed[r] = True
            continue
        if r in skew_only or (V_ > 0 and _tets_ok(P, keep_, cf_, cc_, 1e-3 * V_)):
            if r not in skew_only:
                pk_cand.append((r, keep_, V_))    # a pocket? (below, once the slivers are known)
            sk_cells.append((r, keep_, cf_, sf_, cc_))        # the skewness below
            continue
        nb_ = [face_neighbour(fid, {r}) for fid, _ in keep_]
        if min(nb_) >= 0:
            continue
        hc = csize[pieces[r][1]]
        if V_ <= 0 or np.any(np.einsum("ij,ij->i", sf_, cf_ - cc_) <= 0.01 * np.linalg.norm(sf_, axis=1) * hc):
            removed[r] = True
        else:
            exposed = {v for (_, p), b in zip(keep_, nb_) if b >= 0 for v in p}
            tet_cand.append((r, sorted(exposed), hc))
    if sk_cells:
        # wall faces skewed over checkMesh's limit: all the cells' faces at once
        nf_ = np.array([len(x[1]) for x in sk_cells])
        sk = _wall_skewness(P, [f for x in sk_cells for f in x[1]], np.concatenate([x[2] for x in sk_cells]),
                            np.concatenate([x[3] for x in sk_cells]),
                            np.repeat(np.array([x[4] for x in sk_cells], float), nf_, axis=0), limit=4.0)
        over = np.flatnonzero(np.logical_or.reduceat(sk > 4.0, np.concatenate([[0], np.cumsum(nf_)[:-1]])))
        st_ = np.concatenate([[0], np.cumsum(nf_)])
        for k in over.tolist():
            r, keep_ = sk_cells[k][0], sk_cells[k][1]
            if clipped_leaf[pieces.leaf[[r] + members.get(r, [])]].any():
                continue                      # cut exactly at a feature edge: removing it dents the edge
            hi = np.flatnonzero(sk[st_[k]:st_[k + 1]] > 4.0)
            nb_ = [face_neighbour(fid, {r}) for fid, _ in keep_]
            if min(nb_[i] for i in hi.tolist()) >= 0:
                continue                      # internal faces only
            exposed = {v for (_, p), b in zip(keep_, nb_) if b >= 0 for v in p}
            tet_cand.append((r, sorted(exposed), csize[pieces[r][1]]))
            skewed.add(r)
    sk_cells = None
    if tet_cand:
        ev = np.array(sorted({v for _, ex, _ in tet_cand for v in ex}), np.int64)
        _, dv, _ = dom.closest(P[ev])
        dmap = dict(zip(ev.tolist(), dv.tolist()))
        for r, ex, hc in tet_cand:
            # no internal face at all (a sliver enclosed by walls): removing it exposes
            # nothing, so it goes as well (max() of the empty set used to crash here)
            if max((dmap[v] for v in ex), default=0.0) < (0.4 if r in skewed else TET_SLIVER_DENT) * hc:
                removed[r] = True
    # A pocket: small cells, together below quality.POCKET_RATIO of the one cell they share
    # faces with, their other faces walls (or faces of slivers removed above), that no merge
    # kept valid.  Solvers can give extreme pressures in it (mesh.wallPockets, #111, #144):
    # removed like the slivers, if the faces it shares stay close to the STL (no dent in the wall)
    pk_faces = {}                        # root -> [(face, neighbour)] of its live neighbours
    pk_bnd = {}                          # root -> its boundary faces
    for r, keep_, V_ in pk_cand:
        if not removed[r]:
            nb_ = [face_neighbour(fid, {r}) for fid, _ in keep_]
            pk_faces[r] = [(p, b) for (_, p), b in zip(keep_, nb_) if b >= 0 and not (b < nP and removed[b])]
            pk_bnd[r] = [p for (_, p), b in zip(keep_, nb_) if b < 0]
    pk_vol = {r: V_ for r, _, V_ in pk_cand}
    pockets, seen = [], set()
    for r0 in pk_faces:
        if r0 in seen:
            continue
        group, todo = {r0}, [r0]             # the candidates joined to r0 by faces
        while todo:
            for _, b in pk_faces[todo.pop()]:
                if b in pk_faces and b not in group:
                    group.add(b); todo.append(b)
        seen |= group
        out = {b for r in group for _, b in pk_faces[r] if b not in group}
        if len(out) != 1:
            continue
        n_ = out.pop()
        if sum(pk_vol[r] for r in group) < quality.POCKET_RATIO * (gvol[n_] if n_ < nP else cvol[n_ - nP]):
            ex = sorted({v for r in group for p, b in pk_faces[r] if b == n_ for v in p})
            pockets.append((sorted(group), ex, min(csize[pieces[r][1]] for r in group)))
    if pockets:
        # on walls only: a face on an inlet, an outlet or any other patch is another way out
        # (quality.wall_pockets), and removing the cells would take that face away
        ptypes = cfg["patchTypes"]
        wall_r = np.array([ptypes.get(nm, dom_types.get(nm, "wall")) == "wall" for nm in dom.names])
        bf = [(k, f) for k, (g, _, _) in enumerate(pockets) for r in g for f in pk_bnd[r]]
        if bf:
            _, _, tid_ = dom.closest(np.array([P[f].mean(0) for _, f in bf]))
            off_wall = {k for (k, _), w in zip(bf, wall_r[dom.region[tid_]]) if not w}
            pockets = [x for k, x in enumerate(pockets) if k not in off_wall]
    if pockets:
        ev = np.array(sorted({v for _, ex, _ in pockets for v in ex}), np.int64)
        _, dv, _ = dom.closest(P[ev])
        dmap = dict(zip(ev.tolist(), dv.tolist()))
        pockets = [g for g, ex, hc in pockets if max(dmap[v] for v in ex) < 0.4 * hc]
        for g in pockets:
            removed[g] = True
    if removed.any():
        nsk = sum(1 for r in skewed if removed[r])
        npk = sum(len(g) for g in pockets)
        log(f"removed {int(removed.sum())} invalid wall slivers"
            f" ({float(np.sum(np.maximum(gvol[removed], 0))) * 1e9:.3g} mm^3"
            + (f"; {nsk} of them with a wall face skewed over 4" if nsk else "")
            + (f"; {npk} of them in {len(pockets)} pockets below {quality.POCKET_RATIO:g} of the one cell they join"
               if npk else "")
            + ")")
    if len(skewed) > sum(1 for r in skewed if removed[r]):
        log(f"wall slivers: {len(skewed) - sum(1 for r in skewed if removed[r])} cells with a wall face skewed"
            " over 4 kept (removing them would dent the wall)")

    T.mark("wall slivers")
    # ------------------------------------------------------------ final cell numbering
    # nodes: bulk leaves (alive) and root pieces; ordered by parent leaf
    S.put(locals(), "bsel", "nP", "p_n", "p_verts", "proot", "py_cell", "py_key", "removed")


def _stage_number(S):
    """cell numbers, face occurrences and the pairing of faces"""
    T, log = S.use("T", "log")
    bsel, bulk_alive, bulk_zone, f_cell, f_key = S.take("bsel", "bulk_alive", "bulk_zone", "f_cell", "f_key")
    fn, fptr, fverts, nP, nleaf, p_n = S.take("fn", "fptr", "fverts", "nP", "nleaf", "p_n")
    p_verts, pieces, proot, py_cell, py_key = S.take("p_verts", "pieces", "proot", "py_cell", "py_key")
    removed = S.take("removed")
    alive = np.nonzero(bulk_alive)[0]
    rp = np.nonzero((proot == np.arange(nP)) & ~removed)[0]
    node_leaf = np.concatenate([alive, pieces.leaf[rp]])
    order = _argsort_stable(node_leaf)
    ids = np.empty(len(order), np.int64); ids[order] = np.arange(len(order))
    nC = len(order)
    leaf_cid = np.full(nleaf, -1, np.int64); leaf_cid[alive] = ids[:len(alive)]
    piece_cid = np.full(nP, -1, np.int64); piece_cid[rp] = ids[len(alive):]
    to_bulk = proot >= nP
    piece_cid[to_bulk] = leaf_cid[proot[to_bulk] - nP]
    piece_cid[~to_bulk] = piece_cid[proot[~to_bulk]]    # -1 for removed cells
    cell_zone = np.empty(nC, np.int64)
    cell_zone[leaf_cid[alive]] = bulk_zone[alive]
    cell_zone[piece_cid[rp]] = pieces.zone[rp]

    # the merging's tables are done with (memory: the assembly below is the peak)
    occ = key2bulk = kb1 = kb2 = csize = cvol = leaf_vptr_full = moved_any = None
    on_dom = bulk_alive = bulk_zone = node_leaf = rp = proot = gvol = hexvol = ratio = None
    small = removed = ids = order = alive = bad_piece = zone_of = parent = members = None
    bulk_members = cptr = p = None

    # ------------------------------------------------------------ assembly
    # the arrays of _assemble_occurrences_py (the reference of the tests), in parallel (faceops.rs)
    i64 = lambda a: np.ascontiguousarray(a, np.int64)            # noqa: E731
    o_n, o_ptr, o_verts, o_cell, o_key = _core.assemble_occurrences(
        i64(fn), i64(fptr), i64(fverts), i64(bsel), i64(p_n), i64(p_verts), i64(leaf_cid), i64(f_cell),
        i64(piece_cid), i64(py_cell), i64(f_key), i64(py_key))
    T.mark("numbering and face occurrences")
    del p_verts
    # the octree's faces and the cut pieces are in o_* now
    fverts = fptr = fn = f_key = f_cell = pieces = bsel = p_n = None
    leaf_cid = piece_cid = py_key = py_cell = None
    # the pairing and order of _pair_faces_py (the reference of the tests) in Rust (sortutil.rs)
    i_occ, i_own, i_nei, b_occ, b_own, n_multi = _core.pair_faces(
        np.ascontiguousarray(o_key, np.int64), np.ascontiguousarray(o_cell, np.int64))
    if n_multi:
        log(f"WARNING: {n_multi} faces shared by more than two cells")
    o_key = o_cell = None
    T.mark("pair faces")
    T("assembly and small-cell merging")
    S.put(locals(), "b_occ", "b_own", "cell_zone", "i_nei", "i_occ", "i_own", "nC", "o_n", "o_ptr", "o_verts")


def flat_solids(dom):
    """the solids of the STL whose triangles all lie in one plane: solid -> (point, normal)"""
    T = dom.tris
    N = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
    A = np.linalg.norm(N, axis=1)
    out = {}
    for r in range(len(dom.names)):
        k = np.flatnonzero((dom.region == r) & (A > 0))
        if not len(k):
            continue
        j = k[np.argmax(A[k])]
        m, x = N[j] / A[j], T[j, 0]
        if np.all(np.abs((T[k].reshape(-1, 3) - x) @ m) <= 1e-6 * dom.L):
            out[r] = (x, m)
    return out


def split_faces_off_flat_walls(P, dom, bnn, bverts, S, reg, wall, off=0.1):
    """The boundary faces of a flat wall that reach out of its plane onto another wall: where a
    gap narrower than the cells closes (a tyre on the ground), one face can have some vertices
    on each of the two.  Tilted, it lets the fluid through where the flat wall moves along itself
    (a moving ground).  The part between its vertices in the plane (three or more in a row)
    stays, the rest goes to the other wall; with fewer there, all of it goes.  A vertex is out
    of the plane if farther than off x the face's size.
    S: area vectors; reg: solids; wall: per solid.  Returns (whole faces to move, their new
    solids, faces to split, [part in the plane, the rest] of each, the solids of the rests)."""
    a = np.linalg.norm(S, axis=1)
    ptr = np.concatenate([[0], np.cumsum(bnn)])
    mv, mv_r, sp, parts, sp_r = [], [], [], [], []
    others = {}
    for r, (x, m) in flat_solids(dom).items():
        f = np.flatnonzero(reg == r)
        if not wall[r] or not len(f):
            continue
        h = np.abs((P[bverts] - x) @ m)
        f = f[np.maximum.reduceat(h, ptr[:-1])[f] > off * np.sqrt(a[f])]
        for k in f.tolist():
            v = bverts[ptr[k]:ptr[k + 1]].tolist()
            tol = off * np.sqrt(a[k])
            up = [bool(z > tol) for z in h[ptr[k]:ptr[k + 1]]]
            q = np.ascontiguousarray(P[[i for i, u in zip(v, up) if u]])
            best = None
            for s in np.flatnonzero(wall).tolist():        # the other wall the vertices off the plane lie on
                if s == r or not (dom.region == s).any():
                    continue
                if s not in others:
                    others[s] = _core.TriMesh(np.ascontiguousarray(dom.tris[dom.region == s]))
                d = float(np.max(np.asarray(others[s].closest(q)[1])))
                if d <= tol and (best is None or d < best[0]):
                    best = (d, s)
            if best is None:
                continue
            n = len(v)
            first = [i for i in range(n) if not up[i] and up[i - 1]]
            if n - sum(up) >= 3 and len(first) == 1:
                i = first[0]
                run = [v[(i + j) % n] for j in range(n - sum(up))]
                rest = [v[(i + len(run) - 1 + j) % n] for j in range(sum(up) + 2)]
                g = quality.face_geometry(P, quality.FlatFaces([run, rest]))[1]
                if g[0] @ S[k] > 0 and g[1] @ S[k] > 0 and np.linalg.norm(g, axis=1).min() > 1e-3 * a[k]:
                    sp.append(k); parts.append((run, rest)); sp_r.append(best[1])
                    continue
            if n - sum(up) < 3:
                mv.append(k); mv_r.append(best[1])
    return np.array(mv, np.int64), np.array(mv_r, np.int64), np.array(sp, np.int64), parts, np.array(sp_r, np.int64)


def faces_across_flat_patches(dom, C, S, reg, dist, wall, cos_bad=0.5):
    """The boundary faces (centres C, area vectors S; reg, dist: the solid and distance of the
    closest point of the STL) given to a flat solid that they stand across, over 60 degrees
    (cos_bad) from its plane.  They close a gap narrower than the cells between it and another
    wall (a tyre on the ground) and are no part of the plane: on a moving ground (a fixed
    velocity along it) the fluid would go through them.  Each goes to the closest other wall
    (wall: per solid) within its own size that it does not stand across a plane of.
    Returns (faces, their new solids)."""
    T = dom.tris
    a = np.linalg.norm(S, axis=1)
    n = S / np.maximum(a, 1e-300)[:, None]
    bad = np.zeros((len(wall), len(C)), bool)
    for r, (_, m) in flat_solids(dom).items():
        bad[r] = (np.abs(n @ m) < cos_bad) & (a > 0)
    f = np.flatnonzero(bad[reg, np.arange(len(C))])
    new = reg[f].copy()
    if len(f):
        best = dist[f] + np.sqrt(a[f])
        for r in np.flatnonzero(wall).tolist():
            ids = np.flatnonzero(dom.region == r)
            k = np.flatnonzero((reg[f] != r) & ~bad[r, f])
            if len(ids) and len(k):
                _, d, _ = _core.TriMesh(np.ascontiguousarray(T[ids])).closest(np.ascontiguousarray(C[f[k]]))
                d = np.asarray(d)
                ok = d < best[k]
                best[k[ok]], new[k[ok]] = d[ok], r
    ch = new != reg[f]
    return f[ch], new[ch]


def _stage_assemble(S):
    """isolated fluid regions, the volume check, patches, face lists and zones"""
    P, T, cfg, checks, dom, hmin, log, zones = S.use("P", "T", "cfg", "checks", "dom", "hmin", "log", "zones")
    b_occ, b_own, cell_zone, dom_types, h0 = S.take("b_occ", "b_own", "cell_zone", "dom_types", "h0")
    i_nei, i_occ, i_own, nC, o_n, o_ptr = S.take("i_nei", "i_occ", "i_own", "nC", "o_n", "o_ptr")
    o_verts = S.take("o_verts")
    if not nC or not len(b_occ):
        raise ConfigError("baseCellSize: the mesh has no cells: no cell found the fluid of the domain ("
                          + " x ".join(f"{v:g}" for v in dom.bbmax - dom.bbmin)
                          + f"; base cell {h0:g}, smallest cell {hmin:g}).  Use cells smaller than the fluid is"
                          " wide (baseCellSize, surfaceRefinement)")

    def gather(occs):
        n_ = o_n[occs]
        lo = np.ascontiguousarray(o_ptr[occs], np.int64)
        return n_, _core.take_ranges(np.ascontiguousarray(o_verts, np.int64), lo, lo + n_)

    # ------------------------------------------------------------ isolated fluid regions
    # fragments cut off from the main fluid (e.g. the tip of an acute slot narrower than
    # the cells) have no inflow and break the solution: small ones are removed
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    ncomp, lab = connected_components(coo_matrix((np.ones(len(i_own)), (i_own, i_nei)), shape=(nC, nC)),
                                      directed=False)
    seed = (cfg.get("externalFlow") or {}).get("seed")
    checks["fluidRegions"] = int(ncomp)
    removed = np.zeros(0, np.int64)         # the solids next to the fluid regions removed
    if ncomp > 1:
        ann, avv = gather(np.concatenate([i_occ, b_occ]))
        Cf_, Sf_ = diagnose._face_geometry(P, (ann, avv))
        Cc, Vc = quality.cell_geometry(nC, np.concatenate([i_own, b_own]), i_nei, Cf_, Sf_)
        vol = np.bincount(lab, np.abs(Vc), ncomp)
        if seed is not None:
            # only the region holding the seed point: the cell it lies in (not the nearest
            # centre, which across a thin wall can be a finer cell of the other region)
            ks, out = seed_cell(np.asarray(seed, float), Cc, Cf_, Sf_, i_own, i_nei, b_own)
            if out > 1e-6 * h0:
                log(f"WARNING: the seed point is in no cell (outside the fluid?): the nearest one, {out:.3g}"
                    " outside it, decides")
            drop = np.arange(ncomp) != lab[ks]
            log(f"seed point: the fluid region holding it kept, {int(drop.sum())} other regions removed")
        else:
            drop = vol < cfg["minRegionVolume"] * vol.sum()
            drop[np.argmax(vol)] = False            # never the main fluid region
        # where the regions are (volume-weighted centre, bounding box of the cell centres): to
        # tell a channel of its own from a fragment the cut left (#80)
        w = np.abs(Vc)
        cen = np.stack([np.bincount(lab, w * Cc[:, k], ncomp) for k in range(3)], 1) / np.maximum(vol, 1e-300)[:, None]
        lo_ = np.full((ncomp, 3), np.inf); hi_ = np.full((ncomp, 3), -np.inf)
        np.minimum.at(lo_, lab, Cc); np.maximum.at(hi_, lab, Cc)
        ncell = np.bincount(lab, minlength=ncomp)
        del Cc, ann, avv, Cf_, Sf_
        if drop.any():
            why = "not holding the seed point" if seed is not None else \
                f"volume below minRegionVolume {cfg['minRegionVolume']:g} of the total"
            order = np.flatnonzero(drop)[np.argsort(-vol[drop])]
            for k in order[:10].tolist():
                log(f"  removed fluid region: {ncell[k]} cells, volume {vol[k]:.3g} ({vol[k] / vol.sum():.2e} of the"
                    f" total), centre ({cen[k, 0]:.4g} {cen[k, 1]:.4g} {cen[k, 2]:.4g}), cells in"
                    f" ({lo_[k, 0]:.4g} {lo_[k, 1]:.4g} {lo_[k, 2]:.4g}) - ({hi_[k, 0]:.4g} {hi_[k, 1]:.4g}"
                    f" {hi_[k, 2]:.4g}): {why}")
            if len(order) > 10:
                log(f"  ... and {len(order) - 10} more removed fluid regions")
            kc = ~drop[lab]
            new = np.cumsum(kc) - 1
            ki = kc[i_own]
            i_occ, i_own, i_nei = i_occ[ki], new[i_own[ki]], new[i_nei[ki]]
            kb = kc[b_own]
            fc, _ = quality.face_geometry(P, quality.FlatFaces(gather(b_occ[~kb])))
            removed = np.unique(dom.region[dom.closest(fc)[2]])
            b_occ, b_own = b_occ[kb], new[b_own[kb]]
            cell_zone = cell_zone[kc]
            log(f"isolated fluid regions: {int(drop.sum())} removed ({int((~kc).sum())} cells,"
                f" volume {vol[drop].sum():.3g} = {vol[drop].sum() / vol.sum():.2e} of the total); a channel of"
                " its own that should stay: set minRegionVolume to 0 (or a seed point with externalFlow)")
            nC = int(kc.sum())
        checks["fluidRegions"] = int((~drop).sum())
        if (~drop).sum() > 1:
            big = np.sort(vol[~drop])[::-1]
            log(f"WARNING: the fluid has {len(big)} separate regions (volumes {', '.join(f'{v:.3g}' for v in big[:6])})"
                " - check for gaps closed by the mesh")

    T.mark("isolated fluid regions")
    # ------------------------------------------------------------ patches
    bnn, bverts = gather(b_occ)
    ffb = quality.FlatFaces((bnn, bverts))
    bC, bS = quality.face_geometry(P, ffb)
    # volume check: the mesh volume (divergence theorem over the boundary) against the STL's
    # signed volume.  A large mismatch means an open or self-intersecting STL (parity gives
    # the wrong inside) or fluid lost to features thinner than the cells
    vmesh = float(np.einsum("ij,ij->", bC, bS)) / 3.0
    vstl = abs(dom.repair["volume"])
    if cfg.get("_externalFill") or (cfg.get("insidePoint") is not None and dom.repair["openEdges"]):
        log(f"volume check: skipped (the STL is not closed{', or the bodies are filled around' if cfg.get('_externalFill') else ''});"
            f" mesh volume {vmesh:.6g}")
        checks["volume"] = {"mesh": vmesh, "stl": None, "difference": None}
    elif dom.repair["inconsistentEdges"] or vstl <= 0:
        log(f"volume check: skipped (STL orientation inconsistent); mesh volume {vmesh:.6g}")
        checks["volume"] = {"mesh": vmesh, "stl": None, "difference": None}
    else:
        dv = vmesh / vstl - 1.0
        checks["volume"] = {"mesh": vmesh, "stl": vstl, "difference": dv}
        log(f"volume check: mesh {vmesh:.6g}, STL {vstl:.6g} ({dv:+.2%})")
        if abs(dv) > float(cfg["volumeCheckTolerance"]):
            log(f"WARNING: mesh volume differs from the STL volume by {dv:+.1%} - the STL may be open or"
                f" self-intersecting, or fluid thinner than the cells was cut off")
    T.mark("volume check")
    _, dd, tid = dom.closest(bC)
    reg = dom.region[tid]
    log(f"boundary faces: max distance of face centre from STL {dd.max():.3g}"
        f" ({dd.max() / hmin:.2f} x smallest cell)")
    checks["boundaryDistance"] = {"max": float(dd.max()), "smallestCells": float(dd.max() / hmin)}
    if dd.max() > 0.75 * h0:
        log("WARNING: boundary faces far from the STL - check that the STL is watertight")
    ptypes = cfg["patchTypes"]
    if len(dom.names) > 1:
        is_wall = np.array([ptypes.get(name, dom_types.get(name, "wall")) == "wall" for name in dom.names])
        ft, rt = faces_across_flat_patches(dom, bC, bS, reg, dd, is_wall)
        if len(ft):
            log(f"patches: {len(ft)} faces across a flat patch (closing a gap narrower than the cells) to the wall"
                " beside it: " + ", ".join(
                    f"{k} {dom.names[a]} -> {dom.names[b]}" for (a, b), k in
                    zip(*np.unique(np.stack([reg[ft], rt], 1), axis=0, return_counts=True))))
            reg[ft] = rt
        fm, rm, fs, parts, rs = split_faces_off_flat_walls(P, dom, bnn, bverts, bS, reg, is_wall)
        if len(fm) or len(fs):
            log(f"patches: {len(fm) + len(fs)} faces of flat walls reaching onto another wall (closing a gap narrower"
                f" than the cells): {len(fs)} split at the plane, {len(fm)} to the other wall")
            reg[fm] = rm
            # the split faces as new faces at the end of the lists: the part in the plane, the rest
            new = [q for pr in parts for q in pr]
            if new:
                nn_new = np.array([len(q) for q in new], np.int64)
                first = len(o_n)
                o_ptr = np.concatenate([np.asarray(o_ptr[:first], np.int64),
                                        len(o_verts) + np.concatenate([[0], np.cumsum(nn_new)])])
                o_n = np.concatenate([o_n, nn_new])
                o_verts = np.concatenate([o_verts, np.concatenate(new)])
                ids = first + np.arange(len(new))
                b_occ, b_own = b_occ.copy(), np.asarray(b_own)
                b_occ[fs] = ids[0::2]
                b_occ = np.concatenate([b_occ, ids[1::2]])
                b_own = np.concatenate([b_own, b_own[fs]])
                reg = np.concatenate([reg, rs])
    patches, b_order = [], []
    start = len(i_occ)
    for r, name in enumerate(dom.names):
        sel = np.nonzero(reg == r)[0]
        sel = sel[np.argsort(b_own[sel], kind="stable")]
        patches.append(dict(name=name, type=ptypes.get(name, dom_types.get(name, "wall")), startFace=start,
                            nFaces=len(sel)))
        b_order.append(sel)
        start += len(sel)
    b_order = np.concatenate(b_order)
    # a solid with fluid on one side that got no face: thinner or smaller than the cells (#142)
    # (fluid on both sides: read_input; on none, in another body for example: nothing to find)
    empty = [r for r, p in enumerate(patches) if not p["nFaces"] and r not in removed]
    lost = [dom.names[r] for r, (one, _) in _fluid_sides(dom, np.full(len(patches), hmin), empty).items() if one >= 0.01]
    if lost:
        log(f"WARNING: the solids {lost} touch the fluid but got no faces in the mesh: they are smaller than"
            " the cells there")
    all_occ = np.concatenate([i_occ, b_occ[b_order]])
    owner = np.concatenate([i_own, b_own[b_order]])
    neighbour = i_nei
    T.mark("patches (nearest STL triangle)")
    nn_, vv = gather(all_occ)
    del o_verts
    o_ptr = o_n = all_occ = i_occ = b_occ = b_own = b_order = reg = vol = bC = tid = dd = None
    nn_, vv, owner, neighbour, patches, nd, nw = drop_degenerate_faces(P, nn_, vv, owner, neighbour, patches,
                                                                       1e-9 * hmin)
    if nd or nw:
        log(f"degenerate faces: {nw} vertices joined to a vertex at the same point, {nd} faces folded onto a"
            " point or a line dropped")
    if cfg["mergeWallFaces"]:
        nn_, vv, owner, patches, nj = merge_coplanar_wall_faces(P, nn_, vv, owner, len(neighbour), patches,
                                                                max_angle=FLAT_WALL_ANGLE)
        log(f"wall faces: {nj} coplanar pieces joined to their neighbour in the same cell")
        nn_, vv, owner, patches, nsk = join_skewed_wall_faces(P, nn_, vv, owner, neighbour, patches, nC)
        if nsk:
            log(f"wall faces: {nsk} faces skewed over 4 joined to a wall face of their cell")
        nn_, vv, owner, neighbour, patches, ne, ng = collapse_skewed_faces(
            P, nn_, vv, owner, neighbour, patches, nC, cell_zone, CHECKMESH_LIMITS["maxSkewness"],
            CHECKMESH_LIMITS["maxNonOrtho"])
        if ne:
            log(f"short edges: {ne} collapsed at faces skewed over 4 ({ng} faces gone)")
    T.mark("face lists and coplanar wall faces")

    # ------------------------------------------------------------ zones
    if any(not z["conforming"] for z in zones):
        # non-conforming zones (MRF only needs the cellZone): cells whose centre is inside
        ffa = quality.FlatFaces((nn_, vv))
        Cf_, Sf_ = quality.face_geometry(P, ffa)
        Cc, _ = quality.cell_geometry(nC, owner, neighbour, Cf_, Sf_)
        del ffa, Cf_, Sf_
        for zi, z in enumerate(zones):
            if not z["conforming"]:
                ins = (cell_zone < 0) & (z["geom"].sdf(Cc) < 0)
                cell_zone[ins] = zi
                log(f"zone '{z['name']}' (non-conforming): {int(ins.sum())} cells with the centre inside")
        del Cc
    cell_zones, face_zones = {}, {}
    for zi, z in enumerate(zones):
        cell_zones[z["name"]] = np.nonzero(cell_zone == zi)[0]
        zo = cell_zone[owner[:len(neighbour)]] == zi
        zn = cell_zone[neighbour] == zi
        fz = np.nonzero(zo != zn)[0]
        face_zones[z["name"] + "_interface"] = (fz, ~zo[fz])   # flip: normal points into zone
    region_zones = None
    if any(z.get("kind") == "region" for z in zones):
        # every cell in a region's zone (splitMeshRegions -cellZonesOnly): the rest is the
        # default region
        rot = [zi for zi, z in enumerate(zones) if z.get("kind") == "rotating"]
        if rot:
            # rotating zones (MRF) in the default region (#81): the regions go to a file of
            # their own (regionZones, the rotating cells in the default region) and cellZones
            # keeps the rotating zones, which splitMeshRegions -cellZonesFileOnly regionZones
            # carries into the region meshes
            dflt = (cell_zone < 0) | np.isin(cell_zone, rot)
            region_zones = {z["name"]: cell_zones.pop(z["name"]) for z in zones if z.get("kind") == "region"}
            region_zones[cfg["defaultRegion"]] = np.nonzero(dflt)[0]
            log("regions: " + ", ".join(f"{n} {len(c)} cells" for n, c in region_zones.items())
                + "; rotating zones in " + cfg["defaultRegion"] + ": "
                + ", ".join(f"{n} {len(c)} cells" for n, c in cell_zones.items()))
        else:
            cell_zones[cfg["defaultRegion"]] = np.nonzero(cell_zone < 0)[0]
            log("regions: " + ", ".join(f"{n} {len(c)} cells" for n, c in cell_zones.items()))

    T.mark("zones")
    # ------------------------------------------------------------ compact points
    S.put(locals(), "cell_zone", "cell_zones", "face_zones", "neighbour", "nn_", "owner", "patches",
                    "region_zones", "vv")


def _stage_finish(S):
    """the points compacted, the leak check and wall pockets: the mesh"""
    P, T, cell_zone, cell_zones, cfg, checks = S.take("P", "T", "cell_zone", "cell_zones", "cfg", "checks")
    dom, face_zones, hmin, leaves_total, log = S.take("dom", "face_zones", "hmin", "leaves_total", "log")
    neighbour, nn_, owner, patches = S.take("neighbour", "nn_", "owner", "patches")
    region_zones, vv, walls_last_pass, zones = S.take("region_zones", "vv", "walls_last_pass", "zones")
    used = np.zeros(len(P), bool)
    used[vv] = True
    remap = np.cumsum(used) - 1
    Pout = P[used]
    faces = (nn_, remap[vv])
    P = used = remap = vv = None        # the uncompacted points: done (memory)
    T("patches, zones, renumbering")
    if cfg["checkLeaks"]:
        # fluid joined through a solid wall (thinner than the cells there) breaks the
        # simulation: report it loudly
        geom = dict(points=Pout, faces=faces, owner=owner, neighbour=neighbour)
        # lines next to the free end of a wall (the fluid meets around it within the cell)
        # do not count
        lst = {}
        nw, Xw, leak_lines = diagnose.through_wall(dom, Pout, faces, owner, neighbour, geom=geom, mark=T.mark,
                                                   ends=diagnose.wall_ends(dom, cfg["featureAngle"]), stats=lst,
                                                   segments=True)
        checks["leak"] = {"lines": int(nw), "at": [[float(v) for v in x] for x in np.asarray(Xw)[:5]],
                          "atWallEnds": int(lst.get("atWallEnds", 0))}
        if lst.get("atWallEnds"):
            log(f"leak check: {lst['atWallEnds']} lines through a wall next to its free end not counted"
                " (the fluid meets around the end within the cell)")
        if nw:
            log(f"WARNING: leak check: {nw} lines within cells cross a solid wall (fluid on both"
                f" sides joined; refine there), e.g. at " + ", ".join(
                    "(" + " ".join(f"{v:.6g}" for v in x) + ")" for x in Xw[:5]))
            if walls_last_pass:
                nf = int(cfg["fillThinWalls"])
                log(f"WARNING: leak check: fillThinWalls ({nf}) used all its passes, with walls left in"
                    f" {walls_last_pass} cells: walls thinner than {hmin / 2 ** nf:.3g}"
                    f" (the smallest cell / 2^{nf}) may vanish - raise fillThinWalls")
        else:
            log("leak check: no fluid connection through a solid wall")
        T("leak check")
    else:
        geom = leak_lines = None
    checks["wallPockets"] = wall_pocket_check(Pout, faces, owner, neighbour, patches, geom, log)
    T("wall pockets")
    return dict(points=Pout, faces=faces, owner=owner, neighbour=neighbour, patches=patches,
                cell_zones=cell_zones, face_zones=face_zones, region_zones=region_zones, zones=zones, timer=T,
                cell_zone=cell_zone, leaves=leaves_total, geometry=geom, checks=checks, leak_lines=leak_lines)


@paused_gc
def generate(cfg, log=print):
    """the mesh of the meshDict cfg, stage by stage (the _stage_ functions above, in the order of the log)"""
    S = _StageData(cfg=cfg, log=log)
    _stage_input(S)
    _stage_sources(S)
    _stage_octree(S)
    _stage_cells(S)
    _stage_level_set(S)
    _stage_snap(S)
    _stage_classify(S)
    _stage_domain_cut(S)
    _stage_zone_cuts(S)
    _stage_distorted(S)
    _stage_merge(S)
    _stage_number(S)
    _stage_assemble(S)
    return _stage_finish(S)


def wall_pocket_check(points, faces, owner, neighbour, patches, geom=None, log=print):
    """the pockets of small cells at walls joined to the fluid through one cell only
    (quality.wall_pockets, v2.4.1, #111) of the mesh before the layers: logged (a warning when there
    are any) and returned for the report's checks.wallPockets: {count, ratio, items (up to
    10, the smallest volume ratio first)}.  geom: the leak check's face and cell geometry of
    this mesh, if there is one"""
    if geom is not None and "V" in geom:
        C, V = geom["C"], geom["V"]
    else:
        Cf, Sf = quality.face_geometry(points, quality.FlatFaces(faces))
        nC = int(max(owner.max(), neighbour.max() if len(neighbour) else 0)) + 1
        C, V = quality.cell_geometry(nC, owner, neighbour, Cf, Sf)
    pk = quality.wall_pockets(owner, neighbour, V, C, patches)
    rep = {"count": len(pk), "ratio": quality.POCKET_RATIO, "items": pk[:10]}
    if pk:
        log(f"WARNING: {len(pk)} pockets of small cells at a wall joined to the fluid through one cell only"
            f" (cells below {quality.POCKET_RATIO:g} of their largest neighbour's volume; solvers can give extreme"
            " pressures in them), e.g. " + ", ".join(
                f"{len(p['cells'])} cells of {p['volumeRatio']:.2g} of cell {p['joinedTo']}'s volume at"
                f" ({' '.join(f'{x:.6g}' for x in p['at'])}) on {', '.join(p['patches'])}" for p in pk[:3]))
    else:
        log("wall pockets: no small cells at a wall joined to the fluid through one cell only")
    return rep


CHECKMESH_LIMITS = {"maxNonOrtho": 70.0, "maxSkewness": 4.0}    # what OpenFOAM's checkMesh fails on


def checkmesh_limits_check(q, owner, mq=None, log=print, worst=3):
    """the faces over OpenFOAM checkMesh's limits (CHECKMESH_LIMITS), for the report's
    checks.checkMeshLimits (#144): per limit {limit, over, worst: [[value, at]]} (at: the owner
    cell centre), and checked: the limits meshQuality does not set.  Those are warned of
    (quality.checkMeshLimits); a limit meshQuality sets is its criterion (quality.criteria)."""
    nI = len(q["_nonorth"])
    own = np.asarray(owner)
    C = q["_C"]
    vals = {"maxNonOrtho": (q["_nonorth"], own[:nI]),
            "maxSkewness": (np.concatenate([q["_skew"], q["_skew_b"]]), own)}
    rep, msg = {"checked": [k for k in CHECKMESH_LIMITS if k not in (mq or {})]}, []
    for key, lim in CHECKMESH_LIMITS.items():
        v, oc = vals[key]
        over = np.flatnonzero(v > lim)
        top = over[np.argsort(-v[over])][:worst]
        rep[key] = {"limit": lim, "over": int(len(over)),
                    "worst": [[float(v[i]), [round(float(x), 6) for x in C[oc[i]]]] for i in top]}
        if len(over) and key in rep["checked"]:
            msg.append(f"{len(over)} over {'non-orthogonality' if key == 'maxNonOrtho' else 'skewness'} {lim:g}"
                       " (worst " + ", ".join(f"{x:.3g} at ({c[0]:.4g} {c[1]:.4g} {c[2]:.4g})"
                                              for x, c in rep[key]["worst"]) + ")")
    if msg:
        log("WARNING: faces over checkMesh's limits, which meshQuality does not set: " + "; ".join(msg))
    # inverted face pyramids fail checkMesh whatever the limits (as non-positive volumes do);
    # measured as both OpenFOAM lines compute warped faces (quality.check, #158)
    nbp = int(q.get("nBadPyramids", 0))
    rep["facePyramids"] = {"org": int(q.get("nBadPyramidsOrg", nbp)), "com": int(q.get("nBadPyramidsCom", nbp))}
    if nbp:
        log(f"WARNING: {nbp} faces with an inverted face pyramid (checkMesh fails on them;"
            f" {rep['facePyramids']['org']} as openfoam.org computes warped faces,"
            f" {rep['facePyramids']['com']} as openfoam.com does)")
    return rep


def open_cell_check(q, log=print):
    """the cells whose faces do not close them (quality.check's nOpenCells, #118), for the
    report's checks.openCells: {count, geometric (closedness above quality.CLOSED_TOL, what
    checkMesh calls open cells), topological (edges of their faces without a partner, the
    faces closing them numerically), maxClosedness, items (up to 10, the worst first: cell,
    closedness, openEdges, at)}.  A warning when there are any"""
    oc = q.get("_open")
    if oc is None:
        return {"count": 0, "geometric": 0, "topological": 0, "maxClosedness": float(q["maxClosedness"]),
                "items": []}
    c, cl, oe = oc
    C = q["_C"]
    items = [{"cell": int(c[i]), "closedness": float(cl[i]), "openEdges": int(oe[i]),
              "at": [round(float(x), 6) for x in C[c[i]]]} for i in range(min(10, len(c)))]
    ng = int(np.sum(cl > quality.CLOSED_TOL))
    rep = {"count": int(len(c)), "geometric": ng, "topological": int(len(c)) - ng,
           "maxClosedness": float(q["maxClosedness"]), "items": items}
    if len(c):
        log(f"WARNING: {len(c)} open cells: their faces do not close them ({ng} with closedness over"
            f" {quality.CLOSED_TOL:g}, which checkMesh reports, {len(c) - ng} with faces that do not share"
            f" their edges), e.g. " + ", ".join(
                f"cell {it['cell']} at ({' '.join(f'{x:.6g}' for x in it['at'])}), closedness"
                f" {it['closedness']:.2g}, {it['openEdges']} edges without a partner" for it in items[:3]))
    return rep


def _n_cells(R):
    nei = R["neighbour"]
    return int(max(R["owner"].max(), nei.max() if len(nei) else 0)) + 1


def patch_groups(patches, groups, log=print):
    """the patches with the groups patchGroups gives them (written in inGroups of the boundary)"""
    names = [p["name"] for p in patches]
    for k in groups:
        if k not in names and not k.startswith(("_", "//")):
            log(f"WARNING: meshDict: patchGroups names {k!r}, which is not a solid of the domain STL nor a"
                f" patch of the mesh (patches: {', '.join(names)}); it is ignored")
    return [dict(p, groups=list(groups[p["name"]])) if groups.get(p["name"]) else p for p in patches]


def final_patches(patches, cfg, log=print):
    """the patches as written: with their groups (patchGroups), and without those that have no
    faces where keepEmptyPatches is false (but the coupled ones)"""
    patches = patch_groups(patches, cfg.get("patchGroups") or {}, log)
    if not cfg.get("keepEmptyPatches", True):
        empty = [p["name"] for p in patches if not p["nFaces"] and p["type"] not in ("cyclicAMI", "cyclic", "processor")]
        if empty:
            log(f"patches without faces not written (keepEmptyPatches false): {', '.join(empty)}")
            patches = [p for p in patches if p["name"] not in empty]
    return patches


def run(config_path, case_dir=None, log=print, check=True, report=True, layers_only=False, snappy=False,
        progress=None, levels=None):
    """mesh the case of a meshDict: generate, layers, sliding interfaces, write, decompose, check.
    layers_only: the mesh before the layers from an earlier run of the case (prelayers.py)
    instead of generate, for other addLayers settings.  snappy: config_path None, the meshDict
    made from the snappyHexMesh case case_dir (snappy.py; the report's convert holds it and its notes).
    Also builds the JSON report of the run (report.py): R["report"], or the .report of the
    exception that stopped it, Ctrl-C too (a MeshQualityError also carries the mesh as .result); report True
    writes it to CASE/cutmesh_report.json when the case directory is known.  progress: called with the
    name of each stage (of the log) that ended.  levels: a dict that gets the featureLevel in effect and
    the maxLevel"""
    from . import report as rpt
    lines, ctx, t0 = [], {"case": case_dir}, time.time()

    def log_all(s):
        lines.append(str(s))
        log(s)
    try:
        if snappy:
            from .snappy import convert
            log_all(f"cutmesh {__version__}: the meshDict from the snappyHexMesh case {case_dir}")
            d, notes = convert(case_dir, log_all)
            ctx["convert"] = {"file": None, "meshDict": dict(d), "notes": notes}
            config_path = dict(d, _base=case_dir)
        R = _run(config_path, case_dir, log_all, check, ctx, layers_only, progress, levels)
    except (Exception, KeyboardInterrupt) as e:
        R = ctx.get("R")
        if isinstance(e, MeshQualityError):
            e.result = R
        try:                             # never hide the error behind one of the report
            e.report = rpt.build("mesh", lines, R=R, case=ctx["case"], exc=e, seconds=time.time() - t0,
                                 extra={"convert": ctx["convert"]} if ctx.get("convert") else None)
            if report and ctx["case"] and os.path.isdir(ctx["case"]):
                rpt.write(ctx["case"], e.report)
        except Exception as e2:          # noqa: BLE001
            log(f"note: the JSON report was not written ({type(e2).__name__}: {e2})")
        raise
    R["report"] = rpt.build("mesh", lines, R=R, case=ctx["case"], seconds=time.time() - t0,
                            extra={"convert": ctx["convert"]} if ctx.get("convert") else None)
    if report:
        try:
            rpt.write(ctx["case"], R["report"])
        except OSError as e:             # the mesh is written: keep it a success
            log(f"note: {os.path.join(ctx['case'], rpt.REPORT_FILE)} was not written ({e})")
    return R


def _run(config_path, case_dir, log, check, ctx, layers_only=False, progress=None, levels=None):
    cfg = load_config(config_path)
    cfg["_progress"], cfg["_levels"] = progress, levels
    case_dir = case_dir or _rel(cfg, cfg.get("case", "."))
    ctx["case"] = case_dir
    cfg["_case"] = case_dir          # (where read_input writes the path of an insidePoint leak)
    if os.path.exists(case_dir) and not os.path.isdir(case_dir):
        raise ConfigError(f"the case must be a directory, but {case_dir} is a file")
    if cfg.get("decompose"):
        from .decompose import blocking_processor_dirs
        bad = blocking_processor_dirs(case_dir)
        if bad:          # before meshing: results of a parallel run are not written over
            raise ConfigError(f"decompose: {bad[0]} holds more than a mesh cutmesh wrote (results or fields of a"
                              " parallel run, or a mesh decomposePar wrote); remove the processor directories"
                              " to write the decomposed mesh")
    from . import prelayers
    if layers_only:
        if cfg.get("addLayers") is None:
            raise ConfigError("--layers-only: the meshDict has no addLayers")
        T = Timer(log)
        T.progress = progress
        log(f"cutmesh {__version__}")
        # the meshDict validated and the input read as a full run does (its warnings too)
        in_warn = []
        read_input(cfg, lambda s: (in_warn.append(str(s)) if "WARNING" in str(s) else None, log(s)))
        R = dict(prelayers.load(case_dir, cfg), timer=T)
        log(f"--layers-only: the mesh before the layers from {prelayers.path_of(case_dir)}"
            f" ({_n_cells(R)} cells); the other settings as when it was made")
        prelayers.replay_warnings(R.pop("_warnings"), in_warn, log)
        T("read the mesh before the layers")
    else:
        gen_warn = []
        R = generate(cfg, lambda s: (gen_warn.append(str(s)) if "WARNING" in str(s) else None, log(s)))
        T = R["timer"]
        if cfg.get("addLayers") is not None:
            prelayers.save(case_dir, R, cfg, gen_warn, log)
        else:
            prelayers.remove(case_dir, log)
    if cfg.get("addLayers") is not None:             # {} = layers with the default settings
        from .layers import add_layers
        # the interface of a non-conforming zone is a staircase between cells, not a
        # surface: it must not constrain the layers; its faceZone is rebuilt afterwards
        nc = [z["name"] for z in R["zones"] if not z["conforming"]]
        fz = {k: v for k, v in R["face_zones"].items() if k[:-len("_interface")] not in nc}
        R = add_layers(dict(R, face_zones=fz), layer_spec(cfg), log=log)
        if nc:
            nC = _n_cells(R)
            nI = len(R["neighbour"])
            fz = dict(R["face_zones"])
            for name in nc:
                inz = np.zeros(nC, bool); inz[R["cell_zones"][name]] = True
                zo, zn = inz[R["owner"][:nI]], inz[R["neighbour"]]
                f = np.nonzero(zo != zn)[0]
                fz[name + "_interface"] = (f, ~zo[f])        # flip: normal points into zone
            R["face_zones"] = fz
        T("boundary layers")
    ami_z = [z for z in R["zones"] if z["ami"]]
    if ami_z:
        from . import ami
        for z in ami_z:
            if cfg["amiExactRims"]:
                R, _, _ = ami.exact_rims(R, z["name"], z["geom"], cfg["featureAngle"], log=log)
            err = ami.axisymmetry_error(R, z["name"], z["geom"], z["origin"], z["axis"])
            hz = float(cfg["baseCellSize"]) / 2 ** max(int(z["surfaceLevel"]), 0)
            if err > 0.05 * hz:
                log(f"WARNING: zone '{z['name']}': its interface is not a surface of revolution about"
                    f" the axis {list(np.round(z['axis'], 6))} through {list(np.round(z['origin'], 6))}"
                    f" (turned by 7 degrees it is {err:.3g} off itself): the zone cannot slide."
                    " Check origin / axis")
            R = ami.split_interface(R, z["name"], cfg["openfoam"])
            st = R["ami_split"][z["name"]]
            log(f"zone '{z['name']}': {st['faces']} interface faces -> sliding-mesh patches "
                + " / ".join(ami.patch_names(z["name"], cfg["openfoam"]))
                + f", {st['points']} points duplicated on the zone side")
        T("sliding-mesh interfaces")
    R["patches"] = final_patches(R["patches"], cfg, log)
    # one flattening of the face lists serves the binary writer and the quality check
    ff = quality.FlatFaces(R["faces"]) if (check or cfg["writeFormat"] == "binary") else None
    write_polymesh(case_dir, R["points"], (ff.n, ff.v) if cfg["writeFormat"] == "binary" else R["faces"],
                   R["owner"], R["neighbour"], R["patches"],
                   R["cell_zones"], R["face_zones"], fmt=cfg["writeFormat"], region_zones=R.get("region_zones"))
    mrf_z = [z for z in R["zones"] if not z["ami"] and z.get("kind", "rotating") == "rotating"]
    reg_z = [z for z in R["zones"] if z.get("kind") == "region"]
    if reg_z:
        split = ("splitMeshRegions -cellZonesFileOnly regionZones" if R.get("region_zones")
                 else "splitMeshRegions -cellZonesOnly")
        if cfg["writeRegionProperties"]:
            write_region_properties(case_dir, cfg["defaultRegion"], reg_z, cfg["defaultRegionType"], log, split)
        else:
            log("regions: constant/regionProperties not written (writeRegionProperties false); split with "
                + split)
        from .ami import _zones_in
        dr = cfg["defaultRegion"]
        rp = os.path.join(case_dir, "constant", dr, "MRFProperties")
        if R.get("region_zones") and mrf_z:
            # the rotating zones stay cell zones of the default region after the split: its
            # MRFProperties is where the solver of the region reads it
            if cfg["writeMRFProperties"]:
                found = _zones_in(rp)
                if found is None or found[1]:
                    write_mrf(case_dir, mrf_z, region=dr)
                    log(f"regions: rotating zones {[z['name'] for z in mrf_z]} in {dr}: wrote"
                        f" constant/{dr}/MRFProperties (the zones stay cell zones of {dr} after the split)")
                else:
                    log(f"regions: constant/{dr}/MRFProperties kept (not written by cutmesh)")
        else:
            found = _zones_in(rp)
            if found is not None and found[1]:
                os.remove(rp)
                log(f"constant/{dr}/MRFProperties: removed (left from an earlier run; no rotating zones in {dr})")
    else:
        tidy_region_properties(case_dir, log)
    if cfg["writeMRFProperties"] and mrf_z:
        write_mrf(case_dir, mrf_z)
    if ami_z:
        # an MRFProperties left from an earlier run must not keep the zones that now turn
        # with the mesh (rotating-frame terms on top of the motion)
        nd = ami.drop_mrf_entries(case_dir, [z["name"] for z in ami_z])
        if nd:
            log(f"MRFProperties: removed {nd} entr{'y' if nd == 1 else 'ies'} of sliding-mesh zones")
    if ami_z and cfg["writeDynamicMeshDict"]:
        ami.write_dynamic_mesh_dict(case_dir, ami_z, cfg["openfoam"])
    from . import ami as _ami
    _ami.tidy_extra_files(case_dir, [z["name"] for z in mrf_z], [z["name"] for z in ami_z],
                          wrote_mrf=bool(cfg["writeMRFProperties"] and mrf_z),
                          wrote_dynamic=bool(ami_z and cfg["writeDynamicMeshDict"]), log=log)
    if ami_z:
        hint = ami.couple_hint([z["name"] for z in ami_z], cfg["openfoam"])
        if hint:
            log(f"sliding mesh (openfoam.org): after reading the mesh run {hint}")
    leak = R["checks"].get("leak")
    vtk = write_leak_lines(case_dir, R.get("leak_lines") if leak and leak["lines"] else None, log)
    if leak is not None:
        leak["file"] = vtk
    T("write polyMesh")
    ctx["R"] = R                         # written: the report of a later failure shows it
    from . import decompose as dcm
    dc = cfg.get("decompose")
    if dc:
        groups = dcm.region_groups(R, R["zones"], cfg["defaultRegion"]) if dc.get("balanceRegions", True) else None
        R["decomposition"] = dcm.write_decomposed(case_dir, dict(R, faces=ff if ff is not None else R["faces"]),
                                                  int(dc["n"]), cfg["writeFormat"], groups,
                                                  dc.get("method", "auto"), log)
        T("decompose")
    else:
        dcm.tidy_processor_dirs(case_dir, log)
    if check or cfg.get("meshQuality"):
        # the leak check's face and cell geometry, if the mesh is still the one it saw
        g = R.get("geometry")
        same = g is not None and "C" in g and all(R[k] is g[k] for k in ("points", "faces", "owner", "neighbour"))
        if ff is None:
            ff = quality.FlatFaces(R["faces"])
        R["quality"] = quality.check(R["points"], ff, R["owner"], R["neighbour"], log=log if check else (lambda s: None),
                                     geom=(g["Cf"], g["Sf"], g["C"], g["V"]) if same else None)
        T("quality check")
        quality.symmetry_planes(R["patches"], R["quality"]["_Cf"], R["quality"]["_Sf"], log)
        R["checks"]["openCells"] = open_cell_check(R["quality"], log)
        R["checks"]["checkMeshLimits"] = checkmesh_limits_check(R["quality"], R["owner"], cfg.get("meshQuality"),
                                                                log if check else (lambda s: None))
    R.pop("geometry", None)              # (memory)
    # the layers before the quality criteria, which may stop the run (the report keeps them)
    if R.get("layer_stats"):
        from .layers import layer_report
        q = R.get("quality")
        R["layer_report"] = lr = layer_report(
            R.pop("layer_stats"), (R["owner"], R["neighbour"], q["_C"], q["_Cf"], q["_Sf"], q["_V"]) if q else None)
        tr = lr.get("thicknessRatio")
        if tr:
            log(f"addLayers: thickness of the cell outside the layers over the outermost layer: median"
                f" {tr['median']:.3g}, 95% {tr['p95']:.3g}, largest {tr['max']:.3g} at"
                f" ({' '.join(f'{x:.4g}' for x in tr['maxAt'])}); faces over "
                + ", ".join(f"{k}: {v}" for k, v in tr["over"].items()))
    if cfg.get("meshQuality"):
        R["quality_report"] = quality_report(cfg, R, log)
    nC = _n_cells(R)
    log(f"total {time.time() - T.t0:.1f}s, {nC} cells")
    if cfg["checkLeaks"] == "error" and leak and leak["lines"]:
        raise LeakError(f"{leak['lines']} lines within cells cross a solid wall (checkLeaks \"error\"); the mesh"
                        " was written for inspection" + (f", the lines to {vtk}" if vtk else ""))
    return R


LEAK_FILE = "cutmesh_leaks.vtk"
_LEAK_MARK = "cutmesh leak lines"


def _leak_file_of_cutmesh(path):
    """is the file at path one write_leak_lines wrote (its second line starts with the mark)?"""
    try:
        with open(path, encoding="ascii", errors="replace") as f:
            f.readline()
            return f.readline().startswith(_LEAK_MARK)
    except OSError:
        return False


def _leak_file_names(case_dir):
    """cutmesh_leaks.vtk and cutmesh_leaks_<k>.vtk in the case (the names write_leak_lines uses)"""
    try:
        names = os.listdir(case_dir)
    except OSError:
        return []
    return sorted(n for n in names if n == LEAK_FILE or re.fullmatch(r"cutmesh_leaks_\d+\.vtk", n))


def write_leak_lines(case_dir, S, log=print):
    """the leak lines S [n, 2, 3] (from a cell centre to a face centre through a solid wall)
    as line segments in CASE/cutmesh_leaks.vtk (legacy VTK, for ParaView) -> the file name,
    or None without lines (then the files left from an earlier run are removed).  A file of
    that name that cutmesh did not write is kept: the lines go to the first free name
    cutmesh_leaks_1.vtk, cutmesh_leaks_2.vtk, ... (or one of those cutmesh wrote)."""
    if S is None or not len(S):
        for name in _leak_file_names(case_dir):
            path = os.path.join(case_dir, name)
            if _leak_file_of_cutmesh(path):
                try:
                    os.remove(path)
                    log(f"{name}: removed (left from an earlier run)")
                except OSError:
                    pass
        return None
    name, k = LEAK_FILE, 0
    while os.path.exists(os.path.join(case_dir, name)) and not _leak_file_of_cutmesh(os.path.join(case_dir, name)):
        k += 1
        name = f"cutmesh_leaks_{k}.vtk"
    if k:
        log(f"leak check: {LEAK_FILE} was not written by cutmesh: kept, the lines go to {name}")
    path = os.path.join(case_dir, name)
    S = np.asarray(S, float).reshape(-1, 2, 3)
    n = len(S)
    try:
        with open(path, "w", encoding="ascii", newline="\n") as f:
            f.write(f"# vtk DataFile Version 3.0\n{_LEAK_MARK}: {n} lines from a cell centre to a face centre"
                    " through a solid wall\nASCII\nDATASET POLYDATA\n")
            f.write(f"POINTS {2 * n} double\n")
            np.savetxt(f, S.reshape(-1, 3), fmt="%.9g")
            f.write(f"LINES {n} {3 * n}\n")
            np.savetxt(f, np.column_stack([np.full(n, 2), 2 * np.arange(n), 2 * np.arange(n) + 1]), fmt="%d")
            f.write(f"CELL_DATA {n}\nSCALARS length double 1\nLOOKUP_TABLE default\n")
            np.savetxt(f, np.linalg.norm(S[:, 1] - S[:, 0], axis=1), fmt="%.6g")
    except OSError as e:
        log(f"note: {path} was not written ({e})")
        return None
    log(f"leak check: the {n} lines written to {path} (open it in ParaView with the mesh)")
    return name


def feature_refinement(cfg):
    """featureRefinement without its comment keys ("_note", "//...")"""
    return {k: v for k, v in (cfg.get("featureRefinement") or {}).items()
            if not (k.startswith("_") or k.startswith("//"))}


class MeshQualityError(Exception):
    """the mesh breaks the case's quality criteria (meshQuality with onViolation "error")"""


class LeakError(MeshQualityError):
    """fluid joined through a solid wall with checkLeaks "error" (the mesh is written)"""


def quality_limit(cfg, key, own_key=None, spec=None):
    """the value of a quality criterion for one stage: the stage's own setting where the
    meshDict gives it (own_key at the top level, or key in spec), else meshQuality's, else
    the stage's default"""
    mq = cfg.get("meshQuality") or {}
    if spec is not None:
        if key in spec:
            return spec[key]
        return mq.get(key, spec.get(key))
    if own_key in cfg.get("_given", ()) or key not in mq:
        return cfg[own_key]
    return mq[key]


def layer_spec(cfg):
    """addLayers with meshQuality's criteria where addLayers leaves them out"""
    spec = dict(cfg["addLayers"] or {}, _joinWalls=cfg["mergeWallFaces"])
    mq = cfg.get("meshQuality") or {}
    for k in ("maxNonOrtho", "maxSkewness"):
        if k not in spec and k in mq:
            spec[k] = mq[k]
    if "relaxed" not in spec and mq.get("relaxed"):
        spec["relaxed"] = dict(mq["relaxed"])
    return spec


def quality_report(cfg, R, log=print, worst=3):
    """the faces breaking meshQuality: per criterion the count over the strict limit, of
    those the count over the relaxed one, the worst values and where they are (the owner
    cell centre), and the relaxation the boundary layers applied.  onViolation "error" raises
    MeshQualityError when a face breaks the relaxed limit (the strict one without relaxed) or
    a cell has no positive volume.  Returns the report as a dict."""
    mq = cfg["meshQuality"]
    q = R["quality"]
    rx = mq.get("relaxed") or {}
    own = np.asarray(R["owner"])
    nI = len(R["neighbour"])
    C = q["_C"]
    vals = {"maxNonOrtho": (q["_nonorth"], own[:nI]),
            "maxSkewness": (np.concatenate([q["_skew"], q["_skew_b"]]), own)}
    oc = q.get("_open")
    n_open = int(np.sum(oc[1] > quality.CLOSED_TOL)) if oc is not None else 0
    rep = {"criteria": {}, "relaxed": dict(rx), "nNegVol": int(q["nNegVol"]), "nOpenCells": n_open,
           "layerCellsRelaxed": R.get("layer_relaxed")}
    # cells of no positive volume, and those whose faces do not close them (checkMesh's open
    # cells), break any criteria
    fail = q["nNegVol"] > 0 or n_open > 0 or q.get("nBadPyramids", 0) > 0
    if n_open:
        log(f"meshQuality: {n_open} open cells (closedness over {quality.CLOSED_TOL:g})")
    for key, (v, oc) in vals.items():
        if key not in mq:
            continue
        lim, rlim = float(mq[key]), float(rx.get(key, mq[key]))
        over = np.flatnonzero(v > lim)
        n_rx = int((v > rlim).sum())
        top = over[np.argsort(-v[over])][:worst]
        where = [(float(v[i]), [round(float(x), 6) for x in C[oc[i]]]) for i in top]
        rep["criteria"][key] = {"limit": lim, "relaxedLimit": rlim, "over": int(len(over)), "overRelaxed": n_rx,
                                "worst": where}
        if len(over):
            log(f"meshQuality: {len(over)} faces over {key} {lim:g}"
                + (f", {n_rx} of them over the relaxed {rlim:g}" if rlim != lim else "")
                + "; worst " + ", ".join(f"{x:.3g} at ({c[0]:.4g} {c[1]:.4g} {c[2]:.4g})" for x, c in where))
        else:
            log(f"meshQuality: no face over {key} {lim:g}")
        fail |= n_rx > 0
    if R.get("layer_relaxed"):
        log(f"meshQuality: the boundary layers kept {R['layer_relaxed']} cells under the relaxed criteria")
    rep["passed"] = not fail
    R["quality_report"] = rep            # also when it raises (the JSON report)
    if fail and mq.get("onViolation", "warn") == "error":
        raise MeshQualityError("the mesh breaks meshQuality (see the meshQuality lines of the log); it was written"
                               " for inspection")
    if fail:
        log("WARNING: meshQuality: the mesh breaks the criteria (onViolation \"error\" would stop here)")
    return rep


REGION_PROPERTIES_MARK = "// generated by cutmesh: the cell zones of the mesh by type"


def tidy_region_properties(case_dir, log=print):
    """constant/regionProperties left in the case by an earlier run with regions, for a mesh
    without them (its cell zones are gone; tools reading the file would still take the case
    for a multi-region one).  Removed when cutmesh wrote it; a file the user wrote is kept,
    with a warning.  Returns True when a file was removed."""
    p = os.path.join(case_dir, "constant", "regionProperties")
    if not os.path.isfile(p):
        return False
    with open(p, encoding="utf-8", errors="replace") as f:
        ours = REGION_PROPERTIES_MARK in f.read()
    if ours:
        os.remove(p)
        log("constant/regionProperties: removed (left from an earlier run; this mesh has no regions)")
        return True
    log("WARNING: constant/regionProperties (not written by cutmesh) is in the case, but this mesh"
        " has no regions: edit or remove it")
    return False


def region_properties_names(text):
    """the region names listed in a regionProperties file: the entries of the lists after the
    region types (fluid (a b) solid (c)), comments left out"""
    text = re.sub(r"/\*.*?\*/", " ", text, flags=re.S)
    text = re.sub(r"//[^\n]*", " ", text)
    return {n for grp in re.findall(r"\b\w+\s*\(([^()]*)\)", text) for n in grp.split()}


def write_region_properties(case_dir, default, regions, default_type="fluid", log=print,
                            split="splitMeshRegions -cellZonesOnly"):
    """constant/regionProperties of a multi-region case (chtMultiRegionFoam): the regions by
    type, the default region of default_type.  A file cutmesh wrote is replaced; one the
    user wrote (without cutmesh's mark) is kept, with a warning when it does not name every
    region.  Returns True when the file was written."""
    d = os.path.join(case_dir, "constant")
    os.makedirs(d, exist_ok=True)
    p = os.path.join(d, "regionProperties")
    names = [default] + [z["name"] for z in regions]
    if os.path.isfile(p):
        with open(p, encoding="utf-8", errors="replace") as f:
            old = f.read()
        if REGION_PROPERTIES_MARK not in old:
            listed = region_properties_names(old)
            missing = [n for n in names if n not in listed]
            log("constant/regionProperties: kept (not written by cutmesh)"
                + (f"; WARNING: it does not name the regions {missing}" if missing else ""))
            return False
    rt = {z["name"]: z["rtype"] for z in regions}
    rt[default] = default_type
    fluid = [n for n in names if rt[n] == "fluid"]
    solid = [n for n in names if rt[n] == "solid"]
    log(f"regions: wrote constant/regionProperties (fluid {fluid}, solid {solid}); split with {split}")
    with open(p, "w") as f:
        f.write("""FoamFile
{
    format      ascii;
    class       dictionary;
    location    "constant";
    object      regionProperties;
}
// generated by cutmesh: the cell zones of the mesh by type (""" + split + """
// makes them regions)

regions
(
    fluid       (""" + " ".join(fluid) + """)
    solid       (""" + " ".join(solid) + """)
);
""")
    return True


def write_mrf(case_dir, zones, region=None):
    """constant/MRFProperties (constant/<region>/MRFProperties for the region the zones lie
    in after splitMeshRegions)"""
    loc = "constant" + (f"/{region}" if region else "")
    d = os.path.join(case_dir, *loc.split("/"))
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "MRFProperties"), "w") as f:
        f.write("""FoamFile
{
    format      ascii;
    class       dictionary;
    location    \"""" + loc + """\";
    object      MRFProperties;
}
// generated by cutmesh - set omega and nonRotatingPatches for your case

""")
        for z in zones:
            o, a = z["origin"], z["axis"]
            nr = " ".join(z["nonRotatingPatches"])
            f.write(f"""MRF_{z['name']}
{{
    cellZone    {z['name']};
    active      yes;
    nonRotatingPatches ({nr});
    origin      ({o[0]:.9g} {o[1]:.9g} {o[2]:.9g});
    axis        ({a[0]:.9g} {a[1]:.9g} {a[2]:.9g});
    omega       {z['omega']:.9g}; // [rad/s]
}}

""")
