"""The domain of an external flow: an axis-aligned box with bodies taken out (v1.2.0).

    "externalFlow": {"box": {"min": [x, y, z], "max": [x, y, z]},
                     "bodies": ["car.stl", ...],
                     "names": {"xmin": "inlet", "xmax": "outlet", "zmin": "ground", ...},
                     "seed": [x, y, z], "method": "auto"}

(instead of "domain", an STL path, or a list of them: one per patch).

The fluid is the box minus the union of the bodies, so bodies may touch or cut the box
faces (a car on the ground, a building sunk into it) and each other.  method "boolean":
the fluid made into one closed triangulated surface by a mesh boolean (manifold3d); the
lines where they meet are edges of the result (feature edges for the mesher).  method
"fill" (v2.4.0): the box faces and the bodies' triangles as they are, the fluid filled from
seed without crossing them (flood.py, exclusive: only the seed's region is fluid), so the
bodies need not be closed (a hole smaller than about 1.5 cells of its level is closed).
"auto" (the default): boolean if manifold3d is installed and every body is closed, else
fill.  The box faces become the patches
xmin, xmax, ymin, ymax, zmin, zmax (renamed by names; faces given one name make one
patch, of type patch unless patchTypes says otherwise); the solids of the body STLs keep
their names (walls).  seed: only the fluid region holding this point is kept (mesher).

domain_solids reads either.
"""
import difflib
import os

import numpy as np

from .geometry import STLError, read_surface

BOX_FACES = ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")


def is_external(cfg):
    return cfg.get("externalFlow") is not None


def _rel(cfg, p):
    return p if os.path.isabs(p) else os.path.join(cfg.get("_base", "."), p)


def _box(lo, hi):
    """points and triangles of an axis-aligned box (outward), and the face of each triangle
    (indices into BOX_FACES)"""
    x0, y0, z0 = lo
    x1, y1, z1 = hi
    V = np.array([[x0, y0, z0], [x1, y0, z0], [x1, y1, z0], [x0, y1, z0],
                  [x0, y0, z1], [x1, y0, z1], [x1, y1, z1], [x0, y1, z1]], float)
    quads = {"xmin": (0, 4, 7, 3), "xmax": (1, 2, 6, 5), "ymin": (0, 1, 5, 4),
             "ymax": (3, 7, 6, 2), "zmin": (0, 3, 2, 1), "zmax": (4, 5, 6, 7)}
    F, fid = [], []
    for k, name in enumerate(BOX_FACES):
        a, b, c, d = quads[name]
        F += [(a, b, c), (a, c, d)]
        fid += [k, k]
    return V, np.array(F), np.array(fid)


def _indexed(tris, L):
    """triangle soup -> (points, triangles), points closer than 1e-9 L merged"""
    v = tris.reshape(-1, 3)
    key = np.round(v / (1e-9 * L)).astype(np.int64)
    _, first, inv = np.unique(key, axis=0, return_index=True, return_inverse=True)
    return v[first], inv.reshape(-1, 3)


class NotClosed(STLError):
    """a body the boolean cannot take (not closed or not consistently oriented)"""


METHODS = ("auto", "boolean", "fill")


def _manifold(m3, V, F, fid, what):
    mesh = m3.Mesh64(vert_properties=np.ascontiguousarray(V, float),
                     tri_verts=np.ascontiguousarray(F, np.uint64),
                     face_id=np.ascontiguousarray(fid, np.uint64))
    # a body that is not closed: manifold3d up to 3.x gives a Manifold with an error status,
    # 4.0 raises ManifoldError (#141)
    try:
        m = m3.Manifold(mesh)
        why = None if m.status() == m3.Error.NoError else m.status().name
    except getattr(m3, "ManifoldError", ()) as e:
        why = str(e)
    if why is not None:
        raise NotClosed(f"{what}: not a closed, consistently oriented surface ({why}); the boolean"
                        " that takes the bodies out of the box needs watertight bodies (method \"fill\" does not)")
    return m


def external_solids(cfg, log=None):
    """[(patch name, triangles)] of the fluid surface of externalFlow, and the
    patch types it suggests ({name: "patch"} for the box faces).  cfg["_externalFill"]:
    True if the fill from seed decides the sides (method fill, mesher.fill_point)"""
    d = cfg["externalFlow"]
    method = d.get("method", "auto")
    read = [(path, read_surface(_rel(cfg, path))) for path in d.get("bodies", [])]
    cfg["_externalFill"] = False
    why = "method \"fill\""
    if method != "fill":
        try:
            import manifold3d as m3
            return _boolean(m3, d, read, log)
        except ImportError:
            if method == "boolean":
                raise STLError("externalFlow (a box with bodies taken out) needs the package manifold3d:"
                               " pip install manifold3d (or method \"fill\", with seed)") from None
            why = "manifold3d is not installed"
        except NotClosed as e:
            if method == "boolean":
                raise
            why = str(e)
    return _fill(cfg, d, read, log, why)


def _box_names(d):
    rename = d.get("names") or {}
    return [rename.get(n, n) for n in BOX_FACES]


def _clip(t, lo, hi):
    """the triangles t cut to the box lo - hi: those inside kept, those beyond left out, the
    others clipped by the box's planes (Sutherland-Hodgman) and fanned into triangles"""
    inside = ((t >= lo) & (t <= hi)).all((1, 2))
    beyond = ((t < lo).all(1) | (t > hi).all(1)).any(1)
    out = [t[inside]]
    for tri in t[~inside & ~beyond]:
        poly = list(tri)
        for ax in range(3):
            for bound, keep in ((lo[ax], lambda v, b: v >= b), (hi[ax], lambda v, b: v <= b)):
                if not poly:
                    break
                new = []
                for k in range(len(poly)):
                    a, b = poly[k], poly[(k + 1) % len(poly)]
                    ia, ib = keep(a[ax], bound), keep(b[ax], bound)
                    if ia:
                        new.append(a)
                    if ia != ib:
                        x = a + (b - a) * ((bound - a[ax]) / (b[ax] - a[ax]))
                        x[ax] = bound
                        new.append(x)
                poly = new
        out += [np.array([poly[0], poly[k], poly[k + 1]])[None] for k in range(1, len(poly) - 1)]
    T = np.concatenate(out) if len(out) > 1 else out[0]
    area = np.linalg.norm(np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0]), axis=1)
    return T[area > 1e-14 * float(np.sum((hi - lo) ** 2))], int((~inside).sum())


def _fill(cfg, d, read, log, why):
    """the box faces and the bodies' triangles as they are, cut to the box; the fill from
    seed decides the sides"""
    lo, hi = np.asarray(d["box"]["min"], float), np.asarray(d["box"]["max"], float)
    if d.get("seed") is None:
        raise STLError(f"externalFlow: the fluid is filled from seed ({why}): give externalFlow.seed, a point"
                       " in the fluid (outside the bodies, inside the box)")
    seed = np.asarray(d["seed"], float)
    tol = 1e-9 * float(np.linalg.norm(hi - lo))
    if np.any(seed <= lo + tol) or np.any(seed >= hi - tol):
        raise STLError(f"externalFlow.seed {seed.tolist()} is not inside the box {lo.tolist()} - {hi.tolist()}")
    V, F, fid = _box(lo, hi)
    bn = _box_names(d)
    parts = {}
    for k, n in enumerate(bn):
        parts.setdefault(n, []).append(V[F[fid == k]])
    nb = nt = 0
    for path, solids in read:
        for n, t in solids:
            t, k = _clip(np.asarray(t, float), lo, hi)
            nt += k
            parts.setdefault(n, []).append(t)
            nb += 1
    solids = [(n, np.concatenate(v)) for n, v in parts.items() if sum(len(x) for x in v)]
    types = {n: "patch" for n in bn}
    for _, sl in read:
        for n, _ in sl:
            types.pop(n, None)                   # a body solid named like a box face: a wall
    cfg["_externalFill"] = True
    if log:
        log(f"externalFlow: box {lo.tolist()} - {hi.tolist()} and {len(read)} bodies ({nb} solids) as they are,"
            f" the fluid filled from seed {seed.tolist()} ({why})"
            + (f"; {nt} triangles beyond the box cut off" if nt else "")
            + f": patches {[n for n, _ in solids]}")
    return solids, types


def _boolean(m3, d, read, log):
    lo, hi = np.asarray(d["box"]["min"], float), np.asarray(d["box"]["max"], float)
    L = float(np.linalg.norm(hi - lo))
    V, F, fid = _box(lo, hi)
    fluid = _manifold(m3, V, F, fid, "externalFlow box")
    names = list(BOX_FACES)                       # face id -> solid name
    bodies = []
    for path, solids in read:
        tris = np.concatenate([t for _, t in solids])
        fid = np.concatenate([np.full(len(t), len(names) + k) for k, (_, t) in enumerate(solids)])
        names += [n for n, _ in solids]
        Vb, Fb = _indexed(tris, L)
        keep = (Fb[:, 0] != Fb[:, 1]) & (Fb[:, 1] != Fb[:, 2]) & (Fb[:, 2] != Fb[:, 0])
        m = _manifold(m3, Vb, Fb[keep], fid[keep], f"externalFlow body {path}")
        if m.volume() < 0:              # inward normals: turn the body over
            m = _manifold(m3, Vb, Fb[keep][:, ::-1], fid[keep], f"externalFlow body {path}")
        bodies.append(m)
    if bodies:
        fluid = fluid - m3.Manifold.batch_boolean(bodies, m3.OpType.Add) if len(bodies) > 1 \
            else fluid - bodies[0]
    if fluid.is_empty():
        raise STLError("externalFlow: the bodies fill the whole box (no fluid left)")
    out = fluid.to_mesh64()
    P = np.asarray(out.vert_properties)[:, :3]
    T = np.asarray(out.tri_verts, np.int64)
    fi = np.asarray(out.face_id, np.int64)
    rename = d.get("names") or {}
    pname = [rename.get(n, n) if k < len(BOX_FACES) else n for k, n in enumerate(names)]
    order = list(dict.fromkeys(pname[f] for f in np.unique(fi)))    # box faces first
    pn = np.array(pname, object)[fi]
    solids = [(n, P[T[pn == n]]) for n in order]
    types = {rename.get(n, n): "patch" for n in BOX_FACES}
    for n in names[len(BOX_FACES):]:
        types.pop(n, None)                       # a body solid named like a box face: a wall
    if log:
        nb = len(names) - len(BOX_FACES)
        log(f"externalFlow: box {lo.tolist()} - {hi.tolist()} minus {len(bodies)} bodies ({nb} solids):"
            f" {len(T)} triangles, fluid volume {fluid.volume():.6g}, patches {order}")
    return solids, types


def domain_solids(cfg, log=None):
    """[(patch name, triangles)] of the domain (the STL of domain, or externalFlow) and
    the default patch types ({} for an STL), the solids renamed by patchNames"""
    if is_external(cfg):
        solids, types = external_solids(cfg, log)
    else:
        solids, types = read_domain(cfg, cfg["domain"]), {}
    if cfg.get("patchNames"):
        solids, types = rename_solids(solids, types, cfg["patchNames"], log)
    return solids, types


def file_stem(p):
    """the name of a surface file without its folder and extensions (inlet.stl.gz: inlet)"""
    b = os.path.basename(p)
    if b.lower().endswith(".gz"):
        b = b[:-3]
    return os.path.splitext(b)[0]


def read_domain(cfg, dom):
    """[(solid name, triangles)] of domain: one surface file, or a list of them (v2.13.0), one
    per patch as OpenFOAM's constant/triSurface holds them.  A file of the list with one solid
    gives the patch its file name (inlet.stl: inlet); one with several keeps their names.
    Solids are counted by name (blocks "solid ascii" repeated are one solid), and solids of one
    name make one patch, where the first of them was."""
    if isinstance(dom, str):
        return read_surface(_rel(cfg, dom))
    solids = []
    for p in dom:
        s = _merged(read_surface(_rel(cfg, p)))
        solids += [(file_stem(p), s[0][1])] if len(s) == 1 else s
    return _merged(solids)


def _merged(solids):
    """the solids of one name joined, where the first of them was"""
    order = list(dict.fromkeys(n for n, _ in solids))
    return [(n, np.concatenate([t for m, t in solids if m == n])) for n in order]


def rename_solids(solids, types, names, log=None):
    """the solids renamed by names {solid: patch} (v2.3.0); solids given one name make one
    patch, where the first of them was"""
    have = [n for n, _ in solids]
    for k in names:
        if k not in have and not k.startswith(("_", "//")):
            close = difflib.get_close_matches(k, have, n=1, cutoff=0.6)
            if log:
                log(f"WARNING: meshDict: patchNames names {k!r}, which is not a solid of the domain STL"
                    f" (solids: {', '.join(have)}); it is ignored"
                    + (f" (did you mean {close[0]!r}?)" if close else ""))
    new = [names.get(n, n) for n in have]
    order = list(dict.fromkeys(new))
    out = [(p, np.concatenate([t for (_, t), q in zip(solids, new) if q == p])) for p in order]
    # default types (the box faces of externalFlow): kept under the new name
    tnew = {}
    for n, q in zip(have, new):
        if n in types:
            tnew.setdefault(q, types[n])
    if log and order != have:
        merged = {p: [n for n, q in zip(have, new) if q == p] for p in order}
        log("patchNames: " + ", ".join(f"{'+'.join(v)} -> {p}" for p, v in merged.items() if v != [p]))
    return out, tnew
