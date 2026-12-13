"""The domain of an external flow: an axis-aligned box with bodies taken out (v1.2.0).

    "externalFlow": {"box": {"min": [x, y, z], "max": [x, y, z]},
                     "bodies": ["car.stl", ...],
                     "names": {"xmin": "inlet", "xmax": "outlet", "zmin": "ground", ...},
                     "seed": [x, y, z]}

(instead of "domain", which stays an STL path).

The fluid is the box minus the union of the bodies, made into one closed triangulated
surface by a mesh boolean (manifold3d), so bodies may touch or cut the box faces (a car
on the ground, a building sunk into it) and each other; the lines where they meet are
edges of the result (feature edges for the mesher).  The box faces become the patches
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


def _manifold(m3, V, F, fid, what):
    mesh = m3.Mesh64(vert_properties=np.ascontiguousarray(V, float),
                     tri_verts=np.ascontiguousarray(F, np.uint64),
                     face_id=np.ascontiguousarray(fid, np.uint64))
    m = m3.Manifold(mesh)
    st = m.status()
    if st != m3.Error.NoError:
        raise STLError(f"{what}: not a closed, consistently oriented surface ({st.name}); the boolean"
                       " that takes the bodies out of the box needs watertight bodies")
    return m


def external_solids(cfg, log=None):
    """[(patch name, triangles)] of the fluid surface of externalFlow, and the
    patch types it suggests ({name: "patch"} for the box faces)"""
    try:
        import manifold3d as m3
    except ImportError:
        raise STLError("externalFlow (a box with bodies taken out) needs the package manifold3d:"
                       " pip install manifold3d") from None
    d = cfg["externalFlow"]
    lo, hi = np.asarray(d["box"]["min"], float), np.asarray(d["box"]["max"], float)
    L = float(np.linalg.norm(hi - lo))
    V, F, fid = _box(lo, hi)
    fluid = _manifold(m3, V, F, fid, "externalFlow box")
    names = list(BOX_FACES)                       # face id -> solid name
    bodies = []
    for path in d.get("bodies", []):
        solids = read_surface(_rel(cfg, path))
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
        solids, types = read_surface(_rel(cfg, cfg["domain"])), {}
    if cfg.get("patchNames"):
        solids, types = rename_solids(solids, types, cfg["patchNames"], log)
    return solids, types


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
