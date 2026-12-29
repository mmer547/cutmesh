"""Geometry: STL surfaces and analytic cylinders as signed-distance level sets.

Sign convention everywhere: phi < 0 inside the closed surface, phi > 0 outside.
"""
import struct
import numpy as np
from scipy.spatial import cKDTree

from . import __version__

# The Rust extension (rust/; in the wheel, or built from a checkout by tools/build_rust.py):
# exact closest point, inside test and signed distance on a BVH, in parallel, and most of
# the meshing.  cutmesh needs it (since v2.5.0).
try:
    from . import _core
except ImportError as e:
    raise ImportError(
        "cutmesh needs its Rust extension cutmesh._core, which is not there: install a wheel"
        " (see the README), or build it in a checkout with `python tools/build_rust.py`"
        f" (needs cargo) ({e})") from None
if getattr(_core, "__version__", None) != __version__:
    raise ImportError(
        f"the Rust extension cutmesh._core ({getattr(_core, '__version__', 'no version')}) was built"
        f" from another version of cutmesh ({__version__}): build it again with"
        " `python tools/build_rust.py`")


def unique(x):
    """np.unique(x) (sorted distinct values of the flattened array) through a sort.
    NumPy >= 2.3 answers np.unique without return_* through a hash table, which is
    several times slower than sorting for large integer arrays (1.2 s against 0.03 s
    for 2M distinct int64)."""
    x = np.sort(np.asarray(x).ravel())
    if len(x) < 2:
        return x
    m = np.empty(len(x), bool)
    m[0] = True
    np.not_equal(x[1:], x[:-1], out=m[1:])
    return x[m]


def searchsorted(a, v):
    """np.searchsorted(a, v) (side "left"), with large queries looked up in sorted order:
    random queries into a large array miss the cache on every step (2M queries into 13M
    keys: 5.7 s; sorted first: 0.25 s with the sort)."""
    v = np.asarray(v)
    if v.size < 4096:
        return np.searchsorted(a, v)
    f = v.ravel()
    o = np.argsort(f)
    out = np.empty(len(f), np.int64)
    out[o] = np.searchsorted(a, f[o])
    return out.reshape(v.shape)


def unique_rows(a):
    """np.unique(a, axis=0) for a 2-D integer array (rows sorted lexicographically),
    through one int64 key per row when the value ranges allow"""
    a = np.asarray(a)
    if len(a) < 2 or a.ndim != 2 or a.dtype.kind not in "iu":
        return np.unique(a, axis=0)
    lo = a.min(0).astype(np.int64)
    ext = a.max(0).astype(np.int64) - lo + 1
    if float(np.prod(ext.astype(float))) >= 2.0 ** 62:
        return np.unique(a, axis=0)
    k = np.zeros(len(a), np.int64)
    for j in range(a.shape[1]):
        k = k * ext[j] + (a[:, j].astype(np.int64) - lo[j])
    k = unique(k)
    out = np.empty((len(k), a.shape[1]), np.int64)
    for j in range(a.shape[1] - 1, -1, -1):
        out[:, j] = k % ext[j] + lo[j]
        k = k // ext[j]
    return out.astype(a.dtype, copy=False)


def paused_gc(fn):
    """Run fn with Python's cyclic garbage collector paused.  The mesher builds millions
    of small lists (faces of cut cells) and hardly any reference cycles; each GC pass
    rescans all of them, which took 20-80% of the time of some stages."""
    import functools
    import gc

    @functools.wraps(fn)
    def wrapper(*a, **k):
        was = gc.isenabled()
        gc.disable()
        try:
            return fn(*a, **k)
        finally:
            if was:
                gc.enable()
    return wrapper


# ----------------------------------------------------------------------------
# STL I/O
# ----------------------------------------------------------------------------
class STLError(ValueError):
    """An STL file that cannot be read (empty, truncated, malformed, no triangles)."""


def read_surface(path):
    """[(solid name, tris[n, 3, 3])] of a surface file, by its name: STL (ASCII or binary),
    Wavefront OBJ (.obj: its groups g / objects o are the solids) or legacy VTK polydata
    (.vtk: the solids by a cell array named region, else one solid), each also gzipped
    (.gz, as in OpenFOAM's constant/triSurface).  Any other name is read as STL.  v2.3.0
    (STL only before)."""
    name = path.lower()
    gz = name.endswith(".gz")
    if gz:
        name = name[:-3]
    with open(path, "rb") as f:
        data = f.read()
    if gz:
        import gzip
        try:
            data = gzip.decompress(data)
        except (OSError, EOFError) as e:
            raise STLError(f"{path}: not a gzip file ({e})") from None
    if name.endswith(".obj"):
        return _check_solids(path, _parse_obj(data, path))
    if name.endswith(".vtk"):
        return _check_solids(path, _parse_vtk(data, path))
    return _parse_stl(data, path)


def _check_solids(path, solids):
    if not sum(len(t) for _, t in solids):
        raise STLError(f"{path}: no triangles in the surface file")
    for nm, t in solids:
        if not np.isfinite(t).all():
            raise STLError(f"{path}: solid {nm!r} has non-finite (NaN / inf) coordinates")
    return solids


def _fan(polys, P, path, where=None):
    """triangles of polygons (lists of point indices): a fan from the first point where the
    polygon is convex, ear clipping (in the plane of its Newell normal) where it is not, so
    that no triangle covers what is outside a concave polygon.  where(i): the place of polygon
    i in the file, for the error of a polygon that cannot be split (self-intersecting)"""
    n = len(P)
    for p in polys:
        if min(p) < 0 or max(p) >= n:
            raise STLError(f"{path}: a face refers to a point that is not there")
    concave = set()
    for m in sorted({len(p) for p in polys}):
        if m < 4:
            continue
        ids = [i for i, p in enumerate(polys) if len(p) == m]
        Q = P[np.array([polys[i] for i in ids], np.int64)]            # (k, m, 3)
        Q = Q - Q[:, :1]                              # from its first point: no cancellation far out
        nrm = np.cross(Q, np.roll(Q, -1, axis=1)).sum(axis=1)          # Newell normal (x 2)
        e = np.roll(Q, -1, axis=1) - Q
        turn = np.einsum("kmj,kj->km", np.cross(e, np.roll(e, -1, axis=1)), nrm)
        size = np.einsum("kmj,kmj->km", e, e).max(axis=1) ** 2
        # convex: turns left at every point, once around (a star turns left too, but more than once)
        ln = np.maximum(np.linalg.norm(nrm, axis=1), 1e-300)
        total = np.arctan2(turn / ln[:, None], np.einsum("kmj,kmj->km", e, np.roll(e, -1, axis=1))).sum(axis=1)
        bad = (turn <= 1e-12 * size[:, None]).any(axis=1) | (total > 2 * np.pi + 1e-6)
        concave.update(i for i, c in zip(ids, bad) if c)
    tri = []
    for i, p in enumerate(polys):
        if i in concave:
            t = _ear_clip(P[np.asarray(p, np.int64)])
            if t is None:
                at = where(i) if where else f"face {i + 1}"
                raise STLError(f"{path}: {at}: a polygon of {len(p)} points that cannot be split into"
                               " triangles (it crosses itself): triangulate the surface first")
            tri += [(p[a], p[b], p[c]) for a, b, c in t]
        else:
            tri += [(p[0], p[k], p[k + 1]) for k in range(1, len(p) - 1)]
    T = np.array(tri, np.int64).reshape(-1, 3)
    return P[T] if len(T) else np.zeros((0, 3, 3))


def _ear_clip(Q):
    """triangles (local indices) of the polygon Q (m, 3) by ear clipping in the plane of its
    Newell normal; None if it cannot be split (it crosses itself)"""
    m = len(Q)
    Q = Q - Q[0]                                      # from its first point: no cancellation far out
    nrm = np.cross(Q, np.roll(Q, -1, axis=0)).sum(axis=0)
    ln = np.linalg.norm(nrm)
    if ln == 0:                                       # no area: the fan (its triangles have none)
        return [(0, k, k + 1) for k in range(1, m - 1)]
    nrm /= ln
    u = Q[1] - Q[0] if np.linalg.norm(np.cross(Q[1] - Q[0], nrm)) > 0 else np.eye(3)[np.argmin(np.abs(nrm))]
    u = u - nrm * (u @ nrm)
    u /= np.linalg.norm(u)
    v = np.cross(nrm, u)
    X = np.stack([Q @ u, Q @ v], axis=1).tolist()     # counter-clockwise about nrm
    eps = 1e-12 * float(np.ptp(np.asarray(X), axis=0).max()) ** 2

    def cross(a, b, c):
        return (X[b][0] - X[a][0]) * (X[c][1] - X[a][1]) - (X[b][1] - X[a][1]) * (X[c][0] - X[a][0])

    # an edge that crosses (or touches) another one that is not next to it: the polygon crosses itself
    for i in range(m):
        for j in range(i + 2, m):
            if i == 0 and j == m - 1:
                continue
            a, b, c, d = i, (i + 1) % m, j, (j + 1) % m
            d1, d2, d3, d4 = cross(a, b, c), cross(a, b, d), cross(c, d, a), cross(c, d, b)
            if ((d1 > eps and d2 < -eps) or (d1 < -eps and d2 > eps)) and \
                    ((d3 > eps and d4 < -eps) or (d3 < -eps and d4 > eps)):
                return None
    rest, out = list(range(m)), []
    while len(rest) > 3:
        k = len(rest)
        for j in range(k):
            a, b, c = rest[j - 1], rest[j], rest[(j + 1) % k]
            if cross(a, b, c) <= eps:                 # reflex or straight: not an ear
                continue
            if any(cross(a, b, q) >= -eps and cross(b, c, q) >= -eps and cross(c, a, q) >= -eps
                   for q in rest if q not in (a, b, c) and X[q] not in (X[a], X[b], X[c])):
                continue                              # another point in it (or on it)
            out.append((a, b, c))
            del rest[j]
            break
        else:
            if all(abs(cross(rest[j - 1], rest[j], rest[(j + 1) % k])) <= eps for j in range(k)):
                out += [(rest[0], rest[t], rest[t + 1]) for t in range(1, k - 1)]     # no area left
                return out
            return None
    out.append(tuple(rest))
    return out


def _parse_obj(data, path):
    """Wavefront OBJ: v lines, f lines (v, v/vt, v//vn or v/vt/vn; negative indices count
    back), the faces' solid named by the last g (or o) line; faces before any are 'walls'"""
    V, groups, order, lines = [], {}, [], {}
    cur = "walls"
    for ln, line in enumerate(data.decode(errors="ignore").splitlines(), 1):
        t = line.split("#", 1)[0].split()
        if not t:
            continue
        k = t[0]
        if k == "v":
            try:
                V.append([float(t[1]), float(t[2]), float(t[3])])
            except (IndexError, ValueError):
                raise STLError(f"{path}:{ln}: bad vertex line {line.strip()!r}") from None
        elif k in ("g", "o"):
            cur = t[1] if len(t) > 1 else "walls"
        elif k == "f":
            try:
                idx = [int(w.split("/")[0]) for w in t[1:]]
            except ValueError:
                raise STLError(f"{path}:{ln}: bad face line {line.strip()!r}") from None
            if len(idx) < 3:
                raise STLError(f"{path}:{ln}: a face needs 3 or more points")
            idx = [i - 1 if i > 0 else len(V) + i for i in idx]
            if cur not in groups:
                groups[cur], lines[cur] = [], []
                order.append(cur)
            groups[cur].append(idx)
            lines[cur].append(ln)
    P = np.array(V, float).reshape(-1, 3)
    return [(g, _fan(groups[g], P, path, lambda i, g=g: f"line {lines[g][i]}")) for g in order]


def _parse_vtk(data, path):
    """legacy VTK polydata (ASCII or BINARY, versions 2 to 5.1): POINTS and POLYGONS, the
    solids by an integer cell array named region or STLSolidLabeling (solids region0,
    region1, ...)"""
    lines = data.split(b"\n", 3)
    if not lines[0].startswith(b"# vtk DataFile") or len(lines) < 4:
        raise STLError(f"{path}: not a legacy VTK file (no '# vtk DataFile' header)")
    binary = lines[2].strip().upper() == b"BINARY"
    body = lines[3]
    pos = 0
    dtypes = {"float": ">f4", "double": ">f8", "int": ">i4", "vtktypeint32": ">i4", "long": ">i8",
              "vtktypeint64": ">i8", "unsigned_int": ">u4", "vtktypeuint32": ">u4", "short": ">i2",
              "unsigned_short": ">u2", "char": "i1", "unsigned_char": "u1", "unsigned_long": ">u8",
              "vtktypeuint64": ">u8"}

    def skip_space():
        nonlocal pos
        while pos < len(body) and body[pos:pos + 1].isspace():
            pos += 1

    def word():
        nonlocal pos
        skip_space()
        e = pos
        while e < len(body) and not body[e:e + 1].isspace():
            e += 1
        w, pos = body[pos:e].decode(errors="ignore"), e
        return w

    def next_is(w):
        """whether the next word is w (without reading binary data as text)"""
        q = pos
        while q < len(body) and body[q:q + 1] in (b" ", b"\t", b"\r", b"\n"):
            q += 1
        return body[q:q + len(w)].upper() == w.encode()

    def array(n, typ):
        nonlocal pos
        if binary:
            dt = np.dtype(dtypes.get(typ.lower(), ">f4"))
            while pos < len(body) and body[pos:pos + 1] in (b"\r", b" ", b"\t"):
                pos += 1
            pos += 1                                   # the newline that ends the line before
            if pos + n * dt.itemsize > len(body):
                raise STLError(f"{path}: truncated VTK file")
            a = np.frombuffer(body, dt, n, pos)
            pos += n * dt.itemsize
            return a.astype(float if dt.kind == "f" else np.int64)
        out = [word() for _ in range(n)]
        try:
            return np.array(out, float)
        except ValueError:
            raise STLError(f"{path}: bad numbers in the VTK file") from None

    P, polys, region, ncell = None, [], None, 0
    before = 0                                         # the cells before the polygons
    while True:
        w = word().upper()
        if not w:
            break
        if w == "DATASET":
            if word().upper() != "POLYDATA":
                raise STLError(f"{path}: only VTK POLYDATA surfaces are read")
        elif w == "POINTS":
            n, typ = int(word()), word()
            P = array(3 * n, typ).reshape(n, 3)
        elif w in ("POLYGONS", "VERTICES", "LINES", "TRIANGLE_STRIPS"):
            n, size = int(word()), int(word())
            if next_is("OFFSETS"):                     # version 5.1: offsets and connectivity
                word()
                off = array(n, word()).astype(np.int64)
                if word().upper() != "CONNECTIVITY":
                    raise STLError(f"{path}: VTK {w} without CONNECTIVITY")
                con = array(size, word()).astype(np.int64)
                cells = [con[a:b].tolist() for a, b in zip(off[:-1], off[1:])]
            else:
                a = array(size, "int").astype(np.int64)
                cells, k = [], 0
                while k < len(a):
                    cells.append(a[k + 1:k + 1 + a[k]].tolist())
                    k += 1 + a[k]
            if w == "TRIANGLE_STRIPS" and cells:
                raise STLError(f"{path}: VTK TRIANGLE_STRIPS are not read (write POLYGONS)")
            if w == "POLYGONS":
                polys = cells
            elif not polys:
                before += len(cells)                   # cell data: vertices, lines, polygons, strips
        elif w == "CELL_DATA":
            ncell = int(word())
        elif w == "POINT_DATA":                        # (nothing the surface needs)
            q = body.find(b"CELL_DATA", pos)
            if q < 0:
                break
            pos = q
        elif w == "FIELD":
            word()
            for _ in range(int(word())):
                nm, nc, nt, typ = word(), int(word()), int(word()), word()
                a = array(nc * nt, typ)
                if nm.lower() in ("region", "stlsolidlabeling") and nc == 1:
                    region = a.astype(np.int64)
        elif w in ("NORMALS", "VECTORS"):
            word()
            array(3 * ncell, word())
        elif w == "SCALARS":
            nm, typ = word(), word()
            nc = 1
            if not next_is("LOOKUP_TABLE"):
                nc = int(word())
            if next_is("LOOKUP_TABLE"):
                word(), word()
            a = array(ncell * nc, typ)
            if nm.lower() in ("region", "stlsolidlabeling") and nc == 1:
                region = a.astype(np.int64)
        elif w == "METADATA":
            break
    if P is None:
        raise STLError(f"{path}: no POINTS in the VTK file")
    if region is not None:
        region = region[before:before + len(polys)]
    if region is None or len(region) != len(polys):
        return [("walls", _fan(polys, P, path, lambda i: f"polygon {i + 1} of POLYGONS"))]
    out = []
    for r in list(dict.fromkeys(region.tolist())):
        k = [i for i, g in enumerate(region.tolist()) if g == r]
        out.append((f"region{r}", _fan([polys[i] for i in k], P, path,
                                       lambda i, k=k: f"polygon {k[i] + 1} of POLYGONS")))
    return out


def read_stl(path):
    """Return list of (solid_name, tris[n,3,3]). Supports ASCII (multi-solid) and binary.
    Raises STLError, naming the file and what is wrong, for an empty, truncated or
    malformed file, a file without triangles and non-finite coordinates."""
    with open(path, "rb") as f:
        data = f.read()
    return _parse_stl(data, path)


def _parse_stl(data, path):
    if not data.strip():
        raise STLError(f"{path}: empty STL file")
    is_binary = True
    if data[:5].lower() == b"solid":
        # an ASCII file starts with "solid"; so do some binary headers: the size decides
        is_binary = len(data) >= 84 and 84 + 50 * struct.unpack("<I", data[80:84])[0] == len(data)
    if is_binary:
        if len(data) < 84:
            raise STLError(f"{path}: not an STL file (binary STL needs an 84-byte header,"
                           f" the file has {len(data)} bytes)")
        n = struct.unpack("<I", data[80:84])[0]
        if 84 + 50 * n > len(data):
            raise STLError(f"{path}: truncated binary STL (header says {n} triangles ="
                           f" {84 + 50 * n} bytes, the file has {len(data)})")
        rec = np.frombuffer(data[84:84 + 50 * n], dtype=np.dtype([
            ("n", "<f4", 3), ("v", "<f4", (3, 3)), ("a", "<u2")]))
        name = data[:80].split(b"\0")[0].decode(errors="ignore").replace("solid", "").strip()
        solids = [(name or "walls", rec["v"].astype(float))]
    else:
        solids = []
        name, verts, start = None, [], 0
        for ln, line in enumerate(data.decode(errors="ignore").splitlines(), 1):
            t = line.strip().split()
            if not t:
                continue
            key = t[0].lower()
            if key == "solid":
                name = t[1] if len(t) > 1 else "walls"
                verts, start = [], ln
            elif key == "vertex":
                try:
                    verts.append([float(t[1]), float(t[2]), float(t[3])])
                except (IndexError, ValueError):
                    raise STLError(f"{path}:{ln}: bad vertex line {line.strip()!r}") from None
            elif key == "endsolid":
                solids.append((name or "walls", verts, start))
                name, verts = None, []
        if name is not None and verts:
            solids.append((name, verts, start))
        for nm, v, ln in solids:
            if len(v) % 3:
                raise STLError(f"{path}:{ln}: solid {nm!r} has {len(v)} vertices, not a multiple"
                               f" of 3 (a facet without 3 vertices)")
        solids = [(nm, np.array(v, float).reshape(-1, 3, 3)) for nm, v, _ in solids]
    if not sum(len(t) for _, t in solids):
        raise STLError(f"{path}: no triangles in the STL file")
    for nm, t in solids:
        if not np.isfinite(t).all():
            raise STLError(f"{path}: solid {nm!r} has non-finite (NaN / inf) coordinates")
    return solids


def write_stl_ascii(path, solids):
    with open(path, "w") as f:
        for name, tris in solids:
            f.write(f"solid {name}\n")
            n = np.cross(tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0])
            ln = np.linalg.norm(n, axis=1, keepdims=True)
            n = n / np.where(ln > 0, ln, 1)
            for t, nn in zip(tris, n):
                f.write(f" facet normal {nn[0]:.6e} {nn[1]:.6e} {nn[2]:.6e}\n  outer loop\n")
                for v in t:
                    f.write(f"   vertex {v[0]:.9e} {v[1]:.9e} {v[2]:.9e}\n")
                f.write("  endloop\n endfacet\n")
            f.write(f"endsolid {name}\n")


# ----------------------------------------------------------------------------
# point-triangle closest point (vectorised, Ericson RTCD 5.1.5)
# ----------------------------------------------------------------------------
def closest_point_triangles(p, a, b, c):
    ab, ac, ap = b - a, c - a, p - a
    d1 = np.einsum("ij,ij->i", ab, ap)
    d2 = np.einsum("ij,ij->i", ac, ap)
    bp = p - b
    d3 = np.einsum("ij,ij->i", ab, bp)
    d4 = np.einsum("ij,ij->i", ac, bp)
    cp = p - c
    d5 = np.einsum("ij,ij->i", ab, cp)
    d6 = np.einsum("ij,ij->i", ac, cp)
    vc = d1 * d4 - d3 * d2
    vb = d5 * d2 - d1 * d6
    va = d3 * d6 - d5 * d4
    with np.errstate(divide="ignore", invalid="ignore"):
        den = va + vb + vc
        den = np.where(np.abs(den) > 0, den, 1.0)
        v = vb / den
        w = vc / den
        res = a + ab * v[:, None] + ac * w[:, None]
        done = np.zeros(len(p), bool)

        def put(mask, val):
            nonlocal res, done
            m = mask & ~done
            res = np.where(m[:, None], val, res)
            done |= m

        put((d1 <= 0) & (d2 <= 0), a)
        put((d3 >= 0) & (d4 <= d3), b)
        t = d1 / np.where(d1 - d3 != 0, d1 - d3, 1)
        put((vc <= 0) & (d1 >= 0) & (d3 <= 0), a + ab * t[:, None])
        put((d6 >= 0) & (d5 <= d6), c)
        t = d2 / np.where(d2 - d6 != 0, d2 - d6, 1)
        put((vb <= 0) & (d2 >= 0) & (d6 <= 0), a + ac * t[:, None])
        e = (d4 - d3) + (d5 - d6)
        t = (d4 - d3) / np.where(e != 0, e, 1)
        put((va <= 0) & ((d4 - d3) >= 0) & ((d5 - d6) >= 0), b + (c - b) * t[:, None])
    return res


def subdivide_triangles(tris, maxedge):
    """Longest-edge bisection until every edge <= maxedge. Returns (tris, parent)."""
    T = np.asarray(tris, float)
    parent = np.arange(len(T))
    doneT, doneP = [], []
    while len(T):
        e = np.stack([((T[:, 1] - T[:, 0]) ** 2).sum(1),
                      ((T[:, 2] - T[:, 1]) ** 2).sum(1),
                      ((T[:, 0] - T[:, 2]) ** 2).sum(1)], 1)
        k = e.argmax(1)
        big = e[np.arange(len(T)), k] > maxedge * maxedge
        doneT.append(T[~big]); doneP.append(parent[~big])
        if not big.any():
            break
        B = T[big]; kb = k[big]
        r = np.stack([kb, (kb + 1) % 3, (kb + 2) % 3], 1)
        B = B[np.arange(len(B))[:, None], r]
        m = 0.5 * (B[:, 0] + B[:, 1])
        T = np.concatenate([np.stack([B[:, 0], m, B[:, 2]], 1), np.stack([m, B[:, 1], B[:, 2]], 1)])
        parent = np.concatenate([parent[big], parent[big]])
    return np.concatenate(doneT), np.concatenate(doneP)


# Surface.build_search: no index of more centroids than this; the queries take the exact
# distance instead.  The index of 1e8 centroids takes several GB (this limits the index, not
# the memory of the whole run)
MAX_CENTROIDS = 100_000_000


def _centroid_estimate(tris, spacing):
    """about how many triangles subdivide_triangles makes: 8 per spacing^2 of area (4 to 8 of
    right isosceles triangles; slender ones can make 30 times the estimate, #170)"""
    a, b, c = (np.asarray(tris, float)[:, k] for k in range(3))
    area = 0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1)
    longest = np.sqrt(np.maximum.reduce([((b - a) ** 2).sum(1), ((c - b) ** 2).sum(1), ((a - c) ** 2).sum(1)]))
    return float(np.maximum(1.0, np.maximum(8.0 * area / spacing ** 2, longest / spacing)).sum())


def _sample_triangles(tris, spacing):
    """Points on triangles (vertices + centroids of a subdivision). Returns (pts, tri_index).
    The subdivision of subdivide_triangles, with each vertex once per input triangle:
    the sub-triangles share their vertices (an edge's midpoint is made once, by vertex
    ids), where listing every sub-triangle's corners repeats each about 6 times.  The
    points are the same set as before (in another order)."""
    T = np.asarray(tris, float)
    n0 = len(T)
    if not n0:
        return np.zeros((0, 3)), np.zeros(0, np.int64)
    I = np.arange(3 * n0, dtype=np.int64).reshape(n0, 3)
    parent = np.arange(n0)
    newP, newPar = [T.reshape(-1, 3)], [np.repeat(parent, 3)]
    npts = 3 * n0
    ekey = np.zeros(0, np.int64); emid = np.zeros(0, np.int64)     # sorted edge key -> midpoint id
    doneT, doneP = [], []
    while len(T):
        e = np.stack([((T[:, 1] - T[:, 0]) ** 2).sum(1),
                      ((T[:, 2] - T[:, 1]) ** 2).sum(1),
                      ((T[:, 0] - T[:, 2]) ** 2).sum(1)], 1)
        k = e.argmax(1)
        big = e[np.arange(len(T)), k] > spacing * spacing
        doneT.append(T[~big]); doneP.append(parent[~big])
        if not big.any():
            break
        B = T[big]; Ib = I[big]; kb = k[big]; pb = parent[big]
        r = np.stack([kb, (kb + 1) % 3, (kb + 2) % 3], 1)
        rows = np.arange(len(B))[:, None]
        B = B[rows, r]; Ib = Ib[rows, r]
        m = 0.5 * (B[:, 0] + B[:, 1])
        key = (np.minimum(Ib[:, 0], Ib[:, 1]) << 32) | np.maximum(Ib[:, 0], Ib[:, 1])
        # sorted distinct queries: the lookups walk the table in order
        u, first, inv = np.unique(key, return_index=True, return_inverse=True)
        pos = np.searchsorted(ekey, u)
        found = pos < len(ekey)
        found[found] = ekey[pos[found]] == u[found]
        mu = np.empty(len(u), np.int64)
        mu[found] = emid[pos[found]]
        nf = np.flatnonzero(~found)
        if len(nf):
            ids = npts + np.arange(len(nf))
            npts += len(nf)
            mu[nf] = ids
            newP.append(m[first[nf]]); newPar.append(pb[first[nf]])
            at = pos[nf]                            # both sorted: insert keeps the order
            ekey = np.insert(ekey, at, u[nf]); emid = np.insert(emid, at, ids)
        mid = mu[inv.ravel()]
        T = np.concatenate([np.stack([B[:, 0], m, B[:, 2]], 1), np.stack([m, B[:, 1], B[:, 2]], 1)])
        I = np.concatenate([np.stack([Ib[:, 0], mid, Ib[:, 2]], 1), np.stack([mid, Ib[:, 1], Ib[:, 2]], 1)])
        parent = np.concatenate([pb, pb])
    T = np.concatenate(doneT)
    pts = np.concatenate(newP + [T.mean(1)])
    ids = np.concatenate(newPar + [np.concatenate(doneP)])
    return pts, ids


# ----------------------------------------------------------------------------
# Triangulated closed surface
# ----------------------------------------------------------------------------
INSIDE_PERT = np.array([0.0, 3.14159265e-7, 2.71828183e-7])   # x L: ray origin shift of inside()


def repair_triangles(tris, region):
    """Remove triangles that break the ray-parity inside test, and check the rest.

    Removed: zero-area triangles; duplicated triangles (same three vertices: copies with
    the same orientation keep one, coincident pairs with opposite orientation - a
    zero-thickness membrane - are both removed).  A duplicate counts every ray crossing
    twice and flips inside/outside along the rays through it.
    Checked (not changed): open edges, non-manifold edges, edges whose two triangles
    disagree on orientation, and the signed volume.
    Returns (tris, region, report).  Vertices are welded on coordinates rounded to
    1e-9 of the bounding-box diagonal."""
    tris = np.asarray(tris, float)
    n0 = len(tris)
    rep = dict(input=n0, zeroArea=0, duplicates=0, membranes=0)
    if n0 == 0:
        rep.update(kept=0, openEdges=0, nonManifoldEdges=0, inconsistentEdges=0,
                   volume=0.0, examples={})
        return tris, region, rep
    lo = tris.reshape(-1, 3).min(0)
    L = max(float(np.linalg.norm(tris.reshape(-1, 3).max(0) - lo)), 1e-300)
    q = np.round((tris.reshape(-1, 3) - lo) / L * 1e9).astype(np.int64)
    _, vid = np.unique(q, axis=0, return_inverse=True)
    F = vid.reshape(-1, 3)
    area2 = np.linalg.norm(np.cross(tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0]), axis=1)
    zero = (F[:, 0] == F[:, 1]) | (F[:, 1] == F[:, 2]) | (F[:, 2] == F[:, 0]) | (area2 <= 1e-14 * L * L)
    rep["zeroArea"] = int(zero.sum())
    keep = ~zero
    # duplicates: same vertex set; orientation = parity of the permutation that sorts them
    idx = np.nonzero(keep)[0]
    S = np.sort(F[idx], 1)
    a, b, c = F[idx, 0], F[idx, 1], F[idx, 2]
    even = ((a == S[:, 0]) & (b == S[:, 1])) | ((b == S[:, 0]) & (c == S[:, 1])) | ((c == S[:, 0]) & (a == S[:, 1]))
    _, grp, cnt = np.unique(S, axis=0, return_inverse=True, return_counts=True)
    grp = grp.ravel()
    if (cnt > 1).any():
        # per group (all at once, linear in the number of triangles): copies of each
        # orientation; coincident opposite pairs cancel, of the rest one copy is kept
        ne = np.bincount(grp, even.astype(np.int64), len(cnt)).astype(np.int64)
        no = cnt - ne
        dup = cnt > 1
        rep["membranes"] = int(np.minimum(ne, no)[dup].sum())
        rest = dup & (ne != no)
        rep["duplicates"] = int((np.abs(ne - no) - 1)[rest].sum())
        member = dup[grp]
        keep[idx[member]] = False
        # the first copy (lowest index) of the majority orientation of each such group
        cand = np.nonzero(rest[grp] & (even == (ne > no)[grp]))[0]
        _, first = np.unique(grp[cand], return_index=True)
        keep[idx[cand[first]]] = True
    tris, region, F = tris[keep], np.asarray(region)[keep], F[keep]
    rep["kept"] = len(tris)
    # edges of what is left
    ea = F.ravel()
    eb = np.roll(F, -1, 1).ravel()
    und = np.sort(np.stack([ea, eb], 1), 1)
    key, inv, ecnt = np.unique(und, axis=0, return_inverse=True, return_counts=True)
    inv = inv.ravel()
    fwd = np.bincount(inv, (ea < eb).astype(float), len(key))
    open_e, nonman = ecnt == 1, ecnt > 2
    incons = (ecnt == 2) & (fwd != 1)
    rep["openEdges"], rep["nonManifoldEdges"] = int(open_e.sum()), int(nonman.sum())
    rep["inconsistentEdges"] = int(incons.sum())
    first = {}
    for name, m in (("open", open_e), ("nonManifold", nonman), ("inconsistent", incons)):
        e = np.nonzero(m)[0][:3]
        if len(e):
            # midpoint of the edge: any directed occurrence of it
            occ = np.searchsorted(np.sort(inv), e)
            o = np.argsort(inv, kind="stable")[occ]
            t, k = o // 3, o % 3
            first[name] = [((tris[ti, ki] + tris[ti, (ki + 1) % 3]) / 2).tolist() for ti, ki in zip(t, k)]
    rep["examples"] = first
    rep["volume"] = float(np.einsum("ij,ij->i", tris[:, 0], np.cross(tris[:, 1], tris[:, 2])).sum() / 6.0)
    return tris, region, rep


def log_repair(rep, log, what="STL", open_ok=False):
    """Log what repair_triangles() changed (always, when anything was removed) and found.
    open_ok: open edges are expected (insidePoint): a note, not a warning"""
    if not log:
        return
    fixes = []
    if rep["zeroArea"]:
        fixes.append(f"{rep['zeroArea']} zero-area triangles")
    if rep["duplicates"]:
        fixes.append(f"{rep['duplicates']} duplicated triangles (one copy kept)")
    if rep["membranes"]:
        fixes.append(f"{rep['membranes']} pairs of coincident opposite triangles (zero-thickness membranes)")
    if fixes:
        log(f"REPAIR: {what}: removed " + ", ".join(fixes) + f" ({rep['input']} -> {rep['kept']} triangles)")
    ex = rep.get("examples", {})
    fmt = lambda k: (" e.g. at " + ", ".join("(" + " ".join(f"{x:.6g}" for x in p) + ")" for p in ex[k][:2])
                     if ex.get(k) else "")
    if rep["openEdges"] and open_ok:
        log(f"{what}: {rep['openEdges']} open edges (not closed: the sides go by the fill from insidePoint"
            f" or externalFlow.seed){fmt('open')}")
    elif rep["openEdges"]:
        log(f"WARNING: {what}: {rep['openEdges']} open edges (the surface is not closed; inside/outside"
            f" may be wrong near them){fmt('open')}")
    if rep["nonManifoldEdges"]:
        log(f"WARNING: {what}: {rep['nonManifoldEdges']} non-manifold edges (shared by more than two"
            f" triangles){fmt('nonManifold')}")
    if rep["inconsistentEdges"]:
        log(f"WARNING: {what}: {rep['inconsistentEdges']} edges where neighbouring triangles disagree on"
            f" orientation (inside/outside does not depend on it; concave-edge detection and the volume"
            f" check do){fmt('inconsistent')}")
    if not (fixes or rep["openEdges"] or rep["nonManifoldEdges"] or rep["inconsistentEdges"]):
        log(f"{what} check: closed, consistently oriented, {rep['kept']} triangles")


class Surface:
    """Closed (watertight) triangulated surface, possibly with several solids/regions.
    Zero-area and duplicated triangles are removed on construction (repair_triangles);
    what was removed and what is still wrong is in self.repair and is logged when log
    is given."""

    def __init__(self, solids, log=None, what="STL", open_ok=False):
        self.names = [s[0] for s in solids]
        tris = np.concatenate([s[1] for s in solids])
        region = np.concatenate([np.full(len(s[1]), i) for i, s in enumerate(solids)])
        self.tris, self.region, self.repair = repair_triangles(tris, region)
        log_repair(self.repair, log, what, open_ok)
        if not len(self.tris):
            raise STLError(f"{what}: no triangles left after removing zero-area and duplicated ones")
        self.bbmin = self.tris.reshape(-1, 3).min(0)
        self.bbmax = self.tris.reshape(-1, 3).max(0)
        self.L = float(np.linalg.norm(self.bbmax - self.bbmin))
        # inside() shifts every query point by this much (the ray origin perturbation, the
        # same in Rust): a probe closer to the surface may be judged on the wrong side
        self.inside_shift = float(self.L * np.linalg.norm(INSIDE_PERT))
        self._search_tree = None
        self._centroid_search = None
        self._exact_search = False
        self._kd_spacing = None
        self._rs = _core.TriMesh(np.ascontiguousarray(self.tris))
        self._flood = None

    @classmethod
    def from_file(cls, path):
        return cls(read_surface(path))

    # ---------------- sampling / nearest search ----------------
    def build_search(self, spacing):
        """Index the centroids of the STL subdivision with edges <= spacing.  A surface that is
        too large for that spacing (MAX_CENTROIDS) gets no index: approx_below then takes the
        exact distance, slower per point but without memory (#168).  The estimate saves
        starting on a surface far too large; the Rust subdivision counts what it makes and
        stops over the limit (#170)."""
        self._centroid_search = None
        if _centroid_estimate(self.tris, spacing) <= MAX_CENTROIDS:
            self._centroid_search = self._rs.centroid_search(spacing, MAX_CENTROIDS)
        self._exact_search = self._centroid_search is None
        self._rmax = 0.0 if self._exact_search else self._centroid_search.rmax
        self._search_tree = None
        self._kd_spacing = spacing

    def _build_search_tree(self, spacing):
        T, _ = subdivide_triangles(self.tris, spacing)
        self._search_tree = cKDTree(T.mean(1))

    @property
    def _kd(self):
        # the KD-tree of the subdivision's centroids (approx_distance and the callers that
        # query it directly); the Rust radius queries need only the centroid index
        if self._search_tree is None and self._kd_spacing is not None:
            self._build_search_tree(self._kd_spacing)
        return self._search_tree

    def samples(self, spacing, regions=None, ordered=True, triangles=None):
        """sample points of the triangles (regions, or the triangle ids `triangles`) and
        their triangle ids.  ordered=False: the same points in any order (in Rust:
        triangle by triangle, in parallel; a triangle gets the same points whichever
        triangles are sampled with it)"""
        if triangles is not None:
            sel = np.asarray(triangles, np.int64)
        else:
            sel = np.arange(len(self.tris)) if regions is None else np.nonzero(np.isin(self.region, regions))[0]
        if not ordered:
            return self._rs.samples_by_triangle(np.asarray(sel, np.int64), spacing)
        return self._rs.samples(np.asarray(sel, np.int64), spacing)

    def closest(self, p, exact_within=np.inf):
        """Closest point on the STL (exact).  Returns (cp, dist, original_triangle_id)."""
        p = np.atleast_2d(p)
        return self._rs.closest(np.ascontiguousarray(p, float))

    def segment_hits(self, a, b):
        """Crossings of the segments a[i] -> b[i] with the surface, sorted along each:
        (segment index, parameter t, triangle id)."""
        a = np.ascontiguousarray(np.atleast_2d(a), float)
        b = np.ascontiguousarray(np.atleast_2d(b), float)
        return self._rs.segment_hits(a, b)

    def release_search(self):
        """Let the Rust centroid index (approx_below) go to save memory; approx_below
        builds it again if it is asked afterwards (the same index)."""
        if self._centroid_search is not None:
            self._centroid_search = None
            self._search_released = True

    def approx_distance(self, p, upper=np.inf):
        d, _ = self._kd.query(p, distance_upper_bound=upper, workers=-1)
        return d

    def approx_below(self, p, thr):
        """Whether a subdivision centroid is strictly within thr (scalar or per point).
        The Rust index can stop at the first such centroid.  Without the index (build_search
        of a large surface): whether the surface itself is."""
        p = np.atleast_2d(p)
        thr = np.broadcast_to(np.asarray(thr, float), (len(p),))
        if self._exact_search:
            t = np.ascontiguousarray(np.maximum(thr, 0.0))
            return self._rs.distance_below_each(np.ascontiguousarray(p, float), t) < thr
        if self._centroid_search is None and getattr(self, "_search_released", False):
            self.build_search(self._kd_spacing)         # released: build it again
        return self._centroid_search.below(np.ascontiguousarray(p, float), thr)

    # ---------------- inside / outside ----------------
    def point_cache(self):
        """a cache for sdf(p, cache=...): a point asked again with the same bits gets the
        distance computed before"""
        return _core.PointCache()

    def set_flood(self, flood):
        """from now on the sides by the flood fill flood (flood.FloodSign), in inside() and
        everything built on it (for a surface that is not watertight, insidePoint)"""
        self._flood = flood
        self._rs.set_flood(*flood.arrays())

    def inside(self, p):
        """True where p is inside: the parity of +x ray crossings of the closed surface, or
        the flood fill of set_flood"""
        return self._rs.inside(np.ascontiguousarray(np.atleast_2d(p), float))

    # ---------------- signed distance ----------------
    def sdf(self, p, exact_mask=None, far_value=None, exact_within=np.inf, cache=None):
        """Signed distance. Magnitude from closest() where exact_mask (default: all).
        cache: point_cache() of earlier sdf() calls (the same values, fewer queries)."""
        p = np.atleast_2d(p)
        if exact_mask is None:
            if cache is not None:
                return self._rs.sdf_cached(np.ascontiguousarray(p, float), cache)
            return self._rs.sdf(np.ascontiguousarray(p, float))
        sign = np.where(self.inside(p), -1.0, 1.0)
        if exact_mask is None:
            exact_mask = np.ones(len(p), bool)
        d = np.full(len(p), far_value if far_value is not None else self.L)
        if exact_mask.any():
            _, dd, _ = self.closest(p[exact_mask], exact_within=exact_within)
            d[exact_mask] = dd
        return sign * d

    def feature_edges(self, angle_deg, concave_only=False, with_regions=False):
        """Feature edges (dihedral angle > angle, open edges, region boundaries) as segments.
        concave_only: only the sharp manifold edges where the solid juts into the domain (the
        surface is concave seen from inside: a re-entrant edge of the fluid).
        Independent of the triangle winding: the angle is taken between the two triangles'
        in-plane directions away from the edge, and the side of the solid by inside().
        with_regions: also the regions of the two triangles at each edge, (segments, [n, 2])."""
        tol = 1e-9 * self.L
        v = self.tris.reshape(-1, 3)
        key = np.round(v / tol).astype(np.int64)
        _, vid = np.unique(key, axis=0, return_inverse=True)
        vid = vid.reshape(-1, 3)
        e = np.concatenate([vid[:, [0, 1]], vid[:, [1, 2]], vid[:, [2, 0]]])
        et = np.tile(np.arange(len(vid)), 3)
        # unit direction in the triangle's plane from its edge towards its third vertex
        T = self.tris
        ea = np.concatenate([T[:, 0], T[:, 1], T[:, 2]])
        eb = np.concatenate([T[:, 1], T[:, 2], T[:, 0]])
        ec = np.concatenate([T[:, 2], T[:, 0], T[:, 1]])
        t = eb - ea
        t /= np.maximum(np.linalg.norm(t, axis=1, keepdims=True), 1e-300)
        dv = ec - ea
        dv -= (dv * t).sum(1)[:, None] * t
        hgt = np.linalg.norm(dv, axis=1)
        dv /= np.maximum(hgt, 1e-300)[:, None]
        es = np.sort(e, 1)
        _, inv, cnt = np.unique(es, axis=0, return_inverse=True, return_counts=True)
        o = np.argsort(inv, kind="stable")
        starts = np.searchsorted(inv[o], np.arange(len(cnt)))
        sel = o[starts]
        feat = np.zeros(len(cnt), bool)
        two = cnt == 2
        if not concave_only:
            feat[~two] = True                      # open / non-manifold edges
        g = np.nonzero(two)[0]
        i1, i2 = o[starts[g]], o[starts[g] + 1]
        t1, t2 = et[i1], et[i2]
        # wedge angle between the triangles < 180 - angle (normals of consistently wound
        # triangles: dot(n1, n2) = -dot(d1, d2))
        sharp = (dv[i1] * dv[i2]).sum(1) > np.cos(np.radians(180.0 - angle_deg))
        if concave_only:
            # the wedge (< 180 deg) is solid: probe a point just inside it
            k = np.nonzero(sharp)[0]
            if len(k):
                j1, j2 = i1[k], i2[k]
                m = 0.5 * (ea[j1] + eb[j1])
                w = dv[j1] + dv[j2]
                w /= np.maximum(np.linalg.norm(w, axis=1, keepdims=True), 1e-300)
                # well inside the wedge: far beyond the ray perturbation of inside(), but
                # short of any other wall (a nearby shell would decide the side instead).
                # The search starts just off the edge, beyond the ray perturbation, so the
                # probe never lands closer to the edge than that.
                r = 0.25 * np.minimum(hgt[j1], hgt[j2])
                s0 = np.minimum(1e-5 * self.L, 0.01 * r)
                sg, tt, tid = self.segment_hits(m + s0[:, None] * w, m + r[:, None] * w)
                far = (tt > 1e-9) & (tid != et[j1][sg]) & (tid != et[j2][sg])
                tmin = np.ones(len(k))
                np.minimum.at(tmin, sg[far], 0.5 * tt[far])
                solid = ~self.inside(m + (s0 + tmin * (r - s0))[:, None] * w)
                feat[g[k[solid]]] = True
        else:
            feat[g[sharp | (self.region[t1] != self.region[t2])]] = True
        if not feat.any():
            return (np.zeros((0, 2, 3)), np.zeros((0, 2), np.int64)) if with_regions else np.zeros((0, 2, 3))
        vpos = np.zeros((vid.max() + 1, 3))
        vpos[vid.ravel()] = v
        segs = vpos[e[sel[feat]]]
        if not with_regions:
            return segs
        # the regions (solids) of the two triangles at each edge (-1: an open edge)
        u = np.flatnonzero(feat)
        r1 = self.region[et[o[starts[u]]]]
        r2 = np.where(cnt[u] >= 2, self.region[et[o[np.minimum(starts[u] + 1, len(o) - 1)]]], -1)
        return segs, np.stack([r1, r2], 1).astype(np.int64)


# ----------------------------------------------------------------------------
# Analytic finite cylinder
# ----------------------------------------------------------------------------
class Box:
    """Axis-aligned box (a refinement region)"""

    def __init__(self, lo, hi):
        self.lo = np.asarray(lo, float)
        self.hi = np.asarray(hi, float)
        self.L = float(np.linalg.norm(self.hi - self.lo))

    def sdf(self, p, exact_mask=None, far_value=None):
        p = np.atleast_2d(p)
        c, e = 0.5 * (self.lo + self.hi), 0.5 * (self.hi - self.lo)
        q = np.abs(p - c) - e
        return np.linalg.norm(np.maximum(q, 0), axis=1) + np.minimum(q.max(1), 0)

    def inside(self, p):
        return self.sdf(p) < 0

    @property
    def volume(self):
        return float(np.prod(self.hi - self.lo))


class Cylinder:
    def __init__(self, point1, point2, radius):
        self.p1 = np.asarray(point1, float)
        self.p2 = np.asarray(point2, float)
        self.R = float(radius)
        ax = self.p2 - self.p1
        self.H = float(np.linalg.norm(ax))
        self.a = ax / self.H
        t = np.array([1.0, 0, 0]) if abs(self.a[0]) < 0.9 else np.array([0, 1.0, 0])
        self.e1 = np.cross(self.a, t); self.e1 /= np.linalg.norm(self.e1)
        self.e2 = np.cross(self.a, self.e1)
        self.L = float(np.hypot(2 * self.R, self.H))

    def _local(self, p):
        d = p - self.p1
        t = d @ self.a
        rv = d - t[:, None] * self.a
        r = np.linalg.norm(rv, axis=1)
        safe = r > 1e-14 * self.L
        dirv = np.where(safe[:, None], rv / np.where(safe, r, 1)[:, None], self.e1)
        return t, r, dirv

    def _rs_args(self):
        return ([float(v) for v in self.p1], [float(v) for v in self.a], [float(v) for v in self.e1],
                float(self.R), float(self.H), float(self.L))

    def sdf(self, p, exact_mask=None, far_value=None):
        p = np.atleast_2d(p)
        if not len(p):
            return np.zeros(0)
        return _core.cylinder_sdf(np.ascontiguousarray(p, float), *self._rs_args())

    def inside(self, p):
        return self.sdf(p) < 0

    def closest(self, p):
        p = np.atleast_2d(p)
        if not len(p):
            return np.zeros((0, 3)), np.zeros(0), np.zeros(0, int)
        cp, d = _core.cylinder_closest(np.ascontiguousarray(p, float), *self._rs_args())
        return cp, d, np.zeros(len(p), int)

    def samples(self, spacing, regions=None):
        R, H = self.R, self.H
        nth = max(12, int(np.ceil(2 * np.pi * R / spacing)))
        nz = max(1, int(np.ceil(H / spacing)))
        th = np.linspace(0, 2 * np.pi, nth, endpoint=False)
        z = np.linspace(0, H, nz + 1)
        T, Z = np.meshgrid(th, z)
        side = (self.p1 + Z.ravel()[:, None] * self.a
                + R * (np.cos(T.ravel())[:, None] * self.e1 + np.sin(T.ravel())[:, None] * self.e2))
        caps = []
        nr = max(1, int(np.ceil(R / spacing)))
        for rr in np.linspace(0, R, nr + 1)[:-1]:
            m = max(1, int(np.ceil(2 * np.pi * rr / spacing)))
            tt = np.linspace(0, 2 * np.pi, m, endpoint=False)
            ring = rr * (np.cos(tt)[:, None] * self.e1 + np.sin(tt)[:, None] * self.e2)
            caps.append(self.p1 + ring)
            caps.append(self.p2 + ring)
        pts = np.concatenate([side] + caps)
        return pts, np.zeros(len(pts), int)

    def feature_points(self, spacing):
        nth = max(12, int(np.ceil(2 * np.pi * self.R / spacing)))
        th = np.linspace(0, 2 * np.pi, nth, endpoint=False)
        ring = self.R * (np.cos(th)[:, None] * self.e1 + np.sin(th)[:, None] * self.e2)
        return np.concatenate([self.p1 + ring, self.p2 + ring])


# ----------------------------------------------------------------------------
# More shapes of refinement regions (v2.3.0): signed distances, negative inside
# ----------------------------------------------------------------------------
class Sphere:
    def __init__(self, centre, radius):
        self.c = np.asarray(centre, float)
        self.R = float(radius)
        self.L = 2 * self.R

    def sdf(self, p, exact_mask=None, far_value=None):
        return np.linalg.norm(np.atleast_2d(p) - self.c, axis=1) - self.R

    def inside(self, p):
        return self.sdf(p) < 0

    @property
    def volume(self):
        return 4 / 3 * np.pi * self.R ** 3


def _capped_cone_sdf(p, a, b, ra, rb):
    """exact signed distance to the solid cone frustum from a (radius ra) to b (radius rb);
    a radius may be 0 (a pointed cone)"""
    ba = b - a
    baba = float(ba @ ba)
    pa = p - a
    papa = np.einsum("ij,ij->i", pa, pa)
    paba = (pa @ ba) / baba
    x = np.sqrt(np.maximum(papa - paba * paba * baba, 0))
    rba = rb - ra
    cax = np.maximum(0.0, x - np.where(paba < 0.5, ra, rb))
    cay = np.abs(paba - 0.5) - 0.5
    k = rba * rba + baba
    f = np.clip((rba * (x - ra) + paba * baba) / k, 0.0, 1.0)
    cbx = x - ra - f * rba
    cby = paba - f
    s = np.where((cbx < 0) & (cay < 0), -1.0, 1.0)
    return s * np.sqrt(np.minimum(cax * cax + cay * cay * baba, cbx * cbx + cby * cby * baba))



def _hollow_cone_sdf(p, a, b, r1, r2, i1, i2):
    """exact signed distance to the hollow cone frustum from a (radii r1, inner i1) to b (r2,
    i2): the distance in the half-plane through the axis (radius, height) to its cross-section,
    the quadrilateral (i1, 0) (r1, 0) (r2, H) (i2, H).  (The solid cone minus the inner one is
    not: across the openings of the hollow it is near 0.)"""
    ba = b - a
    H = float(np.linalg.norm(ba))
    pa = p - a
    h = pa @ (ba / H)
    x = np.sqrt(np.maximum(np.einsum("ij,ij->i", pa, pa) - h * h, 0))
    V = np.array([[i1, 0.0], [r1, 0.0], [r2, H], [i2, H]])
    d2 = np.full(len(p), np.inf)
    inside = np.zeros(len(p), bool)
    for k in range(4):
        (vx, vy), (wx, wy) = V[k], V[k - 1]
        ex, ey = wx - vx, wy - vy
        qx, qy = x - vx, h - vy
        ee = ex * ex + ey * ey
        t = np.clip((qx * ex + qy * ey) / ee, 0, 1) if ee > 0 else 0.0
        d2 = np.minimum(d2, (qx - t * ex) ** 2 + (qy - t * ey) ** 2)
        if ey != 0:                     # crossings of the ray from the point toward +radius
            c = (vy > h) != (wy > h)
            inside ^= c & (x < vx + (h - vy) * ex / ey)
    return np.where(inside, -1.0, 1.0) * np.sqrt(d2)

class Cone:
    """A cone frustum from point1 (radius1) to point2 (radius2), hollow inside innerRadius1 /
    innerRadius2 when they are given (snappyHexMesh's searchableCone)"""

    def __init__(self, point1, point2, radius1, radius2, inner1=0.0, inner2=0.0):
        self.p1 = np.asarray(point1, float)
        self.p2 = np.asarray(point2, float)
        self.r1, self.r2 = float(radius1), float(radius2)
        self.i1, self.i2 = float(inner1), float(inner2)
        self.H = float(np.linalg.norm(self.p2 - self.p1))
        self.L = float(np.hypot(2 * max(self.r1, self.r2), self.H))

    def sdf(self, p, exact_mask=None, far_value=None):
        p = np.atleast_2d(p)
        if self.i1 > 0 or self.i2 > 0:
            return _hollow_cone_sdf(p, self.p1, self.p2, self.r1, self.r2, self.i1, self.i2)
        return _capped_cone_sdf(p, self.p1, self.p2, self.r1, self.r2)

    def inside(self, p):
        return self.sdf(p) < 0

    @property
    def volume(self):
        f = lambda r1, r2: np.pi * self.H / 3 * (r1 * r1 + r1 * r2 + r2 * r2)
        return float(f(self.r1, self.r2) - f(self.i1, self.i2))


class Polyline:
    """The points within radius of a line through the given points (segments between
    successive points)"""

    def __init__(self, points, radius):
        self.P = np.asarray(points, float)
        self.R = float(radius)
        self.L = float(np.linalg.norm(self.P.max(0) - self.P.min(0))) + 2 * self.R

    def sdf(self, p, exact_mask=None, far_value=None):
        p = np.atleast_2d(p)
        d = np.full(len(p), np.inf)
        for a, b in zip(self.P[:-1], self.P[1:]):
            ab = b - a
            t = np.clip(((p - a) @ ab) / float(ab @ ab), 0, 1)
            d = np.minimum(d, np.linalg.norm(p - a - t[:, None] * ab, axis=1))
        return d - self.R

    def inside(self, p):
        return self.sdf(p) < 0

    @property
    def volume(self):
        # the segments' cylinders and one ball (the overlaps at the joints counted twice)
        ln = np.linalg.norm(np.diff(self.P, axis=0), axis=1).sum()
        return float(np.pi * self.R ** 2 * ln + 4 / 3 * np.pi * self.R ** 3)


class RegionMode:
    """A refinement region's shape taken inside (the shape itself), outside, or within a
    distance of its surface (both sides): sdf of the cells to refine, negative there."""

    def __init__(self, geom, mode="inside", distance=0.0):
        self.g = geom
        self.mode = mode
        self.d = float(distance)
        self.L = geom.L
        stl = isinstance(geom, SurfaceZone)
        f = geom.refine_sdf if stl else geom.sdf
        if mode == "inside":
            g = f
            below = geom.refine_below if stl else None
        elif mode == "outside":
            g = lambda p: -f(p)
            below = (lambda p, thr: ~geom.s.inside(p) | geom.s.approx_below(p, thr)) if stl else None
        else:
            g = lambda p: np.abs(f(p)) - self.d
            below = (lambda p, thr: geom.s.approx_below(p, thr + self.d)) if stl else None
        # an STL: the faster test of sdf < thr (no unbounded nearest-point search)
        self.sdf = LevelSet(g, below) if below else g

    def inside(self, p):
        if self.mode == "inside":
            return self.g.inside(p)
        if self.mode == "outside":
            return ~self.g.inside(p)
        return self.sdf(p) < 0


class SurfaceZone:
    """Rotating zone given by a closed STL."""

    def __init__(self, surface):
        self.s = surface
        self.L = surface.L

    def sdf(self, p, exact_mask=None, far_value=None, exact_within=np.inf):
        return self.s.sdf(p, exact_mask, far_value, exact_within)

    def inside(self, p):
        return self.s.inside(p)

    def refine_sdf(self, p):
        """cheap signed distance for refinement decisions (sub-triangle centroid distance)"""
        return np.where(self.s.inside(p), -1.0, 1.0) * self.s.approx_distance(p)

    def refine_below(self, p, thr):
        """refine_sdf(p) < thr for thr > 0 (inside, or the centroid distance below thr),
        without the unbounded KD-tree search of refine_sdf"""
        return self.s.inside(p) | self.s.approx_below(p, thr)

    def closest(self, p):
        return self.s.closest(p)

    def samples(self, spacing, regions=None, ordered=True):
        return self.s.samples(spacing, ordered=ordered)

    def feature_points(self, spacing):
        seg = self.s.feature_edges(30.0)
        if len(seg) == 0:
            return np.zeros((0, 3))
        return sample_segments(seg, spacing)


class LevelSet:
    """A level-set function f(p) for refinement, with a faster test below(p, thr) of
    f(p) < thr (the same result)."""

    def __init__(self, f, below):
        self.f = f
        self.below = below

    def __call__(self, p):
        return self.f(p)


def sdf_below(sdf, p, thr):
    """sdf(p) < thr, through sdf.below when the level set has one"""
    b = getattr(sdf, "below", None)
    return b(p, thr) if b is not None else sdf(p) < thr


def sample_segments(seg, spacing):
    if len(seg) == 0:
        return np.zeros((0, 3))
    ln = np.linalg.norm(seg[:, 1] - seg[:, 0], axis=1)
    n = np.maximum(1, np.ceil(ln / spacing).astype(int))
    out = []
    for k in np.unique(n):
        s = seg[n == k]
        t = np.linspace(0, 1, k + 1)
        out.append((s[:, None, 0] * (1 - t)[None, :, None] + s[:, None, 1] * t[None, :, None]).reshape(-1, 3))
    return np.concatenate(out)


# ----------------------------------------------------------------------------
# Feature edges (polyline network) with closest-point queries and corners
# ----------------------------------------------------------------------------
class FeatureSet:
    def __init__(self, segments, corner_angle_deg=45.0, L=1.0):
        seg = np.asarray(segments, float).reshape(-1, 2, 3)
        ln = np.linalg.norm(seg[:, 1] - seg[:, 0], axis=1)
        self.seg = seg[ln > 0]
        self.L = L
        if len(self.seg) == 0:
            self.corners = np.zeros((0, 3)); self._kd = None
            return
        # corners: valence != 2, or sharp turn between the two incident segments
        tol = 1e-9 * L
        ends = self.seg.reshape(-1, 3)
        key = np.round(ends / tol).astype(np.int64)
        _, vid, cnt = np.unique(key, axis=0, return_inverse=True, return_counts=True)
        vid = vid.ravel().reshape(-1, 2)
        corners = []
        d = self.seg[:, 1] - self.seg[:, 0]
        d /= np.linalg.norm(d, axis=1, keepdims=True)
        inc = {}
        for s, (a, b) in enumerate(vid.tolist()):
            inc.setdefault(a, []).append((s, 1.0))   # leaving a
            inc.setdefault(b, []).append((s, -1.0))  # arriving b
        cosmax = np.cos(np.radians(corner_angle_deg))
        for v, lst in inc.items():
            if len(lst) != 2:
                corners.append(v); continue
            (s1, g1), (s2, g2) = lst
            # directions pointing away from v
            if np.dot(d[s1] * g1, d[s2] * g2) > -cosmax:
                corners.append(v)
        pos = np.zeros((vid.max() + 1, 3)); pos[vid.ravel()] = ends
        self.corners = pos[np.array(corners, int)] if corners else np.zeros((0, 3))
        mid = 0.5 * (self.seg[:, 0] + self.seg[:, 1])
        self._half = 0.5 * float(np.linalg.norm(self.seg[:, 1] - self.seg[:, 0], axis=1).max())
        self._kd = cKDTree(mid)
        self._rs = _core.SegSet(np.ascontiguousarray(self.seg))

    def closest(self, p):
        """Exact closest point on the segment set. Returns (cp, dist)."""
        p = np.atleast_2d(p)
        if self._kd is None or len(p) == 0:
            return np.zeros((len(p), 3)), np.full(len(p), np.inf)
        return self._rs.closest(np.ascontiguousarray(p, float))


def cylinder_features(cyl, spacing):
    n = max(64, int(np.ceil(2 * np.pi * cyl.R / spacing)))
    th = np.linspace(0, 2 * np.pi, n + 1)
    segs = []
    for c in (cyl.p1, cyl.p2):
        ring = c + cyl.R * (np.cos(th)[:, None] * cyl.e1 + np.sin(th)[:, None] * cyl.e2)
        segs.append(np.stack([ring[:-1], ring[1:]], 1))
    return np.concatenate(segs)
