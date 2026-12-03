"""Write the mesh as a decomposed case (v1.5.0): processor0 .. processorN-1, each with its
part of the mesh, the processor patches between the parts, its share of the cell and face
zones and the addressing files decomposePar writes (cellProcAddressing,
faceProcAddressing, pointProcAddressing, boundaryProcAddressing), so a solver runs on it
with -parallel at once and reconstructPar / reconstructParMesh put it back together.

Two ways to cut the cells into N parts of equal size (to one cell): "rcb" halves them
again and again across the longest side of their bounding box at the median of the cell
centres (straight cuts: few faces between parts in box-like domains); "hilbert" orders
them along a Hilbert curve through their centres and cuts the curve into N runs.  "auto"
(the default) makes both and keeps the one with fewer faces between parts.  With regions
the cells of each region are cut so (chtMultiRegionFoam solves the regions one after the
other: a region on a few processors would leave the others waiting).

Conventions of decomposePar kept: within a part the cells and faces keep their order in
the whole mesh (the internal faces stay upper-triangular); the physical patches come
first, all of them on every part (empty ones too), then procBoundary<me>to<other> in the
order of the other processor; a face between two parts is in both, in the same order,
as it is on the owner's side and reversed (first point kept) on the other;
faceProcAddressing is 1 + the face's index in the whole mesh, negative where reversed.

    python -m cutmesh.decompose CASE -n N [-method auto|rcb|hilbert] [-noBalanceRegions] [-ascii | -binary]
"""
import os
import re
import shutil
import sys

import numpy as np

from .polymesh import write_polymesh, write_label_list

MARK = b"written by cutmesh"
PROC_RE = re.compile(r"processor(\d+)$")


def hilbert_keys(X, bits=21):
    """the index of each point X (n, 3) along a 3-D Hilbert curve over their bounding box
    (the same scale on all axes: 2**bits cells along its longest side)"""
    X = np.asarray(X, np.float64)
    lo = X.min(axis=0)
    ext = float((X.max(axis=0) - lo).max()) or 1.0
    top = (1 << bits) - 1
    q = np.clip(((X - lo) / ext * top).astype(np.int64), 0, top)
    x = [q[:, 0].copy(), q[:, 1].copy(), q[:, 2].copy()]
    # Skilling, "Programming the Hilbert curve" (2004): axes -> transposed index
    Q = 1 << (bits - 1)
    while Q > 1:
        P = Q - 1
        for i in range(3):
            m = (x[i] & Q) != 0
            x[0] = np.where(m, x[0] ^ P, x[0])
            t = np.where(m, 0, (x[0] ^ x[i]) & P)
            x[0] ^= t
            x[i] ^= t
        Q >>= 1
    for i in (1, 2):
        x[i] ^= x[i - 1]
    t = np.zeros_like(x[0])
    Q = 1 << (bits - 1)
    while Q > 1:
        t = np.where((x[2] & Q) != 0, t ^ (Q - 1), t)
        Q >>= 1
    for i in range(3):
        x[i] ^= t
    key = np.zeros(len(X), np.int64)
    for b in range(bits - 1, -1, -1):
        for i in range(3):
            key = (key << 1) | ((x[i] >> b) & 1)
    return key


def cell_centres(points, ff, owner, neighbour, n_cells):
    """the average of the face centres of each cell (enough to order the cells)"""
    P = np.asarray(points, np.float64)
    fc = np.zeros((len(ff.n), 3))
    np.add.at(fc, ff.fid, P[ff.v])
    fc /= ff.n[:, None]
    nI = len(neighbour)
    C = np.zeros((n_cells, 3))
    cnt = np.zeros(n_cells)
    np.add.at(C, owner, fc)
    np.add.at(cnt, owner, 1)
    np.add.at(C, neighbour, fc[:nI])
    np.add.at(cnt, neighbour, 1)
    return C / np.maximum(cnt, 1)[:, None]


def _rcb(C, idx, n, out, base):
    """recursive coordinate bisection of the cells idx into parts base .. base+n-1 (a group
    of fewer cells than parts leaves some parts without any of its cells)"""
    if n == 1:
        out[idx] = base
        return
    if not len(idx):
        return
    n1 = n // 2
    X = C[idx]
    ax = int(np.argmax(X.max(axis=0) - X.min(axis=0)))
    o = idx[np.argsort(X[:, ax], kind="stable")]
    k = len(o) * n1 // n
    _rcb(C, o[:k], n1, out, base)
    _rcb(C, o[k:], n - n1, out, base + n1)


METHODS = ("auto", "rcb", "hilbert")


def partition(C, n, groups=None, method="rcb"):
    """the processor of each cell (method "rcb" or "hilbert", see above), the cells of
    each group cut into n parts of equal size"""
    key = hilbert_keys(C) if method == "hilbert" else None
    proc = np.full(len(C), -1, np.int64)
    gs = [np.asarray(g, np.int64) for g in (groups if groups is not None else [np.arange(len(C))])]
    rest = None
    if groups is not None:
        seen = np.zeros(len(C), bool)
        for g in gs:
            seen[g] = True
        rest = np.flatnonzero(~seen)                      # cells in no group: a group of their own
    load = np.zeros(n, np.int64)
    for g in gs + ([rest] if rest is not None and len(rest) else []):
        if not len(g):
            continue
        if len(g) < n:
            # fewer cells than parts: one cell each on the parts with the fewest cells so
            # far, so that no part is left empty when the mesh has enough cells
            proc[g] = np.argsort(load, kind="stable")[:len(g)]
        elif method == "hilbert":
            order = g[np.argsort(key[g], kind="stable")]
            proc[order] = np.arange(len(g)) * n // len(g)
        else:
            _rcb(C, g, n, proc, 0)
        load += np.bincount(proc[g], minlength=n)
    return proc


def n_cut(proc, owner, neighbour):
    """the faces between parts"""
    nI = len(neighbour)
    return int((proc[owner[:nI]] != proc[neighbour]).sum())


def _rows(ff, F, flip=None):
    """the vertex lists of faces F (CSR sizes, flat), the flipped ones reversed with their
    first point kept"""
    F = np.asarray(F, np.int64)
    sizes = ff.n[F]
    tot = int(sizes.sum())
    first = np.concatenate([[0], np.cumsum(sizes)[:-1]])
    j = np.arange(tot) - np.repeat(first, sizes)          # position within its face
    if flip is not None and np.any(flip):
        k = np.repeat(sizes, sizes)
        fl = np.repeat(np.asarray(flip, bool), sizes)
        j = np.where(fl, (k - j) % k, j)
    return sizes, ff.v[np.repeat(ff.ptr[F], sizes) + j]


def processor_dirs(case_dir):
    """[(index, path)] of the processor directories in the case"""
    out = []
    if os.path.isdir(case_dir):
        for name in os.listdir(case_dir):
            m = PROC_RE.match(name)
            if m and os.path.isdir(os.path.join(case_dir, name)):
                out.append((int(m.group(1)), os.path.join(case_dir, name)))
    return sorted(out)


def _ours_and_mesh_only(d):
    """a processor directory holding only a mesh cutmesh wrote (nothing else to lose)"""
    try:
        with open(os.path.join(d, "constant", "polyMesh", "owner"), "rb") as f:
            if MARK not in f.read(400):
                return False
    except OSError:
        return False
    return set(os.listdir(d)) <= {"constant"} and set(os.listdir(os.path.join(d, "constant"))) <= {"polyMesh"}


def blocking_processor_dirs(case_dir):
    """processor directories that hold more than a mesh cutmesh wrote (results, fields, a
    mesh of another tool): a decomposed mesh is not written over them"""
    return [d for _, d in processor_dirs(case_dir) if not _ours_and_mesh_only(d)]


def tidy_processor_dirs(case_dir, log=print):
    """remove the processor directories of a decomposed mesh cutmesh wrote before (the mesh
    written now replaces it); warn about others, which hold an older mesh"""
    gone, kept = [], []
    for _, d in processor_dirs(case_dir):
        if _ours_and_mesh_only(d):
            shutil.rmtree(d)
            gone.append(os.path.basename(d))
        else:
            kept.append(os.path.basename(d))
    if gone:
        log(f"decompose: removed {len(gone)} processor directories of the mesh written before")
    if kept:
        log(f"WARNING: {len(kept)} processor directories ({kept[0]} ...) hold an older mesh or results;"
            " decomposePar -force (or removing them) replaces them with the new mesh")
    return gone, kept


def write_decompose_dict(case_dir, n, log=print):
    """system/decomposeParDict with numberOfSubdomains n, unless the user wrote one"""
    d = os.path.join(case_dir, "system")
    p = os.path.join(d, "decomposeParDict")
    if os.path.exists(p):
        with open(p, "rb") as f:
            if MARK not in f.read(400):
                log("decompose: system/decomposeParDict kept (not written by cutmesh)")
                return False
    os.makedirs(d, exist_ok=True)
    with open(p, "w") as f:
        f.write(f"""/*--------------------------------*- C++ -*----------------------------------*\\
  written by cutmesh
\\*---------------------------------------------------------------------------*/
FoamFile
{{
    format      ascii;
    class       dictionary;
    location    "system";
    object      decomposeParDict;
}}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// cutmesh wrote processor0 .. processor{n - 1} (cells cut along a Hilbert curve).  This
// dictionary is read by reconstructPar / reconstructParMesh, and by decomposePar if the
// case is decomposed again.
numberOfSubdomains {n};

method          scotch;
""")
    return True


def decompose(R, n, groups=None, method="auto"):
    """split the mesh R (points, faces, owner, neighbour, patches, cell_zones, face_zones)
    into n parts -> (proc of each cell, method used, [part dict]) with the part meshes and
    addressing"""
    from .quality import FlatFaces
    ff = R["faces"] if isinstance(R["faces"], FlatFaces) else FlatFaces(R["faces"])
    own = np.asarray(R["owner"], np.int64)
    nei = np.asarray(R["neighbour"], np.int64)
    nI, nF = len(nei), len(ff.n)
    nC = int(max(own.max(), nei.max() if nI else 0)) + 1
    if n > nC:
        raise ValueError(f"decompose: {n} processors for {nC} cells")
    C = cell_centres(R["points"], ff, own, nei, nC)
    if method == "auto":
        cand = {m: partition(C, n, groups, m) for m in ("rcb", "hilbert")}
        method = min(cand, key=lambda m: n_cut(cand[m], own, nei))
        proc = cand[method]
    else:
        proc = partition(C, n, groups, method)
    po = proc[own]
    pn = np.full(nF, -1, np.int64)
    pn[:nI] = proc[nei]
    patches = R["patches"]
    cz = R.get("cell_zones") or {}
    rz = R.get("region_zones") or {}
    fz = R.get("face_zones") or {}
    parts = []
    for p in range(n):
        cells = np.flatnonzero(proc == p)
        cmap = np.full(nC, -1, np.int64)
        cmap[cells] = np.arange(len(cells))
        fi = np.flatnonzero((po[:nI] == p) & (pn[:nI] == p))             # internal
        F, flip, own_l = [fi], [np.zeros(len(fi), bool)], [cmap[own[fi]]]
        nei_l = cmap[nei[fi]]
        out_p, start = [], len(fi)
        for pt in patches:
            s, k = int(pt["startFace"]), int(pt["nFaces"])
            f = s + np.flatnonzero(po[s:s + k] == p)
            F.append(f); flip.append(np.zeros(len(f), bool)); own_l.append(cmap[own[f]])
            out_p.append(dict(pt, startFace=start, nFaces=len(f)))
            start += len(f)
        # faces between this part and another, in the order of the whole mesh on both sides
        cross = np.flatnonzero((po[:nI] != pn[:nI]) & ((po[:nI] == p) | (pn[:nI] == p)))
        other = np.where(po[cross] == p, pn[cross], po[cross])
        for q in np.unique(other):
            f = cross[other == q]
            mine_owner = po[f] == p
            F.append(f); flip.append(~mine_owner)
            own_l.append(np.where(mine_owner, cmap[own[f]], cmap[nei[f]]))
            out_p.append(dict(name=f"procBoundary{p}to{q}", type="processor", startFace=start, nFaces=len(f),
                              extra={"matchTolerance": "0.0001", "transform": "unknown",
                                     "myProcNo": str(p), "neighbProcNo": str(int(q))}))
            start += len(f)
        F, flip, own_l = np.concatenate(F), np.concatenate(flip), np.concatenate(own_l)
        sizes, flat = _rows(ff, F, flip)
        pts, flat_l = np.unique(flat, return_inverse=True)
        fmap = np.full(nF, -1, np.int64)
        fmap[F] = np.arange(len(F))
        flipped = np.zeros(nF, bool)
        flipped[F[flip]] = True
        zc = {name: cmap[c][cmap[c] >= 0] for name, c in cz.items()}
        zr = {name: cmap[c][cmap[c] >= 0] for name, c in rz.items()}
        zf = {}
        for name, (fl, fp) in fz.items():
            fl = np.asarray(fl, np.int64)
            fp = np.asarray(fp, bool)
            keep = fmap[fl] >= 0
            zf[name] = (fmap[fl[keep]], fp[keep] ^ flipped[fl[keep]])
        parts.append(dict(points=np.asarray(R["points"])[pts], faces=(sizes, flat_l.reshape(-1)),
                          owner=own_l, neighbour=nei_l, patches=out_p, cell_zones=zc, face_zones=zf, region_zones=zr,
                          cellProcAddressing=cells, pointProcAddressing=pts,
                          faceProcAddressing=np.where(flip, -(F + 1), F + 1),
                          boundaryProcAddressing=np.array(list(range(len(patches)))
                                                          + [-1] * (len(out_p) - len(patches)))))
    return proc, method, parts


def write_decomposed(case_dir, R, n, fmt="binary", groups=None, method="auto", log=print):
    """write processor0 .. processor{n-1} of the mesh R into case_dir; returns the stats"""
    proc, method, parts = decompose(R, n, groups, method)
    tidy_processor_dirs(case_dir, log=lambda s: None)
    for p, m in enumerate(parts):
        d = os.path.join(case_dir, f"processor{p}")
        write_polymesh(d, m["points"], m["faces"], m["owner"], m["neighbour"], m["patches"],
                       m["cell_zones"], m["face_zones"], fmt=fmt, region_zones=m["region_zones"])
        pm = os.path.join(d, "constant", "polyMesh")
        for k in ("cellProcAddressing", "faceProcAddressing", "pointProcAddressing", "boundaryProcAddressing"):
            write_label_list(pm, k, m[k], fmt)
    write_decompose_dict(case_dir, n, log)
    cells = np.bincount(proc, minlength=n)
    pf = np.array([sum(pt["nFaces"] for pt in m["patches"] if pt["type"] == "processor") for m in parts])
    st = dict(n=n, method=method, cells=cells, processorFaces=int(pf.sum()) // 2, maxProcessorFaces=int(pf.max()),
              nProcessorPatches=[sum(pt["type"] == "processor" for pt in m["patches"]) for m in parts])
    avg = cells.mean()
    log(f"decompose: {n} processors ({method}{', regions balanced' if groups else ''}), cells per processor"
        f" {cells.min()} .. {cells.max()} (max {100 * (cells.max() / avg - 1):.2f}% above the average),"
        f" {st['processorFaces']} faces between processors (at most {st['maxProcessorFaces']} on one)")
    return st


def region_groups(R, zones, default):
    """the cells of each region (and of the default region) when the mesh has regions"""
    reg = [z["name"] for z in zones if z.get("kind") == "region"]
    if not reg:
        return None
    cz = R.get("region_zones") or R.get("cell_zones") or {}
    return [cz[k] for k in reg + [default] if k in cz]


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv or "-n" not in argv:
        print(__doc__)
        return 1
    i = argv.index("-n"); n = int(argv[i + 1]); del argv[i:i + 2]
    method = "auto"
    if "-method" in argv:
        i = argv.index("-method"); method = argv[i + 1]; del argv[i:i + 2]
        if method not in METHODS:
            print(f"decompose: -method must be one of {METHODS}", file=sys.stderr)
            return 1
    balance = "-noBalanceRegions" not in argv
    argv = [a for a in argv if a != "-noBalanceRegions"]
    fmt = None
    for a in ("-ascii", "-binary"):
        if a in argv:
            fmt = a[1:]; argv.remove(a)
    case = argv[0]
    from .readfoam import read_mesh
    M = read_mesh(case)
    bad = blocking_processor_dirs(case)
    if bad:
        print(f"decompose: {bad[0]} holds more than a mesh cutmesh wrote (results or fields of a parallel run,"
              " or a mesh decomposePar wrote); remove the processor directories first", file=sys.stderr)
        return 1
    groups = None
    regs = M.get("region_zones") or M.get("cell_zones")
    if balance and regs and os.path.exists(os.path.join(case, "constant", "regionProperties")):
        groups = list(regs.values())
    write_decomposed(case, M, n, fmt or M.get("format", "binary"), groups, method)
    return 0


if __name__ == "__main__":
    sys.exit(main())
