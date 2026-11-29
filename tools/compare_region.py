"""Compare the cells around a point in two (or more) polyMesh cases.

    python tools/compare_region.py X Y Z RADIUS CASE [CASE ...] [--cell N]

For each case: the cell whose centre is nearest to the point (or cell N, given by
--cell for the first case) and its face neighbours, and the cells whose centres lie
within RADIUS of the point.  Printed per case: cell sizes (cube root of the volume),
the smallest adjacent volume ratio and the number of internal faces below 0.01 / 0.05,
the largest non-orthogonality and skewness, and the faces over 70 degrees / skewness 4.
Cell sizes in powers of two of the largest size show the octree levels around the point.

Only the polyMesh is read (cell numbers start at 0, before decomposition).  Nothing is
written.
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from cutmesh import quality  # noqa: E402
from cutmesh.readfoam import read_mesh  # noqa: E402


def load(case):
    m = read_mesh(case)
    P, own, nei = m["points"], m["owner"], m["neighbour"]
    ff = quality.FlatFaces(m["faces"])
    Cf, Sf = quality.face_geometry(P, ff)
    nC = int(max(own.max(), nei.max() if len(nei) else 0)) + 1
    C, V = quality.cell_geometry(nC, own, nei, Cf, Sf)
    nI = len(nei)
    d = C[nei] - C[own[:nI]]
    cos = np.einsum("ij,ij->i", d, Sf[:nI]) / (np.linalg.norm(d, axis=1) * np.linalg.norm(Sf[:nI], axis=1))
    nonortho = np.degrees(np.arccos(np.clip(cos, -1.0, 1.0)))
    skew = quality.face_skewness(P, ff, Cf, Sf, C, own, nei)
    ratio = np.minimum(V[own[:nI]], V[nei]) / np.maximum(V[own[:nI]], V[nei])
    return dict(C=C, V=V, own=own, nei=nei, nI=nI, nonortho=nonortho, skew=np.asarray(skew), ratio=ratio)


def summary(m, cells, what):
    cells = np.unique(cells)
    if not len(cells):
        print(f"  {what}: no cells")
        return
    inside = np.zeros(len(m["V"]), bool)
    inside[cells] = True
    nI = m["nI"]
    fi = np.flatnonzero(inside[m["own"][:nI]] | inside[m["nei"]])        # internal faces touching them
    fb = np.flatnonzero(inside[m["own"][nI:]]) + nI                     # their boundary faces
    size = np.cbrt(m["V"][cells])
    sk = m["skew"]
    print(f"  {what}: {len(cells)} cells, {len(fi)} internal and {len(fb)} boundary faces")
    print(f"    cell size min {size.min():.4g}  max {size.max():.4g}  volume min {m['V'][cells].min():.4g}")
    if len(fi):
        r = m["ratio"][fi]
        print(f"    adjacent volume ratio min {r.min():.4g}; faces < 0.01: {int((r < .01).sum())},"
              f" < 0.05: {int((r < .05).sum())}")
        print(f"    non-orthogonality max {m['nonortho'][fi].max():.2f} deg; faces > 70: {int((m['nonortho'][fi] > 70).sum())}")
    fa = np.concatenate([fi, fb])
    if len(fa) and len(sk) == len(m["own"]):
        print(f"    skewness max {sk[fa].max():.3f}; faces > 4: {int((sk[fa] > 4).sum())}")
    lv = np.round(np.log2(size.max() / size)).astype(int)
    vals, cnt = np.unique(lv, return_counts=True)
    print("    cells by size (levels below the largest, from the volume): "
          + ", ".join(f"{v}: {c}" for v, c in zip(vals, cnt)))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("x", type=float)
    ap.add_argument("y", type=float)
    ap.add_argument("z", type=float)
    ap.add_argument("radius", type=float)
    ap.add_argument("cases", nargs="+")
    ap.add_argument("--cell", type=int, help="cell number in the first case instead of the nearest centre")
    a = ap.parse_args(argv)
    x = np.array([a.x, a.y, a.z])
    for k, case in enumerate(a.cases):
        m = load(case)
        C = m["C"]
        print(f"== {case}: {len(m['V'])} cells")
        c = a.cell if (a.cell is not None and k == 0) else int(np.argmin(np.linalg.norm(C - x, axis=1)))
        nI = m["nI"]
        nb = np.concatenate([m["nei"][m["own"][:nI] == c], m["own"][:nI][m["nei"] == c]])
        print(f"  cell {c}: centre ({C[c][0]:.6g} {C[c][1]:.6g} {C[c][2]:.6g}),"
              f" {np.linalg.norm(C[c] - x):.4g} from the point, volume {m['V'][c]:.4g},"
              f" size {np.cbrt(m['V'][c]):.4g}, {len(nb)} neighbours")
        for j in nb:
            f = np.flatnonzero(((m["own"][:nI] == c) & (m["nei"] == j)) | ((m["own"][:nI] == j) & (m["nei"] == c)))
            print(f"    neighbour {j}: size {np.cbrt(m['V'][j]):.4g}, volume ratio {m['ratio'][f].min():.4g},"
                  f" non-orth {m['nonortho'][f].max():.2f}, skew {m['skew'][f].max():.3f}")
        summary(m, np.concatenate([[c], nb]), "the cell and its neighbours")
        summary(m, np.flatnonzero(np.linalg.norm(C - x, axis=1) <= a.radius), f"cells within {a.radius:g}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
