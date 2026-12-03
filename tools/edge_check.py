"""Measure how well sharp edges are captured by the mesh.

For points sampled along the STL feature edges and along the rims of cylindrical
rotating zones, report the distance to the nearest mesh edge on the boundary (STL)
or on the zone interface faceZone.  A captured edge gives ~0; a chamfered one
gives a fraction of the local cell size.  The STL feature edges are also reported line
by line (the sharp edges within each solid, the line between each pair of solids, as
featureRefinement names them), relative to the cell size of the line's level.

python tools/edge_check.py meshDict.json [-case DIR]
"""
import os
import sys

import numpy as np
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))

from cutmesh.mesher import load_config, generate, feature_refinement        # noqa: E402
from cutmesh.geometry import Surface, Cylinder, sample_segments, cylinder_features  # noqa: E402


def edge_samples(P, nn, vv, faces, spacing):
    ptr = np.concatenate([[0], np.cumsum(nn)])
    a, b = [], []
    for f in faces:
        p = vv[ptr[f]:ptr[f + 1]]
        a.append(p); b.append(np.roll(p, -1))
    a = np.concatenate(a); b = np.concatenate(b)
    e = np.unique(np.sort(np.stack([a, b], 1), 1), axis=0)
    return sample_segments(P[e], spacing)


def report(label, d, h, pts=None, worst=5):
    r = d / h
    print(f"{label}: {len(d)} samples, distance / hmin: mean {r.mean():.3f}  p95 {np.percentile(r, 95):.3f}"
          f"  max {r.max():.3f}   >0.05: {100 * (r > 0.05).mean():.1f}%   >0.2: {100 * (r > 0.2).mean():.1f}%")
    if pts is not None and worst:
        for i in np.argsort(-d)[:worst]:
            print(f"    {d[i] * 1e3:7.3f} mm at ({pts[i][0]:+.4f} {pts[i][1]:+.4f} {pts[i][2]:+.4f})")
    return r


def feature_lines(cfg, names, seg, reg):
    """the feature segments by line: [(name, level, segments)], name the solid ("wing", its
    sharp edges) or the pair ("wing/fuselage", the line between them), the level as the
    mesher gives it (featureRefinement, else featureLevel, else the largest surface level)"""
    sr = cfg.get("surfaceRefinement") or {}
    dflt = cfg.get("featureLevel")
    if dflt is None:
        dflt = max([int(sr.get(n, sr.get("default", 0))) for n in names] + [0])
    fr = feature_refinement(cfg)
    dflt = int(fr.get("default", dflt))
    out = []
    rr = np.sort(reg, axis=1)
    for a, b in sorted(set(map(tuple, rr.tolist()))):
        if a < 0:
            name = names[b] + " (open edges)"
            lev = dflt
        else:
            name = names[a] if a == b else f"{names[a]}/{names[b]}"
            lev = int(fr.get(name, fr.get(f"{names[b]}/{names[a]}", dflt)))
        out.append((name, lev, seg[(rr[:, 0] == a) & (rr[:, 1] == b)]))
    return out


def main(argv):
    case = None
    if "-case" in argv:
        i = argv.index("-case"); case = argv[i + 1]; del argv[i:i + 2]
    if not argv:
        print(__doc__); return
    cfgp = argv[0]
    cfg = load_config(cfgp)
    R = generate(cfg, log=lambda s: None)
    if case:
        from cutmesh.polymesh import write_polymesh
        write_polymesh(case, R["points"], R["faces"], R["owner"], R["neighbour"], R["patches"],
                       R["cell_zones"], R["face_zones"], fmt=cfg["writeFormat"])
    P = R["points"]; nn, vv = R["faces"]
    nI = len(R["neighbour"])
    nF = len(nn)
    h0 = float(cfg["baseCellSize"])
    lv = [int(v) for k, v in cfg.get("surfaceRefinement", {}).items() if not k.startswith(("_", "//"))]
    lv += [int(r["level"]) for r in cfg.get("refinementRegions", [])]
    lv += [max(z.get("surfaceLevel", 0), z.get("volumeLevel", 0)) for z in cfg["rotatingZones"]]
    if cfg.get("featureLevel") is not None:
        lv.append(int(cfg["featureLevel"]))
    lv += [int(v) for v in feature_refinement(cfg).values()]
    hmin = h0 / 2 ** max(lv + [0])
    nC = int(max(R["owner"].max(), R["neighbour"].max())) + 1
    print(f"{nC} cells, hmin {hmin * 1e3:g} mm")

    from cutmesh.external import domain_solids
    dom = Surface(domain_solids(cfg)[0], log=print, what="domain STL")
    dom.build_search(2 * hmin)
    seg, reg = dom.feature_edges(cfg.get("featureAngle", 30.0), with_regions=True)
    fs = sample_segments(seg, hmin / 4)
    be = edge_samples(P, nn, vv, range(nI, nF), hmin / 16)
    tree = cKDTree(be)
    d, _ = tree.query(fs)
    report("STL feature edges", d, hmin, fs)
    for name, lev, s in feature_lines(cfg, dom.names, seg, reg):
        h = h0 / 2 ** lev
        q = sample_segments(s, min(h, hmin) / 4)
        d, _ = tree.query(q)
        report(f"feature line {name!r} (level {lev}, h {h * 1e3:g} mm)", d, h, q)

    for z in cfg["rotatingZones"]:
        if "cylinder" not in z:
            continue
        c = z["cylinder"]
        cyl = Cylinder(c["point1"], c["point2"], c["radius"])
        rs = sample_segments(cylinder_features(cyl, hmin / 4), hmin / 4)
        # rim points inside the fluid, away from the STL (where the rim is a real edge)
        sd = dom.sdf(rs)
        rs = rs[sd < -0.5 * hmin]
        fz, _ = R["face_zones"][z["name"] + "_interface"]
        ze = edge_samples(P, nn, vv, fz, hmin / 16)
        d, _ = cKDTree(ze).query(rs)
        report(f"zone '{z['name']}' rims", d, hmin, rs)


if __name__ == "__main__":
    main(sys.argv[1:])
