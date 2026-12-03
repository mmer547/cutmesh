"""Stirred tank with a narrow tip gap: how many cells cross the gap, and how much the shaft torque
of an MRF run changes from a coarse to a fine mesh (#68).

    python benchmark/stirred_tank_bench.py [--out DIR] [--gap MM] [--grids NAME,...]
                                           [--docker IMAGE | --native | --mesh-only] [--np N]

The geometry is examples/stirred_tank (tank D = H = 0.30 m, 4-blade paddle D = 0.10 m) with a
fixed ring around the impeller (make_geometry.py --stator): the gap between the outermost blade
corners and the ring is --gap mm (default 2).  The rotor zone (MRF) is a cylinder in the middle
of the gap.  The grids:

  coarse / medium / fine   the same refinement levels on base cells of 20 / 14.14 / 10 mm (each
                           grid has sqrt(2) finer cells everywhere, gap included)
  finer                    7.07 mm (about 1.9 million cells; not run by default)
  medium_autogap           medium with autoGapRefinement (cellsAcross 3): the same geometry and
                           base cells, the gap refined until 3 cells cross it
  coarse_l3                coarse with the impeller and the ring's inner face one level coarser
                           (2.5 mm cells against the 2 mm gap): the gap closes in places, the
                           regression case of the gap diagnostics

Gap diagnostics (every grid): rays from the blade end faces outward to the ring, 4 blades x 7
heights x 5 positions across the blade, in plane sections of the mesh.  Along each ray: the fluid
width left (from the impeller wall to the ring's wall, against the true width) and the number of
cells crossed.  A ray with no fluid between the two walls is closed.  Figures gap_<grid>.png:
a horizontal section at the impeller mid-plane and a vertical one through a blade, with the rays
that are closed or crossed by fewer than 2 cells marked.

OpenFOAM (not with --mesh-only; --docker IMAGE, default opencfd/openfoam-default:2512, or
--native): the case files of examples/stirred_tank/mrf are copied into each case (laminar,
nu = 1e-3 m2/s, N D^2 / nu = 50, the rotor at 31.416 rad/s), and its Allrun runs checkMesh and
simpleFoam on --np processes (default 4).  The torque on the impeller and the shaft about the
axis comes from the forces function object.  A run is converged when SIMPLE stops on its
residualControl before endTime and the torque varies by less than 1e-4 (relative) over the last
tenth of the iterations.  The torque of the three grids gives the observed order and the
Richardson extrapolation (refinement ratio sqrt(2)).

Written: DIR/results.json, DIR/summary.md, DIR/gap_<grid>.png, DIR/torque_history.png and
per grid DIR/<grid>/ (the case with its logs).  --out DIR must be new or empty.
"""
import argparse
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
EXAMPLE = os.path.join(ROOT, "examples", "stirred_tank")
sys.path.insert(0, ROOT)
sys.path.insert(0, EXAMPLE)
import make_geometry as tank  # noqa: E402

DEFAULT_IMAGE = "opencfd/openfoam-default:2512"
BASHRC = 'for f in /usr/lib/openfoam/openfoam*/etc/bashrc; do . "$f"; done; '
OMEGA = 31.416
LEVELS = {"default": 1, "impeller": 4, "shaft": 2, "stator": 3, "statorInner": 4}
GRIDS = {
    "coarse": dict(h0=0.02),
    "medium": dict(h0=0.02 / math.sqrt(2)),
    "fine": dict(h0=0.01),
    "finer": dict(h0=0.01 / math.sqrt(2)),
    "medium_autogap": dict(h0=0.02 / math.sqrt(2), autoGap={"cellsAcross": 3, "maxLevel": 6}),
    "coarse_l3": dict(h0=0.02, levels={"impeller": 3, "statorInner": 3}),
}
STUDY = ("coarse", "medium", "fine", "finer")
DEFAULT_GRIDS = ("coarse", "medium", "fine", "medium_autogap", "coarse_l3")
TARGET_CELLS = 2          # rays crossed by fewer cells are marked


def mesh_dict(stl, case, gap, h0, levels=None, autoGap=None):
    lv = dict(LEVELS, **(levels or {}))
    d = {"domain": stl, "baseCellSize": h0, "surfaceRefinement": lv, "featureLevel": 2,
         "bufferLayers": 2, "snapTolerance": 0.3, "mergeRatio": 0.25,
         "rotatingZones": [{"name": "rotor",
                            "cylinder": {"point1": [0, 0, 0.074], "point2": [0, 0, 0.126],
                                         "radius": tank.R_TIP + gap / 2},
                            "surfaceLevel": max(lv["impeller"], lv["statorInner"]), "volumeLevel": 2,
                            "omega": OMEGA}],
         "patchTypes": {"top": "wall"}, "checkLeaks": True, "case": case}
    if autoGap:
        d["autoGapRefinement"] = autoGap
    return d


# ---------------------------------------------------------------- gap diagnostics
def _patch_of_face(R):
    """patch name per boundary face (index - nInternalFaces)"""
    nI = len(R["neighbour"])
    names = np.empty(sum(p["nFaces"] for p in R["patches"]), object)
    for p in R["patches"]:
        names[p["startFace"] - nI:p["startFace"] - nI + p["nFaces"]] = p["name"]
    return names


def _section(R, axis, value, keep_r):
    """plane section of the mesh: 2D segments (in the two other axes) and their face ids, only
    the part between radii keep_r (for a horizontal section) / |x or y| in keep_r (vertical)"""
    from cutmesh.viz import slice_segments
    seg, fid = slice_segments(R["points"], R["faces"], axis, value)
    if axis == 2:
        r = np.linalg.norm(seg[:, :, :2], axis=2)
        m = (r.max(1) > keep_r[0]) & (r.min(1) < keep_r[1])
    else:
        r = np.abs(seg[:, :, 1 - axis])
        m = (r.max(1) > keep_r[0]) & (r.min(1) < keep_r[1])
    keep = [i for i in range(3) if i != axis]
    return seg[m][:, :, keep], fid[m]


def _ray_hits(seg2, o, u, s0, s1):
    """parameters s in [s0, s1] where the ray o + s u crosses the segments, with segment index"""
    a, b = seg2[:, 0], seg2[:, 1]
    d = b - a
    den = u[0] * d[:, 1] - u[1] * d[:, 0]
    ok = np.abs(den) > 1e-15
    w = a - o
    s = np.where(ok, (w[:, 0] * d[:, 1] - w[:, 1] * d[:, 0]) / np.where(ok, den, 1), np.nan)
    t = np.where(ok, (w[:, 0] * u[1] - w[:, 1] * u[0]) / np.where(ok, den, 1), np.nan)
    m = ok & (t >= 0) & (t <= 1) & (s >= s0) & (s <= s1)
    i = np.nonzero(m)[0]
    o_ = np.argsort(s[i])
    return s[i][o_], i[o_]


def gap_rays(R, gap, nz=7, ny=5):
    """the rays from the blade end faces to the ring: list of dicts (blade, z, y, width,
    true_width, cells; cells 0 = closed)"""
    nI = len(R["neighbour"])
    pname = _patch_of_face(R)
    r_ring = tank.R_TIP + gap
    out = []
    zs = np.linspace(tank.Z0 + 0.1 * (tank.Z1 - tank.Z0) / nz, tank.Z1 - 0.1 * (tank.Z1 - tank.Z0) / nz, nz)
    # positions across the blade, inside its end face (|y| < HALF_W), off the symmetric middle
    ys = np.linspace(-0.8 * tank.HALF_W, 0.8 * tank.HALF_W, ny) + 1.234e-5
    for z in zs:
        # the segments the rays can cross (radius at least s0 and at most about s1 + |y|)
        seg2, fid = _section(R, 2, z, keep_r=(tank.R_BLADE - 0.006, r_ring + 0.006))
        for k in range(tank.NBLADE):
            ph = 2 * np.pi * k / tank.NBLADE
            u = np.array([np.cos(ph), np.sin(ph)])
            v = np.array([-np.sin(ph), np.cos(ph)])
            for y in ys:
                o = y * v
                s, i = _ray_hits(seg2, o, u, tank.R_BLADE - 0.004, r_ring + 0.004)
                f = fid[i]
                kind = np.where(f < nI, "", pname[np.maximum(f - nI, 0)])
                true_w = math.sqrt(r_ring ** 2 - y ** 2) - tank.R_BLADE
                imp = np.nonzero(kind == "impeller")[0]
                ring = np.nonzero(kind == "statorInner")[0]
                cells, width = 0, 0.0
                if len(imp) and len(ring):
                    a = imp[-1]
                    after = ring[ring > a]
                    if len(after):
                        b = after[0]
                        between = kind[a + 1:b]
                        if np.all(between == ""):
                            cells = len(between) + 1
                            width = float(s[b] - s[a])
                out.append(dict(blade=k, z=float(z), y=float(y), width=width, true_width=float(true_w),
                                cells=int(cells)))
    return out


def gap_summary(rays):
    c = np.array([r["cells"] for r in rays])
    w = np.array([r["width"] / r["true_width"] for r in rays])
    op = c > 0
    return {"rays": len(rays), "closed": int((~op).sum()),
            "belowTarget": int(((c > 0) & (c < TARGET_CELLS)).sum()),
            "cellsMin": int(c.min()), "cellsMedian": float(np.median(c)), "cellsMax": int(c.max()),
            "widthRatioMin": float(w[op].min()) if op.any() else 0.0,
            "widthRatioMedian": float(np.median(w[op])) if op.any() else 0.0}


def gap_figure(R, rays, gap, path, title):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    nI = len(R["neighbour"])
    zmid = 0.5 * (tank.Z0 + tank.Z1) + 1.234e-5
    r_ring = tank.R_TIP + gap
    xlim = (0.045, max(0.057, r_ring + 0.005))           # the blade end and the ring
    fig, ax = plt.subplots(1, 2, figsize=(12, 6.2), gridspec_kw={"width_ratios": [1, 1]})
    for a, (axis, value, lim) in zip(ax, ((2, zmid, (xlim, (-0.006, 0.006))),
                                         (1, 1.234e-5, (xlim, (0.072, 0.09))))):
        seg2, fid = _section(R, axis, value, keep_r=(0.04, max(0.065, r_ring + 0.013)))
        bnd = fid >= nI
        a.add_collection(LineCollection(seg2[~bnd], colors="#9ca3af", linewidths=0.5))
        a.add_collection(LineCollection(seg2[bnd], colors="#111827", linewidths=1.4))
        iface = np.zeros(len(R["owner"]), bool)
        for fl, _ in R["face_zones"].values():
            iface[fl] = True
        it = iface[fid]
        a.add_collection(LineCollection(seg2[it], colors="#dc2626", linewidths=1.0))
        a.set_xlim(*lim[0]); a.set_ylim(*lim[1]); a.set_aspect("equal")
    # the rays of blade 0: in the horizontal section those at mid height, in the vertical one
    # those through y ~ 0 (the middle position), coloured by the cells crossed
    zs = sorted({r["z"] for r in rays}); zm = zs[len(zs) // 2]
    ys = sorted({r["y"] for r in rays}); ym = ys[len(ys) // 2]
    for r in rays:
        if r["blade"]:
            continue
        col = "#dc2626" if r["cells"] == 0 else "#f59e0b" if r["cells"] < TARGET_CELLS else "#2563eb"
        x0, x1 = tank.R_BLADE, math.sqrt((tank.R_TIP + gap) ** 2 - r["y"] ** 2)
        if r["z"] == zm:
            ax[0].plot([x0, x1], [r["y"], r["y"]], color=col, lw=2.2, alpha=0.6)
            ax[0].annotate(str(r["cells"]), (x1 + 0.0002, r["y"]), fontsize=8, va="center", color=col)
        if r["y"] == ym:
            ax[1].plot([x0, x1], [r["z"], r["z"]], color=col, lw=2.2, alpha=0.6)
            ax[1].annotate(str(r["cells"]), (x1 + 0.0002, r["z"]), fontsize=8, va="center", color=col)
    ax[0].set_title(f"z = {zmid:.3f} m (impeller mid-plane), blade at +x", fontsize=10)
    ax[1].set_title("y = 0 (vertical section through the blade), lower part", fontsize=10)
    for a in ax:
        a.set_xlabel("x [m]")
    ax[0].set_ylabel("y [m]"); ax[1].set_ylabel("z [m]")
    fig.suptitle(f"{title}: cells across the {gap * 1e3:g} mm tip gap along each ray "
                 "(blue >= 2, orange 1, red closed); black walls, red rotor interface", fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------- OpenFOAM
def run_openfoam(case, runner, image, np_):
    case = os.path.abspath(case)
    env = f"NP={np_} "
    if runner == "docker":
        cmd = ["docker", "run", "--rm", "-v", f"{case}:/case", "-w", "/case", "--entrypoint", "bash",
               "-e", "OMPI_MCA_rmaps_base_oversubscribe=1",
               "-e", "OMPI_ALLOW_RUN_AS_ROOT=1", "-e", "OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1"]
        if hasattr(os, "getuid"):
            cmd += ["-u", f"{os.getuid()}:{os.getgid()}", "-e", "HOME=/tmp"]
        cmd += [image, "-c", BASHRC + env + "sh ./Allrun"]
    else:
        cmd = ["bash", "-c", env + "sh ./Allrun"]
    t0 = time.time()
    p = subprocess.run(cmd, cwd=case, capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr, time.time() - t0


def read_text(p):
    try:
        with open(p, encoding="utf-8", errors="replace") as f:
            return f.read()
    except OSError:
        return ""


def checkmesh_summary(text):
    g = lambda pat, f=float: (lambda m: f(m.group(1)) if m else None)(re.search(pat, text))  # noqa: E731
    failed = [s.strip().lstrip("*") for s in text.splitlines() if s.strip().startswith("***")]
    return {"ok": bool(re.search(r"^\s*Mesh OK\.", text, re.M)), "failed": failed,
            "cells": g(r"cells:\s+(\d+)", int),
            "nonOrthoMax": g(r"Mesh non-orthogonality Max:\s*([\d.eE+-]+)"),
            "nonOrthoAvg": g(r"Mesh non-orthogonality Max:\s*[\d.eE+-]+\s+average:\s*([\d.eE+-]+)"),
            "skewMax": g(r"Max skewness = ([\d.eE+-]+)")}


def torque_history(case):
    p = os.path.join(case, "postProcessing", "torque", "0", "moment.dat")
    rows = []
    for line in read_text(p).splitlines():
        if line.startswith("#") or not line.strip():
            continue
        v = line.replace("(", " ").replace(")", " ").split()
        rows.append([float(x) for x in v])
    a = np.array(rows) if rows else np.zeros((0, 10))
    # time, total xyz, pressure xyz, viscous xyz: the torque about +z is minus Mz (the
    # liquid holds the impeller back); reported as the torque the shaft must give
    return a[:, 0], -a[:, 3], -a[:, 6], -a[:, 9]


def solver_summary(case, end_time):
    log = read_text(os.path.join(case, "log.simpleFoam"))
    it, T, Tp, Tv = torque_history(case)
    conv = re.search(r"SIMPLE solution converged in (\d+) iterations", log)
    exec_t = re.findall(r"ExecutionTime = ([\d.]+) s", log)
    n = len(T)
    res = {"iterations": int(it[-1]) if n else 0, "residualControl": bool(conv),
           "executionTime": float(exec_t[-1]) if exec_t else None,
           "torque": float(T[-1]) if n else None,
           "torquePressure": float(Tp[-1]) if n else None, "torqueViscous": float(Tv[-1]) if n else None,
           "fatal": "FOAM FATAL" in log}
    if n >= 20:
        tail = T[-max(10, n // 10):]
        res["torqueTailVariation"] = float((tail.max() - tail.min()) / abs(tail[-1]))
    else:
        res["torqueTailVariation"] = None
    res["converged"] = bool(conv) and res["torqueTailVariation"] is not None and \
        res["torqueTailVariation"] < 1e-4 and not res["fatal"]
    return res


def richardson(f1, f2, f3, r):
    """coarse f1, medium f2, fine f3, refinement ratio r -> (order, extrapolated, GCI fine)"""
    e32, e21 = f3 - f2, f2 - f1
    if e32 == 0 or e21 == 0 or e32 / e21 <= 0:
        return None, None, None
    p = math.log(abs(e21 / e32)) / math.log(r)
    if p <= 0:                      # the changes do not shrink: not in the asymptotic range
        return p, None, None
    fx = f3 + e32 / (r ** p - 1)
    gci = 1.25 * abs(e32 / f3) / (r ** p - 1)
    return p, fx, gci


def study(res):
    """Richardson for each run of three consecutive grids of STUDY with a torque:
    {"coarse,medium,fine": {order, extrapolated, gciFine}}"""
    T = [(n, res["grids"].get(n, {}).get("solver", {}).get("torque")) for n in STUDY]
    out = {}
    for k in range(len(T) - 2):
        (n1, f1), (n2, f2), (n3, f3) = T[k:k + 3]
        if f1 and f2 and f3:
            p, fx, gci = richardson(f1, f2, f3, math.sqrt(2))
            out[f"{n1},{n2},{n3}"] = {"order": p, "extrapolated": fx, "gciFine": gci}
    return out


def torque_figure(hist, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
    for name, (it, T) in hist.items():
        ax[0].plot(it, T, label=name, lw=1.2)
        if len(T) > 1:
            ax[1].semilogy(it[1:], np.abs(np.diff(T)) / np.maximum(np.abs(T[1:]), 1e-30), label=name, lw=1.0)
    ax[0].set_xlabel("iteration"); ax[0].set_ylabel("shaft torque [N m]")
    ax[0].set_title("torque on the impeller and the shaft", fontsize=10)
    ax[1].set_xlabel("iteration"); ax[1].set_ylabel("|change per iteration| / torque")
    ax[1].set_title("convergence of the torque", fontsize=10)
    for a in ax:
        a.grid(alpha=0.3); a.legend(fontsize=8)
    if any(len(T) for _, T in hist.values()):            # not when every run failed early
        lo = min(np.min(T[len(T) // 4:]) for _, T in hist.values() if len(T))
        hi = max(np.max(T[len(T) // 4:]) for _, T in hist.values() if len(T))
        pad = 0.15 * (hi - lo + 1e-9)
        ax[0].set_ylim(lo - pad, hi + pad)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------- main
def fmt(x, f="{:.4g}"):
    return "–" if x is None else f.format(x)


def summary_md(res, gap, runner):
    L = [f"# Stirred tank, tip gap {gap * 1e3:g} mm", ""]
    L.append("| grid | base cell [mm] | cells | meshing [s] | gap rays closed / < 2 cells | "
             "cells across min / median | width left min / median | checkMesh | non-orth max | skew max |")
    L.append("|---|---|---|---|---|---|---|---|---|---|")
    for name, r in res["grids"].items():
        g = r["gap"]; c = r.get("checkMesh") or {}
        cm = "–" if not c else ("OK" if c["ok"] else "failed: " + "; ".join(c["failed"])[:80])
        L.append(f"| {name} | {r['h0'] * 1e3:.2f} | {r['cells']:,} | {r['meshSeconds']:.1f} | "
                 f"{g['closed']} / {g['belowTarget']} of {g['rays']} | {g['cellsMin']} / {g['cellsMedian']:g} | "
                 f"{g['widthRatioMin']:.2f} / {g['widthRatioMedian']:.2f} | {cm} | "
                 f"{fmt(c.get('nonOrthoMax'), '{:.1f}')} | {fmt(c.get('skewMax'), '{:.2f}')} |")
    runs = {n: r["solver"] for n, r in res["grids"].items() if r.get("solver")}
    if runs:
        ref = "finer" if runs.get("finer", {}).get("torque") else "fine"
        fine = runs.get(ref, {}).get("torque")
        L += ["", f"Laminar MRF (simpleFoam, {runner}), nu = 1e-3 m2/s, omega = {OMEGA} rad/s:", "",
              f"| grid | iterations | converged | torque [N m] | pressure / viscous | change vs {ref} | solver [s] |",
              "|---|---|---|---|---|---|---|"]
        for n, s in runs.items():
            ch = "–" if not (fine and s["torque"]) else f"{100 * (s['torque'] - fine) / fine:+.2f}%"
            L.append(f"| {n} | {s['iterations']} | {'yes' if s['converged'] else 'NO'} | "
                     f"{fmt(s['torque'], '{:.5f}')} | {fmt(s['torquePressure'], '{:.4f}')} / "
                     f"{fmt(s['torqueViscous'], '{:.4f}')} | {ch} | {fmt(s['executionTime'], '{:.0f}')} |")
        for key, rr in (res.get("richardson") or {}).items():
            g = key.replace(",", " / ")
            if rr.get("extrapolated") is not None:
                L += ["", f"{g}: observed order {rr['order']:.2f}, extrapolated torque {rr['extrapolated']:.5f} N m, "
                      f"GCI of the finest {100 * rr['gciFine']:.2f}% (refinement ratio sqrt(2))."]
            elif rr.get("order") is not None:
                L += ["", f"{g}: the second change is not smaller than the first (observed order {rr['order']:.2f}): "
                      "not in the asymptotic range, no extrapolation."]
            else:
                L += ["", f"{g}: the torque does not change monotonically: no extrapolation."]
    return "\n".join(L) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=None)
    ap.add_argument("--gap", type=float, default=2.0, help="tip gap [mm] (default 2)")
    ap.add_argument("--grids", default=",".join(DEFAULT_GRIDS),
                    help=f"grids to run (default {','.join(DEFAULT_GRIDS)}; also: finer)")
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--docker", default=DEFAULT_IMAGE, metavar="IMAGE")
    g.add_argument("--native", action="store_true")
    g.add_argument("--mesh-only", action="store_true", help="mesh and gap diagnostics, no OpenFOAM")
    ap.add_argument("--np", type=int, default=4, help="processes for simpleFoam (default 4)")
    args = ap.parse_args(argv)
    out = os.path.abspath(args.out or os.path.join(HERE, "results", "stirred_tank",
                                                   time.strftime("%Y%m%d-%H%M%S")))
    if os.path.isdir(out) and os.listdir(out):
        print(f"--out {out} is not empty", file=sys.stderr)
        return 2
    os.makedirs(out, exist_ok=True)
    names = [n for n in args.grids.split(",") if n]
    bad = [n for n in names if n not in GRIDS]
    if bad:
        print(f"unknown grids {bad}; known {list(GRIDS)}", file=sys.stderr)
        return 2
    gap = args.gap * 1e-3
    from cutmesh.geometry import write_stl_ascii
    from cutmesh.mesher import run
    stl = os.path.join(out, f"tank_stator_{args.gap:g}mm.stl")
    write_stl_ascii(stl, tank.build() + tank.stator_ring(gap))
    runner = None if args.mesh_only else ("native" if args.native else "docker")
    res = {"gap_mm": args.gap, "omega": OMEGA, "nu": 1e-3, "grids": {}}
    hist, failed = {}, False
    for name in names:
        spec = GRIDS[name]
        case = os.path.join(out, name)
        md = os.path.join(out, f"meshDict_{name}.json")
        with open(md, "w", encoding="utf-8") as f:
            json.dump(mesh_dict(stl, case, gap, spec["h0"], spec.get("levels"), spec.get("autoGap")), f, indent=1)
        print(f"[{name}] meshing (base cell {spec['h0'] * 1e3:.2f} mm)", flush=True)
        t0 = time.time()
        R = run(md)
        dt = time.time() - t0
        rays = gap_rays(R, gap)
        r = {"h0": spec["h0"], "cells": int(max(R["owner"].max(), R["neighbour"].max()) + 1),
             "meshSeconds": dt, "gap": gap_summary(rays), "rays": rays}
        gap_figure(R, rays, gap, os.path.join(out, f"gap_{name}.png"), name)
        print(f"[{name}] {r['cells']:,} cells in {dt:.1f} s; gap: {r['gap']}", flush=True)
        del R
        if runner:
            src = os.path.join(EXAMPLE, "mrf")
            for item in os.listdir(src):
                s = os.path.join(src, item)
                if os.path.isdir(s):
                    shutil.copytree(s, os.path.join(case, item), dirs_exist_ok=True)
                else:
                    shutil.copy(s, os.path.join(case, item))
            print(f"[{name}] OpenFOAM: checkMesh, simpleFoam on {args.np} processes", flush=True)
            rc, log, t = run_openfoam(case, runner, args.docker, args.np)
            r["checkMesh"] = checkmesh_summary(read_text(os.path.join(case, "log.checkMesh")))
            r["solver"] = solver_summary(case, 3000)
            r["solver"]["wallSeconds"] = t
            r["solver"]["returnCode"] = rc
            it, T, _, _ = torque_history(case)
            hist[name] = (it, T)
            np.savetxt(os.path.join(out, f"torque_{name}.dat"), np.c_[it, T], header="iteration torque[N m]")
            if rc:
                failed = True
                print(log[-3000:])
            print(f"[{name}] checkMesh {'OK' if r['checkMesh']['ok'] else r['checkMesh']['failed']}; "
                  f"solver {r['solver']}", flush=True)
            for d in os.listdir(case):          # the decomposed copies are not kept
                if d.startswith("processor"):
                    shutil.rmtree(os.path.join(case, d))
        res["grids"][name] = r
    if runner:
        res["richardson"] = study(res)
    if hist:
        torque_figure(hist, os.path.join(out, "torque_history.png"))
    with open(os.path.join(out, "results.json"), "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    md_text = summary_md(res, gap, runner)
    with open(os.path.join(out, "summary.md"), "w", encoding="utf-8") as f:
        f.write(md_text)
    print(md_text)
    print(f"written: {out}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
