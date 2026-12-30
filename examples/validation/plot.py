"""Draw the finished cases of make_case.py: sections coloured by the solution, and curves against the
reference values of check_case.py.

    python plot.py DIR [DIR ...] [--out docs/images]     # validation_<name>.png (rotor: give the MRF and the AMI case)

A section shows the cells as they are cut by the plane, each in the colour of its value: nothing is
interpolated.  Everything drawn comes from the runs of these cases and from check_case.py.
"""
import argparse
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                               # noqa: E402
import numpy as np                                            # noqa: E402
from matplotlib.collections import PolyCollection             # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)

import check_case as ck                                       # noqa: E402
from cutmesh.readfoam import read_mesh                        # noqa: E402
from cutmesh.viz import slice_segments                        # noqa: E402

BLUE, ORANGE, GREEN = "#2a78d6", "#eb6834", "#1baf7a"         # (calculated)
INK, SOFT = "#1d2330", "#6b7586"                              # (exact or reference, notes)
plt.rcParams.update({"font.size": 10, "axes.edgecolor": SOFT, "axes.labelcolor": INK, "text.color": INK,
                     "axes.titlesize": 10.5, "axes.spines.top": False, "axes.spines.right": False,
                     "xtick.color": INK, "ytick.color": INK, "legend.frameon": False})


def section(m, axis, value, window=None):
    """the cells cut by the plane: (their numbers, their polygons in the other two axes)"""
    seg, fid = slice_segments(m["points"], m["faces"], axis, value)
    keep = [i for i in range(3) if i != axis]
    seg = seg[:, :, keep]
    if window is not None:
        # (a margin: the cells at the edge of the window as a whole)
        (x0, x1), (y0, y1) = [(a - 0.1 * (b - a), b + 0.1 * (b - a)) for a, b in window]
        c = seg.mean(1)
        s = (c[:, 0] > x0) & (c[:, 0] < x1) & (c[:, 1] > y0) & (c[:, 1] < y1)
        seg, fid = seg[s], fid[s]
    own, nei = np.asarray(m["owner"]), np.asarray(m["neighbour"])
    inner = fid < len(nei)
    cell = np.r_[own[fid], nei[fid[inner]]]
    pts = np.concatenate([seg, seg[inner]])
    order = np.argsort(cell, kind="stable")
    cell, pts = cell[order], pts[order]
    cells, start = np.unique(cell, return_index=True)
    out, polys = [], []
    for c, p in zip(cells, np.split(pts, start[1:])):
        p = p.reshape(-1, 2)
        if len(p) < 6:                                        # (part of a cell beyond the margin)
            continue
        d = p - p.mean(0)
        polys.append(p[np.argsort(np.arctan2(d[:, 1], d[:, 0]))])
        out.append(c)
    return np.array(out), polys


def draw(ax, m, axis, value, data, cmap="viridis", limits=None, window=None, lines=0.15, label=None, shrink=1.0):
    """a section coloured by the values data of the cells"""
    cells, polys = section(m, axis, value, window)
    v = data[cells]
    lo, hi = limits or (v.min(), v.max())
    pc = PolyCollection(polys, array=v, cmap=cmap, edgecolors="#ffffff" if lines else "face", linewidths=lines or 0.1)
    pc.set_clim(lo, hi)
    ax.add_collection(pc)
    ax.set_aspect("equal")
    ax.autoscale()
    if window:
        ax.set_xlim(window[0])
        ax.set_ylim(window[1])
    names = ["xyz"[i] for i in range(3) if i != axis]
    ax.set_xlabel(names[0] + " [m]")
    ax.set_ylabel(names[1] + " [m]")
    if label:
        extend = {(False, False): "neither", (True, False): "min", (False, True): "max", (True, True): "both"}[
            bool(v.min() < lo - 1e-9 * (hi - lo)), bool(v.max() > hi + 1e-9 * (hi - lo))]
        ax.figure.colorbar(pc, ax=ax, label=label, shrink=shrink, extend=extend, pad=0.02)
    return pc


def speed(d):
    return np.linalg.norm(ck.internal(d, "U"), axis=1)


def thin_wall(dirs):
    d = dirs[0]
    m, u = read_mesh(d), ck.internal(d, "U")
    a, b = np.radians(17), np.radians(10)
    along = u @ np.array([np.cos(b) * np.cos(a), np.sin(a), -np.sin(b) * np.cos(a)])
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.6), width_ratios=(1.35, 1), layout="constrained")
    top = float(np.abs(along).max())
    draw(ax[0], m, 2, 0.4, along, "RdBu_r", (-top, top), lines=0, label="speed along the ducts [m/s]")
    ax[0].set_title("Section z = 0.4 m: two ducts, opposite flows")
    draw(ax[1], m, 2, 0.4, along, "RdBu_r", (-top, top), window=((0.35, 0.75), (1.0, 1.4)), lines=0.4)
    ax[1].set_title("Cells at the wall between them (0.02 m thick)")
    return fig


def layers(dirs):
    d = dirs[0]
    m, t, c = read_mesh(d), ck.internal(d, "T"), ck.internal(d, "C")
    r = np.hypot(c[:, 0], c[:, 1])
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.6), layout="constrained")
    draw(ax[0], m, 2, 0.5, t, limits=(0, 1), lines=0, label="temperature [K]")
    ax[0].add_patch(plt.Circle((0, 0), 2, fill=False, color="#ffffff", lw=1.2, ls="--"))
    ax[0].set_title("Section z = 0.5 m (dashed: the interface)")
    s = np.linspace(1, 3, 400)
    k = np.digitize(r, np.linspace(1, 3, 25))
    ax[1].plot([r[k == i].mean() for i in range(1, 25)], [t[k == i].mean() for i in range(1, 25)], "o", ms=6, color=BLUE,
               label="calculated (means of 24 rings)", zorder=3)
    ax[1].plot(s, ck.layer_temperature(s), color=INK, lw=1.5, label="exact")
    ax[1].axvline(2, color=SOFT, lw=0.8, ls="--")
    ax[1].set(xlabel="radius [m]", ylabel="temperature [K]", title="Temperature over the radius", xlim=(1, 3), ylim=(0, 1.02))
    ax[1].legend()
    return fig


def rotor(dirs):
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.6), layout="constrained")
    d = dirs[0]
    m = read_mesh(d)
    draw(ax[0], m, 2, 0.25, speed(d), limits=(0, 1), lines=0.25, label="speed [m/s]")
    ax[0].add_patch(plt.Circle((0, 0), 1.5, fill=False, color="#ffffff", lw=1.2, ls="--"))
    ax[0].set_title("Section z = 0.25 m, MRF (dashed: the rotating zone)")
    for x, colour, mark in zip(dirs, (BLUE, ORANGE), ("o", "s")):
        c, u = ck.internal(x, "C"), ck.internal(x, "U")
        r = np.hypot(c[:, 0], c[:, 1])
        v = (u[:, 1] * c[:, 0] - u[:, 0] * c[:, 1]) / r
        edges = np.linspace(1, 2, 17)
        k = np.digitize(r, edges) - 1
        ok = [i for i in range(16) if (k == i).any()]
        ax[1].plot([r[k == i].mean() for i in ok], [v[k == i].mean() for i in ok], mark, ms=6 if mark == "o" else 9, color=colour,
                   mfc=colour if mark == "o" else "none", label="AMI" if "ami" in ck.case_name(x) else "MRF", zorder=3)
    s = np.linspace(1, 2, 200)
    ax[1].plot(s, ck.couette_speed(s), color=INK, lw=1.5, label="exact", zorder=2)
    ax[1].axvline(1.5, color=SOFT, lw=0.8, ls="--")
    ax[1].set(xlabel="radius [m]", ylabel="circumferential speed [m/s]", xlim=(1, 2), ylim=(0, 1.02),
              title="Speed over the radius (means of 16 rings)")
    ax[1].legend()
    return fig


def sphere(dirs):
    d = dirs[0]
    m, u = read_mesh(d), speed(d)
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.0), width_ratios=(1.5, 1), layout="constrained")
    draw(ax[0], m, 1, 0.003, u, limits=(0, 1.1), window=((-1.5, 4.5), (-1.6, 1.6)), lines=0.1, label="speed [m/s]", shrink=0.8)
    ax[0].set_title("Section through the sphere, Re = 100")
    draw(ax[1], m, 1, 0.003, u, limits=(0, 1.1), window=((0.1, 0.75), (0.1, 0.65)), lines=0.4)
    ax[1].set_title("Cells and layers at the sphere")
    return fig


def cylinder_3d(dirs):
    d = dirs[0]
    m, u = read_mesh(d), speed(d)
    fig, ax = plt.subplots(2, 1, figsize=(11, 5.4), height_ratios=(1, 1.25), layout="constrained")
    top = float(u.max())
    draw(ax[0], m, 2, 0.2051, u, limits=(0, top), lines=0, label="speed [m/s]")
    ax[0].set_title("Middle of the channel (z = 0.205 m), Re = 20")
    draw(ax[1], m, 2, 0.2051, u, limits=(0, top), window=((0.38, 0.8), (0.11, 0.29)), lines=0.25)
    ax[1].set_title("Cells and layers at the cylinder")
    return fig


def plate(dirs):
    fig, ax = plt.subplots(figsize=(8, 4.6), layout="constrained")
    for d, colour, style in zip(dirs, (BLUE, ORANGE), ("-", "--")):
        x, cf = ck.skin_friction(d)
        ax.plot(x, cf, style, color=colour, lw=2, label=f"calculated, wall cells {'10' if 'coarse' in ck.case_name(d) else '5'} mm")
    ax.plot([0.970084], [0.00270562], "D", color=INK, ms=7, zorder=4)
    ax.annotate("reference at x = 0.97 m\n(CFL3D, NASA TMR)", (0.970084, 0.00270562), xytext=(-8, 26), textcoords="offset points",
                ha="right", color=INK, arrowprops={"arrowstyle": "-", "color": SOFT, "lw": 0.8})
    ax.set(xlabel="distance from the leading edge [m]", ylabel="skin friction coefficient", xlim=(0, 2), ylim=(0.002, 0.006),
           title="Turbulent flat plate, Re = 5 million per metre, Spalart-Allmaras")
    ax.grid(axis="y", color="#e4e7ec", lw=0.8)
    ax.legend()
    return fig


def airfoil(dirs):
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.4), width_ratios=(1.35, 1), layout="constrained")
    d = next((x for x in dirs if ck.case_name(x) == "airfoil_10"), dirs[0])
    m = read_mesh(d)
    draw(ax[0], m, 2, 0.0127, speed(d), limits=(0, 1.8), window=((-0.15, 1.15), (-0.35, 0.35)), lines=0, label="speed / free stream",
         shrink=0.8)
    ax[0].set_title(f"NACA 0012 at {ck.case_name(d).split('_')[1]} degrees, Re = 6 million")
    for x, colour, style in zip(sorted(dirs, key=ck.case_name, reverse=True), (BLUE, ORANGE), ("-", "--")):
        c, s, own = ck.patch_faces(x, "wing")
        cp = 2 * ck.internal(x, "p")[own]
        for up in (True, False):
            k = (s[:, 1] < 0) == up                           # (the areas point out of the fluid, into the wing)
            b = np.round(c[k, 0] * 400) / 400
            xs = np.unique(b)
            ax[1].plot(xs, [cp[k][b == v].mean() for v in xs], style, color=colour, lw=1.6,
                       label=f"{ck.case_name(x).split('_')[1]} degrees" if up else None)
    ax[1].invert_yaxis()
    ax[1].set(xlabel="distance along the chord [m]", ylabel="pressure coefficient (axis upside down)",
              title="Pressure on the wing (calculated)", xlim=(0, 1))
    ax[1].grid(axis="y", color="#e4e7ec", lw=0.8)
    ax[1].legend()
    return fig


def order(dirs):
    """the errors of the families of meshes against the cells across"""
    names = {"diffusion_uniform": ("diffusion, uniform", BLUE, "o", "-"), "diffusion_levels": ("diffusion, two levels", BLUE, "s", "-"),
             "diffusion_layers": ("diffusion, layers", BLUE, "^", "-"), "laminar_pipe_uniform": ("laminar pipe, uniform", GREEN, "o", "-"),
             "laminar_pipe_layers": ("laminar pipe, layers", GREEN, "^", "-"), "diffusion_varying": ("diffusion, varying wall value", ORANGE, "o", "-"),
             "diffusion_block": ("the same, blockMesh block", ORANGE, "D", ":")}
    fig, ax = plt.subplots(figsize=(8.6, 5), layout="constrained")
    o = ck.orders(dirs)
    for k, (label, colour, mark, line) in names.items():
        if k in o:
            e = next(v for q, v in o[k]["errors"].items() if q.endswith("rms"))
            ax.loglog(o[k]["cells_across"], e, line, marker=mark, color=colour, lw=1.6, ms=7, mfc="white" if mark != "o" else colour, label=label)
    n = np.array([8.0, 64.0])
    for p, c, where in ((1, 0.09, "order 1"), (2, 0.09, "order 2")):
        ax.loglog(n, c * (8 / n) ** p, "--", color=SOFT, lw=1)
        ax.annotate(where, (n[1], c * (8 / n[1]) ** p), xytext=(6, -3), textcoords="offset points", color=SOFT)
    ax.set_xticks([8, 16, 32, 64], ["8", "16", "32", "64"])
    ax.minorticks_off()
    ax.set(xlabel="cells across the diameter", ylabel="error, rms (of the range, or of the mean speed)", title="Errors on finer meshes", xlim=(7, 90))
    ax.grid(color="#e4e7ec", lw=0.8)
    ax.legend(loc="lower left", fontsize=9)
    return fig


def annulus(dirs):
    d = next((x for x in dirs if ck.case_name(x) == "annulus_6"), dirs[0])
    m, w = read_mesh(d), ck.internal(d, "T")
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.6), layout="constrained")
    draw(ax[0], m, 2, 0.0031, w, lines=0, label="speed (source and viscosity 1)")
    ax[0].set_title("Section of the eccentric annulus")
    window = ((0.93, 1.005), (-0.035, 0.035))
    draw(ax[1], m, 2, 0.0031, w, limits=(0, 5.5e-5), window=window, lines=0.5, label="speed")
    ax[1].set_title("Cells in the narrowest gap (0.02 wide)")
    return fig


def turbulent_pipe(dirs):
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.6), width_ratios=(1, 1.15), layout="constrained")
    d = next((x for x in dirs if ck.case_name(x) == "turbulent_pipe_kOmegaSST_2"), dirs[0])
    draw(ax[0], read_mesh(d), 0, 0.51, speed(d), lines=0.3, label="speed / mean speed")
    ax[0].set_title("Section of the pipe, Re = 100,000")
    f = ck.smooth_pipe_friction(1e5)
    ax[1].axhspan(0.95 * f, 1.05 * f, color="#eef1f5", lw=0)
    ax[1].axhline(f, color=INK, lw=1.5, label="Prandtl's law")
    for model, label, colour, mark in (("kOmegaSST", "k-omega SST", BLUE, "o"), ("kEpsilon", "k-epsilon", ORANGE, "s")):
        for shape, line, fill, by in (("pipe", "-", colour, "cutmesh"), ("wedge", ":", "white", "blockMesh wedge")):
            r = sorted((q[1][1], q[0][1]) for q in (ck.turbulent_pipe(x) for x in dirs if f"{shape}_{model}" in ck.case_name(x)))
            if r:
                ax[1].plot(*zip(*r), line, marker=mark, color=colour, mfc=fill, lw=1.6, ms=8, label=f"{label}, {by}")
    ax[1].set(xlabel="mean y+ of the wall", ylabel="friction factor", ylim=(0.0163, 0.0200), title="Friction factor (band: 5% about Prandtl's law)")
    ax[1].legend(fontsize=9)
    return fig


FIGURES = {"order": order, "annulus": annulus, "turbulent": turbulent_pipe, "thin_wall": thin_wall, "layers": layers, "rotor": rotor, "sphere": sphere, "cylinder_3d": cylinder_3d,
           "plate": plate, "airfoil": airfoil}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("dirs", nargs="+", metavar="DIR")
    ap.add_argument("--out", default=".")
    a = ap.parse_args()
    groups = {}
    for d in a.dirs:
        n = ck.case_name(d)
        k = "order" if n.startswith(("diffusion", "laminar_pipe")) else next(k for k in FIGURES if n.startswith(k))
        groups.setdefault(k, []).append(d)
    for k, dirs in groups.items():
        fig = FIGURES[k](dirs)
        p = os.path.join(a.out, f"validation_{k}.png")
        fig.savefig(p, dpi=130, facecolor="white", pil_kwargs={"optimize": True})
        plt.close(fig)
        print(f"{p}: {os.path.getsize(p) // 1024} KB")
    return 0


if __name__ == "__main__":
    sys.exit(main())
