"""The files for people and other programs: results.json, results.csv, summary.md, errors.png, and comparisons of them."""
import csv
import json
import os

import vv_cases as vc

COLUMNS = ("name", "kind", "n", "shift", "angle", "status", "error", "error_stl", "stl_error", "area_error", "radius_rms",
           "radius_max", "h", "origin_x", "origin_y", "origin_z", "phase", "pressure_drop", "iterations", "flow_imbalance",
           "area_A", "area_B", "flow_A", "flow_B", "speed_rms_A", "speed_rms_B", "cells", "max_non_orthogonality", "max_skewness", "warnings",
           "mesh_seconds", "solver_seconds", "seconds", "mesh_peak_GB", "solver_peak_GB", "run_id", "reasons")


def row(r, verdict):
    """one line of results.csv"""
    v, c, e = r.get("values") or {}, r["case"], verdict["errors"] or {}
    s, t, m = v.get("sections") or {}, r.get("seconds") or {}, r.get("peak_GB") or {}
    at = v.get("lattice") or {}
    o = at.get("origin") or [None] * 3
    conv = v.get("convergence") or {}
    return {"name": r["name"], "kind": c["kind"], "n": c["n"], "shift": c.get("shift"), "angle": c.get("angle"),
            "status": verdict["status"], "error": e.get("exact"), "error_stl": e.get("stl"), "stl_error": e.get("stl_exact"),
            "area_error": v.get("area_error"), "radius_rms": v.get("radius_rms"), "radius_max": v.get("radius_max"),
            "h": at.get("h") or v.get("h"), "origin_x": o[0], "origin_y": o[1], "origin_z": o[2], "phase": at.get("phase"),
            "pressure_drop": v.get("pressure_drop"), "iterations": conv.get("iterations"),
            "flow_imbalance": (conv.get("figures") or {}).get("flow_imbalance"),
            **{f"{a}_{k}": (s.get(k) or {}).get(b) for a, b in (("area", "area"), ("flow", "flow"), ("speed_rms", "speed_rms_error"))
               for k in "AB"},
            "cells": v.get("cells"), "max_non_orthogonality": v.get("max_non_orthogonality"), "max_skewness": v.get("max_skewness"),
            "warnings": " ".join(r.get("warnings") or []), "mesh_seconds": t.get("mesh"), "solver_seconds": t.get("solver"),
            "seconds": t.get("total"), "mesh_peak_GB": m.get("mesh"), "solver_peak_GB": m.get("solver"), "run_id": r.get("run_id"),
            "reasons": "; ".join(verdict["reasons"])}


def percent(x, digits=4):
    return "–" if x is None else f"{100 * x:+.{digits}f} %"


def num(x, spec="g"):
    return "–" if x is None else format(x, spec)


def summary(doc):
    v, env = doc["verdict"], doc["campaign"]["environment"]
    rows = doc["rows"]
    md = ["# V&V tests", "",
          f"**verification_status: {v['verification_status']}** (cases: {v['cases_status']}) · "
          f"validation_status: {v['validation_status']} ({v['validation_reason']})", "",
          f"Set `{doc['campaign']['set']}`, campaign `{doc['campaign']['id']}`, cutmesh {env['cutmesh']}, commit `{env['git_sha']}`"
          f"{' with local changes' if env['git_dirty'] else ''}, OpenFOAM {env['openfoam'].get('version') or '–'}, "
          f"{env['cpus']} CPUs.", ""]
    if v["unexpected_results"]:
        md += ["Results that do not belong here: " + ", ".join(v["unexpected_results"]), ""]
    md += ["## Targets", "", "| target | measured | limit | status | reason |", "|---|---:|---:|---|---|"]
    for t in v["targets"]:
        md.append(f"| {t['name']} | {num(t['measured'] and 100 * t['measured'], '.4f')} % | {num(t['limit'] and 100 * t['limit'], '.4g')} % "
                  f"| {t['status']} | {t['reason'] or ''} |".replace("– %", "–"))
    if v["spreads"]:
        md += ["", "## Range of the signed error at each resolution", "", "| | D/h | smallest | largest | spread |", "|---|---:|---:|---:|---:|"]
        md += [f"| {s['kind']} | {s['n']} | {percent(s['min'])} | {percent(s['max'])} | {100 * s['spread']:.4f} % |" for s in v["spreads"]]
    for kind, title, key in (("sphere", "Sphere: volume of the body", "shift"), ("pipe", "Pipe: pressure drop over 10 D", "angle")):
        rs = [r for r in rows if r["kind"] == kind]
        if not rs:
            continue
        md += ["", f"## {title}", ""]
        if kind == "sphere":
            md += ["| case | status | error | against the STL | area | radius RMS | radius max | cells | s | GB |", "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
            md += [f"| {r['name']} | {r['status']} | {percent(r['error'])} | {percent(r['error_stl'])} | {percent(r['area_error'])} | "
                   f"{percent(r['radius_rms'])} | {percent(r['radius_max'])} | {num(r['cells'])} | {num(r['seconds'], '.0f')} | {num(r['mesh_peak_GB'], '.2f')} |"
                   for r in rs]
        else:
            md += ["| case | status | Δp [Pa] | error | iterations | speed RMS (5 D, 15 D) | cells | mesh s | solver s | GB (mesh, solver) |",
                   "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
            md += [f"| {r['name']} | {r['status']} | {num(r['pressure_drop'], '.6f')} | {percent(r['error'])} | {num(r['iterations'])} | "
                   f"{percent(r['speed_rms_A'], 2)}, {percent(r['speed_rms_B'], 2)} | {num(r['cells'])} | {num(r['mesh_seconds'], '.0f')} | "
                   f"{num(r['solver_seconds'], '.0f')} | {num(r['mesh_peak_GB'], '.2f')}, {num(r['solver_peak_GB'], '.2f')} |" for r in rs]
    bad = [(n, c["reasons"]) for n, c in v["cases"].items() if c["status"] != "passed"]
    if bad:
        md += ["", "## Cases that cannot be used", ""] + [f"- {n}: {'; '.join(w)}" for n, w in bad]
    if v["series"]:
        md += ["", "## Convergence", "", "The GCI is given for reference, only where the observed orders are within "
               f"{vc.CRITERIA['asymptotic']['within']} of {vc.CRITERIA['asymptotic']['formal_order']}; it decides nothing.", "",
               "| series | errors, coarse to fine | monotonic | order | order from the exact value | GCI of the finest |", "|---|---|---|---:|---:|---:|"]
        for s in v["series"]:
            at = f"δ/h = {s['shift']}" if s["kind"] == "sphere" else f"{s['angle']}°"
            md.append(f"| {s['kind']} {at} | {', '.join(percent(e) for e in s['errors'])} | {'yes' if s['monotonic'] else '**no**'} | "
                      f"{num(s['order'], '.2f')} | {', '.join(num(q, '.2f') for q in s['order_from_exact'])} | "
                      f"{num(s['gci_fine'] and 100 * s['gci_fine'], '.4f')}{' %' if s['gci_fine'] else ''} |")
    return "\n".join(md) + "\n"


SERIES = ("#257de0", "#f47230", "#00b894", "#f2a600")
INK, MUTED, AXIS = "#191919", "#666666", "#c2c2c2"


def plot(rows, path):
    """the size of the error at every resolution (filled: positive, open: negative), and the target of the finest mesh"""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter, NullLocator
    panels = [(k, t, key, lab, vc.CRITERIA[k][lim]) for k, t, key, lab, lim in (
        ("sphere", "Sphere: volume", "shift", "δ/h = {}", "volume_error"), ("pipe", "Pipe: pressure drop", "angle", "{}°", "pressure_error"))
        if any(r["kind"] == k and r["error"] for r in rows)]
    if not panels:
        return False
    fig, axes = plt.subplots(1, len(panels), figsize=(5.2 * len(panels), 4.2), squeeze=False, facecolor="white")
    for ax, (kind, title, key, label, limit) in zip(axes[0], panels):
        rs = [r for r in rows if r["kind"] == kind and r["error"]]
        ns = sorted({r["n"] for r in rs})
        marks = "osD^"
        for i, k in enumerate(sorted({c[key] for c in vc.SETS["full"] if c["kind"] == kind})):
            pts = sorted((r["n"], r["error"]) for r in rs if r[key] == k and r["name"] in vc.ALL)
            if not pts:
                continue
            x, y = [p[0] for p in pts], [100 * abs(p[1]) for p in pts]
            ax.plot(x, y, color=SERIES[i], lw=2, label=label.format(k), marker=marks[i], ms=8, mec="white", mew=1.2, zorder=3)
            neg = [(a, b) for a, b, p in zip(x, y, pts) if p[1] < 0]
            ax.plot([p[0] for p in neg], [p[1] for p in neg], ls="", marker=marks[i], ms=7, mfc="white", mec=SERIES[i], mew=2, zorder=4)
        ax.axhline(100 * limit, color=MUTED, lw=1, ls=(0, (4, 3)), zorder=1)
        ax.annotate(f"target at the finest mesh: {100 * limit:g} %", (0.02, 100 * limit), xycoords=("axes fraction", "data"),
                    xytext=(0, 4), textcoords="offset points", color=MUTED, fontsize=8)
        ax.set_xscale("log", base=2)
        ax.set_yscale("log")
        ax.set_xticks(ns, [str(n) for n in ns])
        ax.xaxis.set_minor_locator(NullLocator())
        ax.set_xlim(ns[0] / 1.25, ns[-1] * 1.25)
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g} %"))
        ax.set_title(title, loc="left", color=INK, fontsize=11)
        ax.set_xlabel("D/h", color=INK)
        ax.grid(True, axis="y", color="#ececec", lw=0.8)
        ax.set_axisbelow(True)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        for s in ("left", "bottom"):
            ax.spines[s].set_color(AXIS)
        ax.tick_params(colors=MUTED, which="both")
        ax.legend(frameon=False, fontsize=9, labelcolor=INK)
    axes[0][0].set_ylabel("size of the relative error (open marks: negative)", color=INK)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)
    return True


def write(out, campaign, results, verdict):
    """results.json, results.csv, summary.md and errors.png in the folder out -> the document"""
    by = {r["name"]: r for r in results}
    rows = [row(by[n], v) for n, v in verdict["cases"].items() if n in by]
    doc = {"schema": "cutmesh-vv-1", "campaign": campaign, "criteria": vc.CRITERIA, "verdict": verdict, "rows": rows,
           "results": results}
    with open(os.path.join(out, "results.json"), "w", encoding="utf-8") as f:
        json.dump(doc, f, indent=1, ensure_ascii=False)
        f.write("\n")
    with open(os.path.join(out, "results.csv"), "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, COLUMNS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    pic = plot(rows, os.path.join(out, "errors.png"))
    with open(os.path.join(out, "summary.md"), "w", encoding="utf-8") as f:
        f.write(summary(doc) + ("\n![errors](errors.png)\n" if pic else ""))
    return doc


def load(path):
    with open(os.path.join(path, "results.json") if os.path.isdir(path) else path, encoding="utf-8") as f:
        return json.load(f)


def compare(docs, labels):
    """a table of the errors and costs of several campaigns, with the change from the first to the last"""
    head = "| case | " + " | ".join(labels) + " | change of the error | cells | seconds |"
    md = [head, "|---" * (len(labels) + 4) + "|"]
    tables = [{r["name"]: r for r in d["rows"]} for d in docs]
    for n in [n for n in vc.ALL if any(n in t for t in tables)]:
        rs = [t.get(n) for t in tables]
        es = [r and r["error"] for r in rs]
        a, b = es[0], es[-1]
        pair = [" → ".join(num(r and r[k], ".0f") if r else "–" for r in (rs[0], rs[-1])) for k in ("cells", "seconds")]
        md.append(f"| {n} | " + " | ".join(percent(e) for e in es)
                  + f" | {percent(b - a) if a is not None and b is not None else '–'} | {pair[0]} | {pair[1]} |")
    return "\n".join(md) + "\n"


def repeatability(docs):
    """the largest differences of each case between runs of the same version -> (rows, markdown)"""
    md = ["| case | runs | verdicts | same mesh | range of the error | iterations | seconds | peak GB |", "|---|---:|---|---|---:|---|---|---:|"]
    out = []
    for n in docs[0]["verdict"]["cases"]:
        rs = [r for d in docs for r in d["rows"] if r["name"] == n]
        es = [r["error"] for r in rs if r["error"] is not None]
        mesh = {x.get("mesh_sha256") for d in docs for x in d["results"] if x["name"] == n}
        sec = [r["seconds"] for r in rs if r["seconds"] is not None]
        gb = [r[k] for r in rs for k in ("mesh_peak_GB", "solver_peak_GB") if r[k] is not None]
        o = {"name": n, "runs": len(rs), "statuses": [r["status"] for r in rs], "same_mesh": len(mesh) == 1 and None not in mesh,
             "error_range": max(es) - min(es) if len(es) == len(docs) else None, "iterations": [r["iterations"] for r in rs],
             "seconds": [min(sec), max(sec)] if sec else None, "peak_GB": max(gb) if gb else None}
        out.append(o)
        md.append(f"| {n} | {o['runs']} | {', '.join(sorted(set(o['statuses'])))} | {'yes' if o['same_mesh'] else '**no**'} | "
                  f"{num(o['error_range'], '.1e')} | {', '.join(sorted({num(i) for i in o['iterations']}))} | "
                  f"{'–'.join(f'{s:.0f}' for s in o['seconds']) if sec else '–'} | {num(o['peak_GB'], '.2f')} |")
    total = [sum(r["seconds"] or 0 for r in d["rows"]) for d in docs]
    md += ["", "All cases: " + ", ".join(f"{t / 60:.1f} min" for t in total) + "."]
    return out, "\n".join(md) + "\n"
