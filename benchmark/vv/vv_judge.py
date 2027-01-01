"""The verdicts of the V&V tests, from the saved results alone.

Nothing passes by default: a result that is missing, there twice, of another campaign or other inputs, not finite, not
converged or of a mesh without a passed quality is a failure.  The errors are computed here from the measured
values, not taken from the results.
"""
import math

import vv_cases as vc

# what has to be there, and passed, before the figures of a case count
GATES = {"sphere": ("validate", "request", "run", "record", "mesh_checks", "checkmesh", "stl_volume", "lattice"),
         "pipe": ("validate", "request", "run", "record", "mesh_checks", "checkmesh", "solver", "convergence", "sections")}
BLOCK_GATES = ("mesh_checks", "checkmesh", "solver", "convergence", "sections")      # no mesh by cutmesh
VALUES = {"sphere": ("body_volume", "stl_volume"), "pipe": ("pressure_drop",)}


def gates_of(case):
    return BLOCK_GATES if case.get("mesher") == "blockMesh" else GATES[case["kind"]]


def finite(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)


def errors_of(case, result):
    """the signed relative errors of a result"""
    v = result["values"]
    if case["kind"] == "sphere":
        exact = math.pi * vc.SPHERE_D ** 3 / 6
        return {"exact": v["body_volume"] / exact - 1, "stl": v["body_volume"] / v["stl_volume"] - 1,
                "stl_exact": v["stl_volume"] / exact - 1}
    return {"exact": v["pressure_drop"] / vc.PRESSURE_DROP - 1}


def judge_case(case, found, campaign):
    """-> {status: passed / failed, reasons, errors (None unless the values can be used)}"""
    name, why = case["name"], []
    if not found:
        return {"status": "failed", "reasons": ["no result"], "errors": None}
    if len(found) > 1:
        return {"status": "failed", "reasons": [f"{len(found)} results"], "errors": None}
    r = found[0]
    if r.get("campaign") != campaign["id"]:
        why.append(f"of another campaign ({r.get('campaign')})")
    if not campaign["inputs"].get(name) or r.get("inputs") != campaign["inputs"].get(name):
        why.append("of other inputs than the campaign's")
    if r.get("case") != case:
        why.append("of another definition of the case")
    gates = r.get("gates") or {}
    for g in gates_of(case):
        s = (gates.get(g) or {}).get("status", "not_evaluated")
        if s != "passed":
            d = (gates.get(g) or {}).get("detail")
            why.append(f"{g}: {s}" + (f" ({d})" if d else ""))
    bad = [k for k in VALUES[case["kind"]] if not finite((r.get("values") or {}).get(k))]
    if bad:
        why.append("missing or not finite: " + ", ".join(bad))
    return {"status": "failed" if why else "passed", "reasons": why, "errors": None if why else errors_of(case, r)}


def _target(name, kind, measured, limit, missing):
    """a target of the finest mesh; with cases missing or failed it is failed, never passed on the rest"""
    if missing:
        return {"name": name, "kind": kind, "status": "failed", "limit": limit, "measured": None,
                "reason": "no usable result: " + ", ".join(missing)}
    ok = measured <= limit
    return {"name": name, "kind": kind, "status": "passed" if ok else "failed", "limit": limit, "measured": measured,
            "reason": None if ok else f"{measured:.3e} over {limit:g}"}


def observed_order(coarse, middle, fine):
    """the order of three values on meshes of ratio 2, None if their differences change sign or do not shrink"""
    d1, d2 = middle - coarse, fine - middle
    if d1 == 0 or d2 == 0 or d1 * d2 < 0 or abs(d2) >= abs(d1):
        return None
    return math.log2(d1 / d2)


def series(ns, errors):
    """the convergence of the signed errors of one shift or angle, coarse to fine: monotonic?, the orders, and
    the GCI of the finest mesh only where the three orders agree with the formal one (the asymptotic range)"""
    a = vc.CRITERIA["asymptotic"]
    e1, e2, e3 = errors
    p = observed_order(e1, e2, e3)
    steps = [math.log2(abs(x / y)) if x and y else None for x, y in ((e1, e2), (e2, e3))]
    out = {"n": list(ns), "errors": list(errors), "monotonic": p is not None, "order": p, "order_from_exact": steps}
    # errors that change sign pass through the exact value by chance: their sizes give no order
    near = (e1 > 0) == (e2 > 0) == (e3 > 0) and all(q is not None and abs(q - a["formal_order"]) <= a["within"] for q in [p, *steps])
    out["asymptotic"] = near
    out["gci_fine"] = 1.25 * abs((e3 - e2) / (1 + e3)) / (2 ** p - 1) if near else None
    return out


def judge(cases, results, campaign):
    """the verdict of a campaign.  cases: the definitions it has to hold; results: every result found"""
    names = {c["name"] for c in cases}
    verdicts = {c["name"]: judge_case(c, [r for r in results if r.get("name") == c["name"]], campaign) for c in cases}
    strange = sorted({str(r.get("name")) for r in results} - names)
    targets, trends, spreads = [], [], []
    for kind, key in (("sphere", "shift"), ("pipe", "angle")):
        full = [c for c in vc.SETS["full"] if c["kind"] == kind]
        have = {(c["n"], c[key]): verdicts[c["name"]]["errors"] for c in cases
                if c["kind"] == kind and c in vc.SETS["full"]}
        if not have:
            continue
        crit = vc.CRITERIA[kind]
        ns, ks = sorted({c["n"] for c in full}), sorted({c[key] for c in full})
        limit = crit["volume_error" if kind == "sphere" else "pressure_error"]
        refs = ("exact", "stl") if kind == "sphere" else ("exact",)
        for n in ns:
            es = [have.get((n, k)) for k in ks]
            if all(es):
                v = [e["exact"] for e in es]
                spreads.append({"kind": kind, "n": n, "min": min(v), "max": max(v), "spread": max(v) - min(v)})
        top = ns[-1]
        label = {"exact": "error", "stl": "error against the STL"}
        if not all((n, k) in have for n in ns for k in ks):           # a part of the cases: nothing is said of the targets
            for t in [label[r] for r in refs] + ["spread", "improvement"]:
                targets.append({"name": f"{kind}: {t}", "kind": kind, "status": "not_evaluated", "limit": None, "measured": None,
                                "reason": "not all the cases are in this set"})
            continue
        ids = {(c["n"], c[key]): c["name"] for c in full}
        gone = [ids[top, k] for k in ks if have[top, k] is None]
        for ref in refs:
            worst = None if gone else max(abs(have[top, k][ref]) for k in ks)
            targets.append(_target(f"{kind}: {label[ref]}", kind, worst, limit, gone))
        v = None if gone else [have[top, k]["exact"] for k in ks]
        targets.append(_target(f"{kind}: spread", kind, None if gone else max(v) - min(v), crit["spread"], gone))
        gone = [ids[n, k] for n in (ns[0], top) for k in ks if have[n, k] is None]
        t = {"name": f"{kind}: improvement", "kind": kind, "limit": None, "measured": None, "reason": None}
        if gone:
            t.update(status="failed", reason="no usable result: " + ", ".join(gone))
        else:
            first, last = (max(abs(have[n, k]["exact"]) for k in ks) for n in (ns[0], top))
            needed = first > limit
            t.update(status="passed" if not needed or last < first else "failed", limit=first, measured=last,
                     reason=None if needed else "not needed: the coarsest mesh is within the target")
            if t["status"] == "failed":
                t["reason"] = "the finest mesh is no better than the coarsest"
        targets.append(t)
        for k in ks:
            if all(have[n, k] for n in ns):
                trends.append(dict(series(ns, [have[n, k]["exact"] for n in ns]), kind=kind, **{key: k}))
    cases_ok = bool(cases) and not strange and all(v["status"] == "passed" for v in verdicts.values())
    states = [t["status"] for t in targets]
    status = ("failed" if not cases_ok or "failed" in states
              else "not_evaluated" if not states or "not_evaluated" in states else "passed")
    return {"verification_status": status, "cases_status": "passed" if cases_ok else "failed",
            # agreement with an exact solution says nothing of an experiment
            "validation_status": "not_evaluated", "validation_reason": "no comparison with measurements was made",
            "cases": verdicts, "unexpected_results": strange, "targets": targets, "spreads": spreads, "series": trends}


def exit_code(verdict):
    """0: passed, or a part of the cases whose every case passed; 2 otherwise"""
    return 0 if verdict["cases_status"] == "passed" and verdict["verification_status"] != "failed" else 2
