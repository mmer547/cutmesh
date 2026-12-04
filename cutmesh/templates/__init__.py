"""meshDict templates shipped with cutmesh (`cutmesh templates`, `cutmesh init --template NAME`).

Each template is a working meshDict with three comment keys: "//template" (what it is
for), "//files" (the STL files it reads and their solids) and "//edit" (what to change).
The order of NAMES is the order of the listing."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
NAMES = ["internal_flow", "boundary_layers", "external_flow", "mrf", "ami", "cylindrical_base", "regions_cht"]


def path(name):
    if name not in NAMES:
        raise KeyError(name)
    return os.path.join(HERE, name + ".json")


def text(name):
    with open(path(name), encoding="utf-8") as f:
        return f.read()


def load(name):
    return json.loads(text(name))


def info(name):
    """{name, summary, files, edit}: the comment keys of the template"""
    md = load(name)
    summary = md["//template"].split(":", 1)[1].strip()
    return {"name": name, "summary": summary, "files": md["//files"], "edit": md["//edit"]}


def all_info():
    return [info(n) for n in NAMES]
