"""v2.0.0: the meshDict templates (cutmesh templates, cutmesh init): each one validates and
meshes as written, on a small geometry with the files and solids it names."""
import io
import json
import os
import sys
import tempfile
import time
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from cutmesh import templates                                 # noqa: E402
from cutmesh.__main__ import main as cli                      # noqa: E402
from cutmesh.geometry import write_stl_ascii                  # noqa: E402

try:
    import manifold3d  # noqa: F401
    HAVE_MANIFOLD = True
except ImportError:                                           # pragma: no cover
    HAVE_MANIFOLD = False


def box_tris(lo, hi, inward=False):
    x0, y0, z0 = lo
    x1, y1, z1 = hi
    v = np.array([[x0, y0, z0], [x1, y0, z0], [x1, y1, z0], [x0, y1, z0],
                  [x0, y0, z1], [x1, y0, z1], [x1, y1, z1], [x0, y1, z1]], float)
    q = {"xmin": (0, 4, 7, 3), "xmax": (1, 2, 6, 5), "ymin": (0, 1, 5, 4), "ymax": (3, 7, 6, 2),
         "zmin": (0, 3, 2, 1), "zmax": (4, 5, 6, 7)}
    out = {}
    for k, (a, b, c, d) in q.items():
        t = np.array([[v[a], v[b], v[c]], [v[a], v[c], v[d]]])
        out[k] = t[:, ::-1] if inward else t
    return out


def duct(path, lo, hi):
    """a duct along x: solids inlet (x min), outlet (x max), walls"""
    f = box_tris(lo, hi)
    write_stl_ascii(path, [("inlet", f["xmin"]), ("outlet", f["xmax"]),
                           ("walls", np.concatenate([f[k] for k in ("ymin", "ymax", "zmin", "zmax")]))])


def tank(path, R=0.15, H=0.25, n=96):
    """a closed cylindrical tank (solid walls) with a small box impeller cut out at the
    middle of the templates' rotor zone (solid impeller)"""
    t = np.linspace(0, 2 * np.pi, n + 1)[:-1]
    c = np.stack([R * np.cos(t), R * np.sin(t)], 1)
    tris = []
    for i in range(n):
        a, b = c[i], c[(i + 1) % n]
        A0, B0, A1, B1 = np.r_[a, 0], np.r_[b, 0], np.r_[a, H], np.r_[b, H]
        tris += [[A0, B0, B1], [A0, B1, A1], [np.r_[0, 0, 0], B0, A0], [np.r_[0, 0, H], A1, B1]]
    imp = box_tris((-0.045, -0.012, 0.09), (0.045, 0.012, 0.11), inward=True)
    write_stl_ascii(path, [("walls", np.array(tris)), ("impeller", np.concatenate(list(imp.values())))])


def geometry(name, d):
    """the files template `name` reads"""
    if name in ("internal_flow", "boundary_layers"):
        duct(os.path.join(d, "model.stl"), (0, 0, 0), (0.3, 0.06, 0.06))
    elif name == "external_flow":
        b = box_tris((0, -0.3, 0), (1.0, 0.3, 0.5))
        write_stl_ascii(os.path.join(d, "body.stl"), [("body", np.concatenate(list(b.values())))])
    elif name in ("mrf", "ami", "cylindrical_base"):
        tank(os.path.join(d, "tank.stl"))
    elif name == "regions_cht":
        duct(os.path.join(d, "duct.stl"), (0, 0, 0), (1.2, 0.4, 0.4))
        h = box_tris((0.3, 0.15, 0.15), (0.5, 0.25, 0.25))
        write_stl_ascii(os.path.join(d, "heater.stl"), [("heater", np.concatenate(list(h.values())))])
    else:
        raise KeyError(name)


def run(*args):
    out, err = io.StringIO(), io.StringIO()
    with redirect_stdout(out), redirect_stderr(err):
        rc = cli(list(args))
    return rc, out.getvalue(), err.getvalue()


class Templates(unittest.TestCase):
    def test_listing(self):
        rc, out, _ = run("templates")
        self.assertEqual(rc, 0)
        for n in templates.NAMES:
            self.assertIn(n, out)
        rc, out, _ = run("templates", "--json")
        info = json.loads(out)["templates"]
        self.assertEqual([t["name"] for t in info], templates.NAMES)
        for t in info:
            self.assertTrue(t["summary"] and t["files"] and t["edit"])
        # every template file is listed
        files = sorted(f[:-5] for f in os.listdir(templates.HERE) if f.endswith(".json"))
        self.assertEqual(files, sorted(templates.NAMES))

    def test_init(self):
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "sub", "meshDict.json")
            rc, out, _ = run("init", "--template", "mrf", "-o", p)
            self.assertEqual(rc, 0)
            self.assertIn("tank.stl", out)
            with open(p, encoding="utf-8") as f:
                self.assertEqual(json.load(f), templates.load("mrf"))
            self.assertEqual(run("init", "--template", "ami", "-o", p)[0], 1)      # exists
            self.assertEqual(run("init", "ami", "-o", p, "--force")[0], 0)
            self.assertEqual(templates.load("ami"), json.loads(Path(p).read_text(encoding="utf-8")))
            self.assertEqual(run("init", "--template", "nope", "-o", p)[0], 1)
            self.assertEqual(run("init")[0], 1)

    def test_each_template_validates_and_meshes(self):
        for name in templates.NAMES:
            if name == "external_flow" and not HAVE_MANIFOLD:
                continue
            with self.subTest(template=name), tempfile.TemporaryDirectory() as d:
                p = os.path.join(d, "meshDict.json")
                self.assertEqual(run("init", name, "-o", p)[0], 0)
                geometry(name, d)
                rc, out, err = run("validate", p, "--json")
                rep = json.loads(out)
                self.assertEqual(rc, 0, err)
                self.assertEqual(rep["warnings"], [], name)
                t0 = time.time()
                rc, out, err = run("mesh", p, "--json")
                rep = json.loads(out)
                self.assertEqual(rc, 0, err[-2000:])
                self.assertEqual([w["code"] for w in rep["warnings"]], [], name)
                self.assertEqual(rep["quality"]["nNegVol"], 0)
                self.assertTrue(rep["quality"]["criteria"]["passed"], name)
                self.assertEqual(rep["checks"]["leak"]["lines"], 0)
                print(f"\n  {name}: {rep['mesh']['cells']} cells, {time.time() - t0:.1f} s", file=sys.stderr)


class AgentFiles(unittest.TestCase):
    """AGENTS.md, the Agent Skill and llms.txt"""
    ROOT = os.path.join(os.path.dirname(__file__), "..")

    def read(self, *p):
        with open(os.path.join(self.ROOT, *p), encoding="utf-8") as f:
            return f.read()

    def test_warning_codes_tables(self):
        from cutmesh.report import codes_markdown
        table = codes_markdown()
        for p in (("AGENTS.md",), ("skills", "cutmesh", "SKILL.md")):
            with self.subTest(file=os.path.join(*p)):
                self.assertIn(table, self.read(*p),
                              "the warning codes changed: paste cutmesh.report.codes_markdown() into it")

    def test_templates_named(self):
        for p in (("AGENTS.md",), ("skills", "cutmesh", "SKILL.md"), ("docs", "llms.txt")):
            text = self.read(*p)
            for n in templates.NAMES:
                with self.subTest(file=os.path.join(*p), template=n):
                    self.assertIn(n, text)

    def test_skill_front_matter(self):
        text = self.read("skills", "cutmesh", "SKILL.md")
        self.assertTrue(text.startswith("---\nname: cutmesh\ndescription: "))
        self.assertIn("\n---\n", text[4:])

    def test_llms_txt_links(self):
        import re
        text = self.read("docs", "llms.txt")
        self.assertTrue(text.startswith("# cutmesh\n\n> "))
        links = re.findall(r"\]\((https://[^)]+)\)", text)
        self.assertGreater(len(links), 8)
        for url in (u.split("#")[0] for u in links):    # the files the links point to are in the repository
            with self.subTest(url=url):
                if url.startswith("https://mmer547.github.io/cutmesh/"):
                    rel = ("docs", *url[len("https://mmer547.github.io/cutmesh/"):].split("/"))
                elif url.startswith("https://github.com/mmer547/cutmesh/blob/main/"):
                    rel = tuple(url[len("https://github.com/mmer547/cutmesh/blob/main/"):].split("/"))
                elif url.startswith("https://github.com/mmer547/cutmesh/tree/main/"):
                    rel = tuple(url[len("https://github.com/mmer547/cutmesh/tree/main/"):].split("/"))
                else:
                    continue
                self.assertTrue(os.path.exists(os.path.join(self.ROOT, *rel)), url)


if __name__ == "__main__":
    unittest.main()
