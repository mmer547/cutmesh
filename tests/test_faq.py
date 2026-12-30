"""docs/faq.html (ja, en): the pieces of meshDict are valid, the keys and warning codes exist, the links lead somewhere,
and the two languages have the same questions."""
import html
import json
import os
import re
import sys
import tempfile
import unittest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, ROOT)

import cutmesh                                                # noqa: E402

PAGES = {"ja": "docs/faq.html", "en": "docs/en/faq.html"}


def read(path):
    with open(os.path.join(ROOT, path), encoding="utf-8") as f:
        return f.read()


def box(solids):
    """a unit box, its two triangles of x = 0 and the others in the solids named, in turn"""
    v = [(x, y, z) for x in (0, 1) for y in (0, 1) for z in (0, 1)]
    out = []
    for i, f in enumerate(((0, 1, 3, 2), (4, 6, 7, 5), (0, 4, 5, 1), (2, 3, 7, 6), (0, 2, 6, 4), (1, 5, 7, 3))):
        name = solids[i % len(solids)]
        tris = "".join("facet normal 0 0 0\nouter loop\n" + "".join("vertex %g %g %g\n" % v[f[k]] for k in t) + "endloop\nendfacet\n"
                       for t in ((0, 1, 2), (0, 2, 3)))
        out.append(f"solid {name}\n{tris}endsolid {name}\n")
    return "".join(out)


class Faq(unittest.TestCase):
    def test_same_questions(self):
        ids = {k: re.findall(r'<h3 id="([^"]+)"', read(p)) for k, p in PAGES.items()}
        self.assertEqual(ids["ja"], ids["en"])
        self.assertGreater(len(ids["ja"]), 15)
        blocks = {k: [b for b in re.findall(r"<pre><code>(.*?)</code></pre>", read(p), re.S) if b.startswith("{")] for k, p in PAGES.items()}
        self.assertEqual(blocks["ja"], blocks["en"])

    def test_pieces_of_mesh_dict(self):
        blocks = [html.unescape(b) for b in re.findall(r"<pre><code>(\{.*?)</code></pre>", read(PAGES["ja"]), re.S)]
        self.assertGreater(len(blocks), 6)
        for b in blocks:
            with self.subTest(piece=b), tempfile.TemporaryDirectory() as d:
                with open(os.path.join(d, "model.stl"), "w") as f:
                    f.write(box(["walls", "rotor", "wing", "fuselage"]))
                with open(os.path.join(d, "meshDict.json"), "w") as f:
                    json.dump(dict({"domain": "model.stl", "baseCellSize": 0.1}, **json.loads(b)), f)
                r = cutmesh.validate(os.path.join(d, "meshDict.json"))
                self.assertEqual((r.exit_code, [w["code"] for w in r.report["warnings"]]), (0, []), r.error)

    def test_warning_codes(self):
        known = set(re.findall(r"^\| `([a-zA-Z]+\.[a-zA-Z]+)` \|", read("AGENTS.md"), re.M)) | {"insidePoint.leak"}
        fields = {"checks", "layers", "externalFlow", "meshDict", "faces"}
        for p in PAGES.values():
            for code in re.findall(r"<code>([a-zA-Z]+\.[a-zA-Z]+)</code>", read(p)):
                if code.split(".")[0] not in fields and not code.endswith(".json"):
                    self.assertIn(code, known, p)

    def test_links(self):
        for p in PAGES.values():
            text = read(p)
            for href in re.findall(r'href="([^"]+)"', text):
                if href.startswith("http"):
                    continue
                file, _, anchor = href.partition("#")
                target = os.path.normpath(os.path.join(ROOT, os.path.dirname(p), file)) if file else os.path.join(ROOT, p)
                self.assertTrue(os.path.isfile(target), href)
                if anchor:
                    with open(target, encoding="utf-8") as f:
                        self.assertIn(f'id="{anchor}"', f.read(), href)

    def test_every_page_links_to_it(self):
        for d in ("docs", "docs/en"):
            for f in os.listdir(os.path.join(ROOT, d)):
                if f.endswith(".html"):
                    self.assertIn('<a href="faq.html"', read(f"{d}/{f}"), f"{d}/{f}")


if __name__ == "__main__":
    unittest.main()
