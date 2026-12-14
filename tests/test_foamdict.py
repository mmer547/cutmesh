"""The OpenFOAM dictionary reader (cutmesh.foamdict): the dictionaries are written here."""
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from cutmesh.config import ConfigError                       # noqa: E402
from cutmesh.foamdict import FoamDict, FoamDictError, parse, read   # noqa: E402

HEADER = """/*--------------------------------*- C++ -*----------------------------------*\\
  a banner in a block comment
\\*---------------------------------------------------------------------------*/
FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      snappyHexMeshDict;
}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
"""


class Values(unittest.TestCase):
    def test_types(self):
        d = parse(HEADER + """
castellatedMesh true;     // a comment after an entry
n      12;
x      -1.5e-3;
name   "a string; with ( and {";
v      (0.1 0.2 0.3);
nested ((1 2) (3 (4 5)));
counted 3(1 2 3);
counted2 2((0 0 0) (1 1 1));
bracket [0 1 -1 0 0 0 0];
several uniform (1 0 0);
empty  ();
""")
        self.assertEqual(d["FoamFile"]["object"], "snappyHexMeshDict")
        self.assertEqual(d["castellatedMesh"], "true")
        self.assertEqual(d["n"], 12)
        self.assertIs(type(d["n"]), int)
        self.assertEqual(d["x"], -1.5e-3)
        self.assertEqual(d["name"], "a string; with ( and {")
        self.assertEqual(d["v"], [0.1, 0.2, 0.3])
        self.assertEqual(d["nested"], [[1, 2], [3, [4, 5]]])
        self.assertEqual(d["counted"], [1, 2, 3])
        self.assertEqual(d["counted2"], [[0, 0, 0], [1, 1, 1]])
        self.assertEqual(d["bracket"], [0, 1, -1, 0, 0, 0, 0])
        self.assertEqual(d["several"], ["uniform", [1, 0, 0]])
        self.assertEqual(d["empty"], [])

    def test_count_not_eaten(self):
        # a number before a list that does not count it stays
        d = parse("a 2 (1 2 3); b (5 (1 2));")
        self.assertEqual(d["a"], [2, [1, 2, 3]])
        self.assertEqual(d["b"], [5, [1, 2]])
        # an item before a list among others is not its count (the end vertex 3 of an arc), but a
        # count glued to its list or alone before it is
        d = parse("edges (arc 0 3 (0 1 0) arc 1 2 2(1 1)); c 3 (1 2 3); e (3 (1 2 3));")
        self.assertEqual(d["edges"], ["arc", 0, 3, [0, 1, 0], "arc", 1, 2, [1, 1]])
        self.assertEqual(d["c"], [1, 2, 3])
        self.assertEqual(d["e"], [[1, 2, 3]])

    def test_words_with_parentheses(self):
        # div(phi,U) is one word (keys of fvSchemes), but a ( after a space or a number starts a list
        d = parse("div { default none; div(phi,U) Gauss linear; div(phi,h) Gauss upwind;"
                  " div((nuEff*dev2(T(grad(U))))) Gauss linear; } g grad(U); f fn(a)b(c);"
                  " h hex (0 1); k hex(0 1); n 2(1 1);")
        self.assertEqual(list(d["div"]), ["default", "div(phi,U)", "div(phi,h)",
                                          "div((nuEff*dev2(T(grad(U)))))"])
        self.assertEqual((d["g"], d["f"]), ("grad(U)", "fn(a)b(c)"))
        self.assertEqual((d["h"], d["k"], d["n"]), (["hex", [0, 1]], ["hex", [0, 1]], [1, 1]))

    def test_dictionaries(self):
        d = parse("""
geometry
{
    body.stl { type triSurfaceMesh; name body; }
    box1 { type searchableBox; min (0 0 0); max (1 1 1); }
}
features ( { file "a.eMesh"; level 2; } { file "b.eMesh"; level 3; } );
patches ( inlet { type patch; } outlet { type wall; } );
""")
        self.assertIsInstance(d["geometry"], FoamDict)
        self.assertEqual(list(d["geometry"]), ["body.stl", "box1"])
        self.assertEqual(d["geometry"]["box1"]["max"], [1, 1, 1])
        self.assertEqual(d["features"], [{"file": "a.eMesh", "level": 2}, {"file": "b.eMesh", "level": 3}])
        self.assertEqual(d["patches"], ["inlet", {"type": "patch"}, "outlet", {"type": "wall"}])

    def test_later_entry_wins_and_dictionaries_merge(self):
        d = parse("a 1; s { x 1; y 2; } a 2; s { y 3; z 4; }")
        self.assertEqual(d["a"], 2)
        self.assertEqual(dict(d["s"]), {"x": 1, "y": 3, "z": 4})
        # the entries of the dictionary are in scope when it is opened again
        d = parse("a 0; s { a 1; t { u 1; } } s { b $a; t { v $u; } }")
        self.assertEqual(dict(d["s"]), {"a": 1, "t": {"u": 1, "v": 1}, "b": 1})

    def test_regex_keys(self):
        d = parse('''s { "(inlet|outlet).*" { level 1; } "wall.*" { level 2; } wall3 { level 5; } }''')
        s = d["s"]
        self.assertEqual(s.lookup("inlet1"), {"level": 1})
        self.assertEqual(s.lookup("outlet"), {"level": 1})
        self.assertEqual(s.lookup("wall2"), {"level": 2})
        self.assertEqual(s.lookup("wall3"), {"level": 5})
        self.assertIsNone(s.lookup("other"))
        self.assertEqual(s.patterns, {"(inlet|outlet).*", "wall.*"})
        # a dictionary opened again takes the place, quotes and line of the later entry
        d = parse('"wall" { level 1; }\n".*" { level 2; }\nwall { level 3; }', "f")
        self.assertEqual(d.lookup("wall"), {"level": 3})
        self.assertEqual(list(d), [".*", "wall"])
        self.assertEqual((d.patterns, d.where["wall"]), ({".*"}, "f:3"))

    def test_where(self):
        d = parse("a 1;\n\nb\n{\n  c 2;\n}\n", "case/system/x")
        self.assertEqual(d.where["a"], "case/system/x:1")
        self.assertEqual(d["b"].where["c"], "case/system/x:5")


class Variables(unittest.TestCase):
    def test_scopes(self):
        d = parse("""
lev 3;
min (0 0 0);
geometry { box1 { min $min; max (1 1 1); } }
c
{
    n 10;
    a $lev;
    b ${lev};
    s { up $..n; top $:geometry.box1.max; slash $../n; abs $/geometry/box1/min; dot $geometry.box1.max; }
    levels ((1.0 $lev));
}
""")
        c = d["c"]
        self.assertEqual(d["geometry"]["box1"]["min"], [0, 0, 0])
        self.assertEqual(c["a"], 3)
        self.assertEqual(c["b"], 3)
        self.assertEqual(dict(c["s"]), {"up": 10, "top": [1, 1, 1], "slash": 10, "abs": [0, 0, 0],
                                        "dot": [1, 1, 1]})
        self.assertEqual(c["levels"], [[1.0, 3]])

    def test_copies(self):
        d = parse("a (1 2); b $a; s { x 1; } t { $s; y 2; }")
        d["b"].append(3)
        self.assertEqual(d["a"], [1, 2])
        self.assertEqual(dict(d["t"]), {"x": 1, "y": 2})
        d["t"]["x"] = 5
        self.assertEqual(d["s"]["x"], 1)
        # the dictionaries in a copy see the variables around the copy
        d = parse("a 1; s { in { deep { x 2; } } } t $s; t { in { y $a; } } "
                  "u { $s; in { deep { y $a; z $x; } } } l ( { b 2; } ); m $l;")
        self.assertEqual(dict(d["t"]["in"]), {"deep": {"x": 2}, "y": 1})
        self.assertEqual(dict(d["u"]["in"]["deep"]), {"x": 2, "y": 1, "z": 2})
        self.assertIs(d["m"][0].parent, d)
        self.assertIs(d["u"]["in"]["deep"].parent, d["u"]["in"])

    def test_dictionary_spliced_without_semicolon(self):
        # ${name} of a dictionary at a key's place, without ";" (as in the tutorials' ${_decomp})
        d = parse("_d { method scotch; n 4; }\nnumberOfSubdomains 2;\n${_d}\nn 8;")
        self.assertEqual(d["method"], "scotch")
        self.assertEqual(d["n"], 8)
        self.assertEqual(d["numberOfSubdomains"], 2)

    def test_undefined(self):
        with self.assertRaisesRegex(FoamDictError, r"f:2: variable \$b is not defined"):
            parse("a 1;\nc $b;\nb 2;", "f")


class Directives(unittest.TestCase):
    def test_include(self):
        with tempfile.TemporaryDirectory() as t:
            os.makedirs(os.path.join(t, "system"))
            with open(os.path.join(t, "system", "common"), "w") as f:
                f.write("lev 2;\ns { a 1; }\n")
            with open(os.path.join(t, "params"), "w") as f:
                f.write("size 0.5;\n")
            p = os.path.join(t, "system", "snappyHexMeshDict")
            with open(p, "w") as f:
                f.write('#include "common"\n#include "$FOAM_CASE/params"\n#includeIfPresent "none"\n'
                        '#sinclude "none2"\nx $lev;\ns { b 2; }\n'
                        'm { #includeEtc "caseDicts/mesh/generation/meshQualityDict" maxNonOrtho 60; }\n')
            d = read(p)
            self.assertEqual(d["x"], 2)
            self.assertEqual(d["size"], 0.5)
            self.assertEqual(dict(d["s"]), {"a": 1, "b": 2})
            self.assertEqual(d["m"]["maxNonOrtho"], 60)
            self.assertEqual(d.etc, ["caseDicts/mesh/generation/meshQualityDict"])
            with open(p, "a") as f:
                f.write('#include "missing"\n')
            with self.assertRaisesRegex(FoamDictError, r"snappyHexMeshDict:8: #include 'missing'"):
                read(p)
            # $FOAM_CASE is the case of the first file, also in a file included from a subfolder
            os.makedirs(os.path.join(t, "system", "sub"))
            with open(os.path.join(t, "system", "sub", "inc"), "w") as f:
                f.write('#include "$FOAM_CASE/params"\n')
            with open(p, "w") as f:
                f.write('#include "sub/inc"\nx $size;\n')
            self.assertEqual(read(p)["x"], 0.5)
            # no other variable is expanded: the environment does not reach a file name or a message
            os.environ["CUTMESH_TEST_SECRET"] = "s3cret"
            try:
                with open(p, "w") as f:
                    f.write('#includeIfPresent "$CUTMESH_TEST_SECRET"\nx 1;\n#include "${CUTMESH_TEST_SECRET}"\n')
                with self.assertRaises(FoamDictError) as e:
                    read(p)
                self.assertIn("only $FOAM_CASE is expanded", str(e.exception))
                self.assertNotIn("s3cret", str(e.exception))
            finally:
                del os.environ["CUTMESH_TEST_SECRET"]
            # only files in the case: not ../, not an absolute path, not a link out of it
            with tempfile.TemporaryDirectory() as out:
                with open(os.path.join(out, "secrets"), "w") as f:
                    f.write("secret proof;\n")
                os.symlink(os.path.join(out, "secrets"), os.path.join(t, "system", "link"))
                for inc in ("../../" + os.path.basename(out) + "/secrets", os.path.join(out, "secrets"), "link"):
                    with open(p, "w") as f:
                        f.write('#includeIfPresent "%s"\nx $secret;\n' % inc)
                    with self.assertRaisesRegex(FoamDictError, "is outside the case"):
                        read(p)

    def test_ignored(self):
        d = parse("#inputMode merge\na 1; b 2; c 3;\n#remove (a b)\n#includeFunc streamlines\nd 4;")
        self.assertEqual(dict(d), {"c": 3, "d": 4})
        # function includes with their arguments
        d = parse("functions { #includeFunc residuals(p,U)\n#includeFunc mag (U)\n"
                  "#includeFunc streamlines(start=(0 0 0), n=3)\n#includeModel Q }\ne 5;")
        self.assertEqual(dict(d), {"functions": {}, "e": 5})
        with self.assertRaisesRegex(FoamDictError, r"f:1: the \( after #includeFunc is not closed"):
            parse("#includeFunc mag(U", "f")

    def test_unsupported(self):
        for text, msg in [('a #calc "1+2";', "f:1: #calc is not supported"),
                          ("a 1;\n#codeStream { code #{ #}; }", "f:2: #codeStream is not supported"),
                          ("#if 1\na 1;\n#endif", "f:1: #if is not supported"),
                          ('b #eval "1+2";', "f:1: #eval is not supported")]:
            with self.assertRaisesRegex(FoamDictError, msg):
                parse(text, "f")


class Errors(unittest.TestCase):
    def check(self, text, msg):
        with self.assertRaisesRegex(FoamDictError, msg):
            parse(text, "f")

    def test_errors(self):
        self.check("a 1;\nb\n{\n  c 1;\n", r"f:3: this \{ is not closed")
        self.check("a (1 2;", r"f:1: this \( is not closed")
        self.check("a 1;\n}", r"f:2: a \} without its \{")
        self.check("a 1", r"was expected before the end")
        self.check("a 1;\n/* comment", r"f:2: a /\* comment is not closed")
        self.check("$b;", r"variable \$b is not defined")
        self.check("b 1; $b;", r"\$b is not a dictionary")

    def test_config_error(self):
        # the CLI reports it as an input error (exit code 1)
        self.assertTrue(issubclass(FoamDictError, ConfigError))
        with self.assertRaisesRegex(FoamDictError, "no such file"):
            read("/nonexistent/system/snappyHexMeshDict")


if __name__ == "__main__":
    unittest.main()
