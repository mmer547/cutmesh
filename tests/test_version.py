"""The version is kept in cutmesh/__init__.py and rust/Cargo.toml (the wheel's, through maturin): the same."""
import contextlib
import io
import os
import re
import subprocess
import sys
import unittest

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, ROOT)

import cutmesh                      # noqa: E402
from cutmesh.__main__ import main  # noqa: E402


class Version(unittest.TestCase):
    def test_format(self):
        self.assertRegex(cutmesh.__version__, r"^\d+\.\d+\.\d+$")

    def test_cargo(self):
        with open(os.path.join(ROOT, "rust", "Cargo.toml"), encoding="utf-8") as f:
            m = re.search(r'^version = "([^"]+)"', f.read(), re.M)
        self.assertEqual(m.group(1), cutmesh.__version__)

    def test_pyproject_reads_it(self):
        # maturin takes the version of the wheel from rust/Cargo.toml (checked above)
        with open(os.path.join(ROOT, "pyproject.toml"), encoding="utf-8") as f:
            s = f.read()
        self.assertIn('dynamic = ["version"]', s)
        self.assertIn('build-backend = "maturin"', s)
        self.assertIn('manifest-path = "rust/Cargo.toml"', s)
        self.assertIn('module-name = "cutmesh._core"', s)

    def test_cli(self):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            self.assertEqual(main(["--version"]), 0)
        self.assertEqual(out.getvalue().strip(), f"cutmesh {cutmesh.__version__}")

    def test_extension(self):
        # the Rust extension is of this version; without it, or with one of another version,
        # cutmesh stops with how to build it
        from cutmesh import geometry
        self.assertEqual(geometry._core.__version__, cutmesh.__version__)
        for fake, want in (("None", "not there"), ("types.SimpleNamespace(__version__='0.0.1')", "another version"),
                           ("types.SimpleNamespace()", "no version")):
            code = ("import sys, types; sys.modules['cutmesh._core'] = %s\n"
                    "try:\n    import cutmesh.geometry\nexcept ImportError as e:\n    print(e)" % fake)
            r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, cwd=ROOT)
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertIn(want, r.stdout)
            self.assertIn("tools/build_rust.py", r.stdout)


if __name__ == "__main__":
    unittest.main()
