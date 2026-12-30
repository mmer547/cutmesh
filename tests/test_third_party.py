"""LICENSE-THIRD-PARTY.txt (tools/gen_third_party.py) names the crates of rust/Cargo.lock, and has their notices."""
import os
import re
import unittest

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")


def read(*path):
    with open(os.path.join(ROOT, *path), encoding="utf-8") as f:
        return f.read()


class ThirdParty(unittest.TestCase):
    def test_every_crate_is_named(self):
        lock = set(re.findall(r'^name = "([^"]+)"\nversion = "([^"]+)"', read("rust", "Cargo.lock"), re.M))
        named = set(re.findall(r"^  (\S+) (\d\S*): ", read("LICENSE-THIRD-PARTY.txt"), re.M))
        self.assertEqual(named, {c for c in lock if c[0] != "cutmesh_core"}, "run tools/gen_third_party.py")

    def test_notices(self):
        text = read("LICENSE-THIRD-PARTY.txt")
        head, *parts = text.split("\n" + "=" * 100 + "\n")
        holders = " ".join(p.split("\n" + "-" * 100)[0] for p in parts)
        crates = head.split("\nCrates:\n")[1].split("\n\n")[0]
        for name, version in re.findall(r"^  (\S+) (\S+): ", crates, re.M):
            self.assertIn(f"{name} {version}", holders)
        for p in parts:                                       # a copyright line, and the permission or the conditions
            self.assertRegex(p, r"(?i)copyright", p[:80])
            self.assertRegex(p, r"(?i)permission is hereby granted|redistribution and use|permission to use", p[:80])


if __name__ == "__main__":
    unittest.main()
