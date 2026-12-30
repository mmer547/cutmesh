"""Write LICENSE-THIRD-PARTY.txt: the notices of what the wheels hold beside cutmesh, the Rust crates and the
Rust standard library linked into cutmesh._core.  maturin puts it into the wheels with LICENSE.

    python tools/gen_third_party.py --rust 1.101.0     # after each change of rust/Cargo.lock (needs cargo and the network)

--rust is the version that builds the wheels (the stable one of the day: the log of wheels.yml), not that of this machine.

tests/test_third_party.py checks that it names every crate of rust/Cargo.lock with its version.
"""
import argparse
import io
import json
import os
import re
import subprocess
import tarfile
import urllib.request

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
OUT = os.path.join(ROOT, "LICENSE-THIRD-PARTY.txt")
# the crates that the standard library itself links (library/std/Cargo.toml of Rust) on Windows, Linux or macOS
STD = ("addr2line", "adler2", "cfg-if", "gimli", "hashbrown", "libc", "memchr", "miniz_oxide", "object", "rustc-demangle")
DOUBLE, SINGLE = "=" * 100, "-" * 100


def output(*cmd):
    return subprocess.run(cmd, cwd=ROOT, check=True, capture_output=True, encoding="utf-8").stdout


def is_macro(p):
    return any("proc-macro" in t["kind"] for t in p["targets"])


def crates():
    """(the crates linked into the extension on any platform, those only used to build it)"""
    m = json.loads(output("cargo", "metadata", "--format-version", "1", "--locked", "--manifest-path", "rust/Cargo.toml"))
    packages = {p["id"]: p for p in m["packages"]}
    deps = {n["id"]: n["deps"] for n in m["resolve"]["nodes"]}
    root = m["resolve"]["root"]
    linked, todo = set(), [root]
    while todo:
        i = todo.pop()
        if i not in linked and not is_macro(packages[i]):     # (a macro runs in the compiler, with all it depends on)
            linked.add(i)
            todo += [d["pkg"] for d in deps[i] if any(k["kind"] is None for k in d["dep_kinds"])]

    def key(p):
        return p["name"], p["version"]
    return (sorted((packages[i] for i in linked - {root}), key=key),
            sorted((p for i, p in packages.items() if i not in linked), key=key))


def choose(names, licence):
    """the files of a crate to show: the MIT text where there is a choice"""
    names = sorted(f for f in names if re.match(r"(LICEN[CS]E|COPYING|NOTICE)", f, re.I))
    mit = [f for f in names if "MIT" in f.upper()]
    return mit + [f for f in names if f.upper().startswith("NOTICE")] if mit and " AND " not in licence else names


def notice(p):
    """the licence text of a crate of rust/Cargo.lock"""
    d = os.path.dirname(p["manifest_path"])
    texts = []
    for name in choose(os.listdir(d), p["license"]):
        with open(os.path.join(d, name), encoding="utf-8") as f:
            texts.append(f.read().strip())
    if not texts:
        raise SystemExit(f"{p['name']} {p['version']}: no licence text in {d}")
    return "\n\n".join(texts)


def fetch(url):
    with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "cutmesh gen_third_party.py"})) as f:
        return f.read()


def standard_library(rust):
    """[(name, licence, text)] of what the standard library of this version of Rust links"""
    library = f"https://raw.githubusercontent.com/rust-lang/rust/{rust}/library/"
    lock = dict(re.findall(r'^name = "([^"]+)"\nversion = "([^"]+)"', fetch(library + "Cargo.lock").decode(), re.M))
    out = [("compiler-builtins", "MIT AND Apache-2.0 WITH LLVM-exception",
            fetch(library + "compiler-builtins/LICENSE.txt").decode().strip())]
    for name in STD:
        full = f"{name}-{lock[name]}"
        with tarfile.open(fileobj=io.BytesIO(fetch(f"https://static.crates.io/crates/{name}/{full}.crate"))) as t:
            files = {f[len(full) + 1:]: f for f in t.getnames() if f.count("/") == 1}

            def read(f):
                return t.extractfile(files[f]).read().decode().strip()
            licence = re.search(r'^license = "([^"]+)"', read("Cargo.toml"), re.M).group(1)
            texts = [read(f) for f in choose(files, licence)]
        if not texts:
            raise SystemExit(f"{full}: no licence text")
        out.append((f"{name} {lock[name]}", licence, "\n\n".join(texts)))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--rust", required=True, metavar="VERSION")
    ap.add_argument("--out", default=OUT)
    a = ap.parse_args()
    linked, build = crates()
    rust = a.rust
    std = standard_library(rust)
    d = os.path.dirname(next(p["manifest_path"] for p in build if p["name"] == "unicode-ident"))
    with open(os.path.join(d, "LICENSE-UNICODE"), encoding="utf-8") as f:
        unicode = f.read().strip()

    def rows(ps):
        return "\n".join(f"  {p['name']} {p['version']}: {p['license']}" for p in ps)
    head = f"""Third-party software in the cutmesh wheels

cutmesh itself is under the MIT License (LICENSE). Its compiled extension, cutmesh._core, also holds the Rust crates
and the parts of the Rust standard library below, each under its own licence. Where a crate offers a choice of licences,
cutmesh uses it under the MIT License. numpy, scipy, matplotlib and manifold3d are not in the wheels.
Written by tools/gen_third_party.py.

Crates:
{rows(linked)}

Rust standard library (https://github.com/rust-lang/rust, as of {rust}): MIT OR Apache-2.0, its Unicode tables Unicode-3.0, with
""" + "\n".join(f"  - {n}: {c}" for n, c, _ in std) + f"""

Used only to build the extension, not in it:
{rows(build)}"""
    texts = {}                                                # (crates with the same text share it)
    for p in linked:
        texts.setdefault(notice(p), []).append(f"{p['name']} {p['version']}")
    texts.setdefault(notice(next(p for p in linked if p["name"] == "libc")), []).append("the Rust standard library")
    texts.setdefault(unicode, []).append("the Unicode tables of the Rust standard library")
    for n, _, t in std:
        texts.setdefault(t, []).append(f"{n} (in the Rust standard library)")
    text = f"\n\n{DOUBLE}\n".join([head] + [", ".join(names) + f"\n{SINGLE}\n{t}" for t, names in texts.items()])
    with open(a.out, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(x.rstrip() for x in text.splitlines()) + "\n")
    print(f"{a.out}: {len(linked)} crates linked, {len(build)} only to build, {len(std)} of the standard library")


if __name__ == "__main__":
    main()
