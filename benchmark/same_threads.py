"""Is the mesh the same whatever the number of threads?  Meshes the inputs of same_mesh.py (the
stirred-tank examples and the showcase suite) with the code of one checkout, once for each
number of threads of the Rust kernels (RAYON_NUM_THREADS), and compares the polyMesh files
byte by byte.

    python benchmark/same_threads.py [TREE] [--threads 1 2 4] [--out DIR] [--only NAME ...]

TREE is a checkout with its Rust extension built (default: this one).  The kernels split
their work between threads but combine the results in a fixed order, so the mesh must not
depend on the number of threads (on one machine: another CPU can round differently, see
mesh_hash.py).  Exit code 1 if any mesh differs or fails.
"""
import argparse
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from mesh_hash import mesh_hash  # noqa: E402
from same_mesh import TANK_CASES, showcase, tank  # noqa: E402


def tank_name(md):
    return "tank_" + md[len("meshDict"):-len(".json")].strip("_") if md != "meshDict.json" else "tank"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("tree", nargs="?", default=os.path.dirname(HERE))
    ap.add_argument("--threads", type=int, nargs="+", default=[1, 2, 4])
    ap.add_argument("--out", default="same_threads_out")
    ap.add_argument("--only", action="append", help="case names (tank, tank_ami, pipe_elbow, ...)")
    a = ap.parse_args(argv)
    a.tree, a.out = os.path.abspath(a.tree), os.path.abspath(a.out)
    os.makedirs(a.out, exist_ok=True)
    names = [m for m in TANK_CASES if not a.only or tank_name(m) in a.only]
    got = {}
    for t in a.threads:
        print(f"{t} thread{'s' if t > 1 else ''}", flush=True)
        os.environ["RAYON_NUM_THREADS"] = str(t)        # inherited by the meshing processes
        out = os.path.join(a.out, f"t{t}")
        shutil.rmtree(out, ignore_errors=True)
        os.makedirs(out)
        got[t] = tank(a.tree, a.tree, out, names)
        got[t].update(showcase(a.tree, os.path.join(out, "showcase"), a.only))
    first, rest = a.threads[0], a.threads[1:]
    bad = 0
    print(f"\n{'case':28s} " + " ".join(f"{t} vs {first}" for t in rest))
    for name in got[first]:
        res = []
        for t in rest:
            b, h = got[first].get(name), got[t].get(name)
            try:
                same = b is not None and h is not None and mesh_hash(b)["digest"] == mesh_hash(h)["digest"]
                res.append("same" if same else "DIFFERS")
            except FileNotFoundError:
                same = False
                res.append("FAILED")
            bad += not same
        print(f"{name:28s} " + " ".join(f"{r:>{len(f'{t} vs {first}')}s}" for r, t in zip(res, rest)))
    n = len(got[first]) * len(rest)
    print(f"\n{n - bad} of {n} comparisons the same mesh")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
