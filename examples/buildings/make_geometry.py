"""Two buildings for the external-flow example (meshDict.json): a tall tower and a lower
block with a pitched roof, both sunk 1 m into the ground so that externalFlow cuts them
off at the ground plane.  Writes buildings.stl (solids tower, block).

python make_geometry.py
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
from cutmesh.geometry import write_stl_ascii  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def prism(xy, z0, z1):
    """closed prism over the convex polygon xy (counter-clockwise), outward normals"""
    xy = np.asarray(xy, float)
    n = len(xy)
    bot = np.c_[xy, np.full(n, z0)]
    top = np.c_[xy, np.full(n, z1)]
    T = []
    for i in range(n):
        j = (i + 1) % n
        T += [[bot[i], bot[j], top[j]], [bot[i], top[j], top[i]]]
    for i in range(1, n - 1):
        T += [[bot[0], bot[i + 1], bot[i]], [top[0], top[i], top[i + 1]]]
    return np.array(T)


def pitched(x0, x1, y0, y1, z0, eave, ridge):
    """a block with a gable roof along x (ridge at y = (y0 + y1) / 2)"""
    ym = 0.5 * (y0 + y1)
    P = {k: np.array(v, float) for k, v in dict(
        a=[x0, y0, z0], b=[x1, y0, z0], c=[x1, y1, z0], d=[x0, y1, z0],
        e=[x0, y0, eave], f=[x1, y0, eave], g=[x1, y1, eave], h=[x0, y1, eave],
        r0=[x0, ym, ridge], r1=[x1, ym, ridge]).items()}
    q = lambda a, b, c, d: [[P[a], P[b], P[c]], [P[a], P[c], P[d]]]      # noqa: E731
    T = (q("a", "d", "c", "b") + q("a", "b", "f", "e") + q("c", "d", "h", "g")
         + q("e", "f", "r1", "r0") + q("g", "h", "r0", "r1")
         + [[P["a"], P["e"], P["h"]], [P["a"], P["h"], P["d"]], [P["e"], P["r0"], P["h"]]]
         + [[P["b"], P["c"], P["g"]], [P["b"], P["g"], P["f"]], [P["f"], P["g"], P["r1"]]])
    return np.array(T)


def main():
    tower = prism([[0, 0], [8, 0], [8, 8], [0, 8]], -1.0, 30.0)
    block = pitched(20.0, 36.0, -4.0, 8.0, -1.0, 8.0, 12.0)
    write_stl_ascii(os.path.join(HERE, "buildings.stl"), [("tower", tower), ("block", block)])
    print("wrote buildings.stl")


if __name__ == "__main__":
    main()
