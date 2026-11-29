"""The duct of the heated-duct example (meshDict.json): a square channel 1.4 x 0.4 x 0.4 m,
inlet at x = 0, outlet at x = 1.4.  The heater block and the rod are regions of the
meshDict (box and cylinder), so only the duct is an STL: duct.stl (solids inlet, outlet,
walls).

python make_geometry.py
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
from cutmesh.geometry import write_stl_ascii  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    L, W, H = 1.4, 0.4, 0.4
    V = np.array([[0, 0, 0], [L, 0, 0], [L, W, 0], [0, W, 0],
                  [0, 0, H], [L, 0, H], [L, W, H], [0, W, H]], float)
    quads = {"inlet": [(0, 4, 7, 3)], "outlet": [(1, 2, 6, 5)],
             "walls": [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (3, 7, 6, 2)]}
    solids = [(n, np.array([V[[a, b, c]] for a, b, c, d in q] + [V[[a, c, d]] for a, b, c, d in q]))
              for n, q in quads.items()]
    write_stl_ascii(os.path.join(HERE, "duct.stl"), solids)
    print("wrote duct.stl")


if __name__ == "__main__":
    main()
