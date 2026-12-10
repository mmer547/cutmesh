"""Write the STL of the case two_pass_leak (two_pass_leak/two_pass.stl): a two-pass cooling channel
with a thin slanted divider.

    python benchmark/agent_check/make_two_pass.py [OUT.stl] [--thickness 0.0005] [--slant 0.005]

The channel is 0.2 x 0.04 x 0.02 m.  The divider (thickness 0.5 mm) runs from x = 0 to 0.17,
where the coolant turns, and climbs by 0.005 m in y over its length, so it lies off the grid of the
cells.  The coolant enters at x = 0 on one side of it and leaves at x = 0 on the other.  Solids:
inlet, outlet, divider, walls."""
import argparse
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import make_synthetic as ms  # noqa: E402

L, W, H, GAP = 0.2, 0.04, 0.02, 0.03     # length, width, height, length of the turn


def two_pass(t, d):
    y0, y1 = W / 2 - t / 2, W / 2 + t / 2
    poly = [(0, 0), (L, 0), (L, W), (0, W), (0, y1), (L - GAP, y1 + d), (L - GAP, y0 + d), (0, y0)]
    tris = ms.extrude(poly, 0, H)
    eps = 1e-9

    def on_x0(lo, hi):
        return lambda T: (np.all(np.isclose(T[:, :, 0], 0), 1)
                          & np.all((T[:, :, 1] >= lo - eps) & (T[:, :, 1] <= hi + eps), 1))

    def divider(T):
        ends = np.all(np.isclose(T[:, :, 2], 0), 1) | np.all(np.isclose(T[:, :, 2], H), 1)
        x, y = T[:, :, 0], T[:, :, 1]
        yc = y0 + d * np.clip(x / (L - GAP), 0, 1)
        side = (np.all((x <= L - GAP + eps) & (y >= yc - eps) & (y <= yc + t + eps), 1)
                | np.all(np.isclose(x, L - GAP), 1))
        return side & ~ends

    return ms._split(tris, [("inlet", on_x0(0, y0)), ("outlet", on_x0(y1, W)), ("divider", divider)])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out", nargs="?", default=os.path.join(HERE, "two_pass_leak", "two_pass.stl"))
    ap.add_argument("--thickness", type=float, default=0.0005)
    ap.add_argument("--slant", type=float, default=0.005)
    a = ap.parse_args(argv)
    solids = two_pass(a.thickness, a.slant)
    ms.write_ascii(a.out, solids)
    print(a.out, [(n, len(x)) for n, x in solids])


if __name__ == "__main__":
    main()
