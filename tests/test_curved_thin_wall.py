"""#91: a curved solid wall half a cell thick or thinner on the Cartesian base.

Coaxial annuli about z: a narrow gap (inner radius RW - g, outer RW) and an outer annulus
(RW + t to RO), the two fluids apart, with a sleeve of thickness t between them (as in the
measurements of #84).  The radii are off the grid, so the sleeve crosses cells in every way.
Before #91 the fluid joined through the sleeve (one cell-graph component), with
surfaceRefinement 1, g = 0.6 h, t = 0.5 h even without a leak-check warning."""
import json
import os
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from cutmesh import diagnose, geometry, mesher                # noqa: E402

H, RO, RW, NSEG, h = 0.06, 0.1037, 0.0613, 360, 0.01


def annulus(r0, r1):
    """a closed annulus r0 < r < r1, 0 < z < H as triangles, normals out"""
    th = np.linspace(0, 2 * np.pi, NSEG + 1)[:-1]
    c, s = np.cos(th), np.sin(th)
    rz = [(r0, 0.0), (r1, 0.0), (r1, H), (r0, H)]
    tris = []
    for k in range(4):
        (ra, za), (rb, zb) = rz[k], rz[(k + 1) % 4]
        for j in range(NSEG):
            j1 = (j + 1) % NSEG
            a, b = [ra * c[j], ra * s[j], za], [rb * c[j], rb * s[j], zb]
            a1, b1 = [ra * c[j1], ra * s[j1], za], [rb * c[j1], rb * s[j1], zb]
            tris += [[a, b, b1], [a, b1, a1]]
    T = np.array(tris)
    if np.einsum("ij,ij->i", T[:, 0], np.cross(T[:, 1], T[:, 2])).sum() < 0:
        T = T[:, ::-1]
    return T


def mesh(g, t, level, log=None):
    """(number of cell-graph components, the leak-check warnings, the mesh, the STL)"""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    msgs = []
    with tempfile.TemporaryDirectory() as d:
        geometry.write_stl_ascii(os.path.join(d, "dom.stl"),
                                 [("gap", annulus(RW - g * h, RW)), ("outer", annulus(RW + t * h, RO))])
        md = {"domain": "dom.stl", "baseCellSize": h, "checkLeaks": True}
        if level:
            md["surfaceRefinement"] = {"default": level}
        with open(os.path.join(d, "m.json"), "w") as f:
            json.dump(md, f)
        R = mesher.generate(mesher.load_config(os.path.join(d, "m.json")), log=msgs.append)
        dom = geometry.Surface(geometry.read_stl(os.path.join(d, "dom.stl")))
    own, nei = R["owner"], R["neighbour"]
    nC = int(max(own.max(), nei.max())) + 1
    A = coo_matrix((np.ones(len(nei)), (own[:len(nei)], nei)), shape=(nC, nC))
    nc, _ = connected_components(A, directed=False)
    warn = [s for s in msgs if s.startswith("WARNING: leak check")]
    return nc, warn, R, dom


class CurvedThinWall(unittest.TestCase):
    def test_half_cell_wall_with_refinement(self):
        # the case of #91: cells with every vertex on the STL lay in the sleeve and joined
        # the two fluids, unseen by the leak check
        nc, warn, _, _ = mesh(0.6, 0.5, 1)
        self.assertEqual(nc, 2)
        self.assertEqual(warn, [])

    def test_quarter_cell_wall(self):
        # fluid corners on the two sides of the sleeve, solid corners between them: the
        # cells are split (fillThinWalls), not cut into one cell spanning the sleeve
        for level in (0, 1):
            with self.subTest(level=level):
                nc, warn, _, _ = mesh(1.0, 0.25, level)
                self.assertEqual(nc, 2)
                self.assertEqual(warn, [])

    def test_leak_check_sees_cells_in_the_wall(self):
        # without the rule for cells with every vertex on the STL the fluids join through
        # them; the check warns, where the lines from the cell centres see nothing
        keep = mesher._all_zero_leaves
        mesher._all_zero_leaves = lambda dom, cls, *a: (np.zeros(0, np.int64), np.zeros(0, bool))
        try:
            nc, warn, R, dom = mesh(0.6, 0.5, 1)
        finally:
            mesher._all_zero_leaves = keep
        self.assertEqual(nc, 1)
        self.assertTrue(warn)
        n_centre, _, _ = diagnose._centre_lines(dom, R["points"], R["faces"], R["owner"], R["neighbour"])
        self.assertEqual(n_centre, 0)
        n, _ = diagnose.through_wall(dom, R["points"], R["faces"], R["owner"], R["neighbour"])
        self.assertGreater(n, 0)

    def test_remaining_leak_is_reported(self):
        # known limit: base-level cells around a wall h/2 thick, next to finer cells, snap
        # to the far face of the wall; the leak is warned
        nc, warn, _, _ = mesh(1.0, 0.5, 0)
        if nc == 1:
            self.assertTrue(warn)


if __name__ == "__main__":
    unittest.main()
