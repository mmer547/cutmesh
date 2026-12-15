"""A snappyHexMesh case in the manner of the motor-bike tutorials, with geometry of its own:
a scooter-like body with a small crack, a rider overlapping it, two wheels sunk a little into
the ground (cutmesh v2.4.0, externalFlow method fill from locationInMesh).

    python make_case.py                       # system/, constant/triSurface/scooter.obj
    cutmesh mesh -case . --snappy --json      # (or: cutmesh convert -case .)

The surfaces are not one closed solid: the body has a crack (one triangle missing), the
rider overlaps the body, the wheels cut the ground.  snappyHexMesh keeps the fluid around
locationInMesh; cutmesh does the same with externalFlow method fill.
"""
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
HEAD = """FoamFile
{
    format      ascii;
    class       dictionary;
    object      %s;
}
"""


def ellipsoid(c, r, nu=48, nv=24):
    """triangles of an ellipsoid (centre c, semi-axes r), outward"""
    c, r = np.asarray(c, float), np.asarray(r, float)
    u = np.linspace(0, 2 * np.pi, nu + 1)
    v = np.linspace(0, np.pi, nv + 1)

    def P(i, j):
        return c + r * np.array([np.cos(u[i % nu]) * np.sin(v[j]), np.sin(u[i % nu]) * np.sin(v[j]), np.cos(v[j])])
    T = []
    for i in range(nu):
        for j in range(nv):
            a, b, cc, d = P(i, j), P(i + 1, j), P(i + 1, j + 1), P(i, j + 1)
            if j > 0:
                T.append([a, cc, b])
            if j < nv - 1:
                T.append([a, d, cc])
    return np.array(T)


def wheel(c, radius, width, n=48):
    """a closed cylinder about the y axis (centre c), outward"""
    c = np.asarray(c, float)
    t = np.linspace(0, 2 * np.pi, n + 1)
    ring = lambda y: [c + [radius * np.cos(a), y, radius * np.sin(a)] for a in t]     # noqa: E731
    lo, hi = ring(-width / 2), ring(width / 2)
    cl, ch = c + [0, -width / 2, 0], c + [0, width / 2, 0]
    T = []
    for k in range(n):
        T += [[lo[k], lo[k + 1], hi[k + 1]], [lo[k], hi[k + 1], hi[k]],
              [cl, lo[k + 1], lo[k]], [ch, hi[k], hi[k + 1]]]
    return np.array(T)


def write_obj(path, groups):
    with open(path, "w") as f:
        f.write("# scooter-like geometry for the cutmesh example (python make_case.py)\n")
        base = 1
        for name, T in groups:
            f.write(f"g {name}\n")
            for p in T.reshape(-1, 3):
                f.write("v %.6f %.6f %.6f\n" % tuple(p))
            for k in range(len(T)):
                f.write(f"f {base + 3 * k} {base + 3 * k + 1} {base + 3 * k + 2}\n")
            base += 3 * len(T)


def main():
    os.makedirs(os.path.join(HERE, "system"), exist_ok=True)
    os.makedirs(os.path.join(HERE, "constant", "triSurface"), exist_ok=True)
    body = ellipsoid((0.0, 0.0, 0.55), (0.9, 0.28, 0.25))
    body = np.delete(body, 100, axis=0)                  # a crack: one triangle missing
    rider = ellipsoid((-0.15, 0.0, 1.0), (0.22, 0.18, 0.42), 32, 16)
    front = wheel((0.62, 0.0, 0.28), 0.3, 0.12)          # sunk 2 cm into the ground
    rear = wheel((-0.62, 0.0, 0.28), 0.3, 0.12)
    write_obj(os.path.join(HERE, "constant", "triSurface", "scooter.obj"),
              [("body", body), ("rider", rider), ("frontWheel", front), ("rearWheel", rear)])
    with open(os.path.join(HERE, "system", "blockMeshDict"), "w") as f:
        f.write(HEAD % "blockMeshDict" + """
convertToMeters 1;

vertices
(
    (-3 -2 0) (7 -2 0) (7 2 0) (-3 2 0)
    (-3 -2 3) (7 -2 3) (7 2 3) (-3 2 3)
);

blocks ( hex (0 1 2 3 4 5 6 7) (40 16 12) simpleGrading (1 1 1) );

boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    ground { type wall; faces ((0 3 2 1)); }
    top { type patch; faces ((4 5 6 7)); }
    sides { type patch; faces ((0 1 5 4) (3 7 6 2)); }
);
""")
    with open(os.path.join(HERE, "system", "snappyHexMeshDict"), "w") as f:
        f.write(HEAD % "snappyHexMeshDict" + """
castellatedMesh true;
snap            true;
addLayers       false;

geometry
{
    scooter.obj { type triSurfaceMesh; name scooter; }
    wake { type searchableBox; min (-1.2 -0.6 0); max (3 0.6 1.6); }
}

castellatedMeshControls
{
    maxLocalCells 1000000;
    maxGlobalCells 4000000;
    minRefinementCells 10;
    nCellsBetweenLevels 3;
    features ();
    refinementSurfaces
    {
        scooter { level (3 3); patchInfo { type wall; } }
    }
    resolveFeatureAngle 30;
    refinementRegions
    {
        wake { mode inside; levels ((1e15 2)); }
    }
    locationInMesh (-2.5 0.1 2.5);
    allowFreeStandingZoneFaces true;
}

snapControls { nSmoothPatch 3; tolerance 2.0; nSolveIter 30; nRelaxIter 5; }
addLayersControls { relativeSizes true; layers { } expansionRatio 1.2; finalLayerThickness 0.5; minThickness 0.1; }
meshQualityControls { maxNonOrtho 65; maxBoundarySkewness 20; maxInternalSkewness 4; }
mergeTolerance 1e-6;
""")
    print("wrote system/blockMeshDict, system/snappyHexMeshDict, constant/triSurface/scooter.obj")


if __name__ == "__main__":
    main()
