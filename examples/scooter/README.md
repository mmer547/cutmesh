# A scooter in a wind tunnel (snappyHexMesh case, bodies with holes)

An example of cutmesh v2.4.0 in the manner of the motor-bike tutorials of OpenFOAM, with
geometry of its own: a snappyHexMesh case (`system/blockMeshDict`, `system/snappyHexMeshDict`,
`constant/triSurface/scooter.obj`) meshed by cutmesh, with `locationInMesh` as the point the
fluid is filled from (`externalFlow` with `"method": "fill"`).

```bash
python make_case.py                    # system/ and constant/triSurface/scooter.obj
cutmesh mesh -case . --snappy --json   # constant/polyMesh (about 100,000 cells, 10 s)
```

The surfaces are not one closed solid, as in the tutorials' motor bike:

- the body (`scooter_body`) has a crack, one triangle missing: smaller than the cells there, so
  it is closed;
- the rider (`scooter_rider`) overlaps the body: the fluid is the region around
  `locationInMesh` only, so the overlap is not fluid;
- the wheels (`scooter_frontWheel`, `scooter_rearWheel`) are sunk 2 cm into the ground: they
  are cut off at the box.

Without manifold3d, or with a body that is not closed, `externalFlow` takes `"method": "fill"`
(the log says so in the line `externalFlow:`). `cutmesh convert -case .` writes the meshDict
(`meshDict.json`) instead of meshing, to look at or change.
