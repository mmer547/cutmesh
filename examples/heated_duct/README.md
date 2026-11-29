# Heated duct (regions)

A multi-region example of cutmesh v1.3.0: a square duct with a heater block and a heater rod
inside, meshed together. The mesh follows the region surfaces; `heater`, `rod` and the rest,
`fluid`, become cell zones, and cutmesh writes `constant/regionProperties`.

```bash
python make_geometry.py                   # duct.stl (already in the repository)
python -m cutmesh meshDict.json           # case/constant/polyMesh (about 18,000 cells)
cd case
splitMeshRegions -cellZonesOnly -overwrite
checkMesh -allRegions
```

`splitMeshRegions` makes one mesh per region (`constant/fluid/polyMesh`, ...) with the
interfaces as `mappedWall` patches (`fluid_to_heater`, `heater_to_fluid`, ...), ready for
`chtMultiRegionSimpleFoam`.
