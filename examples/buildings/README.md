# Wind around two buildings (externalFlow)

An external-flow example of cutmesh v1.2.0: the outer box with two buildings taken out
(`externalFlow`), refined by distance bands around the buildings (`distanceRefinement`) and a
wake box (`refinementRegions` with `box`), with three boundary layers on the buildings whose
first layer is 0.1 m thick (`firstLayerThickness`).

```bash
pip install manifold3d
python make_geometry.py          # buildings.stl (already in the repository)
python -m cutmesh meshDict.json  # writes case/constant/polyMesh (about 50,000 cells)
```

The buildings are sunk 1 m into the ground; the boolean cuts them off at the ground plane.
The patches are `inlet`, `outlet`, `sides`, `ground`, `top`, `tower` and `block`. To make the
domain larger or smaller, change only `externalFlow.box`.
