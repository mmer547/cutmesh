---
name: cutmesh
description: Make OpenFOAM meshes (constant/polyMesh) from STL files (closed, or with holes and a point in the fluid) with cutmesh, an octree cut-cell mesher. Use when the user wants a mesh for OpenFOAM from an STL, a meshDict.json written or fixed, an MRF or sliding-mesh (AMI) rotor zone, prism layers, named regions for conjugate heat transfer, or a cutmesh warning or error explained.
---

# Meshing with cutmesh

cutmesh (https://github.com/mmer547/cutmesh) reads one JSON settings file, the meshDict, and one or
more STL files (closed, or from 2.4.0 with holes: see below), and writes an OpenFOAM case. Each STL solid becomes a patch. From 2.3.0 it
also reads OBJ (each group a solid), legacy VTK and gzipped (`.gz`) surface files. Install it with
`pip install cutmesh-*.whl` from the GitHub release, or with `pip install -e .` in a clone, and check
that `cutmesh --version` prints 2.0.0 or later. For external flow, also run `pip install manifold3d`
(from 2.4.0, bodies with holes do without it: they need `externalFlow.seed`, a point in the fluid, and
are filled from it).

## Steps

1. **Template.** Choose from `cutmesh templates --json` (internal_flow, boundary_layers, external_flow,
   mrf, ami, cylindrical_base, regions_cht), then run
   `cutmesh init --template NAME -o CASEDIR/meshDict.json`. The output says which STL files and solids
   the template expects and what to edit.
   For a snappyHexMesh case (system/snappyHexMeshDict), run `cutmesh convert -case DIR` instead
   (2.3.0 or later): it writes DIR/meshDict.json with snappyHexMesh's patch names. Fix what its
   `convert.notConverted` warnings name.
2. **Edit.**
   - `domain` (or `externalFlow`) is the STL path, relative to the meshDict.
     One STL per boundary (inlet.stl, outlet.stl, walls.stl): `domain` is the list of them; a file with
     one solid names its patch by the file name, one with several by the solid names.
   - Use the STL's solid names in `patchTypes` and `surfaceRefinement`. If you do not know the names,
     `cutmesh validate` lists them in `input.domain.solids`. `patchNames` renames solids (and merges
     solids given one name); the other keys then use the new names.
   - An STL with holes (not watertight, 2.4.0 or later): set `insidePoint` to a point in the fluid.
     Holes smaller than about 1.5 cells of the surface level are closed; a larger one stops meshing with
     the error `insidePoint.leak` (`at` near the hole, `file` the path out): close it in the STL, or lower that solid's
     `surfaceRefinement` level (coarser cells close it; refining does not).
   - `baseCellSize` is the level-0 cell. Level L is `baseCellSize / 2^L`. Start from about 1/20 of the
     passage or body size, with surfaces 1 to 3 levels finer.
   - `examples/all_options/meshDict.en.json` in the repository shows every key, and
     `cutmesh schema --lang en` gives the JSON schema.
3. **Validate.** Run `cutmesh validate CASEDIR/meshDict.json --json`. Fix every entry of `errors`:
   its `path` names the key and its `hint` says what to change. Check `input.minCells`, a lower bound
   of the cell count.
4. **Mesh.** Run `cutmesh mesh CASEDIR/meshDict.json --json`. The report goes to stdout and to
   `CASE/cutmesh_report.json`, and the log goes to stderr. The exit code is:
   - 0 ok
   - 1 input error
   - 2 quality criteria broken (the mesh is written): `meshQuality` with `"onViolation": "error"`, or a
     leak with `"checkLeaks": "error"`
   - 3 failure
   - 130 interrupted (Ctrl-C)
5. **Check.** Aim for:
   - `warnings` empty
   - `quality.nNegVol` 0, `quality.nOpenCells` 0, `quality.maxNonOrth` under 70 and `quality.maxSkewness`
     under 4
   - `checks.leak.lines` 0 (all the lines are in `checks.leak.file`, a VTK file in the case)
   - `checks.fluidRegions` as expected
   - with layers, `layers.coverage.full` near 1 and `layers.thicknessRatio.p95` not far above the
     expansion ratio (`layers.patches` gives both per patch)

   Act on each warning by its `code` (table below), change the meshDict and mesh again. To check a
   written mesh, run `cutmesh check CASEDIR/meshDict.json --json`.
6. **Tell the user** the cell count, the quality figures, the time and peak memory (`timings`,
   `memory.peakGB`; `memory.stagePeakGB` per stage), any warning left and why, and the next
   OpenFOAM steps the log names, such as `splitMeshRegions` for regions.

## Runs with a record

For a parameter study, or a mesh that others must be able to trust and repeat (needs a version whose
`cutmesh capabilities` works):

```bash
cutmesh request meshDict.json --case-id case01 --run-id r001 -o r001.json
cutmesh run r001.json --json          # mesh in runs/r001/case, record in runs/r001
cutmesh request runs/r001 --case-id case02 --run-id r002 --set surfaceRefinement.walls=2 -o r002.json
cutmesh run r002.json --parent runs/r001 --reason "finer walls" --json
```

- Use a mesh only if `exit_code` is 0 and `quality_status` is `passed`: this needs limits in `meshQuality`.
  A broken limit gives exit code 2, also with `"onViolation": "warn"`.
- Run the same request again only if an entry of `errors` has `retryable` true. A changed setting needs a
  new `case_id`; every run needs a new `run_id` and `output_dir`.
- `manifest.json` lists what changed from the parent, `evidence.json` the checks and the SHA-256 of the
  files, and `resolved_input.json` is the meshDict to mesh again. cutmesh does not rank meshes.

## Limits and when to stop

- **Change only what you may.** Ask, or take from the task, which settings may change and in which range. Do not
  change `meshQuality`, `checkLeaks`, the geometry, the patches or the zones to make a mesh pass. If the limits
  cannot be met within what you may change, stop and say so, with the best result and what would have to change.
- **Fix a budget first**: the number of runs, the time and the cells (`validate` gives a lower bound). Count every
  run, retries too, and start no new one when the budget is spent.
- **Do not repeat blindly.** Run the same request again only if an entry of `errors` has `retryable` true, and
  once. Do not take up a run again that the user stopped.
- **Before you use or hand on a mesh**, check that `report.json` is there, that `run_id` is the run you started,
  that `exit_code` is that of the command, and that `quality_status` is `passed`. If a check is missing or the
  limits were not given, say so instead of calling the mesh good.
- **Report** what you ran and what you did not, the limits and the figures, the warnings left, where the record is,
  and what cutmesh cannot tell: that the simulation will converge or be accurate.

## Rules of thumb

- Each extra surface level gives about 4x the cells near that surface, and each extra volume level
  about 8x in that volume. Refine locally with `refinementRegions` and `distanceRefinement`.
- Curved surfaces of many radii: `curvatureRefinement` (`angle` per cell, `maxLevel`) refines each one
  only as far as its radius needs, instead of one high `surfaceRefinement` level for the whole solid.
- Gaps need about 3 cells across. Use `autoGapRefinement` or `gapRefinement`.
- Thin walls need cells about as thick as the wall, or fluid joins across them (`leak.throughWall`):
  refine that solid. Raise `fillThinWalls` only when `leak.fillThinWallsExhausted` is reported.
- Keep rotating-zone cylinders a few cells away from walls and baffles.
- To tune layers, change only `addLayers` (or `meshQuality`) and run `cutmesh mesh ... --layers-only`: it
  starts from the mesh before the layers kept by the last full run (exit 1 if anything else changed,
  or `meshQuality.maxNonOrtho` when `mergeMaxNonOrtho` is not set: it is also the merging limit).
- Do not repair a broken STL by changing mesh settings: report open edges, non-manifold edges or a wrong
  volume to the user.

## Warning codes

| Code | What to do |
|---|---|
| `meshDict.unknownKey` | The key is ignored: fix its spelling (the message names the closest known key) or remove it. |
| `meshDict.duplicateKey` | Only the last value of the key is used: remove the others. |
| `meshDict.deprecated` | Use the key the message names instead; the old one goes in the next major version. |
| `meshDict.snapTolerance` | Keep snapTolerance within 0.2 to 0.45 (default 0.3). |
| `meshDict.unknownSolid` | Use the solid names of the domain STL (the log line 'domain: ... regions [...]' lists them). |
| `stl.openEdges` | Close the STL (watertight surface), or give insidePoint (a point in the fluid) to mesh it with its holes; without it inside/outside may be wrong near them. strictInput true stops here. |
| `stl.nonManifoldEdges` | Repair the STL so that each edge has two triangles; strictInput true stops here. |
| `stl.inconsistentOrientation` | Orient all triangles of the STL consistently (normals out of the fluid); the volume check is skipped. |
| `size.memory` | Lower the refinement levels or raise baseCellSize, or mesh on a machine with more memory. |
| `size.cellsLargerThanDomain` | Lower baseCellSize, or refine the surfaces (surfaceRefinement), to at least 3 cells across the fluid (one for a 2D mesh); check the unit of the STL (metres). |
| `cylindricalBase.cartesianOnly` | Remove fillThinGaps / fillThinWalls / thinCutCells, or refine the surfaces one level more (see the manual). |
| `cylindricalBase.stlClipped` | Raise baseMesh.rOuter (or the outer block radius) to cover the STL. |
| `distanceRefinement.noPatch` | Name patches (solids) of the domain STL in distanceRefinement.patches. |
| `mesh.facesSharedByMoreThanTwoCells` | Internal error of the cut: report it with the STL and the meshDict. |
| `externalFlow.seedOutside` | Move externalFlow.seed into the fluid (outside the bodies, inside the box). |
| `fluid.separateRegions` | Check for gaps closed by the mesh: refine there (gapRefinement, autoGapRefinement) or check the STL. |
| `fluid.bothSides` | The mesh has no wall where the fluid is on both sides of the surface: put insidePoint (externalFlow.seed) in the fluid, not in a body, and close the holes of the solids the message names (a hole larger than about 1.5 cells of the surface level lets the fluid in). A plate must have a thickness. |
| `volume.mismatch` | Check that the STL is closed and not self-intersecting, or refine where fluid thinner than the cells was lost. |
| `boundary.farFromSTL` | The STL is probably not watertight: close it. |
| `boundary.solidLost` | Refine the solids the message names (surfaceRefinement) to cells smaller than they are, or take them out of the STL if the mesh does not need them. |
| `boundary.symmetryPlaneNotPlanar` | Refine where the log says (a body, or a feature thinner than the cells, meets the plane and bends its faces), or give the patch the type symmetry. |
| `leak.throughWall` | Fluid on both sides of a solid wall is joined: refine that solid at the positions given (surfaceRefinement of that solid, refinementRegions) to cells about as thick as the wall. Raise fillThinWalls only when leak.fillThinWallsExhausted is reported too. |
| `leak.fillThinWallsExhausted` | Raise fillThinWalls, or refine the thin walls. |
| `mesh.wallPockets` | Tiny cells against a wall that only one cell joins to the fluid can give extreme pressures in the solver: look at them (checks.wallPockets gives their cells and where) before running it. A refinementRegions entry around one removes it, but the mesh changes elsewhere too and others can appear: check the warning again. |
| `mesh.openCells` | Cells whose faces do not close them: checkMesh fails on those with closedness over 1e-6, and solvers can diverge there. Look at them (checks.openCells gives the cells and where): from the layers, mesh again without addLayers to see if the mesh before the layers has them; report them with the STL and the meshDict. |
| `zone.notRevolution` | Check the rotating zone's origin and axis (a sliding zone must be a surface of revolution about them). |
| `zone.foreignDictionary` | A dictionary written by hand names a zone this mesh does not have: update or remove it. |
| `quality.criteria` | Faces break meshQuality: refine where the log lists the worst faces. Do not relax the limits to make a mesh pass: that is for whoever set them to decide. |
| `mesh.facePyramids` | Faces whose pyramid to a cell centre is inverted: checkMesh fails on them and solvers can diverge there (checks.checkMeshLimits.facePyramids counts them as openfoam.org and openfoam.com compute warped faces). Report them with the STL and the meshDict; from the layers, lower the layer thickness or the number of layers. |
| `quality.checkMeshLimits` | Faces over OpenFOAM's checkMesh limits (non-orthogonality 70, skewness 4; checks.checkMeshLimits gives the worst and where): refine there (refinementRegions), or, if the solver settings allow them (non-orthogonal correctors), put the limits that the user of the mesh accepts in meshQuality. |
| `regions.regionPropertiesStale` | Update or remove the hand-written constant/regionProperties. |
| `regions.regionPropertiesMissing` | Add the regions the message lists to the hand-written constant/regionProperties. |
| `decompose.staleProcessors` | Remove the processor directories left from an earlier mesh or run. |
| `layers.invalidCells` | Lower the layer thickness or the number of layers. Do not relax meshQuality to keep them: that is for whoever set the limits to decide. |
| `convert.notConverted` | The snappyHexMesh entry the message names is not in the meshDict: add its effect by hand (or change the case as the message says), or keep it out if the mesh does not need it. |
