# cutmesh for AI agents

cutmesh makes OpenFOAM meshes (`constant/polyMesh`) from STL surfaces (closed, or with holes and a point in
the fluid): an octree of hexahedra
cut by the surface into polyhedra. One JSON file, the meshDict, holds every setting. This file tells an
agent how to go from a goal ("mesh this STL for an MRF run") to a mesh that meets its quality criteria,
without a person in the loop. The manual is at https://mmer547.github.io/cutmesh/en/manual.html, and the
meshDict reference is at https://mmer547.github.io/cutmesh/en/meshdict.html.

## What cutmesh does and does not do

- It meshes the inside of a closed (watertight) STL (`domain`), or a box with bodies taken out
  (`externalFlow`: closed bodies by a mesh boolean with `pip install manifold3d`; bodies with holes, or
  without manifold3d, by a fill from `externalFlow.seed`, `"method": "fill"`). Each STL solid becomes a patch. Wavefront OBJ
  (each group a solid), legacy VTK polydata and gzipped files (`.stl.gz`) are read as well as STL.
- Refinement: per surface (`surfaceRefinement`), feature edges (`featureLevel`, `featureRefinement`),
  boxes, cylinders, spheres, cones, lines and closed STLs (`refinementRegions`: inside, outside or near
  them), distance bands from patches (`distanceRefinement`), curved surfaces (`curvatureRefinement`:
  cells that turn the surface by at most an angle) and narrow gaps (`gapRefinement`, `autoGapRefinement`).
- Rotating zones cut into the mesh: MRF (cellZone + `MRFProperties`) or a sliding mesh (`"ami": true`:
  two cyclicAMI patches + `dynamicMeshDict`). It also does named regions for conjugate heat transfer
  (`regions`), a cylindrical base mesh (`baseMesh`), prism layers (`addLayers`) and a decomposed case
  (`decompose`).
- An STL with holes (not watertight) meshes with `insidePoint`, a point in the fluid: the fluid is filled
  from it without crossing the STL. Holes smaller than about 1.5 cells of the surface level are closed; through
  a larger one meshing stops with the error `insidePoint.leak` (`at`: near the hole, `file`: the path out, VTK).
  Close that hole in the STL. Lowering that solid's `surfaceRefinement` level (coarser cells) also closes it;
  refining makes it larger in cells. It does not repair self-intersections: fix those in a CAD or STL tool.
  It does not set up boundary conditions or solver settings, write 2D or pure tetrahedral meshes, or
  read blockMesh input.
- From a snappyHexMesh case (`system/snappyHexMeshDict`, `system/blockMeshDict`, the surfaces in
  `constant/triSurface`), `cutmesh convert -case DIR` writes a meshDict with snappyHexMesh's patch
  names, and `cutmesh mesh -case DIR --snappy` meshes it in one go. What has no counterpart is in the
  log (`convert:` lines), in the meshDict's `"//convert"` and in the report's `convert.notes`; entries
  that would change the boundary or zones are warnings (`convert.notConverted`).

## Workflow

1. **Pick a template.** `cutmesh templates` lists them, and `cutmesh templates --json` also gives the
   files each one reads and what to edit. `cutmesh init --template NAME -o CASEDIR/meshDict.json` writes one.
   - `internal_flow`: flow inside a closed STL (pipe, duct, valve).
   - `boundary_layers`: the same, with prism layers on the walls.
   - `external_flow`: bodies in a box (vehicle, building).
   - `mrf`: a rotating part, solved in a rotating frame.
   - `ami`: a rotating part on a sliding mesh.
   - `cylindrical_base`: a round vessel on a cylindrical base mesh.
   - `regions_cht`: fluid and solids for conjugate heat transfer.

   For every key with its default, see `examples/all_options/meshDict.en.json`. For the JSON schema,
   run `cutmesh schema --lang en`.
2. **Edit the meshDict.**
   - Set `domain` (or `externalFlow`) to the STL path, relative to the meshDict.
     With one STL per boundary (inlet.stl, outlet.stl, walls.stl), give `domain` the list of them: a file
     with one solid names its patch by the file name, one with several by the solid names.
   - The STL solid names are the patch names. Use them in `patchTypes` (default `wall`),
     `surfaceRefinement` and the other per-patch keys. `patchNames` renames solids and merges solids
     given one name into one patch; the other keys then use the new names.
   - `baseCellSize` is the level-0 cell edge. A cell of level L is `baseCellSize / 2^L`. Start with about
     1/20 of the passage width or body size, and refine the surfaces 1 to 3 levels.
   - Keys starting with `_` or `//` are comments.
3. **Validate.** `cutmesh validate meshDict.json --json` reads the meshDict and the STLs without meshing.
   - It reports `errors`, each with the key `path` (such as `rotatingZones[0].cylinder.radius`) and a `hint`.
   - It also reports `warnings`, each with a stable `code`.
   - `input` gives the STL solids, repairs, maximum level, smallest cell and a lower bound of the cell
     count (the mesh has 1.3 to 30 times as many cells).

   Fix every error. Fix the warnings unless you have a reason to keep them.
4. **Mesh.** `cutmesh mesh meshDict.json --json` writes `CASE/constant/polyMesh` and
   `CASE/cutmesh_report.json`. It prints the same report on stdout, and the log goes to stderr. Read these
   fields:
   - `status` (`ok`, `warn`, `error`) and `exitCode`.
   - `mesh.cells` and `mesh.patches`.
   - `quality`: `maxNonOrth`, `maxSkewness`, `nNegVol`, `nOpenCells`, and `quality.criteria` with `meshQuality`.
   - `checks.leak.lines`: lines through a solid wall, where (`checks.leak.at`), and the file with all of
     them (`checks.leak.file`, VTK in the case, for ParaView).
   - `checks.volume`: the mesh and STL volume, and their difference.
   - `checks.fluidRegions`.
   - `checks.wallPockets`: groups of tiny cells against a wall that only one cell joins to the fluid (`count`,
     and per group `cells`, `joinedTo`, `volumeRatio`, `at`); solvers can give extreme pressures there.
   - `checks.openCells`: cells whose faces do not close them (`count`; `geometric`, closedness over 1e-6,
     which checkMesh fails on; `topological`, edges without a partner; per cell `cell`, `closedness`, `at`).
   - `checks.checkMeshLimits`: the faces over checkMesh's limits (`maxNonOrtho` 70, `maxSkewness` 4): per
     limit `over` and the 3 `worst` with where they are. A limit `meshQuality` does not set gives the warning
     `quality.checkMeshLimits`.
   - With `addLayers`, `layers`: per patch (`layers.patches`) the wall points with layers of full thickness,
     reduced ones and none (`coverage`), and the thickness of the cell outside the layers over the outermost
     layer (`thicknessRatio`: `median`, `p95`, `max` and where it is, `maxAt`, the faces over 10, 100 and 1000,
     `over`, and the 10 worst faces with their cells, `worst`), and its time (`layers.seconds`: `setup`,
     `iterations`, `result`).
   - `timings` and `memory`: the seconds and the peak resident memory in GB of each stage
     (`memory.stagePeakGB`), and the peak of the run (`memory.peakGB`).
5. **Check and fix.**
   - Act on each entry of `warnings` by its code (table below), and mesh again.
   - Before handing the mesh to a solver, aim for:
     - no warnings
     - `nNegVol` 0 and `nOpenCells` 0
     - `maxNonOrth` under 70 and `maxSkewness` under 4 (OpenFOAM's checkMesh limits)
     - `checks.leak.lines` 0
     - `checks.fluidRegions` as expected
     - with layers, `layers.coverage.full` near 1 and `layers.thicknessRatio.p95` not far above `expansionRatio`
       (a large ratio means a jump from the layers to the cells outside: more layers, or a thicker last layer)
   - Put the case's limits in `meshQuality` (`"onViolation": "error"` makes a breach exit 2), and set
     `"checkLeaks": "error"` to make a leak exit 2.
   - To check a written mesh again, run `cutmesh check meshDict.json --json` (or `cutmesh check -case DIR`).
6. **Report** the cell count, the quality figures and any warning you kept, with the reason.

## Exit codes

0 ok, 1 the input is wrong (meshDict, STL, files, command line), 2 the mesh breaks its quality criteria
(the mesh is written for inspection), 3 any other failure (report it with the STL and the meshDict).

## Tips

- Cell count grows about 4x for each extra surface level and 8x for each extra volume level. Refine
  locally (`refinementRegions`, `distanceRefinement`) instead of everywhere.
- Narrow gaps that close in the mesh (`fluid.separateRegions`) need about 3 cells across. Use
  `autoGapRefinement` or a local level.
- Thin solid walls need cells about as thick as the wall on both sides, or fluid leaks across
  (`leak.throughWall`). Refine that solid. `fillThinWalls` does not keep every wall thinner than the
  cells: raise it only when `leak.fillThinWallsExhausted` is reported.
- A rotating zone's cylinder must not cut the walls or the baffles. Keep a gap of a few cells.
- With `regions`, split the mesh with `splitMeshRegions -cellZonesOnly -overwrite` (the log gives the
  command).
- Large meshes: `validate` first, since its cell estimate stops runs that cannot fit in memory.
- Tuning layers: after a run with `addLayers`, change only `addLayers` (or `meshQuality`) and run
  `cutmesh mesh meshDict.json --layers-only --json`. It starts from the mesh before the layers that the
  first run kept (`CASE/cutmesh_prelayers.npz`) and gives the mesh a full run would. If any other setting or
  an STL changed, it stops with exit 1: mesh again without `--layers-only`. Without `mergeMaxNonOrtho`,
  `meshQuality.maxNonOrtho` is also the limit of the cell merging, so a change of it needs a full run.
- `quality.nBadTetDecomp` counts the face-triangle tets of non-positive volume, in the tet decomposition
  that particle tracking and sampling use (finite-volume solvers do not). `quality.badTetDecompAt` gives
  where the worst are, and `badTetDecompWhere` the faces per patch. They matter only for Lagrangian,
  streamline or probe work.

## Warning codes

Each WARNING line of the log, and each entry of `warnings` in the report, has a code that does not change
between versions, even when the log text does.

<!-- warning codes: generated from cutmesh/report.py WARNING_CODES (tests keep them equal) -->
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
| `quality.criteria` | Faces break meshQuality: refine where the log lists the worst faces, or relax the criteria. |
| `mesh.facePyramids` | Faces whose pyramid to a cell centre is inverted: checkMesh fails on them and solvers can diverge there (checks.checkMeshLimits.facePyramids counts them as openfoam.org and openfoam.com compute warped faces). Report them with the STL and the meshDict; from the layers, lower the layer thickness or the number of layers. |
| `quality.checkMeshLimits` | Faces over OpenFOAM's checkMesh limits (non-orthogonality 70, skewness 4; checks.checkMeshLimits gives the worst and where): refine there (refinementRegions), or, if the solver settings allow them (non-orthogonal correctors), put the limits you accept in meshQuality. |
| `regions.regionPropertiesStale` | Update or remove the hand-written constant/regionProperties. |
| `regions.regionPropertiesMissing` | Add the regions the message lists to the hand-written constant/regionProperties. |
| `decompose.staleProcessors` | Remove the processor directories left from an earlier mesh or run. |
| `layers.invalidCells` | Lower the layer thickness or the number of layers, or relax meshQuality. |
| `convert.notConverted` | The snappyHexMesh entry the message names is not in the meshDict: add its effect by hand (or change the case as the message says), or keep it out if the mesh does not need it. |
<!-- end of warning codes -->

## Working on cutmesh itself

Tests: `python -m unittest discover -s tests` (build the Rust extension first with
`python tools/build_rust.py`). Meshes must not change unless a change means to change them:
`python benchmark/same_mesh.py BASE_TREE HEAD_TREE` compares two checkouts, and
`python benchmark/same_threads.py` compares the meshes made with 1, 2 and 4 threads. See `docs/guide.md`.
`python benchmark/resolutions.py` meshes the synthetic shapes at 12 to 48 cells across and fails on a finding
that is not known (`benchmark/resolutions_known.json`): remove the entries a change fixes.
Check every change on the rotor-stator examples too (`examples/stirred_tank/meshDict_stator_1mm.json` and
`meshDict_stator.json`, gaps of 1 mm and 0.5 mm): both are in `same_mesh.py`, `same_threads.py` and
`check_openfoam.py`; report their time, peak memory and quality with the change.
