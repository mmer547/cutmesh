# Changelog

Changes in each version of cutmesh, the same as the News on the documentation site. See "meshDict compatibility" in the manual for versioning and meshDict compatibility.

## v3.0.0 (2026-12-30)

**Runs with a record.** `cutmesh run request.json` keeps the input in effect, a verdict on the quality, the environment, what changed and the SHA-256 of the files beside the mesh ([#175](https://github.com/mmer547/cutmesh/pull/175), [#176](https://github.com/mmer547/cutmesh/pull/176)).

- `cutmesh request` makes a request file from a meshDict or an earlier run. `--set` changes a setting.
- The quality is passed, failed or not evaluated. Without limits it is never passed. A broken limit gives exit code 2, also with `onViolation` `"warn"`.
- With `--parent` and `--reason`, the record lists what changed from an earlier run, and why.
- `resolved_input.json` makes the same mesh again with the same version on the same machine.
- `validate` and `check` take a request file too.
- `cutmesh capabilities` prints what this version can and cannot do, and `cutmesh schema NAME` the JSON schemas of the input and output.
- `examples/study` is an example of a study that makes meshes of different settings.

**Python API.** `cutmesh.mesh`, `validate`, `check` and `run` are public ([#174](https://github.com/mmer547/cutmesh/pull/174)). They return the same results as the commands. Only the names in `cutmesh.__all__` are public.

**Validation cases.** Ten flow and heat conduction cases, computed on cutmesh meshes and compared with exact solutions and published values, are on the documentation site: [Validation cases](https://mmer547.github.io/cutmesh/en/validation.html). Two are off by more than 5%: a narrow gap with only 3 cells across it, and a pipe solved with k-ω SST and wall functions. `examples/validation` makes the shapes, the meshes and the OpenFOAM files.

**Q&A.** What to look at and which settings to change when a mesh or a run goes wrong is on the documentation site: [Q&A](https://mmer547.github.io/cutmesh/en/faq.html).

**Changes in behavior**
- The copyright notices and licences of the Rust crates and the Rust standard library in the wheels are now in `LICENSE-THIRD-PARTY.txt`, which the wheels hold.
- `--help` after a subcommand, as in `cutmesh run --help`, is about that subcommand only.
- Ctrl-C gives exit code 130, and the interruption is in the `--json` result and the report of the case.
- A key given more than once in a meshDict gives the warning `meshDict.duplicateKey`. The value used, the last one, is the same as before.
- On a Japanese Windows, `cutmesh schema --lang en` no longer stops halfway when its output goes to a file.
- Every number in the meshDict schema has its unit (`x-unit`).
- The hints of the warnings no longer suggest relaxing the criteria: that is for whoever set them to decide.

**What stays the same**
- No meshDict key was removed or renamed. A meshDict of 1.x or 2.x works as it is.
- Meshes are made in the same way. The 16 example meshes are all the same as with v2.18.3.
- The commands there were, `cutmesh_report.json` and the meaning of exit codes 0 to 3 are the same.

**Checked with AI agents.** With the public documents alone, an agent made runs with a record and a second run with one setting changed, without help. Given limits that cannot be met, an agent did not relax them and stopped after the runs it was allowed (`benchmark/agent_check`).

This version also has a wheel for macOS arm64 (Apple Silicon).

## v2.18.3 (2026-12-29)

**The layers are no longer lost at the edge where a curved wall meets a flat face ([#172](https://github.com/mmer547/cutmesh/issues/172)).** On shapes such as a sphere cut by a symmetry plane, small wall faces turned the wrong way and dents in the wall appeared around the edge, and the layers were lost in a chain from there.

- No wall faces are made between the arc of the edge and its chords.
- The cut is no longer bent just beside a vertex snapped onto the edge, which made the dents.
- There are no new settings. The defaults of `featureCaps` and `exactFeatureCut` stay as they are.
- Meshes of shapes with curved edges change slightly.

| Wall points of a sphere (32 cells per diameter, 4 layers) | v2.18.2 | v2.18.3 |
|---|---:|---:|
| Half sphere: full thickness | 88% | 96% |
| Half sphere: no layers | 4.6% | 0% |
| Quarter sphere: full thickness | 36% | 80% |
| Quarter sphere: no layers | 31% | 0% |

- Some points can still be without layers where the triangles of the STL are larger than the cells, or with only about 16 cells per diameter.

## v2.18.2 (2026-12-29)

**The memory limit of v2.18.1 also holds for an STL with many slender triangles ([#170](https://github.com/mmer547/cutmesh/issues/170)).** v2.18.1 estimates how many points it would put on the STL's surface and, over 100 million, puts none and takes the exact distance to the STL instead. Slender triangles can need more than 30 times the estimate, and the points were then made although they were over the limit.

- The points are counted while they are made. Over 100 million in all, it stops there and the exact distance decides.
- Up to 100 million points nothing changes. The 16 example meshes are all the same as with v2.18.1.
- Only the number of these points is limited, not the memory of the whole run.
- There are no new settings.

## v2.18.1 (2026-12-28)

**No more running out of memory where the STL is large for the smallest cell ([#168](https://github.com/mmer547/cutmesh/issues/168)).** To see which cells are near the STL, points were put all over its surface, two smallest cells apart. A far boundary, or a cylindrical base mesh graded finely to a wall, needed hundreds of millions of them, and the run could stop with `memory allocation of ... bytes failed` before meshing.

- Where more than about 100 million points would be needed, none are made: the exact distance to the STL decides.
- Below that nothing changes. The 16 example meshes are all the same as with v2.18.0.
- There are no new settings.

| Mesh | v2.18.0 | v2.18.1 |
|---|---:|---:|
| Gap between cylinders (radial cells down to 8 µm, 0.22 million cells) | stops, out of memory | 0.86 GB |
| Peak memory of the flow round a car (120 × 44 × 20 m, cells down to 6.25 mm, 11.6 million cells) | 28.4 GB | 18.0 GB |

- The car's mesh has the same number of cells, non-orthogonality, skewness and layer coverage as with v2.18.0.

## v2.18.0 (2026-12-27)

**The ends of the layers ([#166](https://github.com/mmer547/cutmesh/issues/166)).** Leaving one point at the end of the layers without them made the points beside it thinner, and those were then left out too, so that the layers could be lost over wide areas. Also, where only some points of a face are extruded, its `nLayers` thin wedge cells lie on top of each other, and the cell velocity of the solver went far wrong there.

- The wedges on top of each other at the ends of the layers become one cell. A face stays as it is where that cell would be invalid or over `maxNonOrtho` or `maxSkewness`. The line `addLayers: the layer cells of ... wall faces at the ends` of the log gives the number.
- The default of `addLayers.maxThicknessSlope` is 1 instead of 0.5: the layers are no longer lost in a chain around the points left out.
- There are no new settings.

Results (DrivAer Fastback, simpleFoam, the course settings):

| | 3 layers: v2.17.0 | v2.18.0 | 5 layers: v2.17.0 | v2.18.0 |
|---|---:|---:|---:|---:|
| Points with layers of full thickness | 77% | 84% | 49% | 74% |
| Points without layers | 13% | 12% | 43% | 17% |
| Median of the largest velocity (iterations 201 to 1,000) | 50 m/s | 28 m/s | 31 m/s | 25 m/s |
| Its largest value there | 107 m/s | 28 m/s | 83 m/s | 26 m/s |
| Cd (mean of iterations 501 to 1,000) | 0.274 | 0.270 | 0.289 | 0.275 |

- The course computes a Cd of 0.264 with 3 layers and 0.278 with 5.
- With 3 layers run to 2,000 iterations, the mean Cd of iterations 1,001 to 2,000 is 0.274 for both versions: the difference with 3 layers is within the variation from iteration to iteration.
- The 312 synthetic runs have no unexpected findings. Of the 16 example meshes only `tank_layers`, which has layers, changed (points with full thickness from 97.1% to 98.8%).

## v2.17.0 (2026-12-26)

**Flat walls stay flat ([#158](https://github.com/mmer547/cutmesh/issues/158)).** Where a gap narrower than the cells closes, such as between a tyre and the ground, one face could have some of its vertices on the ground and the others on the tyre. Such faces stayed in the ground patch, tilted by 10 to 23°. With a moving ground (a fixed velocity along it), the fluid went in and out through them, and the velocity in a cell deep in the gap became far too large.

- Faces of a flat wall with vertices on another wall are divided. With three or more vertices in a row in the plane, that part stays and the rest goes to the patch of the other wall. With two or fewer, the whole face goes to the other wall.
- Only flat patches of type `wall` are concerned. The faces of inlets and outlets do not change.
- The line `patches: ... faces of flat walls reaching onto another wall` of the log gives the number.

Results (DrivAer Fastback, 3 layers; ground with `fixedValue` 16 m/s, simpleFoam, the course settings):

| | v2.16.0 | v2.17.0 |
|---|---:|---:|
| Tilted ground faces (over 0.5°) | 23 | 0 |
| To 2,000 iterations | completed | completed |
| Median of the largest velocity, iterations 1,001 to 2,000 | 163 m/s | 50 m/s |
| Its largest value there | 406 m/s | 139 m/s |
| Mean Cd there | 0.272 | 0.274 |

- The large velocities left are on the sides of the wheels, in wedge-shaped cells where the layers end. A later version will deal with them.
- The 312 synthetic runs have no unexpected findings. The 16 example meshes are the same as with v2.16.0.

## v2.16.0 (2026-12-26)

**Skewed wall faces mended ([#156](https://github.com/mmer547/cutmesh/issues/156), [#158](https://github.com/mmer547/cutmesh/issues/158)).** Most faces skewed over checkMesh's limit of 4 were small triangles with a short edge, made where the wall passes close to a vertex of a cell. They are folded far from the next wall face or meet it at one point only, so they could not be joined to it (v2.11.2).

- One short edge of such a face is collapsed: one end is joined to the other, and no vertex is moved elsewhere.
- An edge goes only where the cells around it stay closed and valid, the fluid changes by at most 2% of the cell, and no vertex leaves a patch or a zone interface.
- This works with `mergeWallFaces` `true` (the default). The `short edges:` line of the log gives the number collapsed.

**No splits for thin walls that cannot be kept.** `fillThinWalls` kept splitting for walls far thinner than the cells of its last pass (under a quarter of their size). Such walls vanish all the same, and only small cells are left. Those cells are no longer split; the `thin walls:` line of the log gives their number. The leak warning still reports a wall that is not kept.

| Default settings | | v2.15.0 | v2.16.0 |
|---|---|---:|---:|
| Axial fan | Faces skewed over 4 | 308 | 17 |
| | Cells | 1,476,529 | 1,417,246 |
| | Leak lines (both counted by the new check below) | 21,408 | 385 |
| DrivAer (notchback) | Faces skewed over 4 | 28 | 10 |
| Vertical-axis turbine | Faces skewed over 4 | 11 | 1 |
| Centrifugal pump | Faces skewed over 4 | 7 | 0 |
| DrivAer Fastback (3 layers) | Faces skewed over 4 (largest) | 8 (43.4) | 2 (6.8) |

- The fan's blades have a film of solid about 0.05 mm thick at their roots (the surface cells are 2.7 mm). There are fewer leak lines because there are fewer useless small cells there. v2.16.0 does not keep the film either: to keep it, refine there.

**Thin walls the leak check missed.** The leak check looked for walls at 16 points along each line, and missed walls thinner than the distance between the points. It now looks at the crossings with the STL too, so a leak warning can appear where there was none before.

**Also:**

- A face standing across a flat patch (over 60° from it) goes to the other wall beside it. Faces closing a gap narrower than the cells, such as between a tyre and the ground, went to the ground patch only because it was the closest. In DrivAer Fastback, the ground faces tilted over 45° go from 72 to 0.
- When a cell was invalid before the layers, the iterations of the layers end once nothing changes any more. They used to repeat the same state to the last one (69 iterations).

**Checks:** the 312 synthetic runs have no unexpected findings. 15 of the 16 example meshes are the same byte for byte. In `helical_coil`, one face at the rim of the inlet goes from the patch `inlet` to `walls`, with the same quality figures. In the rotor-stator example with a gap of 0.5 mm (about 1.97 million cells), looking for skewed faces takes about 1.6 s (about 3% of the total).

## v2.15.0 (2026-12-26)

**No small cells in narrow gaps ([#158](https://github.com/mmer547/cutmesh/issues/158)).** The default of `fillThinGaps` is 0 instead of 2. `fillThinGaps` splits cells with fluid inside but no corner in the fluid, to keep gaps thinner than the cells. In DrivAer, those splits made small cells deep in the wedge where a tyre meets the ground (the smallest cell at the front contact: 56 mm³). Without them such cells are dropped, and the gap closes there.

DrivAer Fastback (no layers; `fillThinWalls` and `thinCutCells` at their defaults):

| | `fillThinGaps` 2 | `fillThinGaps` 0 |
|---|---:|---:|
| Faces with a volume ratio to the neighbour below 0.01 | 34 | 8 |
| Faces skewed over 4 | 18 | 8 |
| Largest skewness | 10.1 | 44.3 |
| Wall pockets | 1 | 0 |
| Smallest cell at the front contact | 56 mm³ | 600 mm³ |
| Leak lines, fluid volume | 25, the same | 25, the same |

- The largest skewness, 44.3, is a thin triangular wall face of 0.48 mm² inside a rear wheel. It meets the next wall face at one point only, so it cannot be joined to it ([#156](https://github.com/mmer547/cutmesh/issues/156)).
- With the layers of v2.14.0 (3 layers) on this mesh, simpleFoam (the course settings) ran to 400 iterations without diverging.

Elsewhere:

- The 312 synthetic runs have no unexpected findings, and 4 of the 5 known findings are gone (`star_prism` at 12, 27 and 36 cells across, `cube_rotated` at 15). They are taken out of `benchmark/resolutions_known.json`.
- 13 of the 16 example meshes changed.
  - The tank examples (the rotor-stator ones with gaps of 0.5 mm and 1 mm too) each have about 77 cells fewer. The fluid volume difference, fluid regions, warnings, checkMesh limits and leaks are the same.
  - The 8 showcase meshes keep their cell counts, and their volume errors move by about 1e-6.
- To keep a gap thinner than the cells, refine it with `gapRefinement` or `autoGapRefinement`, or set `fillThinGaps` to 2 (the former behaviour).

## v2.14.0 (2026-12-26)

**Cells that jump in size at the ends of the layers ([#158](https://github.com/mmer547/cutmesh/issues/158)).** Where the layers were made thinner than their target, the outermost layer cell met a much larger cell outside the layers. The layers are thinned where their thickness is halved at bad cells, and in narrow gaps. The DrivAer mesh (3 layers) had 102 faces where the volume ratio to the cell outside was below 0.01. simpleFoam diverged from such places right after the velocity limit was lifted (above a rear wheel, and at a tyre's contact with the ground).

- 87 of the 102 faces were where one point alone of a layer face was extruded; the layer cells there are thin spikes.
- At all of them the layers were thinner than their target.

Changes:

- `addLayers.minVolumeRatio` (default 0.05): where the outermost layer cell has less than this fraction of the volume of the cell outside it, layers made thinner than their target are left out.
  - The target is the thickness before narrow gaps limit it.
  - Layers at their target thickness stay, so layers made thin on purpose (by `yPlus` and the like) do not change.
  - The check runs within the validity iterations of the layers.
- `addLayers.minEndThickness` (default 0.5): a point that would be the only extruded point of a layer face gets no layers where its thickness was cut below this fraction of its target.
- Both set to 0 give the layers as before.
- The log line `addLayers: no layers at wall points: ...` gives the wall points left without layers.

Results (DrivAer Fastback, 3 layers; `fillThinGaps`, `fillThinWalls` and `thinCutCells` 0):

| | v2.13.0 | v2.14.0 |
|---|---:|---:|
| Faces with a volume ratio to the cell outside below 0.01 | 102 | 0 |
| Faces with a volume ratio below 0.05 | 1,423 | 0 |
| Largest non-orthogonality | 70.6° | 67.0° |
| Wall faces with layers | 92,609 | 89,403 |
| simpleFoam (the course settings) | diverged at iteration 270 | ran to 1,000 iterations |

- On the v2.14.0 mesh, the mean over iterations 501 to 1,000 was Cd 0.2712 and Cl 0.0242.
- Of the examples only `tank_layers` changed: the wall points with full layers went from 97.5% to 97.1%. The other 15 meshes and the 312 synthetic runs are unchanged.

## v2.13.0 (2026-12-25)

**Internal flow meshes from one STL per boundary.** `domain` can be a list of files, one per boundary. STLs split as OpenFOAM's `constant/triSurface` often holds them (`inlet.stl`, `outlet.stl`, `walls.stl`) are used as they are, without merging them into one file.

```json
"domain": ["inlet.stl", "outlet.stl", "walls.stl"]
```

- Together the files must close the domain, with the vertices on the seams between files at the same coordinates. They are taken as one STL with several solids would be.
- A file with one solid names its patch by the file name without its extensions and `.gz` (`inlet.stl`: `inlet`); the solid name in the file is not used. Solids are counted by name, so repeated blocks `solid ascii` are one solid.
- A file with several solids names the patches by the solid names.
- Patches of one name make one patch. To rename them, use `patchNames` as before.
- `cutmesh validate` gives an error for an empty list, a missing file (with its place, as `domain[1]`) and a file given twice.
- OBJ, VTK and gzipped files can be mixed in. `--layers-only` stops when any file of the list changed.
- The meshDict schema and the meshDict editor of the documentation site take the list too. In the editor, the file names are separated by commas. Selecting the STLs of the boundaries together in Load STL gives the patch names (a file with one solid: its file name) and the size of the whole, and puts the list in `domain`.

A `domain` that names one STL works as before.

## v2.12.0 (2026-12-24)

**Face pyramids that the checkMesh of openfoam.com fails ([#158](https://github.com/mmer547/cutmesh/issues/158)).** checkMesh of OpenFOAM v2606 found 21 inverted face pyramids in the DrivAer mesh (3 layers) where cutmesh counted none.

- The two lines of OpenFOAM put the face centre in different places. openfoam.org (which cutmesh used) weights the triangles by their area vectors projected on the normal, with a sign; openfoam.com weights them by the magnitude of their areas, and takes a triangle's centroid.
- On a face that is not flat the two centres differ, and a pyramid that is right with one can be inverted with the other.

Changes:

- The quality check (`quality`) computes the orientation, pyramids, non-orthogonality and skewness with both centres and takes the worse; `quality.nBadPyramidsOrg` and `nBadPyramidsCom` give each count.
- The cell test of the layers and the merging (`cells_bad`) checks both centres too, so no cell inverted with either is made.
- Faces with an inverted pyramid give the warning `mesh.facePyramids` and their count in `checks.checkMeshLimits.facePyramids`; `cutmesh check` then exits 2.

Results: on the DrivAer r3 and r5 meshes, checkMesh v2606 fails 1 check (skewness) instead of 2 (pyramids, skewness). The 312 synthetic runs and the 16 example meshes are unchanged.

## v2.11.6 (2026-12-24)

**Internal faces skewed by the merging ([#156](https://github.com/mmer547/cutmesh/issues/156)).** All the internal faces skewed over checkMesh's limit of 4 came from the merging of small cells; no piece had one before the merging.

- A small piece merged into a cell moves its centre, and a face of that cell then looks skewed from the neighbour.
- Examples: 5.2 in `cube_rotated` at 27 cells across, 4.14 and 4.17 in `thin_channels`, 6.85 in `tank_tilted`.

A skewness test in the merge itself changes the order of the greedy merging. In a turned cube at 12 cells across, for example, another piece was left without a partner, went as a wall sliver, and the edge was dented. So the merging stays as it was, and a pass after it repairs:

- It looks for merged cells with an internal face skewed over 4. Each such cell tries to give back one of the pieces merged into it, the last merged first.
- That is taken only where the cell without the piece is valid and within the limits (skewness 4, `mergeMaxNonOrtho`), and the piece goes to another partner within them, or stays alone, valid on its own.
- Valid means that every face sees the centre, the tets pass, and the wall faces' skewness is within the limit. Otherwise the change is undone.
- The other merges stay as they are. It runs in Rust (`rust/src/merge.rs`), and the log line `merged N cut cells (...)` gives the pieces moved.

Results:

| Case | Faces skewed over 4 |
|---|---|
| `cube_rotated` at 27 cells across | 1 → 0 (PASS) |
| `thin_channels` at 17 and 27 | 1 → 0 (PASS) |
| `stepped_shaft` at 42 | 2 → 0 (PASS) |
| `cube_rotated` at 15 | 2 → 1 (the one left is a wall face on a sharp edge) |
| `tank_tilted` (`benchmark/suites/large.json`) | 3 → 1 (11 before v2.11.2) |
| `tilted_1m`, `tilted_8m` (`scale.json`) | 4 → 1, 11 → 7 |

- 8 of the 312 synthetic runs at 12 resolutions change, none for the worse.
- The 16 meshes of the examples and the showcase, the two rotor-stator examples among them, are the same byte for byte.
- What is left, such as the wall faces at the spikes of `star_prism`, stays in #156.

## v2.11.5 (2026-12-23)

**Gaps in the resolution CI's checks ([#148](https://github.com/mmer547/cutmesh/issues/148)).** `benchmark/resolutions.py` (v2.10.0) exited with 0 in two more cases:

- when a case of the suite had no result, or was skipped;
- when a negative case that must stop (`dirty_open_box_strict`, which strictInput stops with an error) succeeded.

It looked only at the findings in the results, not at what the suite asks. It now counts these as regressions (exit code 1):

- a case without exactly one result at each resolution (missing or duplicated), or skipped;
- a result whose status is not one of the case's `statuses` (the statuses it may end with: ERROR only for `dirty_open_box_strict`);
- a case to reject (`expect: "reject"`) that passes.

This changes a development tool of the CI only; what cutmesh does and its meshes do not change.

## v2.11.4 (2026-12-23)

**Leaks where a solid wall thinner than the cells meets another wall ([#144](https://github.com/mmer547/cutmesh/issues/144)).** The synthetic `thin_walls` (fins 0.004 thick) kept 2 leak lines across the walls where a fin meets another wall:

- at 17 cells across, where the fins meet the top of the box;
- at 39 and 42, where their tips meet the floor.

In both, a solid vertex in the fin (0.0005 off one side) went onto that side, and the fin was gone in the cell on the other side. There were three causes:

- **Per face.** The thin-wall rule (a solid vertex a cell would lose goes onto the middle of the wall) looked at each cell. The cell at the top keeps a solid vertex on another face, so the rule did not act. It now acts too when a face of a cell with vertices on both sides would lose its last solid vertex.
- **The width in a plane.** That vertex lies in the plane of the box's top. The samples of the wall's width all lay in that plane, where inside and outside cannot be told apart, so the width came out infinite. A solid vertex without a width is now measured again a hair off its place (a thousandth of a cell).
- **Strips between feature edges.** At the floor, the vertex went onto the fin's edge (a feature edge) before the snap onto the surface. The rule that leaves a vertex on a narrow strip between two feature edges (#101) reached the far edge only within the snap's reach. Where the solid is thinner than the cell, the reach is now a cell.

Results and scope:

- `thin_walls` at 17, 39 and 42 cells across has no leaks and passes.
- Only 9 meshes change, all of `thin_walls` (of the 12 resolutions); their quality is about the same.
- The 16 meshes of the examples and the showcase, and the other synthetic shapes, are the same byte for byte.

## v2.11.3 (2026-12-23)

**Cut cells more non-orthogonal than checkMesh's limit become merge candidates ([#144](https://github.com/mmer547/cutmesh/issues/144)).** The rotor-stator example with the 0.5 mm gap (`examples/stirred_tank/meshDict_stator.json`) had a largest non-orthogonality of 72.5°, with 20 faces over 70° (the warning `quality.checkMeshLimits` since v2.11.0).

- All of them were between cut cells in the gap that were not small: 0.6 to 1.1 times a grid cell.
- The merging of small cells looks only at cells below `mergeRatio` (0.25) of a grid cell and at non-convex ones, so these were left as they were.

Before the merging, the cut cells with a face over checkMesh's limit of 70° are found and become merge candidates too. As before, a merge is taken only where the merged cell is valid and all its faces are within `mergeMaxNonOrtho` (65° by default). The candidates are found in Rust (`_core.nonorth_pieces`), and the log line `merged N cut cells (...)` gives how many there are.

- The 0.5 mm gap example: largest non-orthogonality 72.5° → 67.9°, faces over 70° 20 → 0, no warning. The largest skewness stays at 3.98, and there are 20 cells fewer.
- Synthetic shapes: `star_prism` at 27 cells across has no faces over 70° any more (3 before; largest 71.3° → 69.9°).
- The meshes that change are those that had such cells before the merging:
  - 27 of the 312 synthetic runs at 12 resolutions. In all of them the largest non-orthogonality is the same or lower, and the faces skewed over 4 and the verdicts do not change.
  - 2 of the 16 meshes of the examples and the showcase: the 0.5 mm gap example, and `helical_coil` (3 more cells merged, the same quality).

## v2.11.2 (2026-12-23)

**Skewed wall faces in the corners of faceted walls ([#144](https://github.com/mmer547/cutmesh/issues/144)).** A cell cut by a faceted curved wall (a cylinder made of facets, for example) can get a small wall triangle on the next facet in its corner.

- Seen from the cell's centre, that face is far off, and its skewness was over checkMesh's limit of 4: 15.4 on the shaft of `tank_tilted` (`benchmark/suites/large.json`).
- It is folded by about 12° from the cell's large wall face, so the joining of coplanar wall faces (`mergeWallFaces`, up to 5°) left it apart.

A wall face skewed over 4, and only such a face, is now joined to a wall face of the same cell and patch it shares an edge with. The join is taken only when the joined face is skewed less than 4 and the two faces fold by 30° at most (each within 15° of the joined face). The log line `wall faces: N faces skewed over 4 joined to a wall face of their cell` gives how many.

| Case | Faces skewed over 4 | Largest skewness |
|---|---|---|
| `tank_tilted` (320,000 cells) | 11 → 3 | 15.4 → 6.85 |
| `tilted_1m` (980,000 cells) | 10 → 4 | 12.7 → 8.12 |
| `tilted_8m` (8.3 million cells) | 16 → 11 | 5.9 → 5.9 |

- Most of the faces left are internal faces. Those need cells merged or vertices moved, which this change does not do (the same goes for what is left in the synthetic shapes).
- Only the cells with two wall faces or more are looked at. In `tilted_8m` the stage takes 1.4 seconds (about a tenth) longer; its peak memory goes from 5.59 to 5.64 GB, and the peak of the process does not change.
- The 16 meshes of the examples and the showcase, and the 312 synthetic runs at 12 resolutions, are the same byte for byte.
- The rotor-stator examples do not change in mesh or time (16 cores: 6.7 seconds for the 1 mm gap, 21 seconds for the 0.5 mm gap).

## v2.11.1 (2026-12-22)

**Pockets of small cells at a wall removed ([#144](https://github.com/mmer547/cutmesh/issues/144)).** Pockets of small cells at a wall (the warning `mesh.wallPockets`, since v2.4.1) can give extreme pressures in solvers ([#111](https://github.com/mmer547/cutmesh/issues/111)). The synthetic shapes meshed at other resolutions had them in `cube_rotated` at 30, 36, 42 and 48 cells across and in `star_prism` at 42.

- In `cube_rotated` at 36, for example, a small cell (0.2 % of its neighbour) had two neighbours: a large cell and another small cell. That other one was removed as a wall sliver, which left the small cell joined to the large cell only.
- It could not be merged either, since the merged cell would not be valid.

After the wall slivers are removed, the small cells left unmerged are looked at in groups. A group that shares faces with only one cell outside it, and is below 1/100 of that cell's volume in all (the ratio of the warning), is removed like the slivers: those faces become walls of that cell. This is done only where the points of the faces it shares are within 0.4 cells of the STL (no dent in the wall). The log line `removed N invalid wall slivers` gives how many of them went in pockets.

- The 5 synthetic meshes lose their pockets and are all PASS. They have 1 to 4 cells fewer, and their volume stays within about 10⁻⁶ of the STL's.
- In `scale`'s `tilted_8m` (about 8.3 million cells), 3 pockets (4 cells) are gone too.
- Only the meshes with pockets change. The other synthetic runs of the 312 at 12 resolutions, and the 16 meshes of the examples and the showcase, are the same byte for byte.
- The rotor-stator examples do not change in mesh or time (16 cores: 6.7 seconds for the 1 mm gap, 21 seconds for the 0.5 mm gap).

## v2.11.0 (2026-12-22)

**A warning for faces over checkMesh's limits ([#144](https://github.com/mmer547/cutmesh/issues/144)).** Faces over OpenFOAM checkMesh's limits (non-orthogonality 70, skewness 4) gave the status `ok` and no warning unless `meshQuality` was written.

- The rotor-stator example with the 0.5 mm gap (`examples/stirred_tank/meshDict_stator.json`) has a largest non-orthogonality of 72.5°, with 20 faces over 70°.
- Some synthetic shapes meshed at other resolutions reach a skewness of 5.2 (`benchmark/resolutions.py`).

`mesh` and `check` now give the warning `quality.checkMeshLimits` when faces are over a limit that `meshQuality` does not set, with the values and places of the 3 worst. A limit `meshQuality` sets stays its criterion (`quality.criteria`), as before.

- The JSON result has `checks.checkMeshLimits`: per limit the faces over it, `over`, the values and places of the 3 worst, `worst`, and the limits `meshQuality` does not set, `checked`.
- It is a warning, so the exit code does not change (0); the status becomes `warn`. A case that should not stop for these faces can put the limits it accepts in `meshQuality`; one that should stop uses `meshQuality` with `"onViolation": "error"`, as before.
- Of the public examples, only `meshDict_stator.json` above gets the warning.
- Meshes do not change (`same_mesh.py`: the 16 meshes are the same byte for byte).

## v2.10.1 (2026-12-22)

**Open cells at the tip of a solid wall thinner than the cells ([#144](https://github.com/mmer547/cutmesh/issues/144)).** The synthetic `thin_walls` (fins 0.004 thick) meshed at 17 cells across (the fins about a quarter of a cell) gave 2 open cells at the tips of the fins (`mesh.openCells`, 6 edges without a partner each), 4 leak lines across the walls, and boundary faces 8 smallest cells away from the STL.

- At a tip, a face of a coarse cell beside finer cells crosses the fin between a solid vertex just outside its near side and a fluid vertex beyond its far side.
- The crossing interpolated from the level set lay inside the fin, and its closest point on the STL was on the near side, not the far one: off its edge.
- The face of the finer cells crossing the same line on the near side got another point at the same place, so the edges of the two cells had no partner, and the fin was gone in the coarse cell.

A point made by the cut whose closest point lies off its edge (by more than 1 % of the edge) now goes where its edge meets the STL (the crossing nearest the interpolated point). If the edge does not meet it, the point stays where it was interpolated.

- At 17 cells across, `thin_walls` has no open cells and no far boundary faces any more, and 2 leak lines instead of 4.
- The 2 left are not at the tips but where the fins meet the top of the box (a solid vertex on the boundary face is snapped onto one side of the fin). They stay in #144 as another cause, together with the leaks at 39 and 42 cells across, at the tips on the floor (a feature point of the cut is put on the far edge of the fin).
- Of the 312 synthetic runs at 12 resolutions and the 16 meshes of the examples and the showcase, only `thin_walls` at 17 cells across changes; the others are the same byte for byte.
- The rotor-stator examples (16 cores, shortest of 3 runs): 1 mm gap 7.44 → 7.32 seconds, 0.5 mm gap 23.17 → 23.20 seconds; peak memory unchanged at 0.95 GB and 3.05 GB.

## v2.10.0 (2026-12-22)

Changes to the CI and the development tools. What cutmesh does and its meshes do not change. Most of the bugs found in the review for v2.9.1 had been missed because the CI ran under one fixed set of conditions ([#145](https://github.com/mmer547/cutmesh/issues/145)).

**Checks at other resolutions ([#145](https://github.com/mmer547/cutmesh/issues/145)).** `benchmark/resolutions.py` meshes the synthetic suite (26 cases) at 12 resolutions from 12 to 48 cells across, and looks at the findings: the warning codes, faces over checkMesh's limits (non-orthogonality over 70°, skewness over 4), broken meshes, a volume off the STL's, and failed runs. Allowed are only the case's `allow` in the suite (what the shape gives, such as `fluid.separateRegions` for two disjoint spheres) and the known problems of `benchmark/resolutions_known.json` (each with the issue that fixes it); any other finding gives exit code 1. A known finding that no longer shows is listed for removal. The CI (`.github/workflows/resolutions.yml`) runs it in three groups for each pull request and push to main. With this version, 17 problems (in 5 cases) are known, all to be fixed in [#144](https://github.com/mmer547/cutmesh/issues/144). One that #144 did not list was found too: a leak across the walls of `thin_walls` at 39 and 42 cells across.

**Package and Python versions ([#145](https://github.com/mmer547/cutmesh/issues/145)).** The tests CI has two more jobs: the latest Python with the latest version of every package (a new release that breaks cutmesh shows there; manifold3d 4.0.0 breaking external flows went unnoticed), and Python 3.9, the oldest that `pyproject.toml` allows, with the latest versions for it. The jobs with pinned versions (Linux and Windows, Python 3.11) stay. All tests pass on the development machine with Python 3.14, NumPy 2.5.5, SciPy 1.18.1 and manifold3d 4.0.0, and with Python 3.9.25, NumPy 2.0.2, SciPy 1.13.1 and manifold3d 4.0.0.

**Time and memory compared ([#133](https://github.com/mmer547/cutmesh/issues/133)).** After comparing the meshes, `benchmark/same_mesh.py` collects the time, cells, peak memory and time per stage of each case from its `cutmesh_report.json`, and tables base against head (`OUT/timings.md`, and the job summary in the CI). A case where head is slower by 1.25 times and 2 seconds in all, or by 1.5 times and 1 second in a stage, or uses 1.2 times and 0.1 GB more peak memory, is meshed again in the other order (head first), and is flagged with a warning only if it shows again. Times vary on a shared runner, so the exit code is still decided by the mesh comparison alone. Cases are meshed no more often than before, except the flagged ones.

**GitHub Actions versions.** Ahead of the end of Node.js 20: `actions/checkout` v7, `actions/setup-python` v7, `actions/upload-artifact` v7, `actions/download-artifact` v8 and `softprops/action-gh-release` v3 (all on Node.js 24).

**Baselines remade ([#145](https://github.com/mmer547/cutmesh/issues/145)).** `synthetic`, `showcase`, `wheel_gaps`, `large` and `scale` in `benchmark/baselines/`, from November 2026, and the quality gate baselines `baselines/gate/`, are remade with the mesher of v2.9.1 (`d7204b4`, 16-core Ryzen AI MAX+ 395, Windows). The gate baselines now have `nVolRatio05` too. `local` (its files are not on this machine) and `drivaer_settings` (made on Linux) stay.

## v2.9.1 (2026-12-21)

Bug fixes. Meshes made without a warning so far do not change.

**`externalFlow` with bodies that are not closed failed with manifold3d 4.0 ([#141](https://github.com/mmer547/cutmesh/issues/141)).** manifold3d 4.0 raises `ManifoldError` for a body that is not closed (up to 3.x it returned a status). It is now handled as with 3.x: `"method": "auto"` goes on with the fill, `"boolean"` stops with an error that gives the reason.

**Warnings for lost solids ([#142](https://github.com/mmer547/cutmesh/issues/142)).** The walls of a body could be missing from the mesh with the status `ok` and no warning. Two warnings tell it now:

- `fluid.bothSides`: the fluid is on both sides of a solid (it went into the body through a large hole, or `insidePoint` or `externalFlow.seed` is in the body). It is given from 2% of the solid's area on, where both sides have room for a cell. This is known before meshing, so `cutmesh validate` gives it too.
- `boundary.solidLost`: a solid that touches the fluid got no face in the mesh (it is smaller than the cells). Solids inside another body, and those of a region that `seed` removes, give no warning.

**Cells larger than the geometry ([#143](https://github.com/mmer547/cutmesh/issues/143)).** When no cell was in the fluid, meshing ended in an unexpected failure (exit 3). It is now an error that names `baseCellSize` (exit 1), and a smallest cell larger than the bounding box of the geometry gives the warning `size.cellsLargerThanDomain` (`cutmesh validate` too).

**The default highest level of `autoGapRefinement` ([#134](https://github.com/mmer547/cutmesh/issues/134)).** The default (2 above the highest level of `surfaceRefinement`) also counted the names there that are no solid, and the comments (keys starting with `_` or `//`). A misspelt name made the reported smallest cell smaller, and a text comment ended in exit 3. Neither counts now.

The quick start on the documentation's front page still called the Rust extension optional (it is required since v2.5.0, and `pip install` builds it); fixed. The detailed guide's table now has `addLayers.yPlus`.

## v2.9.0 (2026-12-21)

**Faster `autoGapRefinement` ([#130](https://github.com/mmer547/cutmesh/issues/130)).** To find narrow gaps, the wall triangles are bisected along their longest edges and their centroids sampled (`mesher._interior_samples`). This moved from NumPy (one thread, rebuilding the array of all triangles at each level) to Rust, triangle by triangle in parallel (and the halves of a large triangle in parallel too). The points are the same, by the same arithmetic; only their order is now triangle by triangle. The points are sorted again before they become refinement sources, so meshes do not change (the 16 meshes of the examples and the showcase are the same byte for byte). On the development machine (4 cores), the rotor-stator examples: `examples/stirred_tank/meshDict_stator_1mm.json` (1 mm gap, about 600,000 cells) goes from 4.1 to 1.4 seconds in autoGapRefinement and from 23.7 to 20.8 seconds in all; `meshDict_stator.json` (0.5 mm gap, about 2 million cells) from 7.2 to 2.4 seconds and from 72.5 to 66.0 seconds (shortest of 3 runs). The peak memory of the process does not change. The gap widths (measured with rays and inside tests) are unchanged: there is no way to make them faster without changing their results.

**Rotor-stator examples in the development checks ([#130](https://github.com/mmer547/cutmesh/issues/130)).** The 0.5 mm gap example (`meshDict_stator.json`) is now also meshed by `benchmark/same_mesh.py` and `same_threads.py`, which check that meshes do not change, and by `check_openfoam.py`, which runs OpenFOAM's checkMesh (in CI). The 1 mm gap example was already there. Every change is also checked for the time, memory and quality of these two examples.

## v2.8.0 (2026-12-19)

**The meshing split into stage functions ([#120](https://github.com/mmer547/cutmesh/issues/120)).** `cutmesh.mesher.generate`, one function of about 1,660 lines, now calls 14 functions `_stage_*`, one per stage in the order of the log (input, refinement sources, octree, cells, level set, snapping, classification, STL cut, zone cuts, distorted cells, merging, numbering, assembly, finish). What passes between the stages is in a `_StageData`. Each stage starts with what it reads (`use`) and what it takes out (`take`: what it changes and what no later stage reads), and ends with what it leaves for later stages (`put`). So the code shows which stage uses what and what it passes on, which also prepares restarting from stages other than the layers. The body of each stage moved unchanged, so meshes do not change: the 15 meshes of the examples and the showcase are the same byte for byte, also with 1, 2 and 4 threads. Time does not change, and memory goes down a little: on the development machine (4 cores), `examples/stirred_tank/meshDict_stator_1mm.json` (about 600,000 cells) takes 17.3 and 17.0 seconds (shortest of 3 runs), and the peak memory of the process goes from 1.37 GB to 1.25 GB (the arrays a stage takes out are freed when it ends). `meshDict_layers.json` stays at 2.8 seconds and 0.46 GB.

**Files left open ([#120](https://github.com/mmer547/cutmesh/issues/120)).** Reading `MRFProperties` for AMI left the file open. It is now opened with `with` and closed. The tests no longer leave files open either, and CI runs them with `-W error::ResourceWarning` and fails on a warning about a file left open (a test run gave 124 of them before).

## v2.7.1 (2026-12-19)

**Ignored entries set the smallest cell ([#124](https://github.com/mmer547/cutmesh/issues/124)).** An entry of an `autoGapRefinement` list, a `distanceRefinement` entry or a `featureRefinement` key that names no solid of the STL (a misspelt name, say) refines nothing, as the warning `meshDict.unknownSolid` says, but its `maxLevel` or level still counted in the highest level and the smallest cell. So the log's `max level` and `smallest cell`, `input.maxLevel` and `input.smallestCell` of `cutmesh validate`, and the diagnostics divided by the smallest cell (such as `checks.boundaryDistance.smallestCells`) changed for the same mesh (in the report, the smallest cell went from 7.8 mm to 0.49 mm and `smallestCells` from 1.4 to 23). Such entries are now left out of the highest level too, which gives the same results as without them. An entry that names at least one solid counts as before. The warning does not change. The meshes of the examples and the showcase do not change.

## v2.7.0 (2026-12-17)

**Time and memory of the boundary layers ([#119](https://github.com/mmer547/cutmesh/issues/119)).** The boundary layer stage is faster. On the development machine (4 cores), the boundary layer stage of the public benchmark's `tank_layers` (`benchmark/suites/large.json`, 460,000 cells) went from 8.9 to 4.4 seconds, and the layers of the DrivAer half car (about 3.7 million cells, 3 layers) from 67 to 26 seconds. The peak memory of the layer stage (with the mesh read in) went down too, from 6.7 GB to 5.5 GB on DrivAer. Meshes do not change: the same arithmetic, done only where it is needed. The 15 meshes of the examples and the showcase are the same byte for byte, also with 1, 2 and 4 threads.

- The validity iterations check only the cells with a point that can move (the wall points and the band of interior points) and the faces around them, in a numbering of their own. Before, every iteration built arrays of the size of the whole mesh. The geometry of the faces that do not move is computed once, at the start.
- Building the faces of the layer cells, the width of narrow gaps, the candidates and pushes of points sliding at concave corners, and the tapering of the thickness are now in Rust. The cell check reads its input arrays without copying them.
- The band of interior points is built from the edges near the walls only. Merging close wall points and finding the wall points to shrink also look only at the cells and faces involved.

**Peak memory per stage ([#119](https://github.com/mmer547/cutmesh/issues/119)).** The JSON result has `memory`: the peak of the process, `peakGB`, and the peak during each stage of `timings`, `stagePeakGB` (GB). Where a stage raised the peak of the process the value is exact; elsewhere it is the largest resident memory sampled every 0.05 s (Linux, Windows; on macOS only the stages that raised the peak). The `peak` of the log's stage lines is now the stage's too. Before, it was the peak of the process so far, with the wrong unit on macOS. In `tank_layers`, the peak of 1.12 GB is in the boundary layer stage; next is numbering the faces and zones, at 1.02 GB.

**Breakdown of the layer time ([#119](https://github.com/mmer547/cutmesh/issues/119)).** `layers` of the JSON result has the time of the layers, `seconds`, and the number of iterations, `iterations`. The time is split into before the iterations (`setup`), the validity iterations (`iterations`), and building the mesh with the layers (`result`). The last `addLayers:` line of the log gives the same breakdown. Each iteration line gives the cells checked and the time of that iteration.

## v2.6.0 (2026-12-17)

**`gapLevel` of regions in the conversion ([#122](https://github.com/mmer547/cutmesh/issues/122)).** `cutmesh convert` and `--snappy` put the `gapLevel` of `refinementSurfaces` into one global `autoGapRefinement`. With different values in the regions, it took the `cellsAcross` of the region read last and the largest `maxLevel`, so the order of the solids in the STL alone changed the result (even to a pair no region had); and it refined the walls of surfaces without a `gapLevel` too. `autoGapRefinement` now also takes a list `[{"patches": [...], "cellsAcross": n, "maxLevel": L}, ...]`, each entry refining the walls of its patches only, and the conversion gives each region's `gapLevel` (or the surface's) to an entry of its patches. The entries are sorted by `cellsAcross` and `maxLevel`, whatever the order in the STL. The min of `gapLevel` is not converted (noted). `true` and an object mean what they did, and their meshes do not change.

## v2.5.0 (2026-12-17)

**Open cells ([#118](https://github.com/mmer547/cutmesh/issues/118)).** Cells whose faces do not close them are found and warned of (`mesh.openCells`). `checks.openCells` of the JSON result gives their number; those of closedness |ΣS<sub>f</sub>|/Σ|S<sub>f</sub>| over 1e-6, `geometric` (what checkMesh reports as `Open cells`); those whose faces close them numerically but whose face edges do not pair up, `topological`; the largest closedness; and up to 10 of them, the worst first, with the cell number, closedness, edges without a partner and where. `quality.nOpenCells` is new too. With `meshQuality`, cells of closedness over 1e-6 break the criteria (exit code 2 with `onViolation: "error"`), and `cutmesh check` exits 2 on them. The DrivAer half car (about 3.7 million cells) had 6 after the layers (closedness up to 4e-2) and 1 from before them. Both are fixed:

- Layers: where two walls touch along an edge (a boundary edge of three or more boundary faces), the side faces of the layers took the wrong face across the edge, and layer cells lacked a face. The points of such edges now get no layers (the log line `addLayers: N boundary edges of more than two faces`; 71 points of 39 edges on DrivAer).
- After a face folded onto a line was removed (as since v2.4.0), the points on the line were not in the edge of another face of the cell (the faces close it numerically, but the edges do not pair up). They now go into the faces with that edge.

Other meshes do not change (the 15 meshes of the examples and the showcase are byte for byte the same).

**Curvature settings of regions, dropped by the conversion ([#117](https://github.com/mmer547/cutmesh/issues/117)).** `cutmesh convert` and `--snappy` did not read a `curvatureLevel` inside the `regions` of a `refinementSurfaces` entry, and did not list it in the notes. A region's value now gives the `curvatureRefinement` of that region's patch (over the surface's value, as in snappyHexMesh). Other keys that are not converted, of a region or of a surface (`gapMode`, `blockLevel`, ...), are in the notes with a warning `convert.notConverted`. A region's `gapLevel` gives `autoGapRefinement` as a surface's does.

**The Rust extension is required.** Without the Rust extension `cutmesh._core` (or with one built from the source of another version), the `cutmesh` commands stop with an error that says how to build it. The wheels include it, so nothing changes for an install with pip. The Python/NumPy code used without Rust, and the environment variable `CUTMESH_NO_RUST`, are gone. That code was over 100 times slower (measured with v0.6.0), and its meshes were not tested to equal those of the Rust code (the tests run without Rust on Python 3.9 gave 5 failures). Meshes do not change.

## v2.4.1 (2026-12-16)

**Groups of small cells at walls ([#111](https://github.com/mmer547/cutmesh/issues/111)).** In the mesh before the layers, cutmesh looks for groups of small cells against a wall (below 1/100 of the volume of their largest neighbour) that only one cell joins to the rest of the fluid, and warns of them (`mesh.wallPockets`). `checks.wallPockets` of the JSON result gives their number and up to 10 of them, the smallest volume ratio first, with their cell numbers (those of the written mesh), the cell joining them (`joinedTo`), the volume ratio (`volumeRatio`), the patches and where. On the DrivAer half car (about 3.7 million cells) it finds 3 groups, among them the 2 cells at the side of a rear wheel where the pressure ran to extremes (a volume ratio of 0.19%). A `refinementRegions` entry around one removes it, but the mesh changes elsewhere too and others can appear (which cells are left depends on the order in which small cells are merged). Meshes do not change.

**More on the layer thickness ratio ([#111](https://github.com/mmer547/cutmesh/issues/111)).** `layers.thicknessRatio` gives the faces with ratios over 10, 100 and 1000 (`over`, also per patch) and the 10 faces of the largest ratios (`worst`: the ratio, where, the patch, the numbers of the cell outside and of the outermost layer cell, their thicknesses and volume ratio). The log line of the thickness ratio gives the counts too. Large ratios also come from the thin wedge-shaped layer cells where the layers taper off (layers at only some vertices of a face).

## v2.4.0 (2026-12-15)

**STLs that are not closed ([#97](https://github.com/mmer547/cutmesh/issues/97)).** With `insidePoint`, a point in the fluid, cutmesh meshes a `domain` STL with holes or gaps between its faces. The fluid is filled from the point without crossing the STL to tell inside from outside (the parity of ray crossings used so far can get them wrong where there is a hole). The fill runs on an octree of its own, split near the STL down to the cells of each solid's `surfaceRefinement` level; a hole smaller than about 1.5 of those cells is taken as closed (the cut passes over it, and the vertices next to it go onto its rim). If the fill leaves the surface through a larger hole, meshing stops with the error `insidePoint.leak` (exit code 1), which gives a point near the hole (`at`) and the path from the point out of the surface (`CASE/cutmesh_hole_path.vtk`, `file`). `cutmesh validate` finds it too. The open edges are then not a warning, and the volume check is skipped. On a closed STL, `insidePoint` gives the same mesh as without it; without it nothing changes.

**External flow around bodies with holes ([#97](https://github.com/mmer547/cutmesh/issues/97)).** `externalFlow` takes `method`, how the bodies are taken out. With `fill`, the box faces and the bodies' triangles, cut to the box, are used as they are, and the fluid is filled from `seed` without crossing them (the fill of `insidePoint`): the bodies need not be closed, and manifold3d is not needed. The fluid is the region holding `seed` only; the inside of the bodies and where they overlap are not fluid. The default `auto` takes the mesh boolean as before (`boolean`) if manifold3d is installed and every body is closed, else `fill`. Closed bodies with manifold3d give the same mesh as before. `cutmesh convert` and `cutmesh mesh --snappy` convert a surface that is not closed around `locationInMesh` into a body with `fill` in an external flow (it was not converted). `seed` (and `insidePoint`) may be nearer to the surface than a cell of the fill (it takes the side of a cell nearby that it reaches without crossing the surface: the `locationInMesh` of the motor-bike tutorials is 0.43 m above the ground, nearer than its fill cell of 1 m). The snappyHexMesh tutorials of CI now include the motor bike (`incompressible/simpleFoam/motorBike`; about 1.37 million cells, with the warning `leak.throughWall` where plates of the bike are thinner than the cells).

**Refinement by curvature ([#97](https://github.com/mmer547/cutmesh/issues/97)).** With `curvatureRefinement` set to `[{"patches": [...], "angle": degrees, "maxLevel": L}]`, curved surfaces are refined to the level at which a cell turns the surface by no more than `angle` degrees (at most `maxLevel`, at least the solid's `surfaceRefinement`): on a surface of radius R, the lowest level with cells no wider than R × angle [rad]. The curvature of each triangle is estimated from the dihedral angles at its edges (the inverse of the radius on a cylinder or a sphere), and edges at `featureAngle` or more are feature edges, not curvature. The log line `curvature refinement:` gives the levels chosen and their triangles. A shape with curved surfaces of many radii gets fine cells where the radius is small without a high level everywhere. `cutmesh convert` and `cutmesh mesh --snappy` convert snappyHexMesh's `curvatureLevel (numCells minLevel maxLevel distance)` of `refinementSurfaces` into `curvatureRefinement` with an angle of 1/numCells radians, up to maxLevel (the min is the surface's level, and the distance is not converted; noted in the log and in `"//convert"`).

**Faces folded onto a point or a line.** The cut could leave faces whose vertices all lie on one point or in a row (an area of almost nil, and a huge skewness), at the tips of thin parts for instance. Such faces are now removed, and their vertices at one point become one (the log line `degenerate faces:`). Other meshes do not change. `cutmesh check` also read the names of patches with `%` and the like in the `boundary` file wrong (snappyHexMesh's motor bike has `motorBike_frame:016%13`): fixed.

Unless a new key is set, meshes do not change except where faces folded onto a point or a line (the 15 meshes of the examples and the showcase are byte for byte the same).

## v2.3.0 (2026-12-14)

**Shapes of refinement regions ([#97](https://github.com/mmer547/cutmesh/issues/97)).** `refinementRegions` takes a sphere (`sphere`), a cone frustum (`cone`, hollow with `innerRadius1` and `innerRadius2`), a line (`line`, within `radius` of a polyline) and the inside of a closed STL (`stl`). With `mode`, it refines outside the shape (`outside`) or within `distance` of its surface (`distance`, both sides) instead of inside it (`inside`, the default). These are snappyHexMesh's `searchableSphere`, `searchableCone` and closed surfaces, and the three modes of its `refinementRegions`.

**Patch names ([#97](https://github.com/mmer547/cutmesh/issues/97)).** `patchNames` (`{"solid name": "patch name"}`) renames solids, and solids given the same name make one patch. The other keys use the new names. `patchGroups` (`{"patch": ["group", ...]}`) puts patches in groups (`inGroups` of the boundary), so that the boundary conditions in `0/` can name a group. With `keepEmptyPatches` false, patches without faces are not written (as snappyHexMesh does). Patch names, types and groups must be OpenFOAM words (no spaces, quotes, `/`, `;`, braces or brackets, `$` or `#`), since they go into the boundary file; anything else is an error.

**OBJ and VTK input ([#97](https://github.com/mmer547/cutmesh/issues/97)).** Besides STL, cutmesh reads Wavefront OBJ (`.obj`; the groups `g` / `o` are the solids), legacy VTK polydata (`.vtk`; ASCII or binary, also the 5.1 layout; the value *n* of the cell array `region` gives the solid `region`*n*) and gzipped files (`.stl.gz`, `.obj.gz` and so on, common in OpenFOAM's `constant/triSurface`). They work for `domain`, `externalFlow.bodies`, `refinementRegions`, `rotatingZones` and `regions`. `patchNames` renames the VTK solids. Polygons are split into triangles (concave ones within themselves; a polygon that crosses itself is an error that gives the file and the line).

**Reading OpenFOAM dictionaries ([#97](https://github.com/mmer547/cutmesh/issues/97)).** To make a meshDict from a snappyHexMesh case, cutmesh reads OpenFOAM dictionaries (`system/snappyHexMeshDict` and the like; `cutmesh.foamdict`): comments, nested dictionaries and lists, counted lists, regular-expression keys, variables (`$name`, `$..name`, `$:a.b`, `${name}`, a dictionary's entries with `$name;`), `#include`, `#includeIfPresent` and `#sinclude` (only files in the case; in a file name only `$FOAM_CASE` is expanded, not the environment). `#includeEtc` is noted without reading it, so that no OpenFOAM installation is needed, and `#calc`, `#codeStream` and the like are errors that give the file and the line. `cutmesh convert` (below) uses it.

**From a snappyHexMesh case ([#97](https://github.com/mmer547/cutmesh/issues/97)).** `cutmesh convert -case DIR` writes a meshDict from a snappyHexMesh case (`system/snappyHexMeshDict`, `system/blockMeshDict` and the surfaces in `constant/triSurface`), and `cutmesh mesh -case DIR --snappy` converts and meshes in one go. The patches have snappyHexMesh's names (the name given to a region, else the surface's name for a surface of one region, else `surface_region`) and the groups of `inGroups`, so the boundary conditions in `0/` fit. The base cell size and the box of an external flow (with the names and types of its faces) come from blockMesh, and `locationInMesh` decides between `domain` and `externalFlow`. The main entries of `refinementSurfaces`, `refinementRegions` (boxes, cylinders, spheres, cones and surfaces, in the three modes), `features`, `addLayersControls` and `meshQualityControls` are converted. What has no counterpart is listed, with the file and the line, in the log and in the meshDict's `"//convert"`. What would change the boundary or zones and cannot be converted (baffles, other shapes, surfaces not closed around the point and so on) is a warning, `convert.notConverted`. As in snappyHexMesh, patches without faces are not written. Only dictionaries (and the files they include) and surface files in the case are read (a symbolic link out of it is an error). A meshDict to write that is a symbolic link is not written (give another file with `-o`). CI converts and meshes four cases of the OpenFOAM tutorials (flange, simpleCarSolarPanel, sloshingCylinder, DTCHull), copied out of the image when it runs, and checks them with `checkMesh` and their patch names (`benchmark/check_snappy.py`).

**Symmetry planes that are not planar.** When faces of a symmetryPlane patch are bent off its plane (where a body, or a feature thinner than the cells, meets it), OpenFOAM stops reading the mesh. `mesh` and `check` test this as OpenFOAM does and warn (`boundary.symmetryPlaneNotPlanar`) with the number of faces and where.

Meshes do not change unless a new key is set (the 15 meshes of the examples and the showcase are byte for byte the same).

## v2.2.0 (2026-12-13)

**The first layer from y⁺ ([#97](https://github.com/mmer547/cutmesh/issues/97)).** With `addLayers.yPlus` set to `{"target": y⁺, "velocity": U, "length": L, "nu": ν}`, the first layer is made as thick as puts the centre of the cell at the wall at the target y⁺, from the turbulent flat plate (Schlichting's C<sub>f</sub>). The thickness is in metres, whatever `relativeSizes` is. `patchLayers` can change it per patch; with only some values, such as `{"target": 30}`, it takes the others from `addLayers`. The Re, C<sub>f</sub>, u<sub>τ</sub> and thickness used are in the log and in `layers.yPlus` of the JSON result. Not with `finalLayerThickness` or `firstLayerThickness`. Re below 10<sup>3</sup> is an error.

**Layer measurements in the JSON result ([#97](https://github.com/mmer547/cutmesh/issues/97)).** `layers` of the JSON result gives the wall points with layers of full thickness, reduced ones and none (`coverage`, as the log's `wall points with full thickness`) and the thickness of the cell outside the layers over that of the outermost layer (`thicknessRatio`: median, 95th percentile, largest and where it is), in all and per patch (`patches`). The log gives the thickness ratio too.

**The layers alone again ([#97](https://github.com/mmer547/cutmesh/issues/97)).** A run with `addLayers` keeps the mesh before the layers in `CASE/cutmesh_prelayers.npz`. When only `addLayers` or `meshQuality` changed, `cutmesh mesh meshDict.json --layers-only` skips everything up to the cut of the surfaces and makes the layers alone again. The mesh is byte for byte that of a full run. When another setting or the contents of an STL changed, it stops with an error (exit code 1); so does a change of `meshQuality.maxNonOrtho` without `mergeMaxNonOrtho`, since it is then also the limit of the cell merging. On a stirred tank of 500,000 cells, going from 3 to 4 layers took 7.7 s instead of 11.1 s (with layers on the impeller only, 4.5 s instead of 7.9 s).

**The layer coverage in the log.** A wall point left without layers at a sharp edge (`collapsed` in the log) was counted both as full and as none, so the three fractions of the log could add up to more than 100%. Such a point now counts as none only.

Meshes do not change unless the new key is set (the 15 meshes of the examples and the showcase are byte for byte the same).

## v2.1.1 (2026-12-12)

**Leaks through thin walls slanted to the grid ([#101](https://github.com/mmer547/cutmesh/issues/101)).** On the Cartesian base, a solid wall thinner than the cells and slightly slanted to the grid vanished and joined the fluid on both sides, whatever `fillThinWalls` was (343 lines through a 0.5 mm divider slanted by 1.7 degrees in 2 mm cells, 108 at 0.84 degrees). The cause was the vertices where the refinement level changes: a vertex in the middle of an edge of the finer cells (which follows its parent vertices) was counted as staying in the wall from its position before snapping, so the other vertices were snapped to one side of the wall, and then the middle vertex followed its parents to the same side, and the wall was gone from the cell. Such a vertex now counts as staying only if it is farther from the surface than the snap distance and one of its parents stays. The fluid side is treated the same, so a gap 0.2 cells wide, narrower than the cells of `fillThinGaps` 2 (a quarter of a cell), now stays open too.

**The end of a thin wall on a boundary of the domain.** Where a thin wall ends on a boundary plane of the domain (an inlet or an outlet), the end of the wall on that plane is a narrow strip between the edges of its two faces. A vertex on the strip, near both edges, was snapped onto one of them, and the end of the wall went into the cell on the other side (reported for the divider above as 2 lines at its corners; no face joined the fluid of the two sides). A vertex in the solid (or on the surface) between two feature edges, both within the snap distance, is now snapped neither onto a feature edge nor onto the surface; the cut gives the edges on both sides of the wall's end. The divider above no longer leaks at any slant from 0.84 to 5.0 degrees (`fillThinWalls` at its default, 3). For a post 0.8 cells square from the bottom to the top of the domain, the volume error of the mesh went from 1.19% to 0.38%.

The meshDict keys do not change. Meshes with such thin walls or gaps change; the 15 meshes of the examples and the showcase are byte for byte the same. The 26 synthetic cases pass the quality gate (the meshes of 2 change, both with a larger smallest cell).

## v2.1.0 (2026-12-10)

**Stopping on a leak, and the leak lines in a file.** `checkLeaks` takes `"error"` ([#97](https://github.com/mmer547/cutmesh/issues/97)): if fluid is joined through a solid wall, cutmesh stops with an error after writing the mesh and the result (exit code 2, JSON error code `leak.throughWall` with path `checkLeaks`), so that scripts and AI agents do not pass a leaking mesh on. `true` (the default) and `false` mean what they did. When there is a leak, all the lines through the wall (from a cell centre to a face centre) are also written to `CASE/cutmesh_leaks.vtk`, to open in ParaView with the mesh; `checks.leak.file` in the JSON result names it (`null` without a leak; a file left from an earlier run is removed). A file of that name that cutmesh did not write is kept, and the lines go to the first free name (`cutmesh_leaks_1.vtk`, ...). `cutmesh check` with a meshDict writes the same file.

**Where the face tets fail.** Besides the number of face-triangle tets of non-positive volume (`nBadTetDecomp`, the tet decomposition of particle tracking, streamlines and probes), the JSON result gives where the worst faces are (`quality.badTetDecompAt`, up to 5) and how many are internal or on each patch (`quality.badTetDecompWhere`); the log gives 3 positions. Finite-volume solvers do not use this decomposition.

**Hints for missing files.** The hint of the JSON error `file.notFound` said that paths are read from the meshDict's folder, also for the meshDict on the command line and `-case`, which are read from the current directory. Each now gets the hint that fits it. An STL of the meshDict that is not found (`meshDict.invalid`) gets a hint that its path is read from the meshDict's folder.

**The same mesh whatever the number of threads.** CI now meshes the stirred-tank examples and the showcase suite with 1, 2 and 4 threads of the Rust kernels and checks that the meshes are byte-identical (`benchmark/same_threads.py`). They all were.

**Agents fixing warnings, and the hint of `leak.throughWall`.** Starting from meshDicts that give warnings or errors (a leak through a thin slanted divider, a pin-fin duct meshed too coarsely, and a stirred tank whose rotating-zone interface lies in a 1 mm gap and breaks the quality criteria), AI agents fixed each one with only cutmesh's results to go on, meeting the quality criteria on the second mesh (`benchmark/agent_check/`). This showed that raising `fillThinWalls` does not stop the leak through a thin wall slanted to the grid, so the hint of the warning `leak.throughWall` now says to refine that solid to cells about as thick as the wall, and to raise `fillThinWalls` only when `leak.fillThinWallsExhausted` is reported too; the manual and `AGENTS.md` say so as well. CI (`agent-check`) checks on every change that the agents' meshDicts still meet the criteria and that the starting meshDicts still give the same warnings.

meshDict keys and meshes do not change (a meshDict without the new value `"error"` works as before).

## v2.0.1 (2026-12-05)

**JSON result fixes.** Fixes to the `--json` result and `cutmesh_report.json` of v2.0.0.
- The position of the key in meshDict errors (`errors[].path`) stopped short for named rotating zones and regions and for missing required keys (`rotatingZones[0] ('r').cylinder: radius is required` gave `rotatingZones[0]`). It now names the key itself, such as `rotatingZones[0].cylinder.radius` (as the example in `AGENTS.md`). Words that are not keys, such as the file name of a meshDict that is not valid JSON or the `give` of "give domain or externalFlow, not both", are no longer taken as the position (it is `null`).
- When `externalFlow` lacks the package manifold3d, the error has the code `dependency.missing` and a hint how to install it (it had the hint for a wrong STL).
- NaN and infinite numbers are written as `null`, so that every JSON reader reads the result.
- A failure to build or write the result no longer hides the original error, nor turns a written mesh into a failure.

Meshes and meshDict keys do not change. All the examples, meshed with the release wheels of v1.5.1 and v2.0.0, give byte-identical meshes.

## v2.0.0 (2026-12-04)

**Subcommands and a JSON result.** New subcommands `cutmesh mesh`, `validate`, `check` and `schema` ([#68](https://github.com/mmer547/cutmesh/issues/68)). `validate` checks the meshDict, the STL files (reading and repair), the names and the refinement levels without meshing, and estimates a lower bound of the cell count. `check` checks a written mesh (checkMesh-like figures; with a meshDict also its `meshQuality` criteria and the leak check). `schema` prints the JSON schema of the meshDict. With `--json`, the result (cell counts, patches, zones, quality, leak check, volume, warnings, errors, time per stage) is printed as one JSON object on stdout and the log goes to stderr. `cutmesh mesh` also writes it to `CASE/cutmesh_report.json` (`--no-report`: not). Warnings carry a code that does not change with the log text (25 codes such as `leak.throughWall`) and a hint how to act on them; meshDict errors carry the position of the key (such as `surfaceRefinement.default`). This is the entry point for scripts and AI agents that read the result and fix the input. The old form `cutmesh meshDict.json` means the same as `cutmesh mesh meshDict.json`.

**Templates and files for AI agents.** `cutmesh templates` lists the templates, and `cutmesh init --template NAME -o meshDict.json` writes a meshDict from one ([#68](https://github.com/mmer547/cutmesh/issues/68)).
- There are seven templates, shipped in the package: internal flow, internal flow with boundary layers, external flow, MRF, sliding mesh (AMI), cylindrical base, and named regions (conjugate heat transfer).
- Each template names the STL files it reads, their solids and the keys to edit. Tests check that each one meshes as written, with no warnings and passing its quality criteria and the leak check.
- For AI agents there are three new files:
  - `AGENTS.md` at the repository root: what cutmesh does and does not do, the workflow (template, `validate`, `mesh`, `check`, fix), and the warning codes with what to do
  - the Agent Skill `skills/cutmesh/SKILL.md`: the same workflow as a skill
  - `llms.txt` on the documentation site: an overview with links to each page
- The warning-code tables are generated from `cutmesh/report.py`, and tests keep them equal.

**A template with every key.** `examples/all_options/meshDict.json` (comments in Japanese) and `meshDict.en.json` (in English) write out every key of the meshDict. The values are the defaults, and each key follows a comment with its description from the schema. Features that are off by default (`addLayers`, `rotatingZones`, `regions`, `refinementRegions`, `meshQuality`, `decompose`, `baseMesh`, `externalFlow` and more) come with a complete example of every sub-key. Change the STL and the cell size and it is ready to use; copy an example's value into its key to turn the feature on. `make_meshdict.py` writes the files from the schema, and tests check that they match the schema and that every example passes validation.

**Exit codes changed.** 0 success, 1 the input is wrong (meshDict, STL, files, command-line arguments), 2 the mesh breaks its quality criteria (`meshQuality` with `onViolation: "error"`; the mesh is written), 3 any other failure. In 1.x, argument errors returned 2 and quality-criteria errors 1; review scripts that branch on the exit code. meshDict keys and meshes do not change. The tests add the 2.0 list of the meshDict specification (`tests/data/meshdict_2.0.json`) and check it together with the 1.0 one.

**Checked with AI agents.** On five cases, the stirred tank (MRF), heated duct (conjugate heat transfer) and buildings (external flow) examples and the pipe elbow (prism layers) and pin fins of `showcase`, an AI agent was given only the goal, the STL and `AGENTS.md`, and made the mesh with no person in the loop ([#68](https://github.com/mmer547/cutmesh/issues/68)). All five reached no warnings, no negative volumes, maxNonOrth < 70, maxSkewness < 4, no leak and a passed `meshQuality`, with one mesh run in four cases and two in one (134k to 909k cells). The prompts, the agents' meshDicts and answers, and `check.py`, which meshes them again and checks the criteria, are in `benchmark/agent_check/`.

## v1.5.1 (2026-12-03)

**Named regions with MRF rotating zones.** `regions` and MRF `rotatingZones` can be used together, as in a stirred tank with a cooling jacket ([#81](https://github.com/mmer547/cutmesh/issues/81)). A rotating zone lies in the default region (a fluid). cutmesh writes the regions to `constant/polyMesh/regionZones` (the rotating cells in the default region) and the rotating zones to `cellZones`; split with `splitMeshRegions -cellZonesFileOnly regionZones -overwrite`, a rotating zone stays a cell zone of the fluid region. `MRFProperties` is also written to `constant/<defaultRegion>/`, where the fluid region reads it. The regions are kept in the decomposed case (`decompose`) and through boundary layers. The heated duct's `Allrun` and `Allrun.parallel` split by `regionZones` when it is there, and `benchmark/check_cht.py --rotor` checks conjugate heat transfer with a rotating zone added (heat balance 9/9 serial and on 4 processes). A rotating zone overlapping a named region or sharing a name with a region (or `defaultRegion`), and sliding meshes (`ami`) with regions, are errors. Meshes without rotating zones do not change.

**Narrow gaps and thin walls on the cylindrical base.** A coaxial annular gap and a thin cylindrical wall, meshed on the Cartesian and the cylindrical base at the same cell size, give the refinement the cylindrical base needs, now in the manual and the guide ([#84](https://github.com/mmer547/cutmesh/issues/84)). On the cylindrical base `fillThinGaps` and `fillThinWalls` do nothing (as the warning since v1.3.1 says), a gap narrower than a cell can close and a wall a quarter of a cell thick is crossed; with the surfaces refined one level, every combination measured kept the gap open and the two sides apart.

**Leaks through curved thin walls on a Cartesian base.** On a Cartesian base the fluid could join across a curved wall about half a cell thick or thinner (a thin coaxial cylinder, for example), and with the surfaces refined one level (a gap of 0.6 cells, a wall of 0.5 cells) the leak check did not warn ([#91](https://github.com/mmer547/cutmesh/issues/91)). Two causes: a cell with every vertex on the STL (lying in a wall exactly one cell thick) was kept as fluid, and `fillThinWalls` did not split a cell with fluid corners on the two sides of a wall and solid corners between them. The first is now dropped when its centre is in the solid, and the second is split wherever a wall lies between two fluid corners. Besides the lines from cell centres to face centres, the leak check now follows lines across the faces of cells that fill a wall and between the neighbours of a cell lying in a wall (52 found in the mesh before the fix). In the measurements of #84 (Cartesian base, surfaces refined 0 to 2 levels), every combination with the surfaces refined one level or more keeps the two sides apart. A wall half a cell thick among unrefined cells, next to finer cells, can still be crossed, with a leak-check warning (in the known limitations). The meshes of the 26 synthetic cases and of the 15 stirred-tank examples and `showcase` cases do not change.

**Stirred-tank benchmark: tip gap and shaft torque.** `benchmark/stirred_tank_bench.py` meshes the stirred tank with a fixed ring 2 mm outside the blades on base cells of 20, 14.14, 10 and 7.07 mm, counts the cells across the tip gap along 140 rays, and measures the shaft torque of a laminar MRF run (`examples/stirred_tank/mrf`, simpleFoam of OpenFOAM v2512) ([#68](https://github.com/mmer547/cutmesh/issues/68)). On every grid the gap stays open with at least 2 cells across, and the runs converge. The torque differs from the finest grid by −2.9%, −1.7% and −0.3%, mostly from the resolution of the gap: autoGapRefinement on the medium grid alone brings it to −0.4%. With the blades and the ring one level coarser the gap closes in places and the torque is 19% low while `checkMesh` still says OK: only the gap diagnostics find it (now a regression test). Results and section figures are in `benchmark/README.md`.

**Zone files written by OpenFOAM.** `cutmesh.readfoam` reads `cellZones` with a `meta { ... }` block in the header (as `splitMeshRegions` writes them) and lists written without `List<label>` (`cellLabels 3 ( 4 5 6 );`, a file made ASCII by `foamFormatConvert`).

## v1.5.0 (2026-12-03)

**Decomposed case.** With `"decompose": {"n": 4}`, cutmesh also writes the OpenFOAM decomposed case `processor0` ... ([#68](https://github.com/mmer547/cutmesh/issues/68)): a parallel run starts at once, without `decomposePar`. Each part comes with its processor patches, its share of the cell and face zones and the addressing `decomposePar` writes, so `reconstructPar` puts the results back together. The cells are cut by `rcb`, `hilbert` or `auto` (the one with fewer faces between parts), each region evenly when there are `regions`. `python -m cutmesh.decompose CASE -n N` cuts an existing case. The heated-duct example gets a parallel `Allrun.parallel`, and the CI checks the parallel heat balance and `checkMesh -parallel` on all the examples every time. The mesh is still made on one machine (distributed meshing with MPI moved to the ideas in the plan). On three benchmark cases (a pipe bend, a body in a wind tunnel, a stirred tank with MRF at about 930k cells) simpleFoam on 4 processors gives the pressure drop, drag coefficient and torque of the serial run and of `decomposePar` (scotch) (the pressure drop to 6 digits, the others within the swing over the iterations), in the same time per iteration as scotch or less. A meshDict without the new key gives the same mesh.

## v1.4.0 (2026-12-03)

**Refinement per feature line.** `featureRefinement` sets the refinement level of each feature line cutmesh finds in the STL ([#68](https://github.com/mmer547/cutmesh/issues/68)): `"solid"` for the sharp edges within that solid, `"solidA/solidB"` for the line between two solids (a wing root, for example), `default` for the other feature lines. A meshDict without the new key refines every feature line to `featureLevel` as before, and its mesh does not change. `tools/edge_check.py` reports the length and the defects of each feature line (per solid and pair of solids).

**Quality criteria per case, and relaxed criteria.** `meshQuality` (`maxNonOrtho`, `maxSkewness`, `relaxed`, `onViolation`) states the quality criteria of a case in one place ([#68](https://github.com/mmer547/cutmesh/issues/68)). Stages that do not set their own value (merging: `mergeMaxNonOrtho`; boundary layers: `maxNonOrtho`, `maxSkewness`) use them, and at the end the number of faces over each criterion and the values and positions of the worst 3 are logged. With `onViolation: "error"`, cutmesh stops with an error after writing the mesh if any face is over the relaxed criterion. The boundary layers get `relaxed` (relaxed criteria): where invalid cells remain after half of the `nIter` halvings, they are judged by the relaxed criteria before the layers are suppressed, so thinner layers are kept; the number of such cells is logged. A meshDict without the new keys gives the same mesh.

## v1.3.1 (2026-12-03)

**`regionProperties` is not overwritten.** Remeshing with `regions` overwrote even a `constant/regionProperties` written (or edited) by hand ([#82](https://github.com/mmer547/cutmesh/issues/82)). Only a file cutmesh wrote is updated now; one you wrote is kept (with a warning when it lacks region names). New keys: `defaultRegionType` (the type of the remaining region: `solid` for a solid body with channels in it, `fluid` by default) and `writeRegionProperties` (default `true`; `false` writes none). A meshDict without the new keys behaves as before except that a hand-written file is kept, and its mesh does not change.
**Logs and warnings.** Each fluid region removed by `minRegionVolume` is logged with its cell count, volume, centre, extent and the reason (to tell a channel of its own from a fragment; [#80](https://github.com/mmer547/cutmesh/issues/80)). `fillThinGaps`, `fillThinWalls` and `thinCutCells` set with the cylindrical base give a warning that they work on a Cartesian base only ([#84](https://github.com/mmer547/cutmesh/issues/84)). The known limitations now say that a zero-thickness partition of coincident triangles is removed by the STL repair ([#83](https://github.com/mmer547/cutmesh/issues/83)). Meshes do not change.

## v1.3.0 (2026-11-29)

**Named regions and their interfaces (conjugate heat transfer).** Fluid, solid, heater and other regions are meshed together, ready for a conjugate heat transfer run in OpenFOAM ([#68](https://github.com/mmer547/cutmesh/issues/68)). A meshDict without the new keys means what it meant before, and its mesh does not change.
- **`regions` and `defaultRegion`**: given a region's shape (`stl`, `cylinder` or `box`), its `type` (`solid` or `fluid`) and the refinement levels of its surface and inside, the mesh follows the region surfaces. Each region and the cells outside every region (`defaultRegion`, `fluid` by default) become cell zones, the interfaces the face zones `name_interface`, and cutmesh writes `constant/regionProperties`. OpenFOAM's `splitMeshRegions -cellZonesOnly` splits the mesh into one mesh per region. Regions may not overlap or nest, and cannot be combined with `rotatingZones`.
- **Example**: `examples/heated_duct` (a duct with a heater block and a heater rod inside; about 18,000 cells) with a `chtMultiRegionSimpleFoam` case, `cht/`. Run to a steady state, the interface heat flows are equal and opposite on the fluid and the solid side (heater +20.0000 W / −20.0000 W, rod +10.0000 W / −10.0000 W), and the enthalpy flow out of the duct is 29.9999 W: the 30 W generated, to 2e-6 of it.
- **CI**: the checkMesh CI splits a case with regions with `splitMeshRegions` and checks every region. It also runs the conjugate heat transfer case (`benchmark/check_cht.py`) and fails when a heat balance is off by more than 2%.

## v1.2.0 (2026-11-29)

**External flow.** Meshes of the flow around a car or a building no longer need a closed surface of the fluid domain ([#68](https://github.com/mmer547/cutmesh/issues/68)). A meshDict without the new keys means what it meant before, and its mesh does not change.
- **`externalFlow`**: given the outer `box` and the STLs of the `bodies`, a mesh boolean makes the closed surface of the box with the bodies taken out (instead of `domain`). Bodies may cut the box faces (a building sunk into the ground) and each other. The box faces become the patches `xmin` ... `zmax`, renamed by `names` to inlet, outlet, ground and so on (type `patch` unless `patchTypes` says otherwise); the bodies' solids become walls. Only the fluid region holding the `seed` point can be kept. The boolean uses `manifold3d` (`pip install manifold3d`).
- **`distanceRefinement`**: refinement levels in distance bands around patches (`[{"patches": ["car"], "levels": [[0.05, 5], [0.2, 4]]}]`).
- **Example**: `examples/buildings` (wind around two buildings standing on the ground, with distance bands, a wake box and boundary layers; about 50,000 cells). The checkMesh CI meshes it too.

## v1.1.0 (2026-11-29)

**More local refinement and boundary-layer settings; no dent where a body meets a face on a grid plane.** The first version of the plan after v1.0.0 ([#68](https://github.com/mmer547/cutmesh/issues/68)). A meshDict without the new keys means what it meant before.
- **Box refinement**: an item of `refinementRegions` takes `"box": {"min": [x, y, z], "max": [x, y, z]}` (an axis-aligned box, such as a wake region). With a `cylinder` as well, both are refined.
- **First layer thickness**: `addLayers.firstLayerThickness` gives the thickness of the layer at the wall (instead of `finalLayerThickness`; the innermost layer is then the first × `expansionRatio`^(nLayers−1)). Both together are an input error.
- **Boundary layers per patch**: `addLayers.patchLayers` sets `nLayers`, `expansionRatio` and the thickness per patch. Patches with the same settings get their layers together, the thickest first; layers made earlier keep their shape.

**The dent fix.** Where a flat face of the domain lies on a grid plane and a body meets it (a cylinder through the side wall of a channel, a body standing on a floor), the body's wall was dented by up to a cell. In a 2D mesh one cell thick the whole wall was dented and the boundary layers came out arrow-shaped. On the DFG 2D-1 shape (D/20) the wall vertices were up to 0.82 h outside the circle; they are now within 0.001 h (1, 2 and 4 cells thick, also with 4 layers).
On faces with only grid vertices on the plane and inside the body, the vertices on the plane count as fluid and the face is split along the chord between the vertices on the body. The workaround (`featureSnapTolerance` and the like at 0.85) is no longer needed. **Meshes of such shapes change.** Among the public examples, the meshes of six stirred-tank cases, `helical_coil` and `pin_fins` (pins standing on a floor) change. The quality gate passes on every case of `showcase` and `synthetic`; the stirred tanks and `helical_coil` keep their quality measures (cells, volume, non-orthogonality, skewness), and `pin_fins` goes from 63287 to 63365 cells, its volume from +0.06% to +0.07% of the STL's.

## v1.0.3 (2026-11-28)

**Catching mesh degradation in the benchmark.** The public benchmark now catches the degradation seen on the DrivAer mesh of [#71](https://github.com/mmer547/cutmesh/issues/71), where the faces with an adjacent cell volume ratio below 0.01 rose from 17 to 57 ([#72](https://github.com/mmer547/cutmesh/pull/72)).
The adjacent volume ratio of internal faces (the faces below 0.01 and below 0.05) and the smallest cell volume over the cube of the smallest cell size are measured and compared with the baseline by the quality gate (`--gate`). New suites: `wheel_gaps` (gaps between the wheels and the car body) and `drivaer_settings` (shapes meshed with the DrivAer settings). The mesher itself is unchanged, and so are the meshes.

## v1.0.2 (2026-11-28)

**Early notice of settings that cannot work.** The two items left for investigation in the v1.0.0 review ([#68](https://github.com/mmer547/cutmesh/issues/68)).
Once the refinement levels are known, a lower bound of the cell count (from the fluid volume, the area of each STL region, the rotating zones and the refinement regions) is estimated; if it cannot fit in the machine's memory, cutmesh stops with an error before meshing (more than the free memory gives a warning). Settings such as `surfaceRefinement: 30` used to run until the memory was used up.
On the 34 benchmark cases, only the default `snapTolerance` of 0.3 left no face skewed over 4; 0.1 gave 1381 such faces in 16 cases and 0.5 gave 81 in 6. The manual now gives the range 0.2 to 0.45, and a value outside it gets a warning. Meshes are unchanged.

## v1.0.1 (2026-11-28)

**Bug fixes.** Fixes for the bugs found in a review of v1.0.0 ([#68](https://github.com/mmer547/cutmesh/issues/68)).
A case meshed with a sliding mesh and then remeshed with MRF zones kept the old `constant/dynamicMeshDict`, so the zone turned with the mesh and in a rotating frame. cutmesh now removes the `dynamicMeshDict` and `MRFProperties` it wrote when the mesh has no zones of that kind (a file you wrote is kept, with a warning).
With `relativeSizes: false` in `addLayers` (absolute thicknesses), the default `minThickness` of 0.05 was read as 5 cm and no layers were added. Left out, it is now 0.05 x the local cell size. **Meshes change in this case only.**
Most values of `addLayers` and `baseMesh` were not checked, and bad values ended in a traceback, an endless loop or running out of memory. They are now checked against the schema (the specification) and stop with an error naming the key. Values the schema rejects (such as numbers written as strings) are errors now, also where they happened to work. `baseMesh.maxSizeRatio` must be greater than 1 (up to 1 never finished).
Also fixed: a traceback when `case` is a file, `featureCaps: 1` read as true, and integer values written as `3.0` rejected. The meshes of the public examples are unchanged.

## v1.0.0 (2026-11-27)

**First stable version.** The meshDict specification is frozen: within 1.x, keys are not removed, renamed, or given a new meaning ([meshDict compatibility](https://mmer547.github.io/cutmesh/en/manual.html#compat)). A test holds the 1.0 keys with their types, allowed values, and required keys (`tests/data/meshdict_1.0.json`) and stops changes that would break them.
All the v1.0 conditions are met: CI passes, no known leaks, the public examples pass OpenFOAM's `checkMesh`, wheels are distributed, and the meshDict specification is frozen. This CHANGELOG was added. Meshes are unchanged.

## v0.9.0 (2026-11-27)

**Packaging.** Wheels with the Rust extension built in (Linux, Windows, and macOS, for any Python 3.9 or later) are attached to the [GitHub releases](https://github.com/mmer547/cutmesh/releases). Download one and `pip install` it to get the fast version without building anything. cutmesh is not published on PyPI.
The [meshDict compatibility policy](https://mmer547.github.io/cutmesh/en/manual.html#compat) from 1.0 is set, and retired or renamed keys are read as their replacement with a warning. Meshes are unchanged.

## v0.8.0 (2026-11-27)

**Reliability.** CI now runs OpenFOAM's `checkMesh` (v2512) on all 15 stirred-tank and showcase examples, and every one reports "Mesh OK". This also confirms that OpenFOAM reads cutmesh's binary format.
Thin slivers with wall faces skewed over 4, including cells merged from small pieces, are removed where the wall does not dent (the 1 mm gap example went from 8 such faces to 0).
Leaks where a wall thinner than the smallest cell meets another wall, such as a plate under a ceiling, are fixed (the synthetic `thin_walls` case went from 518 to 0).
Pull requests that change meshes on purpose can pass the mesh-comparison check with the `mesh-change` label.

## v0.7.1 (2026-11-26)

**Housekeeping.** The log and the benchmark results now break the long stages (octree, snapping, STL and rotating-zone cuts, assembly and others) down into their parts.
The version is kept in one place and shown by `cutmesh --version` and on the first line of the log. Meshes are unchanged.
Speed work ends with v0.7.0; next come reliability and packaging toward v1.0.0 (see the [roadmap](https://github.com/mmer547/cutmesh/issues/59)).

## v0.7.0 (2026-11-26)

**Performance improvements, step 3.** Speed-ups that may change the mesh slightly, each checked by a quality gate. Octree refinement tests the exact distance to the surfaces, feature edges and cylinders instead of sample points. The `gapRefinement` test looks at every wall coarsely first and samples finely only where it finds a thin gap. A snap that breaks a cell is redone only around that cell. The octree tests, cell assembly and leak check also do less work.
On the public tilted stirred-tank benchmark (about 1 million cells, 4 cores), runtime fell from 28.3 to about 20 seconds. The cylindrical base mesh example went from 74.6 to 24.4 seconds, and geometry preparation for a gap example with `gapRefinement` from 50.6 to 8.8 seconds (memory 6.2 to 1.4 GB).
Every benchmark case meets the gate for the changes that alter the mesh: no faces over 70 degrees non-orthogonality, no more faces with skewness over 4, no non-positive volumes, cell count within 3%, and no worse boundary layers or feature edges (`run_bench.py --gate`).

## v0.6.0 (2026-11-26)

**Performance improvements, step 2.** The remaining serial steps now run in parallel or in the Rust extension, with the same meshes as before. These include snapping, merging of small cut cells, the octree 2:1 balance and cell assembly, rotating-zone cuts, face pairing, and cell geometry.
On a real-world geometry with about 8.5 million cells, runtime fell from about 100 seconds to about 70 seconds, and peak memory stays at about 13 GB. The meshes of this geometry, the public benchmarks, and the examples were verified byte for byte.
The [example](https://mmer547.github.io/cutmesh/en/examples.html) timings were updated. The stirred tank went from 1.3 to 1.0 seconds and the 1 mm gap example from 9.2 to 7.3 seconds.

## v0.5.1 (2026-11-23)

**Lower memory usage.** Each stage now releases data it has finished using, including octree faces, intermediate cut results, search structures, and caches.
Peak memory dropped from 30 GB to about 13 GB on a real-world geometry with about 8.5 million cells, and from 7.8 GB to 3.4 GB in the 0.5 mm gap example (about 2 million cells). Usage is about 1.5–2 GB per million cells.
The mesh and runtime are unchanged.

## v0.5.0 (2026-11-22)

**Performance improvements, step 1.** The octree, snapping, STL and rotating-zone cuts, cell merging, assembly, and quality checks moved to the Rust extension and now run in parallel.
On a real-world geometry with about 8.5 million cells, runtime fell from 1209 seconds to about 100 seconds (about 12× faster) and memory use fell from 65 GB to about 30 GB. At each step, the mesh was verified byte for byte on this geometry and the public benchmarks.
The [example](https://mmer547.github.io/cutmesh/en/examples.html) timings were updated. The stirred tank went from 14.1 to 1.3 seconds and the 1 mm gap example from 131 to 9.2 seconds. The test machine also changed from 4 cores to 16.
This release also added automatic block layout for cylindrical base meshes and the [meshDict builder](https://mmer547.github.io/cutmesh/en/meshdict.html).

## v0.4.0 (2026-11-21)

Added exact cuts for sharp convex edges that do not align with the grid, sliding-mesh (AMI) interfaces for rotating zones, showcase cases for pipes, ducts, and bluff bodies,
and STL and meshDict input checks. The documentation site went live.

## v0.3.0 (2026-11-13)

Added splitting of thin cut cells at refinement transitions, improved boundary-layer coverage on curved walls and concave corners, and sped up octree and boundary-layer processing.
Also added automatic removal of duplicate and zero-area STL triangles and a benchmark suite.

## v0.2.0 (2026-10-25)

Added rotating-zone interfaces in narrow gaps, non-conforming rotating zones, and cylindrical base meshes. This release also added preservation of sub-cell gaps and walls,
automatic gap refinement, reduced chamfering of concave edges, and a boundary-layer thickness limit in narrow gaps.

## v0.1.0 (2026-10-21)

First release with octree cut-cell meshing inside STLs, OpenFOAM polyMesh export, rotating-zone cuts,
prismatic boundary layers, and a Rust extension for faster geometry calculations.
