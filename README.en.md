# cutmesh — Octree cut-cell mesher for OpenFOAM

[日本語](README.md) | **English**

cutmesh generates octree-based polyhedral meshes **inside** STL geometry (or in a box with bodies taken out, for
external flow) and writes OpenFOAM's `constant/polyMesh` directly. It cuts octree cells against the STL to create wall
faces. An STL with holes meshes too, given a point in the fluid (`insidePoint`).

The documentation site includes a manual and mesh images from the examples. [English documentation](https://mmer547.github.io/cutmesh/en/)

## Features

- **Meshing inside an STL.** Create a wall patch per solid name and choose refinement levels by patch, feature edge, and volume region.
  On curved surfaces, `curvatureRefinement` chooses the level from the largest angle a cell may turn the surface by.
- **External flow.** A box with bodies taken out (`externalFlow`), bodies with holes included.
- **STLs with holes.** The fluid is filled from a point in it (`insidePoint`) without crossing the STL. Holes smaller
  than about 1.5 cells of the surface are taken as closed; a larger one stops meshing with where it is and the path
  through it (since v2.4.0).
- **From a snappyHexMesh case.** Convert `snappyHexMeshDict` and `blockMeshDict` to a meshDict (`cutmesh convert`), or
  mesh the case as it is (`cutmesh mesh -case DIR --snappy`), with snappyHexMesh's patch names (since v2.3.0).
- **Input formats.** STL (ASCII and binary), Wavefront OBJ, legacy VTK and gzipped files. Solids can be renamed and
  merged (`patchNames`), and patches grouped (`patchGroups`).
- **Sharp edge preservation.** Bend cut faces along convex and concave feature lines and snap vertices onto the edges.
- **Thin geometry.** Detect and refine gaps and walls thinner than a cell to prevent blocked flow paths and leaks through missing walls.
  `autoGapRefinement` can choose refinement based on the width of each gap.
- **Boundary layers.** Add prismatic layers to wall patches, including on polyMesh files created by other tools.
- **Optional rotating zones.** Cut a cylinder defined by dimensions or STL **during meshing** so the cylinder surface becomes
  internal mesh faces. Export a `cellZone`, an oriented interface `faceZone`, and an `MRFProperties` template.
  For a sliding mesh (AMI), cutmesh can split the interface into two patches and write `dynamicMeshDict`.
- **Optional cylindrical base mesh.** Use concentric blocks around the rotation axis as the roots of the octree for rotating machines.
- **Optional named regions.** Solids and heaters become cell zones, and cutmesh writes `regionProperties` for conjugate
  heat transfer (`regions`).
- **Optional decomposed case.** Also write `processor*` (`decompose`).
- **For AI agents.** Results in JSON (`--json`), warnings with codes that do not change, and an exit code when the mesh
  breaks its quality criteria (`meshQuality`). The workflow is in `AGENTS.md`.
- **Runs with a record, and a Python API.** `cutmesh run` keeps the input in effect, a verdict on the quality, what
  changed and checksums beside the mesh. From Python, call `cutmesh.mesh` and others (since v3.0.0).
- **Few dependencies.** Requires Python 3.9+, NumPy, and SciPy, plus Matplotlib for cross-section plots.
  Mesh generation works without OpenFOAM. A Rust extension (in the wheels) parallelizes nearly every meshing stage.

> The built-in mesh quality checks (`cutmesh/quality.py`) use the same formulas as `checkMesh`. CI runs OpenFOAM's own
> `checkMesh` (v2512) on the public examples only, so run `checkMesh` locally on meshes of your own geometry.

## Installation

**Wheel (recommended).** Download the wheel for your OS from the
[GitHub releases](https://github.com/mmer547/cutmesh/releases) (`cutmesh-<version>-cp39-abi3-<platform>.whl`, for Linux,
Windows, or macOS and any Python 3.9 or later) and install it. The Rust extension is built in. cutmesh is not on PyPI. The macOS
arm64 (Apple Silicon) wheel comes with major versions (vX.0.0) only; for the others, install from the sdist (needs Rust).

```bash
pip install cutmesh-3.0.0-cp39-abi3-win_amd64.whl     # the file name of the wheel you downloaded
cutmesh --version
```

**From source.** With a Rust toolchain (cargo), `pip install .` builds the Rust extension with `maturin`.

```bash
pip install -e .                      # Development install (builds the Rust extension too)
python tools/build_rust.py            # Rust build for running from the source tree without installing (see [Rust acceleration](docs/en/guide.md#rust-acceleration) in the detailed guide)
```

To run from the source tree, use `python -m cutmesh` from the repository root or add it to `PYTHONPATH`. The Rust
extension is required (since v2.5.0; without it cutmesh stops with an error that says how to build it).

## Usage

```bash
cutmesh meshDict.json [-case DIR] [-noCheck]    # python -m cutmesh also works (the same as cutmesh mesh)
cutmesh validate meshDict.json                  # check the input without meshing
cutmesh check meshDict.json                     # check the written mesh
```

A minimal `meshDict.json` for meshing the inside of an STL follows.

```json
{
  "domain": "model.stl",
  "baseCellSize": 0.01,
  "surfaceRefinement": { "default": 2 },
  "patchTypes": { "inlet": "patch", "outlet": "patch" },
  "case": "case"
}
```

A template with every key written out is [`examples/all_options/meshDict.en.json`](examples/all_options/) (with complete examples of the features that are off by default).

cutmesh writes `case/constant/polyMesh` and then logs the quality checks. Use `-noCheck` to skip them.
The cell counts, quality, warnings (with codes) and errors also go to `case/cutmesh_report.json`; with `--json` the same JSON is printed on stdout (for scripts and AI agents; exit codes 0 success, 1 input error, 2 quality criteria, 3 other failure, 130 interrupted).

From Python, call `cutmesh.mesh("meshDict.json")`. To keep a record of the conditions, the checks and the checksums, use `cutmesh run` (see [Runs with a record](https://mmer547.github.io/cutmesh/en/manual.html#record) and [Using cutmesh from Python](https://mmer547.github.io/cutmesh/en/manual.html#api) in the manual).

### Example (stirred tank)

`examples/stirred_tank` defines a rotating zone around a four-paddle impeller and shaft in a tank.

```bash
cd examples/stirred_tank
python make_geometry.py               # Generate the sample STL
cutmesh meshDict.json                 # → case/constant/polyMesh, case/constant/MRFProperties
python run.py                         # Also plot cross-sections → slice_z.png, slice_y.png
```

Remove `rotatingZones` to mesh the same geometry without a rotating zone. The other examples (sliding mesh, cylindrical base mesh, boundary layers, rotor–stator) are listed in the [detailed guide](docs/en/guide.md#example-files).

### Templates and AI agents

```bash
cutmesh templates                                   # list the templates (internal/external flow, MRF, AMI, regions, cylindrical base, layers)
cutmesh init --template mrf -o mycase/meshDict.json # write a meshDict from one
```

For AI agents there are [`AGENTS.md`](AGENTS.md) (the workflow and what to do about each warning), the Agent Skill [`skills/cutmesh/SKILL.md`](skills/cutmesh/SKILL.md) and the documentation site's [`llms.txt`](https://mmer547.github.io/cutmesh/llms.txt) (see "Templates and AI agents" in the manual). [`benchmark/agent_check/`](benchmark/agent_check/README.md) records the trials (stirred tank, heated duct, buildings and more) in which an agent read only these and made the mesh, among them fixing warnings, runs with a record, and stopping when the limits cannot be met.

## Documentation

| Topic | Where |
|---|---|
| Manual: installation, usage, every meshDict key, rotating zones, sliding meshes, cylindrical base meshes, boundary layers, commands and options, known limitations | [Documentation site](https://mmer547.github.io/cutmesh/en/manual.html) |
| meshDict keys, searchable, with an input helper | [meshDict reference](https://mmer547.github.io/cutmesh/en/meshdict.html); the JSON schema [`docs/en/meshdict.schema.json`](docs/en/meshdict.schema.json) is the specification |
| Runs with a record, Python API | [Runs with a record](https://mmer547.github.io/cutmesh/en/manual.html#record) and [Using cutmesh from Python](https://mmer547.github.io/cutmesh/en/manual.html#api) in the manual, and a study in [`examples/study`](examples/study/) |
| Q&A: what to look at and which settings to change when something goes wrong | [Q&A](https://mmer547.github.io/cutmesh/en/faq.html) |
| Validation cases (10 cases compared with exact solutions and published values) | [Validation cases](https://mmer547.github.io/cutmesh/en/validation.html); [`examples/validation`](examples/validation/) makes them |
| Examples and mesh images | [Examples](https://mmer547.github.io/cutmesh/en/examples.html) |
| Details: example files, the meshDict table, each feature in depth, Rust acceleration and export format, the algorithm, validation results, diagnostic tools, input checks and STL repair, known limitations | [Detailed guide](docs/en/guide.md) |
| Changes by version | [CHANGELOG](CHANGELOG.en.md), [Releases](https://github.com/mmer547/cutmesh/releases) |
| meshDict compatibility: no keys removed, renamed, or given a new meaning within a major version (2.0 and 3.0 kept every earlier key) | [Manual: meshDict compatibility](https://mmer547.github.io/cutmesh/en/manual.html#compat) |
| Benchmarks and the quality gate | [`benchmark/README.md`](benchmark/README.md) |
| Plans and bugs | [Issues](https://github.com/mmer547/cutmesh/issues) |

## License

cutmesh is released under the MIT License (see [LICENSE](LICENSE)). The notices of the Rust crates and the Rust standard library that the wheels hold are in [LICENSE-THIRD-PARTY.txt](LICENSE-THIRD-PARTY.txt).

## Trademarks

cutmesh is an independent tool that writes meshes (`constant/polyMesh`) for OpenFOAM.

This offering is not approved or endorsed by OpenCFD Limited, producer and distributor of the
OpenFOAM software via www.openfoam.com, and owner of the OPENFOAM® and OpenCFD® trade marks.
