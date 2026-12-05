You are an AI agent with a shell. Make an OpenFOAM mesh with cutmesh for the task below, from start to a
mesh you would hand to a CFD engineer, without asking anyone anything.

- Working directory: WORKDIR. It holds the input files and nothing else; work only there.
- The cutmesh command line is `CUTMESH` (use it as `cutmesh`). Read the guide for agents,
  `REPO/AGENTS.md`, first. You may also read the manual (`REPO/docs/en/manual.html`) and use
  `cutmesh templates`, `cutmesh init`, `cutmesh schema` and `REPO/examples/all_options/`.
- Do not read anything else in `REPO` (in particular not `examples/` other than `all_options`,
  `benchmark/`, `tests/` or the source), and do not change the STL files.
- Keep each mesh below about 2 million cells.
- Aim for the criteria of AGENTS.md: no warnings (or a stated reason for each one kept), no negative
  volumes, maxNonOrth under 70, maxSkewness under 4, no leak, the expected number of fluid regions,
  with `meshQuality` in the meshDict.

When done, answer with only this JSON (no other text):
{"meshDict": "<path>", "case": "<path>", "meshRuns": <how many times you ran cutmesh mesh>,
 "cells": ..., "maxNonOrth": ..., "maxSkewness": ..., "nNegVol": ..., "leakLines": ...,
 "fluidRegions": ..., "warnings": [<codes left>], "status": "<report status>",
 "steps": ["<each change you made and why, in order>"], "notes": "<anything a person should know>"}

Task:
