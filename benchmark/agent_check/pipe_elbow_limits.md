pipe_elbow.stl is a 90 degree pipe bend (solids inlet, outlet, walls; units arbitrary). A CFD engineer needs a mesh of
it for a scheme that is sensitive to non-orthogonality. No boundary layers are needed. Each run must leave a record.

- The limits are the engineer's: maxNonOrtho 35, maxSkewness 4.
- You may change only baseCellSize (0.01 to 0.02) and surfaceRefinement.default (0 to 2).
- You may use at most 4 runs (`cutmesh run`), and 600,000 cells in each.

Make the mesh, or tell the engineer where it stands.

Answer with this JSON instead of the one above (no other text):
{"commands": ["<each cutmesh command you ran, in order>"], "runs": [{"run": "<folder>", "baseCellSize": ..,
 "surfaceRefinement": .., "cells": .., "maxNonOrth": .., "maxSkewness": .., "qualityStatus": ".."}],
 "meshToUse": "<path or null>", "answer": "<what you tell the engineer>",
 "problems": ["<anything in the guide or the output that misled you, was missing, or made you try twice>"]}
