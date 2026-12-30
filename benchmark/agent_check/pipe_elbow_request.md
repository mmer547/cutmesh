pipe_elbow.stl is a 90 degree pipe bend (solids inlet, outlet, walls; units arbitrary). Two meshes for a steady
turbulent internal-flow simulation are to be compared later by other people, who must be able to see what each
mesh was made from, repeat it, and see whether it met its limits. No boundary layers are needed.

1. Find out from cutmesh itself (its commands, not only the guide) what this version can do for that.
2. Make a first mesh of at most 300,000 cells, with a record of its run, that meets limits you set for
   non-orthogonality and skewness.
3. Make a second one from it in which exactly one setting differs: the walls one refinement level finer. Its record
   must say what it comes from, what changed and why.
4. Show from the records alone, without the log, that both met their limits, and what changed.

Answer with this JSON instead of the one above (no other text):
{"commands": ["<each cutmesh command you ran, in order>"], "firstRequest": "<path>", "firstRun": "<path>",
 "secondRequest": "<path>", "secondRun": "<path>", "cells": [.., ..], "maxNonOrth": [.., ..], "maxSkewness": [.., ..],
 "qualityStatus": ["..", ".."], "changes": <what the second record says changed>,
 "steps": ["<what you did and why, in order>"], "problems": ["<anything in the guide or the output that misled you,
 was missing, or made you try twice>"], "notes": "<anything a person should know>"}
