two_pass.stl is a two-pass cooling channel (solids inlet, outlet, walls, divider; metres): the coolant
enters at x = 0 on one side of a thin sheet-metal divider (0.5 mm), turns at the far end and leaves at
x = 0 on the other side. meshDict.json in the working directory is a colleague's first attempt and does
not give a usable mesh. Find out why from cutmesh's results and fix the meshDict. Keep
`"checkLeaks": "error"`: the mesh must not join the two passes through the divider.
