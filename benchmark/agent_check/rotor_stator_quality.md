tank_stator_1mm.stl is a stirred tank with a fixed ring (stator) 1 mm outside the impeller blades
(solids such as walls, top, shaft, impeller, stator, statorInner; metres). The impeller turns at
300 rpm and is to be solved with MRF in the rotating zone already set in meshDict.json. That meshDict is
a colleague's attempt and cutmesh stops with an error. Find out why from cutmesh's results and fix
the meshDict. Keep the case's quality criteria (`meshQuality`: maxNonOrtho 65, maxSkewness 4,
onViolation error) and the rotating zone.
