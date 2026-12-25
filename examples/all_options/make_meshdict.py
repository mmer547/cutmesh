"""Writes the all-options template: meshDict.json (comments in Japanese), meshDict.en.json
(comments in English) and model.stl, a square duct 1.0 x 0.2 x 0.2 m with the solids
inlet (x = 0), outlet (x = 1) and walls.

    python make_meshdict.py

Every key of the meshDict is written with its default value (the few that need a value
for this duct, such as domain and baseCellSize, with one), each after a "//key" comment
taken from the meshDict schema.  A feature that is off by default (null or []) has a
complete example under "//key (example)" with every sub-key: to use it, copy that value
into the key.  tests/test_cli_report.py checks that the files are what this script writes
and that every key of the schema is in them."""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))

from cutmesh.schema import meshdict_schema               # noqa: E402

# the values written for this duct (the rest are the defaults from the schema)
VALUES = {
    "domain": "model.stl",
    "baseCellSize": 0.02,
    "case": "case",
    "patchTypes": {"inlet": "patch", "outlet": "patch", "walls": "wall"},
    "surfaceRefinement": {"default": 1, "walls": 1},
}

# complete examples of the features that are off by default (every sub-key written)
EXAMPLES = {
    "externalFlow": {
        "box": {"min": [-1.0, -1.0, 0.0], "max": [3.0, 1.0, 1.0]},
        "bodies": ["body.stl"],
        "names": {"xmin": "inlet", "xmax": "outlet", "ymin": "sides", "ymax": "sides",
                  "zmin": "ground", "zmax": "top"},
        "seed": [-0.9, 0.0, 0.5],
        "method": "auto",
    },
    "featureRefinement": {"default": 1, "walls": 2, "inlet/walls": 2},
    "refinementRegions": [
        {"box": {"min": [0.3, 0.05, 0.05], "max": [0.6, 0.15, 0.15]}, "level": 1},
        {"cylinder": {"point1": [0.8, 0.1, 0.0], "point2": [0.8, 0.1, 0.2], "radius": 0.05}, "level": 2},
        {"sphere": {"centre": [0.2, 0.1, 0.1], "radius": 0.04}, "level": 1, "mode": "inside"},
        {"cone": {"point1": [0.85, 0.1, 0.1], "point2": [1.0, 0.1, 0.1], "radius1": 0.03, "radius2": 0.08,
                  "innerRadius1": 0.0, "innerRadius2": 0.0}, "level": 1},
        {"line": {"points": [[0.1, 0.1, 0.05], [0.5, 0.1, 0.05], [0.9, 0.1, 0.1]], "radius": 0.01}, "level": 2},
        {"stl": "block.stl", "level": 1, "mode": "distance", "distance": 0.01},
    ],
    "patchNames": {"inlet": "in", "outlet": "out"},
    "patchGroups": {"walls": ["solidWalls"]},
    "distanceRefinement": [{"patches": ["walls"], "levels": [[0.01, 2], [0.03, 1]]}],
    "curvatureRefinement": [{"patches": ["walls"], "angle": 10, "maxLevel": 3}],
    "gapRefinement": {"thickness": 0.03, "level": 2},
    "autoGapRefinement": {"cellsAcross": 3, "maxLevel": 3},
    "rotatingZones": [
        {"name": "rotor",
         "cylinder": {"point1": [0.5, 0.1, 0.02], "point2": [0.5, 0.1, 0.18], "radius": 0.06,
                      "origin": [0.5, 0.1, 0.1]},
         "surfaceLevel": 2, "volumeLevel": 1, "omega": 31.416, "nonRotatingPatches": [],
         "wallProximity": {"distance": 0.01, "level": 3, "bufferLayers": 1},
         "ami": False, "conforming": True},
        {"name": "rotor2", "stl": "rotor2.stl", "origin": [0.8, 0.1, 0.1], "axis": [0, 0, 1],
         "surfaceLevel": 2, "volumeLevel": 1, "omega": -31.416, "nonRotatingPatches": [],
         "wallProximity": None, "ami": False, "conforming": True},
    ],
    "regions": [
        {"name": "heater", "box": {"min": [0.3, 0.06, 0.06], "max": [0.5, 0.14, 0.14]},
         "type": "solid", "surfaceLevel": 2, "volumeLevel": 0},
        {"name": "rod", "cylinder": {"point1": [0.7, 0.1, 0.03], "point2": [0.7, 0.1, 0.17], "radius": 0.03},
         "type": "solid", "surfaceLevel": 2, "volumeLevel": 0},
        {"name": "block", "stl": "block.stl", "type": "solid", "surfaceLevel": 1, "volumeLevel": 0},
    ],
    "meshQuality": {"maxNonOrtho": 65, "maxSkewness": 4, "relaxed": {"maxNonOrtho": 75, "maxSkewness": 6},
                    "onViolation": "warn"},
    "decompose": {"n": 4, "method": "auto", "balanceRegions": True},
    "baseMesh": {"type": "cylindrical", "origin": [0, 0, 0], "axis": [0, 0, 1], "zRange": [0.0, 0.2],
                 "dz": 0.02, "rOuter": 0.12, "cellSize": 0.02, "maxSizeRatio": 2.5},
    "addLayers": {
        "patches": ["walls"], "nLayers": 3, "expansionRatio": 1.2, "finalLayerThickness": 0.3,
        "firstLayerThickness": None, "yPlus": None,
        "patchLayers": {"walls": {"nLayers": 3, "expansionRatio": 1.2}},
        "relativeSizes": True, "minThickness": 0.05, "maxNonOrtho": 65.0,
        "relaxed": {"maxNonOrtho": 75, "maxSkewness": 6}, "maxSkewness": 4.0, "maxGapFraction": 0.3,
        "maxThicknessSlope": 0.5, "minEndThickness": 0.5, "minVolumeRatio": 0.05, "minNormalCos": 0.25, "wallNonOrthMargin": None, "cornerStretch": True,
        "mergeWallPoints": 0.1, "concaveSlide": 0.5, "nRings": 6, "nSmooth": 60, "nIter": 8,
        "nCollapseIter": 60,
    },
}
# a second example where a key has two forms
EXAMPLES_2 = {
    "baseMesh": {"type": "cylindrical", "origin": [0, 0, 0], "axis": [0, 0, 1], "nz": 10,
                 "core": {"halfWidth": 0.04, "n": 4},
                 "blocks": [{"rOuter": 0.08, "nr": 3, "nTheta": 16},
                            {"rOuter": 0.12, "nr": 2, "nTheta": 32, "radii": [0.08, 0.1, 0.12]}]},
    "autoGapRefinement": True,
    # the layer at the wall from a target y+ (water at 2 m/s along 0.2 m; y+ 30 for wall functions)
    "addLayers": {"patches": ["walls"], "nLayers": 5, "expansionRatio": 1.2,
                  "yPlus": {"target": 30, "velocity": 2.0, "length": 0.2, "nu": 1e-6}},
}

TEXT = {
    "ja": {
        "title": "cutmesh の meshDict の全項目（examples/all_options）。値は既定値（domain・baseCellSize など"
                 "この例のダクトに合わせた数項目を除く）。STL とセル寸法を書き換えればそのまま使えます。"
                 "既定で使わない機能（null や []）は「//キー (例)」に全部の項目を書いた例があり、その値をキーに"
                 "写すと有効になります。// で始まるキーはコメントで、消してもかまいません。"
                 "詳しくはマニュアルの meshDict リファレンス。python -m cutmesh meshDict.json でメッシュを作り、"
                 "cutmesh validate meshDict.json で作らずに検査できます。",
        "example": " (例)",
        "example2": " (例 2)",
        "use": "（使うときは「//{key} (例)」の値をここに写す）",
    },
    "en": {
        "title": "Every key of a cutmesh meshDict (examples/all_options). The values are the defaults, except a few"
                 " such as domain and baseCellSize set for this example's duct. Change the STL and the cell size"
                 " and it is ready to use. Features that are off by default (null or []) have a complete example"
                 " with every sub-key under \"//key (example)\": copy its value into the key to turn the feature"
                 " on. Keys starting with // are comments and can be removed. See the meshDict reference in the"
                 " manual. Mesh with python -m cutmesh meshDict.en.json; check without meshing with"
                 " cutmesh validate meshDict.en.json.",
        "example": " (example)",
        "example2": " (example 2)",
        "use": " (to use it, copy the value of \"//{key} (example)\" here)",
    },
}


def build(lang):
    schema = meshdict_schema(lang)
    T = TEXT[lang]
    md = {"//": T["title"]}
    for key, prop in schema["properties"].items():
        value = VALUES.get(key, prop.get("default"))
        desc = (prop.get("description") or "").strip()
        off = key in EXAMPLES and value in (None, [], {})
        if off:
            desc += T["use"].format(key=key)
        md["//" + key] = desc
        md[key] = value
        if key in EXAMPLES:
            md["//" + key + T["example"]] = EXAMPLES[key]
        if key in EXAMPLES_2:
            md["//" + key + T["example2"]] = EXAMPLES_2[key]
    return md


def dumps(v, indent=0, width=110):
    """JSON with short lists and objects on one line"""
    flat = json.dumps(v, ensure_ascii=False)
    if not isinstance(v, (dict, list)) or len(flat) + indent <= width:
        return flat
    pad = " " * (indent + 2)
    if isinstance(v, list):
        return "[\n" + ",\n".join(pad + dumps(x, indent + 2, width) for x in v) + "\n" + " " * indent + "]"
    items = [pad + json.dumps(k, ensure_ascii=False) + ": " + dumps(x, indent + 2, width) for k, x in v.items()]
    return "{\n" + ",\n".join(items) + "\n" + " " * indent + "}"


def files():
    """{file name: content}"""
    return {"meshDict.json": dumps(build("ja")) + "\n", "meshDict.en.json": dumps(build("en")) + "\n"}


def duct_triangles():
    import numpy as np
    L, W = 1.0, 0.2
    v = np.array([[0, 0, 0], [L, 0, 0], [L, W, 0], [0, W, 0], [0, 0, W], [L, 0, W], [L, W, W], [0, W, W]], float)
    quads = {"inlet": [(0, 4, 7, 3)], "outlet": [(1, 2, 6, 5)],
             "walls": [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (3, 7, 6, 2)]}
    return [(name, np.array([[v[a], v[b], v[c]] for a, b, c, d in qs for a, b, c in ((a, b, c), (a, c, d))]))
            for name, qs in quads.items()]


def main():
    from cutmesh.geometry import write_stl_ascii
    for name, text in files().items():
        with open(os.path.join(HERE, name), "w", encoding="utf-8", newline="\n") as f:
            f.write(text)
    write_stl_ascii(os.path.join(HERE, "model.stl"), duct_triangles())
    print("wrote meshDict.json, meshDict.en.json, model.stl")


if __name__ == "__main__":
    main()
