"""The settings of a meshDict as a JSON Schema (draft 2020-12), for editors and for the
meshDict form of the documentation site (docs/meshdict.html).

meshdict_schema() returns the Japanese schema as a dict (use language="en" for English).
Every key that config.validate_config()
knows is here, with its default (taken from mesher.DEFAULTS and layers.DEFAULTS), its type
and its range; tests/test_schema.py keeps the two in step.  The descriptions follow the
tables of docs/manual.html.

Besides the standard keywords, each property carries a few "x-" annotations for the form:
    x-group     section of the form ("basic", "refine", "snap", "thin", "check", ...)
    x-advanced  true: shown only with "詳細な設定も表示"
    x-widget    how to edit a value the standard keywords do not describe well:
                "vec3", "stl" (file name), "stlList" (file names), "solidLevels" / "solidTypes" /
                "solidGroups" (patch name -> value), "solidNames" (solid name -> patch name),
                "solidList" (patch names), "patchSettings" (patch name -> object), "boxNames"
                (box face -> name), "points" (list of points), "pairs" ([distance, level] list),
                "numList" (numbers), "json" (JSON text)
    x-doc       anchor of the section in docs/manual.html
    x-unit      unit shown next to the field: every number has one, its own or that of the value it is
                part of ("1": a count, a level, a ratio; not shown)

    python -m cutmesh.schema            # print the schema
    python tools/gen_meshdict_schema.py # write the Japanese and English documentation assets
"""
import copy
import json
import sys

# region names (regions[].name, defaultRegion) go into OpenFOAM dictionaries, file names and
# patch names (regionProperties, constant/<name>/, <name>_to_<other>): plain words only
REGION_NAME = r"^[A-Za-z_][A-Za-z0-9_-]*$"
# a word in an OpenFOAM dictionary (patch names, types and groups in constant/polyMesh/boundary)
FOAM_WORD = r'^[^\s"\'\\/;{}()\[\]$#]+$'

SCHEMA_ID = "https://mmer547.github.io/cutmesh/meshdict.schema.json"
SCHEMA_ID_EN = "https://mmer547.github.io/cutmesh/en/meshdict.schema.json"

# Sections in order: (key, (Japanese title, English title), manual anchor).
GROUPS = [
    ("basic", ("基本", "Basic"), "md-basic"),
    ("refine", ("細分化", "Refinement"), "md-refine"),
    ("zones", ("回転ゾーン", "Rotating zones"), "zones"),
    ("snap", ("スナップと統合", "Snapping and merging"), "md-snap"),
    ("thin", ("薄い形状", "Thin geometry"), "md-thin"),
    ("check", ("検査と出力", "Checks and output"), "md-check"),
    ("baseMesh", ("ベースメッシュ", "Base mesh"), "cylbase"),
    ("layers", ("境界層", "Boundary layers"), "layers"),
]

PATCH_TYPES = ["wall", "patch", "symmetry", "symmetryPlane", "empty", "wedge"]


def _p(typ, desc, default=None, *, group=None, advanced=False, widget=None, unit=None,
       doc=None, has_default=True, **kw):
    """One property with a (Japanese, English) description."""
    d = {"type": typ, "description": desc}
    if has_default:
        d["default"] = copy.deepcopy(default)
    d.update(kw)
    for k, v in (("x-group", group), ("x-advanced", advanced or None), ("x-widget", widget),
                 ("x-unit", unit), ("x-doc", doc)):
        if v is not None:
            d[k] = v
    return d


def _vec3(desc, default=None, **kw):
    kw.setdefault("widget", "vec3")
    return _p("array", desc, default, items={"type": "number"}, minItems=3, maxItems=3, **kw)


def _num(desc, **kw):
    """a number (or integer: typ=...) inside an object, without a default"""
    typ = kw.pop("typ", "number")
    return _p(typ, desc, has_default=False, **kw)


def _yplus_props():
    """the keys of addLayers.yPlus (also of a patch's yPlus in patchLayers)"""
    return {
        "target": _num(("目標の y⁺", "Target y+"), exclusiveMinimum=0),
        "velocity": _num(("流速", "Velocity"), exclusiveMinimum=0, unit="m/s"),
        "length": _num(("代表長さ", "Characteristic length"), exclusiveMinimum=0, unit="m"),
        "nu": _num(("動粘度", "Kinematic viscosity"), exclusiveMinimum=0, unit="m²/s"),
    }


def _criteria_props():
    """maxNonOrtho and maxSkewness of meshQuality, meshQuality.relaxed and addLayers.relaxed"""
    return {
        "maxNonOrtho": _num(("非直交角の上限", "Non-orthogonality limit"), exclusiveMinimum=0, maximum=90,
                            unit="deg"),
        "maxSkewness": _num(("歪度の上限", "Skewness limit"), exclusiveMinimum=0),
    }


def _box(desc):
    return {
        "type": "object", "description": desc,
        "required": ["min", "max"],
        "additionalProperties": False,
        "properties": {
            "min": _vec3(("最小の角（x, y, z）", "Lower corner (x, y, z)"), has_default=False, unit="m"),
            "max": _vec3((
                "最大の角（各成分が min より大きい）",
                "Upper corner (each component greater than in min)",
            ), has_default=False, unit="m"),
        },
    }


def _sphere(desc):
    return {
        "type": "object", "description": desc,
        "required": ["centre", "radius"],
        "additionalProperties": False,
        "properties": {
            "centre": _vec3(("中心", "Centre"), has_default=False, unit="m"),
            "radius": _p("number", ("半径", "Radius"), has_default=False, exclusiveMinimum=0, unit="m"),
        },
    }


def _cone(desc):
    r = lambda ja, en: _p("number", (ja, en), has_default=False, minimum=0, unit="m")
    return {
        "type": "object", "description": desc,
        "required": ["point1", "point2", "radius1", "radius2"],
        "additionalProperties": False,
        "properties": {
            "point1": _vec3(("軸の一端", "One endpoint of the axis"), has_default=False, unit="m"),
            "point2": _vec3(("軸のもう一端（point1 と違う点）",
                             "The other endpoint of the axis (must differ from point1)"),
                            has_default=False, unit="m"),
            "radius1": r("point1 での半径", "Radius at point1"),
            "radius2": r("point2 での半径（radius1 と両方 0 にはできない）",
                         "Radius at point2 (radius1 and radius2 may not both be 0)"),
            "innerRadius1": r("point1 での内側の半径（中空の円錐。省略時は 0）",
                              "Inner radius at point1 (a hollow cone; default 0)"),
            "innerRadius2": r("point2 での内側の半径（省略時は 0）", "Inner radius at point2 (default 0)"),
        },
    }


def _line(desc):
    return {
        "type": "object", "description": desc,
        "required": ["points", "radius"],
        "additionalProperties": False,
        "properties": {
            "points": _p("array", ("折れ線の点（2 つ以上）", "Points of the polyline (2 or more)"),
                         has_default=False, minItems=2, widget="points", unit="m",
                         items={"type": "array", "items": {"type": "number"}, "minItems": 3, "maxItems": 3}),
            "radius": _p("number", ("線からの距離", "Distance from the line"), has_default=False,
                         exclusiveMinimum=0, unit="m"),
        },
    }


def _cylinder(desc):
    return {
        "type": "object", "description": desc, "x-widget": "cylinder",
        "required": ["point1", "point2", "radius"],
        "additionalProperties": False,
        "properties": {
            "point1": _vec3(("軸の一端", "One endpoint of the axis"), has_default=False, unit="m"),
            "point2": _vec3((
                "軸のもう一端（point1 と違う点）",
                "The other endpoint of the axis (must differ from point1)",
            ), has_default=False, unit="m"),
            "radius": _p("number", ("半径", "Radius"), has_default=False, exclusiveMinimum=0, unit="m"),
            "origin": _vec3((
                "回転の中心（回転ゾーンのみ。省略時は point1）",
                "Center of rotation (rotating zones only, defaults to point1)",
            ), has_default=False,
                            unit="m", advanced=True),
        },
    }


def _top(D):
    """top-level properties; D = mesher.DEFAULTS"""
    G = {}

    def add(key, prop):
        G[key] = prop

    # ---- basic
    add("domain", _p(["string", "array"], (
        "流体領域の STL（閉曲面、複数 solid 可。solid 名がパッチ名）。meshDict.json のあるフォルダーからの相対パス。"
        "domain か externalFlow のどちらかが要る。OBJ（グループが solid）・レガシー VTK・gzip（.gz）も読む（v2.3.0 から。"
        "ほかの STL を指すキーも同じ）。境界面ごとのファイルのリストでもよい（v2.13.0 から）：合わせて閉曲面になり、"
        "solid が 1 つのファイルはファイル名（inlet.stl なら inlet）が、複数のファイルは solid 名がパッチ名",
        "Watertight STL of the fluid domain. It can contain multiple solids, whose names become patch "
        "names. The path is relative to meshDict.json. Either domain or externalFlow is required. OBJ (the "
        "groups are the solids), legacy VTK and gzipped (.gz) files are read too (since v2.3.0; so are the "
        "other keys that name an STL). It can also be a list of files, one per boundary (since v2.13.0): "
        "together they close the domain; a file with one solid names its patch by the file name (inlet.stl: "
        "inlet), one with several by the solid names.",
    ), has_default=False,
                     group="basic", widget="stl", minLength=1, doc="md-basic",
                     items={"type": "string", "minLength": 1}))
    add("externalFlow", _p(["object", "null"], (
        "外部流れの領域：外側の箱 box から物体 bodies を取り除いた領域（domain の代わりに与える。v1.2.0 から。method"
        " boolean には manifold3d が要る）",
        "External-flow domain: the outer box with the bodies taken out, given instead of domain (since v1.2.0; "
        "method boolean needs manifold3d).",
    ), has_default=False, group="basic", doc="md-external",
        additionalProperties=False, required=["box"],
        properties={
            "box": _box(("外側の箱（座標軸に沿う）。面は xmin, xmax, ymin, ymax, zmin, zmax のパッチになる",
                         "Outer box (axis-aligned); its faces become the patches xmin, xmax, ymin, ymax, zmin, zmax")),
            "bodies": _p("array", (
                "取り除く物体の STL（solid 名が壁のパッチ名。箱の面にかかっても、物体どうしが重なってもよい。method boolean"
                " では閉曲面、fill では穴があってもよい）",
                "STLs of the bodies to take out (solid names become wall patches; they may cut the box faces and "
                "each other; watertight for method boolean, with holes allowed for fill)",
            ), [], items={"type": "string", "minLength": 1}, widget="stlList"),
            "names": _p("object", (
                "箱の面のパッチ名（xmin, xmax, ymin, ymax, zmin, zmax → 名前。同じ名前の面は 1 つのパッチ。型は"
                " patchTypes で指定がなければ patch）",
                "Patch names of the box faces (xmin, xmax, ymin, ymax, zmin, zmax -> name; faces with one name "
                "make one patch, of type patch unless patchTypes says otherwise)",
            ), {}, additionalProperties={"type": "string", "minLength": 1}, widget="boxNames",
                propertyNames={"enum": ["xmin", "xmax", "ymin", "ymax", "zmin", "zmax"]}),
            "seed": _vec3((
                "種点：この点を含む流体の領域だけを残す（物体の中の閉じた空洞などを除く）",
                "Seed point: only the fluid region holding it is kept (removes closed cavities in bodies and "
                "the like)",
            ), has_default=False, unit="m"),
            "method": _p("string", (
                "物体を取り除く方法。boolean：メッシュのブーリアン演算で 1 つの閉曲面にする（manifold3d が要り、物体は閉曲面）。"
                "fill：箱の面と物体の三角形をそのまま使い、seed から面を越えずに流体を塗る（seed が要る。物体は閉じていなくて"
                "よく、面の細分化レベルのセルの約 1.5 倍より小さい穴は塞いだものとして扱う。それより大きい穴からは物体の中も"
                "流体になる）。auto：manifold3d があり物体がすべて閉じていれば boolean、そうでなければ fill（v2.4.0 から）",
                "How the bodies are taken out. boolean: a mesh boolean makes one closed surface (needs manifold3d "
                "and watertight bodies). fill: the box faces and the bodies' triangles as they are, the fluid filled "
                "from seed without crossing them (needs seed; the bodies need not be closed: a hole smaller than "
                "about 1.5 cells of the surface level is taken as closed, through a larger one the inside of the "
                "body is fluid too). auto: boolean if manifold3d is installed and every body is closed, else fill "
                "(since v2.4.0)",
            ), "auto", enum=["auto", "boolean", "fill"]),
        }))
    add("insidePoint", _p(["array", "null"], (
        "domain の STL が閉じていない（穴や隙間がある）ときの流体の中の点。この点から STL を越えずに流体を塗って内外を決める。"
        "穴が面の細分化レベルのセルの約 1.5 倍より小さければ塞いだものとして扱い、それより大きければ流体が外へ抜ける経路を"
        " CASE/cutmesh_hole_path.vtk に書いて止める。null（既定）なら STL は閉じているものとして光線の交差の偶奇で決める"
        "（v2.4.0 から）",
        "A point in the fluid, for a domain STL that is not closed (holes or gaps): the fluid is filled from it"
        " without crossing the STL to tell inside from outside. A hole smaller than about 1.5 cells of the"
        " surface's refinement level is taken as closed; through a larger one the fill leaves the surface, and"
        " meshing stops with the path written to CASE/cutmesh_hole_path.vtk. null (default): the STL is taken as"
        " closed and the sides go by the parity of ray crossings (since v2.4.0).",
    ), D["insidePoint"], group="basic", items={"type": "number"}, minItems=3, maxItems=3, widget="vec3",
        unit="m", doc="md-basic"))
    add("baseCellSize", _p("number", (
        "レベル 0 のセルの辺長。レベル L のセルは baseCellSize / 2^L",
        "Level 0 cell edge length. The size at level L is baseCellSize / 2^L.",
    ),
                           has_default=False, group="basic", exclusiveMinimum=0, unit="m",
                           doc="md-basic"))
    add("case", _p("string", (
        "出力先のケースディレクトリ",
        "Output case directory",
    ), ".", group="basic", doc="md-basic"))
    add("patchTypes", _p("object", (
        "パッチ名 → タイプ（wall, patch など）。書かないパッチは wall",
        "Patch name → type (such as wall or patch). Omitted patches are treated as wall.",
    ),
                         D["patchTypes"], group="basic", widget="solidTypes",
                         additionalProperties={"type": "string", "minLength": 1,     # (frozen since 1.0: the word
                                               "examples": PATCH_TYPES},  # rule is in validation)
                         doc="md-basic"))
    add("patchNames", _p("object", (
        "solid 名 → パッチ名。solid の名前を変え、同じ名前にした solid は 1 つのパッチにまとめる。ほかのキー"
        "（patchTypes・surfaceRefinement・addLayers など）は変えた後の名前で書く。v2.3.0 から",
        "Solid name → patch name. Renames solids; solids given the same name make one patch. The other"
        " keys (patchTypes, surfaceRefinement, addLayers, ...) use the new names. Since v2.3.0.",
    ),
                         D["patchNames"], group="basic", advanced=True, widget="solidNames",
                         additionalProperties={"type": "string", "pattern": FOAM_WORD},
                         doc="md-basic"))
    add("patchGroups", _p("object", (
        "パッチ名 → グループ名のリスト。boundary の inGroups に書き、0/ の境界条件をグループ名でまとめて"
        "指定できる（wall タイプのパッチは書かなくても wall グループに入る）。v2.3.0 から",
        "Patch name → list of group names, written in inGroups of the boundary, so that the boundary"
        " conditions in 0/ can name a group (patches of type wall are in the group wall anyway). Since v2.3.0.",
    ),
                         D["patchGroups"], group="basic", advanced=True, widget="solidGroups",
                         additionalProperties={"type": "array",
                                               "items": {"type": "string", "pattern": FOAM_WORD}},
                         doc="md-basic"))
    add("keepEmptyPatches", _p("boolean", (
        "面のないパッチも書く。false なら書かない（snappyHexMesh と同じ。0/ の境界条件にないパッチが残らない）。"
        "v2.3.0 から",
        "Write patches that have no faces too. false: they are not written (as snappyHexMesh does, so that no"
        " patch is left that the boundary conditions in 0/ do not name). Since v2.3.0.",
    ), D["keepEmptyPatches"], group="basic", advanced=True, doc="md-basic"))
    add("padding", _p("integer", (
        "STL の外接箱の周りに足すベースセルの数",
        "Number of base cells to add around the STL bounding box",
    ), D["padding"],
                      group="basic", advanced=True, minimum=0, doc="md-basic"))

    # ---- refinement
    add("surfaceRefinement", _p("object", (
        "solid 名 → 細分化レベル。default で残りの solid の既定値",
        "Solid name → refinement level. Set default for all remaining solids.",
    ),
                                D["surfaceRefinement"], group="refine", widget="solidLevels",
                                additionalProperties={"type": "integer", "minimum": 0},
                                doc="md-refine"))
    add("featureLevel", _p(["integer", "null"], (
        "特徴線（鋭角エッジ）の近くの細分化レベル（null = 表面の最大レベル）",
        "Refinement level near sharp feature edges (null uses the maximum surface level)",
    ), D["featureLevel"], group="refine",
                           minimum=0, doc="md-refine"))
    add("featureRefinement", _p("object", (
        "特徴線ごとの細分化レベル。\"solid 名\" はその solid の中の鋭い稜線、\"solidA/solidB\" は 2 つの solid の境目の線、"
        "default は残りの特徴線（省くと featureLevel）。v1.4.0 から",
        "Refinement level per feature line: \"solid\" for the sharp edges within that solid, \"solidA/solidB\" for the "
        "line between two solids, default for the other feature lines (featureLevel when left out). Since v1.4.0",
    ), D["featureRefinement"], group="refine", widget="solidLevels",
        additionalProperties={"type": "integer", "minimum": 0}, doc="md-refine"))
    add("featureAngle", _p("number", (
        "特徴線を抽出する角度",
        "Angle threshold for detecting feature edges",
    ), D["featureAngle"], group="refine",
                           exclusiveMinimum=0, exclusiveMaximum=180, unit="deg", doc="md-refine"))
    add("refinementRegions", _p("array", (
        "体積の細分化領域（形の中をレベル level まで細かくする。形は円筒 cylinder・直方体 box・球 sphere・"
        "円錐 cone・線 line・閉じた STL stl。複数を書くとそれぞれ。mode で形の外や面からの距離にもできる。"
        "sphere・cone・line・stl・mode は v2.3.0 から）",
        "Volume refinement regions. Refine inside each shape to its level. The shapes are cylinder, box,"
        " sphere, cone, line and a closed STL (stl); each one given is refined. mode refines outside the"
        " shape or near its surface instead (sphere, cone, line, stl and mode since v2.3.0).",
    ),
                                D["refinementRegions"], group="refine", doc="md-refine",
                                items={"type": "object", "required": ["level"],
                                       "additionalProperties": False,
                                       "properties": {
                                           "cylinder": _cylinder(("細分化する円筒", "Cylinder to refine")),
                                           "box": _box(("細分化する直方体（座標軸に沿う）",
                                                        "Axis-aligned box to refine")),
                                           "sphere": _sphere(("細分化する球", "Sphere to refine")),
                                           "cone": _cone(("細分化する円錐台", "Cone frustum to refine")),
                                           "line": _line(("細分化する線（折れ線からの距離 radius 以内）",
                                                          "Line to refine (within radius of a polyline)")),
                                           "stl": _p("string", (
                                               "細分化する閉じた STL（meshDict のフォルダからの相対パス）",
                                               "Closed STL to refine (path relative to the meshDict)",
                                           ), has_default=False, widget="stl", minLength=1),
                                           "mode": _p("string", (
                                               "細かくする所: inside（形の中）、outside（形の外）、distance（形の面から"
                                               " distance 以内、両側）",
                                               "Where to refine: inside (the shape), outside (outside it), distance"
                                               " (within distance of its surface, both sides)",
                                           ), "inside", enum=["inside", "outside", "distance"]),
                                           "distance": _p("number", (
                                               "mode が distance のときの、形の面からの距離",
                                               "With mode distance: the distance from the shape's surface",
                                           ), has_default=False, exclusiveMinimum=0, unit="m"),
                                           "level": _p("integer", (
                                               "細分化レベル",
                                               "Refinement level",
                                           ), has_default=False,
                                                       minimum=0)}}))
    add("distanceRefinement", _p("array", (
        "パッチからの距離帯別の細分化：patches から距離 distance 以内をレベル level まで細かくする"
        "（levels は [distance, level] の組。v1.2.0 から）",
        "Refinement in distance bands around patches: within each distance of the patches, refine to its "
        "level (levels: [distance, level] pairs; since v1.2.0)",
    ), D["distanceRefinement"], group="refine", doc="md-refine",
        items={"type": "object", "required": ["patches", "levels"], "additionalProperties": False,
               "properties": {
                   "patches": _p("array", ("距離を測るパッチ名", "Patches the distance is measured from"),
                                 has_default=False, items={"type": "string", "minLength": 1}, minItems=1,
                                 widget="solidList"),
                   "levels": _p("array", (
                       "[距離, レベル] の組の並び（例 [[0.05, 4], [0.2, 3]]）",
                       "List of [distance, level] pairs (e.g. [[0.05, 4], [0.2, 3]])",
                   ), has_default=False, minItems=1, widget="pairs", unit="[m, 1]",
                       items={"type": "array", "minItems": 2, "maxItems": 2,
                              "prefixItems": [{"type": "number", "exclusiveMinimum": 0},
                                              {"type": "integer", "minimum": 0}]})}}))
    add("curvatureRefinement", _p("array", (
        "曲率による細分化：曲がった面を、1 セルで面の向きが angle 度以上変わらないレベル（上限 maxLevel）まで細かくする"
        "（半径 R の面はセル幅 R × angle [rad] 以下。patches を省くと全パッチ。特徴線は対象外。v2.4.0 から）",
        "Refinement by curvature: curved surfaces are refined until a cell turns them by at most angle degrees "
        "(cells of R x angle [rad] at most on a surface of radius R), up to maxLevel. Without patches, all "
        "patches. Feature edges are not curvature. Since v2.4.0.",
    ), D["curvatureRefinement"], group="refine", doc="md-refine",
        items={"type": "object", "required": ["angle", "maxLevel"], "additionalProperties": False,
               "properties": {
                   "patches": _p("array", ("対象のパッチ名（既定: すべて）", "Patches to refine (default: all)"),
                                 has_default=False, items={"type": "string", "minLength": 1}, minItems=1,
                                 widget="solidList"),
                   "angle": _p("number", (
                       "1 セルで面の向きが変わる角度の上限",
                       "Largest angle a cell may turn the surface by",
                   ), has_default=False, exclusiveMinimum=0, maximum=90, unit="deg"),
                   "maxLevel": _p("integer", (
                       "レベルの上限",
                       "Maximum level",
                   ), has_default=False, minimum=0)}}))
    add("bufferLayers", _p("integer", (
        "レベルの遷移ごとのバッファセルの数。1 にするとセル数が減る",
        "Number of buffer cells at each level transition. Set to 1 to reduce the cell count.",
    ),
                           D["bufferLayers"], group="refine", minimum=0, doc="md-refine"))
    add("gapRefinement", _p(["object", "null"], (
        "流体の厚みが thickness 未満の所（スロットの先端、狭い流路）の壁を level まで細分化する",
        "Refine walls to level where the fluid is thinner than thickness (for example, at slot tips or in "
        "narrow channels).",
    ), has_default=False, group="refine",
                            advanced=True, doc="md-refine",
                            required=["thickness", "level"], additionalProperties=False,
                            properties={
                                "thickness": _p("number", ("流体の厚み", "Fluid thickness"), has_default=False,
                                                exclusiveMinimum=0, unit="m"),
                                "level": _p("integer", (
                                    "細分化レベル",
                                    "Refinement level",
                                ), has_default=False, minimum=0)}))
    add("autoGapRefinement", _p(["boolean", "object", "array", "null"],
                                (
                                    "壁から向かいの壁までの隙間に cellsAcross 個のセルが入るレベル（上限 maxLevel）まで壁を細分化する。true で既定値。"
                                    "[{\"patches\": [...], \"cellsAcross\": n, \"maxLevel\": L}, ...] のリストなら、項目ごとにそのパッチの壁だけ"
                                    "（隙間は向かいのどの壁までも測る。patches を省くと全パッチ。v2.6.0 から）",
                                    "Refine walls until cellsAcross cells fit in the gap to the opposing "
                                    "wall, up to maxLevel. Set to true to use the defaults. A list "
                                    "[{\"patches\": [...], \"cellsAcross\": n, \"maxLevel\": L}, ...] refines, for each entry, the "
                                    "walls of its patches only (the gap is measured to any wall; without patches, all patches; "
                                    "since v2.6.0).",
                                ),
                                has_default=False, group="refine", doc="md-refine",
                                additionalProperties=False,
                                items={"type": "object", "additionalProperties": False, "properties": {
                                    "patches": _p("array", (
                                        "細分化する壁のパッチ（省くと全パッチ）",
                                        "Patches whose walls are refined (all patches if left out)",
                                    ), has_default=False, items={"type": "string", "minLength": 1}, minItems=1,
                                        widget="solidList"),
                                    "cellsAcross": _num(("隙間に入れるセルの数", "Number of cells across the gap"),
                                                        exclusiveMinimum=0),
                                    "maxLevel": _num((
                                        "レベルの上限（既定: 表面レベルの最大 + 2）",
                                        "Maximum level (defaults to the maximum surface level + 2)",
                                    ), typ="integer", minimum=0)}},
                                properties={
                                    "cellsAcross": _p("number", (
                                        "隙間に入れるセルの数",
                                        "Number of cells across the gap",
                                    ), 3,
                                                      exclusiveMinimum=0),
                                    "maxLevel": _p("integer", (
                                        "レベルの上限（既定: 表面レベルの最大 + 2）",
                                        "Maximum level (defaults to the maximum surface level + 2)",
                                    ),
                                                   has_default=False, minimum=0)}))

    # ---- rotating zones
    zone = {
        "type": "object", "required": ["name"], "additionalProperties": False,
        "oneOf": [{"required": ["cylinder"]}, {"required": ["stl"]}],
        "properties": {
            "name": _p("string", (
                "ゾーン名（cellZone 名。faceZone は <name>_interface）",
                "Zone name (cellZone name, with <name>_interface as the faceZone name)",
            ),
                       has_default=False, minLength=1),
            "cylinder": _cylinder((
                "回転ゾーンの円筒（stl とどちらか一方）",
                "Rotating zone cylinder (specify either cylinder or stl)",
            )),
            "stl": _p("string", (
                "円筒の代わりに閉じた STL で与える（cylinder とどちらか一方）",
                "Closed STL for the rotating zone (specify either cylinder or stl)",
            ),
                      has_default=False, widget="stl", minLength=1),
            "origin": _vec3((
                "STL ゾーンの回転の中心",
                "Center of rotation for an STL-defined zone",
            ), [0, 0, 0], unit="m"),
            "axis": _vec3((
                "STL ゾーンの回転軸（0 ベクトル不可）",
                "Rotation axis for an STL-defined zone (must be a nonzero vector)",
            ), [0, 0, 1]),
            "surfaceLevel": _p("integer", (
                "ゾーンの面の細分化レベル",
                "Refinement level on the zone surface",
            ), 0, minimum=0),
            "volumeLevel": _p("integer", (
                "ゾーンの内部の細分化レベル",
                "Refinement level inside the zone",
            ), 0, minimum=0),
            "omega": _p("number", (
                "角速度（MRFProperties・dynamicMeshDict に書く）",
                "Angular velocity written to MRFProperties or dynamicMeshDict",
            ), 0.0,
                        unit="rad/s"),
            "nonRotatingPatches": _p("array", (
                "ゾーン内でも回転させないパッチ",
                "Patches that stay stationary inside the zone",
            ), [],
                                     widget="solidList", items={"type": "string"}),
            "wallProximity": _p(["object", "null"], (
                "ゾーンの面のうち STL から distance 以内の部分だけを level まで細分化する（界面を狭い隙間に置くとき）",
                "Refine the zone surface to level only where it lies within distance of the STL. Use this "
                "for an interface in a narrow gap.",
            ), has_default=False,
                                advanced=True, required=["distance", "level"],
                                additionalProperties=False,
                                properties={
                                    "distance": _p("number", (
                                        "STL からの距離",
                                        "Distance from the STL",
                                    ), has_default=False,
                                                   exclusiveMinimum=0, unit="m"),
                                    "level": _p("integer", (
                                        "細分化レベル",
                                        "Refinement level",
                                    ), has_default=False,
                                                minimum=0),
                                    "bufferLayers": _p("integer", ("バッファセルの数", "Number of buffer cells"),
                                                       has_default=False, minimum=0)}),
            "ami": _p("boolean", (
                "true: 界面をスライディングメッシュ用の 2 つのパッチに分け、dynamicMeshDict を書く",
                "Set to true to split the interface into two sliding-mesh patches and write "
                "dynamicMeshDict.",
            ), False),
            "conforming": _p("boolean", (
                "false: 界面をメッシュに沿わせず、セル中心が中にあるセルを cellZone にする（MRF 用。ami と併用不可）",
                "Set to false to select the cellZone by cell centers without cutting the interface. For "
                "MRF only. Incompatible with ami.",
            ), True, advanced=True),
        },
    }
    add("rotatingZones", _p("array", (
        "回転ゾーン（MRF・スライディングメッシュ）のリスト。ゾーンどうしは重ならないこと",
        "List of rotating zones for MRF or sliding meshes. The zones must not overlap.",
    ), D["rotatingZones"], group="zones",
                            items=zone, doc="zones"))

    add("regions", _p("array", (
        "名前付き領域（固体・ヒーターなど）のリスト。メッシュは領域の境界に沿い、各領域と残り（defaultRegion）"
        "がセルゾーンになる（splitMeshRegions -cellZonesOnly で分割できる）。領域どうしは重ならないこと。"
        "MRF の rotatingZones は既定の領域（流体）の中に置ける（領域は regionZones に書き、"
        "splitMeshRegions -cellZonesFileOnly regionZones で分割）。v1.3.0 から",
        "List of named regions (solids, heaters). The mesh follows their surfaces; each region and the rest "
        "(defaultRegion) become cell zones, ready for splitMeshRegions -cellZonesOnly. The regions must not "
        "overlap. MRF rotatingZones may lie in the default region (a fluid): the regions then go to "
        "regionZones, split with splitMeshRegions -cellZonesFileOnly regionZones. Since v1.3.0",
    ), D["regions"], group="zones", doc="regions",
        items={"type": "object", "required": ["name"], "additionalProperties": False,
               "properties": {
                   "name": _p("string", ("領域名（セルゾーン名）。英字・数字・_・- で、英字か _ で始まる",
                                         "Region (cell zone) name: letters, digits, _ and -, starting with a "
                                         "letter or _"),
                              has_default=False, minLength=1, pattern=REGION_NAME),
                   "stl": _p("string", ("領域の閉じた STL", "Closed STL of the region"), has_default=False,
                             widget="stl", minLength=1),
                   "cylinder": _cylinder(("円筒の領域", "Cylindrical region")),
                   "box": _box(("直方体の領域（座標軸に沿う）", "Axis-aligned box region")),
                   "type": _p("string", (
                       "領域の種類（constant/regionProperties に書く）",
                       "Region type (written to constant/regionProperties)",
                   ), "solid", enum=["solid", "fluid"]),
                   "surfaceLevel": _p("integer", ("領域の表面の細分化レベル", "Refinement level at the region's "
                                                  "surface"), 0, minimum=0),
                   "volumeLevel": _p("integer", ("領域の内部の細分化レベル", "Refinement level inside the region"),
                                     0, minimum=0)}}))
    add("defaultRegion", _p("string", (
        "regions があるとき、どの領域にも入らないセルのセルゾーン名（流体）",
        "With regions: the cell zone name of the cells outside every region (a fluid)",
    ), D["defaultRegion"], group="zones", doc="regions", minLength=1, pattern=REGION_NAME))
    add("defaultRegionType", _p("string", (
        "regions があるとき、defaultRegion の種類（constant/regionProperties に書く。固体の母材に流路を通すなら solid）",
        "With regions: the type of defaultRegion in constant/regionProperties (solid for a solid body with "
        "channels in it)",
    ), D["defaultRegionType"], group="zones", doc="regions", enum=["fluid", "solid"]))
    add("writeRegionProperties", _p("boolean", (
        "regions があるとき constant/regionProperties を書く。cutmesh が書いたファイルは更新し、手で書いたファイルは残す",
        "With regions: write constant/regionProperties. A file cutmesh wrote is updated; one written by hand is "
        "kept.",
    ), D["writeRegionProperties"], group="zones", doc="regions", advanced=True))

    # ---- snapping and merging
    for key, desc, unit, adv, rng in (
            ("snapTolerance", (
                "節点を表面へ寄せる距離（セル辺長比）。スライバーセルを防ぐ。0.2〜0.45 の範囲で使う（範囲外では歪度 4 超の面が出やすい）",
                "Distance for snapping vertices to surfaces, as a fraction of the cell edge length. Helps "
                "prevent sliver cells. Use 0.2 to 0.45 (outside it, faces skewed over 4 are likely).",
            ), None, False,
             dict(minimum=0)),
            ("featureSnapTolerance", (
                "特徴線（STL の鋭角エッジ・円筒の縁）へ寄せる距離（セル辺長比）",
                "Distance for snapping to sharp STL edges and cylinder rims, as a fraction of the cell "
                "edge length",
            ),
             None, False, dict(minimum=0)),
            ("featureSnapMax", (
                "実験的: この距離まで特徴線へ寄せ、八分木セルが壊れる所だけ取り消す",
                "Experimental. Snap to feature edges within this distance and undo snaps that invalidate "
                "octree cells.",
            ),
             None, True, dict(minimum=0)),
            ("concaveSnapMax", (
                "凹の鋭角エッジで、固体側の節点をこの距離までエッジ上へ寄せる",
                "Distance for snapping vertices on the solid side to sharp concave edges",
            ), None, True,
             dict(minimum=0)),
            ("mergeRatio", (
                "元の六面体の体積比でこれ未満のカットセルを隣のセルに統合する",
                "Merge cut cells below this fraction of the original hexahedron volume into a neighboring "
                "cell.",
            ), None, False,
             dict(minimum=0, exclusiveMaximum=1)),
            ("mergeMaxNonOrtho", (
                "統合後の非直交角の上限",
                "Maximum non-orthogonality angle after merging",
            ), "deg", True,
             dict(exclusiveMinimum=0, maximum=90))):
        add(key, _p("number", desc, D[key], group="snap", advanced=adv, unit=unit, doc="md-snap",
                    **rng))
    add("hangingSnap", _p("string", (
        "表面へ届かないぶら下がり節点の扱い（free: 表面へ直接投影、constrained: 動かさない）",
        "Treatment of hanging vertices that do not reach the surface. free projects them directly onto "
        "it. constrained leaves them in place.",
    ), D["hangingSnap"], group="snap", advanced=True,
                          enum=["free", "constrained"], doc="md-snap"))
    add("featureCaps", _p(["string", "boolean", "null"], (
        "凸の鋭角部でカット面を特徴線に沿わせる（domain / zone / both / false）",
        "Align cut faces with sharp convex feature edges (domain / zone / both / false).",
    ), D["featureCaps"], group="snap",
                          advanced=True, enum=["domain", "zone", "both", True, False, None],
                          doc="md-snap"))
    add("exactFeatureCut", _p("boolean", (
        "凸の鋭角エッジの近くのセルを STL の平面で直接切る（featureCaps が domain か both のときだけ働く）",
        "Cut cells near sharp convex edges directly with STL planes. Works when featureCaps is domain or "
        "both.",
    ), D["exactFeatureCut"],
                              group="snap", advanced=True, doc="md-snap"))
    add("mergeWallFaces", _p("boolean", (
        "1 つのセルの、ほぼ同一平面の壁面の断片を 1 つの面にまとめる",
        "Combine nearly coplanar wall-face fragments of a cell into a single face.",
    ),
                             D["mergeWallFaces"], group="snap", advanced=True, doc="md-snap"))

    # ---- thin shapes
    for key, desc in (
            ("fillThinGaps", (
                "中に流体があるのに角の頂点がどれも流体にないセルを分割する回数。0 で無効（直交格子のみ）。"
                "v2.15.0 から既定は 0（接地部のくさびのような狭い隙間に小さなセルを作らない）",
                "Number of splits for cells with fluid inside but no corners in the fluid. Set to 0 to "
                "disable (Cartesian only). The default is 0 since v2.15.0 (no small cells in narrow gaps "
                "such as the wedge where a tyre meets the ground).",
            )),
            ("fillThinWalls", (
                "中に固体の薄い壁があるのに角の頂点がどれも固体にないセルを分割する回数（直交格子のみ）",
                "Number of splits for cells with a thin solid wall inside but no corners in the solid "
                "(Cartesian only)",
            )),
            ("thinCutCells", (
                "壁で切られて流体が少ししか残らず、隣に細かいセルがあるセルを分割する回数（直交格子のみ）",
                "Number of splits for cut cells with little remaining fluid and an adjacent finer cell "
                "(Cartesian only)",
            ))):
        add(key, _p("integer", desc, D[key], group="thin", advanced=True, minimum=0, doc="md-thin"))
    add("thinCutFraction", _p("number", (
        "thinCutCells の対象にする流体の割合",
        "Fluid fraction threshold for thinCutCells",
    ), D["thinCutFraction"],
                              group="thin", advanced=True, exclusiveMinimum=0, exclusiveMaximum=1,
                              doc="md-thin"))
    add("minRegionVolume", _p("number", (
        "流体の本体とつながっていない領域のうち、体積が全体のこの割合未満のものを削除する",
        "Remove disconnected fluid regions below this fraction of the total fluid volume.",
    ), D["minRegionVolume"], group="thin",
                              advanced=True, minimum=0, exclusiveMaximum=1, doc="md-thin"))

    # ---- checks and output
    add("checkLeaks", _p(["boolean", "string"], (
        "流体が固体の壁を越えてつながっていないかを検査する。\"error\" はリークがあれば"
        "メッシュを書いた後にエラー（終了コード 2）で止める（v2.1.0 から）。"
        "リークの線は CASE/cutmesh_leaks.vtk に書く",
        "Check whether fluid cells are connected across a solid wall. \"error\": stop with an error"
        " (exit code 2) after writing the mesh if there is a leak (since v2.1.0). The leak lines go to"
        " CASE/cutmesh_leaks.vtk.",
    ),
                         D["checkLeaks"], group="check", doc="md-check", enum=[True, False, "error"]))
    add("strictInput", _p("boolean", (
        "STL に開いた辺・非多様体の辺があるとき、警告ではなくエラーで止める",
        "Stop with an error if the STL has open or non-manifold edges.",
    ),
                          D["strictInput"], group="check", advanced=True, doc="md-check"))
    add("volumeCheckTolerance", _p("number", (
        "メッシュと STL の体積の差がこの割合を超えたら警告する",
        "Warn if the volume difference between the mesh and STL exceeds this fraction.",
    ),
                                   D["volumeCheckTolerance"], group="check", advanced=True,
                                   minimum=0, doc="md-check"))
    add("writeFormat", _p("string", ("polyMesh の形式", "polyMesh format"), D["writeFormat"], group="check",
                          enum=["binary", "ascii"], doc="format"))
    add("meshQuality", _p(["object", "null"], (
        "ケースの品質基準：maxNonOrtho（非直交角の上限）と maxSkewness（歪度の上限）。境界層とセルの統合に渡し、"
        "最後に違反した面を報告する。relaxed は境界層が層を薄くしても満たせないときに使う緩い基準、"
        "onViolation は違反したときの扱い（warn か error）。v1.4.0 から",
        "Quality criteria of the case: maxNonOrtho (non-orthogonality limit) and maxSkewness (skewness limit). "
        "They go to the boundary layers and the merging of cells, and the faces breaking them are reported at "
        "the end. relaxed: looser criteria the boundary layers use when thinning them is not enough. "
        "onViolation: warn or error. Since v1.4.0",
    ), D["meshQuality"], group="check", doc="md-check", additionalProperties=False,
        properties=dict(_criteria_props(), **{
            "relaxed": _p("object", (
                "境界層が層を薄くしても満たせないときに使う緩い基準",
                "Looser criteria the boundary layers use when thinning them is not enough",
            ), has_default=False, additionalProperties=False, properties=_criteria_props()),
            "onViolation": _p("string", (
                "違反したときの扱い（warn: 警告、error: 終了コード 2）",
                "What a breach does (warn: a warning; error: exit code 2)",
            ), has_default=False, enum=["warn", "error"])})))
    add("decompose", _p(["object", "null"], (
        "分割済みケースを書く：n 個の processor0..（processor パッチ、ゾーン、decomposePar と同じ対応表、"
        "system/decomposeParDict）。method は分割の方法（auto・rcb・hilbert）、balanceRegions は領域ごとに均等に分けるか。"
        "v1.5.0 から",
        "Write a decomposed case: n processor directories (processor patches, zones, the addressing decomposePar "
        "writes, system/decomposeParDict). method: how the cells are cut (auto, rcb, hilbert); balanceRegions: "
        "cut each region evenly. Since v1.5.0",
    ), D["decompose"], group="check", doc="decompose", additionalProperties=False,
        properties={
            "n": _num(("processor の数", "Number of processors"), typ="integer", minimum=1),
            "method": _p("string", ("分割の方法", "How the cells are cut"), has_default=False,
                         enum=["auto", "rcb", "hilbert"]),
            "balanceRegions": _p("boolean", ("領域ごとに均等に分ける", "Cut each region evenly"),
                                 has_default=False)}))
    add("writeMRFProperties", _p("boolean", (
        "回転ゾーンがあるとき constant/MRFProperties の雛形を書く",
        "Write a constant/MRFProperties template when rotating zones are present.",
    ),
                                 D["writeMRFProperties"], group="check", doc="md-check"))
    add("openfoam", _p("string", (
        "スライディングメッシュの書き方: com（openfoam.com / ESI）、org10・org11・org12（openfoam.org）",
        "Sliding-mesh dialect. Use com for openfoam.com / ESI or org10, org11, or org12 for openfoam.org.",
    ), D["openfoam"], group="check",
                       enum=["com", "org10", "org11", "org12"], doc="ami"))
    add("writeDynamicMeshDict", _p("boolean", (
        "ami のゾーンがあるとき constant/dynamicMeshDict を書く",
        "Write constant/dynamicMeshDict when an ami zone is present.",
    ),
                                   D["writeDynamicMeshDict"], group="check", advanced=True,
                                   doc="md-check"))
    add("amiExactRims", _p("boolean", (
        "ami のゾーンの界面を、ゾーンの縁にぴったり沿わせる",
        "Make the ami interface follow the zone rims exactly.",
    ),
                           D["amiExactRims"], group="check", advanced=True, doc="ami"))

    # ---- base mesh
    add("baseMesh", _p(["object", "null"], (
        "ベースメッシュ。省略時は直交格子。cylindrical で回転軸まわりの同心ブロック",
        "Base mesh. The default is Cartesian. Use cylindrical for concentric blocks around the rotation "
        "axis.",
    ), has_default=False, group="baseMesh", doc="cylbase",
                       additionalProperties=False, properties={
                           "type": _p("string", (
                               "cartesian（直交格子）または cylindrical（円筒）",
                               "cartesian for a Cartesian grid or cylindrical for a cylindrical grid",
                           ),
                                      "cartesian", enum=["cartesian", "cylindrical"]),
                           "origin": _vec3(("回転軸の原点", "Origin of the rotation axis"), [0, 0, 0], unit="m"),
                           "axis": _vec3(("回転軸の方向", "Direction of the rotation axis"), [0, 0, 1]),
                           "zRange": _p("array", (
                               "軸方向の範囲 [z0, z1]（origin からの距離。既定: STL の範囲 ± baseCellSize）",
                               "Axial range [z0, z1] measured from origin. Defaults to the STL extent ± baseCellSize.",
                           ), has_default=False,
                                        items={"type": "number"}, minItems=2, maxItems=2,
                                        unit="m", advanced=True),
                           "nz": _p("integer", (
                               "軸方向の分割数（nz か dz）",
                               "Number of axial divisions (use nz or dz)",
                           ), has_default=False,
                                    minimum=1),
                           "dz": _p("number", (
                               "軸方向の幅（既定: baseCellSize）",
                               "Axial cell width (defaults to baseCellSize)",
                           ), has_default=False,
                                    exclusiveMinimum=0, unit="m"),
                           "rOuter": _p("number", (
                               "最外ブロックの外半径（自動配置。既定: STL の半径 + 2/3 × cellSize）",
                               "Outer radius of the outermost block in the automatic layout. Defaults to the STL radius + 2/3 × cellSize.",
                           ), has_default=False,
                                        exclusiveMinimum=0, unit="m", advanced=True),
                           "cellSize": _p("number", (
                               "自動配置の目標寸法（既定: baseCellSize と dz の小さい方）",
                               "Target cell size for the automatic layout (defaults to the smaller of "
                               "baseCellSize and dz)",
                           ), has_default=False, exclusiveMinimum=0,
                                          unit="m", advanced=True),
                           "maxSizeRatio": _p("number", (
                               "ブロック境界をまたぐセル寸法の比の上限（1 より大きい値。セルは半分ずつになるため、1 以下は満たせない）",
                               "Maximum cell size ratio across block boundaries (greater than 1: cells halve in size, "
                               "so a ratio up to 1 cannot be met)",
                           ), 2.5,
                                              exclusiveMinimum=0, advanced=True),
                           "core": _p("object", (
                               "手動配置: 中心の正方形ブロック（blocks と一緒に書く）",
                               "Central square block for manual layout. Specify it together with blocks.",
                           ),
                                      has_default=False, advanced=True,
                                      required=["halfWidth", "n"],
                                      properties={
                                          "halfWidth": _p("number", ("半幅", "Half-width"), has_default=False,
                                                          exclusiveMinimum=0, unit="m"),
                                          "n": _p("integer", (
                                              "一辺の分割数",
                                              "Number of divisions along an edge",
                                          ), has_default=False,
                                                  minimum=1)}),
                           "blocks": _p("array", (
                               "手動配置: 外側へ並ぶ同心ブロック（core と一緒に書く）",
                               "Outward sequence of concentric blocks for manual layout. Specify it "
                               "together with core.",
                           ),
                                        has_default=False, advanced=True,
                                        items={"type": "object", "required": ["rOuter", "nr"],
                                               "properties": {
                                                   "rOuter": _num(("外半径", "Outer radius"),
                                                                  exclusiveMinimum=0, unit="m"),
                                                   "nr": _num(("半径方向の分割数", "Radial divisions"),
                                                              typ="integer", minimum=1),
                                                   "nTheta": _num(("周方向の分割数", "Divisions around"),
                                                                  typ="integer", minimum=4),
                                                   "radii": _p("array", (
                                                       "半径方向の節点の半径（カンマ区切り。nr の代わりに分割を指定）",
                                                       "Radii of the radial nodes (comma-separated; the divisions "
                                                       "instead of nr)",
                                                   ), has_default=False, items={"type": "number"},
                                                       widget="numList", unit="m")}}),
                       }))
    return G


def _layers(LD):
    """properties of addLayers; LD = layers.DEFAULTS"""
    def p(key, typ, desc, adv=False, **kw):
        return key, _p(typ, desc, LD[key], advanced=adv, **kw)

    return dict([
        p("patches", ["array", "null"], (
            "層を付けるパッチ名のリスト（null: type が wall の全パッチ）",
            "List of patches to receive layers. null selects all patches of type wall.",
        ),
          widget="solidList", items={"type": "string"}),
        p("nLayers", "integer", ("層の数", "Number of layers"), minimum=1),
        p("expansionRatio", "number", (
            "壁から内側への層厚の比",
            "Ratio of successive layer thicknesses away from the wall",
        ), exclusiveMinimum=0),
        p("finalLayerThickness", "number", (
            "最も内側の層の厚さ（relativeSizes なら局所セル寸法比）",
            "Thickness of the innermost layer, expressed as a fraction of the local cell size if "
            "relativeSizes is enabled",
        ),
          exclusiveMinimum=0),
        p("firstLayerThickness", ["number", "null"], (
            "壁に接する層の厚さ（finalLayerThickness の代わりに与える。両方は不可。relativeSizes なら局所セル寸法比）",
            "Thickness of the layer at the wall, given instead of finalLayerThickness (not both); a fraction of "
            "the local cell size if relativeSizes is enabled",
        ),
          exclusiveMinimum=0),
        p("yPlus", ["object", "null"], (
            "目標の y⁺ から壁に接する層の厚さを決める {target, velocity, length, nu}（目標の y⁺、流速 [m/s]、代表長さ [m]、"
            "動粘度 [m²/s]）。平板の乱流境界層の摩擦係数 Cf = (2 log10 Re − 0.65)^−2.3 から u_τ を求め、壁に接するセルの"
            "中心が y⁺ になる厚さ（m。relativeSizes によらない）にする。finalLayerThickness・firstLayerThickness とは"
            "併用できない（v2.2.0 から）",
            "The layer at the wall from a target y+: {target, velocity, length, nu} (the y+, the velocity [m/s], a "
            "characteristic length [m], the kinematic viscosity [m²/s]). u_tau comes from the skin friction of a "
            "turbulent flat plate, Cf = (2 log10 Re - 0.65)^-2.3, and the layer is as thick (in metres, whatever "
            "relativeSizes is) as puts the centre of the cell at the wall at that y+. Not with finalLayerThickness or "
            "firstLayerThickness (since v2.2.0)",
        ), additionalProperties=False, required=list(("target", "velocity", "length", "nu")),
          properties=_yplus_props()),
        p("patchLayers", "object", (
            "パッチごとの層数・成長率・厚さ（パッチ名 → 上書きする値）。挙げたパッチにも層が付く。yPlus は addLayers の"
            " yPlus の値を一部だけ上書きできる",
            "Number of layers, expansion ratio and thickness per patch (patch name -> the values to override). "
            "The patches listed get layers too. A yPlus may override some of the values of addLayers' yPlus.",
        ),
          widget="patchSettings", additionalProperties={
              "type": "object", "additionalProperties": False,
              "properties": {
                  "nLayers": _num(("層の数", "Number of layers"), typ="integer", minimum=1),
                  "expansionRatio": _num(("成長率", "Expansion ratio"), exclusiveMinimum=0),
                  "finalLayerThickness": _num(("最も外側の層の厚さ", "Thickness of the outermost layer"),
                                              exclusiveMinimum=0),
                  "firstLayerThickness": _num(("壁に接する層の厚さ", "Thickness of the layer at the wall"),
                                              exclusiveMinimum=0),
                  "yPlus": _p("object", (
                      "addLayers の yPlus のうち、このパッチで変える値",
                      "The values of addLayers' yPlus to change on this patch",
                  ), has_default=False, additionalProperties=False, properties=_yplus_props())}}),
        p("relativeSizes", "boolean", (
            "厚さを局所セル寸法に対する比で与える",
            "Specify thickness as a fraction of the local cell size.",
        )),
        p("minThickness", "number", (
            "総厚がこれ未満の所は層を付けない（relativeSizes なら局所セル寸法比。relativeSizes が false でも、省いたときは局所セル寸法の 0.05 倍）",
            "Omit layers where their total thickness would fall below this value (relative to the local cell size "
            "when relativeSizes is enabled; when it is disabled and this is left out, 0.05 x the local cell size).",
        ), minimum=0),
        p("maxNonOrtho", "number", (
            "非直交角がこれを超えるセルは不正とみなし、そこで層を薄くする",
            "Treat cells above this non-orthogonality angle as invalid and reduce layer thickness there.",
        ),
          unit="deg", exclusiveMinimum=0, maximum=90),
        p("relaxed", ["object", "null"], (
            "層を nIter 回薄くしても基準を満たせないとき、層をつぶす前に使う緩い基準 {maxNonOrtho, maxSkewness}（v1.4.0 から）",
            "Looser criteria {maxNonOrtho, maxSkewness} used after the nIter halvings, before layers are collapsed "
            "(since v1.4.0)",
        ), additionalProperties=False, properties=_criteria_props()),
        p("maxSkewness", ["number", "null"], (
            "歪度がこれを超える面のセルは不正とみなす（null で無効）",
            "Treat cells adjacent to faces above this skewness limit as invalid. null disables the check.",
        ),
          exclusiveMinimum=0),
        p("maxGapFraction", "number", (
            "総厚を、向かい合う壁までの距離のこの割合以下に抑える（0 で無効）",
            "Limit total thickness to this fraction of the distance to the opposing wall. Set to 0 to "
            "disable.",
        ),
          minimum=0),
        p("maxThicknessSlope", "number", (
            "壁に沿った総厚の変化の上限（層の端を徐々に細らせる）",
            "Maximum change in total thickness along the wall, so layers taper gradually at their ends",
        ),
          minimum=0),
        p("minEndThickness", "number", (
            "層の面で押し出す点がその 1 点だけになり、厚さが目標のこの割合未満まで削られた点には層を付けない"
            "（尖った薄い層のセルが外側の大きなセルと接するのを避ける。0 で無効。v2.14.0 から）",
            "Omit layers at a point that is the only extruded point of a layer face, where its thickness was "
            "cut below this fraction of its target (it would make thin spike cells beside the large cell "
            "outside the layers). Set to 0 to disable. Since v2.14.0.",
        ),
          minimum=0, maximum=1),
        p("minVolumeRatio", "number", (
            "一番外の層のセルと、その外側のセルの体積比がこれ未満になる所では、目標より薄くした層を付けない"
            "（狭い隙間や不正なセルのまわりで削った薄い層が、ずっと大きなセルと接するのを避ける。目標どおりの厚さの層は"
            "残す。0 で無効。v2.14.0 から）",
            "Omit the layers that were made thinner than their target where the outermost layer cell has "
            "less than this fraction of the volume of the cell outside it (thin layers cut in narrow gaps or "
            "at bad cells beside a much larger cell). Layers at their target thickness stay. Set to 0 to "
            "disable. Since v2.14.0.",
        ),
          minimum=0, maximum=1),
        p("minNormalCos", "number", (
            "節点法線と面法線の cos がこれ未満（鋭い凸エッジ）の所は層を付けない",
            "Omit layers where the cosine between vertex and face normals is below this threshold, at "
            "sharp convex edges.",
        ),
          True),
        p("wallNonOrthMargin", ["number", "null"], (
            "元の壁面に、境界面としての角度 + この値まで許す",
            "Allow the original wall face up to its boundary-face angle plus this margin.",
        ),
          True, unit="deg"),
        p("cornerStretch", "boolean", (
            "角の節点を T/cos 動かし、角でも層厚 T を保つ",
            "Move corner vertices by T/cos to maintain layer thickness T at corners.",
        ), True),
        p("mergeWallPoints", "number", (
            "壁上でこの値 × 周りの辺長より近い節点どうしを 1 点にまとめる（0 で無効）",
            "Merge wall vertices closer than this value times the local edge length. Set to 0 to disable.",
        ), True, minimum=0),
        p("concaveSlide", ["number", "null"], (
            "凹の角で、もう一方の壁の層に食い込む節点を自分の壁に沿って滑らせる（null で無効）",
            "At concave corners, slide vertices that would intersect the other wall's layers along their "
            "own wall. null disables this.",
        ), True),
        p("nRings", "integer", (
            "内部節点を押し込む範囲（壁からの辺数）",
            "Number of edges from the wall over which interior vertices are displaced",
        ), True, minimum=0),
        p("nSmooth", "integer", (
            "内部の変位のラプラス平滑化の回数",
            "Number of Laplacian smoothing iterations for interior displacements",
        ), True, minimum=0),
        p("nIter", "integer", (
            "不正セルの所の厚さを半減する反復回数",
            "Number of iterations that halve layer thickness at invalid cells",
        ), True, minimum=0),
        p("nCollapseIter", "integer", (
            "その後に層を止める反復回数",
            "Number of subsequent iterations that suppress layers",
        ), True, minimum=0),
    ])


def _localize_descriptions(schema, locale):
    if "description" in schema:
        schema["description"] = schema["description"][locale]
    for keyword in ("properties", "patternProperties"):
        for child in schema.get(keyword, {}).values():
            _localize_descriptions(child, locale)
    if "items" in schema:
        _localize_descriptions(schema["items"], locale)
    if isinstance(schema.get("additionalProperties"), dict):     # patch name -> settings
        _localize_descriptions(schema["additionalProperties"], locale)


def _fill_units(p, key=None, unit=None):
    """x-unit of the numbers that have none yet (nor what they are part of): the thicknesses of the
    layers depend on relativeSizes, the others are counts, levels and ratios"""
    unit = p.get("x-unit", unit)
    types = p.get("type")
    if unit is None and {"number", "integer"} & set(types if isinstance(types, list) else [types]):
        p["x-unit"] = _THICKNESS_UNIT if key in _THICKNESSES else "1"
    elif unit is None and types == "array" and (p.get("items") or {}).get("type") == "number":
        p["x-unit"] = unit = "1"                 # (a direction: beside its description)
    for k, v in (p.get("properties") or {}).items():
        _fill_units(v, k, unit)
    subs = [p.get("items"), p.get("additionalProperties")] + p.get("prefixItems", [])
    for k in ("anyOf", "oneOf"):
        subs += p.get(k, [])
    for v in subs:
        if isinstance(v, dict):
            _fill_units(v, None, unit)


_THICKNESSES = ("finalLayerThickness", "firstLayerThickness", "minThickness")
_THICKNESS_UNIT = "1 (relativeSizes) / m"


def meshdict_schema(language="ja"):
    from .mesher import DEFAULTS
    from .layers import DEFAULTS as LD

    locale = ("ja", "en").index(language)
    props = _top(DEFAULTS)
    props["addLayers"] = _p(["object", "null"], (
        "境界層（壁パッチにプリズム層を追加）。{} で既定値、null で付けない",
        "Add prismatic boundary layers to wall patches. Use {} for defaults or null to omit layers.",
    ),
                            has_default=False, group="layers", doc="layers",
                            additionalProperties=False, properties=_layers(LD))
    order = [g for g, _, _ in GROUPS]
    keys = sorted(props, key=lambda k: order.index(props[k]["x-group"]))   # stable within a group
    schema = {
        "$schema": "https://json-schema.org/draft/2020-12/schema",
        "$id": SCHEMA_ID if language == "ja" else SCHEMA_ID_EN,
        "title": "cutmesh meshDict",
        "description": (
            "cutmesh の設定ファイル meshDict.json。_ または // で始まるキーはコメント。",
            "cutmesh configuration file (meshDict.json). Keys starting with _ or // are treated as "
            "comments.",
        ),
        "type": "object",
        "required": ["baseCellSize"],
        "properties": {k: props[k] for k in keys},
        "patternProperties": {"^(_|//)": {"description": ("コメント（無視される）", "Comment (ignored)")}},
        "additionalProperties": False,
        "x-groups": [{"key": g, "title": t[locale], "doc": a} for g, t, a in GROUPS],
        "x-patchTypes": PATCH_TYPES,
    }
    _localize_descriptions(schema, locale)
    _fill_units(schema)
    return schema


def schema_json(indent=1, *, language="ja"):
    return json.dumps(meshdict_schema(language), ensure_ascii=False, indent=indent) + "\n"


if __name__ == "__main__":
    sys.stdout.write(schema_json())
