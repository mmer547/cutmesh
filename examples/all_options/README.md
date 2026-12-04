# All options (meshDict template)

A meshDict with **every key** written out, as a template to edit: `meshDict.json` (comments in
Japanese) and `meshDict.en.json` (comments in English), for `model.stl`, a square duct
1.0 x 0.2 x 0.2 m with the solids `inlet`, `outlet` and `walls`.

```bash
cd examples/all_options
cutmesh validate meshDict.en.json     # check the input without meshing
cutmesh meshDict.en.json              # mesh: case/constant/polyMesh (about 18,000 cells)
```

- Every value is the default, except a few set for this duct: `domain`, `baseCellSize`,
  `case`, `patchTypes`, `surfaceRefinement`. To use your own geometry, change `domain` (the STL),
  `baseCellSize` and the solid names in `patchTypes` and `surfaceRefinement`.
- Each key comes after a `"//key"` comment with its description (from the meshDict schema). Keys
  that start with `//` are comments. Remove them if you like.
- Features that are off by default (`null`, `[]` or `{}`), such as `addLayers`, `rotatingZones`,
  `regions`, `refinementRegions`, `meshQuality`, `decompose`, `baseMesh` and `externalFlow`, have a complete
  example with every sub-key under `"//key (example)"`. To turn a feature on, copy that value into the key
  and adjust the coordinates, names and levels. The examples name STL files that are not
  here (`body.stl`, `rotor2.stl`, `block.stl`), so replace them with yours.
  Give either `domain` or `externalFlow`, not both. Sliding meshes (`"ami": true`) cannot be
  used with `regions`.
- A key you leave out takes its default, so you can also delete the lines you do not need.

`make_meshdict.py` writes the three files from the meshDict schema (`cutmesh schema`).
A test checks that they are up to date and that they contain every key.

## 日本語

meshDict の**全項目**を書いたひな形です。`meshDict.json` はコメントが日本語、`meshDict.en.json` は英語です。
`model.stl` は 1.0 × 0.2 × 0.2 m の角ダクトで、solid は `inlet`・`outlet`・`walls` です。

- 値は既定値です。ただし、このダクトに合わせた `domain`・`baseCellSize`・`case`・`patchTypes`・`surfaceRefinement` は除きます。
  自分の形状で使うには、`domain`（STL）、`baseCellSize`、`patchTypes` と `surfaceRefinement` の solid 名を書き換えます。
- 各キーの前に、説明のコメント `"//キー"` があります。`//` で始まるキーはコメントなので、消してもかまいません。
- 既定で使わない機能（`null`・`[]`・`{}`）には、全部の項目を書いた例 `"//キー (例)"` があります。対象は `addLayers`・
  `rotatingZones`・`regions`・`refinementRegions`・`meshQuality`・`decompose`・`baseMesh`・`externalFlow` などです。
  - 使うときは、例の値をキーに写し、座標・名前・レベルを直します。
  - 例に出てくる STL（`body.stl`・`rotor2.stl`・`block.stl`）はここにないので、自分のファイルに置き換えてください。
  - `domain` と `externalFlow` はどちらか一方です。スライディングメッシュ（`"ami": true`）は `regions` と一緒に使えません。
- 書かないキーは既定値になるので、使わない行は消してもかまいません。
- `cutmesh validate meshDict.json` で、メッシュを作らずに検査できます。
