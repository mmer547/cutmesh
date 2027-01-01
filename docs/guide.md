# cutmesh 詳細ガイド

**日本語** | [English](en/guide.md)

[README](../README.md) から分けた詳しい説明です。使い方の要点と meshDict の全キーは
[マニュアル](https://mmer547.github.io/cutmesh/manual.html)にもあります。

## 例題のファイル

`examples/stirred_tank` の meshDict（実行の手順は [README](../README.md#例題攪拌槽)）。

| ファイル | 内容 |
|---|---|
| `meshDict.json` | 直交格子ベース、寸法指定の回転ゾーン |
| `meshDict_coarseRotor.json` | 回転ゾーン内部を粗くした例 |
| `meshDict_stlRotor.json` | 回転ゾーンを STL で指定 |
| `meshDict_ami.json` | スライディングメッシュ（AMI）: 界面を `cyclicAMI` パッチの対にし、`dynamicMeshDict` を書く |
| `meshDict_cylindrical.json` | 円筒ベースメッシュ |
| `meshDict_layers.json` | 境界層（3層、全壁） |
| `meshDict_stator_1mm.json` | ローター・ステーター: 翼の外側 1 mm に固定リング（`python make_geometry.py --stator 1` で `tank_stator_1mm.stl` を生成）、回転ゾーンの界面は隙間の中央。約 60 万セル・約 10 秒 |
| `meshDict_stator.json` | 同、隙間 0.5 mm（`--stator 0.5`）。最小セル 0.195 mm が界面の全周に並ぶので約 200 万セル（約 30 秒、メモリ約 3.5 GB） |

## meshDict.json

| キー | 意味 | 既定値 |
|---|---|---|
| `domain` | 流体領域のSTL（閉曲面。穴があれば `insidePoint` を与える。複数solid可。solid名がパッチ名。OBJ・VTK・gzip も読む。v2.3.0 から）。境界面ごとのファイルのリストでもよい（`["inlet.stl", "outlet.stl", "walls.stl"]`。solid が 1 つのファイルはファイル名がパッチ名。v2.13.0 から） | `domain` か `externalFlow` が必須 |
| `externalFlow` | 外部流れの領域 `{"box": {"min", "max"}, "bodies": [STL], "names": {"xmin": "inlet", ...}, "seed": [x, y, z]}`：箱から物体を除いた領域をブール演算（manifold3d）で作る（`"method": "fill"` では物体の三角形をそのまま使い `seed` から塗る。穴のある物体も可。既定の `auto` は閉じた物体と manifold3d があればブール演算。v2.4.0 から）。箱の面は `xmin`〜`zmax`（`names` で改名、型は patch）、物体の solid は壁。`seed` を含む流体の領域だけを残す。v1.2.0 から | なし |
| `insidePoint` | `domain` の STL が閉じていない（穴や面の間の隙間がある）ときの流体の中の点 [m]。この点から STL を越えずに流体を塗って内外を決める。各 solid の `surfaceRefinement` のレベルのセルの約 1.5 倍より小さい穴は閉じたものとして扱い、大きい穴からは塗りが外へ出て、エラー `insidePoint.leak`（終了コード 1、穴の近くの点 `at` と経路のファイル `CASE/cutmesh_hole_path.vtk`）で止まる。その穴を STL で閉じるか、その solid のレベルを下げる。閉じた STL では、なしのときと同じメッシュ。`externalFlow` とは併用しない。詳しくはマニュアル。v2.4.0 から | なし（STL は閉じているものとして光線の交差の偶奇で内外を決める） |
| `baseCellSize` | レベル0セルの辺長 [m] | 必須 |
| `surfaceRefinement` | solid名→細分化レベル。`default` で既定値 | `{}` |
| `featureLevel` | 特徴線近傍の細分化レベル（`null`=表面最大レベル） | `null` |
| `featureRefinement` | 特徴線ごとの細分化レベル。`"solid 名"` はその solid の中の鋭い稜線、`"solidA/solidB"` は 2 つの solid の境目の線、`default` は残り（省くと `featureLevel`）。v1.4.0 から | `{}` |
| `gapRefinement` | `{"thickness": t, "level": L}`: 流体の厚みが `t` 未満の所（スロットの鋭い先端、狭い流路）の壁を `L` まで細分化。セルより薄い部分が切り落とされるのを抑える。まず `2t` の間隔で全部の壁を下見し（`3t` 未満の隙間を数える）、見つかった三角形とその隣だけをレベル `L` の間隔で調べる | なし |
| `autoGapRefinement` | `{"cellsAcross": n, "maxLevel": L}`（`true` で既定値）: STL の各所で流体側の隙間の幅 w を測り（壁から法線方向に向かいの壁まで）、隙間に `n` 個のセルが入るレベル（`baseCellSize / 2^level ≤ w / n`、上限 `L`）まで壁を細分化する。溝・スリット・狭い隙間が閉じたりつぶれたりするのを、厚さを指定せずに防ぐ。その面の表面レベルですでに `n` 個入る所は対象外。上限でも足りない所の数をログに出す。各壁をまずその壁のセル寸法の半分の間隔で調べ、狭い隙間がある三角形だけを最も細かい間隔で測り直す。`[{"patches": [...], "cellsAcross": n, "maxLevel": L}, ...]` のリストなら、項目ごとにそのパッチの壁だけ（隙間は向かいのどの壁までも測る。`patches` を省くと全パッチ。v2.6.0 から） | なし（`n` = 3、`L` = 表面レベルの最大 + 2）|
| `featureAngle` | 特徴線抽出の角度 [deg] | 30 |
| `bufferLayers` | レベル遷移ごとのバッファセル数 | 2 |
| `snapTolerance` | 節点スナップ距離（セル辺長比）。スライバー防止 | 0.3 |
| `featureSnapTolerance` | 特徴線（STLの鋭角エッジ・円筒の縁）への節点スナップ距離（セル辺長比） | 0.5 |
| `featureSnapMax` | 実験的: この距離まで特徴線へスナップし、八分木セルが壊れる所だけ取り消す。現状は一部のカットセルが反転するため既定では無効（= `featureSnapTolerance`） | 0.5 |
| `concaveSnapMax` | 凹の鋭角エッジ（固体が流体側へ突き出した角）には、固体側にある節点をこの距離（セル辺長比）までエッジ上へ寄せる。隣のセルが壊れる・面の角が潰れる所は取り消す。`featureSnapMax` 以下で無効 | 0.75 |
| `mergeRatio` | 元hex体積比でこれ未満のカットセルを隣接セルに統合 | 0.25 |
| `mergeMaxNonOrtho` | 統合後の非直交角の上限 [deg]。満たす相手が無ければ統合しない | 65 |
| `mergeWallFaces` | 1つのセルの壁面が、辺を共有するほぼ同一平面の断片に分かれている所を1つの面にまとめる（下記「アルゴリズム」6） | true |
| `hangingSnap` | 辺/面に沿って表面へ届かないぶら下がり節点の扱い（`"free"`=表面へ直接投影、`"constrained"`=動かさず φ=0 とみなす） | `"free"` |
| `fillThinGaps` | セルの中に流体があるのに角の頂点がどれも流体にない（格子の面の間を通る薄い隙間）セルを、最大レベルを1段超えて分割する回数。0 で無効（v2.15.0 から既定）。直交格子のベースのみ | 0 |
| `fillThinWalls` | 中に固体の薄い壁（セルを貫く線上で、表と裏の面がセル内にある）があるのに、角の頂点がどれも固体にないセルを分割する回数（1回ごとに最大レベルを1段超える）。壁が消えて両側の流体がつながる（バイパス）のを防ぐ。n 回で守れるのは、厚さが最小セルの 1/2ⁿ より厚い壁が目安（1 回なら最小セルの半分）。それより薄い壁は消えることがある。最小セルの 1/2ⁿ の 1/4 より薄い壁のためには分割しない（分割しても残らず、小さなセルが増えるだけなので）。回数を使い切ってリークが残ると `checkLeaks` の警告でこの値を増やすよう知らせる。0 で無効。直交格子のベースのみ | 3 |
| `thinCutCells` | 壁で切られて流体が `thinCutFraction` 未満しか残らず、隣に細かいセルがあるセル（レベル遷移が壁にかかる所）を分割する回数。セル中心が壁に寄って細かいセルとの間の面の非直交性が大きくなるのを防ぎ、遷移を壁から離す。0 で無効。直交格子のベースのみ | 2 |
| `thinCutFraction` | `thinCutCells` の対象とする流体の割合（八分木セルの体積比、角の符号付き距離の補間で見積もる） | 0.35 |
| `checkLeaks` | 生成したメッシュで、流体が固体の壁を越えてつながっていないかを検査し、見つかれば警告と場所をログに出し、つながりの線（セル中心から面の中心へ、壁を越える線分）を `CASE/cutmesh_leaks.vtk` に書く（cutmesh の書いたものでない同名のファイルは残し、`cutmesh_leaks_1.vtk` などに書く。v2.1.0 から）。`"error"` にすると、つながりがあればメッシュを書いた後にエラー（終了コード 2）で止める（v2.1.0 から） | true |
| `strictInput` | STL に開いた辺・非多様体の辺があるとき、警告ではなくエラーで止める（下記「入力 STL の修正と検査」） | false |
| `volumeCheckTolerance` | 完成したメッシュの体積と STL の符号付き体積の差がこの割合を超えたら警告する | 0.05 |
| `minRegionVolume` | 流体の本体とつながっていない領域（鋭角の溝の先端がセルより細くなって切り離された断片など）のうち、体積が全体のこの割合未満のものを削除する。それ以上の領域は削除せず、警告を出す。削除した領域ごとにセル数・体積・中心・範囲をログに出す（本体と別の流路を残すなら 0） | 1e-3 |
| `refinementRegions` | 体積細分化領域 `[{"cylinder": {...}, "level": n}]` または `[{"box": {"min": [x, y, z], "max": [x, y, z]}, "level": n}]`（座標軸に沿う直方体、v1.1.0 から。両方を書くと両方） | `[]` |
| `distanceRefinement` | パッチからの距離帯別の細分化 `[{"patches": ["car"], "levels": [[0.05, 5], [0.2, 4]]}]`（各距離以内をそのレベルまで。v1.2.0 から） | `[]` |
| `curvatureRefinement` | 曲率による細分化 `[{"patches": ["ball"], "angle": 10, "maxLevel": 5}]`（1 セルで面の向きが angle 度より大きく変わらないレベルまで。特徴線は対象外。v2.4.0 から） | `[]` |
| `featureCaps` | 凸の鋭角部でカット面を特徴線に沿わせる（`"domain"`/`"zone"`/`"both"`/`false`。`"zone"` は回転ゾーンだけ、`"both"` は両方） | `"domain"` |
| `exactFeatureCut` | 凸の鋭角エッジの近くのセルを、STL の平面で直接切る（下記「アルゴリズム」4）。格子に沿わないエッジがギザギザにならない。`featureCaps` が `"domain"`/`"both"` のときだけ働く | true |
| `patchTypes` | パッチ名→タイプ（`wall`,`patch`,…） | 全て `wall` |
| `patchNames` | solid 名→パッチ名。名前を変え、同じ名前にした solid は 1 つのパッチにまとめる。ほかのキーは変えた後の名前で書く。`externalFlow` の箱の面にも使える。v2.3.0 から | `{}` |
| `patchGroups` | パッチ名→グループ名のリスト。`boundary` の `inGroups` に書く（`wall` タイプのパッチは `wall` グループにも入る）。v2.3.0 から | `{}` |
| `keepEmptyPatches` | 面のないパッチも書く。`false` なら書かない（snappyHexMesh と同じ）。v2.3.0 から | true |
| `rotatingZones` | 回転ゾーンのリスト（下記「回転ゾーン」）。省略時はゾーンなし | `[]` |
| `regions` | 名前付き領域（固体・ヒーター）`[{"name", "stl" / "cylinder" / "box", "type": "solid" / "fluid", "surfaceLevel", "volumeLevel"}]`。メッシュは境界面に沿い、各領域と残り（`defaultRegion`）がセルゾーン、界面が `名前_interface` のフェイスゾーン、`constant/regionProperties` も書く（`splitMeshRegions -cellZonesOnly` で分割）。MRF の `rotatingZones` は既定の領域（流体）の中に置ける（領域は `constant/polyMesh/regionZones` に書き、`splitMeshRegions -cellZonesFileOnly regionZones` で分割。回転域は分割後も流体のセルゾーン。v1.5.1 から）。AMI とは併用不可。v1.3.0 から | `[]` |
| `defaultRegion` | `regions` があるとき、どの領域にも入らないセルのセルゾーン名（流体） | `fluid` |
| `defaultRegionType` | `defaultRegion` の種類（`regionProperties` に書く。固体の母材に流路を通すなら `solid`。v1.3.1 から） | `fluid` |
| `writeRegionProperties` | `regions` があるとき `constant/regionProperties` を書く。cutmesh が書いたファイルだけを更新し、手で書いたファイルは残す（v1.3.1 から） | `true` |
| `writeMRFProperties` | 回転ゾーンがあるとき `constant/MRFProperties` の雛形を書く | true |
| `writeFormat` | polyMesh の書き出し形式: `"binary"` または `"ascii"`（下記「書き出し形式」） | `"binary"` |
| `decompose` | 分割済みケース `processor0`〜 も書く `{"n": 4, "method": "auto", "balanceRegions": true}`（下記「分割済みケース」）。v1.5.0 から | なし |
| `openfoam` | スライディングメッシュ（`"ami": true` のゾーン）の書き方: `"com"`（openfoam.com / ESI）、`"org10"`・`"org11"`・`"org12"`（openfoam.org）（下記「スライディングメッシュ」） | `"com"` |
| `writeDynamicMeshDict` | `"ami": true` のゾーンがあるとき `constant/dynamicMeshDict`（回転の設定）を書く | true |
| `amiExactRims` | `"ami": true` のゾーンの界面を、ゾーンの縁（円筒の上下の縁）にぴったり沿わせる（縁の外側のセルを 2 つに切る。下記「スライディングメッシュ」） | true |
| `case` | 出力先ケースディレクトリ | `.` |
| `padding` | STL の外接箱の周りに足すベースセルの数 | 1 |
| `addLayers` | 境界層の設定（下記「境界層」）。省略時は層なし | なし |
| `meshQuality` | ケースの品質基準 `{"maxNonOrtho": 65, "maxSkewness": 4, "relaxed": {"maxNonOrtho": 75, "maxSkewness": 6}, "onViolation": "warn"}`。自分の値を書いていない段階（統合の `mergeMaxNonOrtho`、境界層の `maxNonOrtho`・`maxSkewness`・`relaxed`）がこの値を使う。最後に基準を超える面の数・緩和基準も超える数・悪い順の 3 面の値と位置をログに出す。`onViolation` が `"error"` なら、緩和基準（無ければ基準）を超える面があるとメッシュを書いたあとエラーで止める（v2.0.0 から終了コード 2、1.x では 1）。v1.4.0 から | なし |
| `baseMesh` | ベースメッシュ（下記「円筒ベースメッシュ」）。省略時は直交格子 | 直交格子 |

## 回転ゾーン（`rotatingZones`、任意）

MRF やスライディングメッシュ（AMI）用の回転領域を円筒で指定します。円筒は八分木のカットで切断されるので、
円筒面そのものがメッシュの内部面になります（生成後にセル中心でゾーンを選ぶ方式ではありません）。

```json
{ "name": "rotor",
  "cylinder": { "point1": [0,0,0.06], "point2": [0,0,0.14], "radius": 0.07 },
  "surfaceLevel": 2, "volumeLevel": 2, "omega": 31.416, "nonRotatingPatches": [] }
```

- 出力: `cellZones`（回転領域）、`faceZones`（`<name>_interface`：円筒界面、向き付き）、
  `constant/MRFProperties` の雛形（`"writeMRFProperties": false` で書かない）
- 界面は粗いセルでも厳密に円筒面上にあるので、**界面のために細分化する必要がない**
  （snappyHexMesh で界面の faceZone を綺麗に取るための細分化に比べ、セル数を抑えられる）

STLで与える場合は `"cylinder"` の代わりに `"stl": "rotor.stl", "origin": [...], "axis": [...]`
（`examples/stirred_tank/meshDict_stlRotor.json`）。複数ゾーン可（重ならないこと）。

`"wallProximity": { "distance": 0.001, "level": 4 }`（任意）: ゾーン面のうちSTLから `distance` 以内の
部分だけを `level` まで細分化します。界面が壁から1セル未満しか離れていない（ローター外周すれすれに
MRF円筒を置く）場合、隙間より細かいセルが必要ですが、`surfaceLevel` を上げるとゾーン面全体が細かく
なってセル数が大きく増えます。`wallProximity` なら必要な所だけで済みます。
`"bufferLayers": 1` を加えると、この細分化の遷移層だけを薄くしてさらにセル数を減らせます。

`"ami": true`（任意）: 界面をスライディングメッシュ用の 2 つのパッチに分ける（下記「スライディングメッシュ」）。

`"conforming": false`（任意）: 界面をメッシュに沿わせず、セル中心が円筒内にあるセルを cellZone にします
（snappyHexMesh の MRF と同じ考え方。MRF は cellZone だけを使う）。界面が狭い隙間の中にあって円筒に沿った
界面を作れない場合に使います。AMI（スライディングメッシュ）には使えません。この界面は境界層の拘束面に
しません（層の追加後に cellZone から faceZone を作り直します）。

## スライディングメッシュ（AMI、`cutmesh/ami.py`）

回転ゾーンに `"ami": true` を付けると、界面の内部面（faceZone `<name>_interface`）を、回転側のセルが持つ面と
静止側のセルが持つ面の 2 つのパッチに分け、界面の点を回転側だけ複製して切り離します（OpenFOAM の
`createBaffles` と `mergeOrSplitBaffles -split` / `splitBaffles` をまとめて行うのと同じ）。境界層を付ける場合は
層を付けた後に分けます。あわせて `constant/dynamicMeshDict`（cellZone の剛体回転）を書き、このゾーンは
`MRFProperties` には書きません。書き方は OpenFOAM の配布元で違うので `openfoam` で選びます。

| `openfoam` | パッチ（回転側 / 静止側） | dynamicMeshDict | OpenFOAM での手順 |
|---|---|---|---|
| `"com"`（既定） | `<name>_AMI1` / `<name>_AMI2`、型 `cyclicAMI`（`neighbourPatch`、`transform noOrdering`） | `dynamicMotionSolverFvMesh` + `solidBody` | そのまま使える |
| `"org10"`・`"org11"`・`"org12"` | `<name>_nonCouple1` / `<name>_nonCouple2`、型 `patch` | `mover { type motionSolver; ... }` | `createNonConformalCouples -overwrite <name>_nonCouple1 <name>_nonCouple2` でつなぐ（ログにも出る） |

- 書き方は各配布元のチュートリアル（openfoam.com: `interFoam/RAS/mixerVesselAMI`、openfoam.org 10〜12:
  `mixerVessel2D`）に合わせている。`examples/stirred_tank/meshDict_ami.json`（約 10 万セル、層流で 90° 回転）で、
  openfoam.com v2606 の `pimpleFoam` と OpenFOAM-13 の `foamRun`（`"org12"` の書き方のまま）は最後まで回ることを確かめた。
  OpenFOAM-12 では、このメッシュでも縁のない円筒ゾーンでも、回し始めると `cyclicFvPatch::makeWeights` の
  浮動小数点例外で止まった（同じメッシュが OpenFOAM-13 では回るので、OpenFOAM-12 側の問題とみている）。
- ゾーンの縁（円筒の上下の縁）の外側のカットセルは縁を回り込み、その界面の面は縁で折れ曲がる。OpenFOAM は
  面を中心で扱うので、そのままでは縁が面取りされ、回すと回転側と静止側が合わない（cyclicAMI の重みが 0.18 まで落ちた）。
  `amiExactRims`（既定 true）では、縁を横切る辺に縁の点を入れ、縁の外側のセルを折れた面の一方の平面で 2 つに切って、
  界面を縁にぴったり沿わせる（重みは回転前 1.0000、回転中も 0.78〜1.01）。切ると悪いセルになる所はそのまま残してログに出す。
- ゾーンの界面は回転軸まわりの回転面である必要がある（円筒は常に可）。STL で与えたゾーンが回転面でない、
  または `origin`・`axis` がずれていると、警告を出す（界面の面を 7° 回してゾーンの表面からのずれが変わるかで判定）。
- `"conforming": false` のゾーンには使えない（エラー）。openfoam.org の開発版（`mover { type solidBody; ... }`）は未対応。
- 複数のゾーンは、openfoam.com では `multiSolidBodyMotionSolver`、openfoam.org では `motionSolverList` で書く。

既存のメッシュ（faceZone `<name>_interface` と cellZone `<name>` があるもの）は後から変換できます。
回転の設定は `constant/MRFProperties` から読み、変換したゾーンの項目はそこから取り除きます（メッシュごと回る
ゾーンに MRF の項が重ならないように。メッシュ生成で `"ami": true` にしたゾーンも、前の実行で書いた項目を取り除く）。

```bash
python -m cutmesh.ami CASE [-zone NAME ...] [-openfoam com|org10|org11|org12] [-out CASE2] [-noDynamicMeshDict] [-ascii | -binary]
```

## 円筒ベースメッシュ（`cutmesh/cylbase.py`）

回転機械向けに、八分木の根を直交格子の代わりに軸まわりの同心ブロックにできます。
ブロックの配置（中心の正方形・リングの半径・分割数）は自動で決まるので、最小限の指定は次だけです。

```json
"baseMesh": { "type": "cylindrical", "origin": [0, 0, 0], "axis": [0, 0, 1] }
```

| キー | 意味 | 既定値 |
|---|---|---|
| `origin`, `axis` | 回転軸（原点と方向） | `[0,0,0]`, `[0,0,1]` |
| `zRange` | 軸方向の範囲 `[z0, z1]`（`origin` からの距離） | STL の範囲 ± `baseCellSize` |
| `nz` / `dz` | 軸方向の分割数 / 幅（全ブロック共通） | `dz = baseCellSize` |
| `rOuter` | 最外ブロックの外半径（自動配置） | STL の半径 + `2/3 × cellSize` |
| `cellSize` | 自動配置の目標寸法（半径方向・周方向のセル幅） | `baseCellSize` と `dz` の小さい方 |
| `core`, `blocks` | ブロックを手で指定する場合（下記）。両方書くか、両方書かない | 自動配置 |
| `maxSizeRatio` | ブロック境界をまたぐセル寸法の比の上限（超える側を細分化） | 2.5 |

**自動配置**（`core` と `blocks` を書かない場合）:
- 中心に 2×2 の小さな正方形（半幅 `cellSize` の 0.5〜0.95 倍）を置き、半径がその 2 倍の円へつなぐ O グリッドの
  リング（周方向 8 分割）で囲む。その外側は、半径がおよそ 1.5625 倍ずつ広がる同心リングで `rOuter` まで埋める。
- 各リングの周方向の分割数 `nTheta` は、リングの中ほどで周方向の幅が `cellSize` になる 4 の倍数、半径方向の幅は
  `1.15 × cellSize` 以下。どの辺も `baseCellSize` の 1.3 倍を超えないので、細分化で余分なレベルが入らない。
- 周方向を向いていないセルは中心の 4 つと最初のリングだけ（軸に軸・ハブなどの固体があれば、多くはその中に入る）。
- STL（領域とゾーン）の軸まわりの円筒（軸・ハブ・槽の壁・翼の先端の円など、同じ半径に頂点が周方向に並ぶ所）と、
  軸が同じ円筒の回転ゾーン・細分化領域の半径を調べ、その面が層の厚さの 1/3 の位置に来るように半径方向の
  節点を置く。細分化でセルを半分にしても面はいつもセルの 1/3（または 2/3）の位置にあるので、面に沿って
  薄いカットセルができない。中心の正方形の大きさも、内側の円筒（軸）が辺の中央から同じように離れるように選ぶ。
- 決まった配置（調べた円筒の半径も）はログに出る。`"core": ..., "blocks": [...]` の形なので、そのまま手動指定の
  出発点にできる（節点が等間隔でないブロックは `radii` に半径方向の節点 `nr + 1` 個を持つ）。

**手動指定**:

```json
"core": { "halfWidth": 0.0375, "n": 6 },
"blocks": [
  { "rOuter": 0.06, "nr": 2 },
  { "rOuter": 0.10, "nr": 3, "nTheta": 38 },
  { "rOuter": 0.155, "nr": 4 }
]
```

- `core` は中心の正方形ブロック（半幅 `halfWidth`、一辺の分割数 `n`）、`blocks` は外側へ並ぶ同心ブロック
  （外半径 `rOuter`、半径方向の分割数 `nr`、周方向の分割数 `nTheta`）。
- 最初のブロックは正方形から円へつなぐ O グリッドで、`nTheta` は `4 × core.n` に固定。
- 2番目以降の `nTheta` は任意（隣のブロックの整数倍でなくてよい）。省略すると、平均半径で周方向の幅が
  半径方向の幅とほぼ同じになる値。
- `radii`（任意）: 半径方向の節点（`nr + 1` 個、内側から）。省略すると等間隔。
- 最外ブロックの `rOuter` は STL の半径より大きくする（小さいと警告。STL は切り取られる）。

共通:
- ブロックの境界（正方形・円筒面）では、両側の面を重ね合わせて共有の面に分け、辺上の頂点を周りの面に
  入れるので、分割数の比が任意でも適合した多面体メッシュになる（AMI 不要）。
- 表面・特徴線・ゾーン・領域による細分化はそのまま使える。ブロックのセルは寸法がそろっていないので、
  レベル L は目標寸法 `baseCellSize / 2^L` として扱い、最長の辺が目標の 1.3 倍以下になるまで分割する。
  細分化は 3 方向を同時に半分にするので、軸方向の幅 `dz` より細いベースセルは断面方向に細かくなりすぎる。
  手動指定では各ブロックのセルが立方体に近くなるように分割数を選ぶ（自動配置はそうなっている）。
- 例: `examples/stirred_tank/meshDict_cylindrical.json`（自動配置。13.7万セル、非直交角 max 54°、skewness max 2.8、面ピラミッドの負 0）。

## 境界層（`cutmesh/layers.py`）

壁パッチにプリズム層を追加します。メッシュ生成とは独立した後処理で、polyMesh を入力にします。

```bash
# meshDict.json に "addLayers": {...} を書くと生成後に自動で追加
python -m cutmesh meshDict.json
# 例: examples/stirred_tank/meshDict_layers.json（3層、全壁）→ case_layers（約16万セル、壁節点の98%が目標厚さ）
cutmesh examples/stirred_tank/meshDict_layers.json
# 既存ケースに追加（cutmesh 以外のメッシュでも可。ASCII、またはバイナリで faces が faceCompactList のもの）
python -m cutmesh.layers CASE [layerDict.json] [-out CASE2] [-noCheck] [-ascii | -binary]
```

| キー | 意味 | 既定値 |
|---|---|---|
| `patches` | 層を付けるパッチ名のリスト | type が `wall` の全パッチ |
| `nLayers` | 層数 | 3 |
| `expansionRatio` | 壁から内側への層厚の比 | 1.2 |
| `finalLayerThickness` | 最も内側の層の厚さ（`relativeSizes` なら局所セル寸法比） | 0.3 |
| `firstLayerThickness` | 壁に接する層の厚さ（`finalLayerThickness` の代わり、両方はエラー。最も内側の層 = これ × `expansionRatio`^(nLayers−1)。v1.1.0 から） | null |
| `yPlus` | 目標の y⁺ から壁に接する層の厚さを決める（`{"target": 1, "velocity": 10, "length": 0.5, "nu": 1.5e-5}`、4 つとも必要。平板の乱流の式で、最初のセルの中心が目標の y⁺ に来る厚さ [m]。`finalLayerThickness`・`firstLayerThickness` とは一緒に使えない。v2.2.0 から） | null |
| `patchLayers` | パッチごとの `nLayers`・`expansionRatio`・`firstLayerThickness`/`finalLayerThickness`（`{"パッチ名": {...}}`。挙げたパッチにも層が付く。設定の同じパッチごとに総厚の大きい順に付け、先の層は後の処理で動かさない。v1.1.0 から） | {} |
| `relativeSizes` | 厚さを局所セル寸法（壁セルの最大寸法）に対する比で与える | true |
| `minThickness` | 総厚がこれ未満の所は層を付けない | 0.05 |
| `minNormalCos` | 節点法線と面法線の cos がこれ未満（鋭い凸エッジ）の所は層を付けない。2 つの壁が辺で接する所（境界の辺を 3 枚以上の境界面が共有する所）の点にも、v2.5.0 から層を付けない（層の側面が辺の向こうの面を決められず、セルが閉じないため） | 0.25 |
| `maxNonOrtho` | 非直交角 [deg] がこれを超えるセルは不正とみなす（元からある内部面は元の値 + 2° まで許す） | 65 |
| `maxSkewness` | skewness（checkMesh と同じ定義）がこれを超える面のセルは不正とみなす（元からある面は元の値 + 0.2 まで許す。`null` で無効） | 4 |
| `wallNonOrthMargin` | 元の壁面（層の挿入後は内部面）に、境界面としての角度 + この値 [deg] まで許す。被覆率は上がるが 70° 超の面が出る | なし |
| `maxThicknessSlope` | 壁に沿った単位長さあたりの総厚の変化の上限（層の端を徐々に細らせる。v2.18.0 より前は 0.5） | 1.0 |
| `cornerStretch` | 角の節点を T/cos 動かし、角でも層厚 T を保つ | true |
| `maxGapFraction` | 総厚を、向かい合う壁までの距離のこの割合以下に抑える（狭い隙間で両側の層がぶつからないように。0 で無効） | 0.3 |
| `mergeWallPoints` | 層を付ける前に、壁上でこの値 × 周りの壁の辺長より近い節点どうしを1点にまとめる（0 で無効） | 0.1 |
| `concaveSlide` | 凹の角で、もう一方の壁の層に食い込む節点を自分の壁に沿って滑らせる。元の距離 s0 の所にある節点を、もう一方の壁の層厚 c に対して c + k·s0 まで離す（k がこの値。`null` で無効） | 0.5 |
| `nRings` / `nSmooth` | 内部節点を押し込む範囲（壁からの辺数）とラプラス平滑化の回数 | 6 / 60 |
| `nIter` / `nCollapseIter` | 不正セルの所の厚さを半減する反復回数 / その後に層を止める反復回数 | 8 / 60 |
| `relaxed` | 緩和基準 `{"maxNonOrtho": 75, "maxSkewness": 6}`。半減を `nIter` の半分まで繰り返しても不正なセルが残るとき、以降はこの基準で判定する（層を止める前に、薄くした層を残す）。緩和基準でだけ残ったセルの数をログに出す。省くと `meshQuality.relaxed`。v1.4.0 から | なし |

`"addLayers": {}` は既定値で層を追加します。狭い隙間（壁間が壁セル寸法程度）がある形状では、既定の
`finalLayerThickness` 0.3（総厚は壁セルの約0.76倍）だと層が薄められがちです。0.15（約0.38倍）程度にすると
目標厚さに達する節点が大きく増えます。

手順:
0. 凹のエッジ沿いには、カットでほぼ重なった壁節点（エッジ上へスナップした八分木の頂点と、そのすぐ横のカット点。
   間隔はセルの数千分の1〜数百分の1）が残ることがある。その間の長さほぼ0の辺は向きが定まらず、その上の層の
   側面や、エッジに沿った細い壁面が層を付けると裏返り、エッジに沿って層が止まる。そこで、`mergeWallPoints` ×
   周りの壁の辺長より近い壁節点を、壁面の多い方（角の節点）にまとめる。点が3つ未満になる面（まとめた後は面積0）
   は除く。他のパッチや faceZone 上の節点はまとめない。まとめると面が自分自身に触れる、セルの面が4つ未満になる、
   セルが不正になる（体積が正でない・元の半分未満、面ピラミッドが正でない。壁上の短い辺だけからなる薄いセルは
   つぶれる）節点の組はまとめずに残し、残りの組だけで確かめ直す。
1. 壁節点を面積重み付き節点法線に沿って内側へ総厚 T だけ動かす。複数の平面にまたがる節点（エッジ・角）は、
   面積ではなく各平面から T 離れる位置（オフセット面の角。2平面なら二等分線上で T/cos(θ/2)）へ動かす
   （面積重み付きでは大きい面に引っ張られ、一方の壁から離れすぎ、もう一方からは足りなくなる）。
   凹の角の近くでは、一方の壁の節点がそのまま法線方向に動くと、二等分線上を動く角の節点より奥に入り、
   間の層のセルが裏返る。そこで、もう一方の壁の面（の平面）から c + k·s0（c: その面の層厚、s0: 元の距離、
   k = `concaveSlide`）より近い節点は、自分の壁に沿ってその面から離れる方向へ滑らせる。k < 1 なので
   角から c/(1−k) 以内の節点は順序を保ったまま扇状に詰められる。内部節点は、壁から `nRings` 辺以内を
   ラプラス平滑化（辺長の逆数で重み付け）で追従させる。辺でつながる節点だけに伝わるので薄い固体を
   越えず、壁際の薄いカットセルはほぼ剛体的に動く。
2. 層を付けないパッチ（inlet/outlet など）と faceZone（回転ゾーン界面）上の節点は、その面に沿ってのみ
   動かす。壁節点のうちそれらの縁にあるものも押し込み方向を面内に射影する。界面は円筒のまま保たれ、
   層の側面のうち界面上にあるものは faceZone に加わる。
3. 元の壁位置と押し込んだ位置の間に、壁面ごとに `nLayers` 個のプリズムを挿入する。元の壁面は
   最初の元セルとの内部面になる。
4. 体積・面ピラミッド・非直交角で不正なセルがあれば、関わる壁節点の厚さを半減し、それでも残れば
   0 にする（その節点で層の点が1点に縮退し、層はくさび形のセルで終わる。snappyHexMesh と同じ）。
   層の端の面では、重なるくさびを 1 つのセルにまとめる（妥当なとき）。
   厚さは壁に沿って `maxThicknessSlope` で滑らかに変化させる。

ログに、目標の厚さに達した壁節点・薄くなった節点・層なしの節点の割合と、層の時間の内訳（反復の前・妥当性の反復とその回数・層を入れたメッシュの組み立て）が出ます。時間の内訳は JSON の結果の `layers.seconds`・`layers.iterations` にも出ます（v2.7.0 から）。

被覆率を制限しているのは主に、カットセルの重心が壁面の法線上からずれていることです（壁面の法線と
「面中心 − セル重心」のなす角。元のメッシュでは境界面なので checkMesh の対象外）。層を挿入すると
その面が内部面になり、角度がほぼそのまま非直交角になるため、`maxNonOrtho` を超える所で層が止まります。

## snappyHexMesh のケースから

`cutmesh convert -case DIR` は、snappyHexMesh のケース（`system/snappyHexMeshDict`・`system/blockMeshDict`、
`constant/triSurface` の面）から meshDict を書きます。パッチ名は snappyHexMesh と同じです。
`cutmesh mesh -case DIR --snappy` は変換とメッシュ生成を一度に行います。対応のない設定はログの `convert:` の行、
meshDict の `"//convert"`、JSON の結果の `convert.notes` に出し、境界やゾーンが変わるものは警告
`convert.notConverted` にします。変換の表はマニュアルの「snappyHexMesh のケースから作る」にあります。v2.3.0 から。

## 高速化（Rust 拡張）

幾何の問い合わせ（最近点・内外判定・符号付き距離、STL の表面のサンプル）、八分木の細分化とバランス、多面体セルの構築、節点のスナップ、
STL と回転ゾーンのカット（特徴線のフック・厳密カットを含む）、セル統合、組み立て、リーク検査、品質チェック、境界層（層の面の生成、平滑化、凹の角のすべり、厚さの漸減、妥当性検査）、
`autoGapRefinement` の壁の点取り（三角形の二分割と重心。三角形ごとに並列。v2.9.0 から）など、
メッシュ生成のほぼすべての段階を Rust（`rust/`、BVH + rayon による並列化）で計算します。wheel には入っています。リポジトリから直接使う場合は、Rust ツールチェーン（cargo）で次のようにビルドすると、`cutmesh/_core.pyd`（Linux/macOS は
`.so`）が置かれます。v2.5.0 から Rust 拡張は必須で、ないと（または別の版のソースからビルドした拡張だと）`cutmesh` のコマンドや `cutmesh.mesher` などの import がビルドの方法を示すエラーで止まります。それまであった Python/NumPy の代替の処理（環境変数 `CUTMESH_NO_RUST`）は廃止しました。

```bash
python tools/build_rust.py            # cargo build --release + パッケージへコピー
python -m unittest discover -s tests  # テスト
```

CI はテストを `-W error::ResourceWarning` で走らせ、閉じていないファイルの警告が出ると失敗にします（v2.8.0 から）。
手元で出所を調べるときは `python -W always::ResourceWarning -X tracemalloc=5 -m unittest discover -s tests` で、
警告に開いた所の行が付きます。

メッシュ生成の本体 `cutmesh.mesher.generate` は、ログの順の段階（入力、細分化の元、八分木、セル、レベルセット、スナップ、
分類、STL のカット、ゾーンのカット、ゆがんだセル、統合、番号付け、組み立て、仕上げ）を関数 `_stage_*` に分け、
段階の間で受け渡すものを `_StageData` に入れて順に呼びます（v2.8.0 から）。段階は、変える値と以後の段階が読まない値を
`take` で取り出し（取り出した配列はその段階の後で解放される）、読むだけの値は `use` で参照し、以後の段階が読む値を
`put` で残します。段階の中身を変えたら、受け渡すものもこの規則に合わせます。

v0.6.0 で測った、Rust 拡張の効果（Python の処理は v2.5.0 で廃止）:

| 例題 | Python | Rust 拡張あり |
|---|---|---|
| examples/stirred_tank（`meshDict.json`、約 10 万セル） | 142 s | 1.0 s |
| 同、境界層あり（`meshDict_layers.json`） | 148 s | 2.6 s |
| 同、隙間 1 mm（`meshDict_stator_1mm.json`、約 60 万セル） | 2080 s（約 35 分） | 7.3 s |

16 コアのマシン、v0.6.0（2026-11-26）、品質チェックを含む。約 850 万セルの実形状では約 70 秒（メモリ約 13 GB）。
v0.7.0 では、公開ベンチマーク `tilted_1m`（約 100 万セル）が 4 コアのマシンで 28.3 → 約 20 秒になりました
（メッシュはわずかに変わり、ベンチマークの品質ゲートを全ケースで満たします。`benchmark/README.md`）。
v2.7.0 では、境界層の段階が `tank_layers`（約 46 万セル）で 8.95 → 4.38 秒、DrivAer の半車体（約 370 万セル、4 コア）で
67.0 → 25.8 秒になりました（メッシュはビット単位で同じ）。段階ごとの時間とピークメモリは JSON の結果の `timings`・`memory` に出ます。

### 書き出し形式（`writeFormat`）

polyMesh は既定でバイナリ（OpenFOAM の `writeFormat binary` と同じ形式）で書き出します。大きなファイル
（`points`・`faces`・`owner`・`neighbour`）がバイナリになり、`boundary`・`cellZones`・`faceZones` は短いので
ASCII のままです（形式はファイルごとのヘッダーで示すので、混在してよい）。中身を目で確かめたいときや、
ASCII しか読めないツールに渡すときは `"writeFormat": "ascii"` にします。OpenFOAM の `foamFormatConvert` でも変換できます。
形式は OpenFOAM のソース（`UListIO`・`CompactIOList`・`ISstream`）に合わせて書いています。OpenFOAM v2512 の
`checkMesh` で読めることを、攪拌槽の例とショーケースで CI が毎回確かめています（`benchmark/check_openfoam.py`）。
ほかの版で読めない場合は `"writeFormat": "ascii"` に戻してください。

- ヘッダーは `format binary;`、`arch "LSB;label=32;scalar=64";`（ラベル 32 ビット、倍精度）。`faces` は OpenFOAM が
  バイナリで使う `faceCompactList`（オフセットの列と頂点番号の列）。ラベルが 32 ビットに収まらないメッシュは
  `label=64` で書く（64 ビットラベルでビルドした OpenFOAM が必要）。
- 座標は丸めずに書く（ASCII は有効数字 12 桁）。
- `python -m cutmesh.layers` は、入力のメッシュと同じ形式で書く（`-ascii` / `-binary` で指定もできる）。
  `cutmesh.diagnose` とベンチマークの画像（`render_mesh.py`）も、どちらの形式も読める。

| 約 69 万セル（examples/stirred_tank、`baseCellSize` 0.006） | ASCII | バイナリ |
|---|---|---|
| 書き出し | 4.3〜4.5 s | 0.14〜0.19 s |
| ファイルの大きさ | 122 MB | 80 MB |
| 読み込み（`cutmesh.readfoam`） | 3.1 s | 0.18 s |

メッシュ生成全体（同じケースで約 70 s）に対しては 6% ほどの短縮です。OpenFOAM 側の読み込み（`checkMesh` や
ソルバーの起動、並列計算の `decomposePar`）も、一般にバイナリの方が速くなります。

### 分割済みケース（`decompose`、`cutmesh/decompose.py`）

`"decompose": {"n": N}` で、`constant/polyMesh` に加えて OpenFOAM の分割済みケース `processor0`〜`processorN-1` を書きます
（v1.5.0 から）。`decomposePar` を通さずに `mpirun -np N <solver> -parallel` を始められます。メッシュを作るのは 1 台で、
書き出しの最後に分けます（MPI は使いません）。`python -m cutmesh.decompose CASE -n N` は既存のケースを同じ形で分けます。

| キー | 意味 | 既定値 |
|---|---|---|
| `n` | 分割数。必須 | — |
| `method` | `"rcb"`（外接箱の長い辺の向きに中央値で半分に切ることを繰り返す）、`"hilbert"`（ヒルベルト曲線の順に n 等分）、`"auto"`（両方を作り、部分の境の面が少ない方） | `"auto"` |
| `balanceRegions` | `regions` があるとき、領域ごとに n 等分する | true |

書き方は `decomposePar` に合わせています。

- 各部分の中で、セルと面は全体のメッシュでの順を保つ（内部面は上三角の順のまま）。
- 物理パッチは全部の部分に同じ順で置き（面のないものも）、その後に `procBoundary<自分>to<相手>`（`type processor`）を相手の番号の順に置く。
- 2 つの部分の境の面は両方に同じ順で入り、オーナー側ではそのまま、相手側では向きを逆にする（最初の点は保つ）。
- 対応表 `cellProcAddressing`・`pointProcAddressing`（全体での番号）、`faceProcAddressing`（全体での番号 + 1、向きを逆にした面は負）、
  `boundaryProcAddressing`（物理パッチの番号、`processor` パッチは −1）も書く。`reconstructPar` で並列計算の結果を 1 つに戻せる。
- セルゾーンは部分ごとの分、フェイスゾーンは部分ごとの面と、向きを逆にした面では反転した flipMap。
- `system/decomposeParDict`（`numberOfSubdomains N`）も書く。自分で書いたものは残す。

初期値は、分割済みのケースに `decomposePar -fields` が使えないので、`0/`（`0.orig/`）を各 `processor*/0` にコピーします。
場の `boundaryField` に `#includeEtc "caseDicts/setConstraintTypes"` を入れておけば、`processor` パッチの条件は自動で決まります。
名前付き領域は `mpirun -np N splitMeshRegions -cellZonesOnly -overwrite -parallel` で各部分の中で分けます
（`examples/heated_duct/cht/Allrun.parallel`。`benchmark/check_cht.py --parallel 4` が熱収支まで確かめ、CI で毎回回す）。

確かめたこと（OpenFOAM v2512、4 分割）:

- 公開の例とショーケースの全部で `checkMesh -parallel` が Mesh OK（`benchmark/check_openfoam.py --decompose 4`、CI）。
- 並列で書いたセル体積（`writeCellVolumes`）を `reconstructPar` で戻すと、直列のメッシュのセル体積とセルごとに一致する（ASCII の丸めの 1e-11 以内）。
- 加熱ダクトの並列の chtMultiRegionSimpleFoam：界面の熱流量の対称性、発熱、エンタルピー流量の収支が直列と同じく閉じる（エンタルピー流量の誤差は発熱の 2.1e-7）。
- 撹拌槽の AMI（pimpleFoam、8 ステップ）：AMI の重みの最小値（0.8838）、クーラン数、連続の式の誤差が直列と一致する。

部分の境の面は、`decomposePar` の scotch の 0.9〜2 倍です（撹拌槽 5,039 対 5,648、AMI の撹拌槽 5,054 対 2,480、
buildings 2,702 対 1,887）。各部分のセル数は 1 セル以内でそろいます。境の面をもっと減らしたいときは `decomposePar` を使ってください。

前の実行で cutmesh が書いた `processor*`（メッシュだけのもの。ファイルのヘッダーで見分ける）は書き直すときに消し、
`decompose` を外したときも消します。計算結果や場が入ったもの、`decomposePar` が書いたものは消さず、`decompose` があると
メッシュを作る前にエラーで止めます。

## アルゴリズム

1. **八分木**: 根グリッド → 表面・特徴線・円筒面・円筒内部の距離基準で細分化 →
   26近傍2:1バランス。ぶら下がり節点は多角形面の頂点として取り込み、面単位で完全適合。
2. **レベルセット**: STLは光線パリティで内外、近傍のみ厳密最近点距離。円筒は解析式。
3. **節点スナップ**: 特徴点・特徴線（`featureSnapTolerance×h` 以内）→ 面（`snapTolerance×h` 以内）の順に節点を移動。
   面上の節点は φ=0 として扱うためスライバーセルが出ない。ぶら下がり節点はまず粗い側の面を
   平面に保つよう辺/面に沿って移動し、届かない（辺/面が表面とほぼ平行な）場合は通常の節点と同じく
   表面へ直接投影する（`hangingSnap: "free"`。粗い側の面がわずかに反る）。投影で八分木セルが壊れる
   所だけ取り消す。`"constrained"` では従来通り動かさず φ=0 とみなす（壁に ≤ 0.3h のくぼみが残る）。
4. **カットセル**（`cutcell.py`）: 多面体を頂点のφで切断。面の分割は**その面の頂点値だけ**
   で決め、交点は辺キーで共有するので隣接セル間で必ず一致（適合性が構成的に保証）。
   カット面＝負側面集合の開いた境界を閉じるループ。
   - 1回目: STLで切断し内側のみ残す → カット面が壁パッチになる
   - 2回目以降（回転ゾーンがある場合）: ゾーンの円筒で切断し両側を残す → カット面が**界面の内部面**になる
   - 交点は面へ投影。STLと円筒の交線上の点（シャフト貫通部など）は交互射影で交線へ。
   - **鋭角エッジの保持**（`featureCaps`）: 特徴線がセル面を貫く点を、その面のカット線（弦）に
     挿入する（面キーでキャッシュするので隣接セルと一致）。セル内のカット面は、入口・出口の
     特徴点を結ぶ特徴線（曲線は中点の再帰投影で追従、角点ではスポーク分割）に沿って折り曲げる。
     折り曲げで非凸になったセルは、その面を共有するセルごと従来の面取りカットにやり直す。
     この折り曲げで捉えるのは凸のエッジ。凹のエッジは節点のスナップ（`concaveSnapMax`）と下の壁接触の
     処理で扱う（下記「既知の制約」）。円筒縁の外側（常に凹）は面取りのまま。
   - **凸エッジの厳密カット**（`exactFeatureCut`、`cutmesh/featclip.py`）: 上の折り曲げは頂点の符号から
     カット面を決めるので、エッジの両側の壁へ頂点がスナップされると、エッジと頂点を結ぶ弦の間の流体が
     セルごとに失われ、格子に沿わないエッジが鋸歯状になる（cube_rotated で最小セルの最大 0.8 倍）。
     そこで凸のエッジの近くで周りが凸のセルは、その場の STL の三角形の平面で各面を切って作る
     （Sutherland-Hodgman）。エッジが面を貫く点・辺が流体を出る点が頂点の値によらず厳密に出る。
     隣のセルと共有する面が両方のカットで食い違う所は、隣も凸なら隣も平面で切り、隣が特別な処理
     （壁接触・面の分割）の対象なら隣が平面で切った面を受け取る。隣の周りが凸でない所では、受け取ると
     体積 0 や負の断片ができるので、平面で切るのをやめて従来のカットに戻す（そこのエッジは面取りのまま）。
     曲面の壁と別の壁が交わる縁（円管の端など）は、境界層（`addLayers`）を付けないときだけ平面で切る。
     従来のカットでは、縁の隣の頂点がすべて壁へスナップされたセルで、縁に沿う流体がセル 1 つ分ほど失われる
     （[#184](https://github.com/mmer547/cutmesh/issues/184)）。境界層を付けるときは、壁の面が細かく分かれず層が
     付きやすい従来のカットを使う。
   - **凹エッジ際の壁接触**（STLのみ）: 凹エッジ（穴の縁や段差の入隅）の隣では、壁面上の節点（φ=0）が
     連なって面に乗る。φ=0 を一律に流体側として補間するとエッジが格子位置次第で 0〜h 面取りされ、
     エッジに沿って凸凹になるため、(a) N と P に挟まれた φ=0 の連続では、φ=0 どうしの辺の内側の点で
     固体／流体を判定し、固体に入る節点でカット線を切る（面単位の判定なので隣接セルと一致。
     表面に届かなかったぶら下がり節点を含む辺は対象外）、(b) 全節点が壁上にある面は、セル側が固体の
     セルからは外す（流体側のセルの壁面になる）、(c) 流体側の節点と、壁上の節点（3つ以上連続）を
     持つ面（穴の縁で縁の外の平面にかかる面など）は、壁上の節点の連続の両端を結ぶ弦で流体部と
     接触部に分け、接触部は固体側のセルから外す（流体側のセルの壁面になる。カットされないセルも
     分割した面を持つ断片になる）。接触部が細い（幅 < 0.1h）ときは分けない。いずれも既存の節点だけを使う。
   - **格子に沿った平面に物体が接する所**（STLのみ）: 領域の境界の平らな面が格子の面と一致し、そこに物体が
     接する所（流路の側壁を貫く円柱、床に立つ物体）では、物体の中の節点（P）と、平面の上の節点（φ=0）だけを
     持つ面ができる。従来の規則（流体側の節点がない面は丸ごと固体側）では、カットの壁が平面の上の節点を
     通り、物体の壁が最大でセル寸法程度へこんでいた（厚さ 1 セルのメッシュでは流体側の節点がなく、セルが
     丸ごと消えて壁全体がへこむ）。φ=0 の節点の多角形が STL の面の上にあり、片側が流体・反対側が固体で、
     特徴線から離れた節点を含み、φ=0 の連続の両端を結ぶ弦が固体を通る（接線が流体側へふくらむ凸の物体）面
     では、φ=0 の節点を流体側として扱い、弦で分ける（面単位の判定なので隣接セルと一致）。平面の上の部分は
     流体側のセルの壁面になり、流体側の節点がなかったセルもカットする。接線が固体側へふくらむ所（平面の穴の
     縁、閉じた円筒の端）は、従来どおり凸の特徴線に沿ってカットを曲げる処理が扱う。平面で切るセル（上記）
     の面は対象外。
5. **小セル・非凸セル統合**: 体積比 `mergeRatio` 未満のカット断片と、自分の重心が見えない面を持つ
   （非凸の）セルを、同一ゾーン内の隣接セルへ統合。候補ごとに統合後の形状を評価し、全面の
   ピラミッド体積が正で、隣接セルとの非直交角が最も小さい相手を選ぶ（`mergeMaxNonOrtho` 超は不採用）。
   統合できずに残った小セルのうち、面の三角形分割の四面体が負になる壁際の薄片（曲面の壁と壁上に
   乗った面に挟まれたレンズ状のセルなど）は削除し、その面を隣接セルの壁面にする（面ピラミッドが
   負のものは常に、四面体だけが負のものは露出する面が STL から 0.05h 以内の場合のみ。歪度 4 を超える壁の面を持つものは 0.4h 以内）。
6. **出力**: 上三角順の内部面、パッチごとの境界面、cellZone/faceZone、未使用点の除去。
   1つのセルの壁面が辺を共有する複数の面に分かれている所（統合した小セルの壁面など）は1つの面にまとめる。
   まとめるのは平らな壁の面（隣どうしの法線が 0.1° 以内）だけで、曲面の壁の面は分けたまま残す。まとめると
   面の中心が STL から離れ、壁の位置の誤差が増えるためである。
   `addLayers` があるときは、層を付けるパッチに限り、層を作る前に、曲面の壁（円錐など）の折れた断片も、隣どうしの法線が 5° 以内で、まとめた面の
   法線から各断片が 2.5° 以内ならまとめる（折れが 5° までの2枚はまとまり、曲がり続ける帯はまとめない）。
   別々のままだと小さい断片の面中心がセル中心の法線上から大きく外れ、境界層を挿入するとその面の
   非直交角が `maxNonOrtho` を超えて層が止まり、それが隣へ次々に伝わって壁に沿った帯状に層が欠ける。
   それでも歪度が 4 を超える面（壁の角の小さな三角形など）は、短い辺を 1 つつぶして直す（`mergeWallFaces` が
   `true` のとき。`cutmesh/collapse.py`）。頂点は辺のもう一方の端へまとめるだけで、動かさない。まわりのセルが
   妥当で、流体の体積の変化がセルの 2% 以内で、パッチやゾーンの境目から外れないときだけつぶす。
   境界面は最も近い STL のパッチに入れる。ただし、セルより狭い隙間を閉じる面（地面に接するタイヤのまわりなど）が
   平らなパッチを横切る（60° 以上傾く）ときは、すぐそばの別の壁のパッチに入れる。平らな壁の面の頂点の
   一部が別の壁に載っているときは、平面の上の部分だけを残し、残りを別の壁のパッチに入れる。

## 検証結果（examples/stirred_tank、2026-11-19、4 コア、Rust 拡張あり）

| 設定 | セル数 | 時間 | 非直交 max / avg | >70° | skew>4 | 体積誤差 |
|---|---|---|---|---|---|---|
| `meshDict.json`（界面L2・内部L2） | 102,433 | 13 s | 61.7 / 4.3 | 0 | 0 | −0.03% |
| `meshDict_coarseRotor.json`（界面L1・内部L0） | 62,760 | 11 s | 59.8 / 5.7 | 0 | 0 | −0.03% |

- セル閉合性 1e-16、セル内の開いた辺 0、負体積 0、面ピラミッド負 0、面順序OK
- 境界面中心とSTLの最大距離 0.36 mm（最小セル1.56 mmの0.23倍）
- 時間は品質チェックを含む。ほかの例題とローター・ステーターの画像・セル数は、ドキュメントのページの「実行例」にある

## 診断ツール

`python tools/edge_check.py <meshDict.json> [-case DIR]` は、STLの特徴線と円筒ゾーンの縁に沿って
点を取り、最寄りのメッシュ辺（境界面・界面faceZone）までの距離を最小セル寸法比で表示します。
エッジが捉えられていれば0、面取りされていればセル寸法の数割になります。

`python -m cutmesh.diagnose meshDict.json [CASE]` は、既存のメッシュで流体が固体の壁を越えてつながっていないか
（`checkLeaks` と同じ検査）を調べます。

`python benchmark/render_mesh.py CASE [-o OUT]` はメッシュの画像（壁面の 3D 図 `overview.png`、内部の切り口と
3 断面 `cut.png`。品質の悪いセルは赤）を描き、`python benchmark/stl_check.py model.stl` は入力 STL だけを診断します。
多数の STL をまとめて通して比べるには `benchmark/run_bench.py` を使います（`benchmark/README.md`）。
`examples/study` は、変えてよい設定と範囲、ケース数と時間の上限を決めて、条件違いの格子を記録つきで作る例です
（[README](../examples/study/README.md)）。

`examples/validation` は、[計算事例](https://mmer547.github.io/cutmesh/validation.html)の形状、格子、OpenFOAM の設定を作り、結果を参照値と比べます
（[README](../examples/validation/README.md)）。

`benchmark/vv` は、球の体積と傾斜円管の圧力損失を厳密解と比べる V&V 試験です。格子幅と、格子に対する位置や角度を変えた 21 件を、
版の間で比べられる形で記録します（[README](../benchmark/vv/README.md)）。

全コマンドのオプションは、ドキュメントのページの「マニュアル」→「コマンドとオプション」にあります。

## 設定と入力の検査

メッシュを作り始める前に `meshDict.json` を検査します（`cutmesh/config.py`）。

- **エラーで止める**（見つかった問題をまとめて1つのエラーにする）: 必須キー（`domain`, `baseCellSize`）がない、
  ファイル（`domain`、回転ゾーンの `stl`）が見つからない、値の型・範囲が不正（負のレベル、`mergeRatio` ≥ 1、
  `hangingSnap` が `"free"`/`"constrained"` 以外など）、回転ゾーンの名前の重複・`cylinder` と `stl` の両方/どちらもなし、
  回転ゾーンどうしの重なり（面が接するだけなら可）、JSON として読めない。
- **警告（`WARNING: meshDict:`）**: 知らないキー（綴りの誤りで設定が黙って無視されるのを防ぐ。近いキー名を示す。
  `addLayers`・回転ゾーン・`baseMesh` などの中のキーも対象）、2 回以上書いたキー（最後の値だけを使う。v3.0.0 から）、`surfaceRefinement`・`patchTypes`・
  `nonRotatingPatches`・`addLayers.patches` にある名前が STL の solid にない。
- `_` または `//` で始まるキーはコメントとして扱い、検査しない。

STL が空・途中で切れている・頂点の行が壊れている・三角形がない・座標が NaN のときは、ファイル名（ASCII では行番号）と
内容を示すエラーで止まります。`cutmesh` コマンドはこれらのエラーをトレースバックなしで `ERROR: ...` と表示し、
終了コード 1 を返します（不明なオプションや引数の誤りも v2.0.0 から 1。1.x では 2）。`cutmesh validate meshDict.json` は、
メッシュを作らずにこれらの検査（STL の読み込みと修復、名前、セル数の見積もりまで）だけを行います。`--json` を付けると、
エラーは meshDict のキーの位置（`path`）付きの JSON で出ます（マニュアルの「コマンドとオプション」）。

## meshDict の互換性

- 版番号は `MAJOR.MINOR.PATCH`（`cutmesh --version`、ログの先頭）。
- **メジャー版のあいだ（3.x のあいだ）、meshDict のキーは削除・改名・意味の変更をしない**。ある版で書いた meshDict は、
  同じメジャー版のそれ以降の版でも同じ意味で読める。2.0 でも 3.0 でも、外したキー・意味を変えたキーはなく、
  1.x と 2.x の meshDict は 3.x でも同じ意味で読める。仕様は `docs/meshdict.schema.json` とマニュアル。1.0・2.0・3.0 の
  キーの一覧（`tests/data/meshdict_1.0.json`・`meshdict_2.0.json`・`meshdict_3.0.json`）を `tests/test_meshdict_frozen.py` が確かめる。
- 新しいキーは追加することがある。既定値は、そのキーがなかったときと同じ動作になる値にする。
- キーを廃止・改名するときは、古いキーを少なくとも 1 つのマイナー版のあいだ新しいキーとして読み、`WARNING: meshDict: ... is
  deprecated` を出す（`cutmesh/config.py` の `DEPRECATED_KEYS`）。古いキーを外すのは次のメジャー版。
- 同じ meshDict でも、マイナー版ではメッシュの改良で結果が変わることがある（更新情報に書き、ベンチマークの品質ゲートで
  確かめる）。パッチ版は、不具合の修正を除いてメッシュを変えない。
- 1.0 より前（0.x）は、キーが変わることがある。

## API と記録の実装（`cutmesh/api.py`、`cutmesh/record.py`）

使い方はマニュアルの「記録を残す実行」と「Python から使う」にあります。ここでは、コードの分担を示します。

| ファイル | 役割 |
|---|---|
| `cutmesh/__main__.py` | 引数の解釈、表示、終了コード |
| `cutmesh/api.py` | 公開 API。処理を呼び、`report.build()` の結果を `Result` にする |
| `cutmesh/record.py` | 要求の受付、実効入力、共通形式の `report.json`・`manifest.json`・`evidence.json` |
| `cutmesh/schemas/` | 共通形式の 8 つの JSON スキーマ（MIT、`LICENSE.schemas.txt`）。ここでは編集しない（テストが SHA-256 を確かめる） |

**対象と範囲（AI-Ready Level 2）**

| 項目 | 内容 |
|---|---|
| 対象 | OpenFOAM の格子の生成と検査。流体解析はしません |
| 利用者 | CFD の技術者、スクリプト、AI エージェント |
| 環境 | Linux、Windows、macOS。Python 3.9 以降 |
| 適用するもの | CLI、公開 API、機械可読な入出力仕様、構造化したエラー、実行の記録、パラメータスタディの例 |
| 適用しないもの | GUI。設定は 1 つの JSON で、編集にはドキュメントサイトの入力フォーム、格子の表示には ParaView を使えるためです。代わりに、CLI、API、`resolved_input.json` からの再実行で、格子のファイルと判定が一致することをテストします（`tests/test_record.py` の `SameAsMesh`） |
| 判定しないもの | ソルバーの収束（適用外）、実現象との照合（未評価）、設計案の順位（常に不可） |

- 共通形式を知っているのは `record.py` だけです。中身はすべて、これまでの JSON の結果からの変換で作ります。
- `run` は、`resolved_input.json` を書いてから、そのファイルを読んで格子を作ります。このファイルから作り直せば同じ実行になります。書かれているかどうかで動作が変わるキーがあるので（`mesher.load_config` の `_given`）、省略されたキーは書き足しません。
- 書く順番は、格子とログ、`manifest.json`、`evidence.json`、`report.json` です。`report.json` があれば、参照先はそろっています。`evidence.json` の一覧には、自分自身、`progress.json`、後から書く `report.json` は入りません。
- `meshQuality` に基準を増やすときは、`record.py` の `_LIMITS`・`_NATIVE_MAX`・`_CHECK_HINTS`・`_CHECK_PATHS` にも加えます。形状ファイルを指すキーを増やすときは、`_map_files` に加えます（テストがスキーマと比べる）。

## 入力 STL の修正と検査

**仕様: cutmesh が入力を自動で修正したときは、必ずログに `REPAIR:` で始まる行を出し、何を何件直したかを記録する。**
黙って直すことはしない（`cutmesh.diagnose` や `tools/edge_check.py` が STL を読むときも同じ行を出す）。

読み込み時に自動で直すもの（`geometry.repair_triangles`）:

| 修正 | 理由 |
|---|---|
| 面積 0 の三角形を除く | 法線が決まらず、特徴線や交点の計算を乱す |
| 重複した三角形（同じ 3 頂点・同じ向き）は 1 枚だけ残す | 内外判定（光線の交差回数の偶奇）で交差が 2 回数えられ、光線の方向に内外が反転する |
| 重なった逆向きの三角形の対（厚さ 0 の膜）は 2 枚とも除く | 同上。流体の中の膜は内外判定に寄与しない |

```
REPAIR: domain STL: removed 20 zero-area triangles, 50 duplicated triangles (one copy kept) (1350 -> 1280 triangles)
```

直さずに検査して `WARNING:` を出すもの（場所の例つき）: 開いた辺（閉じていない）、非多様体の辺（3 枚以上の
三角形が共有）、隣り合う三角形で向きが食い違う辺。`"strictInput": true` なら、開いた辺・非多様体の辺で
エラーにして止める。問題がなければ `domain STL check: closed, consistently oriented, N triangles` と出る。

メッシュの完成後には、メッシュの体積を STL の符号付き体積と比べる（`volume check: mesh ..., STL ... (+x%)`）。
`volumeCheckTolerance`（既定 5%）を超えると警告する。STL が開いている・自己交差している（光線の偶奇で
内外を取り違える）、またはセルより細い流体が切り落とされた可能性がある。向きが揃っていない STL では省略する。

## 既知の制約

- 二重面（同じ位置に向きの逆な三角形の対）で表した厚さゼロの仕切板は、STL の修復で取り除かれる（`zero-thickness membranes`。パッチにならず、両側の流体はつながる）。板は厚さを持たせる。厚さゼロのバッフルは、計画（[#68](https://github.com/mmer547/cutmesh/issues/68)）の改修アイデアにあり、版はまだ決まっていない（[#83](https://github.com/mmer547/cutmesh/issues/83)）
- `fillThinGaps`・`fillThinWalls`・`thinCutCells` は直交格子のベースのみ。円筒ベースで指定すると警告を出して使わない（[#84](https://github.com/mmer547/cutmesh/issues/84)）。
  同軸の環状の隙間と薄い円筒の壁で測ると、円筒ベースは、その場のセル寸法 h に対して隙間が h より狭いと
  閉じることがあり（体積の警告が出る）、厚さ h/4 の壁は越えてつながる（リーク検査が警告する）。表面を
  1 段細かくして隙間 0.6 h・壁 0.5 h 以上にすると、測った全部の組み合わせで隙間が開き、つながりもなかった
- STLは水密（閉じた・向きの揃った）である必要あり。ただし `insidePoint` を与えれば、面のレベルのセルの約 1.5 倍より小さい穴は閉じたものとして扱う（v2.4.0 から）。面積 0 や重複した三角形は読み込み時に除くが（ログに `REPAIR:`）、自己交差は直さない（`insidePoint` なしの開いた辺は警告、自己交差は体積チェックの警告で分かることが多い）
- セルより薄い形状（薄翼・バッフル板）は、その厚さ程度まで細分化が必要
- セルより薄い流体の隙間は、閉じないように扱う: 格子の面の間を通る隙間は `fillThinGaps` で細分化し、頂点の面が中を通る隙間では、スナップで壁に寄せるとセルが流体の頂点を失う場合に、その頂点を隙間の中央へ動かす（壁に近すぎて中央へ動かせない頂点は、そのままスナップする）。円筒ベースでは `fillThinGaps` は未対応。`fillThinGaps` は v2.15.0 から既定で無効（2 でこれまでの分割）
- セルより薄い固体の壁は、消えないように扱う（消えると両側の流体がつながり、計算が破綻する）: 角の頂点が壁に入らないセルは `fillThinWalls` で細分化し、固体側の頂点がスナップで両面に寄せられてセルが固体の頂点を失う場合は、その頂点を壁の厚みの中央へ動かす。固体の角を持つセルでも、流体の角どうしの間に壁があれば分割する（薄い壁が別の壁と交わる所（天井の下の板など）や、曲がった薄い壁がセルを横切って両側に流体の角がある所）。頂点がすべて STL 上にあるセル（厚さがちょうどセル 1 つの壁の中に収まったセル）は、中心が固体なら除く（[#91](https://github.com/mmer547/cutmesh/issues/91)）。直交格子でも、細分化しない所（ベースのセル）の厚さ h/2 程度の曲がった壁は、隣が細かいセルだとスナップで壁の向こう側の面へ寄せられて残ることがある。それでも残るつながりは `checkLeaks` の警告で分かる（`python -m cutmesh.diagnose meshDict.json [CASE]` で既存のメッシュも検査できる）。壁の自由端（固体が突き出した特徴線）がセルの範囲内にある線は、端を回ってもセル 1 つ以内でつながるので数えない。壁と別の壁が交わる入隅では、面取りが残ることがある
- 円筒の縁（リム）は、境界層（`addLayers`）を付けないときは厳密カットで捉える。ただし、まれに 1 か所ほど面取りが残る。
  境界層を付けるときと、回転域の界面の縁は、セル寸法程度で面取りされる。凹の鋭角部も面取りされることがある。
  凸の鋭角部は厳密カット（`exactFeatureCut`）で捉える。凸のエッジが凹のエッジや曲面と交わる所の近く
  （周りが凸でないセルの隣）は従来のカットに戻るので、面取りが残ることがある。凹の鋭角部は、固体側の節点を
  `concaveSnapMax×h` までエッジ上へ寄せて捉える。近くに固体側の節点がない所（レベル遷移とエッジが
  重なる所など）では、壁上の節点を壁に沿ってエッジ上へ滑らせ、エッジ上の節点と壁の節点が囲む固体の
  楔をセルから除く。角が粗いセルの面（ぶら下がり節点）に当たる所は、面の切断線をその節点で折り曲げ、
  セルをエッジに沿って2つに分ける。どの節点もエッジに届かない所（角がセルの中央付近にあり、周りの
  壁の節点がぶら下がり節点かその親の所）は面取りが残る
- 厚さ方向に 1 セルの 2D のメッシュ（前後の面を `empty`）を作るときは、`fillThinGaps`・`fillThinWalls`・`thinCutCells` を 0 にする（どれも最大レベルを超えてセルを分割し、厚さ方向にも点が増える）。前後の面が格子の面と一致するよう、領域の厚さを `baseCellSize` に、細分化レベルを 0 にする
- skew>4 の境界面が少数残る（checkMeshでは "highly skew faces" として1項目失敗扱いになる可能性あり）
- レベル遷移が壁にかかる所のぶら下がり節点は表面へ投影するので壁の凹凸は出ないが、投影で
  八分木セルが壊れる所は取り消され、そこだけ最大0.3×最小セル程度のくぼみが残る
- 統合相手が見つからない小セルはそのまま残る（最小体積が小さくなる）
- メモリは 100 万セルあたり約 1.5〜2 GB 使う。狭い隙間の中に回転ゾーンの界面を置くと、セル数とメモリが急に増える（`meshDict_stator.json` は約 200 万セル・約 3.5 GB）
