# 更新履歴

cutmesh の版ごとの変更です。ドキュメントサイトのトップの「更新情報」と同じ内容です。版の付け方と meshDict の互換性は、マニュアルの「meshDict の互換性」を見てください。

## v2.14.0 (2026-12-26)

**レイヤーの端で大きさが急に変わるセル（[#158](https://github.com/mmer547/cutmesh/issues/158)）。** レイヤーの厚さを目標より薄くした所では、一番外のレイヤーのセルが、その外側のずっと大きなセルと接していました。厚さを薄くするのは、不正なセルのまわりで厚さを半分にしたときや、狭いすき間で厚さを抑えたときです。DrivAer（3 層）では、外側のセルとの体積比が 0.01 未満の面が 102 面ありました。simpleFoam は、速度の上限を外した直後に、こうした所から発散していました（後輪の上部とタイヤの接地部）。

- 102 面のうち 87 面は、レイヤーの面の中で押し出された点が 1 つだけの所でした。そこでは、レイヤーのセルが一点にとがった細いセルになります。
- すべての面で、厚さが目標より薄くされていました。

変更点：

- `addLayers.minVolumeRatio`（既定 0.05）：一番外のレイヤーのセルと外側のセルの体積比がこれ未満になる所では、目標より薄くしたレイヤーを付けません。
  - 目標は、狭いすき間による制限の前の厚さです。
  - 目標どおりの厚さのレイヤーは残すので、`yPlus` などで意図して薄くしたレイヤーは変わりません。
  - 判定は、レイヤーの妥当性を確かめる繰り返しの中で行います。
- `addLayers.minEndThickness`（既定 0.5）：レイヤーの面の中で押し出す点がその 1 点だけになり、厚さが目標のこの割合未満まで削られた点には、レイヤーを付けません。
- どちらも 0 にすると、これまでと同じになります。
- レイヤーを付けなかった点の数は、ログの `addLayers: no layers at wall points: ...` の行に出ます。

結果（DrivAer Fastback、3 層。`fillThinGaps`・`fillThinWalls`・`thinCutCells` は 0）：

| | v2.13.0 | v2.14.0 |
|---|---:|---:|
| 外側のセルとの体積比 < 0.01 の面 | 102 | 0 |
| 体積比 < 0.05 の面 | 1,423 | 0 |
| 非直交の最大 | 70.6° | 67.0° |
| レイヤーのある壁の面 | 92,609 | 89,403 |
| simpleFoam（教材の設定） | 270 反復で発散 | 1,000 反復まで計算 |

- v2.14.0 のメッシュでの 501〜1,000 反復の平均は、Cd 0.2712、Cl 0.0242 でした。
- 例題では、`tank_layers` だけが変わりました。全厚のレイヤーの点の割合は 97.5% から 97.1% です。ほかの 15 メッシュと、合成形状の 312 回は変わりません。

## v2.13.0 (2026-12-25)

**境界面ごとの STL で内部流れのメッシュを作る。** `domain` に、境界面ごとのファイルのリストを書けるようになりました。OpenFOAM の `constant/triSurface` によくある、`inlet.stl`・`outlet.stl`・`walls.stl` のように分かれた STL を、1 つにまとめずにそのまま使えます。

```json
"domain": ["inlet.stl", "outlet.stl", "walls.stl"]
```

- ファイルを合わせて閉曲面になるようにします。ファイルの境目の頂点は、同じ座標にしてください。1 つの STL に solid が複数あるときと同じに扱います。
- solid が 1 つのファイルは、ファイル名がパッチ名になります。拡張子と `.gz` は除くので、`inlet.stl` なら `inlet` です。ファイルの中の solid 名は使いません。solid は名前で数えるので、`solid ascii` のブロックが繰り返されていても 1 つです。
- solid が複数あるファイルは、solid 名がパッチ名になります。
- 同じ名前のパッチは 1 つにまとまります。名前を変えるときは、これまでどおり `patchNames` を使います。
- `cutmesh validate` は、空のリスト、見つからないファイル（`domain[1]` のように位置を示す）、二度書いたファイルをエラーにします。
- OBJ・VTK・gzip のファイルも混ぜて使えます。`--layers-only` は、リストのどのファイルが変わっても止まります。
- meshDict のスキーマとドキュメントサイトの meshDict エディターも、リストを受け付けます。エディターでは、ファイル名をカンマで区切って書きます。「STL を読む」で境界面ごとの STL を複数まとめて選ぶと、パッチ名（solid が 1 つのファイルはファイル名）と全体の大きさが出て、`domain` にリストが入ります。

1 つの STL を指す、これまでの書き方は変わりません。

## v2.12.0 (2026-12-24)

**openfoam.com の checkMesh が落とす面のピラミッド（[#158](https://github.com/mmer547/cutmesh/issues/158)）。** DrivAer（3 層のレイヤー）のメッシュを OpenFOAM v2606 の checkMesh にかけると、cutmesh が 0 と数えた面のピラミッドの反転が 21 面ありました。

- 面の中心の求め方が、OpenFOAM の 2 つの系統で違います。openfoam.org（cutmesh が使っていたもの）は三角形の面積ベクトルを法線に射影した符号つきの重みで、openfoam.com は各三角形の面積の大きさを重みにし、三角形の面はその重心を使います。
- 平らでない面では中心が違う点になり、一方では正しいピラミッドが、もう一方では反転します。

変更点：

- 品質の検査（`quality`）は、両方の中心で面の向き、ピラミッド、非直交性、歪度を計算し、悪いほうを採ります。`quality.nBadPyramidsOrg`・`nBadPyramidsCom` にそれぞれの数が出ます。
- レイヤーとセルの統合で使うセルの判定（`cells_bad`）も両方の中心で確かめるので、どちらかで反転するセルは作りません。
- 反転したピラミッドの面があると、警告 `mesh.facePyramids` を出し、`checks.checkMeshLimits.facePyramids` に数を書きます。`cutmesh check` は終了コード 2 になります。

結果：DrivAer の r3・r5 のメッシュで、checkMesh v2606 の失敗は 2 項目（ピラミッド、歪度）から 1 項目（歪度）になりました。合成形状の 312 回と例題の 16 メッシュは変わりません。

## v2.11.6 (2026-12-24)

**統合でできる、歪度の大きい内部の面（[#156](https://github.com/mmer547/cutmesh/issues/156)）。** 内部の面の歪度が checkMesh の上限 4 を超えるものは、どれも小さいセルの統合でできていました。統合の前のピースには、上限を超える面はありません。

- 小さいピースを統合すると、セルの中心がずれ、そのセルの面が隣のセルから見て歪みます。
- 例：`cube_rotated` の 27 分割の 5.2、`thin_channels` の 4.14・4.17、`tank_tilted` の 6.85。

統合の判定そのものに歪度の検査を足すと、統合の流れがずれます。たとえば 12 分割の傾けた立方体では、別のピースが相手を失って壁際の薄いセルとして取り除かれ、稜線が欠けました。そこで、統合はこれまでどおりに行い、そのあとで直します。

- 統合したセルのうち、内部の面の歪度が 4 を超えるものを探します。見つかったら、統合したピースを新しいものから順に 1 つ外してみます。
- 採るのは、外したあとのセルが妥当で上限（歪度 4、`mergeMaxNonOrtho`）を守り、外したピースが上限を守れる別の相手に統合できるか、単独で妥当なときだけです。
- 妥当さは、面がセルの中心を見ること、四面体の判定、壁の面の歪度で確かめます。採れなければ元に戻します。
- ほかの統合は変わりません。処理は Rust（`rust/src/merge.rs`）で、ログの `merged N cut cells (...)` の行に、外したピースの数が出ます。

結果：

| ケース | 歪度 > 4 の面 |
|---|---|
| `cube_rotated` の 27 分割 | 1 → 0（PASS） |
| `thin_channels` の 17・27 分割 | 1 → 0（PASS） |
| `stepped_shaft` の 42 分割 | 2 → 0（PASS） |
| `cube_rotated` の 15 分割 | 2 → 1（残りは鋭い稜線の上の壁の面） |
| `tank_tilted`（`benchmark/suites/large.json`） | 3 → 1（v2.11.2 より前は 11） |
| `tilted_1m`・`tilted_8m`（`scale.json`） | 4 → 1、11 → 7 |

- 変わったメッシュは、合成形状の 12 解像度・312 回のうち 8 つで、悪くなったものはありません。
- 例とショーケースの 16 のメッシュ（ローター・ステーターの 2 例を含む）は、バイト単位で同じです。
- 残る `star_prism` のとがりの壁の面などは、#156 に残します。

## v2.11.5 (2026-12-23)

**解像度の CI の判定漏れ（[#148](https://github.com/mmer547/cutmesh/issues/148)）。** `benchmark/resolutions.py`（v2.10.0）は、次の場合にも終了コード 0 でした。

- スイートのケースの結果がない、または SKIP のとき。
- 止まるべき負例（strictInput でエラーになる `dirty_open_box_strict`）が成功したとき。

結果にある所見だけを見ていて、スイートが求めることを調べていなかったためです。今は次の場合を回帰とします（終了コード 1）。

- ケースの結果が、どの解像度でもちょうど 1 つでない（ない、重複）か、SKIP のとき。
- 結果の状態が、ケースの `statuses`（許す状態。`dirty_open_box_strict` は ERROR だけ）にないとき。
- 拒否されるべきケース（`expect: "reject"`）が PASS したとき。

CI の開発用の道具の変更で、cutmesh の動作とメッシュは変わりません。

## v2.11.4 (2026-12-23)

**セルより薄い固体の壁が、ほかの壁に付く角のリーク（[#144](https://github.com/mmer547/cutmesh/issues/144)）。** 合成形状 `thin_walls`（厚さ 0.004 のひれ）で、ひれがほかの壁に付く角に、壁越しのリークが 2 本ずつ残っていました。

- 17 分割：ひれが箱の上面に付く所。
- 39・42 分割：ひれの先端が床に付く所。

どちらも、ひれの中の固体の頂点（片側の壁から 0.0005）が片側に寄せられ、向こう側のセルでひれが消えていました。原因は 3 つでした。

- **面ごとの判定。** 薄い壁の処理（固体の頂点を、セルが失うときに壁の真ん中へ動かす）はセルごとに判定していました。上面の角のセルは別の面に固体の頂点が残るので、この処理が働きませんでした。今は、両側の頂点を持つセルの面が、寄せたあとに固体の頂点を失うときにも働きます。
- **平面の上での厚さ。** その頂点は箱の上面と同じ平面の上にあり、壁の厚さを測る点がすべてその平面に乗るので、内か外かが決まらず、厚さが無限大になっていました。厚さが求まらない固体の頂点は、わずかに（セルの 1/1000）ずらした点で測り直します。
- **特徴線の帯。** 床の角の頂点は、面に寄せる前に、ひれの縁（特徴線）に寄せられていました。「2 本の特徴線の間の細い帯の上の頂点は寄せない」判定（#101）は、向こうの縁が寄せる範囲の中にあるときだけ働きます。固体がセルより薄い所では、範囲をセルの大きさまで広げました。

結果と影響：

- `thin_walls` の 17・39・42 分割はリークがなくなり、PASS になりました。
- 変わったメッシュは `thin_walls` の 9 つ（12 解像度のうち）だけです。品質の値は、ほぼ同じです。
- 例とショーケースの 16 のメッシュと、ほかの合成形状は、バイト単位で同じです。

## v2.11.3 (2026-12-23)

**非直交が checkMesh の上限を超えるカットセルを統合の候補に（[#144](https://github.com/mmer547/cutmesh/issues/144)）。** 隙間 0.5 mm のローター・ステーターの例（`examples/stirred_tank/meshDict_stator.json`）は、最大非直交が 72.5° で、70° を超える面が 20 ありました（v2.11.0 から警告 `quality.checkMeshLimits`）。

- どれも、隙間の中の、小さくないカットセルどうしの面です。セルは格子のセルの 0.6〜1.1 倍の大きさでした。
- 小さいセルの統合は、格子のセルの `mergeRatio`（0.25）倍未満のセルと凸でないセルだけが対象なので、このセルは残っていました。

統合の前に、checkMesh の上限 70° を超える面を持つカットセルを探し、統合の候補に加えます。統合は、これまでどおり、統合したセルが妥当ですべての面の非直交が `mergeMaxNonOrtho`（既定 65°）以内のときだけ採られます。候補を探す計算は Rust（`_core.nonorth_pieces`）です。候補の数は、ログの `merged N cut cells (...)` の行に出ます。

- 隙間 0.5 mm の例：最大非直交 72.5° → 67.9°、70° を超える面 20 → 0、警告なし。最大歪度は 3.98 のまま、セル数は 20 減りました。
- 合成形状：`star_prism` の 27 分割で、70° を超える面が 3 → 0 になりました（最大 71.3° → 69.9°）。
- 変わるメッシュ：統合の前にこうした面を持つセルがあったメッシュです。
  - 合成形状の 12 解像度・312 回のうち 27。最大非直交はどれも同じか下がり、歪度が 4 を超える面の数と判定は変わりません。
  - 例とショーケースの 16 のうち、隙間 0.5 mm の例と `helical_coil`（3 セル多く統合、品質は同じ）。

## v2.11.2 (2026-12-23)

**多角形の壁の角の、歪度の大きい壁の面（[#144](https://github.com/mmer547/cutmesh/issues/144)）。** 多角形で近似した曲面（ファセットの円柱など）を切ったセルの角に、隣のファセットに乗った小さな壁の三角形ができることがあります。

- その面はセルの中心から見て大きくずれ、checkMesh の歪度の上限 4 を超えていました。`tank_tilted`（`benchmark/suites/large.json`）のシャフトでは 15.4 です。
- 隣の大きい壁の面と約 12° 折れているので、同じ平面の壁の面をまとめる処理（`mergeWallFaces`、許容 5°）から外れていました。

壁の面の歪度が 4 を超えるときだけ、その面を、同じセル・同じパッチで辺を共有する隣の壁の面とまとめます。採るのは、まとめた面の歪度が 4 未満になり、2 つの面の折れが 30° 以内（各面がまとめた面から 15° 以内）のときだけです。まとめた数は、ログの `wall faces: N faces skewed over 4 joined to a wall face of their cell` に出ます。

| ケース | 歪度 > 4 の面 | 最大の歪度 |
|---|---|---|
| `tank_tilted`（32 万セル） | 11 → 3 | 15.4 → 6.85 |
| `tilted_1m`（98 万セル） | 10 → 4 | 12.7 → 8.12 |
| `tilted_8m`（830 万セル） | 16 → 11 | 5.9 → 5.9 |

- 残る面の多くは内部の面です。内部の面を直すにはセルの統合か頂点の移動が要るので、この修正の対象外です（合成形状の残りもそうです）。
- 調べるのは壁の面を 2 つ以上持つセルだけです。`tilted_8m` で、この段階は 1.4 秒（約 1 割）長くなります。段階のピークメモリは 5.59 → 5.64 GB、プロセスのピークは変わりません。
- 例とショーケースの 16 のメッシュ、合成形状の 12 解像度・312 回はバイト単位で同じです。
- ローター・ステーターの例は、メッシュも時間も変わりません（16 コア、隙間 1 mm は 6.7 秒、0.5 mm は 21 秒）。

## v2.11.1 (2026-12-22)

**壁際の小さいセルの組を取り除く（[#144](https://github.com/mmer547/cutmesh/issues/144)）。** 壁際の小さいセルの組（警告 `mesh.wallPockets`、v2.4.1 から）は、ソルバーで圧力が極端な値になることがあります（[#111](https://github.com/mmer547/cutmesh/issues/111)）。合成形状を解像度を変えて作ると、`cube_rotated` の 30・36・42・48 分割と `star_prism` の 42 分割で出ていました。

- たとえば `cube_rotated` の 36 分割では、小さいセル（隣の 0.2 %）の隣が、大きいセルと、もう 1 つの小さいセルでした。そのもう 1 つは壁際の薄いセルとして取り除かれ、小さいセルは大きいセル 1 つとだけつながって残っていました。
- 小さいセルを統合しようとしても、統合したセルが妥当でなくなるので、統合できませんでした。

壁際の薄いセルを取り除いたあとに、統合できずに残った小さいセルの組を調べます。組の外でつながるセルが 1 つだけで、組の体積の合計がそのセルの 1/100 未満（警告と同じ比）なら、薄いセルと同じように取り除きます。その面は相手のセルの壁になります。ただし、相手と共有する面の点が STL から 0.4 セル以内のとき（壁を凹ませないとき）だけです。ログの `removed N invalid wall slivers` の行に、そのうち組として取り除いた数が出ます。

- 合成形状の 5 つのメッシュで組がなくなり、どれも PASS になりました。セル数は 1〜4 個減り、STL との体積の差は 10⁻⁶ ほどのままです。
- `scale` の `tilted_8m`（約 830 万セル）でも、3 組（4 セル）がなくなりました。
- 変わったメッシュは、組が出ていたものだけです。合成形状の 12 解像度・312 回の残りと、例とショーケースの 16 のメッシュは、バイト単位で同じです。
- ローター・ステーターの例は、メッシュも時間も変わりません（16 コア、隙間 1 mm は 6.7 秒、0.5 mm は 21 秒）。

## v2.11.0 (2026-12-22)

**checkMesh の上限を超える面の警告（[#144](https://github.com/mmer547/cutmesh/issues/144)）。** OpenFOAM の checkMesh の上限（非直交 70°、歪度 4）を超える面があっても、`meshQuality` を書かなければ、これまでは警告なしの `ok` でした。

- 隙間 0.5 mm のローター・ステーターの例（`examples/stirred_tank/meshDict_stator.json`）は、最大非直交が 72.5° で、70° を超える面が 20 あります。
- 合成形状を解像度を変えて作ると、歪度が最大 5.2 になるものもあります（`benchmark/resolutions.py`）。

`mesh` と `check` は、`meshQuality` が決めていない上限を超える面があれば、警告 `quality.checkMeshLimits` を出します。悪い 3 面の値と位置も示します。`meshQuality` が決めた上限は、これまでどおりその基準（`quality.criteria`）として扱います。

- JSON の結果に `checks.checkMeshLimits` を加えました。上限ごとの超える面の数 `over`、悪い 3 面の値と位置 `worst`、`meshQuality` が決めていない上限 `checked` です。
- 警告なので、終了コードは変わりません（0）。状態は `warn` になります。上限を超えても止めたくないケースは、許す上限を `meshQuality` に書いてください。止めたいケースは、これまでどおり `meshQuality` の `"onViolation": "error"` を使います。
- 公開の例で新しく警告が出るのは、上の `meshDict_stator.json` だけです。
- メッシュは変わりません（`same_mesh.py` で 16 のメッシュがバイト単位で同じ）。

## v2.10.1 (2026-12-22)

**セルより薄い固体の壁の先端の閉じないセル（[#144](https://github.com/mmer547/cutmesh/issues/144)）。** 合成形状 `thin_walls`（厚さ 0.004 のひれ）を 17 分割（ひれはセルの約 1/4）で作ると、ひれの先端で閉じないセルが 2 個（`mesh.openCells`、対にならない辺が 6 本ずつ）、壁越しのリーク 4 本、STL から最小セル 8 個分離れた境界面が出ていました。

- 先端では、細かいセルの隣の粗いセルの面が、ひれの手前の壁のすぐ外の固体の頂点と、向こうの壁の外の流体の頂点の間で、ひれを横切ります。
- レベルセットを補間した交点はひれの中にでき、STL の最近点に移すと、向こうの壁ではなく手前の壁へ、辺の外に出ていました。
- 同じ線を手前で横切る細かいセルの面にも、同じ位置に別の点ができ、2 つのセルの辺が対にならず、粗いセルではひれが消えていました。

切断でできた点の最近点が元の辺の外（辺の長さの 1 % より外）に出るときは、辺が STL と交わる点（補間した点に一番近いもの）に置きます。辺が交わらなければ、補間した点のまま残します。

- `thin_walls` の 17 分割では、閉じないセルと離れた境界面がなくなり、リークは 4 本から 2 本になりました。
- 残る 2 本は先端ではなく、ひれが箱の上面に付く所です（境界面の上の固体の頂点が、ひれの片側に寄せられる）。39・42 分割の先端と床の角のリーク（切断の特徴線の点が、ひれの向こうの縁に置かれる）とあわせて、別の原因として #144 に残します。
- 変わったメッシュは、合成形状の 12 解像度・312 回と、例とショーケースの 16 のうち、`thin_walls` の 17 分割だけです。ほかはバイト単位で同じです。
- ローター・ステーターの例（16 コア、3 回の最短）は、隙間 1 mm が 7.44 → 7.32 秒、0.5 mm が 23.17 → 23.20 秒、ピークメモリは 0.95 GB と 3.05 GB で変わりません。

## v2.10.0 (2026-12-22)

CI と開発用の道具の変更です。cutmesh の動作とメッシュは変わりません。v2.9.1 の見直しで見つかった不具合の多くは、CI の条件が 1 つに固定されていたために見逃していたものでした（[#145](https://github.com/mmer547/cutmesh/issues/145)）。

**解像度を変えて確かめる（[#145](https://github.com/mmer547/cutmesh/issues/145)）。** `benchmark/resolutions.py` は、合成形状のスイート（26 ケース）を 12〜48 分割の 12 通りの解像度で作り、所見（警告のコード、checkMesh の上限を超える面（非直交 > 70°・歪度 > 4）、壊れたメッシュ、STL との体積の違い、失敗）を調べます。許すのは、スイートのケースの `allow`（形の性質で出るもの。2 つの離れた球の `fluid.separateRegions` など）と、`benchmark/resolutions_known.json` の既知の問題（それを直す issue つき）だけで、ほかの所見があれば終了コード 1 です。既知の所見が出なくなったら、一覧から消すよう表示します。CI（`.github/workflows/resolutions.yml`）が、プルリクエストと main への push ごとに 3 組に分けて実行します。今の版で既知の問題は 17 件（5 ケース）で、どれも [#144](https://github.com/mmer547/cutmesh/issues/144) で直します。#144 に挙げていなかった、`thin_walls` の 39・42 分割の壁越しのリークも見つかりました。

**依存と Python の版（[#145](https://github.com/mmer547/cutmesh/issues/145)）。** 試験の CI に 2 つのジョブを加えました。最新の Python と全パッケージの最新版のジョブ（新しい版が cutmesh を壊したら分かる。manifold3d 4.0.0 で外部流れが落ちたのは、これまで気づけませんでした）と、`pyproject.toml` がうたう一番古い Python 3.9 とその最新版のジョブです。これまでの版を固定したジョブ（Linux・Windows、Python 3.11）はそのままです。手元で、Python 3.14・NumPy 2.5.5・SciPy 1.18.1・manifold3d 4.0.0 と、Python 3.9.25・NumPy 2.0.2・SciPy 1.13.1・manifold3d 4.0.0 で全試験が通ることを確かめました。

**時間とメモリの比較（[#133](https://github.com/mmer547/cutmesh/issues/133)）。** `benchmark/same_mesh.py` は、メッシュの比較のあとに、各ケースの `cutmesh_report.json` から時間・セル数・ピークメモリ・段階ごとの時間を集め、base と head の表にします（`OUT/timings.md`、CI ではジョブの Summary）。全体が 1.25 倍かつ 2 秒以上、段階が 1.5 倍かつ 1 秒以上遅いケースや、ピークメモリが 1.2 倍かつ 0.1 GB 以上多いケースは、順序を逆にして（head を先に）もう一度作り、それでも当たれば警告にします。時間は共有のランナーでぶれるので、終了コードはこれまでどおりメッシュの比較だけで決めます。メッシュを作る回数は、印の付いたケースのほかは増えません。

**GitHub Actions の版。** Node.js 20 の廃止に向けて、`actions/checkout` を v7、`actions/setup-python` を v7、`actions/upload-artifact` を v7、`actions/download-artifact` を v8、`softprops/action-gh-release` を v3 に上げました（どれも Node.js 24）。

**基準値の作り直し（[#145](https://github.com/mmer547/cutmesh/issues/145)）。** 2026 年 11 月のままだった `benchmark/baselines/` の `synthetic`・`showcase`・`wheel_gaps`・`large`・`scale` と、品質ゲートの基準 `baselines/gate/` を、v2.9.1 のメッシャー（`d7204b4`）で作り直しました（16 コア Ryzen AI MAX+ 395、Windows）。gate の基準にも `nVolRatio05` が入りました。`local`（手元のファイルがない）と `drivaer_settings`（Linux で作った基準）はそのままです。

## v2.9.1 (2026-12-21)

不具合の修正です。これまで警告なしで作れていたメッシュは変わりません。

**manifold3d 4.0 で、閉じていない物体の `externalFlow` が落ちていた（[#141](https://github.com/mmer547/cutmesh/issues/141)）。** manifold3d 4.0 は、閉じていない物体に例外 `ManifoldError` を出すようになりました（3.x までは状態で返していた）。これを受け止め、3.x と同じように、`"method": "auto"` なら塗りつぶしに切り替え、`"boolean"` なら原因を示すエラーにします。

**消えた solid の警告（[#142](https://github.com/mmer547/cutmesh/issues/142)）。** 物体の面がメッシュから消えても、警告なしの `ok` で終わることがありました。次の 2 つを警告します。

- `fluid.bothSides`: 流体が solid の両側にある（大きな穴から流体が物体の中に入った、`insidePoint` や `externalFlow.seed` を物体の中に置いた）。solid の面積の 2 % 以上で、両側にセル 1 つ分以上の空きがあるときに出します。メッシュを作る前に分かるので、`cutmesh validate` でも出ます。
- `boundary.solidLost`: 流体に接しているのに、メッシュで面を 1 つも得なかった solid（セルより小さい）。ほかの物体の中にある solid や、`seed` で取り除いた領域の solid は警告しません。

**形状より大きいセル（[#143](https://github.com/mmer547/cutmesh/issues/143)）。** 流体に入るセルが 1 つもないと、想定外の失敗（exit 3）で落ちていました。`baseCellSize` を名指すエラー（exit 1）にし、最小セルが形状の外形より大きいときは警告 `size.cellsLargerThanDomain` を出します（`cutmesh validate` でも）。

**`autoGapRefinement` の既定の最大レベル（[#134](https://github.com/mmer547/cutmesh/issues/134)）。** 既定値（`surfaceRefinement` の最大 + 2）に、`surfaceRefinement` の存在しない solid 名とコメント（`_` や `//` で始まるキー）も数えていました。名前の間違いで最小セルが小さく表示され、文字列のコメントでは exit 3 で落ちていました。どちらも数えません。

ドキュメントのトップページのクイックスタートに、Rust 拡張が「任意」と残っていたのを直しました（v2.5.0 から必須で、`pip install` でビルドされる）。詳細ガイドの表に `addLayers.yPlus` を加えました。

## v2.9.0 (2026-12-21)

**`autoGapRefinement` の高速化（[#130](https://github.com/mmer547/cutmesh/issues/130)）。** 狭い隙間を探すために壁の三角形を最長辺で二分割して重心を取る処理（`mesher._interior_samples`）を、NumPy（1 スレッドで、段ごとに全部の三角形の配列を作り直す）から Rust に移し、三角形ごとに並列にしました（大きな三角形は半分ずつも並列）。点は同じ計算で同じ値になり、順番だけが三角形ごとになります。点は細分化の元にする前に並べ直すので、メッシュは変わりません（例とショーケースの 16 のメッシュはバイト単位で同じです）。この開発機（4 コア）のローター・ステーターの例で、`examples/stirred_tank/meshDict_stator_1mm.json`（隙間 1 mm、約 60 万セル）は autoGapRefinement が 4.1 秒から 1.4 秒、全体が 23.7 秒から 20.8 秒、`meshDict_stator.json`（隙間 0.5 mm、約 200 万セル）は 7.2 秒から 2.4 秒、全体が 72.5 秒から 66.0 秒です（3 回の最短）。プロセスのピークメモリは変わりません。隙間の幅の測定（光線による内外判定）は、結果を変えずに速くする方法がないので変えていません。

**ローター・ステーターの例を開発時の確認に（[#130](https://github.com/mmer547/cutmesh/issues/130)）。** 隙間 0.5 mm の例（`meshDict_stator.json`）を、メッシュが変わらないことを確かめる `benchmark/same_mesh.py`・`same_threads.py` と、OpenFOAM の checkMesh をかける `check_openfoam.py` の対象（CI）に加えました。隙間 1 mm の例はこれまでどおり対象です。変更ごとに、この 2 つの例の時間・メモリ・品質も確かめます。

## v2.8.0 (2026-12-19)

**メッシュ生成の本体を段階ごとの関数に（[#120](https://github.com/mmer547/cutmesh/issues/120)）。** 約 1,660 行の 1 つの関数だった `cutmesh.mesher.generate` を、ログの順の 14 の段階（入力、細分化の元、八分木、セル、レベルセット、スナップ、分類、STL のカット、ゾーンのカット、ゆがんだセル、統合、番号付け、組み立て、仕上げ）の関数 `_stage_*` に分けました。段階の間で受け渡すものは `_StageData` にまとめ、各段階の最初に、読むもの（`use`）と取り出すもの（`take`：その段階で変えるもの、以後の段階が読まないもの）を、最後に以後の段階へ残すもの（`put`）を書きます。どの段階が何を使い、何を次へ渡すかがコードから読めるようになり、途中からのやり直しを広げる準備にもなります。各段階の処理はそのまま移したので、メッシュは変わりません（例とショーケースの 15 のメッシュはバイト単位で同じで、1・2・4 スレッドでも同じです）。時間は変わらず、メモリは少し減りました。この開発機（4 コア）の `examples/stirred_tank/meshDict_stator_1mm.json`（約 60 万セル）で、時間は 17.3 秒と 17.0 秒（3 回の最短）、プロセスのピークメモリは 1.37 GB から 1.25 GB です（段階が取り出した配列は、その段階が終わると解放されます）。`meshDict_layers.json` は 2.8 秒・0.46 GB で変わりません。

**閉じないファイル（[#120](https://github.com/mmer547/cutmesh/issues/120)）。** AMI の `MRFProperties` を読む所でファイルを閉じていませんでした。`with` で開き、閉じます。試験の中の閉じないファイルもなくし、CI は試験を `-W error::ResourceWarning` で走らせて、閉じないファイルの警告が出ると失敗にします（これまでは試験の実行で 124 回出ていました）。

## v2.7.1 (2026-12-19)

**無視される項目が最小セルを決めていた（[#124](https://github.com/mmer547/cutmesh/issues/124)）。** `autoGapRefinement` のリストの項目、`distanceRefinement` の項目、`featureRefinement` のキーのうち、STL の solid を 1 つも名指さないもの（綴りの誤りなど）は、警告 `meshDict.unknownSolid` のとおり細分化には使われませんが、その `maxLevel`・レベルが最大レベルと最小セル幅の計算に残っていました。そのため、ログの `max level`・`smallest cell`、`cutmesh validate` の `input.maxLevel`・`input.smallestCell` と、最小セル幅で割る診断（`checks.boundaryDistance.smallestCells` など）が、同じメッシュでも変わりました（報告の例では最小セル幅が 7.8 mm から 0.49 mm、`smallestCells` が 1.4 から 23）。こうした項目は最大レベルからも除き、その項目がないときと同じ結果にします。solid を 1 つでも名指す項目は、これまでどおり数えます。警告は変わりません。例とショーケースのメッシュは変わりません。

## v2.7.0 (2026-12-17)

**境界層の時間とメモリ（[#119](https://github.com/mmer547/cutmesh/issues/119)）。** 境界層を付ける段階を速くしました。この開発機（4 コア）で、公開ベンチマークの `tank_layers`（`benchmark/suites/large.json`、46 万セル）の境界層の段階は 8.9 秒から 4.4 秒に、DrivAer の半車体（約 370 万セル、3 層）の層は 67 秒から 26 秒になりました。層の段階のピークメモリ（読み込んだメッシュを含む）も、DrivAer で 6.7 GB から 5.5 GB に下がりました。メッシュは変わりません（同じ計算を、要る所だけで行います。例とショーケースの 15 のメッシュはバイト単位で同じで、1・2・4 スレッドでも同じです）:

- 妥当性の繰り返しは、動きうる点（壁の点と内部の点の帯）を持つセルとその周りの面だけを、それだけに付けた番号で検査します（これまでは毎回メッシュ全体の大きさの配列で組み立てていました）。動かない面の幾何は最初に一度だけ計算します。
- 層のセルの面の組み立て、狭い隙間の幅、凹んだ角ですべる点の候補と各回の押し出し、厚さの漸減を Rust に移しました。セルの検査は、入力の配列を複写せずに読みます。
- 内部の点の帯は壁の近くの辺だけから作ります。近い壁の点の統合と、縮める壁の点の検索も、関係するセルと面だけで行います。

**段階ごとのピークメモリ（[#119](https://github.com/mmer547/cutmesh/issues/119)）。** JSON の結果に `memory` を加えました。プロセスのピーク `peakGB` と、`timings` の段階ごとのピーク `stagePeakGB`（GB）です。段階がプロセスのピークを上げたときは正確な値、ほかは 0.05 秒ごとに測った常駐メモリの最大です（Linux・Windows。macOS ではピークを上げた段階だけ）。ログの段階の行の `peak` も段階ごとの値になりました。これまではプロセスのそれまでのピークで、macOS では単位を間違えていました。`tank_layers` では、ピーク 1.12 GB は境界層の段階で、次が面とゾーンの番号付けの 1.02 GB です。

**層の時間の内訳（[#119](https://github.com/mmer547/cutmesh/issues/119)）。** JSON の結果の `layers` に、層の時間の内訳 `seconds` と繰り返しの回数 `iterations` を加えました。内訳は、繰り返しの前 `setup`、妥当性の繰り返し `iterations`、層を付けたメッシュの組み立て `result` です。ログの `addLayers:` の最後の行にも内訳が出ます。繰り返しの各行には、検査したセルの数とその回の時間が出ます。

## v2.6.0 (2026-12-17)

**領域ごとの `gapLevel` の変換（[#122](https://github.com/mmer547/cutmesh/issues/122)）。** `cutmesh convert` と `--snappy` は、`refinementSurfaces` の `gapLevel` を 1 つの全体の `autoGapRefinement` にまとめていました。領域ごとに違う値を書くと、最後に読んだ領域の `cellsAcross` と一番大きい `maxLevel` の組になり、STL の solid の順を変えただけで結果が変わりました（どの領域にもない組になることも）。また、`gapLevel` を書いていない面の壁も細分化していました。`autoGapRefinement` に、項目ごとにそのパッチの壁だけを細分化するリスト `[{"patches": [...], "cellsAcross": n, "maxLevel": L}, ...]` を加え、変換は領域ごと（なければ面の値）の `gapLevel` をそのパッチの項目にします。項目は `cellsAcross`・`maxLevel` の順に並べ、STL の順によりません。`gapLevel` の min は変換せず、ノートに書きます。これまでの `true` とオブジェクトの書き方は、同じ意味でメッシュも変わりません。

## v2.5.0 (2026-12-17)

**閉じていないセル（[#118](https://github.com/mmer547/cutmesh/issues/118)）。** 面がセルを閉じていないセルを探し、警告 `mesh.openCells` を出します。JSON の結果の `checks.openCells` に、数、閉じ具合 |ΣS<sub>f</sub>|/Σ|S<sub>f</sub>| が 1e-6 を超えるもの `geometric`（checkMesh が `Open cells` とするもの）、面は数値的にはセルを閉じるが面の辺が対にならないもの `topological`、最大の閉じ具合、悪い順に 10 個までのセル番号・閉じ具合・対のない辺の数・位置を出します。`quality.nOpenCells` も加えました。`meshQuality` があれば、閉じ具合が 1e-6 を超えるセルは基準違反です（`onViolation: "error"` で終了コード 2）。`cutmesh check` も、それがあれば終了コード 2 です。DrivAer の半車体（約 370 万セル）では、層を付けたあとに 6 個（閉じ具合は最大 4e-2）と、層の前からの 1 個がありました。どちらも直しました:

- 層: 2 つの壁が辺で接する所（境界の辺を 3 枚以上の境界面が共有する所）で、層の側面が辺の向こうの面を取り違え、層のセルに面が欠けていました。そうした辺の点には層を付けません（ログの `addLayers: N boundary edges of more than two faces` の行。DrivAer では 39 辺の 71 点）。
- 線につぶれた面（v2.4.0 から取り除く面）を取り除いたあと、その線の上の点が、同じセルの別の面の辺に入っていませんでした（面は数値的にはセルを閉じるが、辺が対にならない）。線の上の点を、その辺を持つ面に入れます。

ほかのメッシュは変わりません（例とショーケースの 15 のメッシュはバイト単位で同じ）。

**変換で落ちていた領域ごとの曲率の設定（[#117](https://github.com/mmer547/cutmesh/issues/117)）。** `cutmesh convert` と `--snappy` は、`refinementSurfaces` の `regions` の中の `curvatureLevel` を読まず、変換のノートにも出していませんでした。領域の値を、その領域のパッチの `curvatureRefinement` にします（面の値より優先。snappyHexMesh と同じ）。領域にも面にもある、ほかの変換しないキー（`gapMode`・`blockLevel` など）は、変換のノートと警告 `convert.notConverted` に出します。領域の `gapLevel` も面の `gapLevel` と同じく `autoGapRefinement` にします。

**Rust 拡張が必須に。** Rust 拡張 `cutmesh._core` がないと（または別の版のソースからビルドした拡張だと）、`cutmesh` のコマンドはビルドの方法を示すエラーで止まります。wheel には入っているので、pip で入れた場合は何も変わりません。Rust がないときに使っていた Python/NumPy の代替の処理と、環境変数 `CUTMESH_NO_RUST` はなくしました。代替の処理は 100 倍以上遅く（v0.6.0 での計測）、Rust の処理と同じメッシュになることも試験されていませんでした（Python 3.9 で Rust なしに試験を流すと、失敗が 5 件ありました）。メッシュは変わりません。

## v2.4.1 (2026-12-16)

**壁際の小さいセルの組の検出（[#111](https://github.com/mmer547/cutmesh/issues/111)）。** 層を付ける前のメッシュで、壁に接する小さいセル（隣の一番大きいセルの体積の 1/100 未満）の組のうち、流体の残りと 1 つのセルだけでつながるものを探し、警告 `mesh.wallPockets` を出します。JSON の結果の `checks.wallPockets` に、組の数と、体積比の小さい順に 10 組まで、セル番号（書き出したメッシュの番号）・つながるセル `joinedTo`・体積比 `volumeRatio`・パッチ・位置を出します。DrivAer の半車体（約 370 万セル）では、後輪の側面で圧力が極端な値になった 2 セルの組（体積比 0.19%）を含む 3 組が見つかりました。その位置を囲む `refinementRegions` で細かくするとその組はなくなりますが、ほかの所のメッシュも変わり、別の組ができることがあります（どのセルが残るかは小さいセルを結合する順によります）。メッシュは変わりません。

**層の厚さの比の詳細（[#111](https://github.com/mmer547/cutmesh/issues/111)）。** `layers.thicknessRatio` に、比が 10・100・1000 を超える面の数 `over`（パッチごとにも）と、比の大きい 10 面 `worst`（比、位置、パッチ、外のセルと一番外の層のセルの番号、それぞれの厚さ、体積比）を加えました。ログの厚さの比の行にも面の数が出ます。大きい比は、層が途切れる所（面の一部の頂点だけに層がある所）の薄いくさび形の層のセルでも出ます。

## v2.4.0 (2026-12-15)

**閉じていない STL（[#97](https://github.com/mmer547/cutmesh/issues/97)）。** `insidePoint` に流体の中の点を与えると、穴や面の間の隙間がある `domain` の STL でもメッシュを作ります。その点から STL を越えずに流体を塗って内外を決めます（これまでは光線の交差の偶奇で決めるため、穴があると内外を間違えることがありました）。塗りには STL の近くだけを各 solid の `surfaceRefinement` のレベルのセルまで細かくした専用の八分木を使い、そのセルの約 1.5 倍より小さい穴は閉じたものとして扱います（切断は穴の上を通り、穴の隣の頂点は穴の縁に移ります）。それより大きい穴から塗りが面の外へ出たときは、エラー `insidePoint.leak`（終了コード 1）で止まり、穴の近くの点（`at`）と、点から面の外までの経路（`CASE/cutmesh_hole_path.vtk`、`file`）を示します。`cutmesh validate` でも分かります。開いた辺は警告にせず、体積チェックは省きます。閉じた STL に `insidePoint` を与えても、メッシュは与えないときと同じです。与えなければこれまでと同じです。

**穴のある物体の外部流れ（[#97](https://github.com/mmer547/cutmesh/issues/97)）。** `externalFlow` の物体を取り除く方法 `method` を加えました。`fill` は、箱の面と物体の三角形を箱で切り取ってそのまま使い、`seed` から面を越えずに流体を塗ります（`insidePoint` と同じ塗り）。物体は閉じていなくてよく、manifold3d も要りません。流体は `seed` を含む領域だけで、物体の中や物体どうしの重なりは流体になりません。既定の `auto` は、manifold3d があり物体がすべて閉じていればこれまでどおりブール演算（`boolean`）、そうでなければ `fill` です。閉じた物体と manifold3d でのメッシュは変わりません。`cutmesh convert` と `cutmesh mesh --snappy` は、`locationInMesh` の周りで閉じていない面も、外部流れなら `fill` の物体として変換します（これまでは変換しませんでした）。`seed`（と `insidePoint`）は面から塗りのセル 1 つより近くてもかまいません（面を越えずに届く近くのセルの側になります。モーターバイクのチュートリアルの `locationInMesh` は地面から 0.43 m で、地面の塗りのセル 1 m より近い）。CI の snappyHexMesh のチュートリアルにモーターバイク（`incompressible/simpleFoam/motorBike`）を加えました（約 137 万セル。バイクの板がセルより薄いところで警告 `leak.throughWall` が出ます）。

**曲率による細分化（[#97](https://github.com/mmer547/cutmesh/issues/97)）。** `curvatureRefinement` に `[{"patches": [...], "angle": 角度, "maxLevel": L}]` を書くと、曲がった面を、1 セルで面の向きが `angle` 度より大きく変わらないレベル（上限 `maxLevel`、下限は各 solid の `surfaceRefinement`）まで細かくします。半径 R の面では、セルの幅が R × angle [rad] 以下になる最も低いレベルです。曲率は三角形ごとに辺の二面角から見積もり（円筒・球の面で半径の逆数）、`featureAngle` 以上の稜線は特徴線として数えません。選んだレベルと三角形の数はログの `curvature refinement:` の行に出ます。半径の違う曲面が混じる形で、全体を高いレベルにせずに、小さい半径の所だけを細かくできます。`cutmesh convert` と `cutmesh mesh --snappy` は、snappyHexMesh の `refinementSurfaces` の `curvatureLevel (numCells minLevel maxLevel distance)` を、角度 1/numCells ラジアン・上限 maxLevel の `curvatureRefinement` に変換します（min は面のレベルで、distance は変換しません。ログと `"//convert"` に記録）。

**点や線につぶれた面。** 切断で、面の頂点がすべて 1 点に集まる面や一直線に並ぶ面（面積がほぼ 0 で、歪度が非常に大きくなる）ができることがありました（細い部品の先端など）。こうした面は取り除き、その面の同じ位置の頂点は 1 つにまとめます（ログの `degenerate faces:` 行）。ほかのメッシュは変わりません。パッチ名に `%` などを含む `boundary` ファイル（snappyHexMesh のモーターバイクの `motorBike_frame:016%13` など）を `cutmesh check` が読み違えていたのも直しました。

新しいキーを書かなければ、点や線につぶれた面のあるメッシュのほかは変わりません（例とショーケースの 15 のメッシュはバイト単位で同じ）。

## v2.3.0 (2026-12-14)

**細分化の形（[#97](https://github.com/mmer547/cutmesh/issues/97)）。** `refinementRegions` に球（`sphere`）、円錐台（`cone`、`innerRadius1`・`innerRadius2` で中空）、線（`line`、折れ線から `radius` 以内）、閉じた STL の内側（`stl`）を加えました。`mode` で、形の中（`inside`、既定）のほかに形の外（`outside`）や形の面から `distance` 以内（`distance`、面の両側）も細かくできます。snappyHexMesh の `searchableSphere`・`searchableCone`・閉じた面と、`refinementRegions` の 3 つのモードに当たります。

**パッチ名の付け替え（[#97](https://github.com/mmer547/cutmesh/issues/97)）。** `patchNames` に `{"solid 名": "パッチ名"}` を書くと、solid の名前を変え、同じ名前にした solid を 1 つのパッチにまとめます。ほかのキーは変えた後の名前で書きます。`patchGroups`（`{"パッチ名": ["グループ名", ...]}`）はパッチをグループに入れ（boundary の `inGroups`）、`0/` の境界条件をグループ名で指定できるようにします。`keepEmptyPatches` を `false` にすると、面のないパッチを書きません（snappyHexMesh と同じ）。パッチの名前・型・グループは OpenFOAM の語（空白・引用符・`/`・`;`・括弧・`$`・`#` を含まない）でなければエラーです（boundary ファイルに書くため）。

**OBJ と VTK の入力（[#97](https://github.com/mmer547/cutmesh/issues/97)）。** STL のほかに、Wavefront OBJ（`.obj`。グループ `g`・`o` が solid）、レガシー VTK のポリデータ（`.vtk`。ASCII・バイナリ、5.1 の形式も。セルの配列 `region` の値 *n* が solid `region`*n*）、gzip で圧縮したファイル（`.stl.gz`・`.obj.gz` など。OpenFOAM の `constant/triSurface` によくある）を読みます。`domain`・`externalFlow.bodies`・`refinementRegions`・`rotatingZones`・`regions` のどれでも使えます。VTK の solid の名前は `patchNames` で付け替えられます。多角形の面は三角形に分けます（凹んだ多角形も形の内側だけで。自分と交差する多角形はファイルと行を示してエラー）。

**OpenFOAM の辞書の読み込み（[#97](https://github.com/mmer547/cutmesh/issues/97)）。** snappyHexMesh のケースから meshDict を作るための、OpenFOAM の辞書（`system/snappyHexMeshDict` など）の読み込み（`cutmesh.foamdict`）を加えました。コメント、入れ子の辞書とリスト、個数付きのリスト、正規表現のキー、変数（`$name`・`$..name`・`$:a.b`・`${name}`、辞書の展開 `$name;`）、`#include`・`#includeIfPresent`・`#sinclude` を読みます（ケースの中のファイルだけ。ファイル名の変数は `$FOAM_CASE` だけを展開し、環境変数は読みません）。`#includeEtc` は OpenFOAM のインストールがなくても読めるように中身を読まずに記録し、`#calc`・`#codeStream` などは、ファイルと行を示してエラーにします。下の `cutmesh convert` で使います。

**snappyHexMesh のケースから作る（[#97](https://github.com/mmer547/cutmesh/issues/97)）。** `cutmesh convert -case DIR` は、snappyHexMesh のケース（`system/snappyHexMeshDict`、`system/blockMeshDict`、`constant/triSurface` の表面）から meshDict を書きます。`cutmesh mesh -case DIR --snappy` は、変換とメッシュの生成を一度にします。パッチ名は snappyHexMesh と同じ（領域に付けた名前、なければ領域が 1 つの面は面の名前、ほかは `面の名前_領域の名前`）で、`inGroups` のグループも付けるので、`0/` の境界条件がそのまま使えます。基本セルの大きさと外部流れの箱（面のパッチ名と型も）は blockMesh から、`domain` か `externalFlow` かは `locationInMesh` から決めます。`refinementSurfaces`・`refinementRegions`（箱・円筒・球・円錐・面、3 つのモード）・`features`・`addLayersControls`・`meshQualityControls` の主な項目を変換し、対応のないものはファイルと行を付けてログと meshDict の `"//convert"` に並べます。境界やゾーンを変えるのに変換できないもの（バッフル、ほかの形、点の周りで閉じていない面など）は警告 `convert.notConverted` です。面のないパッチは snappyHexMesh と同じく書きません。辞書（`#include` するものも）と表面のファイルはケースの中のものだけを読みます（ケースの外を指すシンボリックリンクはエラー）。書き出す meshDict がシンボリックリンクなら書きません（`-o` で別のファイルを指定）。OpenFOAM のチュートリアルの 4 ケース（flange・simpleCarSolarPanel・sloshingCylinder・DTCHull）を、CI が毎回、実行時にイメージから取り出して変換・メッシュし、`checkMesh` とパッチ名を確かめます（`benchmark/check_snappy.py`）。

**平面でない対称面の警告。** symmetryPlane のパッチの面が平面から曲がっていると（物体やセルより薄い形が面に接したところ）、OpenFOAM はメッシュを読まずに止まります。`mesh` と `check` は OpenFOAM と同じ基準で調べ、警告 `boundary.symmetryPlaneNotPlanar` に面の数と位置を出します。

新しいキーを書かなければメッシュは変わりません（例とショーケースの 15 のメッシュはバイト単位で同じ）。

## v2.2.0 (2026-12-13)

**y⁺ から第一層（[#97](https://github.com/mmer547/cutmesh/issues/97)）。** `addLayers.yPlus` に `{"target": 目標の y⁺, "velocity": 流速, "length": 代表長さ, "nu": 動粘度}` を書くと、平板の乱流境界層の式（Schlichting の C<sub>f</sub>）から、壁に接するセルの中心が目標の y⁺ になる厚さで第一層を作ります。厚さは m で、`relativeSizes` によりません。`patchLayers` でパッチごとに変えられ、`{"target": 30}` のように一部だけ書くと残りは `addLayers` の値です。使った Re・C<sub>f</sub>・u<sub>τ</sub>・厚さはログと JSON の結果の `layers.yPlus` に出ます。`finalLayerThickness`・`firstLayerThickness` とは併用できません。Re が 10<sup>3</sup> 未満はエラーです。

**層の計測を JSON に（[#97](https://github.com/mmer547/cutmesh/issues/97)）。** JSON の結果の `layers` に、層が全厚・薄くした・なしの壁の点の割合（`coverage`、ログの `wall points with full thickness` と同じ）と、層の外のセルと一番外の層の厚さの比（`thicknessRatio`: 中央値・95 パーセンタイル・最大とその位置）を、全体とパッチごと（`patches`）に出します。ログにも厚さの比の行が出ます。

**層だけのやり直し（[#97](https://github.com/mmer547/cutmesh/issues/97)）。** `addLayers` のある実行は、層を付ける前のメッシュを `CASE/cutmesh_prelayers.npz` に残します。`addLayers` や `meshQuality` だけを変えたときは、`cutmesh mesh meshDict.json --layers-only` で表面の切断までを飛ばし、層だけを作り直せます。メッシュは、全部を作り直した場合とバイト単位で同じです。ほかの設定か STL の中身が変わっていると、エラー（終了コード 1）になります。`mergeMaxNonOrtho` を書かずに `meshQuality.maxNonOrtho` を変えたときも同じです（このときはセルの結合の限度にもなるため）。50 万セルの攪拌槽で層を 3 層から 4 層に変えると、11.1 秒が 7.7 秒になりました（羽根だけに層を付けると 7.9 秒が 4.5 秒）。

**層の被覆率のログの誤り。** 鋭い稜線で層を付けなかった壁の点（ログの `collapsed`）を、「全厚」と「なし」の両方に数えていたので、ログの 3 つの割合の和が 100% を超えることがありました。この点は「なし」だけに数えます。

新しいキーを書かなければメッシュは変わりません（例とショーケースの 15 のメッシュはバイト単位で同じ）。

## v2.1.1 (2026-12-12)

**格子に対して斜めの薄い壁のリーク（[#101](https://github.com/mmer547/cutmesh/issues/101)）。** 直交格子で、セルより薄い固体の壁が格子に対して少し傾いていると、`fillThinWalls` をいくつに上げても壁が消え、両側の流体がつながっていました（2 mm のセルの中で 1.7° 傾いた厚さ 0.5 mm の仕切り板で 343 本、0.84° で 108 本）。原因は細分化の段が変わるところの頂点の扱いです。細かいセルの辺の途中にある頂点（親の頂点に従って動く頂点）を、表面に寄せる前の位置で「壁の中に残る」と数えていたので、残りの頂点が壁の片側の表面に寄せられ、その後で途中の頂点も親に従って同じ表面に動いて、セルの中から壁がなくなっていました。途中の頂点は、表面から寄せる距離より離れていて、親のどれかが残るときだけ残ると数えるようにしました。流体の側も同じ扱いで、`fillThinGaps` 2 のセル（1/4 セル）より狭い 0.2 セルの隙間も開いたまま残るようになりました。

**領域の境界で終わる薄い壁の端。** 薄い壁が領域の境界の面（流入・流出の面など）で終わると、境界の面の上の壁の端は、壁の両面の稜線にはさまれた細い帯になります。帯の上の頂点は 2 本の稜線のどちらにも近いので、片方の稜線に寄せられ、壁の端が反対側のセルに含まれていました（上の仕切り板では、板の端の角で 2 本のつながりとして報告されていました。流体どうしがつながる面はありませんでした）。固体の側（または表面の上）にあって、2 本の特徴線にはさまれ、どちらも寄せる距離の内側にある頂点は、特徴線にも表面にも寄せないようにしました。壁の端の両側の稜線は、セルの切断で表されます。上の仕切り板は、0.84°〜5.0° のどの傾きでもつながりがなくなりました（`fillThinWalls` は既定の 3）。領域の底から上まで通る 0.8 セル角の柱では、メッシュの体積の誤差が 1.19% から 0.38% になりました。

meshDict のキーは変わりません。この形の薄い壁や隙間のあるメッシュは変わりますが、例とショーケースの 15 のメッシュはバイト単位で同じでした。合成形状の 26 ケースは品質ゲートに合格しました（メッシュが変わるのは 2 ケースで、どちらも最小のセル体積が大きくなりました）。

## v2.1.0 (2026-12-10)

**リークで止める設定とリークの線の出力。** `checkLeaks` に `"error"` を加えました（[#97](https://github.com/mmer547/cutmesh/issues/97)）。流体が固体の壁を越えてつながっていれば、メッシュと結果を書いた後にエラー（終了コード 2、JSON のエラーのコード `leak.throughWall`、位置 `checkLeaks`）で止めます。スクリプトや AI エージェントが、リークのあるメッシュを先へ渡さないための設定です。`true`（既定）と `false` の意味は変わりません。また、リークがあれば、壁を越える線（セル中心から面の中心への線分）をすべて `CASE/cutmesh_leaks.vtk` に書くようにしました。ParaView でメッシュと重ねて開けます。JSON の結果の `checks.leak.file` にファイル名が入ります（リークがなければ `null`。前の実行で書いたファイルは消します）。同じ名前のファイルが cutmesh の書いたものでなければ、そのまま残し、空いている名前（`cutmesh_leaks_1.vtk` など）に書きます。`cutmesh check` に meshDict を渡した場合も同じファイルを書きます。

**face tets の位置。** 粒子追跡・流線・プローブが使う四面体分割（face tets）で体積が正にならない三角形の数（`nBadTetDecomp`）に加えて、悪い順の面の位置（`quality.badTetDecompAt`、最大 5 つ）と、内部の面か・どのパッチの面かの内訳（`quality.badTetDecompWhere`）を JSON の結果に出すようにしました。ログにも位置を 3 つ出します。有限体積法のソルバーはこの分割を使いません。

**ファイルが見つからない場合のヒント。** JSON のエラー `file.notFound` のヒントが、どのパスでも「meshDict のフォルダから読む」となっていました。コマンドラインの meshDict と `-case` は今いるフォルダから読むので、それぞれに合うヒントにしました。meshDict の中の STL が見つからない場合（`meshDict.invalid`）のヒントも、meshDict のフォルダから読むことを示すようにしました。

**スレッド数によらず同じメッシュになることの確認。** 攪拌槽の例とショーケースを Rust の計算のスレッド数 1・2・4 で作り、バイト単位で同じメッシュになることを CI が毎回確かめるようにしました（`benchmark/same_threads.py`）。どのケースも同じでした。

**警告から直すエージェントの確認と、`leak.throughWall` のヒント。** 警告やエラーが出る meshDict（薄い斜めの仕切り板のリーク、粗すぎるピンフィン、回転域の境界が 1 mm の隙間にある攪拌槽の品質）から始めて、AI エージェントが cutmesh の結果だけを手がかりに、どれも 2 回目のメッシュで品質基準を満たすところまで直せることを確かめました（`benchmark/agent_check/`）。その中で、格子に対して斜めの薄い壁は `fillThinWalls` を上げてもつながりが減らないことがわかったので、警告 `leak.throughWall` のヒントを「その固体を壁の厚さ程度のセルまで細分化する。`fillThinWalls` は `leak.fillThinWallsExhausted` も出たときだけ上げる」に変え、マニュアルと `AGENTS.md` にも書きました。CI（`agent-check`）が、エージェントの meshDict がいまも基準を満たすこと、始めの meshDict がいまも同じ警告を出すことを毎回確かめます。

meshDict のキーとメッシュは変わりません（新しい値 `"error"` を使わない meshDict は前と同じ動作です）。

## v2.0.1 (2026-12-05)

**JSON の結果の修正。** v2.0.0 の `--json` の結果と `cutmesh_report.json` の不具合を直しました。
- meshDict のエラーのキーの位置（`errors[].path`）: 名前付きの回転域・領域や必須のキーの欠けでは、途中までしか出ていませんでした（`rotatingZones[0] ('r').cylinder: radius is required` が `rotatingZones[0]`）。今は `rotatingZones[0].cylinder.radius` のように末端のキーまで出します（`AGENTS.md` の例のとおり）。meshDict が JSON として読めない場合のファイル名や、「give domain or externalFlow, not both」の `give` のように、キーでない語を位置にしていたのも直しました（`null` にします）。
- `externalFlow` に必要な manifold3d がない場合のエラーは、コード `dependency.missing` と、入れ方を示すヒントにしました（これまでは STL の誤りのヒントでした）。
- 数値が NaN や無限大の場合は `null` にして、どの JSON の読み手でも読める結果にしました。
- 結果の組み立てや書き込みに失敗しても、元のエラーを隠したり、書けたメッシュを失敗扱いにしたりしないようにしました。

メッシュと meshDict のキーは変わりません。v1.5.1 と v2.0.0 のリリースの wheel で全部の例を作り、メッシュがバイト単位で同じことも確かめました。

## v2.0.0 (2026-12-04)

**サブコマンドと JSON の結果。** `cutmesh mesh`・`validate`・`check`・`schema` のサブコマンドを加えました（[#68](https://github.com/mmer547/cutmesh/issues/68)）。`validate` はメッシュを作らずに meshDict・STL（読み込みと修復）・名前・細分化のレベルを検査し、セル数の下限を見積もります。`check` は書き出したメッシュを検査します（checkMesh と同様の値、meshDict を渡すと `meshQuality` の基準とリーク検査も）。`schema` は meshDict の JSON スキーマを出します。`--json` を付けると、結果（セル数・パッチ・ゾーン・品質・リーク検査・体積・警告・エラー・段階ごとの時間）を 1 つの JSON として標準出力に出し、ログは標準エラー出力に回します。`cutmesh mesh` は同じ内容を `CASE/cutmesh_report.json` にも書きます（`--no-report` で書かない）。警告には文面が変わっても変わらないコード（`leak.throughWall` など 25 種）と対処のヒントを付け、meshDict のエラーにはキーの位置（`surfaceRefinement.default` など）を付けます。スクリプトや AI エージェントが結果を読んで直すための入口です。これまでの `cutmesh meshDict.json` は `cutmesh mesh meshDict.json` と同じ意味で使えます。

**ひな形と AI エージェント向けのファイル。** `cutmesh templates` でひな形の一覧を出し、`cutmesh init --template NAME -o meshDict.json` でひな形から meshDict を作れるようにしました（[#68](https://github.com/mmer547/cutmesh/issues/68)）。
- ひな形は 7 種類で、パッケージに同梱しています: 内部流れ、境界層つきの内部流れ、外部流れ、MRF、スライディングメッシュ（AMI）、円筒ベース、名前付き領域（共役熱伝達）。
- 各ひな形には、読む STL とその solid、書き換える項目を書いています。そのままでメッシュが作れること（警告なし、品質基準・リーク検査に合格）をテストで確かめます。
- AI エージェント向けに、次の 3 つを加えました。
  - リポジトリ直下の `AGENTS.md`: できること・できないこと、手順（ひな形 → `validate` → `mesh` → `check` → 直す）、警告のコードと直し方の表
  - Agent Skill の `skills/cutmesh/SKILL.md`: 同じ手順をスキルにしたもの
  - ドキュメントサイトの `llms.txt`: 概要と各ページへの案内
- 警告のコードの表は `cutmesh/report.py` から作り、ずれないことをテストで確かめます。

**全項目のひな形。** `examples/all_options/meshDict.json`（コメント日本語）と `meshDict.en.json`（英語）に meshDict の全項目を書きました。値は既定値で、各キーの前にスキーマの説明のコメントがあります。既定で使わない機能（`addLayers`・`rotatingZones`・`regions`・`refinementRegions`・`meshQuality`・`decompose`・`baseMesh`・`externalFlow` など）には、全部の項目を書いた例が付いています。STL とセル寸法を書き換えればそのまま使え、例の値をキーに写せばその機能が有効になります。ファイルはスキーマから `make_meshdict.py` で作り、スキーマとずれていないこと・全部の例が検査を通ることをテストで確かめます。

**終了コードの変更。** 0 = 成功、1 = 入力の誤り（meshDict・STL・ファイル・コマンドの引数）、2 = メッシュが品質の基準を満たさない（`meshQuality` の `onViolation: "error"`。メッシュは書く）、3 = その他の失敗、にそろえました。1.x では引数の誤りが 2、品質の基準によるエラーが 1 でした。終了コードで分岐しているスクリプトは見直してください。meshDict のキーとメッシュは変わりません。テストの meshDict の仕様の一覧に 2.0 のもの（`tests/data/meshdict_2.0.json`）を加え、1.0 のものと両方を確かめます。

**AI エージェントでの確認。** 攪拌槽（MRF）・加熱ダクト（共役熱伝達）・建物（外部流れ）の例と、`showcase` の曲がり管（プリズム層）・ピンフィンの 5 ケースで、AI エージェントに目的・STL・`AGENTS.md` だけを渡し、人が手を入れずにメッシュを作らせました（[#68](https://github.com/mmer547/cutmesh/issues/68)）。5 ケースとも、警告なし・負の体積なし・maxNonOrth < 70・maxSkewness < 4・リークなし・`meshQuality` に合格まで進み、メッシュの実行は 4 ケースで 1 回、1 ケースで 2 回でした（13 万〜91 万セル）。指示文、エージェントの meshDict と答え、それを作り直して基準を確かめる `check.py` を `benchmark/agent_check/` に置きました。

## v1.5.1 (2026-12-03)

**名前付き領域と MRF の回転域の併用。** `regions` と MRF の `rotatingZones` を一緒に使えるようにしました（冷却ジャケット付きの撹拌槽など。[#81](https://github.com/mmer547/cutmesh/issues/81)）。回転域は既定の領域（流体）の中に置きます。cutmesh は領域を `constant/polyMesh/regionZones` に（回転域のセルは既定の領域に含めて）、回転域を `cellZones` に書き、`splitMeshRegions -cellZonesFileOnly regionZones -overwrite` で分けると回転域は流体の領域のセルゾーンとして残ります。`MRFProperties` は流体の領域が読む `constant/<defaultRegion>/` にも書きます。分割済みケース（`decompose`）と境界層でも領域は保たれます。加熱ダクトの `Allrun`・`Allrun.parallel` は `regionZones` があればそれで分け、`benchmark/check_cht.py --rotor` で回転域を加えた共役熱伝達を確かめます（直列・4 並列とも熱収支 9/9 合格）。回転域が名前付きの領域に重なる場合、回転域が領域（`defaultRegion` を含む）と同じ名前の場合、スライディングメッシュ（`ami`）との併用はエラーです。回転域のないメッシュは変わりません。

**円筒ベースの狭い隙間と薄い壁の目安。** 同軸の環状の隙間と薄い円筒の壁で、直交格子と円筒のベースを同じセル寸法で比べ、円筒ベースで必要な細分化の目安をマニュアルとガイドに書きました（[#84](https://github.com/mmer547/cutmesh/issues/84)）。円筒ベースでは `fillThinGaps`・`fillThinWalls` は働かず（v1.3.1 からの警告どおり）、隙間がセルより狭いと閉じることがあり、厚さ 1/4 セルの壁は越えてつながりますが、表面を 1 段細かくすると測った全部の組み合わせで隙間が開き、つながりもありませんでした。

**直交格子で曲がった薄い壁の漏れ。** 直交格子のベースで、厚さが半セル程度以下の曲がった壁（同軸の薄い円筒など）を越えて両側の流体がつながり、表面を 1 段細かくした場合（隙間 0.6 セル・壁 0.5 セル）にはリーク検査も警告しないことがありました（[#91](https://github.com/mmer547/cutmesh/issues/91)）。原因は 2 つで、頂点がすべて STL 上にあるセル（厚さがちょうどセル 1 つの壁の中に収まったセル）を流体としていたことと、壁の両側に流体の角があり間に固体の角があるセルを `fillThinWalls` が分割しなかったことです。前者は中心が固体なら除き、後者は流体の角どうしの間に壁があれば分割します。リーク検査は、セル中心から面中心への線に加えて、壁を埋めたセルの面をまたぐ線と、壁の中にあるセルの両隣を結ぶ線も調べます（直す前のメッシュで 52 本を検出）。#84 の測定（直交格子、表面の細分化 0〜2 段）では、表面を 1 段以上細かくした全部の組み合わせでつながりがなくなりました。細分化しない所の厚さ 0.5 セルの壁で、隣が細かいセルの場合はまだつながることがありますが、リーク検査が警告します（既知の制約に記載）。合成形状 26 ケースと攪拌槽の例・`showcase` 15 ケースのメッシュは変わりません。

**攪拌槽の翼端隙間と軸トルクのベンチマーク。** `benchmark/stirred_tank_bench.py` は、翼の外側 2 mm に固定リングを付けた攪拌槽を基本セル 20・14.14・10・7.07 mm の格子で作り、翼端の隙間を横切るセルを 140 本の線で数え、MRF の層流計算（`examples/stirred_tank/mrf`、OpenFOAM v2512 の simpleFoam）で軸トルクを測ります（[#68](https://github.com/mmer547/cutmesh/issues/68)）。全部の格子で隙間は開いて 2 セル以上が横切り、計算は収束しました。トルクの最も細かい格子との差は −2.9%・−1.7%・−0.3% で、差の大部分は隙間の解像度によるもので、中程度の格子に `autoGapRefinement` を加えるだけで −0.4% になりました。翼とリングを 1 段粗くした格子では隙間が所々で閉じ、トルクが 19% 小さくなるのに `checkMesh` は OK のままで、この診断でだけ見つかります（回帰テストにしました）。結果と断面図は `benchmark/README.md` にあります。

**OpenFOAM が書いたゾーンのファイルを読む。** ヘッダーに `meta { ... }` を持つ `cellZones`（`splitMeshRegions` が書く）と、`List<label>` を付けずに書いたリスト（`foamFormatConvert` で ASCII にしたファイルの `cellLabels 3 ( 4 5 6 );`）を `cutmesh.readfoam` が読めるようにしました。

## v1.5.0 (2026-12-03)

**分割済みケースの書き出し。** `"decompose": {"n": 4}` で、OpenFOAM の分割済みケース `processor0`〜 も書きます（[#68](https://github.com/mmer547/cutmesh/issues/68)）。`decomposePar` を使わずに、そのまま並列で計算を始められます。各部分には、processor パッチ、セルゾーン・フェイスゾーンの分割、`decomposePar` と同じ対応表を書くので、`reconstructPar` で結果を 1 つに戻せます。分け方は `rcb`・`hilbert`・`auto`（境の面が少ない方）で、`regions` があると領域ごとに等分します。既存のケースは `python -m cutmesh.decompose CASE -n N` で分けられます。加熱ダクトの例に並列の手順 `Allrun.parallel` を加え、CI で並列の熱収支と、全部の例の `checkMesh -parallel` を毎回確かめます。メッシュは 1 台で作ります（MPI による分散メッシングは計画の改修アイデアに移しました）。ベンチマークの 3 ケース（パイプの曲がり・風洞内の物体・約 93 万セルの撹拌槽の MRF）で simpleFoam を 4 並列で回すと、圧損・抗力係数・トルクが直列および `decomposePar`（scotch）と一致し（圧損は 6 桁、他は反復の振れの範囲内）、1 反復の時間は scotch と同等以下でした。新しいキーを省いた meshDict のメッシュは変わりません。

## v1.4.0 (2026-12-03)

**特徴線ごとの細分化。** `featureRefinement` で、cutmesh が STL から取り出す特徴線ごとに細分化のレベルを決められます（[#68](https://github.com/mmer547/cutmesh/issues/68)）。`"solid 名"` はその solid の中の鋭い稜線、`"solidA/solidB"` は 2 つの solid の境目の線（翼の付け根など）、`default` は残りの特徴線です。新しいキーを省いた meshDict は、これまでどおり全部の特徴線が `featureLevel` になり、メッシュは変わりません。`tools/edge_check.py` は特徴線ごと（solid・solid の組ごと）の長さと崩れを出します。

**ケースごとの品質基準と緩和基準。** `meshQuality`（`maxNonOrtho`・`maxSkewness`・`relaxed`・`onViolation`）でケースの品質基準を一か所に書けます（[#68](https://github.com/mmer547/cutmesh/issues/68)）。自分の値を書いていない段階（統合の `mergeMaxNonOrtho`、境界層の `maxNonOrtho`・`maxSkewness`）がこの値を使い、最後に基準を超える面の数と悪い順の 3 面の値・位置をログに出します。`onViolation: "error"` なら、緩和基準を超える面があるとメッシュを書いたあとエラーで止めます。境界層には `relaxed`（緩和基準）を加えました。厚さの半減を `nIter` の半分まで繰り返しても不正なセルが残る所では、層を止める前に緩和基準で判定して薄い層を残し、そのセル数をログに出します。新しいキーを省いた meshDict のメッシュは変わりません。

## v1.3.1 (2026-12-03)

**`regionProperties` を上書きしない。** `regions` で作り直すと、手で書いた（手直しした）`constant/regionProperties` まで上書きしていました（[#82](https://github.com/mmer547/cutmesh/issues/82)）。cutmesh が書いたファイルだけを更新し、自分で書いたファイルは残します（領域の名前が足りなければ警告）。新しいキー `defaultRegionType`（残りの領域の種類。固体の母材に流路を通すなら `solid`、既定 `fluid`）と `writeRegionProperties`（既定 `true`。`false` で書かない）を加えました。新しいキーを省いた meshDict は、手で書いたファイルを残すこと以外これまでと同じで、メッシュは変わりません。
**ログと警告。** `minRegionVolume` で削除した流体の領域ごとに、セル数・体積・中心・範囲と理由をログに出します（独立した流路を切断片と見分けるため。[#80](https://github.com/mmer547/cutmesh/issues/80)）。円筒ベースで `fillThinGaps`・`fillThinWalls`・`thinCutCells` を指定すると、直交格子のベース専用で使わないことを警告します（[#84](https://github.com/mmer547/cutmesh/issues/84)）。二重面で表した厚さゼロの仕切板が STL の修復で取り除かれることを、既知の制約に書きました（[#83](https://github.com/mmer547/cutmesh/issues/83)）。メッシュは変わりません。

## v1.3.0 (2026-11-29)

**名前付き領域と界面（共役熱伝達）。** 流体・固体・ヒーターなどの領域を一緒にメッシュにし、OpenFOAM の共役熱伝達の計算に使えるようにしました（[#68](https://github.com/mmer547/cutmesh/issues/68)）。新しいキーを省いた meshDict は、これまでと同じ意味で、メッシュも変わりません。
- **`regions` と `defaultRegion`**：領域の形（`stl`・`cylinder`・`box`）、`type`（`solid` か `fluid`）、表面と内部の細分化レベルを与えると、メッシュが領域の境界面に沿います。各領域と、どの領域にも入らないセル（`defaultRegion`、既定 `fluid`）がセルゾーン、界面が `名前_interface` のフェイスゾーンになり、`constant/regionProperties` も書きます。OpenFOAM の `splitMeshRegions -cellZonesOnly` で領域ごとのメッシュに分けられます。領域の重なり・入れ子と、`rotatingZones` との併用はできません。
- **例**：`examples/heated_duct`（ヒーターの直方体と棒の円筒を入れたダクト、約 1.8 万セル）と、`chtMultiRegionSimpleFoam` のケース一式 `cht/`。定常に収束させると、界面の熱流量は流体側と固体側で大きさが等しく符号が逆（heater +20.0000 W / −20.0000 W、rod +10.0000 W / −10.0000 W）、出口と入口のエンタルピー流量の差は 29.9999 W で、発熱の合計 30 W と発熱の 2e-6 まで一致しました。
- **CI**：checkMesh の CI が、領域のあるケースを `splitMeshRegions` で分けてから各領域に `checkMesh` をかけます。共役熱伝達の計算（`benchmark/check_cht.py`）も毎回回し、熱収支が 2% を超えて外れると失敗にします。

## v1.2.0 (2026-11-29)

**外部流れ。** 車体や建物の周りの流れのメッシュを、流体領域の閉曲面を作らずに作れるようにしました（[#68](https://github.com/mmer547/cutmesh/issues/68)）。新しいキーを省いた meshDict は、これまでと同じ意味で、メッシュも変わりません。
- **`externalFlow`**：外側の箱 `box` と物体の STL `bodies` を与えると、箱から物体を取り除いた閉曲面をブール演算で作ります（`domain` の代わり）。物体が箱の面にかかっても（地面にめり込んだ建物）、物体どうしが重なってもかまいません。箱の面は `xmin`〜`zmax` のパッチになり、`names` で入口・出口・地面などに改名できます（型は `patchTypes` で指定しなければ `patch`）。物体の solid は壁になります。`seed`（種点）を含む流体の領域だけを残せます。ブール演算に `manifold3d` を使います（`pip install manifold3d`）。
- **`distanceRefinement`**：パッチからの距離帯ごとに細分化のレベルを決めます（`[{"patches": ["car"], "levels": [[0.05, 5], [0.2, 4]]}]`）。
- **例**：`examples/buildings`（地面に立つ 2 棟の建物の周りの風。距離帯、後流の箱、境界層つき。約 5 万セル）。OpenFOAM の checkMesh の CI にも加えました。

## v1.1.0 (2026-11-29)

**局所細分化と境界層の設定を増やし、平面に物体が接する所の壁のへこみを直す。** v1.0.0 以降の計画（[#68](https://github.com/mmer547/cutmesh/issues/68)）の最初の版です。新しいキーを省いた meshDict は、これまでと同じ意味です。
- **直方体の局所細分化**：`refinementRegions` の要素に `"box": {"min": [x, y, z], "max": [x, y, z]}` を書けます（座標軸に沿う直方体。後流の領域など）。`cylinder` と両方書くと両方を細分化します。
- **第一層の厚さ**：`addLayers.firstLayerThickness` で壁に接する層の厚さを与えられます（`finalLayerThickness` の代わり。最も内側の層は第一層 × `expansionRatio`^(nLayers−1)）。両方を書くと入力エラーです。
- **パッチ別の境界層**：`addLayers.patchLayers` で、パッチごとに `nLayers`・`expansionRatio`・厚さを変えられます。設定の同じパッチごとに、総厚の大きい順に層を付け、先に付けた層は後の処理で形を変えません。

**壁のへこみの修正。** 領域の境界の平らな面が格子の面と一致し、そこに物体が接する所（流路の側壁を貫く円柱、床に立つ物体）で、物体の壁が最大でセル寸法程度へこんでいました（[#68](https://github.com/mmer547/cutmesh/issues/68)）。厚さ 1 セルの 2D のメッシュでは壁全体がへこみ、境界層が矢羽根状になっていました。DFG 2D-1 の形（D/20）で、壁の頂点は円から最大 0.82 h 外へ出ていましたが、0.001 h 以内になります（厚さ 1・2・4 セル、境界層 4 層でも同じ）。
平面の上の格子点と物体の中の格子点だけを持つ面で、平面の上の点を流体側として扱い、物体の上の点を結ぶ弦で分けるようにしました。回避策（`featureSnapTolerance` などを 0.85 にする）は要りません。**このような形のケースはメッシュが変わります。**公開の例では、攪拌槽の 6 例、`helical_coil`、`pin_fins`（床に立つピン）のメッシュが変わります。品質ゲートは `showcase`・`synthetic` の全例で合格し、攪拌槽と `helical_coil` は品質の指標（セル数、体積、非直交角、歪度）が変わらず、`pin_fins` はセルが 63287 から 63365 に増え、体積は STL 比 +0.06% から +0.07% になります。

## v1.0.3 (2026-11-28)

**ベンチマークで格子の悪化を捕まえる。** [#71](https://github.com/mmer547/cutmesh/issues/71) の DrivAer のメッシュで、隣接セルの体積比が 0.01 未満の面が 17 から 57 に増えた悪化を、公開のベンチマークで捕まえられるようにしました（[#72](https://github.com/mmer547/cutmesh/pull/72)）。
内部面の隣接体積比（0.01 未満と 0.05 未満の面の数）と、最小セル体積を最小格子幅の 3 乗で割った値を測り、品質ゲート（`--gate`）で基準と比べます。車輪と車体のすきまのスイート `wheel_gaps` と、DrivAer の設定で作るスイート `drivaer_settings` を加えました。メッシャー本体は変えておらず、メッシュは変わりません。

## v1.0.2 (2026-11-28)

**無理な設定を早めに知らせる。** v1.0.0 の点検で「調査が要る」とした 2 件です（[#68](https://github.com/mmer547/cutmesh/issues/68)）。
細分化レベルが決まった時点で、必要なセル数の下限（流体の体積、STL の各面の面積、回転ゾーン、細分化領域から）を見積もり、マシンのメモリに収まらなければメッシュを作る前にエラーで止めます（空きメモリを超えるだけなら警告）。これまでは `surfaceRefinement: 30` のような設定でメモリを使い果たすまで進んでいました。
`snapTolerance` はベンチマークの 34 例で、既定値 0.3 だけが歪度 4 超の面を出さず、0.1 では 16 例で 1381 面、0.5 では 6 例で 81 面出ました。推奨範囲 0.2〜0.45 をマニュアルに書き、範囲外の値には警告を出します。メッシュは変わりません。

## v1.0.1 (2026-11-28)

**不具合の修正。** v1.0.0 の点検で見つかった不具合を直しました。
スライディングメッシュで作ったケースを MRF の設定で作り直すと、前回の `constant/dynamicMeshDict` が残り、ゾーンがメッシュの回転と MRF の両方で回っていました。cutmesh が書いた `dynamicMeshDict` と `MRFProperties` は、そのメッシュに該当するゾーンがなければ消します（自分で書いたファイルは消さずに警告します）。
`addLayers` の `relativeSizes: false`（厚さを絶対値で指定）では、`minThickness` の既定値 0.05 が 5 cm と読まれて層がまったく付きませんでした。省いたときは局所セル寸法の 0.05 倍にします。**このケースだけメッシュが変わります。**
`addLayers` と `baseMesh` の値の大半を入力チェックが見ておらず、不正な値でトレースバックや無限ループ、メモリの使い果たしになっていました。スキーマ（仕様）に沿って調べ、項目名つきのエラーで止めます。スキーマが不正とする値（数値を文字列で書いたものなど）は、たまたま動いていたものもエラーになります。`baseMesh.maxSizeRatio` は 1 より大きい値にしてください（1 以下は終わりませんでした）。
ほかに、`case` がファイルのときのトレースバック、`featureCaps: 1` を true と扱っていたこと、`3.0` のような整数値の小数を整数として受け付けないことを直しました。公開の例のメッシュは変わりません。

## v1.0.0 (2026-11-27)

**最初の安定版。** meshDict の仕様を固定しました。1.x のあいだ、キーの削除・改名・意味の変更はしません（[meshDict の互換性](https://mmer547.github.io/cutmesh/manual.html#compat)）。1.0 のキーと型・選択肢・必須のキーの一覧（`tests/data/meshdict_1.0.json`）をテストに持ち、壊れる変更はテストで止まります。
v1.0 の条件（CI がすべて通る、既知のリークがない、公開の例が OpenFOAM の `checkMesh` を通る、wheel で配布、meshDict の仕様の固定）をすべて満たしました。この CHANGELOG を作りました。メッシュは変わりません。

## v0.9.0 (2026-11-27)

**配布。** Rust 拡張を組み込んだ wheel（Linux・Windows・macOS、Python 3.9 以上で共通）を作り、[GitHub の Releases](https://github.com/mmer547/cutmesh/releases) に置くようにしました。ダウンロードして `pip install` するだけで、ビルドなしに速い版が入ります（PyPI には公開しません）。
1.0 以降の [meshDict の互換性の方針](https://mmer547.github.io/cutmesh/manual.html#compat)を決め、廃止・改名したキーを読み替えて警告する仕組みを入れました。メッシュは変わりません。

## v0.8.0 (2026-11-27)

**信頼性。** OpenFOAM（v2512）の `checkMesh` を、攪拌槽の例とショーケースの全 15 例に CI で毎回かけるようにし、全例が「Mesh OK」になりました。cutmesh のバイナリ形式を OpenFOAM 本体で読めることも確かめています。
歪度 4 を超える壁面を持つ薄い切れ端（小さな切れ端どうしを統合したセルを含む）を、壁がへこまない範囲で取り除くようにしました（隙間 1 mm の例で 8 面 → 0 面）。
最小セルより薄い壁が別の壁と交わる所（天井の下の板など）のリークを直しました（合成形状 `thin_walls` で 518 か所 → 0）。
メッシュを意図して変えるプルリクエストは、ラベル `mesh-change` でメッシュ比較の CI を通せるようにしました。

## v0.7.1 (2026-11-26)

**整理。** 時間のかかる段（八分木、スナップ、STL と回転ゾーンのカット、組み立てなど）の中の内訳をログとベンチマークの結果に出すようにしました。
版番号を一か所で管理し、`cutmesh --version` とログの先頭に出すようにしました。メッシュは変わりません。
高速化は v0.7.0 で区切り、これからは v1.0.0 に向けて信頼性と配布を進めます（[ロードマップ](https://github.com/mmer547/cutmesh/issues/59)）。

## v0.7.0 (2026-11-26)

**高速化 STEP3。** メッシュが少し変わってもよい高速化を、品質の判定付きで入れました。八分木の細分化はサンプル点をやめて面・特徴線・円筒までの厳密な距離で判定し、`gapRefinement` の隙間の判定は粗い下見で見つけた所だけを細かく調べ、スナップのやり直しは壊れたセルのまわりだけにしました（ほかに八分木の判定、組み立て、リーク検査の計算を削減）。
公開ベンチマークの傾けた攪拌槽（約 100 万セル、4 コア）で 28.3 → 約 20 秒、円筒ベースメッシュの例で 74.6 → 24.4 秒、`gapRefinement` を使う隙間の例で形状の準備が 50.6 → 8.8 秒（メモリ 6.2 → 1.4 GB）です。
メッシュが変わる変更は、ベンチマークの全ケースで「非直交 70° 超が 0、歪度 4 超が増えない、体積 0 以下のセルが 0、セル数 ±3%、境界層と特徴線が悪くならない」を満たすことを確かめています（`run_bench.py --gate`）。

## v0.6.0 (2026-11-26)

**高速化 STEP2。** メッシュを変えずに、残っていた逐次の処理を並列化・Rust 化しました（スナップ、小さなカットセルの統合、八分木の 2:1 バランスとセルの組み立て、回転ゾーンのカット、面の対応づけ、セルの幾何計算など）。
約 850 万セルの実形状で約 100 秒 → 約 70 秒（メモリのピークは約 13 GB のまま）です（この実形状、公開ベンチマーク、実行例のメッシュがバイト単位で変わらないことを確かめています）。
[実行例](https://mmer547.github.io/cutmesh/examples.html)の時間を測り直しました（例: 攪拌槽 1.3 → 1.0 秒、隙間 1 mm の例 9.2 → 7.3 秒）。

## v0.5.1 (2026-11-23)

**メモリ使用量を削減。** 使い終わったデータ（八分木の面、カットの途中結果、検索構造とキャッシュ）を段階ごとに解放するようにしました。
メモリのピークは約 850 万セルの実形状で 30 GB → 約 13 GB、隙間 0.5 mm の例（約 200 万セル）で 7.8 GB → 3.4 GB です（100 万セルあたり約 1.5〜2 GB）。
メッシュと速さは変わりません。

## v0.5.0 (2026-11-22)

**高速化 STEP1。** 主な処理（octree、スナップ、STL と回転ゾーンのカット、セル統合、組み立て、品質チェック）を Rust 拡張に移して並列化しました。
約 850 万セルの実形状で 1209 秒 → 約 100 秒（約 12 倍）、メモリは 65 GB → 約 30 GB です（各段階で、この実形状と公開ベンチマークのメッシュがバイト単位で変わらないことを確かめています）。
[実行例](https://mmer547.github.io/cutmesh/examples.html)の時間を測り直しました（例: 攪拌槽 14.1 → 1.3 秒、隙間 1 mm の例 131 → 9.2 秒。測定マシンも 4 コアから 16 コアに変更）。
ほかに、円筒ベースメッシュのブロックの自動配置と、[meshDict の作成フォーム](https://mmer547.github.io/cutmesh/meshdict.html)を追加しました。

## v0.4.0 (2026-11-21)

格子に沿わない凸の鋭角エッジの厳密カット、回転ゾーンのスライディングメッシュ（AMI）界面、管・ダクト・鈍頭物体のショーケース、
STL と meshDict の入力検査を追加し、このドキュメントサイトを公開しました。

## v0.3.0 (2026-11-13)

レベル遷移に掛かる薄いカットセルの分割、境界層の被覆率の向上（曲面の壁、凹の角）、八分木と境界層の高速化、
STL の重複・面積 0 の三角形の自動除去、ベンチマーク用のスイートを追加しました。

## v0.2.0 (2026-10-25)

狭い隙間の中の回転ゾーン界面、非適合の回転ゾーン、円筒ベースメッシュ、セルより薄い隙間と壁の保持、
隙間の幅に合わせた自動細分化、凹のエッジの面取りの削減、狭い隙間での境界層の厚さの制限を追加しました。

## v0.1.0 (2026-10-21)

最初の版。STL の内部の八分木カットセルメッシュ、OpenFOAM の polyMesh の書き出し、回転ゾーンの切り出し、
境界層（プリズム層）、Rust 拡張による幾何計算の高速化。
