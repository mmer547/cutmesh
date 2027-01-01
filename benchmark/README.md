# benchmark — cutmesh の対応力テスト

種類の違う STL をまとめて cutmesh に通し、どの形状で失敗・警告・品質低下が起きるかを一覧にします。
変更の前後で結果を比べて、悪くなったケースだけを表示することもできます（回帰チェック）。

```bash
python benchmark/make_synthetic.py                              # 人工形状の STL を生成（ダウンロード不要）
python benchmark/run_bench.py benchmark/suites/synthetic.json -j 4
python benchmark/run_bench.py benchmark/suites/showcase.json -j 4  # 配管・ダクト・外部流れ（実行例。どれも PASS）
python benchmark/run_bench.py benchmark/suites/local.json       # 手元の実形状（無いファイルはスキップ）
python benchmark/run_bench.py benchmark/suites/large.json -j 1  # 約 100 万セル・回転ゾーン（速さの確認。1 ケースずつ）
python benchmark/run_bench.py benchmark/suites/scale.json -j 1 --only tilted_1m   # 高速化の確認（100 万 / 800 万セル）
python benchmark/mesh_hash.py CASE_A CASE_B                     # 2 つのメッシュがバイト単位で同じか
python benchmark/same_mesh.py BASE_TREE HEAD_TREE               # 2 つのチェックアウトのコードで同じメッシュになるか
python benchmark/same_threads.py --threads 1 2 4                # スレッド数によらず同じメッシュになるか
python benchmark/resolutions.py -j 4                            # 解像度を 12〜48 分割で変えても、壊れたメッシュや新しい警告が出ないか
python benchmark/stl_check.py some.stl                          # 入力 STL の診断だけ
```

変更はどれも、ローター・ステーターの例（`examples/stirred_tank/meshDict_stator_1mm.json` と `meshDict_stator.json`、隙間 1 mm と 0.5 mm）でも確かめます。
どちらも `same_mesh.py`・`same_threads.py`・`check_openfoam.py`（CI）の対象で、変更ごとに時間・ピークメモリ・品質を報告します。

結果は `benchmark/results/<suite>-<日時>/` に出ます（`summary.md`, `results.csv`, `results.json`,
ケースごとの `cases/<name>/` に `log.txt`、`overview.png`、`cut.png`、polyMesh）。
PASS したケースの polyMesh は削除します（`--keep` で残す）。画像は残ります。

## ファイル

| ファイル | 内容 |
|---|---|
| `run_bench.py` | スイートを実行して判定・集計する。1 ケース 1 プロセス（落ちても固まっても他のケースは続く）、タイムアウト付き |
| `render_mesh.py` | メッシュの画像: `overview.png`（壁面を 2 方向から、パッチごとに色分け）と `cut.png`（x 方向の中央より奥のセルだけを残した 3D 図 + x・y・z の中央断面）。checkMesh の基準を満たさないセル（体積 ≤ 0、非直交性 > 70°、歪度 > 4）は赤。`run_bench.py` が毎回呼ぶ（`--no-images` で省略）。単独でも `python benchmark/render_mesh.py <case>` で使える |
| `mesh_hash.py` | 書き出した polyMesh の各ファイルの SHA-256。2 つのケースが同じメッシュかを比べる（`--save` / `--check` で保存した値とも比べられる）。`run_bench.py` が毎回記録する。値はマシンごとに違う（CPU・NumPy・OS で丸めが変わる）ので、同じマシンで作ったものどうしを比べる |
| `check_openfoam.py` | 攪拌槽の例と `showcase` のメッシュを作り、OpenFOAM の `checkMesh` をかける（既定は Docker の `opencfd/openfoam-default:2512`、`--native` で手元の OpenFOAM）。`Mesh OK.` にならないケースが `checkmesh_known.json` にないと終了コード 1。CI（`.github/workflows/checkmesh.yml`）が毎回実行する |
| `check_snappy.py` | OpenFOAM のチュートリアルにある snappyHexMesh のケース（flange・simpleCarSolarPanel・sloshingCylinder・DTCHull・motorBike）を、実行時に Docker のイメージから取り出して（リポジトリには入れない）`cutmesh mesh -case DIR --snappy` でメッシュし、`checkMesh` が `Mesh OK.` か、パッチ名がどれも `0.orig/U` の `boundaryField` にあるか（名前・正規表現・グループ・`setConstraintTypes`）を確かめる。DTCHull は対称面に船体がセルより細く接するので、警告 `boundary.symmetryPlaneNotPlanar` が出ること（checkMesh は通らない）を確かめる。motorBike は面が閉じていない外部流れ（`externalFlow` の `fill`）で、バイクの板がセルより薄いので警告 `leak.throughWall` が出ることを確かめる。CI（`.github/workflows/checkmesh.yml`）が毎回実行する |
| `same_mesh.py` | 2 つのチェックアウト（例: main とプルリクエスト）のコードで、攪拌槽の例（ローター・ステーターの隙間 1 mm と 0.5 mm を含む。`TANK_CASES`）と `showcase` を同じマシンで作って比べる。CI（`.github/workflows/same-mesh.yml`）がプルリクエストごとに実行する。メッシュを意図して変えるプルリクエストはラベル `mesh-change` を付けると、違いを報告したうえで通る。各メッシュの `cutmesh_report.json` から時間・セル数・ピークメモリ・段階ごとの時間を集めて base と head の表（`OUT/timings.md`、CI ではジョブの Summary）にし、大きく遅くなった・メモリが増えたケースは順序を逆にして測り直し、それでも出れば警告にする（終了コードには使わない。[下](#時間とメモリの比較same_meshpy)） |
| `resolutions.py` | スイート（既定は `synthetic`）を複数の解像度（既定は 12〜48 分割の 12 通り）で回し、ケースの `allow`（形の性質で出る警告）と `resolutions_known.json`（既知の問題と、それを直す issue）にない所見（警告のコード、非直交 > 70°・歪度 > 4 の面、壊れたメッシュ、体積の違い、失敗）があれば終了コード 1。スイートの各ケースが、どの解像度でもちょうど 1 つの結果を持ち SKIP でないこと、結果の状態がケースの `statuses`（許す状態）にあること、拒否されるべきケース（`expect: reject`）が PASS しないことも確かめる（#148）。既知の所見が出なくなったら、一覧から消すよう表示する。CI（`.github/workflows/resolutions.yml`）がプルリクエストと main への push ごとに 3 組に分けて実行する |
| `vv/` | V&V 試験（#181）：球の体積と傾斜円管の圧力損失を、格子幅と格子に対する位置や角度を変えて厳密解と比べる（OpenFOAM v2512 で解く）。[`vv/README.md`](vv/README.md) |
| `same_threads.py` | 1 つのチェックアウトのコードで、攪拌槽の例と `showcase` を Rust のスレッド数（`RAYON_NUM_THREADS`）を変えて作り、バイト単位で比べる。Rust の計算は仕事をスレッドに分けても決まった順に合わせるので、スレッド数でメッシュが変わってはいけない。CI（`.github/workflows/same-threads.yml`）がプルリクエストと main への push ごとに 1・2・4 スレッドで実行する |
| `stirred_tank_bench.py` | 翼端に狭い隙間がある攪拌槽を粗・中・細の格子で作り、隙間を横切るセルを数え、MRF の層流計算（`examples/stirred_tank/mrf`）で軸トルクの格子依存性を測る（[下](#攪拌槽の翼端隙間と軸トルクstirred_tank_benchpy)） |
| `stl_check.py` | 入力 STL の診断: 開いた辺、非多様体の辺、向きの不一致、潰れた三角形、重複した三角形、部品の数、オイラー標数、符号付き体積 |
| `agent_check/` | AI エージェントに目的・STL・`AGENTS.md` だけを渡してメッシュを作らせた記録（指示文、エージェントの meshDict と答え）と、その meshDict を作り直して基準を確かめる `check.py`（[agent_check/README.md](agent_check/README.md)）。CI（`.github/workflows/agent-check.yml`）がプルリクエストと main への push ごとに実行する |
| `make_synthetic.py` | 人工形状 25 個と実用的な形状 8 個（`showcase`）を `data/synthetic/` に生成 |
| `fetch_thingi10k.py` | Thingi10K から段階ごとに抜き出して `data/thingi10k/` と `suites/thingi10k.json` を作る（`pip install thingi10k` が必要。初回はデータセット全体をダウンロードする） |
| `suites/*.json` | スイート定義（STL、期待する結果、meshDict の上書き） |
| `baselines/*.json` | 比較の基準にする過去の結果（`--save-baseline` で更新） |

`data/` と `results/` は git の管理外です（第三者のデータにはそれぞれのライセンスがあるため）。

## 時間とメモリの比較（`same_mesh.py`）

`same_mesh.py` は、メッシュの比較のあとに、各ケースの `cutmesh_report.json`（`seconds`・`mesh.cells`・`memory.peakGB`・`timings`）を base と head で並べます。
段階名の件数（`octree (147272 leaves)` の括弧）は除いて比べます。次のどれかに当たるケースは、head を先にしてもう一度両方を作り、
両側の速い方の値で判定し直します。それでも当たれば表の flags と CI の警告（`::warning::`）に出します。

| 印 | 条件（head が base の） |
|---|---|
| `slower` | 全体の時間が 1.25 倍を超え、かつ 2 秒以上長い |
| `memory` | ピークメモリが 1.2 倍を超え、かつ 0.1 GB 以上多い |
| `stage NAME` | その段階の時間が 1.5 倍を超え、かつ 1 秒以上長い |

同じランナーで base と head を続けて作るので比べられますが、共有のランナーでは時間がぶれるため、終了コードには使いません。
セル数が違うケースは `(differ)` と書きます。片方で失敗したケースは `failed in base` などと書きます。

## 判定

| 状態 | 意味 |
|---|---|
| PASS | 正しいメッシュで、警告も品質フラグもなく、体積が STL の ±1% 以内（`--vol-tol`） |
| WARN | メッシュは正しいが、ログに警告がある（リーク、分かれた領域など）か、品質フラグ（非直交性 > 70°、歪度 > 4）があるか、体積が合わない |
| INVALID | メッシュは書き出されたが壊れている: 体積が 0 以下のセル、checkMesh の face pyramid が負、閉じていないセル、STL から離れた境界 |
| ERROR / CRASH / TIMEOUT | 例外 / プロセスの異常終了 / 時間切れ |

ケースごとの `expect`: `pass`（PASS のみ可）、`valid`（PASS か WARN）、`reject`（壊れた入力。ERROR か
WARN なら可、黙って PASS したり INVALID になったりしたら不可）。合わないものは verdict が `UNEXPECTED` になります。
face-triangle tets（checkMesh より厳しい tet 分解の判定）は記録だけして、`--strict` のときだけ WARN に数えます。

## よく使うオプション

```bash
run_bench.py SUITE --only "thin_*" --only cube          # ケース名で絞る（fnmatch）
run_bench.py SUITE --cells-across 48                    # 全ケースの解像度を上げる
run_bench.py SUITE --set addLayers='{"nLayers": 3}'     # 全ケースの meshDict を上書き（境界層つきで回す）
run_bench.py SUITE --baseline benchmark/baselines/synthetic.json   # 基準との差分（悪化があれば終了コード 1）
run_bench.py SUITE --save-baseline                      # 基準を更新
run_bench.py SUITE --baseline OLD/results.json --same-mesh   # メッシュが変わったら悪化として扱う（高速化の確認）
run_bench.py SUITE --baseline OLD/results.json --gate        # 品質ゲート（メッシュが変わってよい変更の確認）
```

### 基準との比較（`--baseline`）

`WORSE` で始まる行が悪化で、1 つでもあれば終了コード 1 になります。それ以外の行は参考情報です。

| 行 | 条件 |
|---|---|
| `WORSE ... PASS -> WARN` など | 判定が悪くなった |
| `WORSE ... faces skewness > 4 100 -> 586` | 歪度 > 4・非直交 > 70° の面、体積が 0 以下のセル、bad pyramid の数が、10% を超え、かつ 5 以上増えた（それ未満の増減は `more` / `fewer`） |
| `cells` | セル数が変わった |
| `minVol` | 最小セル体積が 1/10 未満になった |
| `slower` / `faster` | 時間が、30 秒を超えるケースでは 5%、2 秒を超えるケースでは 30% を超えて変わった |
| `slower <case> / <step>` | 1 秒以上かかる段階が 20% を超えて遅くなった（段階名の括弧内の件数は除いて突き合わせる） |
| `same` / `mesh` | メッシュのハッシュが同じ / 変わった（`--same-mesh` のときは変わったら `WORSE`）。基準と CPU・OS・NumPy の版が違うと比べない（`note` の行が出る） |

時間は他のケースと並列に走らせると 10〜30% ぶれるので、時間を比べるときは `-j 1` にします。
`summary.md` の末尾に、段階ごとの時間の表が出ます。

### 品質ゲート（`--gate`）

メッシュが変わってよい変更（ロードマップの v0.7.0 以降）を入れるかどうかの判定です。`--baseline` と一緒に使い、
**全ケースが次をすべて満たす**ときだけ合格です。満たさないケースは `WORSE <case>: gate: ...`、満たすケースは
`gate <case>: ok` と出ます。基準は変更前のコードを同じマシンで回した `results.json` にします（メッシュの細部は
マシンごとに違うため）。

| 項目 | 条件 |
|---|---|
| 非直交性 | 70° を超える面が 0（基準ですでにあるケースは、増えないこと） |
| 歪度 | 4 を超える面が増えない |
| 体積 | 0 以下のセルが 0 |
| 隣接体積比 | 小さい方のセル体積を大きい方で割った値が 0.01 未満の内部面数（`nVolRatio01`）が増えない |
| 隣接体積比（0.05） | 同じ値が 0.05 未満の内部面数（`nVolRatio05`）の増え方が、基準の 10% 以内（10% が 5 面に満たないときは 5 面以内）。基準にこの値があるときだけ比べる |
| 最小体積 | `minVolRel`（最小体積 / 最小格子幅³）が基準値の 90% 以上 |
| セル数 | 基準の ±3% 以内 |
| 境界層 | 全厚の層が付いた壁の点の割合（ログの `wall points with full thickness`）が 1 ポイント以上下がらない |
| 特徴線 | STL の特徴線のずれが悪くならない: 最小セルの 0.2 倍より離れた点の割合が +0.5 ポイント以内、95 パーセンタイルが +0.02 hmin 以内 |

特徴線のずれは `tools/edge_check.py` と同じ測り方です（特徴線の上に最小セルの 1/4 ごとに点を置き、境界面の辺までの
距離を最小セルで割る。`mesh_metrics.py`）。結果の `featureEdges`・`layers` に記録され、`summary.md` の表にも出ます
（測るのは 1 ケース 1 秒未満。`--no-metrics` で省けます）。基準と同じく判定状態が悪くなったケース（`PASS -> WARN` など）も
`WORSE` になります。両方で拒否される入力（`dirty_open_box_strict` など）は判定状態の比較に任せます。

最小セルは、円柱ベースで小さくなったとき（ログの `smallest cell of the cylindrical base`）はその値を使います。
境界層や特徴線がないケースでは、`layers`・`featureEdges` が `null` と記録され、その項目は判定しません。
基準かこの実行のどちらかで測れていない項目（測定の失敗 `metricsError`、`--no-metrics`、この記録より前の `results.json`）は、
合格にせず `WORSE ... not measured` になります。その場合は基準を測り直してください。
基準で判定したケースがこの実行で `SKIP` になった（STL がない環境など）ときも、`WORSE ... skipped in this run` になります
（両方で `SKIP` のケースは判定しません）。

体積の指標（`nVolRatio01`・`nVolRatio05`・`minVolRel`）は、判定状態（PASS / WARN など）には使いません。
結果と `summary.md` に記録し、`--gate` で基準と比べるときだけ使います。
内部面の数は面ごとに1回数え、境界面と、体積比がちょうど 0.01（`nVolRatio05` では 0.05）の面は数えません。
`nVolRatio05` は後から加えた指標なので、それより前に作った基準（`baselines/gate/local.json`）にはありません。
その基準では比べず、ほかの項目だけで判定します。

基準ファイルの使い分け:

| ファイル | 中身 | 使う場面 |
|---|---|---|
| `baselines/gate/*.json` | v2.9.1（`d7204b4`）のメッシャーで測った品質ゲート用の基準（16 コア Ryzen AI MAX+ 395、Windows。2026-12-22 に作り直した。`local.json` だけは `588953b` のまま） | 同じマシンでの `--gate` |
| `baselines/wheel_gaps.json`・`baselines/drivaer_settings.json` | それぞれのスイートの品質ゲート用の基準（前者は上と同じ Windows・v2.9.1、後者は Linux・`588953b`） | そのスイートの `--gate` |
| `baselines/` 直下のそのほか | 格子の記録（`synthetic`・`showcase`・`large`・`scale` は上と同じマシンで v2.9.1 のメッシャー、`local` は 2026-11 のまま） | 判定状態・セル数・時間の推移を見る `--baseline` |

メッシュの細部はマシンごとに違うので、`--gate` の基準は、変更前のコードを同じマシンで回した `results.json` にするのが確実です。
基準を作ったマシンと違うマシンでは、上の基準は目安になります。
たとえば `python benchmark/run_bench.py benchmark/suites/large.json --baseline benchmark/baselines/gate/large.json --gate --no-images` で大規模ケースを比較できます。

### 接地した車輪と車体のすきま（`wheel_gaps`）

風洞内の車体に4輪を加え、各タイヤが床と2 mm交わる位置まで沈めます。各形状は1004三角形で、
傾けるケースでは風洞を含む領域全体を z 軸まわりに7°回します。格子幅は背景で80 mm、車輪付近で2.5 mmです。

| ケース | 車輪と車体のすきま | 角度 | 基準格子で確認する現象 |
|---|---:|---:|---|
| `car_wheels` | 5 mm | 0° | 最大歪度2.00、体積比0.01未満の面は0 |
| `car_wheels_yaw7` | 5 mm | 7° | 歪度4を超える面が2面 |
| `car_wheels_gap1_yaw7` | 1 mm | 7° | 最小体積1.52×10⁻¹³ m³、体積比0.01未満の面が4面 |

リポジトリのルートで次を実行します。

```sh
python benchmark/make_synthetic.py
python benchmark/run_bench.py benchmark/suites/wheel_gaps.json --baseline benchmark/baselines/wheel_gaps.json --gate --no-images
```

### DrivAer の設定で作るケース（`drivaer_settings`）

Issue #71 の DrivAer Case 2a のメッシュと同じ設定（`mergeRatio: 0`、`exactFeatureCut: false`、`fillThinWalls: 1`）で、
公開の人工形状を作るスイートです。DrivAer のデータを使わずに、その設定で起きる悪化を捕まえるためのものです。

| ケース | 形状 |
|---|---|
| `thin_walls_drivaer` | `synthetic` の `thin_walls`（天井の下に並んだ薄い板） |
| `car_wheels_gap1_yaw7_drivaer` | `wheel_gaps` の `car_wheels_gap1_yaw7`（車輪と車体のすきま 1 mm、7° 傾けた風洞） |

`6d0975a`（薄い壁の接合部の分割）は、DrivAer で体積比 0.01 未満の面を 17 から 57 に増やしました。
このスイートでは、その前の `c2d06a42` を基準にすると、`thin_walls_drivaer` の `nVolRatio05` が 446 から 794 に増えて
`--gate` で失敗します。既定の設定では、両方の版でほとんど同じ数になります。

```sh
python benchmark/make_synthetic.py
python benchmark/run_bench.py benchmark/suites/drivaer_settings.json --baseline benchmark/baselines/drivaer_settings.json --gate --no-images
```

基準（`baselines/drivaer_settings.json`）は `588953b` のメッシャーで、Linux で作りました。`6d0975a` を含むので、
`thin_walls_drivaer` は 794 面です。ほかのマシンでは、変更前のコードで作った `results.json` を基準にしてください。
`thin_walls_drivaer` は WARN です。`fillThinWalls: 1` ではリーク検査で約 3 万本の線が固体の壁を横切っており、その警告が出るためです。
板の厚さ 0.004 は最小セル 0.0104 の半分より薄く、1 回の分割（0.0052）では角の頂点が板に入らないセルが残ります。
2 回以上（既定は 3）なら出ません。

`baseCellSize` を指定しないケースは「外接箱の最長辺 / `cellsAcross`」（既定 24）で決めます。
Thingi10K などは単位や大きさがばらばらなので、この方法で揃えます。

## 人工形状スイート（`suites/synthetic.json`）

一つの形状で一つの壊れ方を狙っています。

| 種類 | ケース |
|---|---|
| きれいな基準 | `sphere`, `cube`, `cube_rotated`（格子に対して傾いた鋭いエッジ）, `cube_aligned`（面が八分木の格子面にぴったり乗る）, `cylinder`, `duct_patches`（ASCII・複数 solid） |
| 鋭い特徴 | `l_bracket`（凹エッジ）, `stepped_shaft`, `star_prism`（36° の凸の角）, `cone_tip`（尖った頂点）, `wedge_10deg` |
| トポロジー | `torus`（穴 1 つ）, `shell_nested`（入れ子の球の間）, `two_spheres`（離れた 2 つの流体） |
| 薄い形状 | `thin_channels`（幅 0.02 の流路）, `thin_walls`（厚さ 0.004 の固体の壁 < 最小セル）, `tapered_slot`（先端の幅が 0 になる溝）, `solid_spike` |
| 三角形の質 | `sliver_cylinder`（縦横比 約300 の細長い三角形） |
| 汚れた入力 | `dirty_flipped`, `dirty_mixed_orient`, `dirty_duplicates`, `dirty_edge_touch`, `dirty_open_box`, `dirty_overlap` |

## 実用的な形状のスイート（`suites/showcase.json`）

実際の流れの問題に近い形状で、入口・出口を別の solid（パッチ）にしてあります。壊れ方を探す人工形状スイートとは逆に、
**きれいにメッシュができる例**を集めたもので、実行例（`docs/examples.html#showcase`、画像は `tools/make_docs_images.py --only showcase`）
にも使っています。8 ケースとも PASS（非直交性 > 70°・歪度 > 4 の面が 0、体積の誤差 0.3% 以内）で、`expect` は `pass` です。

| ケース | 内容 | セル数 | 最大非直交 [°] | 最大歪度 |
|---|---|---|---|---|
| `pipe_elbow` | 円管の 90° エルボ（曲率半径 1.5 D） | 27,869 | 53.3 | 2.24 |
| `helical_coil` | 2.5 巻きのらせん管（コイル式熱交換器） | 98,359 | 62.1 | 2.90 |
| `venturi` | ベンチュリ管（のど 0.4 D、7° のディフューザー） | 24,484 | 57.9 | 2.50 |
| `orifice_pipe` | 鋭いエッジのオリフィス板（開口径 0.5 D） | 19,376 | 57.9 | 1.41 |
| `backward_step` | バックステップ流路（拡大比 2、側面は `symmetry`） | 19,440 | 25.2 | 0.33 |
| `t_junction` | 正方形ダクトの T 字合流（入口 2 つ） | 15,736 | 25.2 | 0.33 |
| `pin_fins` | ダクトを横切る 13 本のピンの千鳥配列（ピンだけレベル 3） | 63,287 | 39.2 | 1.59 |
| `body_in_tunnel` | 風洞の中の鈍頭物体（外部流れ。物体だけレベル 4） | 92,311 | 58.1 | 1.61 |

`helical_coil` は `baseCellSize` 0.025・0.0275 だと歪度 > 4 の面が 1 つ出る（0.02・0.0225・0.03 では出ない）ので、
0.0225 にしています。基準は `baselines/showcase.json`。

## 大きなケースのスイート（`suites/large.json`）

速さ優先の方針（[PLAN.md](PLAN.md)）で、変更の良し悪しを実際の使い方に近い大きさで確かめるためのスイートです。
`examples/stirred_tank` の攪拌槽（4 枚パドル翼＋シャフト）を使い、データのダウンロードは要りません。

| ケース | 内容 |
|---|---|
| `tank_rotor_1m` | 円筒の回転ゾーン、約 100 万セル |
| `tank_stl_rotor` | STL で与えた回転ゾーン |
| `tank_layers` | 全壁に境界層 3 層 |
| `tank_cylindrical` | 円筒ベースメッシュ |
| `tank_tilted` | 攪拌槽全体を傾け、格子に沿うエッジをなくした形（`python make_geometry.py --tilt`）。実際の形状と同じく凸エッジの厳密カットが働くので、その品質と時間の悪化を見張る |
| `tank_stator_1mm` | ローター・ステーター: 翼の外側 1 mm に固定リング、回転ゾーンの界面は隙間の中央（実際に計算したい問題に近い形） |
| `tank_stator_gap` | 同じ形で、`autoGapRefinement` の代わりに `gapRefinement`（流体が 2 mm より薄い所の壁をレベル 5 に）。隙間の判定の時間を見張る |
| `tank_stator_0p5mm` | 同、隙間 0.5 mm（約 200 万セル。15 GB のメモリでは足りず、今は ERROR になる。メモリ削減の目標） |

ステーターのケースには `probes` を付けています。翼の先端の正面で隙間を横切る線分を内側半分と外側半分に分け、
内側半分にセルがあって回転ゾーンに入っていること、外側半分にセルがあってゾーンに入っていないことを確かめます
（隙間がつぶれても体積の差はわずかで、リーク検査にも出ないため）。足りなければ WARN になります。

## 攪拌槽の翼端隙間と軸トルク（`stirred_tank_bench.py`）

翼端の隙間に何セル残るか、生成した回転域で MRF の計算が回るか、格子を細かくすると軸トルクがどれだけ変わるかを、
1 つの例で確かめます（[#68](https://github.com/mmer547/cutmesh/issues/68)）。形状は `examples/stirred_tank` の攪拌槽に、
翼の外側の角から隙間 `--gap` mm（既定 2）の固定リングを付けたもの（`make_geometry.py --stator` と同じ）。
回転域（MRF）は隙間の中央の円筒です。

```bash
python benchmark/stirred_tank_bench.py --out OUT                  # 5 格子のメッシュ、隙間の診断、OpenFOAM（docker）
python benchmark/stirred_tank_bench.py --out OUT --mesh-only      # メッシュと隙間の診断だけ（OpenFOAM なし）
python benchmark/stirred_tank_bench.py --out OUT --grids finer    # 4 段目の格子（約 140 万セル、4 コアで約 50 分）
```

- **格子**: `coarse`・`medium`・`fine`（`finer`）は細分化のレベルを同じにして、基本セルを 20・14.14・10（7.07）mm に
  したもの（どこでもセルが √2 倍ずつ細かい）。`medium_autogap` は `medium` に `autoGapRefinement`（`cellsAcross` 3）を
  加えたもの。`coarse_l3` は `coarse` の翼とリング内面を 1 段粗くしたもの（2 mm の隙間に 2.5 mm のセル）で、
  隙間が所々で閉じる、隙間の診断の回帰ケース（`tests/test_stirred_tank_bench.py`）。
- **隙間の診断**: 翼の先端の面からリングへ向かう線（4 枚 × 高さ 7 × 翼の幅方向 5 = 140 本）を、メッシュの断面で調べる。
  線ごとに、残った流体の幅（本当の幅との比）と、横切るセルの数を数え、流体がなければ「閉塞」とする。
  断面図 `gap_<grid>.png` は、翼の中央高さの水平断面と翼を通る鉛直断面で、閉塞した線と 2 セル未満の線に印を付ける。
- **OpenFOAM**: `examples/stirred_tank/mrf` のケース（層流、ν = 1e-3 m²/s、N D²/ν = 50、回転域 31.416 rad/s）を
  各ケースにコピーし、`Allrun` で `checkMesh` と `simpleFoam`（4 並列）を回す。翼と軸のトルク（軸まわり）は
  forces の関数オブジェクトから取る。`residualControl`（p 1e-6、U 1e-7）で止まり、最後の 1 割の反復でトルクの
  変動が 1e-4 未満なら収束とする。
- 翼の境界条件は `fixedValue`（速度は MRF が回転域の壁に与える）。`rotatingWallVelocity` は壁に垂直な速度成分を
  取り除くので、面が液を押す翼に使うと翼の速度が壁に沿う成分だけになり、トルクを誤る（軸のような回転面にだけ使う）。

結果（2026-12-03、4 コア、Rust 拡張あり、OpenFOAM v2512 を docker で。`baselines/stirred_tank.json`）:

| 格子 | 基本セル | セル数 | 生成 | 隙間の線: 閉塞 / 2 セル未満 | 横切るセル 最小 / 中央 | checkMesh | 反復 | トルク [N m] | finer との差 |
|---|---|---|---|---|---|---|---|---|---|
| coarse | 20 mm | 131,941 | 3.2 s | 0 / 0 | 2 / 2.5 | 歪度 > 4 が 2 面（max 4.55） | 649 | 0.25997 | −2.88% |
| medium | 14.14 mm | 316,768 | 6.5 s | 0 / 0 | 2 / 3 | OK | 1058 | 0.26308 | −1.72% |
| fine | 10 mm | 674,564 | 13.8 s | 0 / 0 | 3 / 4 | OK | 1438 | 0.26685 | −0.31% |
| finer | 7.07 mm | 1,398,755 | 29.0 s | 0 / 0 | 5 / 5 | OK | 1902 | 0.26769 | – |
| medium_autogap | 14.14 mm | 348,552 | 16.1 s | 0 / 0 | 5 / 5 | OK | 1058 | 0.26651 | −0.44% |
| coarse_l3 | 20 mm | 52,835 | 1.5 s | 8 / 19 | 0 / 2 | OK | 382 | 0.21789 | −18.6% |

- 全部のケースが `residualControl` で止まり、最後の 1 割のトルクの変動は 2e-6 以下（`torque_history.png`）。
  非直交角の最大は 63〜66°。
- トルクの変化は coarse → medium で +1.2%、medium → fine で +1.4% と縮まず、この 3 格子はまだ漸近域に入っていない。
  fine → finer は +0.31% で、medium・fine・finer から見積もった外挿値は 0.26794 N m（GCI 0.11%）。ただし見かけの次数
  4.3 は離散化の次数（2）より高いので、外挿値は目安にとどめる。
- 格子による差の大部分は隙間の解像度による。`medium` に `autoGapRefinement` を加えるだけで（セル数 +10%）、
  トルクは finer との差 −1.72% → −0.44% になり、隙間を横切るセルは finer と同じ 5 になった。
- `coarse_l3` は隙間が 140 本中 8 本の線で閉じ、トルクは 18.6% 小さい（粘性によるトルクは半分）。
  `checkMesh` は OK で、体積の差もわずかなので、隙間がつぶれたことはこの診断（または `probes`）でしか分からない。

![翼端の隙間の断面（medium）](../docs/images/stirred_tank_gap_medium.png)
![翼端の隙間の断面（coarse_l3、所々で閉じる）](../docs/images/stirred_tank_gap_coarse_l3.png)
![トルクの履歴](../docs/images/stirred_tank_torque.png)

AMI（スライディングメッシュ）は、`examples/stirred_tank/meshDict_ami.json`（約 10 万セル、層流で 90° 回転）で
openfoam.com v2606 の `pimpleFoam` と OpenFOAM-13 の `foamRun` が最後まで回ること、界面の cyclicAMI の重みが
回転前 1.0000・回転中 0.78〜1.01 であることを確かめています（ガイドの「スライディングメッシュ」）。v1.5.0 では
分割済みケースで AMI を並列に回し、`checkMesh -parallel` を CI で毎回確かめています。

## 高速化の確認用スイート（`suites/scale.json`）

1000 万セルを 1 分で作る目標に向けて、高速化の変更を確かめるスイートです。
傾けた攪拌槽（`tank_tilted` と同じ形状と設定）の解像度だけを上げています。凸エッジの厳密カットと円筒の回転ゾーンが
働くので、公開データの中では実際の対象に一番近い形です。

| ケース | baseCellSize | セル数 | 時間（書き出しと品質チェックまで） | メモリ |
|---|---|---|---|---|
| `tilted_1m` | 0.0052 | 983,169 | 54.7 s | 6.8 GB |
| `tilted_8m` | 0.0024 | 8,256,407 | 339.7 s | 46.3 GB |

（2026-11-21、16 コア Ryzen AI MAX+ 395、Windows、Rust 拡張あり。基準は `baselines/scale.json`）

高速化の PR では、変更前と変更後を同じマシンで回し、`--baseline 変更前/results.json --same-mesh` でメッシュが
バイト単位で同じことを確かめます。`tilted_8m` は約 46 GB のメモリを使うので、最終確認のときだけ回します。

## 現在の結果（2026-11-13、入力 STL の自動修正を入れた後）

synthetic: **PASS 18 / WARN 6 / INVALID 1 / ERROR 1**（ERROR は `dirty_open_box_strict` で期待どおり）、
期待と違うもの 2（`cube_rotated` の歪度、`dirty_open_box`）。local: cyclone・stirred_tank は PASS、bunny は WARN
（歪度 > 4 が 3 面、開いた辺 3 本）。基準は `baselines/*.json`、修正の前の基準は `results/archive/` にある。

cutmesh が入力を自動で直したケースは、notes 欄に `repaired: ...` と出る（ログの `REPAIR:` の行）。
残っている課題と進め方は [PLAN.md](PLAN.md)、これまでの修正とその前後の結果は PLAN.md の「修正履歴」にある。

## 実形状データの入手先

| データ | 用途 | メモ |
|---|---|---|
| [Thingi10K](https://pypi.org/project/thingi10k/) | 量のテスト。メタデータ（閉じているか、自己交差、部品の数）で段階分けできる | `fetch_thingi10k.py`。モデルごとにライセンスが違う。PyPI の 1.2.0 は取り下げ済み |
| Stanford 3D Scanning Repository | 細かいディテール・規模（Dragon, Armadillo, Lucy） | 元のスキャンは穴あり。閉じた版を使うか穴埋めが必要 |
| AhmedML / WindsorML / DrivAerML | CFD 形状 | 外部流れなので「箱 − 車体」の領域を作る必要あり。CC-BY-SA（DrivAerML は公式ページで確認） |
| AAA-100（Zenodo） | 内部流れ・枝分かれした細い管 | 全モデルのオイラー標数が 2（閉曲面） |
