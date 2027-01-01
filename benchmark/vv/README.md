# V&V 試験：球の体積と、傾斜円管の圧力損失

格子幅や、形状と背景格子の相対位置を変えたとき、形状と圧力損失にどれだけ誤差が出るかを、厳密解と比べて版ごとに記録します（#181）。
球 12 件と円管 9 件の計 21 件です。

| | 条件 | 比べる値 |
|---|---|---|
| 球 | 直径 D = 0.1 m、固定した箱 [0, 0.2]³ m。D/h = 16、32、64 × 中心のずれ δ/h = 0、0.25、0.5、0.75（x 方向） | 体積 πD³/6 |
| 円管 | D = 10 mm、長さ 20D、円周 512 分割。D/h = 12、24、48 × 管軸の角度 0°、15°、45°。Re = 100 の発達した層流 | 5D と 15D の断面の差圧 32ρνU(10D)/D² = 0.32 Pa |

これは**検証（Verification）**です。実験との比較はしていないので、結果の `validation_status` はいつも `not_evaluated` です。

## 実行

必要なもの：Rust の拡張（`python tools/build_rust.py`）、`numpy`、`scipy`、`matplotlib`、`manifold3d`、OpenFOAM v2512
（既定は Docker のイメージ `opencfd/openfoam-default:2512`。`--native` なら PATH にあるもの）。

```bash
python benchmark/vv/vv.py list --set full                         # ケースの名前
python benchmark/vv/vv.py run --set pr --out vv_out               # PR で回す 6 件
python benchmark/vv/vv.py run --set full --out vv_full            # 全 21 件
python benchmark/vv/vv.py run --set full --repeat 3 --out vv_3    # 3 回測り、ばらつきをまとめる
python benchmark/vv/vv.py compare benchmark/vv/reference.json vv_full   # 保存してある結果と比べる
python benchmark/vv/vv.py run --set diagnostics --out vv_diag     # 原因の切り分け（下記）
```

終了コードは、0 が合格（一部のケースだけのときは、その全ケースが合格）、1 が使い方の誤り、2 が不合格です。

`--out` は空のフォルダに限ります。中には次のものができます。

| ファイル | 内容 |
|---|---|
| `summary.md`、`errors.png` | 判定、誤差の表と図（全解像度） |
| `results.json`、`results.csv` | 比較値、許容値、判定の理由、格子品質、時間、ピークメモリ、Git の SHA、実行環境 |
| `cases/<名前>/result.json` | 1 ケースの測定値と、検査ごとの結果 |
| `cases/<名前>/` | cutmesh の記録（`runs/`）、ログ、円管は反復の履歴 `history.csv`。合格したケースの格子と場は消します（`--keep` で残す） |

CI（`.github/workflows/vv.yml`）は、PR で 6 件、夜間に全 21 件を回します。

## 合格の条件

目標は `criteria.json` にあり、測定の前に決めたものです。**結果に合わせて緩めません。**

- **球**：最細格子の全位置で、体積の誤差が厳密値と STL のそれぞれに対して 0.1% 以下。位置による幅が 0.1 ポイント以下。STL 自身の体積誤差は 0.01% 以下。
- **円管**：最細格子の全角度で、差圧の誤差が 1% 以下。角度による幅が 1 ポイント以下。
- **解像度**：最も粗い格子の最悪の誤差が目標を超えるなら、最細格子ではそれより小さいこと。

数値を見る前に、各ケースが次の検査を全部通る必要があります。欠けた検査は不合格です。

1. `cutmesh validate` → `request` → `run --json` が終了コード 0。`report.json` と `evidence.json` の run_id、終了コード、チェックサムが合い、`quality_status` が `passed`。
2. cutmesh を使わない検査（`vv_mesh.py`）：体積、閉じ方、面の順序、連結、境界が閉じた面であること。
3. OpenFOAM の `checkMesh` が Mesh OK。ここまで通った格子だけを解析に渡します。
4. 球：球の近くの格子幅が h で、格子面が箱の角を基準に並んでいること（格子が球と一緒に動いていないこと）。
5. 円管：最後の 100 反復の**すべて**で、残差、差圧の変動、流量の不均衡が許容内。反復は 5000 回まで。断面の面積と流量が理論値の 5% 以内（断面の取り違えを見つけるためで、精度の目標ではありません）。

結果の欠測、重複、非有限値、別の回や別の入力の結果の混入も不合格です（`vv_judge.py`、テストは `tests/test_vv.py`）。

一部のケースだけを回したときは、目標を `not_evaluated` とし、合格とは書きません。

## 結果の読み方

- **収束**：3 つの解像度の差が単調に縮まない系列は「monotonic: no」と示します。GCI は、観測した次数が 2 ± 0.5 に収まる系列だけに参考として載せ、判定には使いません。
- **体積**：面を、頂点の平均の点から扇形に分けた三角形で計算します。反った面では、OpenFOAM や cutmesh の値とわずかに違います（D/h = 16 の球で体積の 0.02% 以下）。
- **断面**：5D と 15D から、どちらも直径の 100 万分の 1 だけずらしています。0° では断面が格子の面と重なり、OpenFOAM が両側のセルを切って面積を 2 倍に数えるためです。
- **円管の計算の始まり**は一様な流速で、解からは始めません。

## 目標を外れたとき

`--set diagnostics` のケースで、原因を分けます。

- `pipe_n*_a00_block`：`blockMesh` の構造格子。ここでも外れるなら、解析の設定か離散化の誤差です。
- `pipe_n*_stl1024`、`sphere_*_stl8`：STL を細かくしたもの。結果が変わるなら、STL の分割の誤差です。

どちらでもなければ、切断セルによる誤差です。
