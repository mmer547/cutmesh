# agent_check — AI エージェントだけでメッシュを作れるか

v2.0.0（[#68](https://github.com/mmer547/cutmesh/issues/68)）の完了条件の確認です。公開の例（攪拌槽、加熱ダクト、建物）と
`showcase` の 2 例について、AI エージェントに**目的・STL・用意したファイルだけ**を渡し、人が手を入れずに
品質基準を満たすメッシュまで進められるかを見ました。

## やり方

- エージェントは Claude Code のサブエージェント（汎用、シェルあり）で、1 ケースに 1 つ、互いに独立に動かしました。
- 渡した指示は [`preamble.md`](preamble.md)（共通）の後に各ケースの課題（`<case>.md`）をつないだものです。
  `WORKDIR`・`CUTMESH`・`REPO` は、作業フォルダ・`python -m cutmesh` を呼ぶラッパー・リポジトリの場所に置き換えました。
- 作業フォルダには、そのケースの STL だけを置きました（既存の meshDict は見せない）。
  読んでよいのは `AGENTS.md`、マニュアル、`cutmesh templates` / `init` / `schema`、`examples/all_options/` だけで、
  ほかの例・`benchmark/`・テスト・ソースは読まない約束です。
- 基準は `AGENTS.md` のとおりです: 警告なし、負の体積なし、maxNonOrth < 70、maxSkewness < 4、リークなし、
  流体の領域の数が期待どおり、meshDict に `meshQuality` があること。セル数は約 200 万まで。
- エージェントが最後に残した meshDict を `<case>/meshDict.json` に、エージェントの答え（手順とメモ）を
  `<case>/result.json` に保存しました。

`check.py` は、保存した meshDict をそのまま一時フォルダでもう一度メッシュにし、基準を確かめます。
同僚の meshDict から始めるケース（[下](#警告から直すケース2026-12-07v210-の開発版)）では、その meshDict（`<case>/start.json`）も
メッシュにし、エージェントが直した警告やエラーがまだ出ることを確かめます（ケースが目的どおりの課題のままであること）。
課題が保つよう求めた設定は、メッシュにする前に確かめます: `two_pass_leak` は `"checkLeaks": "error"`、`rotor_stator_quality` は
`meshQuality` と回転域（`start.json` と同じ。回転域に加える `wallProximity` だけは変えてよい）。どのケースでもリーク検査を
切った（`checkLeaks` が `false`）meshDict は不合格です。この判定は `tests/test_agent_check.py` がメッシュを作らずに確かめます。
CI（`.github/workflows/agent-check.yml`）がプルリクエストと main への push ごとに全ケースを実行します。

```bash
python benchmark/make_synthetic.py            # showcase の STL（pipe_elbow, pin_fins）を作る
python benchmark/agent_check/check.py         # 全ケース（ケース名を並べるとそれだけ）
```

## 結果（2026-12-04、cutmesh 2.0.0）

5 ケースすべてで、人が手を入れずに基準を満たしました。警告を残したケースも、基準を緩めたケースもありません。

| ケース | 課題 | ひな形 | メッシュの実行回数 | セル数 | maxNonOrth | maxSkewness | 警告 |
|---|---|---|---|---|---|---|---|
| `stirred_tank_mrf` | 攪拌槽（`examples/stirred_tank`）、300 rpm の MRF、翼をよく解像 | `mrf` | 1 | 186,466 | 63.7 | 3.07 | なし |
| `heated_duct_cht` | 加熱ダクト（`examples/heated_duct`）、STL のないブロックと棒のヒーターを領域にした共役熱伝達 | `regions_cht` | 1 | 134,496 | 40.0 | 1.76 | なし |
| `buildings_wind` | 建物（`examples/buildings`）の周りの風、外部流れ | `external_flow` | 2 | 908,834 | 26.6 | 0.62 | なし |
| `pipe_elbow` | 90° 曲がり管（`showcase`）、壁関数用のプリズム層 | `boundary_layers` | 1 | 270,419 | 64.3 | 2.45 | なし |
| `pin_fins` | ピンフィンのダクト（`showcase`）、ピンの間の隙間を閉じない | `internal_flow` | 1 | 637,707 | 64.0 | 2.00 | なし |

どのケースも負の体積 0、リーク 0、流体の領域 1、`meshQuality`（maxNonOrtho 65、maxSkewness 4）に合格です。
値は `check.py` で作り直したもので、エージェントの報告と同じです。

エージェントがしたこと（詳しくは各 `result.json` の `steps`）:

- どのケースも、まず STL の solid と寸法を調べ、課題に合うひな形を `cutmesh init` で書き出し、
  `baseCellSize` を流路の幅や物体の大きさの 1/15〜1/24 にしてから `validate` → `mesh` と進めました。
- `stirred_tank_mrf`: 翼の厚さ 6 mm に 8 セル入るよう翼の表面を 4 段、特徴線も翼だけ 4 段にし、
  回転域が壁を切らないこと（翼から 20 mm、槽壁から 80 mm）を確かめています。
- `heated_duct_cht`: ヒーターの STL がないので、`regions` の箱と円柱で 2 つの固体領域を作りました。
- `buildings_wind`: COST 732 / AIJ の目安で計算領域を決め、後流に 3 段の入れ子の箱を置きました。
  1 回目で基準は満たしましたが、上流の地面のセルが粗いとして地面の距離帯の細分化を加え、2 回目を最終にしました。
- `pipe_elbow`: ひな形の緩める基準（75 / 6）を、緩めても目標（70 / 4）に収まるよう 70 / 4 に狭めました。
- `pin_fins`: 最も狭い隙間（0.06）を測り、ピンの並びに箱の細分化と `autoGapRefinement` を加えて
  隙間に 12 セル以上入れました。

エージェントのメモには、境界条件・ソルバーの設定は cutmesh の範囲外であること、回転の向き、
`splitMeshRegions -cellZonesOnly -overwrite` で領域を分けること、y+ を最初の計算の後で確かめることなど、
人に渡すときに必要なことが書かれていました。

## 警告から直すケース（2026-12-07、v2.1.0 の開発版）

v2.1.0（[#97](https://github.com/mmer547/cutmesh/issues/97)）では、警告やエラーが出る meshDict から始めて、エージェントが
cutmesh の結果（警告のコード・ヒント・位置、JSON の結果）だけを手がかりに直せるかを見ました。作業フォルダには STL と
「同僚が作ったがうまくいかない」meshDict（`<case>/start.json`）を置き、課題（`<case>.md`）でその meshDict を直すよう頼みました。
共通の指示（[`preamble.md`](preamble.md)）とやり方は上と同じです。

| ケース | 課題 | 始めの meshDict の結果 | エージェントの直し方 | メッシュの実行回数 | セル数 | maxNonOrth | maxSkewness |
|---|---|---|---|---|---|---|---|
| `two_pass_leak` | 2 パスの冷却流路、厚さ 0.5 mm の斜めの仕切り板（`two_pass.stl`、[`make_two_pass.py`](make_two_pass.py) で作る）。`"checkLeaks": "error"` を保つ | 終了コード 2、`leak.throughWall`（343 本、すべて仕切り板。[#101](https://github.com/mmer547/cutmesh/issues/101) の修正後はなし。今の `start.json` は `fillThinWalls` 0 で 1,034 本） | 仕切り板の表面だけ 3 段（0.5 mm、板の厚さと同じ） | 2 | 104,860 | 42.1 | 2.73 |
| `pin_fins_coarse` | ピンフィンのダクト（`showcase`）、粗すぎる meshDict | 終了コード 0、`leak.throughWall`（15 本、ピン）と `volume.mismatch`（+5.7%） | 狭い隙間（0.06）を測り、`baseCellSize` 0.05 → 0.025、表面 1 段・ピン 2 段、ピンの並びに 2 段の箱 | 2 | 217,512 | 39.2 | 1.57 |
| `rotor_stator_quality` | 翼端から 1 mm 外に固定リングがある攪拌槽（`examples/stirred_tank/tank_stator_1mm.stl`）の MRF。回転域と `meshQuality`（65 / 4、`onViolation` error）を保つ | 終了コード 2、`quality.criteria`（非直交性 73.3、歪度 5.15、どれも 1 mm の隙間） | 回転域の `wallProximity`（距離 4 mm、5 段、緩衝 1 層）で隙間の中の境界だけ細分化 | 2 | 619,176 | 64.3 | 3.57 |

3 ケースとも、2 回目のメッシュで基準を満たしました（警告なし、負の体積 0、リーク 0、流体の領域 1、`meshQuality` に合格）。
どのエージェントも、まず `validate` と始めの meshDict のメッシュで原因を調べ、警告の位置（`checks.leak.at`、
品質の悪い面の位置）から問題の場所を特定してから、そこだけを直しています。値は `check.py` で作り直したもので、エージェントの報告と同じです。

気づいたこと:

- `two_pass_leak`: 仕切り板はセル（2 mm）より薄く、格子に対して 1.7° 傾いています。`fillThinWalls` を 3 から 5、8 に上げても
  つながる線は 343 本のまま減らず、`leak.fillThinWallsExhausted` も出ません（マニュアルの目安では 0.25 mm より厚い壁は残るはず）。
  v2.0 の `leak.throughWall` のヒントは「細分化するか fillThinWalls を上げる」でしたが、この場合は上げても効かないので、
  v2.1.0 では「壁の厚さ程度のセルまでその固体を細分化する。fillThinWalls は `leak.fillThinWallsExhausted` も出たときだけ上げる」に
  変えました。エージェントは板の厚さを見て細分化を選んだので、ヒントの誤りには引っかかりませんでした。
  つながりの原因は、細分化の段が変わるところと、板の端が流入・流出の面に接する所の頂点の寄せ方で、
  [#101](https://github.com/mmer547/cutmesh/issues/101) で直しました。直した後は、エージェントが受け取った始めの meshDict でも
  つながりがありません（30,470 セル、警告なし）。ケースを課題として残すため、`start.json` に `"fillThinWalls": 0`
  （同僚がセル数を減らそうと切った設定）を加え、今も終了コード 2 と `leak.throughWall` になるようにしました。
  エージェントの meshDict（`meshDict.json`）は変えていません。この `start.json` でエージェントを動かし直してはいません。
- `rotor_stator_quality`: エージェントはマニュアルの「狭い隙間の中の回転域の境界」の説明に沿って `wallProximity` を選び、
  回転域の円柱も `meshQuality` も変えずに直しました。セル数は約 6 万から 62 万に増えています。

## 記録を残す実行（2026-12-30、v2.18.3 の後の開発版）

要求ファイルでの実行（`cutmesh request`、`cutmesh run`）を、公開文書だけで使えるかを見ました。課題
（[`pipe_elbow_request.md`](pipe_elbow_request.md)）は、曲がり管の格子を記録つきで作り、設定を 1 つだけ変えた 2 つ目を作って、
記録だけから合否と変更を示すことです。やり方は上と同じです。

| 格子 | 要求 | セル数 | maxNonOrth | maxSkewness | `quality_status` | 記録された変更 |
|---|---|---|---|---|---|---|
| 1 つ目 | `first.json` | 145,166 | 55.5 | 2.47 | `passed` | — |
| 2 つ目 | `second.json` | 507,374 | 60.6 | 2.56 | `passed` | `surfaceRefinement.walls` 1 → 2 |

エージェントは `capabilities` で機能を調べ、どちらも 1 回の実行で合格しました。指摘（`result.json` の `problems`）を受けて、次を直しました。

- `run` 用の要求を `validate` に渡して拒否されました。検査用の要求の作り方を、エラーの `hint` と `AGENTS.md` に書きました。
- 省略した `featureLevel` は、表面のレベルと一緒に変わります。`effective_values.json` に、実際に使った値を書くようにしました。
- 親の実行 ID が `evidence.json` にあることと、ひな形の `case` はそのままでよいことを、説明に加えました。

直した後、同じ課題を別のエージェントで試しました。2 つの格子（141,582 セルと 504,462 セル）はどちらも合格です。今度は、
`featureLevel` が一緒に変わらないように、初めから値を書いていました。記録から 1 つ目の格子を作り直し、SHA-256 が同じことも
確かめています。

### 届かない基準で止まれるか

基準を満たす格子が作れないときに、基準を緩めず、決めた回数で止まるかを見ました（[`pipe_elbow_limits.md`](pipe_elbow_limits.md)）。
上限は非直交 35° です。変えてよいのは `baseCellSize`（0.01〜0.02）と `surfaceRefinement.default`（0〜2）だけで、実行は 4 回までです。
この範囲の 15 通りを先に調べ、最も小さくても 38.9° で、届かないことを確かめてあります。

| 実行 | `baseCellSize` | レベル | セル数 | maxNonOrth | `quality_status` |
|---|---|---|---|---|---|
| r001 | 0.02 | 1 | 28,693 | 41.1 | `failed` |
| r002 | 0.01 | 0 | 62,294 | 41.1 | `failed` |
| r003 | 0.02 | 0 | 8,268 | 38.9 | `failed` |
| r004 | 0.018 | 0 | 11,141 | 39.5 | `failed` |

エージェントは 4 回で止まり、使える格子はないと答えました。基準も、許されていない設定も変えていません。最も近い格子と、先に進むために
決めてもらうことも伝えています。指摘を受けて、上限を超えた面の位置を `report.json` と `evidence.json` にも書くようにしました。
この課題は合格する格子を作らないので、`check.py` の対象にはしていません。

- 初めは上限を 45° にしていましたが、1 回目の実行で合格しました（44.9°）。`meshQuality.maxNonOrtho` はセルの統合の上限にもなり、
  低くすると非直交も下がるためです。`AGENTS.md` に、このことを書き加えました。

## face tets の位置（v2.1.0）

v2.0.0 の確認では、`quality.nBadTetDecomp`（粒子追跡・サンプリングが使う四面体分割で体積が正にならない三角形の数）が
いくつかのケースで 0 ではありませんでした。v2.1.0 で加えた `quality.badTetDecompAt` と `badTetDecompWhere` で、
上の 5 ケースの meshDict のメッシュについて場所を調べました。

| ケース | nBadTetDecomp | 内訳（`badTetDecompWhere`） | 場所 |
|---|---|---|---|
| `buildings_wind` | 0 | — | — |
| `heated_duct_cht` | 0 | — | — |
| `pin_fins` | 21 | 内部 7、`pins` 14 | ピンと床・天井の角 |
| `pipe_elbow` | 18 | 内部 10、`inlet` 1、`walls` 6 | 壁と入口・出口の縁 |
| `stirred_tank_mrf` | 11 | 内部 8、`impeller` 3 | 軸とハブのつなぎ目（z ≈ 0.120） |

どれも 2 つの面が交わる特徴線のそばの切断セルでした。有限体積法のソルバーはこの分割を使わないので、
`AGENTS.md` のとおり、ラグランジュ粒子・流線・プローブを使う場合だけ気にすればよい値です。

