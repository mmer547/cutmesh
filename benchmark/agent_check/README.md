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
