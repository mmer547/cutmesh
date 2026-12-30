# cutmesh — OpenFOAM 用の八分木カットセル・メッシャー

**日本語** | [English](README.en.md)

STL の**内部**（または箱から物体を除いた外部流れの領域）に八分木ベースの多面体メッシュを生成し、OpenFOAM の
`constant/polyMesh` を直接書き出すメッシャーです。八分木のセルを STL で直接切断（カットセル）して
壁面を作ります。穴のある STL も、流体の中の点（`insidePoint`）を与えればメッシュにできます。

使い方のマニュアルと実行例のメッシュ画像は、ドキュメントのページ（`docs/`、GitHub Pages:
https://mmer547.github.io/cutmesh/ ）にあります。

## 特徴

- **STL 内部のメッシュ**: solid 名ごとに壁パッチを作り、パッチ・特徴線・体積領域ごとに細分化レベルを指定できる。
  曲がった面は、1 セルで面の向きが変わる角度の上限からレベルを自動で選べる（`curvatureRefinement`）
- **外部流れ**: 箱から物体を除いた領域（`externalFlow`）。閉じていない物体も扱える
- **穴のある STL**: 流体の中の点（`insidePoint`）から STL を越えずに塗って内外を決める。面のセルの約 1.5 倍より小さい穴は
  閉じたものとして扱い、大きい穴は場所と経路を示して止まる（v2.4.0 から）
- **snappyHexMesh のケースから**: `snappyHexMeshDict`・`blockMeshDict` を meshDict に変換する（`cutmesh convert`）か、
  そのままメッシュにする（`cutmesh mesh -case DIR --snappy`）。パッチ名は snappyHexMesh と同じ（v2.3.0 から）
- **入力形式**: STL（ASCII・バイナリ）、Wavefront OBJ、レガシー VTK、gzip で圧縮したファイル。solid の名前の付け替えと
  まとめ（`patchNames`）、パッチのグループ（`patchGroups`）
- **鋭角エッジの保持**: 凸・凹の特徴線に沿ってカット面を折り曲げ、節点をエッジ上へ寄せる
- **薄い形状への対処**: セルより薄い隙間・壁を検出して細分化し、流体の閉塞や壁の消失（リーク）を防ぐ。
  隙間の幅に合わせた自動細分化（`autoGapRefinement`）もある
- **境界層**: 壁パッチにプリズム層を追加（cutmesh 以外で作った polyMesh にも使える）
- **回転ゾーン（任意）**: 円筒（寸法または STL で指定）を**メッシュ生成の一部として**切断し、
  円筒面そのものを内部面にする。`cellZone`・向き付きの界面 `faceZone`・`MRFProperties` の雛形を出力する。
  スライディングメッシュ（AMI）用に、界面を 2 つのパッチに分けて `dynamicMeshDict` を書くこともできる
- **円筒ベースメッシュ（任意）**: 回転機械向けに、八分木の根を軸まわりの同心ブロックにできる
- **名前付き領域（任意）**: 固体やヒーターの領域をセルゾーンにして、共役熱伝達用の `regionProperties` も書く（`regions`）
- **分割済みケース（任意）**: `processor*` も書く（`decompose`）
- **AI エージェント向け**: 結果を JSON で出し（`--json`）、警告に変わらないコードを付ける。品質基準（`meshQuality`）を
  破れば終了コードで分かる。手順は `AGENTS.md`
- **記録を残す実行と Python API**: `cutmesh run` は、使った入力、品質の判定、変更点、チェックサムを格子と一緒に残す。
  Python からは `cutmesh.mesh` などで呼べる（v3.0.0 から）
- **依存が少ない**: Python 3.9+, numpy, scipy（断面図に matplotlib）。メッシュ生成に OpenFOAM は不要。
  メッシュ生成のほぼ全段階を Rust 拡張で並列化している（wheel に入っている）

> メッシュ品質は `checkMesh` と同じ式の自前チェック（`cutmesh/quality.py`）で確認しています。OpenFOAM 本体
> （v2512）の `checkMesh` は公開の例にだけ CI でかけているので、自分の形状では使用前に手元で `checkMesh` を実行してください。

## インストール

**wheel（おすすめ）**: [GitHub の Releases](https://github.com/mmer547/cutmesh/releases) から、自分の OS 用の
wheel（`cutmesh-<版>-cp39-abi3-<OS>.whl`。Linux・Windows・macOS、Python 3.9 以上で共通）をダウンロードしてインストールします。macOS arm64（Apple Silicon）の wheel はメジャー版（vX.0.0）だけにあります。ほかの版は sdist から入れます（Rust が要ります）。
Rust 拡張が入っているので、ビルドは要りません。PyPI には公開していません。

```bash
pip install cutmesh-3.0.0-cp39-abi3-win_amd64.whl     # ダウンロードした wheel のファイル名
cutmesh --version
```

**ソースから**: Rust ツールチェーン（cargo）があれば、`pip install .`（`maturin` でビルドされる）で Rust 拡張ごと入ります。

```bash
pip install -e .                      # 開発用（Rust 拡張もビルドされる）
python tools/build_rust.py            # インストールせずに、リポジトリ直下から使う場合の Rust 拡張のビルド（[詳細ガイド](docs/guide.md#高速化rust-拡張)の「高速化」）
```

インストールしない場合はリポジトリ直下から `python -m cutmesh` で実行するか、`PYTHONPATH` にリポジトリのディレクトリを通してください。
Rust 拡張は必須です（v2.5.0 から。ビルドしていないと、方法を示すエラーで止まります）。

## 使い方

```bash
cutmesh meshDict.json [-case DIR] [-noCheck]    # python -m cutmesh でも同じ（cutmesh mesh と同じ）
cutmesh validate meshDict.json                  # メッシュを作らずに入力を検査
cutmesh check meshDict.json                     # 書き出したメッシュを検査
```

最小限の `meshDict.json`（STL 内部だけのメッシュ）:

```json
{
  "domain": "model.stl",
  "baseCellSize": 0.01,
  "surfaceRefinement": { "default": 2 },
  "patchTypes": { "inlet": "patch", "outlet": "patch" },
  "case": "case"
}
```

全項目を書いたひな形は [`examples/all_options/meshDict.json`](examples/all_options/)（既定で使わない機能にも全部の項目の例付き）です。

`case/constant/polyMesh` が書き出され、続けて品質チェックの結果がログに出ます（`-noCheck` で省略）。
セル数・品質・警告（コード付き）・エラーは `case/cutmesh_report.json` にも書かれ、`--json` を付けると同じ JSON が標準出力に出ます（スクリプトや AI エージェント向け。終了コードは 0 成功・1 入力の誤り・2 品質の基準・3 その他・130 中断）。

Python からは `cutmesh.mesh("meshDict.json")` で呼べます。条件、判定、チェックサムの記録を残すときは `cutmesh run` を使います（マニュアルの[記録を残す実行](https://mmer547.github.io/cutmesh/manual.html#record)と[Python から使う](https://mmer547.github.io/cutmesh/manual.html#api)）。

### 例題（攪拌槽）

`examples/stirred_tank` は、槽＋4枚パドル翼＋シャフトの形状に回転ゾーンを置いた例です。

```bash
cd examples/stirred_tank
python make_geometry.py               # サンプル STL を生成
cutmesh meshDict.json                 # → case/constant/polyMesh, case/constant/MRFProperties
python run.py                         # 断面図も欲しい場合 → slice_z.png, slice_y.png
```

`rotatingZones` を消せば、同じ形状で回転ゾーンのないメッシュになります。ほかの例（スライディングメッシュ、円筒ベースメッシュ、境界層、ローター・ステーター）の一覧は[詳細ガイド](docs/guide.md#例題のファイル)にあります。

### ひな形と AI エージェント

```bash
cutmesh templates                                   # ひな形の一覧（内部流れ・外部流れ・MRF・AMI・領域・円筒ベース・境界層）
cutmesh init --template mrf -o mycase/meshDict.json # ひな形から meshDict を作る
```

AI エージェント向けに、手順と警告の直し方をまとめた [`AGENTS.md`](AGENTS.md)、Agent Skill の [`skills/cutmesh/SKILL.md`](skills/cutmesh/SKILL.md)、ドキュメントサイトの [`llms.txt`](https://mmer547.github.io/cutmesh/llms.txt) があります（マニュアルの「ひな形と AI エージェント」）。攪拌槽・加熱ダクト・建物などの課題で、エージェントがこれらだけを読んでメッシュを作った記録（警告からの修正、記録を残す実行、届かない基準で止まる試験も）が [`benchmark/agent_check/`](benchmark/agent_check/README.md) にあります。

## ドキュメント

| 内容 | 場所 |
|---|---|
| マニュアル（インストール、使い方、meshDict の全キー、回転ゾーン、スライディングメッシュ、円筒ベースメッシュ、境界層、コマンドとオプション、既知の制約） | [ドキュメントのサイト](https://mmer547.github.io/cutmesh/manual.html) |
| meshDict のキーの一覧（検索・入力の補助つき） | [meshDict リファレンス](https://mmer547.github.io/cutmesh/meshdict.html)、仕様の JSON スキーマ [`docs/meshdict.schema.json`](docs/meshdict.schema.json) |
| 記録を残す実行、Python API | [マニュアルの「記録を残す実行」](https://mmer547.github.io/cutmesh/manual.html#record)と[「Python から使う」](https://mmer547.github.io/cutmesh/manual.html#api)、スタディの例 [`examples/study`](examples/study/) |
| Q&A（うまくいかないときの見る所と、設定の変え方） | [Q&A](https://mmer547.github.io/cutmesh/faq.html) |
| 計算事例（解析解や文献の値と比べた 10 の事例） | [計算事例](https://mmer547.github.io/cutmesh/validation.html)、作り方は [`examples/validation`](examples/validation/) |
| 実行例とメッシュの画像 | [実行例](https://mmer547.github.io/cutmesh/examples.html) |
| 詳しい説明（例題のファイル、meshDict の表、各機能の詳細、Rust 拡張と書き出し形式、アルゴリズム、検証結果、診断ツール、入力の検査と STL の修正、既知の制約） | [詳細ガイド](docs/guide.md) |
| 版ごとの変更 | [CHANGELOG](CHANGELOG.md)、[Releases](https://github.com/mmer547/cutmesh/releases) |
| meshDict の互換性（メジャー版のあいだキーの削除・改名・意味の変更をしない。2.0 も 3.0 も、それまでのキーをすべて保つ） | [マニュアルの「meshDict の互換性」](https://mmer547.github.io/cutmesh/manual.html#compat) |
| ベンチマークと品質ゲート | [`benchmark/README.md`](benchmark/README.md) |
| 計画と不具合 | [Issues](https://github.com/mmer547/cutmesh/issues) |

## ライセンス

MIT ライセンスです（[LICENSE](LICENSE)）。wheel に組み込まれる Rust のクレートと標準ライブラリの著作権表示は [LICENSE-THIRD-PARTY.txt](LICENSE-THIRD-PARTY.txt) にあります。

## 商標

cutmesh は OpenFOAM の一部ではなく、OpenFOAM 用のメッシュ（`constant/polyMesh`）を書き出す独立したツールです。

This offering is not approved or endorsed by OpenCFD Limited, producer and distributor of the
OpenFOAM software via www.openfoam.com, and owner of the OPENFOAM® and OpenCFD® trade marks.
