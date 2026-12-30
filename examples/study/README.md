# A parameter study

`study.py` meshes a square duct with every combination of the values in `study.json`, and keeps a
record of each run. It shows how to drive cutmesh from a script or an AI agent; cutmesh itself has no
study manager.

```bash
cd examples/study
python study.py --out runs        # 6 cases
```

- `study.json` names the settings that may change, with their unit and range, and the limits: the
  number of cases, the total time, and the retries of a run. Nothing else changes.
- `cutmesh request duct.json --set KEY=VALUE` writes the request of a case, and `cutmesh run` carries it
  out. The first case is the parent (`--parent`, `--reason`) of the others, so
  `runs/rNNN/manifest.json` lists what each one changed.
- `runs/summary.json` has one row per case. `usable` is true only with exit code 0 and
  `quality_status` `passed`. The meshes are not ranked: that needs a simulation.

## 日本語

`study.json` に書いた値のすべての組み合わせで、正方形ダクトの格子を作る例です。実行ごとの記録が
`runs/rNNN/` に、一覧が `runs/summary.json` に残ります。

- 変えてよい設定、単位、範囲と、上限（ケース数、時間、再試行の回数）は `study.json` に書きます。
- 最初のケースをほかのケースの親とし、変えた設定と理由を `manifest.json` に残します。
- 品質基準に合格した格子だけを `usable` とします。順位付けはしません。計算の結果が必要だからです。
