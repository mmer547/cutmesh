# Validation cases

Flow and heat conduction cases with a known answer, on meshes made by cutmesh and solved with OpenFOAM
v2606 (openfoam.com). The results, the figures and the sources are on the documentation site:
[Validation cases](https://mmer547.github.io/cutmesh/en/validation.html).

```bash
cd examples/validation
python make_case.py --list                  # the names of the cases
python make_case.py rotor_mrf --np 4        # the shape, the mesh and the OpenFOAM files in runs/rotor_mrf
runs/rotor_mrf/Allrun                       # solve (load the environment of OpenFOAM first)
python check_case.py runs/rotor_mrf         # compare with the reference values; exit code 1 outside their range
python plot.py runs/rotor_mrf               # the figure (needs matplotlib)
```

- `make_case.py` computes every shape from its dimensions and writes the solver settings. `check_case.py` holds the
  exact solutions, the reference values and their sources.
- `diffusion_block_*` and `turbulent_wedge_*` are on meshes of OpenFOAM's blockMesh, without cutmesh, to compare with.
- Some results are outside their range (`annulus_3`, and the pipes with k-ω SST); the page says why.
- `results.json` holds the results shown on the site (`python check_case.py DIR ... --json`, with the figures of the
  mesh), and the versions they were made with.
- Only numbers to compare with are taken from the sources. No figure, table, data file or geometry of others is
  included, and their authors have not reviewed these results.

## 日本語

答えの分かっている流れと熱伝導の事例です。結果と図、出典は、ドキュメントサイトの
[計算事例](https://mmer547.github.io/cutmesh/validation.html)にあります。

- `make_case.py` は、形状を寸法から作り、格子と OpenFOAM の設定を書きます。`Allrun` で計算し、`check_case.py` で参照値と
  比べ、`plot.py` で図を描きます。
- 出典から引用したのは、比べるための数値だけです。図、表、データファイル、形状データは含みません。
