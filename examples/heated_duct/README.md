# Heated duct (regions)

A multi-region example of cutmesh v1.3.0: a square duct with a heater block and a heater rod
inside, meshed together. The mesh follows the region surfaces; `heater`, `rod` and the rest,
`fluid`, become cell zones, and cutmesh writes `constant/regionProperties`.

```bash
python make_geometry.py                   # duct.stl (already in the repository)
python -m cutmesh meshDict.json           # case/constant/polyMesh (about 18,000 cells)
cd case
splitMeshRegions -cellZonesOnly -overwrite
checkMesh -allRegions
```

`splitMeshRegions` makes one mesh per region (`constant/fluid/polyMesh`, ...) with the
interfaces as `mappedWall` patches (`fluid_to_heater`, `heater_to_fluid`, ...), ready for
`chtMultiRegionSimpleFoam`.

## Conjugate heat transfer

`cht/` holds a steady conjugate heat transfer case for this mesh (`chtMultiRegionSimpleFoam`,
OpenFOAM.com v2512):

- **fluid** (`fluid`): laminar air (perfect gas, constant cp = 1005 J/(kg K), mu, Pr = 0.7), no
  gravity. Inlet 0.05 m/s at 300 K, outlet at a fixed pressure (temperature `inletOutlet`),
  adiabatic duct walls (`walls`).
- **solids**: `heater` is aluminium (kappa = 200 W/(m K)) generating 20 W, `rod` stainless steel
  (kappa = 16 W/(m K)) generating 10 W (`scalarSemiImplicitSource` on `h`,
  `system/<solid>/fvOptions`).
- **interfaces**: `compressible::turbulentTemperatureCoupledBaffleMixed` on `fluid_to_heater` /
  `heater_to_fluid` and `fluid_to_rod` / `rod_to_fluid`.

```bash
python -m cutmesh meshDict.json           # case/ with constant/regionProperties
cp -r cht/. case/                         # cht/ has no regionProperties: cutmesh's is kept
cd case && ./Allrun                       # splitMeshRegions, then chtMultiRegionSimpleFoam
```

Copy `cht/` after meshing: cutmesh writes `constant/regionProperties` on every run, and the case
files do not hold one. `Allrun` splits the mesh, copies `0.orig` to `0` and runs the solver
(1500 iterations, about a minute). Function objects write the heat flow through the walls of
every region (`wallHeatFlux`) and the mass and enthalpy flows of the inlet and the outlet
(`surfaceFieldValue`) to `postProcessing/`.

In parallel (v1.5.0): add `"decompose": {"n": 4}` to the meshDict, and cutmesh writes the case
decomposed (`processor0` .. `processor3`); `./Allrun.parallel` instead of `./Allrun` splits the
regions in each part (`splitMeshRegions -cellZonesOnly -overwrite -parallel`), copies `0.orig`
into every `processor*/0` (the fields set the processor patches with
`caseDicts/setConstraintTypes`) and runs `chtMultiRegionSimpleFoam -parallel`.
`python benchmark/check_cht.py --parallel 4` checks it the same way (the CI runs it too): the
balances close as in the serial run (the enthalpy flow is off by 2.1e-7 of the heat generated).

With an MRF rotor in the fluid (#81): add a rotating zone (`rotatingZones`, MRF) inside the fluid
to the meshDict. cutmesh then writes the regions to `constant/polyMesh/regionZones` and the
rotor to `cellZones`, and `constant/fluid/MRFProperties`; `Allrun` and `Allrun.parallel` split
by `regionZones` (`splitMeshRegions -cellZonesFileOnly regionZones`), so the rotor stays a cell
zone of the fluid. `python benchmark/check_cht.py --rotor` (with `--parallel 4` too) checks it
with a rotor between the block and the rod: the interface balances close as before (within
6e-6 of the heat generated), the enthalpy flow is 30.026 W for the 30 W generated (8.8e-4,
inside the 2% tolerance; 2e-6 without the rotor).

`python benchmark/check_cht.py` does all of this (with docker, `--native` or `--wsl DISTRO`) and
checks the heat balance; the checkMesh CI runs it. Each run writes to a new folder
`benchmark/results/cht/<date-time>`; an `--out` folder must be new or empty (nothing is deleted). Result (OpenFOAM v2606, 1500 iterations, 61 s):

| check | value | expected |
|---|---|---|
| heater interface, fluid side / solid side | +20.0000 W / −20.0000 W | equal and opposite |
| rod interface, fluid side / solid side | +10.0000 W / −10.0000 W | equal and opposite |
| heat leaving each solid | 20 W, 10 W | its source |
| enthalpy flow out of the duct, cp (Σ(φT)out + Σ(φT)in) | 29.9999 W (error 2e-6) | 20 + 10 W |
| mass flow out / in | 0.00928823 kg/s | equal |

The air warms up by 3.21 K on average; the heater reaches 353 K and the rod 335 K. The balances
close to a few 1e-6 of the heat generated once the run is steady (about 800 iterations); the check
allows 2%.

## 共役熱伝達（日本語）

`cht/` は、このメッシュで定常の共役熱伝達を解くケース一式です（`chtMultiRegionSimpleFoam`、
OpenFOAM.com v2512）。

- **流体**（`fluid`）：層流の空気（完全気体、cp = 1005 J/(kg K) 一定、粘度一定、Pr = 0.7）、
  重力なし。入口は 0.05 m/s・300 K、出口は圧力固定（温度は `inletOutlet`）、ダクトの壁
  （`walls`）は断熱です。
- **固体**：`heater` はアルミニウム（熱伝導率 200 W/(m K)）で 20 W、`rod` はステンレス鋼
  （16 W/(m K)）で 10 W の発熱です（`h` への `scalarSemiImplicitSource`、
  `system/<固体>/fvOptions`）。
- **界面**：`fluid_to_heater` / `heater_to_fluid` と `fluid_to_rod` / `rod_to_fluid` に
  `compressible::turbulentTemperatureCoupledBaffleMixed`。

上のコマンドのとおり、メッシュを作ってから `cht/` を写します。cutmesh は毎回
`constant/regionProperties` を書き直し、`cht/` にはこのファイルがないので、cutmesh の書いたものが
残ります。`Allrun` が分割、`0.orig` から `0` への写し、計算（1500 反復、約 1 分）を行います。
各領域の壁を通る熱流量（`wallHeatFlux`）と、入口・出口の質量流量とエンタルピー流量
（`surfaceFieldValue`）が `postProcessing/` に書かれます。

並列で回すとき（v1.5.0）は、meshDict に `"decompose": {"n": 4}` を足すと、cutmesh が分割済みの
ケース（`processor0`〜`processor3`）を書きます。`./Allrun` の代わりに `./Allrun.parallel` が、各部分の
中での領域の分割（`splitMeshRegions -cellZonesOnly -overwrite -parallel`）、`0.orig` から各
`processor*/0` への写し（場は `caseDicts/setConstraintTypes` で processor パッチの条件を決める）、
`chtMultiRegionSimpleFoam -parallel` を行います。`python benchmark/check_cht.py --parallel 4` が同じ
確認を行い（CI でも回す）、収支は直列と同じく閉じます（エンタルピー流量の誤差は発熱の 2.1e-7）。

流体の中に MRF の回転域を置く場合（#81）：meshDict の `rotatingZones`（MRF）に流体の中の回転域を
加えると、cutmesh は領域を `constant/polyMesh/regionZones` に、回転域を `cellZones` に書き、
`constant/fluid/MRFProperties` も書きます。`Allrun`・`Allrun.parallel` は `regionZones` で分ける
（`splitMeshRegions -cellZonesFileOnly regionZones`）ので、回転域は流体のセルゾーンとして残ります。
`python benchmark/check_cht.py --rotor`（`--parallel 4` も可）が、ブロックと棒の間に回転域を置いて
確かめます。界面の収支はこれまでどおり閉じ（発熱の 6e-6 以内）、エンタルピー流量は発熱 30 W
に対し 30.026 W（8.8e-4。許容 2% の内。回転域なしでは 2e-6）です。

`python benchmark/check_cht.py` がこの手順と熱収支の確認をまとめて行います（docker、`--native`、
`--wsl ディストリビューション`）。checkMesh の CI でも回します。出力は毎回新しいフォルダー
`benchmark/results/cht/<日時>` に書きます。`--out` は新しいか空のフォルダーに限ります（何も消しません）。結果（OpenFOAM v2606、1500 反復、61 秒）：
界面の熱流量は流体側 +20.0000 W・固体側 −20.0000 W（heater）、+10.0000 W・−10.0000 W（rod）で、
各固体の発熱と一致します。出口と入口のエンタルピー流量の差 cp (Σ(φT)出口 + Σ(φT)入口) は
29.9999 W（誤差 2e-6）で、発熱の合計 30 W と一致します。空気の平均の温度上昇は 3.21 K、
ヒーターは 353 K、棒は 335 K になります。定常になると（約 800 反復）収支は発熱の数 1e-6 まで
合います。確認の許容は 2% です。
