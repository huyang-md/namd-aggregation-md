# namd-aggregation-md

[![tests](https://github.com/huyang-md/namd-aggregation-md/actions/workflows/tests.yml/badge.svg)](https://github.com/huyang-md/namd-aggregation-md/actions/workflows/tests.yml)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)
![Python](https://img.shields.io/badge/python-3.10%2B-blue)

## Quick start (English)

Preparation, pre-flight checks, resume helpers and post-analysis for **NAMD
small-molecule self-assembly simulations** — scatter a few dozen molecules in
water, let them self-assemble, and measure aggregate size, shape, composition
and (optionally) π-stacking geometry. The in-depth documentation is in
**Chinese** (`docs/`); the tools themselves are language-neutral.

Requirements: Python 3.10+ with numpy. Packmol and VMD are only needed to
*build* systems from scratch — analysis runs on plain trajectories.

```bash
git clone https://github.com/huyang-md/namd-aggregation-md.git
cd namd-aggregation-md
python -m pip install numpy

# two-minute demo: synthesises a 40-molecule case, then analyses it (no MD software needed)
python examples/demo.py
# same idea for the stacking-geometry layer (J/H aggregates)
python examples/demo_stacking.py

# …or run the analysis yourself on the generated case
python scripts/aggregate.py --dir examples/demo-case --traj 04_prod.dcd
# see the aggregates in VMD: load the PSF + trajectory, then source the generated Tcl
python scripts/aggregate.py --dir examples/demo-case --traj 04_prod.dcd --vmd-out
# restarts split the production into segments? pass them all to one analysis
# python scripts/aggregate.py --dir <case> --traj seg1.dcd seg2.dcd --last-ns 50

# run the test suite (113 tests, synthesises its own data)
python -m unittest discover -s tests
# second opinion: recompute the demo cases with an independent implementation built on MDAnalysis
python -m pip install "mdanalysis>=2.7,<3"
python examples/crosscheck_mdanalysis.py
```

`examples/demo.py` builds 40 dye molecules in a 100 Å box — 20 pre-assembled
into a ball, 20 free — and analyses them. Verbatim `summary.txt` of that run:

```text
trajectory : 04_prod.dcd
frames     : 21 (stride 1)
solute     : 40 molecules of {'DYE': 40}
criterion  : contact, cutoff 4.0 A

largest cluster : mean 20.0, max 20, final 20 of 40 molecules
mean cluster    : 1.9 -> 1.9 molecules (stable)
radius of gyration of the largest cluster: mean 7.10 A, last 7.06 A
shape of the largest cluster: sphere 21
radial density peaks at 1.2 A from the cluster centre (core-shell structure if this is not ~0)
```

Deeper reading (Chinese): the 13-step reproducibility tutorial
[`docs/tutorial.md`](docs/tutorial.md) and the tick-box
[`docs/checklist.md`](docs/checklist.md). License: GPL-3.0-or-later.

---

NAMD 小分子自组装模拟的**准备 · 体检 · 续跑 · 分析**工具集。

适用场景：几十个分子用 Packmol 随机分散到水里，跑 NAMD 自发组装。
**分析分两层**：

- **通用层**（`aggregate.py`）——任何自组装都能用：聚集体多大、什么形状、什么组成、
  内部是均一还是核壳。胶束、囊泡、纤维、凝胶、多组分共组装、无机杂化都适用。
- **堆叠几何层**（`analyze.py`，可选）——只对有芳香平面的体系：J/H 判别、层间距、倾角。

不适用：蛋白-配体、膜体系、GROMACS 输入（但 DCD/XTC 之外的读取器可以复用）。

许可证：**GPL-3.0-or-later**（见 `LICENSE`）。你可以自由使用、修改、再分发，
基于本工具的衍生作品也须以同一许可证开源。

> **第一次做？先看 [`docs/tutorial.md`](docs/tutorial.md)。**
> 那份 13 步教程从"定电荷态"讲到"能不能下结论"，每步都有验收标准和常见错误。
> 本 README 是命令速查，教程是完整流程。
>
> 想直接照着打勾？用 [`docs/checklist.md`](docs/checklist.md)，标好了哪几步必须你亲手做。

---

## 1. 安装

### 第 0 步：获取代码

```powershell
git clone https://github.com/huyang-md/namd-aggregation-md.git
```

（不用 git 就在 GitHub 页面 Code → Download ZIP 解压。）

仓库根目录的 `SKILL.md` 是给 AI agent 看的说明文件（ZCode 等工具的 skill 约定）。
**普通用户直接用 `scripts/` 下的脚本即可，可以忽略它**；只有想挂成 agent skill 时，
才把整个 `namd-aggregation-md` 文件夹放到下面任一处：

| 位置 | 生效范围 |
|---|---|
| `<项目>\.dsh\skills\` | 只对该项目 |
| `~\.dsh\skills\` | 该用户所有项目 |
| `<项目>\.agents\skills\` 或 `~\.agents\skills\` | agents 约定 |

**依赖分两档：**

| 用途 | 需要什么 | 怎么装 |
|---|---|---|
| 只读轨迹、做分析 | Python 3.10+ 和 numpy | `pip install numpy` |
| 从零搭体系（`pipeline`） | 再加 **Packmol** 和 **VMD** | `pip install packmol`；VMD 从官网装 |

Packmol 从 v100 起官方提供了 pip 包，自带 Windows/macOS/Linux 二进制，**不需要 Julia，也不需要 conda**：

```powershell
pip install packmol          # 提供 packmol 命令
packmol --version
```

如果 `packmol` 不在 PATH 上，把它所在的目录加到环境变量 `MD_TOOLS_DIR`：

```powershell
setx MD_TOOLS_DIR "C:\Users\<you>\AppData\Roaming\Python\Python313\Scripts"
```

分析部分不需要 NAMD、VMD、GROMACS——只读文件、只写文本和 CSV。

验证安装：

```powershell
python scripts/study_report.py --help
python -m unittest discover -s tests        # 113 个测试，应全过
```

---

## 2. 五分钟上手

手里还没有现成体系？先跑 `python examples/demo.py`——它只用 numpy 合成一个
40 分子的小体系（`examples/demo-case/`），下面第 4a 步的命令可以直接对它练手。

假设你的体系目录长这样（`psf`/`pdb`/`toppar` 在一起）：

```
my-case/
├─ ionized.psf
├─ ionized.pdb
├─ toppar/
└─ 04_prod.dcd
```

```powershell
$S = "<skill 目录>\scripts"

# 想一条命令走完（需要 Packmol 和 VMD）
python "$S\pipeline.py" --dir my-case --name mycase --ligand-pdb mol.pdb `
       --molecules 40 --target-conc-mM 25 --prod-ns 200

# 或者分步做：
# 1) 建立 case.json 和四个阶段的 conf
python "$S\scaffold.py" --dir my-case

# 2) 自动识别分子的芳香环系，写入分析配置
python "$S\inspect_molecule.py" --dir my-case --write

# 3) 跑前体检
python "$S\preflight.py" --dir my-case

# 4a) 通用分析：聚集尺寸、形状、组成、径向密度（任何自组装体系）
python "$S\aggregate.py" --dir my-case --traj 04_prod.dcd --last-ns 50

# 4b) 可选：堆叠几何（只有芳香平面体系才需要）
python "$S\analyze.py" --dir my-case --traj 04_prod.dcd --last-ns 50 --planes ring1 ring1
```

第 4a 步会在 `my-case\analysis\` 下生成：

- `summary.txt` —— 人先看这个。它同时留一份 `aggregate_summary.txt`：第 4b 步的
  `analyze.py` 会把自己的汇总也写成 `summary.txt` 放进同一目录，这份副本保证 4a 的不丢
- `clusters.csv` / `clusters_timeseries.csv` —— 聚集尺寸分布与演化
- `shape.csv` —— 最大簇的 Rg、各向异性、形状分类
- `density_profile.csv` —— 径向密度（判断核壳结构）
- `composition.csv` —— 多组分体系的组成（仅多组分时生成）

第 4b 步另外生成：
- `planes_*_nearest.csv` —— 相邻分子中心距
- `clusters.csv` / `clusters_timeseries.csv` —— 聚集尺寸与演化
- `analyze_summary.txt` —— `analyze.py` 自己的汇总副本（理由同上；此时 `summary.txt` 是它的）

`aggregate.py` 还有两个可选输出：

- `--vmd-out` —— 在 `analysis\` 下生成 `clusters_vmd.tcl`：VMD 里载入 PSF 和轨迹后
  File → Source File… 运行它，聚集体按簇着色（一簇一色，单体灰色，水/离子暗色小点）。
  `examples/demo.py` 生成的小体系已带一个现成的，可以先拿它练手。
- `--plots` —— 需要 matplotlib（缺了自动跳过），生成簇尺寸分布、尺寸与 Rg 时间线、
  径向密度四张 PNG。CSV 永远是主输出，图只是顺手看。

堆叠几何层（`analyze.py`）的练手数据：`python examples/demo_stacking.py`，它会合成
一个标准 J 型堆积的小体系（12 个六元环分子，层间距 3.5 Å、滑移 4 Å）。

---

## 3. 换一个分子要改什么

**通用分析（`aggregate.py`）不需要任何配置。** 它自动找出所有非水非离子的残基当溶质，
多组分体系也一样处理。

**堆叠几何分析（`analyze.py`）才需要指定平面组。** `inspect_molecule.py` 会读拓扑、找环、
按共享边合并成环系、算平面性，把可用的环系写进 `case.json`：

```json
"analysis": {
  "plane_groups": {"ring1": ["C1","C2",...], "ring3": [...]},
  "plane_pair": ["ring1","ring1"],
  "rdf_pairs": [["ring:ring1","ring:ring1"]]
}
```

需要人工确认的只有三件事：

1. **平面性 rms** 应 < 0.2 Å。大于这个值说明那个环系不是平面的（含 sp3 碳），
   拿它当平面会算出没意义的倾角。脚本会自动剔除，但你要确认剔得对。
2. **`plane_pair`** 默认选最大的平面环系与自己做同基团堆叠。想比较不同基团
   （比如"给体 vs 受体"），改成 `["ring1","ring3"]`。
3. **`rdf_pairs`** 可以用原子名（`"C5"`）或**环质心**（`"ring:ring1"`）。
   环质心的好处是不依赖具体原子命名，换分子直接能用。

写完想手改 `case.json`，改完直接重跑 `analyze.py` 即可，不用重新生成 conf。

---

## 4. 命令一览

| 命令 | 干什么 |
|---|---|
| `pipeline.py` | **一条命令走完搭建**：定盒子 → Packmol → psfgen → 加水加离子 → 生成 conf → 体检 |
| `scaffold.py` | 从 `case.json` 生成 min/nvt/npt/prod 四个 conf；`--packmol` 还能按目标浓度算盒子、生成 Packmol 和 VMD solvate 输入 |
| `inspect_molecule.py` | 自动识别溶质与芳香环系，写入分析配置 |
| `preflight.py` | 跑前体检：参数文件、盒子、跨 conf 一致性、`firsttimestep` 与 `.xsc`、磁盘够不够、配置有没有被手改 |
| `restart.py` | 断点续跑：从 `.xsc` 取真实步数、改输出名、算剩余步数和磁盘 |
| `inspect_traj.py` | 轨迹审计：帧数、覆盖区间、缺口/重叠、日志是否正常结束，并给出建议的分析命令 |
| `aggregate.py` | **通用自组装分析**：聚集尺寸、形状（Rg/各向异性）、组成、径向密度；`--vmd-out` 出按簇着色的 VMD 脚本，`--plots` 可选出图 |
| `analyze.py` | 堆叠几何（可选）：RDF / 滑移角 / 层间距 |
| `compare_systems.py` | 多体系可比性：浓度、帧间隔、时长、力场旋钮 |
| `study_report.py` | 把上面几项汇总成"现在能下哪些结论" |

---

## 5. 三条自检线（都很便宜，能省几小时）

1. **平面性 rms < 0.2 Å** —— 大了说明原子组选错。
2. **相邻分子中心距 > 2 Å** —— 小于这个物理上不可能，说明坐标系或原子选择错了
   （`analyze.py` 会自动报 `SANITY FAIL`）。
3. **堆叠层间距中位数 ≥ 3 Å** —— 小于 3 Å 通常是原子组互相穿插，不是真堆积。

---

## 6. 输入约定

脚本假设 NAMD/CHARMM 的常规布局：

- PSF + PDB + `toppar/` 在同一目录
- 阶段命名 `01_min` / `02_nvt` / `03_equil_npt` / `04_prod`（不匹配就用 `scaffold.py --force` 重建）
- 轨迹 `.dcd` + 日志 `.log` 同名
- 生产轨迹被断点续跑切成几段时，`--traj` 可一次给多个文件：按步号排序拼接、
  重叠帧自动裁掉、覆盖洞如实报告（`inspect_traj.py` 审计后直接给出建议命令）；
  窗口里帧距不一致时（如 10 ps 接 100 ps）默认抽稀到最粗帧距，`--keep-mixed` 保留全部帧
- 重启文件 `X.restart.coor/.vel/.xsc` 或 `X.coor/.vel/.xsc`

DCD 读取器兼容：NAMD 的 6 值单元胞记录、9 值记录、以及 VMD 导出的无步长信息轨迹
（后者需要 `--frame-ps` 指定帧间隔）。

---

## 7. 测试

```powershell
python -m unittest discover -s tests        # 113 个测试
```

测试不需要任何 MD 数据——DCD/PSF/PDB/XSC 都由测试自己合成。覆盖：

| 测试文件 | 覆盖什么 |
|---|---|
| `test_core.py` | DCD/PSF/PDB/XSC 解析、周期边界、分子解缠绕、多段轨迹合并、混合帧距抽稀 |
| `test_generators.py` | 盒子反算、Packmol/VMD 脚本、四个 conf 的生成与回读 |
| `test_checks.py` | conf 解析、漂移检测、`firsttimestep` 校验、可比性判定 |
| `test_analysis.py` | 回转半径与形状分类、跨边界和比半盒更长的聚簇、渗流判定、接触搜索（与穷举逐对对比）、簇判据 |
| `test_outputs.py` | VMD 按簇着色脚本、PNG 出图（出图部分装了 matplotlib 才跑） |
| `test_docs.py` | 编码/BOM、语法、无个人数据、每个工具的 `--help` |

"无个人数据"这条检查文档和脚本里不能出现 Windows 用户目录；与自己工作相关的私有词条
（体系名、本机路径、具体数值）不要写进仓库——放进不提交的 `tests/forbidden.local.txt`
（每行一个正则，`.gitignore` 已忽略它），测试会一并检查。检查失败时只报文件和行号，
不回显命中的内容。

其中几条是**回归测试**，专门盯住真出现过的 bug：

- `test_unwrap_molecule_stays_in_global_frame` —— 分子解缠绕曾把每个分子重新以自身为原点，
  导致所有分子间距离作废
- `test_gather_cluster_rejoins_across_boundary` —— 聚集体跨周期边界时 Rg 曾被算得明显偏大
- `test_gather_cluster_keeps_a_cluster_larger_than_half_the_box_whole` —— 簇比半个盒子长时，
  远端的分子被折到了错误的周期像上，Rg 偏大、形状误判
- `test_contact_search_finds_tip_to_tip_contacts_of_long_molecules` —— 质心预筛只用固定的 12 Å
  余量，长分子首尾相接的接触被漏掉
- `test_a_cluster_joined_to_its_own_image_is_reported_as_such` —— 连到自身周期像的簇
  曾被当成普通簇报出 Rg 和形状
- `test_import` 与 `test_hand_written_conf_is_not_drift` —— 老项目接入后不应产生误报

### 第二种意见：和独立实现对数

`tests/` 里的测试是用工具自己的代码写文件、再用自己的代码读——能盯住回归，但证明不了
算法本身是对的。`examples/crosscheck_mdanalysis.py` 补上这一半：

```bash
python -m pip install "mdanalysis>=2.7,<3"
python examples/crosscheck_mdanalysis.py
```

它用 MDAnalysis 读同一批合成轨迹，用**另一套写法**重算簇大小、回转半径、形状量和堆叠
直方图——原子对直接全搜、不做质心预筛，广度优先找簇，沿接触关系逐个分子展开簇，
幂迭代求平面法向量——和 `scripts/` 不共享任何代码。四个算例，每一种都曾让工具出过错：

| 算例 | 盯的是什么 |
|---|---|
| `demo-case` | 紧凑簇（基线） |
| `crosscheck-column-case` | 比半个盒子长的离散簇：展开时远端不能被折到错误的周期像上 |
| `crosscheck-ring-case` | 连到自身周期像的簇：必须判为 `percolating`，不能报 Rg |
| `demo-stacking-case` | 滑移角、法向量夹角、层间距、最近邻直方图逐 bin 对数 |

任何一个数字不一致，退出码就是 1。这个检查不是摆设：修复前的代码在 column 算例上
Rg 报 29.5 Å（独立实现 27.8 Å），在 ring 算例上把贯穿盒子的网络判成"棒状"。

GitHub Actions 会在每次 push 时于 Linux 和 Windows 上各跑 Python 3.10 和 3.12（见
`.github/workflows/tests.yml`），每个任务都跑上面的测试、两个 demo 和 MDAnalysis 交叉验证。

---

## 8. 边界

- 脚本**不启动** NAMD，只生成输入和读结果。运行请自行提交。
- 聚集尺寸依赖判据（接触/质心、cutoff），换判据数字会变；报告时写明判据。
- 跨体系比较尺寸前，必须确认浓度、帧间隔、时长、力场旋钮一致——
  `compare_systems.py` 和 `study_report.py` 就是干这个的。
- **分析默认盒子是长方体**（三个角都是 90°），周期性边界按长方体处理。用
  `useFlexibleCell yes` 这类会让盒子剪切的条件跑出来的轨迹，跨边界的距离只是近似；
  这时汇总里会出现 `BOX WARNING` 行（偏离多少度、多少帧），看到它就不要把接触、RDF、
  层间距当作精确值引用。本工具自己搭的体系（`useFlexibleCell no`）不受影响。
- **Rg 按原子数加权**（含氢原子），不是文献里常见的质量加权；和文献值比较时注意口径。

---

## 许可证

Copyright (C) 2026 huyang-md

本程序是自由软件：你可以依据自由软件基金会发布的 GNU 通用公共许可证第 3 版
（或你选择的任何更新版本）的条款重新分发和/或修改它。

本程序的分发是希望它有用，但不提供任何担保，甚至不提供适销性或特定用途适用性的
默示担保。详见 LICENSE（GNU GPL v3 全文）。

This program is free software: you can redistribute it and/or modify it under
the terms of the GNU General Public License as published by the Free Software
Foundation, either version 3 of the License, or (at your option) any later
version. See LICENSE for the full text.
