# Changelog

本文件记录所有对外可见的变更。格式遵循 [Keep a Changelog](https://keepachangelog.com/zh-CN/1.1.0/)，
版本号遵循语义化版本（破坏行为 → 主版本，新功能 → 次版本，修复 → 补丁）。

## [Unreleased]

### Added
- 非长方体盒子的告警：盒子的角偏离 90° 超过 0.5° 时，`aggregate.py` 和 `analyze.py`
  的汇总给出 `BOX WARNING` 行（偏离多少度、涉及多少帧）。分析里的周期性边界处理
  默认盒子是长方体，被剪切过的盒子上跨边界的距离只是近似——以前这一点没有任何提示
- `analyze.py` 的簇统计报告渗流：最大簇连到自身周期像时，汇总给出 `PERCOLATION`
  行，与 `aggregate.py` 是同一判据；只跑堆叠层的人不会再把网络当成大聚集体
- `study_report.py` 在没有 `shape.csv` 时，从汇总的 `PERCOLATION` 行读取渗流帧数

### Changed
- `aggregate.py` 汇总里，末帧渗流时 Rg 的末值标为 `last discrete frame`
  （原来写 `last`，容易被当成最后一帧的值）
- `tests/test_docs.py` 的个人数据检查：通用规则（Windows 用户目录）留在测试里；
  维护者自己的私有词条——体系名、本机路径、具体数值——放在不提交的
  `tests/forbidden.local.txt`（每行一个正则），检查失败时只报文件和行号，不回显内容

## [1.2.0] - 2026-12-20

### Added
- `aggregate.py` / `analyze.py` 的 `--traj` 接受多个轨迹文件：按 DCD 步号排序拼接、
  重叠帧自动裁剪（续跑会重写边界帧）、覆盖洞报告——断点续跑切成几段的生产轨迹
  现在一条命令直接分析"最后 50 ns"；`inspect_traj.py` 审计后打印建议的分析命令
- `--keep-mixed`：窗口内帧距不一致时保留全部帧，并在 `summary.txt` 记录各段的
  时间占比与帧数占比
- `study_report.py` 自动发现 `<root>/<体系>/analysis/summary.txt`（自家工具的默认
  输出布局），不再需要手动复制汇总文件
- CI 增加 `windows-latest`（与 ubuntu × Python 3.10/3.12）
- `aggregate.py` 识别渗流：最大簇沿分子间的接触关系展开，若绕周期边界一圈闭合
  （连到自己的周期像），`shape.csv` 该帧记为 `percolating`，Rg 与形状量为 `nan`，
  `summary.txt` 增加 `PERCOLATION: ... in N of M frames` 一行；这些帧不计入平均 Rg
  和径向密度
- `examples/crosscheck_mdanalysis.py`：用建立在 MDAnalysis 上的独立实现重算合成算例
  的簇大小、回转半径、形状量和堆叠直方图，与工具逐帧、逐 bin 对数，不一致则退出
  码为 1；CI 的每个任务都跑
- `study_report.py` 读取 `aggregate.py` 的 `shape.csv`：表下列出最大簇渗流（贯穿
  周期盒子）的帧数与占比；某体系大部分帧都渗流时，"Largest cluster is a discrete
  object" 这一条判为 BLOCKED

### Changed
- 帧时间改为 DCD 步号基准：续跑段的第 0 帧不再被当作 t=0，时间轴落在真实模拟时间上
- 混合帧距（如 10/100 ps 混采）的时间轴与 `--last-ns` 选窗按每帧真实时间计算
- 窗口内帧距不一致时默认抽稀到最粗的帧距（每帧代表相同时间），不再按帧平均
- 测试与 demo 合成的 PSF/DCD 改为符合标准格式：PSF 带全部段落、原子行用 CHARMM
  的列宽，DCD 头带单元胞标志——第三方读取器（如 MDAnalysis）可以直接读这些文件

### Fixed
- `pipeline.py --help` 在西欧区域的 Windows 控制台（cp1252）下因帮助文本里的带圈数字
  无法编码而崩溃；帮助文本改为纯 ASCII，并加回归测试（所有工具的 `--help` 在 cp1252
  编码下必须成功）
- 混合帧距体系下输出 CSV 报 `TypeError`（时间轴判据误用了统一帧距）
- "mixed spacing" 标签按整条时间线而非所选窗口判断，帧距均匀的窗口被误标
- **最大簇比半个盒子长时 Rg 偏大、形状误判**：每个分子都相对簇的第一个分子取最近
  像，远端的分子被折到了错误的周期像上（在真实轨迹上，簇越大偏得越多，Rg 和形状
  都随之失真）。改为沿接触关系逐个分子展开
- **接触判据漏掉长分子首尾相接的接触对**：质心预筛只用固定的 12 Å 余量，而长分子
  首尾相接时质心距可以远大于 cutoff + 12 Å，被漏掉的接触会把本应相连的簇拆开。
  改为按每个分子自身半径给出的精确界限，`analyze.py` 的簇统计同步修正
- **两个分析工具互相覆盖汇总**：`aggregate.py` 和 `analyze.py` 都把 `summary.txt`
  写进 `<目录>\analysis\`，后跑的把先跑的换掉——跑完 `analyze.py` 之后，
  `aggregate.py` 的平均 Rg、形状统计就不在了。现在各自另存一份
  `aggregate_summary.txt` / `analyze_summary.txt`，`summary.txt` 仍是后跑的那个工具的

## [1.1.0] - 2026-11-22

### Added
- `aggregate.py --vmd-out`：生成按簇着色的 VMD Tcl 脚本——一簇一色、单体灰色、
  水/离子暗色小点，在 VMD 里 source 即可直接"看见"聚集体；demo 已默认生成
- `aggregate.py --plots`：可选 matplotlib 出图（簇尺寸分布、尺寸与 Rg 时间线、
  径向密度），未安装 matplotlib 时自动跳过；CSV 仍是主输出
- `examples/demo_stacking.py`：堆叠几何层（`analyze.py`）的零依赖 demo——
  合成 J 型堆积数据，2 分钟跑通 J/H 判别、层间距与 RDF
- Issue 模板（bug / feature request）

### Changed
- `.gitignore` 忽略规则推广为 `examples/*-case/`：任何 demo 的产物目录自动覆盖，
  不再逐个手写

## [1.0.1] - 2026-11-22

### Added
- `CITATION.cff`：仓库页出现 "Cite this repository" 按钮

### Changed
- `.gitignore` 显式忽略 `examples/demo-case/`，不再依赖 `*.dcd`/`*.psf` 通配符覆盖

### Fixed
- `examples/demo.py` 结尾提示改为绝对路径，从任何工作目录复制粘贴都能运行

## [1.0.0] - 2026-11-22

### Added
- 首次公开发布。体系搭建：`pipeline.py` 一条命令走完定盒子 → Packmol → psfgen →
  加水加离子 → 生成 conf → 体检；`scaffold.py` / `inspect_molecule.py` / `preflight.py` /
  `restart.py` / `inspect_traj.py` / `aggregate.py` / `analyze.py` / `compare_systems.py` /
  `study_report.py`
- 通用自组装分析（任何溶质）与可选堆叠几何分析（J/H 判别、层间距、滑移角）
- 13 步可复现教程（`docs/tutorial.md`）与可打勾清单（`docs/checklist.md`）
- 62 个自合成数据的单元测试与 GitHub Actions CI（Python 3.10 / 3.12）
- 零依赖 demo（`examples/demo.py`）
