# AlignScope：DNA 序列比对的参数稳定性分析

AlignScope 回答一个问题：**改变打分参数后，哪些残基配对仍然保留？** 项目提供 Python 命令行核心和独立的浏览器交互演示，面向短 DNA 序列的教学与方法探索。稳定频率只描述所选参数网格，不能解释为生物学真值或统计置信度。

## 当前状态与研究定位

已实现并在本地运行验证：Python 3.13 上的 DNA/IUPAC 全局与局部仿射缺口比对、显式参数网格扫描、固定种子模拟数据、基于生成映射真值的评测命令、JSON/CSV 导出、14 项 Python 测试；浏览器端交互及 14 项 Node.js 测试。Python 与网站是**独立实现**；已有 5 个共用短序列示例和 5 个本地缓存 RefSeq 案例的得分一致性检查，尚无全面跨实现验证。指定参数范围内已与 Biopython 比较 200 组随机最优得分及 5 组本地真实案例得分；公开仓库只包含 RefSeq 来源元数据，真实序列相关测试需先显式获取。蛋白质模式、Streamlit、PNG 图和长序列优化未实现。

常规成对比对器返回给定参数下的一条最优路径；AlignScope 检查路径对错配与缺口罚分的敏感性。[Biopython PairwiseAligner](https://biopython.org/docs/latest/Tutorial/chapter_pairwise.html) 已能做成熟的成对比对。本项目贡献是**参数敏感性的解释及可复现评测**，不声称改进基础比对算法，也不替代 BLAST 数据库检索。论文可围绕需求、算法设计、实现、模拟对照、真实案例和局限展开；预先确定的问题见 [实验计划](docs/experiment_plan.md)，面试展示顺序见 [项目介绍提纲](docs/project_pitch.md)。

著作权人按作者提供的信息填写为 `hongyuhao`。作者已决定公开仓库只提供 RefSeq 版本号、坐标和显式获取脚本；学校论文模板仍**需我确认**。公开仓库地址为 [GitHub: ppsuc-able/alignscope](https://github.com/ppsuc-able/alignscope)。网站公开地址须以 GitHub Pages 的实际部署结果为准。

## 算法与复杂度

Python 核心采用 Gotoh 三状态动态规划：`M` 表示残基配对，`I` 表示 A 中残基对 B 中缺口，`D` 表示 B 中残基对 A 中缺口。长度 `k` 的缺口得分为 `gap_open + (k-1) × gap_extend`。DNA/IUPAC 模糊字符按集合等概率相容模型打分。全局模式从终点回溯；局部模式以零重启，从最高分单元回溯。并列最优时采用确定性顺序，`has_tie_on_traceback` 仅提示所选路径上观察到的并列。

一次比对时间和空间均为 `O(mn)`；`K` 组扫描时间为 `O(Kmn)`。各配置的配对集合以原始序列索引 `(i,j)` 计数，频率是包含该配对的配置数除以 `K`。输出参考路径平均稳定度、覆盖率和逐配置 Jaccard。不同评分配置的原始得分**不能直接比较大小**。详细转移方程和边界见 [架构文档](docs/architecture.md)。

模拟器保存替换、插入、删除事件及构造时的源到查询索引映射。`benchmark` 对比单次参考比对与**从参考路径中**按频率阈值保留的配对，计算 precision、recall 和保留比例。后者是一条兼容的部分路径；不能把不同最优路径中的高频配对拼成一条对齐。须同时报告 precision 和 recall。

## 环境、依赖与安装

Python 核心仅用标准库，要求 Python 3.10+。实际验证环境为 Python 3.13.18；其他版本尚未验证。可选测试工具见 [requirements.txt](requirements.txt)，独立得分核验依赖在 [requirements-validation.txt](requirements-validation.txt) 中锁定为 Biopython 1.88、NumPy 2.2.6；标准库 `unittest` 本身不需安装依赖。网页需要 Node.js 18+；本地验证用 Node.js 24.20.0。

```bash
python -m venv .venv
# Windows PowerShell: .venv\Scripts\Activate.ps1
# Linux/macOS: source .venv/bin/activate
python -m pip install -e .
python -m alignscope --help
```

如无法安装包，可在仓库根目录把 `src` 加入 `PYTHONPATH` 后运行 `python -m alignscope`。

## 快速开始：全离线模拟与评测

以下输入均为**模拟数据**。命令成功时打印输出目录；输入错误返回非零状态并在标准错误输出原因。

```bash
python -m alignscope simulate --length 120 --sub-rate 0.04 --ins-rate 0.01 --del-rate 0.01 --seed 20261127 --out results/demo_data
python -m alignscope align --seq-a results/demo_data/reference.fa --seq-b results/demo_data/query.fa --out results/demo_align
python -m alignscope scan --seq-a results/demo_data/reference.fa --seq-b results/demo_data/query.fa --grid examples/scan_grid.json --out results/demo_scan
python -m alignscope benchmark --length 120 --repeats 20 --seed 20261127 --grid examples/scan_grid.json --out results/demo_benchmark
```

`simulate` 输出 `reference.fa`、`query.fa`、`events.json`；`align` 输出 `alignment.json`、`alignment.txt`；`scan` 输出 `summary.json`、`pair_frequency.csv`；`benchmark` 输出逐种子的 `runs.csv` 与 `summary.json`。这些路径位于被忽略的 `results/`，可由命令重建。

**模拟评测的观察**：探索性低编辑率、120 nt 的 20 个种子中，参考路径稳定度均为 1；提高编辑率后，80 nt 的 20 个种子出现少量路径变化。随后按[预先写定的四组留出种子方案](docs/holdout_protocol.md)运行 80 个新模拟样例：高编辑率组的频率筛选在平均 precision 上升的同时使 recall 下降，低编辑率组也有轻微的 recall 损失。所有样例都是模拟数据，不能据此宣称生物学或总体方法优越。原始记录、精确条件、均值和正确性检查见 [验证记录](docs/validation.md)；运行 `python examples/run_validation.py` 与 `python examples/run_holdout.py --out results/holdout_replay` 可分别重建。

## 输入输出与局限

- `--seq-a`、`--seq-b` 各接收恰好一条非空 DNA/IUPAC FASTA；接受 `ACGTRYSWKMBDHVN`，拒绝 `U`、蛋白质字符、多记录和超长输入。内部索引零基、区间半开。
- `--mode` 为 `global` 或 `local`。默认 `match=2`、`mismatch=-3`、`gap_open=-5`、`gap_extend=-1`。匹配得分非负，其余得分非正，均须为有限数。网格格式见 [示例 JSON](examples/scan_grid.json)。
- Python 每条序列最多 1000 nt、网格最多 64 组；网页每条最多 240 nt、最多 25 组。单次比对保存完整矩阵，不适用于全基因组。三状态模型不允许直接相邻的反向缺口，因此某些低缺口罚分配置与 Biopython 可得不同分数；见 [已知模型差异](docs/validation.md#已知的模型差异)。
- `alignment.json` 含得分、对齐字符串、坐标、并列提示及输入 SHA-256；`pair_frequency.csv` 列为 `index_a,index_b,count,frequency`。模拟真值来自生成过程，不能当作真实生物实验金标准。
- 公开网页案例库只展示七个 RefSeq 片段的版本号、坐标和五组对比说明，不提供真实序列，也不预计算得分。使用者可显式运行 `node site/scripts/fetch-refseq.cjs` 在本地获取，随后访问 `http://127.0.0.1:4173/?local=1` 启用案例计算。五组案例没有逐位真值；SHA-256 只校验本地获取的文件。

## 网站与测试

```bash
node site/server.cjs
# 在本机打开 http://127.0.0.1:4173/
python -m unittest discover -s tests -q
node --test site/tests/*.test.cjs
```

网页支持 FASTA 导入、全局/局部比对、邻近参数扫描、位置稳定性、RefSeq 来源目录和 JSON/CSV/Markdown 导出，见 [网站说明](site/README.md)。仓库内含 GitHub Pages 部署工作流；首次上传后须在仓库 Settings → Pages 将发布源设为 GitHub Actions，部署成功后再验证公开地址。Python 测试用独立枚举短序列路径、回溯重评分及 Biopython 核对得分，并覆盖 IUPAC、模拟重现性和 CLI 全流程；Biopython 测试需要先安装 `requirements-validation.txt`。真实片段对照测试在未获取本地数据时会跳过。已配置 GitHub Actions 在 Windows/Linux、Python 3.10/3.13 和 Node.js 24 上运行测试；跨平台结果须以仓库 Actions 的实际运行记录为准。

## 目录与模块

| 路径 | 职责 |
|---|---|
| `src/alignscope/core.py` | DNA/IUPAC 评分、Gotoh 比对、参数扫描 |
| `src/alignscope/data.py` | FASTA 校验、固定种子模拟、哈希 |
| `src/alignscope/cli.py` | `simulate / align / scan / benchmark` |
| `tests/`、`site/tests/` | Python 与浏览器测试 |
| `site/dist/` | 浏览器演示和案例数据 |
| `docs/` | 架构、实验计划、来源与 AI 使用说明 |

## 开源、贡献与联系

代码按 [MIT](LICENSE) 发布，著作权人为 `hongyuhao`。第三方数据不随代码自动获得 MIT 授权。真实序列版本、坐标和数据政策见 [来源说明](docs/data_provenance.md)。欢迎在 [GitHub 仓库](https://github.com/ppsuc-able/alignscope)提交包含最小输入、参数、版本、预期与实际输出的 Issue；修改算法时请增加边界测试。维护者联系方式**需我确认**，不在此编造。

AI 辅助范围及作者核验责任见 [人工智能工具使用说明](docs/ai_usage.md)。
