# 项目展示与答辩提纲

## 90 秒中文介绍

AlignScope 是一个短 DNA 序列比对的参数稳定性分析工具。普通比对给出一组评分参数下的一条最优路径；我想检查改变错配和缺口罚分后，哪些原始位置配对仍然出现。项目用三状态动态规划实现全局和局部仿射缺口比对，扫描显式参数网格，再计算位置级出现频率、参考路径稳定度和覆盖率。固定种子模拟器保存替换、插入、删除及构造映射，用于比较单次路径与筛选后**保留的参考配对**。网页用于交互展示，Python 命令行用于可复现评测。指定条件下已与 Biopython 核对 200 组随机最优得分；高编辑率模拟中筛选略提高 precision、降低 recall，不能声称整体优越。正式研究仍需预先锁定更多条件并分析多最优路径。

## English abstract (for applications)

AlignScope examines how sensitive short DNA pairwise alignments are to scoring choices. It implements global and local affine-gap alignment, scans an explicit parameter grid, and reports how often each original-index residue pair reappears. A seeded simulator records substitutions, insertions, deletions, and the generated source-to-query mapping. A browser interface explains individual cases, while a Python command-line tool produces auditable reports. Exploratory simulations found no path changes at low edit rates and a small precision–recall tradeoff at higher edit rates; they do not establish an overall improvement. Scores matched Biopython on 200 short random cases under specified comparable settings. Broader conditions and complete treatment of tied optima remain future work.

## 三分钟演示顺序

1. 打开本地网站，生成模拟序列并调整错配/缺口参数，指出配对频率随**所选网格**改变，不是置信概率。若已显式获取 RefSeq 片段，可在 `?local=1` 下演示真实案例。
2. 在终端运行 README 的四条命令，打开 `events.json`、`pair_frequency.csv` 与 `runs.csv`；说明随机种子、输入哈希和零基坐标如何支持复现。
3. 展示 Python 与网页共用的 `examples/parity_cases.json` 测试，以及极小序列的独立路径枚举测试。
4. 主动说明当前默认模拟数据过于简单、真实 RefSeq 案例没有逐位金标准、并列最优路径的歧义尚未完整枚举。

## 面试前还需取得的证据

- 公开可访问的仓库和演示网址；当前 Sites 源仓库连接未成功，不能声称已上线。
- GitHub Actions 的真实运行记录；工作流文件已写，尚未推送验证。
- 按预先确定的更多条件得到原始 CSV、汇总图和失败案例；已有的 Biopython 核对仅覆盖短序列与指定可比较配置。
- 作者本人复现命令、核验数据来源与许可，按学校要求披露 AI 辅助。

不要把模拟数据的指标称为临床准确率；不要把五组相关 RefSeq 片段称为具有统计代表性的验证集。
