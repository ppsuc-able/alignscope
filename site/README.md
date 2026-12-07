# AlignScope 网页演示

本目录是 AlignScope 的浏览器端交互演示，使用原生 HTML/CSS/JavaScript。网页在本地浏览器执行 DNA 序列的三状态仿射缺口比对和最多 25 组参数扫描，不上传序列、不使用服务器数据库。公开案例库只含 7 个 RefSeq 来源条目的版本、坐标和链接，组成 5 组对比说明；不公开真实序列。

网页演示与仓库已实现的 Python DNA 核心是两个独立实现。Python 提供模拟评测命令和指定条件下的 Biopython 得分对照；正式论文实验及两种实现的全面一致性验证尚待完成。网页适合交互解释参数敏感性，不可据此宣称测序或临床准确率。默认序列由固定种子模拟生成，结果是实时计算，不是预置实验指标。页面另展示两组探索性模拟的真实运行汇总，原始逐种子记录和重建脚本见根目录 `examples/validation_20261202/` 与 `examples/run_validation.py`。

运行：在仓库根目录执行 `node site/server.cjs`，然后在本机浏览器打开 `http://127.0.0.1:4173/`。需要 Node.js 18+。页面内可粘贴或导入两条 FASTA，选择全局或局部比对、调整打分和扫描半径，查看参数对照表及易变配对，再下载 JSON、CSV 和 Markdown 导师摘要。服务器只监听本机回环地址，不接收上传数据。

测试：`node --test site/tests/*.test.cjs`。公开数据清单不含序列；要运行真实案例，在仓库根目录设置 `ALIGNSCOPE_NCBI_EMAIL` 为你自己的联系邮箱，显式执行 `node site/scripts/fetch-refseq.cjs`，再访问 `http://127.0.0.1:4173/?local=1`。脚本从 NCBI EFetch 获取指定版本与坐标的片段，校验长度和 DNA 字符，计算 SHA-256，保存在被 Git 忽略的 `local-data/refseq_cases.json`，位于网站发布目录之外。若缓存已存在，脚本会联网核对，发现差异不会覆盖。Markdown 摘要只陈述当次浏览器实时计算结果，不代表正式论文实验。

数据来源与许可边界参见仓库 `docs/data_provenance.md`。真实案例没有逐位比对金标准。Python 快速开始见根目录 README。
