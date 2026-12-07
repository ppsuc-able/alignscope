# 数据、依赖与许可来源

本表记录项目来源与依赖。公开的 [`site/dist/data/cases.json`](../site/dist/data/cases.json) 仅记录 7 个 RefSeq 片段的 accession.version、1 基闭区间坐标、来源链接和 5 组对比说明，**不含真实序列、序列 SHA-256 或预计算案例得分**。最初本地缓存于 2026-11-27 从 NCBI EFetch 获取；后续使用者需显式运行获取脚本并记录各自获取日期。Python 运行核心采用标准库；Biopython 与 NumPy 是可选正确性核验依赖，版本见 [`requirements-validation.txt`](../requirements-validation.txt)。

| 对象 | 固定版本或标识 | 来源与许可说明 | 仓库处理 |
|---|---|---|---|
| 自生成模拟序列 | 由脚本版本、配置与随机种子确定 | 项目原创；明确标注模拟数据 | 发布生成脚本和参数，不把模拟数据称为实验数据 |
| 人类 HBB mRNA | `NM_000518.5` | [NCBI RefSeq 记录](https://www.ncbi.nlm.nih.gov/nuccore/NM_000518.5)；[NCBI 数据政策](https://www.ncbi.nlm.nih.gov/home/about/policies/) | 仅版本、两段坐标和来源链接 |
| 人类 HBD mRNA | `NM_000519.4` | [NCBI RefSeq 记录](https://www.ncbi.nlm.nih.gov/nuccore/NM_000519.4)；同上政策 | 仅版本、两段坐标和来源链接 |
| 小鼠 Hbb-bt mRNA | `NM_008220.5` | [NCBI RefSeq 记录](https://www.ncbi.nlm.nih.gov/nuccore/NM_008220.5)；同上政策 | 仅版本、两段坐标和来源链接 |
| 人类 ACTB mRNA | `NM_001101.5` | [NCBI RefSeq 记录](https://www.ncbi.nlm.nih.gov/nuccore/NM_001101.5)；同上政策 | 仅版本、一段坐标和来源链接 |
| Biopython | `1.88` | [PyPI 包页面](https://pypi.org/project/biopython/1.88/)；[官方授权说明](https://biopython.org/wiki/SourceCode) | 仅正确性测试依赖，不复制源码 |
| NumPy | `2.2.6` | [PyPI 包页面](https://pypi.org/project/numpy/2.2.6/)；具体许可见随包 LICENSE | Biopython 的锁定间接依赖，运行核心不用 |
| Matplotlib / Streamlit | 未选定 | 若将来采用，再核验版本与许可证 | 当前代码不依赖 |
| pytest | `8.4.2` | [PyPI 包页面](https://pypi.org/project/pytest/8.4.2/)；MIT | 仅测试依赖，不复制源码 |

项目自身拟采用 MIT；它不改变第三方数据或软件的原许可。NCBI 分子数据采用官方使用政策，而非统一的 SPDX 许可证；这 7 个片段不得标为 MIT 数据。[NCBI 数据政策](https://www.ncbi.nlm.nih.gov/home/about/policies/)说明其本身不对分子数据设置使用或分发限制，也不替原提交者转让可能存在的权利。作者已决定公开仓库仅分享定位信息和获取脚本。真实序列片段通过 [NCBI EFetch](https://www.ncbi.nlm.nih.gov/books/NBK25499/) 的 `nuccore`/FASTA 接口获取；`site/scripts/fetch-refseq.cjs` 仅在使用者显式调用时联网，生成被 Git 忽略的 `local-data/refseq_cases.json`，不进入网站发布目录。完整依赖树的许可证和学校的引用格式仍**需我确认**。

真实 RefSeq 案例没有逐位比对金标准，只用于展示参数敏感性，不能作为生物学准确率验证集。
