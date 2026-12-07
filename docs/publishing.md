# 首次发布到 GitHub

目标仓库：<https://github.com/ppsuc-able/alignscope>。项目本地 Git 已有审核过的首次提交；本机的网络连接目前无法直达 GitHub，因此可使用浏览器上传。**只上传 `results/publish_upload/alignscope/` 文件夹内的内容**；该文件夹由本地提交自动复制，避开了原工作区里的其他课程文件和被忽略的真实 RefSeq 缓存。

1. 在目标仓库打开 **Add file → Upload files**。
2. 打开本地 `results/publish_upload/alignscope/`，把里面的文件和文件夹拖入 GitHub 上传区。确认预览中有 `.github/workflows/ci.yml`、`.github/workflows/pages.yml`、`README.md`、`LICENSE`、`site/dist/index.html`，且没有 `local-data/`、`examples/refseq_scores.local.json`、`exam-preview/` 或 `site/.openai/`。
3. 提交说明可填 `Initial AlignScope release`。上传后检查仓库根目录与 README 是否正常。
4. 在仓库 **Settings → Pages** 将 Build and deployment 的 Source 设为 **GitHub Actions**。打开 Actions 中的 `Website` 工作流，如首次 push 未自动部署，可点 **Run workflow**。部署成功后，实际公开网址通常为 `https://ppsuc-able.github.io/alignscope/`；必须打开验证后才能向导师宣称可访问。
5. 在 Actions 检查 `Tests` 工作流。若失败，记录失败日志，先修复再打 `v0.1.0` tag。建议在仓库 About 填写描述 `DNA alignment parameter stability analysis with reproducible synthetic benchmarks`，Topics 可填 `bioinformatics`、`dna-alignment`、`python`、`reproducible-research`。

后续若本机 Git 网络恢复，可从本地仓库使用 `git push -u origin main`，但浏览器上传会创建另一个首次提交；届时应先 `git fetch origin` 并核对历史，不能强推覆盖线上提交。
