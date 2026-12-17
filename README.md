# 水力压裂模拟笔记

[在线目录](https://cugzhaoheng.github.io/fracture-notes/catalog.html) · [发布状态](https://github.com/cugZhaoHeng/fracture-notes/actions/workflows/pages.yml)

## 只改 Markdown 即可发布

在 GitHub 编辑 `content/` 下的 Markdown，提交到 main 或合并到 main。GitHub Actions 会构建并部署网站，无需提交 HTML。构建失败时可在发布状态页查看日志，上一次成功部署仍可访问。

- 修改目录文字请编辑 `content/catalog.md`，保留现有编号。
- 第一课和第二课分别在 `content/width.md` 和 `content/flow.md`。
- 给目录中尚无链接的章节新增正文时，使用两位章号命名。例如新建 `content/chapter-09.md`，首行写 `# 裂缝内流体质量守恒`。构建时会自动给第 9 章加链接。目录里手写的链接优先。
- 自定义文件名需要在目录中手动添加相应的 .html 链接。图片与示例放在 docs/assets 下。行内公式使用单美元符，独立公式使用双美元符，代码块可用三个波浪号。

## 可选的本地预览

在本目录使用 Python 3.10 或更新版本执行

~~~sh
python -m pip install -r requirements.txt
python build.py
~~~

构建后打开 docs/index.html 即可离线阅读。KaTeX 0.16.22 许可证见 docs/assets/KATEX-LICENSE.txt。Pages 的发布源应保持为 GitHub Actions，工作流见 .github/workflows/pages.yml。

[GitHub Pages 官方设置指南](https://docs.github.com/en/pages/getting-started-with-github-pages/configuring-a-publishing-source-for-your-github-pages-site)

示例为教学推导，不包含现场数据或商业求解器源码。
