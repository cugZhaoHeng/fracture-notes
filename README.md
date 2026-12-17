# 水力压裂模拟笔记

[在线目录](https://cugzhaoheng.github.io/fracture-notes/catalog.html) · [发布状态](https://github.com/cugZhaoHeng/fracture-notes/actions/workflows/pages.yml)

## 阅读和运行

9 篇 45 章按目录顺序阅读。各章代码独立运行，使用 Python 3.10 或更新版本。科学计算示例另需 NumPy、h5py，重绘插图需要 Matplotlib 和中文字体。运行 `python figures.py` 可重建第 7、15、16、18、22、43 章的图。已提交的图可直接用于网页构建。

## 只改 Markdown 即可发布

在 GitHub 编辑 `content/` 下的 Markdown，提交到 main 或合并到 main。GitHub Actions 会构建并部署网站，无需提交 HTML。构建失败时可在发布状态页查看日志，上一次成功部署仍可访问。

- 修改目录文字请编辑 `content/catalog.md`，保留现有编号。
- 第一课和第二课分别在 `content/width.md` 和 `content/flow.md`。
- 除第 6、8 章外，按两位章号编辑文件，如 `content/chapter-09.md`。第一行写一级标题。构建时会按目录编号自动添加链接，手写链接优先。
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

## 复算与绘图

章节页的两个下载按钮分别提供绘图脚本和独立算例。建议使用 Python 3.10，安装 NumPy 和 Matplotlib 3.6 或以上版本，配置微软雅黑或 Noto Sans CJK SC 等中文字体。图中的数值对应绘图脚本，算例可能采用另一组输入。浮点数末位会随环境变化。

仅在本地审阅过代码后运行 `python render_lessons.py --start 8 --end 8` 重绘第 8 章，省略参数会重绘全部 45 张图。脚本会执行 Markdown 中带有 `<!--plot:08-->` 这类编号的 Python 代码块。修改图形时把生成的 PNG 和 Markdown 一起提交。常规文字更新只需提交 Markdown，发布流程不执行正文中的 Python。
