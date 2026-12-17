# 水力压裂模拟笔记

正文在 content，静态站点在 docs。直接打开 docs/index.html 即可离线阅读。图、Python 示例及 KaTeX 0.16.22 均已随站点提供，许可证见 docs/assets/KATEX-LICENSE.txt。

## 编辑

在本目录使用 Python 3.10 或更新版本执行

~~~sh
python -m pip install -r requirements.txt
python build.py
~~~

编辑 content/*.md 后重新构建。行内公式使用单美元符，独立公式使用双美元符。Python 代码块使用三个波浪号。新增课文时复制已有 Markdown 的结构，使用英文文件名，在 catalog.md 中添加指向生成的 .html 文件的链接。导航由 build.py 的 NAV 管理。图和代码放在 docs/assets。仅使用可信作者提交的 Markdown。

## 发布

将本目录作为独立 GitHub 仓库根目录，提交源码和 docs，推送到 main。在 Settings → Pages 选择 Deploy from a branch，选 main 和 /docs，保存。之后提交构建后的 docs 即可更新。网站使用相对路径，支持仓库子路径。无需部署 Python 服务。也可将 docs 的内容复制到其他静态服务器。

[GitHub Pages 官方设置指南](https://docs.github.com/en/pages/getting-started-with-github-pages/configuring-a-publishing-source-for-your-github-pages-site)

示例为教学推导，不包含现场数据或商业求解器源码。
