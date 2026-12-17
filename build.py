"""Compile Markdown into portable, offline HTML for GitHub Pages."""
from pathlib import Path
import re
from zipfile import ZIP_DEFLATED, ZipFile
from urllib.parse import urlsplit
from html import escape

import markdown

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "docs"
NAV = {"index": "首页", "catalog": "目录", "pkn": "PKN 八课", "width": "开度", "flow": "流量"}
FIG = """<figure><div class="fighead">PKN　/　定高裂缝截面 <span>H = 20 m</span></div>
<svg viewBox="0 0 400 244" role="img" aria-label="沿 X 看，Y–Z 截面为椭圆">
<defs><pattern id="grid" width="20" height="20" patternUnits="userSpaceOnUse"><path d="M20 0H0V20" fill="none" stroke="#bfd8dc" stroke-width=".8"/></pattern>
<linearGradient id="water"><stop stop-color="#67c4c8"/><stop offset="1" stop-color="#d2eeeb"/></linearGradient></defs>
<rect width="400" height="244" fill="url(#grid)"/>
<ellipse cx="174" cy="122" rx="57" ry="101" fill="url(#water)" stroke="#006e76" stroke-width="2"/>
<path d="M174 10V234M25 122H340" stroke="#517c83" stroke-dasharray="4 4"/>
<path id="dim" stroke="#b54924" stroke-width="2"/>
<g font-size="13" fill="#164854"><text x="28" y="26">+10 m</text><text x="28" y="227">−10 m</text><text x="183" y="18">Z</text><text x="347" y="127">Y</text><text x="265" y="225">开度方向已放大</text></g>
<text id="width" x="174" y="110" text-anchor="middle" font-size="16" font-weight="bold" fill="#863017"></text></svg>
<label>净压力 <output></output><input aria-label="净压力，兆帕" type="range" min="0" max="4" step=".1" value="2"></label></figure>"""


def link_chapters(source: str) -> str:
    """Link numbered lessons without changing the author's Markdown."""
    def link(match: re.Match) -> str:
        number, label = match.groups()
        slug = f"chapter-{int(number):02d}"
        if label.startswith("[") or not (ROOT / "content" / f"{slug}.md").is_file():
            return match.group()
        return f"{number}. [{label}]({slug}.html)"

    return re.sub(r"^(\d+)\. (.+)$", link, source, flags=re.M)


def chapter_nav(slug: str) -> tuple[str, str]:
    if re.fullmatch(r"pkn-0[1-8]", slug):
        i = int(slug[-1])
        links = [f'<a href="pkn-{i-1:02}.html">← 上一课</a>'] if i > 1 else []
        links.append('<a href="pkn.html">八课总览</a>')
        if i < 8:
            links.append(f'<a href="pkn-{i+1:02}.html">下一课 →</a>')
        return f"PKN　{i:02} / 08", '<div class="chapters">' + "".join(links) + "</div>"
    catalog = link_chapters((ROOT / "content/catalog.md").read_text(encoding="utf-8"))
    chapters = re.findall(r"^(\d+)\. \[([^\]]+)\]\(([^)]+)\)", catalog, re.M)
    for i, (number, _, url) in enumerate(chapters):
        if url != f"{slug}.html":
            continue
        items = []
        for j, prefix in [(i-1, "← 上一章"), (i+1, "下一章 →")]:
            if 0 <= j < len(chapters):
                _, title, target = chapters[j]
                if not urlsplit(target).scheme:
                    items.append(f'<a href="{escape(target)}">{prefix}<br>{escape(title)}</a>')
        return f"第 {number} 章", '<div class="chapters">' + "".join(items) + "</div>"
    return NAV.get(slug, "笔记"), ""


def render(path: Path) -> None:
    source = path.read_text(encoding="utf-8")
    if path.stem == "catalog":
        source = link_chapters(source)
    if not source.startswith("# "):
        raise ValueError(f"{path.name} 第一行应为 # 标题")
    title = source.splitlines()[0][2:]
    expressions = []

    def protect(match: re.Match) -> str:
        expressions.append(match.group())
        return f"MATHX{len(expressions)-1}END"

    parts = re.split(r"(^~~~.*?^~~~\s*$)", source, flags=re.M | re.S)
    for i in range(0, len(parts), 2):
        parts[i] = re.sub(r"\$\$.*?\$\$|\$[^$\n]+\$", protect, parts[i], flags=re.S)
    body = markdown.markdown("".join(parts), extensions=["fenced_code", "tables", "sane_lists", "toc"])
    for i, expr in enumerate(expressions):
        body = body.replace(f"MATHX{i}END", escape(expr, quote=False))
    body = body.replace("<!--diagram-->", FIG).replace("<!--search-->", '<input id="search" type="search" placeholder="搜索章节，如 PKN、滤失、应力阴影" aria-label="搜索章节"><span id="count" aria-live="polite"></span>')
    nav = "".join(f'<a href="{key}.html" class="{"on" if key == path.stem else ""}">{name}</a>' for key, name in NAV.items())
    links = "".join(f'<a href="#{anchor}">{label}</a>' for anchor, label in re.findall(r'<h2 id="([^"]+)">([^<]+)</h2>', body))
    sidebar = f'<aside>本页内容{links}</aside>' if links and path.stem not in ("index", "catalog") else ""
    chapter, pager = chapter_nav(path.stem)
    html = f"""<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{escape(title)} · Frac Notes</title><link rel="stylesheet" href="assets/katex.min.css"><link rel="stylesheet" href="style.css">
<body class="{path.stem}"><header><div><a class="brand" href="index.html"><i></i> Frac Notes</a><nav>{nav}</nav></div></header>
<main>{sidebar}<article><small>HYDRAULIC FRACTURING　 /　{chapter}</small>{body}{pager}</article></main>
<footer>水力压裂模拟笔记　·　<a href="catalog.html">全部章节</a></footer>
<script src="assets/katex.min.js"></script><script src="assets/auto-render.min.js"></script><script src="site.js"></script></body></html>"""
    (OUT / (path.stem + ".html")).write_text(html, encoding="utf-8")


if __name__ == "__main__":
    with ZipFile(OUT / "pkn-course.zip", "w", compression=ZIP_DEFLATED) as bundle:
        for path in sorted((OUT / "pkn").iterdir()):
            if path.suffix in {".py", ".html", ".csv", ".png", ".md"}:
                bundle.write(path, path.relative_to(OUT))
    for name in NAV:
        if not (ROOT / "content" / f"{name}.md").is_file():
            raise FileNotFoundError(f"缺少导航页面 content/{name}.md")
    for page in (ROOT / "content").glob("*.md"):
        render(page)

