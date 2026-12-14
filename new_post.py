"""Create a Markdown post and a catalog entry. Requires Python 3.6+."""
from datetime import date
from pathlib import Path
import re

DOCS = Path(__file__).resolve().parent / "docs"


def field(prompt, default=""):
    while True:
        value = input(prompt).strip() or default
        if value and not any(ch in value for ch in "|[]\\"):
            return value
        print("请填写内容，且不要包含竖线、方括号或反斜杠。")


def create():
    title = field("文章标题：")
    today = date.today().isoformat()
    slug = re.sub(r"[^\w-]+", "-", title).strip("-")[:56] or "post"
    name = today + "-" + slug
    notes = DOCS / "notes"
    folder = notes / name
    if folder.exists():
        print("同名目录已经存在，没有覆盖文件。", folder)
        return
    category = field("分类（回车默认技术笔记）：", "技术笔记")
    tags = field("标签（用顿号分隔，默认与分类相同）：", category)
    catalog = DOCS / "README.md"
    original = catalog.read_text(encoding="utf-8")
    if not original.rstrip().endswith("|") or original.endswith("\n\n"):
        raise ValueError("请检查 docs/README.md 末尾是否为文章表格。")
    row = f"| [{title}](notes/{name}/index.md) | {today} | {category} | {tags} |  |  |"
    folder.mkdir()
    (folder / "images").mkdir()
    body = f"""# {title}

## 背景

在这里写正文。

## 实现

## 总结
"""
    (folder / "index.md").write_text(body, encoding="utf-8")
    with catalog.open("a", encoding="utf-8") as f:
        if not original.endswith("\n"):
            f.write("\n")
        f.write(row + "\n")
    print("已登记到 docs/README.md。摘要默认摘取正文开头，也可以在清单第 5 列自填。文章和图片目录位于：")
    print(folder)
    print("图片放进 images 目录，在正文中写入 ![图片说明](./images/demo.png)")
    print("编辑 index.md 后，将文章、图片和清单一起提交。")


if __name__ == "__main__":
    create()
