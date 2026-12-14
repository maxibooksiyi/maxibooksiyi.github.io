# 马熙的技术博客

访问 [maxibooksiyi.github.io](https://maxibooksiyi.github.io/)。站点直接读取 Markdown，无需安装前端依赖或执行构建。GitHub Pages 使用 `master` 分支的根目录，`docs/index.html` 兼容旧入口。

## 在 Windows 上发一篇带图片的文章

1. 双击仓库根目录的 **新建文章.cmd**，输入标题、分类和标签。除标题外都能按回车使用默认值。脚本使用 Python 3.6 或更高版本，自动创建文章目录并将记录写入 [文章清单](docs/README.md)。
2. 打开脚本提示的目录。例如在 2026-12-13 创建「相机标定入门」，会得到下面的结构。将自己的图片放进 `images`。

   ```text
   docs/notes/2026-12-13-相机标定入门/
   ├── index.md
   └── images/
       ├── camera.png
       └── result.jpg
   ```

3. 用 Markdown 编辑器打开 `index.md`。图片地址相对于这篇文章，用正斜杠。可直接参考下面的写法。

   ````markdown
   # 相机标定入门

   ## 采集图像

   ![相机与标定板的位置](./images/camera.png)

   ## 标定结果

   ![校正前后对比](./images/result.jpg)

   ```python
   print("完成标定")
   ```

   行内公式 $x^2$，独立公式如下。

   $$
   a^2+b^2=c^2
   $$
   ````

4. 可选的首页封面在 `docs/README.md` 对应行的最后一格填写，例如 `notes/2026-12-13-相机标定入门/images/result.jpg`。这里相对于 `docs/`。留空时只显示文字。
5. 预览后将清单、文章和图片一起提交并推送。下面的命令在仓库根目录执行，示例目录请换成脚本实际生成的目录。首次上线改版时需先提交站点文件，见后文。

   ```powershell
   git add -- docs/README.md "docs/notes/2026-12-13-相机标定入门"
   git diff --cached --stat
   git commit -m "新增相机标定入门"
   git push origin master
   ```

等 Pages 部署完成后刷新网站。图片名大小写必须与文件一致，建议使用短英文文件名。不要使用 `D:\...` 或 `file:///...` 路径。图片未上传时，网页会显示图片说明。

## 修改文章摘要

打开 [docs/README.md](docs/README.md)，找到文章所在行。第 5 列“摘要”位于标签和封面之间。

- 留空时，首页和分类页自动摘取 Markdown 正文开头最多 100 个字符，跳过标题、代码块、图片和独立公式。正文改动后，刷新网页即可更新。
- 要自定义摘要，直接在第 5 列填写自己的文字。清空这一格即可恢复自动摘取，保留两边的竖线。

## 不用脚本也可以发文

按上面的结构手动创建文件夹、Markdown 和图片，然后在 `docs/README.md` 表格末尾紧接着添加一行。不要在表格中间插入空行。

```markdown
| [相机标定入门](notes/camera/index.md) | 2026-12-13 | 视觉 SLAM | 相机、标定 |  | notes/camera/images/result.jpg |
```

- 日期统一写成 `YYYY-MM-DD`。主页按日期倒序显示最近 10 篇，归档显示全部。分类和标签自动汇总，多个标签用顿号分隔。
- 正文以 `##` 和 `###` 生成目录。页面标题取自清单，正文首行的一级标题不会重复展示。普通链接、图片、代码块、表格和公式使用 Markdown 语法。为安全起见，原始 HTML 以文本展示。
- 修改标题、分类、摘要或封面时编辑清单。尽量保持文件路径不变，避免旧链接失效。清单删掉一行即可从列表移除对应文章，公开仓库内的文件仍可直接访问。
- 搜索可按 `/` 打开，会在输入关键词后按需读取正文。按 `Esc` 关闭搜索或大图。

## 本地预览与首次发布

在根目录打开 PowerShell，运行下面的命令，然后用浏览器打开 [本地预览](http://127.0.0.1:8000/)。修改后刷新即可，用 Ctrl+C 停止。直接双击 HTML 无法正常读取 Markdown。

```powershell
python -B -m http.server 8000 --bind 127.0.0.1
```

首次发布改版时，从仓库根目录执行以下命令。确认暂存清单中没有无关文件后再提交。

```powershell
git add -- .nojekyll index.html README.md docs new_post.py "新建文章.cmd"
git diff --cached --stat
git commit -m "更新技术博客界面和 Markdown 发文流程"
git push origin master
```

## 维护

- `index.html` 提供页面框架，`docs/assets/blog.css` 控制样式，`blog.js` 负责目录、搜索和路由，`reader.js` 负责文章排版。
- `docs/assets/vendor/` 包含 markdown-it 15.0.3、highlight.js 11.12.0、KaTeX 0.19.1 及其字体和许可证。文章页按需加载高亮和公式资源。
- 从 auto_drone_wiki 导入的文章位于 `docs/notes/`，原本地图片在同目录的 picture/ 下，Gitee 图片副本在 picture/gitee/ 下。多篇文章可能共用图片，删除前请先检查引用。
- 导入文章按源仓库中对应文件首次提交的日期归档，ORB-SLAM3 的重力方向文章沿用博客原有日期。
