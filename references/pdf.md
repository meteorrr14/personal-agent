# 论文图件

## 投稿前核对 PDF

确认稿件阶段、期刊和最终排版宽度。例如 [Nature 终稿](https://www.nature.com/nature/for-authors/final-submission)常用单栏 89 mm、双栏 183 mm，文字和线图尽量保留可编辑矢量。按实际目标替换下例宽度。只看原尺寸时省略 `--width-mm`。从技能根目录用装有 PyMuPDF 的解释器运行[只读检查](../scripts/figure_pdf.py)。

```powershell
py -3.12 -X utf8 scripts/figure_pdf.py figure.pdf --width-mm 89
```

脚本逐页按整页等比缩放，适合一页一图。若只排入局部面板或另裁边，先取得对应范围的成图。位置框按排版后页面左上角起算，单位为毫米。

- `text_pt` 是能提取文字的估算字号范围。按 `smallest_text_bbox_mm` 找到最小文字，先辨认是否上下标。没有文本时查看图中是否用了转曲或位图。字体资源的 `font_file_found` 只说明能否取出字体文件，Type 3 和未用资源另核，文字是否可编辑需在源文件确认。
- `images` 按每次放置列出像素和两轴有效 PPI。缩至一半宽度时，10 pt 变 5 pt，原 300 PPI 的位图变 600 PPI。按[位图的实际变换](https://pymupdf.readthedocs.io/en/latest/app3.html)定位，低清区域优先换原图或缩小放置尺寸。纯矢量无需套用位图要求。

**从源图调整版面**　一次聚类示例中，Python 导出的整页宽 369.72 mm，按 89 mm 插入后 10–12 pt 缩到约 2.41–2.89 pt。应在源图重排面板和图例，再以目标宽度导出。提高位图分辨率不会放大文字。以下假设已有 ggplot 对象 `p` 或 Matplotlib 对象 `fig`，高度按版面选择。用 [ggsave](https://ggplot2.tidyverse.org/reference/ggsave.html) 或 [Figure.savefig](https://matplotlib.org/stable/api/_as_gen/matplotlib.figure.Figure.savefig.html) 分别导出，固定尺寸时关闭自动裁边。

```r
ggplot2::ggsave("figure_r.pdf", plot = p, device = grDevices::cairo_pdf,
                width = 89, height = 74, units = "mm")
```

```python
import matplotlib.pyplot as plt

with plt.rc_context({"pdf.fonttype": 42, "savefig.bbox": None}):
    fig.set_size_inches(89 / 25.4, 74 / 25.4)
    fig.savefig("figure_py.pdf")
```

再读导出件并看实际排版，尤其是图例、上下标、裁切和面板间距。两份示例实测宽度分别为 88.9 和 89.0 mm，均能提取文字。

## 核对改图前后

要求保留外观、清理 PDF 或只改局部时，原件留存，对副本和原稿在同一台机器按[相同分辨率渲染](https://pymupdf.readthedocs.io/en/latest/recipes-images.html)，用 [Pillow 像素差](https://pillow.readthedocs.io/en/stable/reference/ImageChops.html) 定位。此模式需要 PyMuPDF 和 Pillow。

```powershell
py -3.12 -X utf8 scripts/figure_pdf.py original.pdf --compare revised.pdf --dpi 300
```

先看页数和可见页框，再看同序同尺寸页面的 `changed_pages`。`bbox_mm` 是白底含批注的差异总包围框，从页面左上角量起。页数变化先对齐页码，多处修改落在同一外框内时仍要看图。局部改字却整页变化，回查页面裁切、字体替换和导出设置。`same_render` 只说明这个渲染器在该 DPI 下的外观，不能证明文字、图层、透明度或 Illustrator 编辑数据保留。需要可编辑时另查源结构。
