"""Measure a figure PDF at print width or compare two native-size renders, read only."""
import argparse
import json
import math

MM_PER_PT = 25.4 / 72


def inspect_pdf(path, width_mm=None):
    import pymupdf as pdf

    if width_mm is not None and (not math.isfinite(width_mm) or width_mm <= 0):
        raise ValueError("Target width must be positive and finite")
    pages = []
    with pdf.open(path) as doc:
        if not doc.is_pdf or doc.needs_pass:
            raise ValueError("Provide a readable, unlocked PDF")
        for page in doc:
            w, h = page.rect.width * MM_PER_PT, page.rect.height * MM_PER_PT
            scale = 1.0 if width_mm is None else width_mm / w
            rotation = page.rotation_matrix

            def position(bbox):
                return [round(x * MM_PER_PT * scale, 2) for x in pdf.Rect(bbox) * rotation]

            # Keep only text, avoiding the raster payload in get_text("dict").
            blocks = page.get_text("dict", flags=pdf.TEXTFLAGS_DICT & ~pdf.TEXT_PRESERVE_IMAGES)
            spans = [s for block in blocks["blocks"] for line in block.get("lines", [])
                     for s in line["spans"] if s["text"].strip()]
            sizes = [s["size"] * scale for s in spans]
            fonts = {}
            for xref, _, kind, name, *_ in page.get_fonts():
                if xref not in fonts:
                    # Type 3 glyphs may be drawn with PDF operators rather than a font file.
                    found = bool(xref and doc.extract_font(xref)[3])
                    fonts[xref] = dict(name=name, type=kind, font_file_found=found)

            images = []
            for item in page.get_image_info():
                # Unit-image axes in page points. The axis-aligned bbox fails on rotation.
                a, b, c, d, _, _ = item["transform"]
                lengths = math.hypot(a, b), math.hypot(c, d)
                pixels = [item["width"], item["height"]]
                ppi = [round(n * 72 / (length * scale), 2) if length else None
                       for n, length in zip(pixels, lengths)]
                images.append(dict(pixels=pixels, placed_ppi=ppi,
                                   bbox_mm=position(item["bbox"])))

            pages.append(dict(page=page.number + 1,
                              original_mm=[round(w, 2), round(h, 2)],
                              placed_mm=[round(w * scale, 2), round(h * scale, 2)],
                              text_pt=[round(min(sizes), 2), round(max(sizes), 2)] if spans else None,
                              smallest_text_bbox_mm=position(spans[sizes.index(min(sizes))]["bbox"])
                              if spans else None,
                              font_resources=list(fonts.values()), images=images))
    return pages


def compare_pdf(before, after, dpi=150):
    """Compare visible pages in order, including annotations, against a white background."""
    import pymupdf as pdf
    from PIL import ImageChops

    if dpi <= 0:
        raise ValueError("DPI must be positive")

    def render(page):
        return page.get_pixmap(dpi=dpi, colorspace=pdf.csRGB, alpha=False, annots=True).pil_image()

    changes = []
    with pdf.open(before) as old, pdf.open(after) as new:
        if any(not doc.is_pdf or doc.needs_pass for doc in (old, new)):
            raise ValueError("Provide readable, unlocked PDFs")
        for i in range(min(len(old), len(new))):
            left, right = old[i], new[i]
            if left.rect != right.rect:
                changes.append(dict(page=i + 1, reason="size", before_pt=list(left.rect),
                                    after_pt=list(right.rect)))
                continue
            bbox = ImageChops.difference(render(left), render(right)).getbbox()
            if bbox:
                changes.append(dict(page=i + 1, reason="pixels",
                                    bbox_mm=[round(x * 25.4 / dpi, 3) for x in bbox]))
        return dict(dpi=dpi, pages_before=len(old), pages_after=len(new),
                    same_render=len(old) == len(new) and not changes, changed_pages=changes)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--width-mm", type=float, help="Scale each whole page to this width in mm")
    mode.add_argument("--compare", metavar="AFTER", help="Compare visible pages to a second PDF")
    parser.add_argument("--dpi", type=int, help="Render resolution for --compare (default 150)")
    args = parser.parse_args()
    try:
        if args.compare:
            data = compare_pdf(args.pdf, args.compare, args.dpi if args.dpi is not None else 150)
        else:
            if args.dpi is not None:
                parser.error("--dpi requires --compare")
            data = inspect_pdf(args.pdf, args.width_mm)
    except ImportError as exc:
        parser.error(f"Install PyMuPDF and, for --compare, Pillow ({exc})")
    except (OSError, ValueError, RuntimeError) as exc:
        parser.error(str(exc))
    print(json.dumps(data, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
