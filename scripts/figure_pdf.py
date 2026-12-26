"""Measure figure PDFs at a chosen final page width, without modifying the file."""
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf")
    parser.add_argument("--width-mm", type=float, help="Scale each whole page to this width in mm")
    args = parser.parse_args()
    try:
        data = inspect_pdf(args.pdf, args.width_mm)
    except (OSError, ValueError, RuntimeError) as exc:
        parser.error(str(exc))
    print(json.dumps(data, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
