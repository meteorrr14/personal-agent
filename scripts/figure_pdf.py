"""Measure a figure PDF at print width or compare two native-size renders, read only."""
import argparse
import json
import math

MM_PER_PT = 25.4 / 72


def _crosses_box(a, b, r):
    """Whether a straight segment passes through the interior of a glyph box."""
    enter, leave = 0., 1.
    for origin, end, low, high in ((a.x, b.x, r.x0, r.x1), (a.y, b.y, r.y0, r.y1)):
        if end == origin:
            if not low < origin < high:
                return False
            continue
        t0, t1 = sorted(((low-origin)/(end-origin), (high-origin)/(end-origin)))
        enter, leave = max(enter, t0), min(leave, t1)
        if enter >= leave:
            return False
    return True


def _collisions(page, position):
    """Find candidates in the final PDF. Geometry alone cannot establish visibility."""
    import pymupdf as pdf
    from collections import defaultdict

    frames = page.rect * page.derotation_matrix
    letters, findings = defaultdict(list), {}
    # Index only glyph interiors. Whitespace between words, labels or columns stays blank.
    def bands(y0, y1):
        return range(math.floor(y0 / 12), math.floor(y1 / 12) + 1)

    for i, span in enumerate(page.get_texttrace()):
        if span['type'] == 3 or span['opacity'] == 0:
            continue
        text = ''.join(chr(c[0]) for c in span['chars']).strip()
        for code, _, _, bbox in span['chars']:
            r = pdf.Rect(bbox)
            if chr(code).isspace() or r.is_empty:
                continue
            if not frames.contains(r) and frames.intersects(pdf.Rect(span['bbox'])):
                findings.setdefault(('edge', i), dict(kind='edge', text=text, bbox_mm=position(r)))
            # Leave side bearings and ascender/descender margins out of collision estimates.
            dx, dy = .18*r.width, .22*r.height
            core = pdf.Rect(r.x0+dx, r.y0+dy, r.x1-dx, r.y1-dy)
            for band in bands(core.y0, core.y1):
                for j, other, box in letters[band]:
                    if i != j and core.intersects(box):
                        findings.setdefault(('text', i, j),
                            dict(kind='text', text=text, other=other, bbox_mm=position(core | box)))
                letters[band].append((i, text, core))

    for drawing in page.get_drawings():
        if drawing['type'] not in ('s', 'fs') or not drawing['stroke_opacity']:
            continue
        for item in drawing['items']:
            if item[0] == 'l':
                a, b = item[1:3]
            elif item[0] == 'c':
                # Matplotlib also encodes straight annotation leaders as cubic paths.
                a, u, v, b = item[1:]
                if (math.dist(u, a+(b-a)/3) > .01 or
                        math.dist(v, b-(b-a)/3) > .01):
                    continue
            else:
                continue
            for band in bands(min(a.y,b.y), max(a.y,b.y)):
                for i, text, box in letters.get(band, ()):
                    if max(a.x,b.x) < box.x0 or min(a.x,b.x) > box.x1:
                        continue
                    if _crosses_box(a, b, box):
                        findings.setdefault(('line', i),
                            dict(kind='line', text=text, bbox_mm=position(box)))
    return list(findings.values())


def inspect_pdf(path, width_mm=None, *, collisions=False):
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
            if collisions:
                pages[-1]['collision_candidates'] = _collisions(page, position)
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
    parser.add_argument("--collisions", action="store_true",
                        help="Flag possible text overlaps, cut text and strokes through text")
    parser.add_argument("--dpi", type=int, help="Render resolution for --compare (default 150)")
    args = parser.parse_args()
    try:
        if args.compare:
            if args.collisions:
                parser.error("--collisions inspects one PDF, use separately from --compare")
            data = compare_pdf(args.pdf, args.compare, args.dpi if args.dpi is not None else 150)
        else:
            if args.dpi is not None:
                parser.error("--dpi requires --compare")
            data = inspect_pdf(args.pdf, args.width_mm, collisions=args.collisions)
    except ImportError as exc:
        parser.error(f"Install PyMuPDF and, for --compare, Pillow ({exc})")
    except (OSError, ValueError, RuntimeError) as exc:
        parser.error(str(exc))
    print(json.dumps(data, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
