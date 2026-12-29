from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from scripts.figure_pdf import compare_pdf, inspect_pdf


@unittest.skipUnless(find_spec("pymupdf"), "requires PyMuPDF")
class FigurePDF(unittest.TestCase):
    def setUp(self):
        import pymupdf as pdf

        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.path = Path(directory.name) / "fig.pdf"
        with pdf.open() as doc:
            page = doc.new_page(width=288, height=144)
            page.insert_text((18, 20), "Panel A", fontsize=12)
            page.insert_font(fontname="embedded", fontbuffer=pdf.Font("helv").buffer)
            page.insert_text((18, 46), "Label", fontsize=10, fontname="embedded")
            pixels = pdf.Pixmap(pdf.csRGB, pdf.IRect(0, 0, 300, 150), 0)
            pixels.clear_with(210)
            xref = page.insert_image((18, 65, 90, 101), pixmap=pixels)
            page.insert_image((128, 30, 146, 66), xref=xref, rotate=90)
            vector = doc.new_page(width=288, height=144)
            vector.draw_circle((110, 72), 12)
            vector.set_rotation(90)
            doc.save(self.path)

    def test_rendered_glyphs_cropped_overlaid_and_crossed(self):
        import pymupdf as pdf
        with pdf.open() as doc:
            page = doc.new_page(width=170, height=114)
            page.insert_text((10, 20), 'First', fontsize=12)
            page.insert_text((11, 20), 'Again', fontsize=12)
            page.insert_text((10, 50), 'Signal', fontsize=12)
            page.draw_line((5,46),(55,46))
            page.insert_text((80, 40), 'Leader', fontsize=12)
            page.draw_bezier((74,34),(94,35),(114,36),(134,37))
            page.insert_text((155, 68), 'CUT OFF', fontsize=12)
            page.insert_text((10, 92), 'Underlined', fontsize=12)
            page.draw_line((8,95),(80,95))
            page.set_rotation(90)
            doc.save(self.path)
        [result] = inspect_pdf(self.path, collisions=True)
        warnings = result["collision_candidates"]
        self.assertEqual(set(x['kind'] for x in warnings), {'line','text','edge'})
        self.assertTrue(any(x['text']=='Signal' and x['kind']=='line' for x in warnings))
        self.assertTrue(any(x['text']=='Leader' and x['kind']=='line' for x in warnings))
        self.assertFalse(any('Underlined' in x['text'] for x in warnings))
        self.assertTrue(all(len(x['bbox_mm']) == 4 for x in warnings))

    def test_reused_image_at_different_scales_and_rotation(self):
        before = self.path.read_bytes()
        first, second = inspect_pdf(self.path, 50.8)
        self.assertEqual(before, self.path.read_bytes())
        self.assertEqual(first["original_mm"], [101.6, 50.8])
        self.assertEqual(first["placed_mm"], [50.8, 25.4])
        self.assertEqual(first["text_pt"], [5, 6])
        self.assertAlmostEqual(first["smallest_text_bbox_mm"][0], 3.175, delta=0.006)
        self.assertCountEqual([f["font_file_found"] for f in first["font_resources"]], [True, False])
        self.assertEqual([i["placed_ppi"] for i in first["images"]], [[600, 600], [1200, 1200]])
        self.assertEqual(second["placed_mm"], [50.8, 101.6])
        self.assertIsNone(second["text_pt"])
        self.assertEqual(second["images"], [])

    @unittest.skipUnless(find_spec("PIL"), "requires Pillow")
    def test_compare_locates_visible_edits_and_ignores_metadata(self):
        import pymupdf as pdf

        changed = self.path.with_name("changed.pdf")
        saved = self.path.with_name("saved.pdf")
        with pdf.open(self.path) as doc:
            doc.set_metadata({"title": "Renamed"})
            doc.save(saved)
            doc[0].draw_rect((200, 30, 240, 60), color=None, fill=(1, 0, 1))
            doc.save(changed)
        self.assertTrue(compare_pdf(self.path, saved)["same_render"])
        delta = compare_pdf(saved, changed, dpi=72)
        self.assertFalse(delta["same_render"])
        self.assertEqual(delta["changed_pages"], [
            {"page": 1, "reason": "pixels", "bbox_mm": [70.556, 10.583, 84.667, 21.167]}])

    @unittest.skipUnless(find_spec("PIL"), "requires Pillow")
    def test_size_and_page_count_are_compared_before_pixels(self):
        import pymupdf as pdf

        after = self.path.with_name("other.pdf")
        with pdf.open(self.path) as doc:
            doc[1].set_rotation(0)
            doc.new_page()
            doc.save(after)
        delta = compare_pdf(self.path, after)
        self.assertFalse(delta["same_render"])
        self.assertEqual((delta["pages_before"], delta["pages_after"]), (2, 3))
        self.assertEqual(delta["changed_pages"][0]["reason"], "size")
        with self.assertRaisesRegex(ValueError, "DPI"):
            compare_pdf(self.path, after, dpi=0)

    def test_original_width_and_invalid_target(self):
        page = inspect_pdf(self.path)[0]
        self.assertEqual(page["text_pt"], [10, 12])
        self.assertEqual(page["images"][0]["placed_ppi"], [300, 300])
        with self.assertRaisesRegex(ValueError, "width"):
            inspect_pdf(self.path, 0)
