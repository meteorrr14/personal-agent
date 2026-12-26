from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from scripts.figure_pdf import inspect_pdf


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

    def test_original_width_and_invalid_target(self):
        page = inspect_pdf(self.path)[0]
        self.assertEqual(page["text_pt"], [10, 12])
        self.assertEqual(page["images"][0]["placed_ppi"], [300, 300])
        with self.assertRaisesRegex(ValueError, "width"):
            inspect_pdf(self.path, 0)
