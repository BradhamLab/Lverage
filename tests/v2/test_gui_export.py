"""Tests for column order, the E-value lookup, logo images and the Excel export."""

import io
import unittest
import zipfile
from pathlib import Path

from lverage.gui.bundle import LEADING_COLUMNS, load_bundle, ordered_columns, parse_pfm, with_evalues
from lverage.gui.logo import circos_logo_png, circos_logo_svg_file

FIXTURE = Path(__file__).parent / "fixtures" / "gui_bundle"
PFM = '{"A":[10,0,0,5],"C":[0,10,0,5],"G":[0,0,10,0],"T":[0,0,0,0]}'

try:
    import xlsxwriter  # noqa: F401
    HAS_XLSX = True
except ImportError:
    HAS_XLSX = False
try:
    import PIL  # noqa: F401
    HAS_PIL = True
except ImportError:
    HAS_PIL = False


class ColumnTests(unittest.TestCase):
    def test_leading_columns_first_then_file_order(self):
        bundle = load_bundle(FIXTURE)
        out = ordered_columns(bundle.full_columns)
        lead = [c for c in LEADING_COLUMNS if c in bundle.full_columns]
        self.assertEqual(out[:len(lead)], lead)
        self.assertEqual(out[:8], ["Gene", "Motif Name", "JASPAR Tool DBD Identity Ratio",
                                   "Ortholog Species", "Hit Pfam Name", "Query Pfam Name",
                                   "Global Alignment Identity Percent", "BLAST E-value"])
        self.assertEqual(sorted(out), sorted(bundle.full_columns))
        rest = [c for c in bundle.full_columns if c not in lead]
        self.assertEqual(out[len(lead):], rest)

    def test_compact_rows_get_evalues_from_full_rows(self):
        bundle = load_bundle(FIXTURE)
        rows, columns = with_evalues(bundle.results, bundle.result_columns, bundle.full_rows)
        self.assertIn("BLAST E-value", columns)
        self.assertEqual(len(rows), len(bundle.results))
        self.assertTrue(any(r["BLAST E-value"] for r in rows))
        self.assertNotIn("BLAST E-value", bundle.results[0])       # input rows untouched
        same = with_evalues(bundle.full_rows, bundle.full_columns, bundle.full_rows)
        self.assertIs(same[0], bundle.full_rows)
        self.assertEqual(with_evalues(bundle.results, bundle.result_columns, [])[1],
                         list(bundle.result_columns))


class LogoFileTests(unittest.TestCase):
    def test_svg_file_has_size_and_background(self):
        svg = circos_logo_svg_file(parse_pfm(PFM), background="#FFFFFF")
        self.assertTrue(svg.startswith("<?xml"))
        self.assertIn('width="144"', svg)
        self.assertIn('fill="#FFFFFF"', svg)
        self.assertNotIn('width="100%"', svg)

    @unittest.skipUnless(HAS_PIL, "Pillow not installed")
    def test_png_logo(self):
        from PIL import Image
        data = circos_logo_png(parse_pfm(PFM), column_width=30, height=90)
        image = Image.open(io.BytesIO(data))
        self.assertEqual(image.size, (120, 90))
        self.assertEqual(image.getpixel((5, 2))[:3], (255, 255, 255))   # white background


@unittest.skipUnless(HAS_XLSX and HAS_PIL, "xlsxwriter or Pillow not installed")
class ExcelTests(unittest.TestCase):
    def test_workbook_has_rows_and_one_picture_per_motif(self):
        from lverage.gui.excel import rows_to_xlsx
        bundle = load_bundle(FIXTURE)
        rows = bundle.full_rows
        indices = list(range(len(rows)))
        data = rows_to_xlsx(rows, indices, ordered_columns(bundle.full_columns))
        book = zipfile.ZipFile(io.BytesIO(data))
        sheet = book.read("xl/worksheets/sheet1.xml").decode()
        shared = book.read("xl/sharedStrings.xml").decode()
        self.assertIn("Motif Logo", shared)
        self.assertNotIn("Motif PFM JSON", shared)
        self.assertIn(f'ref="A1:{chr(ord("A") + len(bundle.full_columns) - 1)}{len(rows) + 1}"',
                      sheet)
        # Identical logos are stored once, so count distinct matrices.
        matrices = {r["Motif PFM JSON"] for r in rows if r.get("Motif Matrix ID")}
        pictures = [n for n in book.namelist() if n.startswith("xl/media/")]
        self.assertEqual(len(pictures), len(matrices))
        drawing = book.read("xl/drawings/drawing1.xml").decode()
        self.assertEqual(drawing.count("<xdr:pic>"),
                         sum(1 for r in rows if r.get("Motif Matrix ID")))


class CompareTests(unittest.TestCase):
    def rows(self):
        long_pfm = '{"A":[10,0,0,5,1,1],"C":[0,10,0,5,1,1],"G":[0,0,10,0,1,8],"T":[0,0,0,0,7,0]}'
        return [{"Gene": "G1", "Motif Matrix ID": "MA1.1", "Motif Name": "FOXA", "Motif PFM JSON": PFM},
                {"Gene": "G2", "Motif Matrix ID": "", "Motif Name": "", "Motif PFM JSON": ""},
                {"Gene": "G3", "Motif Matrix ID": "MA2.1", "Motif Name": "SOX2",
                 "Motif PFM JSON": long_pfm}]

    def test_entries_skip_rows_without_motif_and_repeats(self):
        from lverage.gui.compare import compare_entries
        entries = compare_entries(self.rows(), [0, 1, 2, 0])
        self.assertEqual([e["index"] for e in entries], [0, 2])
        self.assertEqual(entries[0]["label"], "MA1.1 FOXA · G1 · row 1")

    def test_logos_share_one_position_scale(self):
        from lverage.gui.compare import COLUMN_PX, compare_entries, comparison_html
        html = comparison_html(compare_entries(self.rows(), [0, 2]))
        self.assertEqual(html.count('class="lv-cmp-row"'), 2)
        self.assertIn(f'width="{4 * COLUMN_PX}"', html)       # 4 positions
        self.assertIn(f'width="{6 * COLUMN_PX}"', html)       # 6 positions, same scale
        self.assertEqual(html.count(f'<span style="width:{COLUMN_PX}px">'), 6)   # ruler to 6
        self.assertEqual(comparison_html([]), "")


class DarkTextOnPrimaryTests(unittest.TestCase):
    def test_dark_theme_gets_dark_text_on_primary(self):
        from lverage.gui.theme import style_block
        self.assertIn('[data-baseweb="tag"]', style_block("dark"))
        self.assertIn("stBaseButton-primary", style_block("dark"))
        self.assertNotIn('[data-baseweb="tag"]', style_block("light"))


class FullscreenBarTests(unittest.TestCase):
    def test_button_bar_is_pinned_while_a_table_is_full_screen(self):
        from lverage.gui.theme import style_block
        for theme in ("light", "dark"):
            css = style_block(theme)
            self.assertIn('[class*="st-key-lv-tablewrap"]:has(button[aria-label="Close fullscreen"])', css)
            self.assertIn('[class*="st-key-lv-actions"] { position: fixed;', css)


if __name__ == "__main__":
    unittest.main()
