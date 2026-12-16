"""Tests for column order, the E-value lookup, logo images and the Excel export."""

import io
import re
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


class SheetNameTests(unittest.TestCase):
    def test_names_are_valid_for_excel(self):
        from lverage.gui.excel import SHEET_NAME_LIMIT, safe_sheet_name
        for raw in ("Results", "a[b]c", "x:y*z?/\\w", "'quoted'", "", "   ", "é" * 50,
                    "History", "a" * 31, "\x01\x02"):
            with self.subTest(raw=raw):
                name = safe_sheet_name(raw)
                self.assertTrue(0 < len(name) <= SHEET_NAME_LIMIT)
                self.assertFalse(set(name) & set("[]:*?/\\"))
                self.assertEqual(name, name.strip().strip("'"))
                self.assertTrue(name.isprintable())

    def test_blank_names_and_exact_results(self):
        from lverage.gui.excel import safe_sheet_name
        self.assertEqual(safe_sheet_name("Results"), "Results")
        self.assertEqual(safe_sheet_name(""), "Sheet")
        self.assertEqual(safe_sheet_name("a/b"), "a_b")

    def test_names_are_unique_ignoring_case_and_stay_short(self):
        from lverage.gui.excel import safe_sheet_name
        used = []
        for raw in ("Results", "results", "RESULTS", "x" * 40, "x" * 40):
            used.append(safe_sheet_name(raw, used))
        self.assertEqual(len({u.casefold() for u in used}), len(used))
        self.assertTrue(all(len(u) <= 31 for u in used))
        self.assertEqual(used[:3], ["Results", "results_2", "RESULTS_3"])

    def test_picture_names_are_plain(self):
        from lverage.gui.excel import safe_image_name
        self.assertEqual(safe_image_name("MA0001.1"), "logo_MA0001.1.png")
        name = safe_image_name('{"A":[1,0],"C":"x/y"}' * 5)
        self.assertRegex(name, r"^logo_[A-Za-z0-9._-]+\.png$")
        self.assertLessEqual(len(name), 50)
        self.assertEqual(safe_image_name(""), "logo_motif.png")


@unittest.skipUnless(HAS_XLSX and HAS_PIL, "xlsxwriter or Pillow not installed")
class WorkbookStructureTests(unittest.TestCase):
    """No spreadsheet program is needed: every part of the zip must be well-formed XML."""

    def test_every_part_parses_and_the_sheet_is_named_results(self):
        import xml.dom.minidom
        from lverage.gui.excel import rows_to_xlsx
        bundle = load_bundle(FIXTURE)
        data = rows_to_xlsx(bundle.full_rows, list(range(len(bundle.full_rows))),
                            ordered_columns(bundle.full_columns))
        book = zipfile.ZipFile(io.BytesIO(data))
        self.assertIsNone(book.testzip())
        for name in book.namelist():
            if name.endswith((".xml", ".rels")):
                xml.dom.minidom.parseString(book.read(name))
        workbook = book.read("xl/workbook.xml").decode()
        self.assertIn('<sheet name="Results"', workbook)
        self.assertIn("[Content_Types].xml", book.namelist())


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


@unittest.skipUnless(HAS_XLSX and HAS_PIL, "xlsxwriter or Pillow not installed")
class TextCellTests(unittest.TestCase):
    def sheet_cells(self, rows, columns):
        from lverage.gui.excel import rows_to_xlsx
        data = rows_to_xlsx(rows, list(range(len(rows))), columns)
        book = zipfile.ZipFile(io.BytesIO(data))
        return (book.read("xl/worksheets/sheet1.xml").decode(),
                book.read("xl/sharedStrings.xml").decode())

    def test_text_that_looks_like_a_formula_or_number_stays_text(self):
        rows = [{"Gene": "=SUM(A1:A2)", "Nickname": "0042",
                 "Ortholog Species": "+1", "BLAST E-value": "1e-5",
                 "Global Alignment Identity Percent": "88.5"}]
        columns = ["Gene", "Nickname", "Ortholog Species", "BLAST E-value",
                   "Global Alignment Identity Percent"]
        sheet, strings = self.sheet_cells(rows, columns)
        self.assertNotIn("<f>", sheet)
        for text in ("=SUM(A1:A2)", "0042", "+1"):
            self.assertIn(text, strings)
        cells = re.findall(r'<c r="([A-Z]+)2"([^>]*)>', sheet)
        kinds = {col: ('t="s"' in attrs) for col, attrs in cells}
        self.assertTrue(kinds["B"] and kinds["C"] and kinds["D"])   # Gene, Nickname, Species
        self.assertFalse(kinds["E"] or kinds["F"])                  # numbers stay numbers
        self.assertIn("<v>88.5</v>", sheet)


if __name__ == "__main__":
    unittest.main()
