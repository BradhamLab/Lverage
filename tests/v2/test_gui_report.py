"""Tests for the standalone HTML report (``lverage-report``)."""

import contextlib
import io
import json
import re
import shutil
import tempfile
import unittest
from pathlib import Path

from lverage.gui import report

FIXTURE = Path(__file__).parent / "fixtures" / "gui_bundle"


def embedded_rows(html):
    match = re.search(r'<script type="application/json" id="lv-rows-data">(.*?)</script>', html, re.S)
    return json.loads(match.group(1))


class ReportTests(unittest.TestCase):
    def test_report_is_one_self_contained_page(self):
        html = report.build_report(FIXTURE)
        self.assertTrue(html.startswith("<!DOCTYPE html>"))
        self.assertNotIn('src="bridge.js"', html)
        self.assertNotIn('src="circos.js"', html)
        self.assertIn("window.LV_DATA = ", html)
        self.assertIn("const D = window.LV_DATA;", html)            # circos.js is inlined
        self.assertIn('<h2 class="lv-fig">Run Overview</h2>', html)
        self.assertNotIn("Fig. 1", html)
        self.assertIn('id="lv-table"', html)
        self.assertIn('id="lv-side"', html)

    def test_compare_and_ticked_downloads_are_offered(self):
        html = report.build_report(FIXTURE)
        for element in ('id="lv-compare-btn"', 'id="lv-compare"', 'id="lv-csv"', 'id="lv-xlsx"',
                        'id="lv-tick-csv"', 'id="lv-tick-xlsx"'):
            self.assertIn(element, html)
        self.assertIn("Add to Comparison (0)", html)
        # the Excel file is written in the page: a zip with the workbook parts
        for part in ("[Content_Types].xml", "xl/workbook.xml", "xl/worksheets/sheet1.xml",
                     "xl/styles.xml", "xl/drawings/drawing1.xml", "image/png", "Motif Logo"):
            self.assertIn(part, html)

    def test_header_has_the_lverage_logo(self):
        html = report.build_report(FIXTURE)
        self.assertIn('<div class="lv-brand"><img alt="Lverage" src="data:image/jpeg;base64,', html)

    def test_matrices_can_be_saved_as_counts_and_motif_formats(self):
        data = embedded_rows(report.build_report(FIXTURE))
        self.assertEqual([f for f, _ in data["formats"]],
                         ["CSV (counts)", "MEME", "JASPAR", "TRANSFAC"])
        self.assertTrue(data["matrices"])
        for mid, entry in data["matrices"].items():
            self.assertEqual(len(entry["counts"]), 4)                  # A, C, G, T
            files = entry["files"]
            self.assertTrue(files["CSV (counts)"].startswith("base,1"))
            self.assertIn("MOTIF " + mid, files["MEME"])
            self.assertTrue(files["JASPAR"].startswith(">" + mid))
            self.assertIn("ID  " + mid, files["TRANSFAC"])

    def test_rows_carry_species_and_class_without_pfm(self):
        data = embedded_rows(report.build_report(FIXTURE))
        self.assertNotIn("Motif PFM JSON", data["columns"])
        self.assertEqual(len(data["rows"]), len(data["species"]))
        self.assertEqual(len(data["rows"]), len(data["classes"]))
        name = data["columns"].index("Motif Name")
        for values, cls in zip(data["rows"], data["classes"]):
            self.assertEqual(bool(values[name]), bool(cls))

    def test_title_is_the_folder_name(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp) / "Copied"
            shutil.copytree(FIXTURE, run)
            meta = json.loads((run / "metadata.json").read_text())
            meta["run_name"] = "Original"
            (run / "metadata.json").write_text(json.dumps(meta))
            html = report.build_report(run)
        self.assertIn("<h1>Copied</h1>", html)
        self.assertNotIn("Original", html)

    def test_refresh_rewrites_an_existing_report_after_a_rename(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp) / "Old"
            shutil.copytree(FIXTURE, run)
            self.assertIsNone(report.refresh_report(run))          # no report: nothing made
            self.assertFalse((run / report.DEFAULT_NAME).exists())
            (run / report.DEFAULT_NAME).write_text(report.build_report(run), encoding="utf-8")
            new = run.rename(Path(tmp) / "New")
            self.assertEqual(report.refresh_report(new), new / report.DEFAULT_NAME)
            html = (new / report.DEFAULT_NAME).read_text(encoding="utf-8")
            self.assertIn("<h1>New</h1>", html)
            self.assertEqual(list(new.glob(".*.tmp")), [])

    def test_script_text_cannot_close_the_script_element(self):
        self.assertEqual(report._script_json({"a": "</script><b>"}), '{"a":"<\\/script><b>"}')

    def test_command_writes_file_and_reports_missing_full_results(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp) / "run"
            shutil.copytree(FIXTURE, run)
            out = io.StringIO()
            with contextlib.redirect_stdout(out):
                self.assertEqual(report.main([str(run)]), 0)
            self.assertTrue((run / report.DEFAULT_NAME).is_file())
            (run / "results_full.csv").unlink()
            err = io.StringIO()
            with contextlib.redirect_stderr(err):
                self.assertEqual(report.main([str(run), "-o", str(Path(tmp) / "x.html")]), 1)
            self.assertIn("results_full.csv", err.getvalue())


    def test_planted_temp_symlink_is_never_followed(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp) / "run"
            shutil.copytree(FIXTURE, run)
            precious = Path(tmp) / "precious.txt"
            precious.write_text("keep me", encoding="utf-8")
            try:
                (run / ("." + report.DEFAULT_NAME + ".tmp")).symlink_to(precious)
            except (OSError, NotImplementedError):
                self.skipTest("symbolic links are not supported here")
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(report.main([str(run)]), 0)
            self.assertIsNotNone(report.refresh_report(run))
            self.assertEqual(precious.read_text(encoding="utf-8"), "keep me")
            written = run / report.DEFAULT_NAME
            self.assertFalse(written.is_symlink())
            self.assertTrue(written.read_text(encoding="utf-8").startswith("<!DOCTYPE html>"))


if __name__ == "__main__":
    unittest.main()
