"""Tests for the standalone HTML report (``lverage-report``)."""

import contextlib
import io
import json
import re
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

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

    def test_report_is_written_atomically_without_fixed_temp_names(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp) / "run"
            shutil.copytree(FIXTURE, run)
            (run / ".lverage_report.html.tmp").write_text("someone else's file")
            path = report.write_report(run)
            self.assertEqual(path, run / report.DEFAULT_NAME)
            self.assertTrue(path.read_text(encoding="utf-8").startswith("<!DOCTYPE html>"))
            self.assertEqual((run / ".lverage_report.html.tmp").read_text(),
                             "someone else's file")                    # never touched
            self.assertEqual([p.name for p in run.glob(".*.tmp")], [".lverage_report.html.tmp"])

    def test_write_report_expands_tilde(self):
        with tempfile.TemporaryDirectory() as tmp:
            shutil.copytree(FIXTURE, Path(tmp) / "run")
            with patch.dict("os.environ", {"HOME": tmp, "USERPROFILE": tmp}):
                path = report.write_report("~/run")
                out = io.StringIO()
                with contextlib.redirect_stdout(out):
                    self.assertEqual(report.main(["~/run", "-o", "~/copy.html"]), 0)
            self.assertEqual(path, Path(tmp) / "run" / report.DEFAULT_NAME)
            self.assertTrue((Path(tmp) / "copy.html").is_file())

    def test_unwritable_folder_is_reported_not_raised(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp) / "run"
            shutil.copytree(FIXTURE, run)
            (run / report.DEFAULT_NAME).write_text("old", encoding="utf-8")
            denied = PermissionError(13, "Permission denied")
            with patch("lverage.gui.report.write_text_atomically", side_effect=denied):
                problems = []
                self.assertIsNone(report.refresh_report(run, problems))
                self.assertEqual(len(problems), 1)
                self.assertIn("Permission denied", problems[0])
                self.assertIn("lverage-report", problems[0])
                err = io.StringIO()
                with contextlib.redirect_stderr(err):
                    self.assertEqual(report.main([str(run)]), 1)
                self.assertIn("Permission denied", err.getvalue())
            self.assertEqual((run / report.DEFAULT_NAME).read_text(encoding="utf-8"), "old")

    def test_report_downloads_use_bom_crlf_and_a_kept_link(self):
        html = report.build_report(FIXTURE)
        self.assertIn('"\\ufeff" + lines.join("\\r\\n")', html)
        self.assertIn("setTimeout(function () { URL.revokeObjectURL(url); }, 60000)", html)
        self.assertIn("window.open(url", html)

    def test_nickname_column_follows_gene_and_gene_stays_real(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp) / "run"
            shutil.copytree(FIXTURE, run)
            meta = json.loads((run / "metadata.json").read_text())
            meta["gene_nicknames"] = {"GENE1": "Nick One"}
            (run / "metadata.json").write_text(json.dumps(meta))
            data = embedded_rows(report.build_report(run))
            plain = embedded_rows(report.build_report(FIXTURE))
        columns = data["columns"]
        self.assertEqual(columns[columns.index("Gene") + 1], "Nickname")
        self.assertIn("Nickname", data["table"])
        first = dict(zip(columns, data["rows"][0]))
        self.assertEqual((first["Gene"], first["Nickname"]), ("GENE1", "Nick One"))
        self.assertEqual(dict(zip(columns, data["rows"][-1]))["Nickname"], "")
        self.assertNotIn("Nickname", plain["columns"])             # older runs are unchanged

    def test_script_text_cannot_close_the_script_element(self):
        self.assertEqual(report._script_json({"a": "</script><b>"}), '{"a":"<\\/script><b>"}')

    def test_script_json_with_comment_opener_stays_valid_json(self):
        value = {"desc": "a <!-- b </c>"}
        text = report._script_json(value)
        self.assertNotIn("<!--", text)
        self.assertEqual(json.loads(text), value)

    def test_report_escape_covers_single_quotes(self):
        # Cell text goes into single-quoted title='...' attributes.
        self.assertIn('"\'": "&#39;"', report.REPORT_JS)
        self.assertIn("/[&<>\"']/g", report.REPORT_JS)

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


class GeneShownInScriptTests(unittest.TestCase):
    def test_the_page_script_shows_nicknames_but_matches_and_names_files_by_gene(self):
        html = report.build_report(FIXTURE)
        self.assertIn('function geneShown(i) { return cell(i, "Nickname") || cell(i, "Gene"); }',
                      html)
        self.assertIn('esc(geneShown(chosen))', html)                  # side-panel title
        self.assertIn('esc(geneShown(i)) + " \u00b7 row "', html)       # chips and picker
        self.assertIn('var details = [geneShown(i),', html)            # comparison details
        self.assertEqual(html.count('esc(geneShown(i))'), 2)
        self.assertIn('if (kind === "q") return cell(i, "Gene") === value;', html)
        self.assertIn('safe(cell(i, "Gene")) + "_"', html)             # file names: real id
        self.assertNotIn('esc(cell(chosen, "Gene"))', html)


if __name__ == "__main__":
    unittest.main()
