import csv
import importlib.util
import json
import os
import shutil
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

FIXTURE = Path(__file__).parent / "fixtures" / "gui_bundle"
APP = Path(__file__).parents[2] / "src" / "lverage" / "gui" / "app.py"
HAS_STREAMLIT = importlib.util.find_spec("streamlit") is not None
INJECTION = "![x](https://example.invalid/t.gif)"


def make_bundle(root, edit):
    """Copy the fixture into ``root`` and let ``edit(rows)`` change its results rows."""
    target = Path(root) / "bundle"
    shutil.copytree(FIXTURE, target)
    with (target / "results.csv").open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        columns = reader.fieldnames
        rows = list(reader)
    edit(rows)
    with (target / "results.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)
    return target


def table_state(at):
    return at.get("dataframe")[0]


def headings(at):
    return [m.value for m in at.markdown if m.value.startswith("####")]


@unittest.skipUnless(HAS_STREAMLIT, "streamlit not installed")
class AppTests(unittest.TestCase):
    def run_app(self, path=FIXTURE):
        from streamlit.testing.v1 import AppTest
        patcher = patch.dict(os.environ, {"LVERAGE_GUI_OUTPUT_DIR": str(path)})
        patcher.start()
        self.addCleanup(patcher.stop)
        # The test runner's own arguments must not be read as the output folder.
        argv_patcher = patch.object(sys, "argv", ["app.py"])
        argv_patcher.start()
        self.addCleanup(argv_patcher.stop)
        at = AppTest.from_file(str(APP), default_timeout=30)
        at.run()
        return at

    def test_smoke(self):
        at = self.run_app()
        self.assertEqual(len(at.exception), 0)
        self.assertEqual([t.label for t in at.tabs], ["Results", "Errors", "Run info"])
        self.assertTrue(any("5 of 6 rows" in m.value for m in at.markdown))
        self.assertTrue(any("Select a row" in i.value for i in at.info))

    def test_layout_two_columns_two_panels(self):
        at = self.run_app()
        results = at.tabs[0]
        cols = [c for c in results.columns]
        self.assertEqual(len(cols), 2)
        self.assertEqual(cols[0].proto.weight, cols[1].proto.weight)
        self.assertTrue(any("5 of 6 rows" in m.value for m in at.sidebar.markdown))

    def select(self, at, position, rows=()):
        at.session_state[table_state(at).key] = {
            "selection": {"rows": list(rows), "columns": [],
                          "cells": [[position, "Gene"]]}}
        at.run()

    def panel_heights(self, at):
        right = at.tabs[0].columns[1]
        panels = [c for c in right.children.values() if type(c).__name__ == "Block"]
        return [p.proto.height_config.pixel_height for p in panels]

    def tempdir(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        return tmp.name

    def test_cell_selection_shows_motif(self):
        at = self.run_app()
        self.select(at, 0)
        self.assertEqual(len(at.exception), 0)
        self.assertFalse(any("Select a row" in i.value for i in at.info))
        self.assertTrue(any(h.startswith("#### MA0001\\.1 (GENE1)") for h in headings(at)))
        self.assertTrue(any("<svg" in m.value for m in at.markdown))
        self.assertEqual(self.panel_heights(at), [400, 400])
        labels = [b.proto.label for b in at.get("download_button")]
        self.assertEqual(labels, ["Save motif", "Save matrix (CSV)"])

    def test_table_is_cell_selection_only(self):
        at = self.run_app()
        proto = table_state(at).proto
        enum = proto.DESCRIPTOR.fields_by_name["selection_mode"].enum_type
        modes = [enum.values_by_number[m].name for m in proto.selection_mode]
        self.assertEqual(modes, ["SINGLE_CELL"])

    def test_cell_click_wins_over_ticked_row(self):
        at = self.run_app()
        self.select(at, 1, rows=[0])
        self.assertTrue(any("MA0002" in h for h in headings(at)))

    def test_selection_cleared_when_filter_changes(self):
        at = self.run_app()
        self.select(at, 0)
        self.assertTrue(any("GENE1" in h for h in headings(at)))
        at.sidebar.multiselect[0].set_value(["GENE2"]).run()
        self.assertEqual(len(at.exception), 0)
        self.assertTrue(any("Select a row" in i.value for i in at.info))
        self.assertEqual(headings(at), [])
        self.assertEqual(self.panel_heights(at), [400, 400])

    def test_panel_heights_in_every_state(self):
        at = self.run_app()
        self.assertEqual(self.panel_heights(at), [400, 400])
        at.sidebar.checkbox[0].set_value(False).run()
        self.select(at, 3)
        self.assertEqual(self.panel_heights(at), [400, 400])
        self.select(at, 0)
        self.assertEqual(self.panel_heights(at), [400, 400])

    def test_invalid_pfm_row(self):
        def edit(rows):
            rows[0]["Motif PFM JSON"] = '{"A":[1,0],"C":[1,0],"G":[1,0],"T":[1,0]}'
        bundle = make_bundle(self.tempdir(), edit)
        at = self.run_app(bundle)
        self.select(at, 0)
        self.assertEqual(len(at.exception), 0)
        self.assertEqual(len(at.error), 1)
        self.assertEqual(self.panel_heights(at), [400, 400])

    def test_markdown_in_csv_is_escaped(self):
        def edit(rows):
            rows[0]["Motif Name"] = INJECTION
            rows[0]["Gene"] = "G_*1*"
        bundle = make_bundle(self.tempdir(), edit)
        at = self.run_app(bundle)
        self.select(at, 0)
        self.assertEqual(len(at.exception), 0)
        body = [h for h in headings(at)]
        self.assertEqual(len(body), 1)
        self.assertIn("\\!\\[x\\]\\(https", body[0])
        self.assertNotIn("![", "".join(m.value for m in at.markdown))

    def test_metadata_status_is_escaped(self):
        tmp = self.tempdir()
        bundle = Path(tmp) / "bundle"
        shutil.copytree(FIXTURE, bundle)
        meta = json.loads((bundle / "metadata.json").read_text())
        meta["completion"] = INJECTION
        (bundle / "metadata.json").write_text(json.dumps(meta))
        at = self.run_app(bundle)
        self.assertEqual(len(at.exception), 0)
        self.assertNotIn("![", "".join(c.value for c in at.caption))
        self.assertTrue(any("\\!\\[x\\]" in c.value for c in at.caption))

    def test_format_choice_survives_no_motif_row(self):
        at = self.run_app()
        self.select(at, 0)
        box = [b for b in at.selectbox if b.label == "Format"][0]
        box.set_value("TRANSFAC").run()
        self.assertEqual([b for b in at.selectbox if b.label == "Format"][0].value, "TRANSFAC")
        at.sidebar.checkbox[0].set_value(False).run()
        self.select(at, 3)
        self.assertTrue(any("no motif" in i.value for i in at.info))
        self.select(at, 0)
        self.assertEqual([b for b in at.selectbox if b.label == "Format"][0].value, "TRANSFAC")

    def all_text(self, at):
        """Everything shown as markdown, caption, info, error or warning text."""
        elements = (list(at.markdown) + list(at.caption) + list(at.info)
                    + list(at.error) + list(at.warning))
        return "\n".join(e.value for e in elements)

    def inject_rows(self, rows):
        for i in (0, 3):  # row 0 has a motif, row 3 has none
            rows[i]["Gene"] = INJECTION
            rows[i]["Ortholog Species"] = INJECTION
            rows[i]["Hit Pfam Name"] = INJECTION
        rows[0]["JASPAR Tool DBD Identity Ratio"] = INJECTION

    def test_injection_is_escaped_in_every_panel(self):
        bundle = make_bundle(self.tempdir(), self.inject_rows)
        at = self.run_app(bundle)
        at.sidebar.checkbox[0].set_value(False).run()
        for position in (0, 3):
            with self.subTest(position=position):
                self.select(at, position)
                self.assertEqual(len(at.exception), 0)
                text = self.all_text(at)
                self.assertNotIn("![", text)
                self.assertIn("\\!\\[x\\]", text)

    def test_injection_in_motif_row_fields_is_escaped_separately(self):
        bundle = make_bundle(self.tempdir(), self.inject_rows)
        at = self.run_app(bundle)
        at.sidebar.checkbox[0].set_value(False).run()
        self.select(at, 0)
        small = [m.value for m in at.markdown if "<small>" in m.value][0]
        self.assertNotIn("![", small)
        self.assertEqual(small.count("\\!\\[x\\]"), 3)
        self.select(at, 3)
        details = [m.value for m in at.markdown
                   if m.value.startswith(("**Gene", "**Species", "**Hit"))]
        self.assertEqual(len(details), 3)
        for line in details:
            self.assertNotIn("![", line)

    def test_injection_in_load_warning_is_escaped(self):
        import lverage.gui.bundle as bundle_module
        original = bundle_module.load_bundle

        def with_warning(path):
            loaded = original(path)
            loaded.warnings.append(f"results.csv problem: {INJECTION}")
            return loaded
        bundle = make_bundle(self.tempdir(), lambda rows: None)
        with patch.object(bundle_module, "load_bundle", with_warning):
            at = self.run_app(bundle)
        self.assertEqual(len(at.exception), 0)
        warnings = " ".join(w.value for w in at.warning)
        self.assertIn("results\\.csv problem", warnings)
        self.assertNotIn("![", warnings)
        self.assertIn("\\!\\[x\\]", warnings)

    def test_newlines_in_species_do_not_change_layout(self):
        def edit(rows):
            rows[0]["Ortholog Species"] = "Homo\n===\nx"
        bundle = make_bundle(self.tempdir(), edit)
        at = self.run_app(bundle)
        self.select(at, 0)
        small = [m.value for m in at.markdown if "<small>" in m.value][0]
        body = small.split("\n\n", 1)[1]
        self.assertNotIn("\n", body)
        self.assertNotIn("\n", small.split("\n\n", 1)[0])
        self.assertNotIn("===", [line.strip() for line in small.splitlines()])

    def test_unexpected_metadata_types_do_not_crash(self):
        tmp = self.tempdir()
        bundle = Path(tmp) / "bundle"
        shutil.copytree(FIXTURE, bundle)
        meta = json.loads((bundle / "metadata.json").read_text())
        meta.update({"result_columns": 5, "summary": "x", "references": []})
        (bundle / "metadata.json").write_text(json.dumps(meta))
        at = self.run_app(bundle)
        self.assertEqual(len(at.exception), 0)
        info = [d for d in at.dataframe if "Field" in d.value.columns][0].value
        values = dict(zip(info["Field"], info["Value"]))
        self.assertEqual(values["result_columns"], "unknown")
        self.assertEqual(values["Genes total"], "unknown")
        self.assertEqual(values["BLAST database mode"], "unknown")

    def make_parent(self):
        parent = Path(self.tempdir()) / "runs"
        shutil.copytree(FIXTURE, parent / "lverage.20261129_0900")
        newer = parent / "lverage.20261130_1043"
        shutil.copytree(FIXTURE, newer)
        with (newer / "results.csv").open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            columns = reader.fieldnames
            rows = list(reader)
        rows[0]["Gene"] = "NEWGENE"
        with (newer / "results.csv").open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=columns)
            writer.writeheader()
            writer.writerows(rows)
        return parent

    def test_run_picker_for_parent_folder(self):
        at = self.run_app(self.make_parent())
        self.assertEqual(len(at.exception), 0)
        box = [b for b in at.sidebar.selectbox if b.label == "Run"][0]
        self.assertEqual(list(box.options),
                         ["lverage.20261130_1043", "lverage.20261129_0900"])
        self.assertEqual(box.value, "lverage.20261130_1043")
        self.assertIn("lverage\\.20261130\\_1043", at.title[0].value)
        newer_frame = table_state(at).value
        self.assertIn("NEWGENE", set(newer_frame["Gene"]))
        box.set_value("lverage.20261129_0900").run()
        self.assertEqual(len(at.exception), 0)
        self.assertIn("lverage\\.20261129\\_0900", at.title[0].value)
        self.assertNotIn("NEWGENE", set(table_state(at).value["Gene"]))

    def test_single_run_has_no_run_picker(self):
        at = self.run_app()
        self.assertEqual([b for b in at.sidebar.selectbox if b.label == "Run"], [])

    def test_switching_folder_clears_selection(self):
        from streamlit.testing.v1 import AppTest
        tmp = self.tempdir()
        first = FIXTURE
        second = Path(tmp) / "second"
        shutil.copytree(FIXTURE, second)
        env = {k: v for k, v in os.environ.items() if k != "LVERAGE_GUI_OUTPUT_DIR"}
        patcher = patch.dict(os.environ, env, clear=True)
        patcher.start()
        self.addCleanup(patcher.stop)
        argv_patcher = patch.object(sys, "argv", ["app.py"])
        argv_patcher.start()
        self.addCleanup(argv_patcher.stop)
        at = AppTest.from_file(str(APP), default_timeout=30)
        at.run()
        at.text_input[0].set_value(str(first)).run()
        self.select(at, 0)
        self.assertTrue(any("GENE1" in h for h in headings(at)))
        at.text_input[0].set_value(str(second)).run()
        self.assertEqual(len(at.exception), 0)
        self.assertEqual(headings(at), [])
        self.assertTrue(any("Select a row" in i.value for i in at.info))

    def test_table_key_depends_on_folder(self):
        # app.py runs main() on import, so execute just the table_key function.
        import hashlib
        source = APP.read_text()
        namespace = {"hashlib": hashlib, "TABLE_KEY_PREFIX": "results_table_"}
        exec(source[source.index("def table_key"):source.index("def _signature")], namespace)
        key = namespace["table_key"]
        self.assertNotEqual(key(("/a", 0, 1)), key(("/b", 0, 1)))
        self.assertEqual(key(("/a", 0, 1)), key(("/a", 0, 1)))

    def test_cli_folder_wins_over_environment(self):
        from lverage.gui.bundle import resolve_output_dir
        env = {"LVERAGE_GUI_OUTPUT_DIR": "/from/env"}
        self.assertEqual(resolve_output_dir(["--", "/from/arg"], env), "/from/arg")
        self.assertEqual(resolve_output_dir([], env), "/from/env")
        self.assertIsNone(resolve_output_dir([], {}))


class LauncherTests(unittest.TestCase):
    def test_bad_directory(self):
        from lverage.gui.__main__ import main
        with self.assertRaises(SystemExit) as ctx:
            main(["/definitely/not/a/dir"])
        self.assertEqual(ctx.exception.code, 2)

    def test_missing_streamlit(self):
        from lverage.gui.__main__ import main
        with patch("importlib.util.find_spec", return_value=None):
            with self.assertRaises(SystemExit) as ctx:
                main([str(FIXTURE)])
        self.assertEqual(ctx.exception.code, 2)

    def test_success_path(self):
        from lverage.gui.__main__ import main
        # Pretend streamlit is installed so the test also runs without the gui extra.
        with patch("importlib.util.find_spec", return_value=object()), \
                patch("lverage.gui.__main__.subprocess.run") as run:
            run.return_value.returncode = 0
            code = main([str(FIXTURE), "--port", "8600"])
        self.assertEqual(code, 0)
        cmd = run.call_args[0][0]
        self.assertEqual(cmd[-2:], ["--", str(FIXTURE)])
        self.assertIn("8600", cmd)
        self.assertEqual(cmd[cmd.index("--server.address") + 1], "localhost")
        self.assertEqual(cmd[cmd.index("--browser.gatherUsageStats") + 1], "false")

    def test_custom_host(self):
        from lverage.gui.__main__ import main
        with patch("importlib.util.find_spec", return_value=object()), \
                patch("lverage.gui.__main__.subprocess.run") as run:
            run.return_value.returncode = 0
            main([str(FIXTURE), "--host", "0.0.0.0"])
        cmd = run.call_args[0][0]
        self.assertEqual(cmd[cmd.index("--server.address") + 1], "0.0.0.0")


if __name__ == "__main__":
    unittest.main()
