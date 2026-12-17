import csv
import importlib.util
import json
import os
import re
import shutil
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

TICKED = "_ticked_rows"

FIXTURE = Path(__file__).parent / "fixtures" / "gui_bundle"
APP = Path(__file__).parents[2] / "src" / "lverage" / "gui" / "app.py"
HAS_STREAMLIT = importlib.util.find_spec("streamlit") is not None
INJECTION = "![x](https://example.invalid/t.gif)"
FULL = "Full (results_full.csv)"
COMPACT = "Compact (results.csv)"


def _rewrite(path, edit):
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        columns = reader.fieldnames
        rows = list(reader)
    edit(rows)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def make_bundle(root, edit=None, edit_full=None):
    """Copy the fixture into ``root`` and let ``edit``/``edit_full`` change its rows.

    ``edit(rows)`` changes the rows of ``results.csv`` and ``edit_full(rows)`` those of
    ``results_full.csv``.
    """
    target = Path(root) / "bundle"
    shutil.copytree(FIXTURE, target)
    if edit is not None:
        _rewrite(target / "results.csv", edit)
    if edit_full is not None:
        _rewrite(target / "results_full.csv", edit_full)
    return target


def table_state(at):
    return at.get("dataframe")[0]


def headings(at):
    """Titles of the shown motif: bold headings (circos tables) and All Results' panel."""
    out = [m.value for m in at.markdown if m.value.startswith("**")]
    out += [re.sub(r"<[^>]+>", " ", m.value) for m in at.markdown
            if 'class="lv-sel-name"' in m.value]
    return out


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
        self.assertEqual([t.label for t in at.tabs],
                         ["Overview", "Comparisons", "All Results", "Errors", "Run Info"])
        self.assertIn("5 of 5 rows", self.count_text(at))
        self.assertTrue(any("Select a row" in i.value for i in at.info))

    def test_layout_facet_rail_three_columns(self):
        at = self.run_app()
        weights = [round(c.proto.weight, 2) for c in at.tabs[2].columns]
        for got, want in zip(weights[:3], [0.2, 0.52, 0.28]):  # filter rail, table, selected row
            self.assertAlmostEqual(got, want, delta=0.011)
        self.assertEqual(list(at.sidebar.selectbox), [])  # the controls are in the top bar

    def test_overview_table_layout_is_unchanged(self):
        at = self.run_with_pins(["q:GENE1"])
        weights = [round(c.proto.weight, 2) for c in at.tabs[0].columns]
        self.assertIn(0.62, weights)                          # table ~62%, motif panels ~38%
        self.assertIn(0.38, weights)
        self.assertEqual(self.panel_heights(at, 0), [400, 400])

    def select(self, at, position, rows=()):
        at.session_state[table_state(at).key] = {
            "selection": {"rows": list(rows), "columns": [],
                          "cells": [[position, "Gene"]]}}
        at.run()

    def panel_heights(self, at, tab=2):
        for column in at.tabs[tab].columns:
            panels = [c for c in column.children.values()
                      if type(c).__name__ == "Block" and c.proto.height_config.pixel_height]
            if panels:
                return [p.proto.height_config.pixel_height for p in panels]
        return []

    def tempdir(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        return tmp.name

    def use_full(self, at, motif_only=None):
        at.tabs[2].radio[0].set_value(FULL).run()
        if motif_only is not None:
            at.tabs[2].checkbox[0].set_value(motif_only).run()

    def facet_box(self, at, facet, label):
        """The checkbox of one facet value in the All Results rail."""
        return [c for c in at.tabs[2].checkbox
                if c.key.startswith(f"lvf_{facet}_") and c.label.replace("\\", "") == label][0]

    def count_text(self, at, tab=2):
        """The "N of M rows" line of a tab, without its markup."""
        line = [m.value for m in at.tabs[tab].markdown if "lv-num" in m.value][0]
        return re.sub(r"<[^>]+>", "", line)

    def tab_text(self, at, index=2):
        """Markdown, caption, info, error and warning text of one tab."""
        tab = at.tabs[index]
        elements = (list(tab.markdown) + list(tab.caption) + list(tab.info)
                    + list(tab.error) + list(tab.warning))
        return "\n".join(e.value for e in elements)

    def logo_card(self, at, index=2):
        return [m.value for m in at.tabs[index].markdown if "lv-logo-card" in m.value][0]

    def test_cell_selection_shows_motif(self):
        at = self.run_app()
        self.select(at, 0)
        self.assertEqual(len(at.exception), 0)
        self.assertFalse(any("Select a row" in i.value for i in at.info))
        self.assertTrue(any("MA0001.1" in h and "from GENE1" in h for h in headings(at)))
        self.assertTrue(any("SELECTED ROW 1" in m.value for m in at.tabs[2].markdown))
        self.assertIn("<svg", self.logo_card(at))
        labels = [b.proto.label for b in at.get("download_button")]
        self.assertEqual(labels, ["Download CSV", "Download Excel", "⬇ Ticked CSV",
                                  "⬇ Ticked Excel", "⬇ PNG", "⬇ SVG", "Save matrix"])

    def test_table_is_cell_selection_only(self):
        at = self.run_app()
        proto = table_state(at).proto
        enum = proto.DESCRIPTOR.fields_by_name["selection_mode"].enum_type
        modes = [enum.values_by_number[m].name for m in proto.selection_mode]
        self.assertEqual(modes, ["MULTI_ROW", "SINGLE_CELL"])   # ticks to compare, a click to show

    def test_cell_click_wins_over_ticked_row(self):
        at = self.run_app()
        self.select(at, 1, rows=[0])
        self.assertTrue(any("MA0002" in h for h in headings(at)))

    def test_selection_cleared_when_filter_changes(self):
        at = self.run_app()
        self.select(at, 0)
        self.assertTrue(any("GENE1" in h for h in headings(at)))
        self.facet_box(at, "gene", "GENE2").check().run()
        self.assertEqual(len(at.exception), 0)
        self.assertTrue(any("Select a row" in i.value for i in at.info))
        self.assertEqual(headings(at), [])

    def test_selected_panel_in_every_state(self):
        at = self.run_app()
        self.assertTrue(any("Select a row" in i.value for i in at.tabs[2].info))
        self.use_full(at, motif_only=False)
        self.select(at, 3)
        self.assertTrue(any("no motif" in i.value for i in at.tabs[2].info))
        self.select(at, 0)
        self.assertTrue(any("MA0001.1" in h for h in headings(at)))

    def test_invalid_pfm_row(self):
        def edit(rows):
            rows[0]["Motif PFM JSON"] = '{"A":[1,0],"C":[1,0],"G":[1,0],"T":[1,0]}'
        bundle = make_bundle(self.tempdir(), edit)
        at = self.run_app(bundle)
        self.select(at, 0)
        self.assertEqual(len(at.exception), 0)
        self.assertEqual(len(at.tabs[2].error), 1)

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
        self.assertIn("&#33;&#91;x&#93;(https", body[0])   # shown as HTML entities, not markdown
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
        self.use_full(at, motif_only=False)
        self.select(at, 0)
        box = [b for b in at.selectbox if b.label == "Format"][0]
        box.set_value("TRANSFAC").run()
        self.assertEqual([b for b in at.selectbox if b.label == "Format"][0].value, "TRANSFAC")
        self.select(at, 3)
        self.assertTrue(any("no motif" in i.value for i in at.info))
        self.select(at, 0)
        self.assertEqual([b for b in at.selectbox if b.label == "Format"][0].value, "TRANSFAC")

    def all_text(self, at):
        """Everything shown as markdown, caption, info, error or warning text."""
        elements = (list(at.markdown) + list(at.caption) + list(at.info)
                    + list(at.error) + list(at.warning))
        return "\n".join(e.value for e in elements)

    def inject_full_rows(self, rows):
        for i in (0, 3):  # row 0 has a motif, row 3 has none
            rows[i]["Gene"] = INJECTION
            rows[i]["Ortholog Species"] = INJECTION
            rows[i]["Hit Pfam Name"] = INJECTION
        rows[0]["JASPAR Tool DBD Identity Ratio"] = INJECTION

    def test_injection_is_escaped_in_every_panel(self):
        bundle = make_bundle(self.tempdir(), edit_full=self.inject_full_rows)
        at = self.run_app(bundle)
        self.use_full(at, motif_only=False)
        for position in (0, 3):
            with self.subTest(position=position):
                self.select(at, position)
                self.assertEqual(len(at.exception), 0)
                text = self.all_text(at)
                self.assertNotIn("![", text)
                shown = self.tab_text(at)
                self.assertTrue("\\!\\[x\\]" in shown or "&#33;&#91;x" in shown)

    def test_injection_in_motif_row_fields_is_escaped_separately(self):
        bundle = make_bundle(self.tempdir(), edit_full=self.inject_full_rows)
        at = self.run_app(bundle)
        self.use_full(at, motif_only=False)
        self.select(at, 0)
        sub = [m.value for m in at.markdown if 'class="lv-sel-sub"' in m.value][0]
        self.assertNotIn("![", sub)
        self.assertEqual(sub.count("&#33;&#91;x"), 1)             # the gene
        self.assertNotIn("DBD identity ratio", sub)               # a non-numeric ratio is left out
        self.select(at, 3)
        details = [m.value for m in at.markdown
                   if m.value.startswith(("**Gene", "**Species", "**Hit"))]
        self.assertEqual(len(details), 3)
        for line in details:
            self.assertNotIn("![", line)

    def test_injection_in_overview_is_escaped_and_wrapped(self):
        def edit(rows):
            rows[0]["Gene"] = INJECTION
            rows[0]["Motif Name"] = INJECTION
        def edit_full(rows):
            edit(rows)
            rows[0]["Query Pfam Name"] = INJECTION
        bundle = make_bundle(self.tempdir(), edit, edit_full)
        at = self.run_app(bundle)
        self.assertEqual(len(at.exception), 0)
        figures = [m.value for m in at.tabs[0].markdown
                   if m.value.startswith('<div class="lv-fig">')]
        self.assertEqual(len(figures), 2)
        for html in figures + [m.value for m in at.tabs[0].markdown if "lv-ledger" in m.value]:
            self.assertTrue(html.startswith("<div"))
            self.assertNotIn("![", html)
            self.assertNotIn("\n\n", html)
        self.assertNotIn("![", self.tab_text(at, 0))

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
        self.assertEqual(len(at.exception), 0)
        labels = [c.label for c in at.tabs[2].checkbox if c.key.startswith("lvf_species_")]
        self.assertTrue(any("Homo" in label for label in labels))
        self.assertFalse(any("\n" in label for label in labels))
        for markdown in at.tabs[2].markdown:
            self.assertNotIn("===", [line.strip() for line in markdown.value.splitlines()])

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

    def test_title_and_picker_follow_folder_not_stale_metadata_name(self):
        parent = self.make_parent()
        for folder in ("lverage.20261129_0900", "lverage.20261130_1043"):
            meta_path = parent / folder / "metadata.json"
            meta = json.loads(meta_path.read_text())
            meta["run_name"] = "Demo"            # as left by copying a folder in Finder
            meta_path.write_text(json.dumps(meta))
        at = self.run_app(parent)
        box = [b for b in at.selectbox if b.label == "Run"][0]
        self.assertEqual(list(box.options),
                         ["lverage.20261130_1043", "lverage.20261129_0900"])
        self.assertIn("lverage\\.20261130\\_1043", at.title[0].value)
        self.assertEqual(self.rename_box(at).value, "lverage.20261130_1043")
        box.set_value("lverage.20261129_0900").run()
        self.assertIn("lverage\\.20261129\\_0900", at.title[0].value)
        self.assertEqual(self.rename_box(at).value, "lverage.20261129_0900")

    def test_run_picker_for_parent_folder(self):
        at = self.run_app(self.make_parent())
        self.assertEqual(len(at.exception), 0)
        box = [b for b in at.selectbox if b.label == "Run"][0]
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
        self.assertEqual([b for b in at.selectbox if b.label == "Run"], [])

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
        [t for t in at.text_input if t.label == "Output folder path"][0].set_value(
            str(first)).run()
        self.select(at, 0)
        self.assertTrue(any("GENE1" in h for h in headings(at)))
        [t for t in at.text_input if t.label == "Output folder path"][0].set_value(
            str(second)).run()
        self.assertEqual(len(at.exception), 0)
        self.assertEqual(headings(at), [])
        self.assertTrue(any("Select a row" in i.value for i in at.info))

    def set_submitter(self, run, name):
        meta = json.loads((run / "metadata.json").read_text())
        meta["submitted_by"] = name
        (run / "metadata.json").write_text(json.dumps(meta))

    def rename_box(self, at):
        return [t for t in at.text_input if t.label == "New name"][0]

    def rename_button(self, at):
        return [b for b in at.button if b.label == "Rename"]

    def rename(self, at):
        """Click Rename, then confirm in the dialog."""
        self.rename_button(at)[0].click().run()
        confirm = [b for b in at.button if b.label == "Yes, Rename Folder"]
        self.assertEqual(len(confirm), 1)
        confirm[0].click().run()

    def test_rename_in_parent_mode(self):
        parent = self.make_parent()
        at = self.run_app(parent)
        self.assertEqual(self.rename_box(at).value, "lverage.20261130_1043")
        self.rename_box(at).set_value("Hox-final").run()
        self.rename(at)
        self.assertEqual(len(at.exception), 0)
        self.assertTrue((parent / "Hox-final").is_dir())
        self.assertFalse((parent / "lverage.20261130_1043").exists())
        box = [b for b in at.selectbox if b.label == "Run"][0]
        self.assertIn("Hox-final", list(box.options))
        self.assertEqual(box.value, "Hox-final")
        self.assertIn("Hox\\-final", at.title[0].value)
        self.assertIn("NEWGENE", set(table_state(at).value["Gene"]))
        meta = json.loads((parent / "Hox-final" / "metadata.json").read_text())
        self.assertEqual(meta["run_name"], "Hox-final")

    def test_rename_in_single_run_mode_keeps_page_working(self):
        tmp = self.tempdir()
        run = Path(tmp) / "single"
        shutil.copytree(FIXTURE, run)
        at = self.run_app(run)
        self.rename_box(at).set_value("renamed.run").run()
        self.rename(at)
        self.assertEqual(len(at.exception), 0)
        self.assertEqual(len(at.error), 0)
        self.assertTrue((Path(tmp) / "renamed.run").is_dir())
        self.assertFalse(run.exists())
        self.assertIn("renamed\\.run", at.title[0].value)
        self.assertEqual([t.label for t in at.tabs],
                         ["Overview", "Comparisons", "All Results", "Errors", "Run Info"])
        self.assertIn("5 of 5 rows", self.count_text(at))

    def test_cancelled_rename_changes_nothing(self):
        parent = self.make_parent()
        at = self.run_app(parent)
        before = sorted(p.name for p in parent.iterdir())
        self.rename_box(at).set_value("Hox-final").run()
        self.rename_button(at)[0].click().run()
        self.assertTrue(any("renames the run folder on disk" in w.value for w in at.warning))
        [b for b in at.button if b.label == "Cancel"][0].click().run()
        self.assertEqual(len(at.exception), 0)
        self.assertEqual(sorted(p.name for p in parent.iterdir()), before)

    def test_table_rows_are_labelled_not_a_column(self):
        at = self.run_app()
        frame = table_state(at).value
        self.assertEqual(frame.index.name, "Row")
        self.assertNotIn("Row", list(frame.columns))
        self.assertEqual(list(frame.columns[:2]), ["Gene", "Motif Name"])
        self.assertIn("BLAST E-value", list(frame.columns))

    def test_invalid_rename_shows_error_and_changes_nothing(self):
        parent = self.make_parent()
        at = self.run_app(parent)
        before = sorted(p.name for p in parent.iterdir())
        self.rename_box(at).set_value("bad/name").run()
        self.rename(at)
        self.assertEqual(len(at.exception), 0)
        self.assertEqual(len(at.error), 1)
        self.assertIn("invalid run name", at.error[0].value)
        self.assertEqual(sorted(p.name for p in parent.iterdir()), before)
        self.rename_box(at).set_value("lverage.20261129_0900").run()
        self.rename(at)
        self.assertEqual(len(at.error), 1)
        self.assertIn("already exists", at.error[0].value)
        self.assertEqual(sorted(p.name for p in parent.iterdir()), before)

    def test_other_submitter_cannot_rename(self):
        tmp = self.tempdir()
        run = Path(tmp) / "theirs"
        shutil.copytree(FIXTURE, run)
        self.set_submitter(run, "someone-else-entirely")
        at = self.run_app(run)
        self.assertEqual(len(at.exception), 0)
        self.assertEqual(self.rename_button(at), [])
        self.assertNotIn("Rename run", [e.label for e in at.expander])
        captions = [c.value for c in at.caption]
        self.assertTrue(any("Submitted by someone\\-else\\-entirely; only they can rename "
                            "this run" in c for c in captions))

    def test_in_progress_run_shows_caption_not_expander(self):
        tmp = self.tempdir()
        run = Path(tmp) / "busy"
        shutil.copytree(FIXTURE, run)
        meta = json.loads((run / "metadata.json").read_text())
        meta["completion"] = "in-progress"
        (run / "metadata.json").write_text(json.dumps(meta))
        at = self.run_app(run)
        self.assertEqual(len(at.exception), 0)
        self.assertEqual(self.rename_button(at), [])
        self.assertNotIn("Rename run", [e.label for e in at.expander])
        self.assertTrue(any("still in progress; rename it after it finishes" in c.value
                            for c in at.caption))

    def test_missing_single_run_error_mentions_rename(self):
        at = self.run_app(Path(self.tempdir()) / "nope")
        self.assertTrue(any("If this run was renamed, open its new folder or the parent folder"
                            in e.value for e in at.error))

    def test_footer_in_every_state(self):
        def footer_text(at):
            return "\n".join(m.value for m in at.markdown if m.value.startswith('<div class="lv-footer"'))
        states = {"normal": self.run_app()}
        states["missing folder"] = self.run_app(Path(self.tempdir()) / "nope")
        states["no folder"] = self.run_app_without_folder()
        for label, at in states.items():
            with self.subTest(state=label):
                self.assertEqual(len(at.exception), 0)
                text = footer_text(at)
                self.assertIn("Lverage, developed by the Bradham Lab, Boston University.", text)
                self.assertIn("Cynthia A. Bradham (Principal Investigator)", text)
                self.assertIn("Anthony B. Garza, Stephanie P. Hao, Yeting Li, Thomas Shin "
                              "(Software Developers)", text)
                self.assertIn('href="https://github.com/BradhamLab/Lverage"', text)
                self.assertIn('rel="noopener noreferrer"', text)
                self.assertIn('target="_blank"', text)
                self.assertNotIn("@", text)

    def run_app_without_folder(self):
        from streamlit.testing.v1 import AppTest
        env = {k: v for k, v in os.environ.items() if k != "LVERAGE_GUI_OUTPUT_DIR"}
        patcher = patch.dict(os.environ, env, clear=True)
        patcher.start()
        self.addCleanup(patcher.stop)
        argv_patcher = patch.object(sys, "argv", ["app.py"])
        argv_patcher.start()
        self.addCleanup(argv_patcher.stop)
        at = AppTest.from_file(str(APP), default_timeout=30)
        at.run()
        return at

    def test_logo_colour_choice(self):
        from lverage.gui.theme import CLASSIC, COLOURBLIND_SAFE
        at = self.run_app()
        box = [b for b in at.selectbox if b.label == "Color Preference"][0]
        self.assertEqual(list(box.options), ["Colour-blind safe", "Classic"])
        self.assertEqual(box.value, "Colour-blind safe")
        self.select(at, 0)
        for index in (0, 2):  # the overview inspector and the results panel
            svg = self.logo_card(at, index)
            self.assertIn(COLOURBLIND_SAFE["A"], svg)
            self.assertNotIn(CLASSIC["A"], svg)
        [b for b in at.selectbox if b.label == "Color Preference"][0].set_value("Classic").run()
        for index in (0, 2):
            svg = self.logo_card(at, index)
            self.assertIn(CLASSIC["A"], svg)
            self.assertNotIn(COLOURBLIND_SAFE["A"], svg)

    def test_overview_is_first_and_renders(self):
        at = self.run_app()
        self.assertEqual(len(at.exception), 0)
        self.assertEqual(at.tabs[0].label, "Overview")
        markdown = [m.value for m in at.tabs[0].markdown]
        headers = [h.value for h in at.tabs[0].header]
        subheaders = [h.value for h in at.tabs[0].subheader]
        self.assertIn("Summary Figures", headers)
        for title in ("Motifs per Gene", "From Query to DBD Family to Motif",
                      "BLAST Hits Reaching Each Stage, per Gene"):
            self.assertIn(title, subheaders)
        self.assertFalse(any("Fig." in m for m in markdown + headers + subheaders))
        wheel = [m for m in markdown if "Motifs per gene" in m and "<svg" in m][0]
        self.assertIn("motif rows", wheel)
        self.assertIn(">5</text>", wheel)
        self.assertTrue(any("<table>" in m and "no motif" in m for m in markdown))
        self.assertTrue(any("<svg" in m and "Flow of motif rows" in m for m in markdown))
        captions = " ".join(c.value for c in at.tabs[0].caption)
        self.assertIn("Band width = distinct BLAST hits; a hit can feed more than one band.",
                      captions)

    def run_with_pins(self, pins, path=FIXTURE):
        import lverage.gui.circos_view as circos_view
        patcher = patch.object(circos_view, "circos", lambda data, key, logo_colours=None: list(pins))
        patcher.start()
        self.addCleanup(patcher.stop)
        return self.run_app(path)

    def test_circos_is_drawn_without_a_theme_callback_and_changes_no_server_theme(self):
        import lverage.gui.circos_view as circos_view
        from streamlit import config
        calls, config_calls = [], []

        def fake_circos(data, key, logo_colours=None):
            calls.append(key)
            return []

        patchers = [patch.object(circos_view, "circos", fake_circos),
                    patch.object(config, "set_option",
                                 lambda n, v: config_calls.append((n, v)))]
        for patcher in patchers:
            patcher.start()
            self.addCleanup(patcher.stop)
        at = self.run_app(FIXTURE)
        self.assertEqual(len(at.exception), 0)
        self.assertTrue(calls)
        self.assertEqual([n for n, _ in config_calls if n.startswith("theme.base")], [])
        self.assertEqual([n for n, _ in config_calls
                          if n.startswith("theme.") and n not in
                          {"theme.font", "theme.headingFont", "theme.headingFontSizes",
                           "theme.headingFontWeights"}], [])
        self.assertNotIn("lv_theme", at.session_state)

    def test_theme_type_ignores_session_state(self):
        at = self.run_app()
        at.session_state["lv_theme"] = "dark"           # the old whole-server choice
        at.session_state["lv_theme_request"] = "1:1"
        at.run()
        wheel = [m.value for m in at.tabs[0].markdown
                 if "Motifs per gene" in m.value and "<svg" in m.value][0]
        from lverage.gui.theme import chart_palette
        self.assertIn(chart_palette("light")["bg"], wheel)
        self.assertNotIn(chart_palette("dark")["bg"], wheel)

    def test_overview_starts_with_circos_and_hint(self):
        at = self.run_with_pins([])
        self.assertEqual(len(at.exception), 0)
        markdown = [m.value for m in at.tabs[0].markdown]
        self.assertEqual(at.tabs[0].header[0].value, "Run Overview")
        captions = " ".join(c.value for c in at.tabs[0].caption)
        self.assertIn("Click a gene, motif, group or ribbon", captions)
        self.assertEqual(at.tabs[0].expander[0].label, "Show Summary Figures")

    def test_circos_selection_filters_rows_and_shows_motif(self):
        at = self.run_with_pins(["q:GENE1"])
        self.assertEqual(len(at.exception), 0)
        self.assertTrue(any("3 of 9 rows" in m.value for m in at.tabs[0].markdown))
        self.assertIn("Locked: gene GENE1", " ".join(c.value for c in at.tabs[0].caption))
        at.tabs[0].checkbox[0].set_value(False).run()
        self.assertTrue(any("5 of 9 rows" in m.value for m in at.tabs[0].markdown))
        table = at.tabs[0].get("dataframe")[0]
        at.session_state[table.key] = {"selection": {"rows": [], "columns": [],
                                                     "cells": [[1, "Gene"]]}}
        at.run()
        self.assertTrue(any(m.value.startswith("**MA0002\\.2") and "GENE1" in m.value
                            for m in at.tabs[0].markdown))

    def test_rows_selected_in_both_tables_do_not_clash(self):
        at = self.run_with_pins(["q:GENE1"])
        for tab in (0, 2):
            table = at.tabs[tab].get("dataframe")[0]
            at.session_state[table.key] = {"selection": {"rows": [], "columns": [],
                                                         "cells": [[0, "Gene"]]}}
            at.run()
        self.assertEqual(len(at.exception), 0)
        for tab in (0, 2):
            self.assertTrue([b for b in at.tabs[tab].selectbox if b.label == "Format"])
            labels = [b.proto.label for b in at.tabs[tab].get("download_button")]
            self.assertIn("⬇ PNG", labels)
            self.assertIn("Save matrix", labels)

    def test_circos_table_shows_compact_columns_plus_evalue(self):
        from lverage.cli import RESULT_HEADERS
        at = self.run_with_pins(["q:GENE1"])
        frame = at.tabs[0].get("dataframe")[0].value
        expected = {c for c in RESULT_HEADERS if c != "Motif PFM JSON"} | {"BLAST E-value"}
        self.assertEqual(set(frame.columns), expected)
        self.assertEqual(len(frame.columns), 10)
        self.assertEqual(list(frame.columns[:5]),
                         ["Gene", "Motif Name", "JASPAR Tool DBD Identity Ratio",
                          "Ortholog Species", "Hit Pfam Name"])

    def test_short_ratio_header_and_csv_default_format(self):
        at = self.run_app()
        self.select(at, 0)
        proto = at.tabs[2].get("dataframe")[0].proto
        self.assertIn('"label": "JASPAR IR"', proto.columns)
        self.assertIn('"label": "Global ID %"', proto.columns)
        box = [b for b in at.tabs[2].selectbox if b.label == "Format"][0]
        self.assertEqual(box.value, "CSV (counts)")

    def tick(self, at, tab, positions):
        table = at.tabs[tab].get("dataframe")[0]
        at.session_state[table.key] = {"selection": {"rows": list(positions), "columns": [],
                                                     "cells": []}}
        at.run()

    def test_compare_ticked_rows_opens_comparisons_tab(self):
        at = self.run_with_pins(["q:GENE1"])
        button = [b for b in at.tabs[0].button if b.label.startswith("Add to Comparison")][0]
        self.assertTrue(button.disabled)
        self.tick(at, 0, [0, 1])
        button = [b for b in at.tabs[0].button if b.label.startswith("Add to Comparison")][0]
        self.assertEqual(button.label, "Add to Comparison (2)")
        button.click().run()
        self.assertEqual(len(at.exception), 0)
        self.assertEqual(at.session_state["lv_main_tab"], "Comparisons")
        entries = at.session_state["_compare_entries"]
        self.assertEqual(len(entries), 2)
        html = [m.value for m in at.tabs[1].markdown if 'class="lv-cmp"' in m.value]
        self.assertEqual(len(html), 1)
        self.assertEqual(html[0].count('class="lv-cmp-row"'), 2)
        self.assertEqual(at.tabs[1].expander[0].label, "Show Motif Matrices")
        self.assertEqual([h.value for h in at.tabs[1].subheader], ["Motif Logos", "Motif Matrices"])
        self.assertFalse(at.tabs[1].expander[0].proto.expanded)   # folded away until opened
        self.assertEqual([h.value for h in at.tabs[1].header], ["Motif Comparison"])
        # ticks from the All Results tab are added; the motifs from tab 1 stay
        self.tick(at, 2, [0, 1, 2])
        [b for b in at.tabs[2].button if b.label == "Compare"][0].click().run()
        self.assertGreater(len(at.session_state["_compare_entries"]), 2)
        self.assertEqual([e["label"] for e in at.session_state["_compare_entries"]][:2],
                         [e["label"] for e in entries])
        [b for b in at.tabs[1].button if b.label == "Clear Comparison"][0].click().run()
        self.assertEqual(at.session_state["_compare_entries"], [])
        self.assertTrue(any("Nothing to compare yet" in i.value for i in at.tabs[1].info))

    def test_ticked_row_shows_in_panel_without_a_cell_click(self):
        at = self.run_app()
        self.tick(at, 2, [1])
        self.assertTrue(any("MA0002" in h for h in headings(at)))

    def test_banner_summary_counts_completed_genes(self):
        at = self.run_app()
        caption = at.caption[0].value
        self.assertIn("Completed: ", caption)
        self.assertIn(" genes", caption)
        self.assertNotIn("Completion: completed", caption)

    def test_circos_ribbon_selection(self):
        at = self.run_with_pins(["q:GENE2|R:Homeodomain"])
        self.assertTrue(any("2 of 9 rows" in m.value for m in at.tabs[0].markdown))

    def test_results_tab_follows_circos_selection(self):
        at = self.run_with_pins(["q:GENE2"])
        self.assertEqual(len(at.exception), 0)
        box = [c for c in at.tabs[2].checkbox if c.label.startswith("Only rows in the circos")][0]
        self.assertTrue(box.value)
        self.assertIn("2 of 5 rows", self.count_text(at))
        box.set_value(False).run()
        self.assertIn("5 of 5 rows", self.count_text(at))

    def test_results_tab_class_pin_matches_compact_rows(self):
        at = self.run_with_pins(["R:Homeodomain"])
        self.assertIn("2 of 5 rows", self.count_text(at))

    def test_results_tab_has_no_circos_filter_without_pins(self):
        at = self.run_with_pins([])
        self.assertFalse([c for c in at.tabs[2].checkbox
                          if c.label.startswith("Only rows in the circos")])

    def test_overview_without_full_file_uses_row_fallback(self):
        bundle = make_bundle(self.tempdir())
        (bundle / "results_full.csv").unlink()
        at = self.run_app(bundle)
        self.assertEqual(len(at.exception), 0)
        captions = " ".join(c.value for c in at.tabs[0].caption)
        self.assertIn("Band width = result rows (BLAST hit IDs unavailable for this run).",
                      captions)
        self.assertTrue(any("per-stage counts are unavailable" in m.value
                            for m in at.tabs[0].markdown))

    def test_inspector_changes_gene(self):
        at = self.run_app()
        box = [b for b in at.tabs[0].selectbox if b.label == "Gene"][0]
        self.assertEqual(list(box.options), ["GENE1", "GENE2", "GENE3"])
        self.assertEqual(box.value, "GENE1")
        shown = [m.value for m in at.tabs[0].markdown if "lv-inspect" in m.value][0]
        self.assertIn("GENE1", shown)
        self.assertIn(">3</span> rows in results", shown)
        box.set_value("GENE3").run()
        self.assertEqual(len(at.exception), 0)
        shown = [m.value for m in at.tabs[0].markdown if "lv-inspect" in m.value][0]
        self.assertIn("GENE3", shown)
        self.assertIn("No motif for this gene", shown)
        self.assertEqual([m for m in at.tabs[0].markdown if "lv-logo-card" in m.value], [])
        box = [b for b in at.tabs[0].selectbox if b.label == "Gene"][0]
        box.set_value("GENE2").run()
        shown = [m.value for m in at.tabs[0].markdown if "lv-inspect" in m.value][0]
        self.assertIn("Homeobox, PAX", shown)

    def test_file_toggle_offers_both_files(self):
        at = self.run_app()
        radio = at.tabs[2].radio[0]
        self.assertEqual(list(radio.options), ["Compact", "Full"])
        self.assertEqual(radio.value, COMPACT)

    def test_file_toggle_absent_without_full_file(self):
        bundle = make_bundle(self.tempdir())
        (bundle / "results_full.csv").unlink()
        at = self.run_app(bundle)
        self.assertEqual(len(at.exception), 0)
        self.assertEqual(len(at.tabs[2].radio), 0)
        self.assertTrue(any("Showing Compact (results.csv) only" in c.value
                            for c in at.tabs[2].caption))
        self.assertIn("5 of 5 rows", self.count_text(at))

    def test_full_file_row_counts_and_motif_filter(self):
        at = self.run_app()
        self.use_full(at)
        self.assertIn("5 of 9 rows", self.count_text(at))
        at.tabs[2].checkbox[0].set_value(False).run()
        self.assertIn("9 of 9 rows", self.count_text(at))
        self.facet_box(at, "gene", "GENE3").check().run()
        self.assertIn("2 of 9 rows", self.count_text(at))
        self.assertEqual(len(at.exception), 0)

    def test_full_file_range_filters(self):
        at = self.run_app()
        self.use_full(at, motif_only=False)
        names = [s.label for s in at.tabs[2].slider]
        self.assertEqual(names, ["Global Alignment Identity Percent", "BLAST Identity Percent",
                                 "JASPAR Tool DBD Identity Ratio"])
        slider = [s for s in at.tabs[2].slider if s.label.startswith("Global")][0]
        self.assertEqual(slider.value, (40.0, 91.0))
        slider.set_value((65.0, 91.0)).run()
        self.assertIn("5 of 9 rows", self.count_text(at))  # blank values are excluded
        slider = [s for s in at.tabs[2].slider if s.label.startswith("Global")][0]
        slider.set_value((40.0, 91.0)).run()
        self.assertIn("9 of 9 rows", self.count_text(at))  # full extent keeps blank values
        box = at.tabs[2].number_input[0]
        self.assertEqual(box.label, "Max BLAST E-value")
        box.set_value(1e-9).run()
        self.assertEqual(len(at.exception), 0)
        self.assertIn("6 of 9 rows", self.count_text(at))

    def test_compact_file_has_no_range_filters(self):
        at = self.run_app()
        self.assertEqual(len(at.tabs[2].slider), 0)
        self.assertEqual(len(at.tabs[2].number_input), 0)

    def test_download_button_for_filtered_table(self):
        at = self.run_app()
        labels = [b.proto.label for b in at.tabs[2].get("download_button")]
        self.assertEqual(labels, ["Download CSV", "Download Excel", "⬇ Ticked CSV",
                                  "⬇ Ticked Excel"])
        self.assertTrue(all(b.proto.disabled for b in at.tabs[2].get("download_button")[2:]))

    def test_ticked_rows_download_on_their_own(self):
        at = self.run_app()
        self.tick(at, 2, [0, 2])
        buttons = at.tabs[2].get("download_button")
        self.assertEqual([b.proto.label for b in buttons][2:4],
                         ["⬇ Ticked CSV", "⬇ Ticked Excel"])
        self.assertTrue(any("2</b> ticked" in m.value for m in at.tabs[2].markdown))
        self.assertFalse(buttons[2].proto.disabled)

    def test_ticks_carry_between_overview_and_all_results(self):
        at = self.run_with_pins(["q:GENE1"])
        self.tick(at, 0, [0])
        self.assertEqual(len(at.exception), 0)
        overview = at.tabs[0].get("dataframe")[0]
        results = at.tabs[2].get("dataframe")[0]
        ticked = at.session_state[TICKED]
        self.assertEqual(len(ticked), 1)
        self.assertEqual(len(at.session_state[results.key]["selection"]["rows"]), 1)
        # unticking in All Results unticks it on the Overview too
        self.tick(at, 2, [])
        self.assertEqual(at.session_state[TICKED], set())
        self.assertEqual(list(at.session_state[overview.key]["selection"]["rows"]), [])

    def test_full_file_row_without_motif_shows_message(self):
        at = self.run_app()
        self.use_full(at, motif_only=False)
        self.select(at, 3)
        self.assertEqual(len(at.exception), 0)
        self.assertTrue(any("no motif" in i.value for i in at.tabs[2].info))

    def test_switching_file_clears_selection(self):
        at = self.run_app()
        self.select(at, 0)
        self.assertTrue(any("GENE1" in h for h in headings(at)))
        self.use_full(at)
        self.assertEqual(headings(at), [])
        self.assertTrue(any("Select a row" in i.value for i in at.tabs[2].info))

    def test_theme_type_falls_back_to_light(self):
        at = self.run_app()
        wheel = [m.value for m in at.tabs[0].markdown
                 if "Motifs per gene" in m.value and "<svg" in m.value][0]
        from lverage.gui.theme import chart_palette
        self.assertIn(chart_palette("light")["bg"], wheel)

    def test_style_block_honours_accessibility_preferences(self):
        at = self.run_app()
        css = "\n".join(m.value for m in at.markdown if m.value.startswith("<style>"))
        for rule in ("prefers-contrast: more", "forced-colors: active",
                     "prefers-reduced-motion: reduce"):
            self.assertIn(rule, css)

    # --- rename: the confirmation dialog is kept open by session state, and failures are shown

    def test_clicking_rename_stores_the_pending_rename_and_cancel_clears_it(self):
        parent = self.make_parent()
        at = self.run_app(parent)
        self.rename_box(at).set_value("Hox-final").run()
        self.rename_button(at)[0].click().run()
        run = str(parent.resolve() / "lverage.20261130_1043")
        self.assertEqual(at.session_state["_pending_rename"], (run, "Hox-final"))
        at.run()                                      # any later rerun still shows the dialog
        self.assertTrue(any(b.label == "Yes, Rename Folder" for b in at.button))
        [b for b in at.button if b.label == "Cancel"][0].click().run()
        self.assertNotIn("_pending_rename", at.session_state)
        self.assertFalse(any(b.label == "Yes, Rename Folder" for b in at.button))

    def test_a_pending_rename_for_another_run_is_dropped(self):
        parent = self.make_parent()
        at = self.run_app(parent)
        at.session_state["_pending_rename"] = (str(parent / "somewhere-else"), "x")
        at.run()
        self.assertNotIn("_pending_rename", at.session_state)
        self.assertFalse(any(b.label == "Yes, Rename Folder" for b in at.button))

    def test_read_only_folder_shows_an_error_and_the_viewer_stays_usable(self):
        parent = self.make_parent()
        at = self.run_app(parent)
        self.rename_box(at).set_value("Hox-final").run()
        denied = PermissionError(13, "Permission denied")
        with patch("lverage.run_naming.write_text_atomically", side_effect=denied):
            self.rename(at)
        self.assertEqual(len(at.exception), 0)
        self.assertEqual(len(at.error), 1)
        self.assertIn("permission was denied", at.error[0].value)
        self.assertNotIn("_pending_rename", at.session_state)
        self.assertTrue((parent / "lverage.20261130_1043").is_dir())
        at.run()
        self.assertEqual(len(at.exception), 0)
        self.assertIn("5 of 5 rows", self.count_text(at))

    def test_rename_blocked_by_an_open_file_shows_an_error(self):
        parent = self.make_parent()
        at = self.run_app(parent)
        self.rename_box(at).set_value("Hox-final").run()
        with patch("lverage.run_naming.os.rename", side_effect=PermissionError(13, "in use")):
            self.rename(at)
        self.assertEqual(len(at.exception), 0)
        self.assertEqual(len(at.error), 1)
        self.assertIn("open in another program", at.error[0].value)
        meta = json.loads((parent / "lverage.20261130_1043" / "metadata.json").read_text())
        self.assertNotEqual(meta.get("run_name"), "Hox-final")       # restored

    def test_unwritable_report_after_a_rename_is_a_warning_not_a_crash(self):
        parent = self.make_parent()
        run = parent / "lverage.20261130_1043"
        (run / "lverage_report.html").write_text("old")
        at = self.run_app(parent)
        self.rename_box(at).set_value("Hox-final").run()
        with patch("lverage.gui.report.write_text_atomically",
                   side_effect=PermissionError(13, "Permission denied")):
            self.rename(at)
        self.assertEqual(len(at.exception), 0)
        self.assertTrue((parent / "Hox-final").is_dir())
        self.assertTrue(any("HTML report was not updated" in w.value for w in at.warning))

    def test_tilde_in_the_folder_box_is_expanded(self):
        from streamlit.testing.v1 import AppTest
        tmp = self.tempdir()
        shutil.copytree(FIXTURE, Path(tmp) / "myrun")
        env = {k: v for k, v in os.environ.items() if k != "LVERAGE_GUI_OUTPUT_DIR"}
        env.update(HOME=tmp, USERPROFILE=tmp)
        patcher = patch.dict(os.environ, env, clear=True)
        patcher.start()
        self.addCleanup(patcher.stop)
        argv_patcher = patch.object(sys, "argv", ["app.py"])
        argv_patcher.start()
        self.addCleanup(argv_patcher.stop)
        at = AppTest.from_file(str(APP), default_timeout=30)
        at.run()
        [t for t in at.text_input if t.label == "Output folder path"][0].set_value(
            "~/myrun").run()
        self.assertEqual(len(at.exception), 0)
        self.assertIn("5 of 5 rows", self.count_text(at))

    # --- the Facet rail

    def test_rail_has_file_search_checkboxes_and_facets(self):
        at = self.run_app()
        tab = at.tabs[2]
        self.assertEqual([t.placeholder for t in tab.text_input], ["Search…"])
        self.assertEqual([s.label for s in tab.selectbox if s.label == "Search column"],
                         ["Search column"])
        self.assertEqual(tab.selectbox[0].options[0], "in any column")
        self.assertEqual(tab.checkbox[0].label, "Only rows with a motif")
        text = self.tab_text(at)
        for heading in ("FILE", "SEARCH", "GENE · ROWS", "ORTHOLOG SPECIES", "HIT PFAM"):
            self.assertIn(heading, text)
        self.assertIn("Range sliders show when the Full file is on.", text)
        self.assertEqual(len(tab.slider), 0)

    def test_gene_counts_come_from_the_other_filters(self):
        at = self.run_app()
        self.use_full(at, motif_only=False)
        counts = [m.value for m in at.tabs[2].markdown if 'class="lv-fbar"' in m.value]
        self.assertIn('<span class="lv-fcount">5</span>', counts[0])        # GENE1 has 5 rows
        self.facet_box(at, "species", "Homo sapiens").check().run()          # GENE2 x2, GENE3 x1
        self.assertIn("3 of 9 rows", self.count_text(at))
        # Genes now count only rows from Homo sapiens; the species list ignores its own filter.
        self.assertEqual({c.label for c in at.tabs[2].checkbox
                          if c.key.startswith("lvf_gene_")}, {"GENE2", "GENE3"})
        species = {c.label for c in at.tabs[2].checkbox if c.key.startswith("lvf_species_")}
        self.assertTrue({"Homo sapiens", "Mus musculus"} <= species)

    def test_species_and_pfam_filters_and_the_none_label(self):
        at = self.run_app()
        self.use_full(at, motif_only=False)
        labels = {c.label.replace("\\", "") for c in at.tabs[2].checkbox
                  if c.key.startswith("lvf_species_")}
        self.assertIn("(none)", labels)                     # rows with no ortholog species
        self.facet_box(at, "species", "(none)").check().run()
        self.assertIn("1 of 9 rows", self.count_text(at))   # GENE1's BLAST hit with no species
        self.facet_box(at, "species", "(none)").uncheck().run()
        self.facet_box(at, "pfam", "(none)").check().run()
        self.assertIn("2 of 9 rows", self.count_text(at))   # rows with no Hit Pfam
        self.assertEqual(len(at.exception), 0)

    def test_chips_show_active_filters_and_clear_them(self):
        at = self.run_app()
        self.use_full(at, motif_only=False)
        self.facet_box(at, "gene", "GENE2").check().run()
        self.facet_box(at, "species", "Homo sapiens").check().run()
        slider = [s for s in at.tabs[2].slider if s.label.startswith("Global")][0]
        slider.set_value((85.0, 91.0)).run()
        chips = [b for b in at.tabs[2].button if b.key and b.key.startswith("lv-chip-")]
        self.assertEqual([b.label.replace("\\", "") for b in chips],
                         ["gene: GENE2 ✕", "species: Homo sapiens ✕", "global ≥ 85% ✕"])
        self.assertIn("2 of 9 rows", self.count_text(at))
        chips[0].click().run()                               # clear the gene filter
        self.assertEqual(len(at.exception), 0)
        self.assertIn("2 of 9 rows", self.count_text(at))      # Homo sapiens, global >= 85: GENE2
        self.assertFalse(self.facet_box(at, "gene", "GENE2").value)
        chips = [b for b in at.tabs[2].button if b.key and b.key.startswith("lv-chip-")]
        self.assertEqual([b.label.replace("\\", "") for b in chips],
                         ["species: Homo sapiens ✕", "global ≥ 85% ✕"])
        chips[1].click().run()                               # clear the range
        slider = [s for s in at.tabs[2].slider if s.label.startswith("Global")][0]
        self.assertEqual(slider.value, (40.0, 91.0))
        self.assertIn("3 of 9 rows", self.count_text(at))
        [b for b in at.tabs[2].button if b.key and b.key.startswith("lv-chip-")][0].click().run()
        self.assertIn("9 of 9 rows", self.count_text(at))
        self.assertEqual([b for b in at.tabs[2].button if b.key
                          and b.key.startswith("lv-chip-")], [])

    def test_search_chip_and_evalue_chip(self):
        at = self.run_app()
        self.use_full(at, motif_only=False)
        at.tabs[2].text_input[0].set_value("homeobox").run()
        chips = self.chip_labels(at)
        self.assertEqual(chips, ["search: homeobox ✕"])
        self.assertIn("2 of 9 rows", self.count_text(at))
        at.tabs[2].number_input[0].set_value(1e-9).run()
        chips = self.chip_labels(at)
        self.assertEqual(chips, ["E-value ≤ 1e-09 ✕", "search: homeobox ✕"])

    def test_histograms_use_theme_colours_and_follow_the_slider(self):
        from lverage.gui.theme import chart_palette
        at = self.run_app()
        self.use_full(at, motif_only=False)
        palette = chart_palette("light")

        def svgs():
            return [m.value for m in at.tabs[2].markdown if 'class="lv-hist"' in m.value]
        self.assertEqual(len(svgs()), 3)
        self.assertTrue(all(palette["accent"] in v and palette["grid"] not in v for v in svgs()))
        slider = [s for s in at.tabs[2].slider if s.label.startswith("Global")][0]
        slider.set_value((85.0, 91.0)).run()
        first = svgs()[0]
        self.assertIn(palette["accent"], first)
        self.assertIn(palette["grid"], first)                # bars outside the range are muted
        self.assertEqual(first.count("<rect"), 20)

    def test_all_results_css_is_scoped_and_other_tabs_have_none_of_it(self):
        at = self.run_app()
        css = [m.value for m in at.tabs[2].markdown if m.value.startswith("<style>")]
        self.assertEqual(len(css), 1)
        self.assertIn("stSliderThumbValue", css[0])
        for tab in (0, 1, 3, 4):
            self.assertFalse([m for m in at.tabs[tab].markdown if "st-key-lv-results" in m.value])

    def test_ticks_strip_and_compare_button(self):
        at = self.run_app()
        buttons = [b for b in at.tabs[2].button if b.label == "Compare"]
        self.assertTrue(buttons[0].disabled)
        self.tick(at, 2, [0, 1])
        self.assertTrue(any("2</b> ticked" in m.value for m in at.tabs[2].markdown))
        [b for b in at.tabs[2].button if b.label == "Compare"][0].click().run()
        self.assertEqual(at.session_state["lv_main_tab"], "Comparisons")
        self.assertEqual(len(at.session_state["_compare_entries"]), 2)

    def test_selected_panel_shows_the_ratio_only_when_numeric(self):
        at = self.run_app()
        self.select(at, 0)
        sub = [m.value for m in at.tabs[2].markdown if 'class="lv-sel-sub"' in m.value][0]
        self.assertIn("MA0001.1", sub)
        self.assertIn("from GENE1", sub)
        self.assertIn("DBD identity ratio 0.95", sub)
        labels = [m.value for m in at.tabs[2].markdown if "COUNTS MATRIX" in m.value]
        self.assertEqual(len(labels), 1)

    # --- gene nicknames in the viewer

    def nickname_run(self, nicknames):
        run = Path(self.tempdir()) / "nick"
        shutil.copytree(FIXTURE, run)
        meta = json.loads((run / "metadata.json").read_text())
        meta["gene_nicknames"] = nicknames
        (run / "metadata.json").write_text(json.dumps(meta))
        return run

    def test_nicknames_are_shown_beside_the_real_gene(self):
        at = self.run_app(self.nickname_run({"GENE1": "Sox2 copy B"}))
        self.assertEqual(len(at.exception), 0)
        frame = table_state(at).value
        self.assertEqual(list(frame.columns[:3]), ["Gene", "Nickname", "Motif Name"])
        self.assertEqual(set(frame["Gene"]), {"GENE1", "GENE2"})                 # real ids kept
        self.assertEqual(dict(zip(frame["Gene"], frame["Nickname"]))["GENE1"], "Sox2 copy B")
        labels = {c.label for c in at.tabs[2].checkbox if c.key.startswith("lvf_gene_")}
        self.assertEqual(labels, {"Sox2 copy B", "GENE2"})   # GENE3 has no rows with a motif

    def test_filters_and_chips_are_keyed_on_real_ids_but_shown_by_nickname(self):
        at = self.run_app(self.nickname_run({"GENE1": "Sox2 copy B"}))
        self.facet_box(at, "gene", "Sox2 copy B").check().run()
        self.assertIn("3 of 5 rows", self.count_text(at))
        self.assertEqual({r for r in table_state(at).value["Gene"]}, {"GENE1"})
        chips = self.chip_labels(at)
        self.assertEqual(chips, ["gene: Sox2 copy B ✕"])

    def test_text_search_matches_the_nickname_or_the_gene(self):
        at = self.run_app(self.nickname_run({"GENE1": "Sox2 copy B"}))
        at.tabs[2].text_input[0].set_value("sox2").run()
        self.assertEqual(set(table_state(at).value["Gene"]), {"GENE1"})
        at.tabs[2].text_input[0].set_value("gene2").run()
        self.assertEqual(set(table_state(at).value["Gene"]), {"GENE2"})

    def test_selected_row_and_comparison_use_the_nickname(self):
        at = self.run_app(self.nickname_run({"GENE1": "Sox2 copy B"}))
        self.select(at, 0)
        self.assertTrue(any("from Sox2 copy B" in h for h in headings(at)))
        self.tick(at, 2, [0])
        [b for b in at.tabs[2].button if b.label == "Compare"][0].click().run()
        self.assertTrue(any("Sox2 copy B" in e["label"]
                            for e in at.session_state["_compare_entries"]))
        html = [m.value for m in at.tabs[1].markdown if 'class="lv-cmp"' in m.value][0]
        self.assertIn("Sox2 copy B", html)

    def test_overview_figures_and_inspector_use_the_nickname(self):
        at = self.run_app(self.nickname_run({"GENE1": "Sox2 copy B"}))
        box = [b for b in at.tabs[0].selectbox if b.label == "Gene"][0]
        self.assertEqual(list(box.options), ["Sox2 copy B", "GENE2", "GENE3"])
        self.assertEqual(box.value, "GENE1")                    # the value is the real id
        text = " ".join(m.value for m in at.tabs[0].markdown)
        self.assertIn("Sox2 copy B", text)

    def test_errors_tab_lists_nicknames(self):
        run = self.nickname_run({"GENE1": "Sox2 copy B"})
        (run / "errors.csv").write_text(
            "Gene,ORF ID,Stage,BLAST Hit ID,BLAST Accession,Query Pfam Name,Hit Pfam Name,"
            "Attempted Identifier,Error\nGENE1,orf1,align,,,,,,boom\n")
        at = self.run_app(run)
        self.assertEqual(len(at.exception), 0)
        box = [m for m in at.tabs[3].multiselect if m.label == "Gene"][0]
        self.assertEqual(list(box.options), ["Sox2 copy B"])
        self.assertEqual(list(at.tabs[3].get("dataframe")[0].value.columns[:2]),
                         ["Gene", "Nickname"])

    def test_runs_without_nicknames_have_no_nickname_column(self):
        at = self.run_app()
        self.assertNotIn("Nickname", list(table_state(at).value.columns))

    # --- the plot's blocked-download fallback

    def test_a_download_the_browser_blocked_is_offered_as_a_button(self):
        import hashlib
        import lverage.gui.circos_view as circos_view
        patcher = patch.object(circos_view, "_component", lambda **kw: {
            "pins": [], "file": {"name": "lverage_circos_x.png", "mime": "image/png",
                                 "b64": "iVBORw0KGgo=", "id": "1:a"}})
        patcher.start()
        self.addCleanup(patcher.stop)
        at = self.run_app(FIXTURE)
        self.assertEqual(len(at.exception), 0)
        digest = hashlib.sha1(str(FIXTURE).encode()).hexdigest()[:10]
        labels = [b.proto.label for b in at.tabs[0].get("download_button")]
        self.assertIn("Save lverage\\_circos\\_x\\.png", labels)
        self.assertEqual(at.session_state["circos_" + digest + "_blocked_file"][0],
                         "lverage_circos_x.png")

    # --- reviewer follow-ups

    def chip_labels(self, at, raw=False):
        """Chip texts; unless ``raw``, without the Markdown backslashes."""
        labels = [b.label for b in at.tabs[2].button if b.key and b.key.startswith("lv-chip-")]
        return labels if raw else [x.replace("\\", "") for x in labels]

    def test_chip_labels_are_markdown_escaped(self):
        trick = "![x](https://example.invalid/t.gif) **bold**"
        bundle = make_bundle(self.tempdir(), edit_full=self.inject_full_rows)
        at = self.run_app(bundle)
        self.use_full(at, motif_only=False)
        self.facet_box(at, "species", INJECTION).check().run()
        at.tabs[2].text_input[0].set_value(trick).run()
        labels = self.chip_labels(at, raw=True)
        self.assertEqual(len(labels), 2)
        for label in labels:
            self.assertNotIn("![", label)
            self.assertNotIn("**bold**", label)
            self.assertIn("\\!\\[x\\]", label)

    def test_gene_nickname_chip_is_markdown_escaped(self):
        trick = "![x](https://example.invalid/t.gif) **bold**"
        at = self.run_app(self.nickname_run({"GENE1": trick}))
        self.facet_box(at, "gene", trick).check().run()
        labels = self.chip_labels(at, raw=True)
        self.assertEqual(len(labels), 1)
        self.assertNotIn("![", labels[0])
        self.assertNotIn("**bold**", labels[0])

    def watch_streamlit_warnings(self):
        """Collect Streamlit's own warnings (it only logs the "default value and Session
        State" one) so a test can assert there were none."""
        import logging
        seen = []

        class Collect(logging.Handler):
            def emit(self, record):
                seen.append(record.getMessage())

        handler = Collect(level=logging.WARNING)
        logger = logging.getLogger("streamlit.elements.lib.policies")
        logger.addHandler(handler)
        self.addCleanup(logger.removeHandler, handler)
        return seen

    def streamlit_warnings(self, seen):
        return [m for m in seen if "Session State" in m or "default value" in m]

    def test_clearing_range_and_evalue_chips_gives_no_session_state_warning(self):
        seen = self.watch_streamlit_warnings()
        at = self.run_app()
        self.assertEqual(self.streamlit_warnings(seen), [])
        self.use_full(at, motif_only=False)
        self.assertEqual(self.streamlit_warnings(seen), [])
        slider = [s for s in at.tabs[2].slider if s.label.startswith("Global")][0]
        self.assertEqual(slider.value, (40.0, 91.0))             # first render: the full extent
        slider.set_value((85.0, 91.0)).run()
        at.tabs[2].number_input[0].set_value(1e-9).run()
        for _ in range(2):
            chip = [b for b in at.tabs[2].button if b.key and b.key.startswith("lv-chip-")][0]
            chip.click().run()
        self.assertEqual(self.streamlit_warnings(seen), [])
        self.assertEqual(len(at.exception), 0)
        slider = [s for s in at.tabs[2].slider if s.label.startswith("Global")][0]
        self.assertEqual(slider.value, (40.0, 91.0))
        self.assertEqual(self.chip_labels(at), [])
        evalue = at.tabs[2].number_input[0]
        self.assertGreaterEqual(evalue.value, 1e-9)
        self.assertIn("9 of 9 rows", self.count_text(at))

    def test_range_defaults_survive_switching_between_compact_and_full(self):
        seen = self.watch_streamlit_warnings()
        at = self.run_app()
        self.use_full(at, motif_only=False)
        [s for s in at.tabs[2].slider if s.label.startswith("Global")][0].set_value(
            (85.0, 91.0)).run()
        at.tabs[2].radio[0].set_value(COMPACT).run()
        self.assertEqual(len(at.exception), 0)
        self.assertEqual(list(at.tabs[2].slider), [])
        at.tabs[2].radio[0].set_value(FULL).run()
        self.assertEqual(self.streamlit_warnings(seen), [])
        slider = [s for s in at.tabs[2].slider if s.label.startswith("Global")][0]
        self.assertEqual(slider.value, (40.0, 91.0))

    def test_locked_gene_is_shown_by_nickname(self):
        at = self.run_with_pins(["q:GENE1"], self.nickname_run({"GENE1": "Sox2 copy B"}))
        text = self.all_text(at)
        self.assertIn("Locked: gene Sox2 copy B", text)
        self.assertNotIn("gene GENE1", text)
        labels = [c.label for c in at.tabs[2].checkbox if c.key.startswith("results_circos_")]
        self.assertEqual(len(labels), 1)
        self.assertIn("gene Sox2 copy B", labels[0])
        self.assertNotIn("GENE1", labels[0])

    def test_no_download_uses_a_literal_file_name(self):
        self.assertNotRegex(APP.read_text(), r'file_name="')

    def blocked_file_component(self, ident="1:a", name="lverage_circos_x.png"):
        import lverage.gui.circos_view as circos_view
        calls = []

        def component(**kw):
            calls.append(1)
            return {"pins": [], "file": {"name": name, "mime": "image/png",
                                         "b64": "iVBORw0KGgo=", "id": ident}}
        patcher = patch.object(circos_view, "_component", component)
        patcher.start()
        self.addCleanup(patcher.stop)
        return calls

    def test_a_blocked_download_is_decoded_once_and_dismissed_after_saving(self):
        import hashlib
        import lverage.gui.circos_view as circos_view
        decoded = []
        real = circos_view.decode_component_file
        patcher = patch.object(circos_view, "decode_component_file",
                               lambda v: decoded.append(1) or real(v))
        patcher.start()
        self.addCleanup(patcher.stop)
        self.blocked_file_component()
        at = self.run_app(FIXTURE)
        key = "circos_" + hashlib.sha1(str(FIXTURE).encode()).hexdigest()[:10]
        self.assertEqual(len(decoded), 1)
        at.run()                                             # same payload again: not decoded
        self.assertEqual(len(decoded), 1)
        self.assertIsNotNone(at.session_state[key + "_blocked_file"])
        save = [b for b in at.tabs[0].get("download_button") if b.key == key + "_blocked_save"][0]
        self.assertEqual(save.proto.label, "Save lverage\\_circos\\_x\\.png")
        save.click().run()                                   # saving clears the offer
        self.assertIsNone(at.session_state[key + "_blocked_file"])
        self.assertEqual([b for b in at.tabs[0].get("download_button")
                          if b.key == key + "_blocked_save"], [])
        at.run()                                             # and it does not come back
        self.assertEqual(len(decoded), 1)
        self.assertEqual([b for b in at.tabs[0].get("download_button")
                          if b.key == key + "_blocked_save"], [])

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

    def test_theme_flags_are_passed(self):
        from lverage.gui.__main__ import main
        from lverage.gui.theme import theme_flags
        with patch("importlib.util.find_spec", return_value=object()), \
                patch("lverage.gui.__main__.subprocess.run") as run:
            run.return_value.returncode = 0
            main([str(FIXTURE), "--port", "8600"])
        cmd = run.call_args[0][0]
        flags = theme_flags()
        start = cmd.index(flags[0])
        self.assertEqual(cmd[start:start + len(flags)], flags)
        self.assertLess(start + len(flags), cmd.index("--"))
        self.assertEqual(cmd[cmd.index("--theme.light.primaryColor") + 1], "#2A6470")
        self.assertEqual(cmd[cmd.index("--theme.dark.primaryColor") + 1], "#A0C4C0")
        self.assertEqual(cmd[cmd.index("--server.port") + 1], "8600")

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
