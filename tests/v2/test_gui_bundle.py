import json
import os
import shutil
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from lverage.cli import ERROR_HEADERS, FULL_RESULT_HEADERS, RESULT_HEADERS
from lverage.gui.bundle import (
    BundleError, filter_numeric, filter_rows, find_runs, has_motif, is_run_folder, load_bundle,
    md_escape, md_text, numeric_extent, parse_number, parse_pfm, rows_to_csv,
    selected_row_index)

FIXTURE = Path(__file__).parent / "fixtures" / "gui_bundle"
GOOD = '{"A":[1,2],"C":[1,0],"G":[1,0],"T":[1,0]}'


class LoadBundleTests(unittest.TestCase):
    def test_fixture_headers_match_cli(self):
        bundle = load_bundle(FIXTURE)
        self.assertEqual(bundle.result_columns, RESULT_HEADERS)
        self.assertEqual(bundle.error_columns, ERROR_HEADERS)
        self.assertEqual(bundle.warnings, [])

    def test_row_counts_and_order(self):
        bundle = load_bundle(FIXTURE)
        self.assertEqual(len(bundle.results), 5)
        self.assertEqual(len(bundle.full_rows), 9)
        self.assertEqual(len(bundle.errors), 2)
        self.assertEqual([r["Gene"] for r in bundle.results],
                         ["GENE1"] * 3 + ["GENE2"] * 2)
        self.assertEqual(bundle.metadata["completion"], "completed")
        self.assertEqual(bundle.missing, [])

    def test_missing_results(self):
        with tempfile.TemporaryDirectory() as tmp:
            Path(tmp, "metadata.json").write_text("{}")
            bundle = load_bundle(tmp)
        self.assertIn("results.csv", bundle.missing)
        self.assertEqual(bundle.results, [])

    def test_bad_paths(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(BundleError):
                load_bundle(tmp)
            with self.assertRaises(BundleError):
                load_bundle(Path(tmp) / "nope")

    def test_bad_metadata_warns(self):
        with tempfile.TemporaryDirectory() as tmp:
            Path(tmp, "metadata.json").write_text("{not json")
            bundle = load_bundle(tmp)
        self.assertEqual(bundle.metadata, {})
        self.assertEqual(len(bundle.warnings), 1)

    def test_header_mismatch_warns(self):
        with tempfile.TemporaryDirectory() as tmp:
            Path(tmp, "results.csv").write_text("Gene,Other\nG,x\n")
            bundle = load_bundle(tmp)
        self.assertEqual(len(bundle.results), 1)
        self.assertTrue(bundle.warnings)


class FindRunsTests(unittest.TestCase):
    def tmp(self):
        handle = tempfile.TemporaryDirectory()
        self.addCleanup(handle.cleanup)
        return Path(handle.name)

    def test_run_folder_is_not_a_parent(self):
        root = self.tmp() / "run"
        shutil.copytree(FIXTURE, root)
        shutil.copytree(FIXTURE, root / "lverage.20261130_1043")
        self.assertTrue(is_run_folder(root))
        self.assertEqual(find_runs(root), [])

    def test_parent_lists_valid_runs_newest_first(self):
        root = self.tmp()
        shutil.copytree(FIXTURE, root / "lverage.20261129_0900")
        shutil.copytree(FIXTURE, root / "lverage.20261130_1043")
        (root / "lverage.empty").mkdir()
        shutil.copytree(FIXTURE, root / "other_run")
        (root / "lverage.20261201_0000").write_text("not a folder")
        self.assertFalse(is_run_folder(root))
        self.assertEqual([p.name for p in find_runs(root)],
                         ["other_run", "lverage.20261130_1043", "lverage.20261129_0900"])

    def write_run(self, root, name, started_at=None):
        run = root / name
        run.mkdir()
        meta = {} if started_at is None else {"started_at": started_at}
        (run / "metadata.json").write_text(json.dumps(meta))
        return run

    def test_custom_names_are_found(self):
        root = self.tmp()
        self.write_run(root, "HoxA13_test")
        self.write_run(root, "lverage.20261130_1043")
        self.assertEqual({p.name for p in find_runs(root)},
                         {"HoxA13_test", "lverage.20261130_1043"})

    def test_order_follows_started_at_then_name(self):
        root = self.tmp()
        self.write_run(root, "zzz", "2026-11-01T10:00:00+00:00")
        self.write_run(root, "aaa", "2026-12-01T10:00:00+00:00")
        self.write_run(root, "mmm", "2026-11-15T10:00:00+00:00")
        self.assertEqual([p.name for p in find_runs(root)], ["aaa", "mmm", "zzz"])
        root = self.tmp()
        for name in ("b", "c", "a"):
            self.write_run(root, name)
        self.assertEqual([p.name for p in find_runs(root)], ["c", "b", "a"])
        root = self.tmp()
        self.write_run(root, "same-2", "2026-11-01T10:00:00+00:00")
        self.write_run(root, "same-1", "2026-11-01T10:00:00+00:00")
        (root / "same-1" / "results.csv").write_text("x")
        self.write_run(root, "nostart")
        self.assertEqual([p.name for p in find_runs(root)], ["same-2", "same-1", "nostart"])

    @unittest.skipIf(sys.platform == "win32", "symlinks need privileges on Windows")
    def test_symlinked_subfolders_are_skipped(self):
        root = self.tmp()
        real = self.write_run(self.tmp(), "elsewhere")
        self.write_run(root, "kept")
        (root / "linked").symlink_to(real, target_is_directory=True)
        self.assertEqual([p.name for p in find_runs(root)], ["kept"])

    @unittest.skipIf(sys.platform == "win32" or (hasattr(os, "geteuid") and os.geteuid() == 0),
                     "chmod 000 is not enforced here")
    def test_unreadable_subfolder_is_skipped(self):
        root = self.tmp()
        self.write_run(root, "kept")
        locked = self.write_run(root, "locked")
        locked.chmod(0)
        self.addCleanup(locked.chmod, 0o700)
        self.assertEqual([p.name for p in find_runs(root)], ["kept"])
        self.assertFalse(is_run_folder(locked))

    def test_is_run_folder_false_on_oserror(self):
        with patch("pathlib.Path.is_dir", side_effect=PermissionError("denied")):
            self.assertFalse(is_run_folder("/anything"))

    def test_metadata_only_counts_as_run(self):
        root = self.tmp()
        Path(root, "metadata.json").write_text("{}")
        self.assertTrue(is_run_folder(root))

    def test_not_a_folder(self):
        root = self.tmp()
        (root / "file.txt").write_text("x")
        self.assertEqual(find_runs(root / "nope"), [])
        self.assertEqual(find_runs(root / "file.txt"), [])

    def test_empty_parent_error_mentions_runs(self):
        with self.assertRaises(BundleError) as ctx:
            load_bundle(self.tmp())
        self.assertIn("no run folders", str(ctx.exception))


class ParsePfmTests(unittest.TestCase):
    def test_valid_and_blank(self):
        pfm = parse_pfm(GOOD)
        self.assertEqual(pfm.width, 2)
        self.assertEqual(pfm.counts["A"], [1.0, 2.0])
        self.assertIsNone(parse_pfm(""))
        self.assertIsNone(parse_pfm("   "))

    def test_invalid(self):
        bad = [
            "{nope", "[1,2]", '{"A":[1],"C":[1],"G":[1]}',
            '{"A":[1],"C":[1],"G":[1],"T":[1],"N":[1]}',
            '{"A":[1,1],"C":[1],"G":[1],"T":[1]}',
            '{"A":[],"C":[],"G":[],"T":[]}',
            '{"A":["x"],"C":[1],"G":[1],"T":[1]}',
            '{"A":[-1],"C":[1],"G":[1],"T":[1]}',
            '{"A":[NaN],"C":[1],"G":[1],"T":[1]}',
            '{"A":[Infinity],"C":[1],"G":[1],"T":[1]}',
            '{"A":[1,0],"C":[1,0],"G":[1,0],"T":[1,0]}',
            '{"A":[%s],"C":[1],"G":[1],"T":[1]}' % ("9" * 400),
            '{"A":[1e308],"C":[1e308],"G":[0],"T":[0]}',
        ]
        for cell in bad:
            with self.subTest(cell=cell), self.assertRaises(ValueError):
                parse_pfm(cell)


class EscapeTests(unittest.TestCase):
    def test_md_escape(self):
        self.assertEqual(md_escape("plain 123"), "plain 123")
        self.assertEqual(md_escape("![x](u)"), "\\!\\[x\\]\\(u\\)")
        special = "\\`*_{}[]()#+-.!|$:<>~"
        self.assertEqual(md_escape(special), "".join("\\" + c for c in special))
        self.assertEqual(md_escape(None), "None")

    def test_md_text_collapses_whitespace(self):
        result = md_text("Homo\n===\nx")
        self.assertEqual(result, "Homo === x")
        self.assertNotIn("\n", result)
        self.assertEqual(md_text("a\t\r\n b  ![x]"), "a b \\!\\[x\\]")


class FilterTests(unittest.TestCase):
    def setUp(self):
        # results.csv has only motif rows; the full file also has rows without a motif.
        self.rows = load_bundle(FIXTURE).full_rows

    def test_has_motif(self):
        self.assertEqual([has_motif(r) for r in self.rows],
                         [True, True, True, False, False, True, True, False, False])

    def test_genes(self):
        self.assertEqual(filter_rows(self.rows, genes={"GENE2"}), [5, 6])
        self.assertEqual(len(filter_rows(self.rows, genes=set())), 9)
        self.assertEqual(len(filter_rows(self.rows, genes=None)), 9)

    def test_column_text(self):
        self.assertEqual(filter_rows(self.rows, column="Ortholog Species", text="DANIO"), [0, 3])
        self.assertEqual(filter_rows(self.rows, column="Gene", text="danio"), [])

    def test_any_column(self):
        self.assertEqual(filter_rows(self.rows, text="homeobox"), [5, 6])

    def test_motif_only_and_combination(self):
        self.assertEqual(filter_rows(self.rows, motif_only=True), [0, 1, 2, 5, 6])
        self.assertEqual(filter_rows(self.rows, motif_only=True,
                                     motif_column="Motif Matrix ID"), [0, 1, 2, 5, 6])
        self.assertEqual(
            filter_rows(self.rows, genes={"GENE1"}, column="Ortholog Species",
                        text="danio", motif_only=True), [0])


class FullFileTests(unittest.TestCase):
    def copy(self, tmp):
        target = Path(tmp) / "run"
        shutil.copytree(FIXTURE, target)
        return target

    def test_full_file_is_loaded(self):
        bundle = load_bundle(FIXTURE)
        self.assertTrue(bundle.has_full)
        self.assertEqual(bundle.full_columns, FULL_RESULT_HEADERS)
        self.assertEqual(bundle.warnings, [])
        self.assertNotIn("results_full.csv", bundle.missing)

    def test_full_file_is_optional(self):
        with tempfile.TemporaryDirectory() as tmp:
            target = self.copy(tmp)
            (target / "results_full.csv").unlink()
            bundle = load_bundle(target)
        self.assertFalse(bundle.has_full)
        self.assertEqual(bundle.full_rows, [])
        self.assertEqual(bundle.full_columns, [])
        self.assertEqual(bundle.missing, [])
        self.assertEqual(bundle.warnings, [])
        self.assertEqual(len(bundle.results), 5)

    def test_full_file_header_mismatch_warns(self):
        with tempfile.TemporaryDirectory() as tmp:
            target = self.copy(tmp)
            (target / "results_full.csv").write_text("Gene,Other\nG,1\n")
            bundle = load_bundle(target)
        self.assertTrue(bundle.has_full)
        self.assertTrue(any("results_full.csv" in w for w in bundle.warnings))

    def test_full_file_alone_does_not_make_a_run_folder(self):
        with tempfile.TemporaryDirectory() as tmp:
            (Path(tmp) / "results_full.csv").write_text("Gene\n")
            self.assertFalse(is_run_folder(tmp))


class NumericFilterTests(unittest.TestCase):
    def setUp(self):
        self.rows = [{"v": "1.0"}, {"v": "5"}, {"v": ""}, {"v": "abc"}, {"v": "9.5"}]
        self.all = list(range(5))
        self.extents = {"v": numeric_extent(self.rows, "v")}

    def test_parse_number(self):
        self.assertEqual(parse_number(" 2.5 "), 2.5)
        for bad in ("", "abc", "nan", "inf", None):
            self.assertIsNone(parse_number(bad))

    def test_extent(self):
        self.assertEqual(self.extents["v"], (1.0, 9.5))
        self.assertIsNone(numeric_extent([{"v": ""}], "v"))

    def test_full_extent_keeps_blank_rows(self):
        self.assertEqual(filter_numeric(self.rows, self.all, {"v": (1.0, 9.5)}, self.extents),
                         self.all)

    def test_narrowed_range_excludes_blank_rows(self):
        self.assertEqual(filter_numeric(self.rows, self.all, {"v": (2.0, 9.5)}, self.extents),
                         [1, 4])
        self.assertEqual(filter_numeric(self.rows, self.all, {"v": (1.0, 5.0)}, self.extents),
                         [0, 1])

    def test_max_value(self):
        kwargs = dict(max_column="v", max_extent=9.5)
        self.assertEqual(filter_numeric(self.rows, self.all, max_value=5, **kwargs), [0, 1])
        self.assertEqual(filter_numeric(self.rows, self.all, max_value=9.5, **kwargs), self.all)
        self.assertEqual(filter_numeric(self.rows, self.all, max_value=100, **kwargs), self.all)

    def test_respects_incoming_indices(self):
        self.assertEqual(filter_numeric(self.rows, [1, 4], {"v": (2.0, 6.0)}, self.extents),
                         [1])

    def test_rows_to_csv(self):
        rows = [{"a": "x,y", "b": 'q"r'}, {"a": "2", "b": "3"}]
        self.assertEqual(rows_to_csv(rows, [1, 0], ["a", "b", "c"]),
                         'a,b,c\n2,3,\n"x,y","q""r",\n')


class SelectionTests(unittest.TestCase):
    def test_mapping(self):
        self.assertIsNone(selected_row_index([], [3, 5]))
        self.assertEqual(selected_row_index([1], [3, 5]), 5)
        self.assertIsNone(selected_row_index([9], [3, 5]))

    def test_cell_only(self):
        self.assertEqual(selected_row_index([], [3, 5], [(1, "Gene")]), 5)

    def test_rows_win_over_cells(self):
        self.assertEqual(selected_row_index([0], [3, 5], [(1, "Gene")]), 3)

    def test_empty(self):
        self.assertIsNone(selected_row_index([], [3, 5], []))
        self.assertIsNone(selected_row_index([], [], [(0, "Gene")]))

    def test_cell_out_of_range(self):
        self.assertIsNone(selected_row_index([], [3, 5], [(7, "Gene")]))
        self.assertIsNone(selected_row_index([], [3, 5], [(-1, "Gene")]))


if __name__ == "__main__":
    unittest.main()
