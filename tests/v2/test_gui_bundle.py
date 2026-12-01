import json
import shutil
import tempfile
import unittest
from pathlib import Path

from lverage.cli import ERROR_HEADERS, RESULT_HEADERS
from lverage.gui.bundle import (
    BundleError, filter_rows, find_runs, has_motif, is_run_folder, load_bundle, md_escape, md_text, parse_pfm,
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
        self.assertEqual(len(bundle.results), 6)
        self.assertEqual(len(bundle.errors), 2)
        self.assertEqual([r["Gene"] for r in bundle.results],
                         ["GENE1"] * 4 + ["GENE2"] * 2)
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
                         ["lverage.20261130_1043", "lverage.20261129_0900"])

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
        self.assertIn("lverage.", str(ctx.exception))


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
        self.rows = load_bundle(FIXTURE).results

    def test_has_motif(self):
        self.assertEqual([has_motif(r) for r in self.rows],
                         [True, True, True, False, True, True])

    def test_genes(self):
        self.assertEqual(filter_rows(self.rows, genes={"GENE2"}), [4, 5])
        self.assertEqual(len(filter_rows(self.rows, genes=set())), 6)
        self.assertEqual(len(filter_rows(self.rows, genes=None)), 6)

    def test_column_text(self):
        self.assertEqual(filter_rows(self.rows, column="Ortholog Species", text="DANIO"), [0, 3])
        self.assertEqual(filter_rows(self.rows, column="Gene", text="danio"), [])

    def test_any_column(self):
        self.assertEqual(filter_rows(self.rows, text="homeobox"), [4, 5])

    def test_motif_only_and_combination(self):
        self.assertEqual(filter_rows(self.rows, motif_only=True), [0, 1, 2, 4, 5])
        self.assertEqual(
            filter_rows(self.rows, genes={"GENE1"}, column="Ortholog Species",
                        text="danio", motif_only=True), [0])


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
