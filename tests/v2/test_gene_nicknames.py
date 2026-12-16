"""Tests for gene nicknames: the file, the CLI option, the run folder and the viewer data."""

import io
import json
import os
import shutil
import tempfile
import unittest
from contextlib import redirect_stderr
from pathlib import Path
from unittest.mock import patch

from lverage.cli import InputValidationError, _read_gene_nicknames, main
from lverage.gene_nicknames import (
    GeneNicknameError, MAX_NICKNAME_LENGTH, NICKNAMES_FILE, clean_nicknames, display_name,
    nicknames_csv_text, parse_gene_nicknames, write_gene_nicknames)
from lverage.gui.bundle import (
    load_bundle, rows_to_csv, rows_to_csv_bytes, with_nickname_column)
from lverage.gui.circos import circos_data, family_of, short_name
from lverage.gui.overview import infer_species

try:
    from . import test_cli as base
except ImportError:
    import test_cli as base  # discovered with tests/v2 as the top-level directory (CI)

FIXTURE = Path(__file__).parent / "fixtures" / "gui_bundle"
GENES = ["alpha", "beta", "human_Sox2"]


class TempCase(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)

    def write(self, text, name="nicknames.csv"):
        path = self.root / name
        path.write_text(text, encoding="utf-8")
        return path


class ParseTests(TempCase):
    def test_csv_with_header(self):
        path = self.write("gene,nickname\nalpha,First\nbeta,Second one\n")
        self.assertEqual(parse_gene_nicknames(path, GENES),
                         {"alpha": "First", "beta": "Second one"})

    def test_csv_without_header_and_with_blank_lines(self):
        path = self.write("\nalpha, First \n\nbeta,Second\n\n")
        self.assertEqual(parse_gene_nicknames(path, GENES),
                         {"alpha": "First", "beta": "Second"})

    def test_tsv_with_and_without_header(self):
        self.assertEqual(parse_gene_nicknames(self.write("gene\tnickname\nalpha\tA, B\n"), GENES),
                         {"alpha": "A, B"})                   # a comma stays in the nickname
        self.assertEqual(parse_gene_nicknames(self.write("alpha\tOne\nbeta\tTwo\n"), GENES),
                         {"alpha": "One", "beta": "Two"})

    def test_quoted_comma_utf8_and_bom(self):
        path = self.root / "n.csv"
        path.write_bytes('﻿alpha,"Sox2, copy B é"\r\n'.encode("utf-8"))
        self.assertEqual(parse_gene_nicknames(path, GENES), {"alpha": "Sox2, copy B é"})

    def test_a_gene_called_gene_is_not_a_header(self):
        path = self.write("gene,Mine\n")
        self.assertEqual(parse_gene_nicknames(path, ["gene"]), {"gene": "Mine"})

    def test_unknown_gene_names_the_line(self):
        path = self.write("gene,nickname\nalpha,A\nzeta,Z\n")
        with self.assertRaisesRegex(GeneNicknameError, r"line 3.*'zeta'.*not one of the input"):
            parse_gene_nicknames(path, GENES)

    def test_duplicate_nickname_ignoring_case(self):
        path = self.write("alpha,Same\nbeta,sAME\n")
        with self.assertRaisesRegex(GeneNicknameError, r"line 2.*unique, ignoring case"):
            parse_gene_nicknames(path, GENES)

    def test_duplicate_gene_row(self):
        path = self.write("alpha,A\nalpha,B\n")
        with self.assertRaisesRegex(GeneNicknameError, r"line 2.*more than once"):
            parse_gene_nicknames(path, GENES)

    def test_empty_values(self):
        with self.assertRaisesRegex(GeneNicknameError, r"line 1.*nickname.*empty"):
            parse_gene_nicknames(self.write("alpha,   \n"), GENES)
        with self.assertRaisesRegex(GeneNicknameError, r"line 1.*gene name is empty"):
            parse_gene_nicknames(self.write(",A\n"), GENES)

    def test_too_long(self):
        ok = "x" * MAX_NICKNAME_LENGTH
        self.assertEqual(parse_gene_nicknames(self.write(f"alpha,{ok}\n"), GENES)["alpha"], ok)
        with self.assertRaisesRegex(GeneNicknameError, r"line 1.*61 characters.*limit is 60"):
            parse_gene_nicknames(self.write(f"alpha,{ok}x\n"), GENES)

    def test_wrong_column_count_and_control_characters(self):
        with self.assertRaisesRegex(GeneNicknameError, r"line 2.*2 columns.*found 3"):
            parse_gene_nicknames(self.write("alpha,A\nbeta,B,C\n"), GENES)
        with self.assertRaisesRegex(GeneNicknameError, r"line 1.*2 columns.*found 1"):
            parse_gene_nicknames(self.write("alpha\n"), GENES)
        with self.assertRaisesRegex(GeneNicknameError, "control characters"):
            parse_gene_nicknames(self.write('alpha,"A\x07B"\n'), GENES)

    def test_missing_file(self):
        with self.assertRaisesRegex(GeneNicknameError, "cannot read gene nicknames file"):
            parse_gene_nicknames(self.root / "nope.csv", GENES)

    def test_tilde_is_expanded(self):
        self.write("alpha,A\n", "home_nick.csv")
        with patch.dict(os.environ, {"HOME": str(self.root), "USERPROFILE": str(self.root)}):
            self.assertEqual(parse_gene_nicknames("~/home_nick.csv", GENES), {"alpha": "A"})


class RoundTripAndHelperTests(TempCase):
    def test_normalised_copy_round_trips(self):
        nicknames = {"alpha": "Sox2, copy B", "beta": "é"}
        path = write_gene_nicknames(self.root, nicknames)
        self.assertEqual(path.name, NICKNAMES_FILE)
        self.assertTrue(path.read_text(encoding="utf-8").startswith("gene,nickname\n"))
        self.assertEqual(parse_gene_nicknames(path, GENES), nicknames)
        self.assertEqual(sorted(p.name for p in self.root.iterdir()), [NICKNAMES_FILE])
        self.assertEqual(nicknames_csv_text({}), "gene,nickname\n")

    def test_display_name(self):
        self.assertEqual(display_name("alpha", {"alpha": "A"}), "A")
        self.assertEqual(display_name("beta", {"alpha": "A"}), "beta")
        self.assertEqual(display_name("beta", {}), "beta")
        self.assertEqual(display_name("beta", None), "beta")

    def test_clean_nicknames_ignores_bad_entries(self):
        self.assertEqual(clean_nicknames({"a": " A ", "b": "", "c": 3, 4: "x", "": "y"}),
                         {"a": "A"})
        for bad in (None, [], "x", 3):
            self.assertEqual(clean_nicknames(bad), {})


class BundleTests(TempCase):
    def copy_run(self, nicknames=None, rename=None):
        run = self.root / f"run{len(list(self.root.iterdir()))}"
        shutil.copytree(FIXTURE, run)
        if nicknames is not None:
            meta = json.loads((run / "metadata.json").read_text())
            meta["gene_nicknames"] = nicknames
            (run / "metadata.json").write_text(json.dumps(meta))
        for old, new in (rename or {}).items():
            for name in ("results.csv", "results_full.csv"):
                path = run / name
                path.write_text(path.read_text().replace(old, new))
        return run

    def test_bundle_exposes_nicknames_and_older_runs_have_none(self):
        self.assertEqual(load_bundle(FIXTURE).gene_nicknames, {})
        run = self.copy_run({"GENE1": "Sox2 copy B", "GENE2": ""})
        self.assertEqual(load_bundle(run).gene_nicknames, {"GENE1": "Sox2 copy B"})
        run = self.copy_run("not a mapping")
        self.assertEqual(load_bundle(run).gene_nicknames, {})

    def test_species_inference_uses_the_real_gene_not_the_nickname(self):
        run = self.copy_run({"human_Sox2": "mouse_Pax6 copy"}, rename={"GENE1": "human_Sox2"})
        bundle = load_bundle(run)
        self.assertEqual(infer_species("human_Sox2"), "human")
        self.assertEqual(infer_species("mouse_Pax6 copy"), "mouse")
        data = circos_data(bundle)
        query = [q for q in data["queries"] if q["id"] == "human_Sox2"][0]
        self.assertEqual(query["org"], "human")                      # not "mouse"
        self.assertEqual(query["family"], family_of("human_Sox2"))   # SOX2
        self.assertEqual(query["short"], "mouse_Pax6 copy")          # drawn with the nickname
        self.assertEqual(query["label"], "human mouse_Pax6 copy")
        self.assertEqual(short_name("mouse_Pax6"), "Pax6")

    def test_circos_data_without_nicknames_is_unchanged(self):
        run = self.copy_run(rename={"GENE1": "human_Sox2"})
        query = [q for q in circos_data(load_bundle(run))["queries"]
                 if q["id"] == "human_Sox2"][0]
        self.assertEqual((query["short"], query["label"]),
                         ("human_Sox2", "human human_Sox2"))

    def test_circos_concordance_names_the_human_gene_by_nickname(self):
        run = self.copy_run({"Sox2": "Sox2 copy B"},
                            rename={"GENE1": "Sox2", "GENE2": "mouse_Sox2"})
        data = circos_data(load_bundle(run))
        self.assertEqual(data["vsHuman"]["mouse_Sox2"]["human"], "Sox2 copy B")

    def test_download_columns_with_and_without_nicknames(self):
        bundle = load_bundle(FIXTURE)
        rows, columns = bundle.results, bundle.result_columns
        same_rows, same_columns = with_nickname_column(rows, columns, {})
        self.assertIs(same_rows, rows)
        self.assertEqual(same_columns, list(columns))
        rows2, columns2 = with_nickname_column(rows, columns, {"GENE1": "Nick 1"})
        self.assertEqual(columns2[:3], ["Gene", "Nickname", columns[1]])
        self.assertEqual([r["Gene"] for r in rows2], [r["Gene"] for r in rows])  # real ids kept
        self.assertEqual(rows2[0]["Nickname"], "Nick 1")
        self.assertEqual(rows2[-1]["Nickname"], "")
        self.assertNotIn("Nickname", rows[0])                                    # input untouched
        text = rows_to_csv(rows2, [0], columns2)
        self.assertTrue(text.startswith("Gene,Nickname,"))
        text = rows_to_csv(rows, [0], columns)
        self.assertNotIn("Nickname", text)
        data = rows_to_csv_bytes(rows2, [0], columns2)
        self.assertTrue(data.startswith(b"\xef\xbb\xbfGene,Nickname,"))
        self.assertIn(b"\r\n", data)
        self.assertNotIn(b"\n", data.replace(b"\r\n", b""))


class CliTests(unittest.TestCase):
    """The --gene-nicknames option, with the pipeline tools mocked as in test_cli."""

    setUp = base.LverageCliTests.setUp
    tearDown = base.LverageCliTests.tearDown
    write_fasta = base.LverageCliTests.write_fasta
    arguments = base.LverageCliTests.arguments
    make_pipeline = base.LverageCliTests.make_pipeline
    run_cli = base.LverageCliTests.run_cli
    read_header = base.LverageCliTests.read_header

    def nick_file(self, text, name="nick.csv"):
        path = self.root / name
        path.write_text(text, encoding="utf-8")
        return str(path)

    def test_a_good_file_is_recorded_in_metadata_and_copied_to_the_run(self):
        self.write_fasta("alpha.fa")
        self.write_fasta("beta.fa")
        path = self.nick_file("gene\tnickname\nalpha\tSox2 copy B\n")      # TSV with header
        code, _ = self.run_cli(self.make_pipeline(), *self.arguments(
            "bundle", "--gene-nicknames", path))
        self.assertEqual(code, 0)
        run = self.root / "bundle"
        metadata = json.loads((run / "metadata.json").read_text())
        self.assertEqual(metadata["gene_nicknames"], {"alpha": "Sox2 copy B"})
        self.assertEqual(metadata["schema_version"], base.METADATA_SCHEMA_VERSION)
        self.assertEqual((run / "gene_nicknames.csv").read_text(encoding="utf-8"),
                         "gene,nickname\nalpha,Sox2 copy B\n")             # normalised to CSV
        self.assertEqual(self.read_header(run), base.RESULT_HEADERS)       # results unchanged
        self.assertEqual(self.read_header(run, "results_full.csv"), base.FULL_RESULT_HEADERS)
        self.assertEqual(load_bundle(run).gene_nicknames, {"alpha": "Sox2 copy B"})

    def test_a_run_without_the_option_has_no_nickname_key_or_file(self):
        self.write_fasta("alpha.fa")
        code, _ = self.run_cli(self.make_pipeline(), *self.arguments())
        self.assertEqual(code, 0)
        run = self.root / "bundle"
        self.assertNotIn("gene_nicknames", json.loads((run / "metadata.json").read_text()))
        self.assertFalse((run / "gene_nicknames.csv").exists())

    def test_a_bad_file_is_rejected_before_any_pipeline_work(self):
        self.write_fasta("alpha.fa")
        path = self.nick_file("alpha,Fine\nzeta,Unknown\n")
        stderr = io.StringIO()
        with patch("lverage.cli._build_pipeline") as build, \
                patch("lverage.cli._prepare_blast_databases") as prepare:
            with redirect_stderr(stderr):
                code = main(self.arguments("bundle", "--gene-nicknames", path))
        self.assertEqual(code, 2)
        self.assertIn("line 2", stderr.getvalue())
        self.assertIn("'zeta'", stderr.getvalue())
        build.assert_not_called()
        prepare.assert_not_called()
        self.assertFalse((self.root / "bundle").exists())

    def test_read_gene_nicknames_raises_input_validation_error(self):
        from types import SimpleNamespace
        self.write_fasta("alpha.fa")
        path = self.nick_file("alpha,A\nalpha,B\n")
        with self.assertRaisesRegex(InputValidationError, "more than once"):
            _read_gene_nicknames(SimpleNamespace(gene_nicknames=path), [{"gene": "alpha"}])
        self.assertEqual(_read_gene_nicknames(SimpleNamespace(gene_nicknames=None), []), {})

    def test_tilde_path_is_expanded(self):
        self.write_fasta("alpha.fa")
        self.nick_file("alpha,A\n", "tilde_nick.csv")
        with patch.dict(os.environ, {"HOME": str(self.root), "USERPROFILE": str(self.root)}):
            code, _ = self.run_cli(self.make_pipeline(), *self.arguments(
                "bundle", "--gene-nicknames", "~/tilde_nick.csv"))
        self.assertEqual(code, 0)
        metadata = json.loads((self.root / "bundle" / "metadata.json").read_text())
        self.assertEqual(metadata["gene_nicknames"], {"alpha": "A"})

    def test_help_mentions_the_option(self):
        from lverage.cli import build_parser
        self.assertIn("--gene-nicknames", build_parser().format_help())


class NicknameLooksLikeAnotherGeneTests(TempCase):
    def test_a_nickname_equal_to_another_gene_is_rejected_with_its_line(self):
        for nick in ("beta", "BETA", "Beta"):
            with self.subTest(nick=nick):
                path = self.write(f"gene,nickname\nalpha,{nick}\n")
                with self.assertRaises(GeneNicknameError) as ctx:
                    parse_gene_nicknames(path, GENES)
                self.assertIn("line 2", str(ctx.exception))
                self.assertIn("another input gene", str(ctx.exception))

    def test_a_nickname_equal_to_its_own_gene_is_allowed(self):
        path = self.write("alpha,ALPHA\nbeta,beta\n")
        self.assertEqual(parse_gene_nicknames(path, GENES), {"alpha": "ALPHA", "beta": "beta"})


if __name__ == "__main__":
    unittest.main()
