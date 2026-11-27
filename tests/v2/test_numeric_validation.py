"""Issue #16: invalid numeric values are rejected in every layer.

Every invalid numeric parameter, including a value of the wrong type (bool,
string, None, float for an integer), raises ValueError whose message names the
parameter and the rejected value. Malformed numbers in tool output skip that
record with a logged warning instead.
"""

import contextlib
import io
import math
import sqlite3
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from lverage import _validation
from lverage.alignment import BiopythonGlobalAlignment
from lverage.blast import LocalBlastSearcher, _parse_blast_hits
from lverage.cli import build_parser
from lverage.domain_scanner import DomainRecord, DomainScannerTemplate
from lverage.jaspar import Jaspar2026MotifDB
from lverage.motif_database import MotifDBTemplate, MotifSearchRequest
from lverage.orf_searcher import OrffinderOrfSearcher, OrfSearcherTemplate
from lverage.ortholog_searcher import OrthologSearcherTemplate
from lverage.pfam import OnlinePfamScanner, _parse_local_results, _parse_online_results
from lverage.pipeline import Lverage


NAN = float("nan")
INF = float("inf")


def real_cases(valid, invalid_values):
    """Shared NaN/inf/bool/wrong-type cases plus parameter-specific values."""
    return {
        "valid": valid,
        "invalid": [NAN, INF, -INF, np.float64("nan"), *invalid_values,
                    True, False, "1", None, [1], complex(1, 0)],
    }


def integer_cases(valid, invalid_values):
    return {
        "valid": valid,
        "invalid": [*invalid_values, True, False, 1.0, 2.5, NAN, INF, -INF, "1", None],
    }


class StubMotifDB(MotifDBTemplate):
    name = "stub"

    def search(self, request):
        return []

    def check_species_validity(self, species_tax_id):
        return True


class StubOrfs(OrfSearcherTemplate):
    def get_orfs(self, sequence):
        return [sequence]


class StubDomains(DomainScannerTemplate):
    def get_domains(self, sequence):
        return []


class StubOrthologs(OrthologSearcherTemplate):
    def get_orthologs(self, sequence):
        return []


class ParameterMatrixMixin:
    """Run the shared invalid-value matrix against a constructor."""

    def check_parameter(self, build, name, cases):
        for value in cases["valid"]:
            with self.subTest(parameter=name, valid=value):
                build(value)
        for value in cases["invalid"]:
            with self.subTest(parameter=name, invalid=value):
                with self.assertRaises(ValueError) as raised:
                    build(value)
                self.assertIn(name, str(raised.exception))
                self.assertIn(repr(value), str(raised.exception))


class ValidationHelperTests(unittest.TestCase):

    def test_require_real_accepts_numpy_and_returns_float(self):
        value = _validation.require_real(np.float32(0.5), "ratio", minimum=0, maximum=1)
        self.assertIs(type(value), float)
        self.assertEqual(value, 0.5)
        self.assertEqual(_validation.require_real(np.int64(3), "count"), 3.0)

    def test_require_real_messages_name_parameter_and_value(self):
        with self.assertRaisesRegex(ValueError, r"^ratio must be a finite number, got nan$"):
            _validation.require_real(NAN, "ratio")
        with self.assertRaisesRegex(ValueError, r"^ratio must be a finite number <= 1, got 1.5$"):
            _validation.require_real(1.5, "ratio", maximum=1)
        with self.assertRaisesRegex(ValueError, r"^ratio must be a finite number, got True$"):
            _validation.require_real(True, "ratio")
        with self.assertRaisesRegex(ValueError, r"^n must be a positive integer, got 0$"):
            _validation.require_integer(0, "n", minimum=1)
        with self.assertRaisesRegex(ValueError, r"^n must be an integer >= 0 and <= 5, got 6$"):
            _validation.require_integer(6, "n", minimum=0, maximum=5)

    def test_exclusive_and_inclusive_bounds(self):
        self.assertEqual(_validation.require_real(0, "x", minimum=0), 0.0)
        with self.assertRaises(ValueError):
            _validation.require_real(0, "x", minimum=0, min_inclusive=False)
        with self.assertRaises(ValueError):
            _validation.require_real(1, "x", maximum=1, max_inclusive=False)

    def test_require_integer_accepts_numpy_and_rejects_floats(self):
        value = _validation.require_integer(np.int16(4), "count", minimum=1)
        self.assertIs(type(value), int)
        for bad in (4.0, np.float64(4.0), True, NAN, "4", None):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                _validation.require_integer(bad, "count")

    def test_is_finite_real(self):
        self.assertTrue(_validation.is_finite_real(0.0, minimum=0, maximum=1))
        for bad in (NAN, INF, -INF, True, None, "0.1", -0.1, 1.1):
            with self.subTest(bad=bad):
                self.assertFalse(_validation.is_finite_real(bad, minimum=0, maximum=1))


class ConstructorValidationTests(ParameterMatrixMixin, unittest.TestCase):

    def setUp(self):
        which = patch("lverage.blast.shutil.which", side_effect=lambda path: f"/resolved/{path}")
        run = patch("lverage.blast.subprocess.run",
                    return_value=SimpleNamespace(stdout="database information"))
        which.start()
        run.start()
        self.addCleanup(which.stop)
        self.addCleanup(run.stop)

    def test_blast_evalue_threshold(self):
        self.check_parameter(
            lambda value: LocalBlastSearcher("db", {"Homo sapiens": 9606}, evalue_threshold=value),
            "evalue_threshold",
            real_cases([1e-300, 1e-6, 1, 10, np.float64(1e-5)], [0, 0.0, -1e-6, -1]),
        )

    def test_blast_evalue_threshold_is_stored_as_float(self):
        searcher = LocalBlastSearcher("db", {"Homo sapiens": 9606},
                                      evalue_threshold=np.float64(1e-5))
        self.assertIs(type(searcher.evalue_threshold), float)

    def test_blast_top_n(self):
        self.check_parameter(
            lambda value: LocalBlastSearcher("db", {"Homo sapiens": 9606}, top_n=value),
            "top_n", integer_cases([1, 500, np.int64(5)], [0, -1]),
        )

    def test_blast_max_target_seqs(self):
        self.check_parameter(
            lambda value: LocalBlastSearcher("db", {"Homo sapiens": 9606}, max_target_seqs=value),
            "max_target_seqs",
            # None is the valid default ("use the default depth").
            {"valid": [None, 1, 500, np.int64(5)],
             "invalid": [v for v in integer_cases([], [0, -1])["invalid"] if v is not None]},
        )

    def test_blast_species_tax_ids(self):
        self.check_parameter(
            lambda value: LocalBlastSearcher("db", {"Homo sapiens": value}),
            "species_map", integer_cases([1, 9606, np.int32(9606)], [0, -9606]),
        )

    def test_pipeline_identity_threshold(self):
        def build(value):
            return Lverage([StubMotifDB()], StubOrfs(), StubDomains(), StubOrthologs(),
                           dbd_identity_thresh=value)

        self.check_parameter(
            build, "dbd_identity_thresh",
            real_cases([0, 0.0, 0.5, 1, 1.0, np.float32(0.7)], [-1e-9, -0.1, 1.000001, 2]),
        )
        self.assertIs(type(build(np.float64(0.7)).dbd_identity_thresh), float)

    def test_online_pfam_try_count(self):
        self.check_parameter(
            lambda value: OnlinePfamScanner("user@example.org", try_count=value),
            "try_count", integer_cases([1, 100, np.int64(3)], [0, -5]),
        )

    def test_online_pfam_time_interval(self):
        self.check_parameter(
            lambda value: OnlinePfamScanner("user@example.org", time_interval=value),
            "time_interval", real_cases([0, 0.0, 0.5, 5, np.float64(2)], [-0.001, -5]),
        )

    def test_online_pfam_request_timeout_seconds(self):
        self.check_parameter(
            lambda value: OnlinePfamScanner("user@example.org", request_timeout_seconds=value),
            "request_timeout_seconds", real_cases([0.001, 30, np.int64(10)], [0, 0.0, -1]),
        )

    def test_jaspar_n_hits(self):
        self.check_parameter(
            lambda value: Jaspar2026MotifDB(n_hits=value),
            "n_hits", integer_cases([1, 10, np.int64(2)], [0, -1]),
        )

    def test_jaspar_escore_threshold(self):
        self.check_parameter(
            lambda value: Jaspar2026MotifDB(escore_threshold=value),
            "escore_threshold", real_cases([1e-300, 1e-6, 1, np.float64(1e-3)], [0, -1e-6]),
        )

    def test_alignment_scores(self):
        for name, valid in (("match_score", [2, 0, -1.5, np.float64(1)]),
                            ("mismatch_score", [-1, 0, 3]),
                            ("open_gap_score", [-2, 0]),
                            ("extend_gap_score", [-0.5, 0])):
            self.check_parameter(
                lambda value, name=name: BiopythonGlobalAlignment(**{name: value}),
                name, real_cases(valid, []),
            )

    def test_orf_minimum_length(self):
        self.check_parameter(
            lambda value: OrffinderOrfSearcher(minimum_length=value),
            "minimum_length", integer_cases([1, 75, np.int64(90)], [0, -75]),
        )


class BlastHitMetricTests(unittest.TestCase):
    """Malformed BLAST metrics skip that hit with a warning, like other malformed hits."""

    lookup = {"homo sapiens": ("Homo sapiens", 9606)}

    def parse(self, *alignments, query_length=100):
        with patch("lverage.blast.NCBIXML.parse",
                   return_value=iter([SimpleNamespace(alignments=list(alignments))])):
            with self.assertLogs("lverage.blast", level="WARNING") as logs:
                hits = _parse_blast_hits("<xml>", query_length, self.lookup, [])
        return hits, "\n".join(logs.output)

    @staticmethod
    def alignment(accession="NP_1", **hsp_fields):
        hsp = {"expect": 1e-20, "identities": 80, "align_length": 100,
               "query_start": 1, "query_end": 100, **hsp_fields}
        return SimpleNamespace(accession=accession, hit_id=f"ref|{accession}|",
                               hit_def="Homeobox protein [Homo sapiens]",
                               hsps=[SimpleNamespace(**hsp)])

    def test_invalid_evalues_skip_only_that_hit(self):
        for bad in (NAN, INF, -INF, -1e-5, None, "1e-5"):
            with self.subTest(evalue=bad):
                hits, log = self.parse(self.alignment("NP_bad", expect=bad), self.alignment("NP_ok"))
                self.assertEqual([hit["accession"] for hit in hits], ["NP_ok"])
                self.assertIn("E-value", log)

    def test_nan_in_any_hsp_skips_the_hit(self):
        alignment = self.alignment("NP_bad")
        alignment.hsps.insert(0, SimpleNamespace(expect=NAN, identities=1, align_length=1,
                                                 query_start=1, query_end=1))
        hits, _ = self.parse(alignment, self.alignment("NP_ok"))
        self.assertEqual([hit["accession"] for hit in hits], ["NP_ok"])

    def test_identity_and_coverage_outside_unit_interval_skip_the_hit(self):
        cases = {
            "identity>1": {"identities": 101},
            "coverage>1": {"query_end": 150},
            "coverage<=0": {"query_start": 10, "query_end": 5},
            "identity nan": {"identities": NAN},
        }
        for label, fields in cases.items():
            with self.subTest(label):
                hits, log = self.parse(self.alignment("NP_bad", **fields), self.alignment("NP_ok"))
                self.assertEqual([hit["accession"] for hit in hits], ["NP_ok"])
                self.assertIn("malformed BLAST hit", log)

    def test_zero_evalue_and_full_identity_are_valid_boundaries(self):
        with patch("lverage.blast.NCBIXML.parse", return_value=iter([SimpleNamespace(
                alignments=[self.alignment(expect=0.0, identities=100)])])):
            hits = _parse_blast_hits("<xml>", 100, self.lookup, [])
        self.assertEqual(hits[0]["evalue"], 0.0)
        self.assertEqual(hits[0]["identity"], 1.0)
        self.assertEqual(hits[0]["query_coverage"], 1.0)


class PfamCoordinateTests(unittest.TestCase):
    """Malformed Pfam coordinates skip that domain with a warning."""

    @staticmethod
    def result(start, end):
        return {"name": "Homeobox", "acc": "PF00046.33", "env": {"from": start, "to": end}}

    def test_valid_coordinates(self):
        domains = _parse_online_results([
            self.result("1", "60"), self.result(5, 9), self.result(2.0, 3.0),
            self.result(np.int64(4), np.int64(8)),
        ])
        self.assertEqual([(d.start, d.end) for d in domains], [(0, 60), (4, 9), (1, 3), (3, 8)])

    def test_invalid_online_coordinates_are_skipped(self):
        bad = [
            (True, 5), (1, False), (1.5, 5), (1, 5.5), (NAN, 5), (1, INF), (-INF, 5),
            ("1.5", "5"), ("nan", "5"), ("inf", "5"), ("-1", "5"), ("", "5"), (None, 5),
            (0, 5), (5, 4), (5, 4.0),
        ]
        for start, end in bad:
            with self.subTest(start=start, end=end):
                with self.assertLogs("lverage.pfam", level="WARNING"):
                    domains = _parse_online_results([self.result(start, end), self.result(1, 2)])
                self.assertEqual([(d.start, d.end) for d in domains], [(0, 2)])

    def test_invalid_local_coordinates_are_skipped_with_reason(self):
        output = "\n".join([
            "query 1 10 1 nan PF00046.33 Homeobox",
            "query 1 10 1.5 9 PF00046.33 Homeobox",
            "query 1 10 2 9 PF00046.33 Homeobox",
        ])
        with self.assertLogs("lverage.pfam", level="WARNING") as logs:
            domains = _parse_local_results(output)
        self.assertEqual([(d.start, d.end) for d in domains], [(1, 9)])
        self.assertTrue(any("must be an integer" in line for line in logs.output))


class JasparInferenceValueTests(unittest.TestCase):

    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        root = Path(self.temporary.name)
        self.database = root / "JASPAR2026.sqlite"
        with sqlite3.connect(self.database) as connection:
            connection.executescript("""
                CREATE TABLE MATRIX (ID INTEGER, BASE_ID TEXT, VERSION INTEGER, COLLECTION TEXT, NAME TEXT);
                CREATE TABLE MATRIX_SPECIES (ID INTEGER, TAX_ID TEXT);
                CREATE TABLE MATRIX_ANNOTATION (ID INTEGER, TAG TEXT, VAL TEXT);
                CREATE TABLE MATRIX_DATA (ID INTEGER, ROW TEXT, COL INTEGER, VAL REAL);
                INSERT INTO MATRIX VALUES (1, 'MA0001', 1, 'CORE', 'Good');
                INSERT INTO MATRIX VALUES (2, 'MA0002', 1, 'CORE', 'Negative count');
                INSERT INTO MATRIX_SPECIES VALUES (1, '9606');
                INSERT INTO MATRIX_SPECIES VALUES (2, '9606');
                INSERT INTO MATRIX_ANNOTATION VALUES (1, 'class', 'Homeobox');
                INSERT INTO MATRIX_ANNOTATION VALUES (2, 'class', 'Homeobox');
            """)
            for internal_id, value in ((1, 3.0), (2, -1.0)):
                connection.executemany("INSERT INTO MATRIX_DATA VALUES (?, ?, 0, ?)",
                                       [(internal_id, base, value) for base in "ACGT"])
        self.adapter = Jaspar2026MotifDB(data_dir=root, sqlite_db=self.database)
        self.adapter._validated = True

    def search(self, predictions):
        request = MotifSearchRequest("QUERY", DomainRecord("H", "PF00046", 0, 4),
                                     "ORTHOLOG", DomainRecord("H", "PF00046", 0, 4), 9606)
        with patch("lverage.jaspar.load_cisbp_models", return_value={None: {}}), \
                patch("lverage.jaspar.load_jaspar_data", return_value={}), \
                patch("lverage.jaspar.infer_sequence", return_value=predictions):
            return self.adapter.search(request)

    @staticmethod
    def prediction(matrix_id="MA0001.1", evalue=1e-10, dbd_identity=0.8):
        return {"matrix_id": matrix_id, "tf_name": "TF", "evalue": evalue,
                "query_region": "1-4", "tf_region": "1-4", "dbd_identity": dbd_identity}

    def test_non_finite_evalue_is_skipped_not_accepted(self):
        for bad in (NAN, INF, -INF, -1e-10, None, True):
            with self.subTest(evalue=bad):
                with self.assertLogs("lverage.jaspar", level="WARNING") as logs:
                    records = self.search([self.prediction(evalue=bad)])
                self.assertEqual(records, [])
                self.assertIn("E-value", logs.output[0])

    def test_invalid_dbd_identity_is_skipped(self):
        for bad in (NAN, INF, -0.01, 1.01, 87.5, None):
            with self.subTest(dbd_identity=bad):
                with self.assertLogs("lverage.jaspar", level="WARNING"):
                    self.assertEqual(self.search([self.prediction(dbd_identity=bad)]), [])

    def test_boundary_values_are_accepted(self):
        records = self.search([self.prediction(evalue=0.0, dbd_identity=0.0),
                               self.prediction(evalue=1e-6, dbd_identity=1.0)])
        self.assertEqual([record.inference_dbd_identity for record in records], [0.0, 1.0])

    def test_negative_pfm_count_raises(self):
        with self.assertRaisesRegex(ValueError, r"MA0002.1.*-1.0"):
            self.search([self.prediction("MA0002.1")])

    def test_species_tax_id_types(self):
        with patch.object(self.adapter, "_validate_configuration"):
            for bad in (True, 9606.0, NAN, "9606", None, 0, -1):
                with self.subTest(bad=bad), self.assertRaises(ValueError) as raised:
                    self.adapter.check_species_validity(bad)
                self.assertIn("species_tax_id", str(raised.exception))
                self.assertIn(repr(bad), str(raised.exception))
            self.assertTrue(self.adapter.check_species_validity(np.int64(9606)))

    def test_request_species_tax_id_is_validated(self):
        for bad in (True, 9606.0, NAN, "9606", 0, -1):
            with self.subTest(bad=bad):
                request = MotifSearchRequest("QUERY", DomainRecord("H", "PF00046", 0, 4),
                                             "ORTHOLOG", DomainRecord("H", "PF00046", 0, 4), bad)
                with self.assertRaisesRegex(ValueError, "ortholog_species_tax_id"):
                    self.adapter.search(request)


class DomainBoundTests(unittest.TestCase):
    """Bad domain bounds are rejected with a message naming the bounds."""

    def test_bad_bounds_name_the_values(self):
        for start, end in ((True, 4), (0, 4.0), (NAN, 4), (-1, 4), (3, 3), (0, 99)):
            with self.subTest(start=start, end=end):
                with self.assertRaises(ValueError) as raised:
                    Lverage._get_domain_slice("AAAA", SimpleNamespace(start=start, end=end))
                self.assertIn(f"start={start!r}", str(raised.exception))
                self.assertIn(f"end={end!r}", str(raised.exception))


class CliNumericValidationTests(unittest.TestCase):
    """Argparse rejects bad values with exit code 2 before any adapter loads."""

    base = ["--input-dir", "in", "--blast-db", "db", "--species-map", "s.json",
            "--pfam-db", "pfam", "--output-dir", "out"]

    def parse(self, *extra):
        return build_parser().parse_args(self.base + list(extra))

    def assert_exit_2(self, option, value):
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr), self.assertRaises(SystemExit) as raised:
            self.parse(option, value)
        self.assertEqual(raised.exception.code, 2)
        self.assertIn(option, stderr.getvalue())

    def test_identity_threshold(self):
        for bad in ("nan", "NaN", "inf", "-inf", "Infinity", "True", "abc", "", "-0.01", "1.01", "70"):
            with self.subTest(value=bad):
                self.assert_exit_2("--identity-threshold", bad)
        self.assertEqual(self.parse("--identity-threshold", "0").identity_threshold, 0.0)
        self.assertEqual(self.parse("--identity-threshold", "1").identity_threshold, 1.0)

    def test_jaspar_evalue(self):
        for bad in ("nan", "inf", "-inf", "True", "abc", "0", "-1e-6"):
            with self.subTest(value=bad):
                self.assert_exit_2("--jaspar-evalue", bad)
        self.assertEqual(self.parse("--jaspar-evalue", "1e-300").jaspar_evalue, 1e-300)

    def test_jaspar_hits(self):
        for bad in ("nan", "inf", "True", "1.5", "1e3", "0", "-1", "abc"):
            with self.subTest(value=bad):
                self.assert_exit_2("--jaspar-hits", bad)
        self.assertEqual(self.parse("--jaspar-hits", "1").jaspar_hits, 1)

    def test_error_message_names_bad_value(self):
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr), self.assertRaises(SystemExit):
            self.parse("--identity-threshold", "nan")
        self.assertIn("finite", stderr.getvalue())
        self.assertIn("nan", stderr.getvalue())


if __name__ == "__main__":
    unittest.main()
