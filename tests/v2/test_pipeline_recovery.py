"""Issue #21: one failing item up to alignment does not end the gene.

A failing sequence fragment, ORF, BLAST hit or species search, ortholog domain
scan, or domain pair is recorded as a skipped item (``stage_failure``) and the
next item is tried. A gene with skipped items is "partial" when it still
produced a usable result (at least one domain pair at or above the identity
threshold) and "failed" otherwise. The CLI exits 1 only if some gene failed.
"""

import csv
import io
import json
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from unittest.mock import patch

from lverage.alignment import AlignmentTemplate
from lverage.cli import METADATA_SCHEMA_VERSION, RESULT_HEADERS, main
from lverage.domain_scanner import DomainRecord, DomainScannerTemplate
from lverage.evidence import EvidenceCollector
from lverage.motif_database import MotifDBRecordTemplate, MotifDBTemplate
from lverage.orf_searcher import OrfSearcherTemplate
from lverage.ortholog_searcher import OrthologRecord, OrthologSearcherTemplate
from lverage.pipeline import TIMED_STAGES, Lverage, LverageCode


HOMEOBOX = "PF00046.1"


class Motif(MotifDBRecordTemplate):
    headers = ("Motif",)

    def __init__(self, motif):
        self.motif = motif

    def get_values(self):
        return [self.motif]


class MotifDB(MotifDBTemplate):
    name = "StubDB"

    def __init__(self, motifs=("MA0001.1",), fail=False):
        self.motifs = [Motif(m) for m in motifs]
        self.fail = fail
        self.requests = []

    def check_species_validity(self, species_tax_id):
        return True

    def search(self, request):
        self.requests.append(request)
        if self.fail:
            raise RuntimeError("motif database down")
        return list(self.motifs)


class Orfs(OrfSearcherTemplate):
    """Maps each input fragment to ORFs; a fragment listed in ``fail`` raises."""

    def __init__(self, orfs, fail=()):
        self.orfs = orfs
        self.fail = set(fail)

    def get_orfs(self, sequence):
        if sequence in self.fail:
            raise RuntimeError(f"ORF search failed for {sequence}")
        return list(self.orfs.get(sequence, []))


class Domains(DomainScannerTemplate):
    """Maps a protein to domains; a protein listed in ``fail`` raises."""

    def __init__(self, domains, fail=()):
        self.domains = domains
        self.fail = set(fail)
        self.scanned = []

    def get_domains(self, sequence):
        self.scanned.append(sequence)
        if sequence in self.fail:
            raise RuntimeError(f"Pfam failed for {sequence}")
        return list(self.domains.get(sequence, []))


class Orthologs(OrthologSearcherTemplate):

    def __init__(self, orthologs, last_failures=None, error=None):
        self.orthologs = orthologs
        self._failures = last_failures
        self.error = error

    def get_orthologs(self, sequence):
        if self.error is not None:
            raise self.error
        if self._failures is not None:
            self.last_failures = [dict(f) for f in self._failures]
        return list(self.orthologs)


class EvidenceOrthologs(OrthologSearcherTemplate):
    """Reports a skipped hit only as evidence, with no ``last_failures``."""

    supports_evidence_collector = True

    def __init__(self, orthologs):
        self.orthologs = orthologs

    def get_orthologs(self, sequence, *, evidence_collector=None):
        if evidence_collector is not None:
            evidence_collector.emit("ortholog_retrieval", status="skipped",
                                    hit_id="ref|gone|", accession="gone",
                                    error="gone: blastdbcmd could not find it")
            for ortholog in self.orthologs:
                evidence_collector.emit("ortholog", ortholog=ortholog, status="retained", error="")
        return list(self.orthologs)


class Identities(AlignmentTemplate):
    """Returns identities per call; an Exception entry is raised for that call."""

    def __init__(self, per_call):
        self.per_call = list(per_call)
        self.calls = 0

    def calc_identities(self, query_dbd, ortholog_dbds):
        value = self.per_call[self.calls]
        self.calls += 1
        if isinstance(value, Exception):
            raise value
        return list(value)


class Ones(AlignmentTemplate):
    """Identity 1.0 for every pair, so tests decide identities explicitly."""

    def calc_identities(self, query_dbd, ortholog_dbds):
        return [1.0] * len(ortholog_dbds)


def ortholog(accession, sequence, tax_id=9606):
    return OrthologRecord(accession, f"protein {accession} [Homo sapiens]", "Homo sapiens",
                          tax_id, sequence, 1e-20, 0.9, 0.9, hit_id=f"ref|{accession}|")


def domain(start=0, end=4, accession=HOMEOBOX, name="Homeobox"):
    return DomainRecord(name, accession, start, end)


def build(orfs=None, orf_fail=(), domains=None, domain_fail=(), orthologs=None,
          searcher=None, alignment=None, database=None, threshold=0.7):
    return Lverage(
        [database or MotifDB()],
        Orfs(orfs if orfs is not None else {"FRAG": ["AAAA"]}, orf_fail),
        Domains(domains if domains is not None else {"AAAA": [domain()], "CCCC": [domain()]},
                domain_fail),
        searcher or Orthologs(orthologs if orthologs is not None else [ortholog("NP_1", "CCCC")]),
        dbd_identity_thresh=threshold,
        alignment_component=alignment or Ones(),
    )


def run(pipeline, sequences="FRAG", **kwargs):
    evidence = EvidenceCollector()
    records = pipeline.run(sequences, evidence_collector=evidence, **kwargs)
    return records, evidence.events


def of(events, kind):
    return [event for event in events if event["event"] == kind]


class OrfLevelTests(unittest.TestCase):

    def test_one_fragment_failure_is_skipped(self):
        pipeline = build(orfs={"GOOD": ["AAAA"]}, orf_fail={"BAD"})
        records, events = run(pipeline, ["BAD", "GOOD"])
        self.assertEqual(len(records), 1)
        self.assertEqual(pipeline.run_status, "partial")
        failure, = pipeline.stage_failures
        self.assertEqual((failure["stage_name"], failure["item"], failure["fragment_index"]),
                         ("orf", "sequence-fragment", 1))
        self.assertIn("ORF search failed for BAD", failure["error"])
        self.assertEqual(of(events, "stage_failure")[0]["stage"], "orf")
        self.assertEqual(of(events, "gene_outcome")[-1]["status"], "partial")

    def test_every_fragment_failing_ends_the_gene(self):
        pipeline = build(orf_fail={"A", "B"})
        with self.assertRaisesRegex(RuntimeError, "ORF search failed for A"):
            run(pipeline, ["A", "B"])
        self.assertEqual(len(pipeline.stage_failures), 2)

    def test_skipped_fragment_with_no_other_orfs_is_failed_not_no_hit(self):
        pipeline = build(orfs={"EMPTY": []}, orf_fail={"BAD"})
        self.assertEqual(run(pipeline, ["BAD", "EMPTY"])[0], [])
        self.assertEqual(pipeline.lverage_code, LverageCode.NO_ORF)
        self.assertEqual(pipeline.run_status, "failed")

    def test_one_orf_query_pfam_failure_moves_to_the_next_orf(self):
        pipeline = build(orfs={"FRAG": ["AAAAAAAA", "AAAA"]}, domain_fail={"AAAAAAAA"})
        records, events = run(pipeline)
        self.assertEqual(len(records), 1)
        self.assertEqual(records[0].query_domain.start, 0)
        self.assertEqual(pipeline.domain_scanner.scanned[:2], ["AAAAAAAA", "AAAA"])
        failure, = pipeline.stage_failures
        self.assertEqual((failure["stage_name"], failure["item"]), ("query_pfam", "orf"))
        self.assertEqual(failure["orf_sequence"], "AAAAAAAA")
        selection = [e for e in of(events, "orf_selection") if e["status"] == "selected"]
        self.assertEqual(selection[0]["orf_sequence"], "AAAA")
        self.assertEqual(pipeline.run_status, "partial")

    def test_every_orf_failing_query_pfam_is_a_failed_gene(self):
        pipeline = build(orfs={"FRAG": ["AAAA", "AAA"]}, domain_fail={"AAAA", "AAA"})
        records, events = run(pipeline)
        self.assertEqual(records, [])
        self.assertEqual(pipeline.lverage_code, LverageCode.NO_VALID_DOMAIN)
        self.assertEqual(pipeline.run_status, "failed")
        outcome = of(events, "gene_outcome")[-1]
        self.assertEqual(outcome["status"], "failed")
        self.assertIn("2 item(s) skipped after failures may explain it", outcome["detail"])


class BlastLevelTests(unittest.TestCase):

    def test_searcher_reported_skips_count_towards_partial(self):
        skipped = {"stage_name": "blast", "item": "hit-retrieval", "hit_id": "ref|X|",
                   "error": "BLAST hit ref|X| skipped: gone"}
        pipeline = build(searcher=Orthologs([ortholog("NP_1", "CCCC")], last_failures=[skipped]))
        records, _ = run(pipeline)
        self.assertEqual(len(records), 1)
        self.assertEqual(pipeline.stage_failures, [skipped])
        self.assertEqual(pipeline.run_status, "partial")

    def test_searcher_without_last_failures_is_read_from_evidence(self):
        pipeline = build(searcher=EvidenceOrthologs([ortholog("NP_1", "CCCC")]))
        run(pipeline)
        failure, = pipeline.stage_failures
        self.assertEqual((failure["item"], failure["hit_id"]), ("hit-retrieval", "ref|gone|"))
        self.assertEqual(pipeline.run_status, "partial")

    def test_species_search_failure_with_no_hits_left_is_a_failed_gene(self):
        skipped = {"stage_name": "blast", "item": "species-search", "species_tax_id": 10090,
                   "error": "blastp failed for Mus musculus (10090)"}
        pipeline = build(searcher=Orthologs([], last_failures=[skipped]))
        self.assertEqual(run(pipeline)[0], [])
        self.assertEqual(pipeline.lverage_code, LverageCode.NO_ORTHOLOGS)
        self.assertEqual(pipeline.run_status, "failed")

    def test_ortholog_search_failure_still_ends_the_gene(self):
        pipeline = build(searcher=Orthologs([], error=RuntimeError("every species failed")))
        with self.assertRaisesRegex(RuntimeError, "every species failed"):
            run(pipeline)

    def test_every_hit_failing_pfam_is_a_failed_gene(self):
        pipeline = build(orthologs=[ortholog("NP_1", "CCCC"), ortholog("NP_2", "GGGG")],
                         domain_fail={"CCCC", "GGGG"})
        records, events = run(pipeline)
        self.assertEqual(records, [])
        self.assertEqual(pipeline.run_status, "failed")
        self.assertEqual([f["ortholog"].accession for f in pipeline.stage_failures], ["NP_1", "NP_2"])
        self.assertEqual({e["stage"] for e in of(events, "stage_failure")}, {"ortholog_pfam"})


class AlignmentLevelTests(unittest.TestCase):

    def two_hits(self, identities, **kwargs):
        return build(orthologs=[ortholog("NP_1", "CCCC"), ortholog("NP_2", "GGGG")],
                     domains={"AAAA": [domain()], "CCCC": [domain()], "GGGG": [domain()]},
                     alignment=Identities(identities), **kwargs)

    def test_one_invalid_identity_skips_only_that_pair(self):
        for bad in (float("nan"), float("inf"), -0.5, 1.5, None, "0.9", True):
            with self.subTest(identity=bad):
                pipeline = self.two_hits([[bad, 0.9]])
                records, events = run(pipeline)
                self.assertEqual([r.ortholog.accession for r in records], ["NP_2"])
                failure, = pipeline.stage_failures
                self.assertEqual((failure["stage_name"], failure["item"]), ("alignment", "domain-pair"))
                self.assertEqual(failure["ortholog"].accession, "NP_1")
                self.assertIn(repr(bad), failure["error"])
                comparisons = of(events, "domain_comparison")
                self.assertEqual([c["ortholog"].accession for c in comparisons], ["NP_2"])
                self.assertEqual(pipeline.run_status, "partial")

    def test_failing_batch_skips_its_pairs_and_other_query_domains_continue(self):
        pipeline = build(
            orfs={"FRAG": ["AAAAAAAA"]},
            domains={"AAAAAAAA": [domain(0, 4), domain(4, 8, "PF00010.1", "bHLH")],
                     "CCCCCCCC": [domain(0, 4), domain(4, 8, "PF00010.2", "bHLH")]},
            orthologs=[ortholog("NP_1", "CCCCCCCC")],
            alignment=Identities([RuntimeError("aligner crashed"), [0.95]]),
        )
        records, events = run(pipeline)
        self.assertEqual([r.query_domain.name for r in records], ["bHLH"])
        failure, = pipeline.stage_failures
        self.assertEqual(failure["query_domain"].name, "Homeobox")
        self.assertIn("aligner crashed", failure["error"])
        self.assertEqual(pipeline.run_status, "partial")

    def test_bad_ortholog_domain_bounds_skip_that_pair(self):
        pipeline = build(orthologs=[ortholog("NP_1", "CCCC"), ortholog("NP_2", "GGGG")],
                         domains={"AAAA": [domain()], "CCCC": [domain(2, 99)], "GGGG": [domain()]})
        records, _ = run(pipeline)
        self.assertEqual([r.ortholog.accession for r in records], ["NP_2"])
        failure, = pipeline.stage_failures
        self.assertIn("start=2, end=99", failure["error"])

    def test_every_pair_failing_is_a_failed_gene(self):
        pipeline = self.two_hits([[float("nan"), float("nan")]])
        records, events = run(pipeline, stop_after="alignment")
        self.assertEqual(records, [])
        self.assertEqual(pipeline.lverage_code, LverageCode.STOPPED_AFTER_ALIGNMENT)
        self.assertEqual(pipeline.run_status, "failed")
        self.assertEqual(of(events, "gene_outcome")[-1]["status"], "failed")

    def test_below_threshold_pairs_with_a_skipped_pair_are_failed(self):
        # The skipped pair might have passed, so no usable result remains.
        pipeline = self.two_hits([[float("nan"), 0.1]])
        self.assertEqual(run(pipeline)[0], [])
        self.assertEqual(pipeline.lverage_code, LverageCode.NO_VALID_DBD)
        self.assertEqual(pipeline.run_status, "failed")

    def test_partial_stop_after_alignment(self):
        pipeline = self.two_hits([[float("nan"), 0.9]])
        records, events = run(pipeline, stop_after="alignment")
        self.assertEqual(records, [])
        self.assertEqual(pipeline.run_status, "partial")
        outcome = of(events, "gene_outcome")[-1]
        self.assertEqual(outcome["status"], "partial")
        self.assertIn("intentional-stop; 1 item(s) skipped", outcome["detail"])


class RunStateTests(unittest.TestCase):

    def test_clean_run_is_ok_and_unchanged(self):
        pipeline = build()
        records, events = run(pipeline, stop_after="alignment")
        self.assertEqual(pipeline.run_status, "ok")
        self.assertEqual(pipeline.stage_failures, [])
        outcome = of(events, "gene_outcome")[-1]
        self.assertEqual((outcome["status"], outcome["detail"]), ("intentional-stop", ""))

    def test_failures_and_timings_reset_between_runs(self):
        pipeline = build(orfs={"GOOD": ["AAAA"]}, orf_fail={"BAD"})
        run(pipeline, ["BAD", "GOOD"])
        self.assertEqual(len(pipeline.stage_failures), 1)
        run(pipeline, ["GOOD"])
        self.assertEqual(pipeline.stage_failures, [])
        self.assertEqual(pipeline.run_status, "ok")

    def test_stage_durations_cover_reached_stages_only(self):
        pipeline = build(orfs={"FRAG": []})
        run(pipeline)
        self.assertEqual(set(pipeline.stage_durations), set(TIMED_STAGES))
        self.assertIsInstance(pipeline.stage_durations["orf"], float)
        self.assertGreaterEqual(pipeline.stage_durations["orf"], 0.0)
        for stage in ("query_pfam", "blast", "ortholog_pfam", "alignment"):
            self.assertIsNone(pipeline.stage_durations[stage])
        run(build())
        pipeline = build()
        run(pipeline)
        self.assertTrue(all(isinstance(pipeline.stage_durations[s], float) for s in TIMED_STAGES))

    def test_motif_failure_still_ends_the_gene(self):
        pipeline = build(database=MotifDB(fail=True))
        with self.assertRaisesRegex(RuntimeError, "motif database down"):
            run(pipeline)


class CliRecoveryTests(unittest.TestCase):
    """Skipped items reach errors.csv, metadata errors and stderr; exit codes."""

    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        (self.root / "inputs").mkdir()
        (self.root / "pfam").mkdir()
        self.species = self.root / "species.json"
        self.species.write_text('{"Homo sapiens": 9606}')

    def write(self, name, *records):
        body = "".join(f">r{i}\n{seq}\n" for i, seq in enumerate(records, 1))
        (self.root / "inputs" / name).write_text(body)

    def cli(self, pipeline, *extra):
        stderr = io.StringIO()
        args = ["--input-dir", str(self.root / "inputs"), "--blast-db", str(self.root / "db"),
                "--species-map", str(self.species), "--pfam-db", str(self.root / "pfam"),
                "--output-dir", str(self.root / "out"), *extra]
        with patch("lverage.cli._build_pipeline", return_value=pipeline), \
                redirect_stdout(io.StringIO()), redirect_stderr(stderr):
            code = main(args)
        with (self.root / "out" / "results.csv").open(newline="") as handle:
            rows = list(csv.DictReader(handle))
        with (self.root / "out" / "results_full.csv").open(newline="") as handle:
            full = list(csv.DictReader(handle))
        self.assertEqual(rows, [{h: r[h] for h in RESULT_HEADERS} for r in full if r["Motif Matrix ID"]])
        # Row assertions use every row (the compact projection of results_full.csv).
        self.compact_rows = rows
        all_rows = [{h: r[h] for h in RESULT_HEADERS} for r in full]
        metadata = json.loads((self.root / "out" / "metadata.json").read_text())
        return code, all_rows, metadata, stderr.getvalue()

    def errors(self):
        with (self.root / "out" / "errors.csv").open(newline="") as handle:
            return list(csv.DictReader(handle))

    def test_partial_gene_exits_zero_and_lists_each_skipped_item(self):
        self.write("alpha.fa", "ACGTA", "ACGTC")
        pipeline = build(orfs={"ACGTC": ["AAAA"]}, orf_fail={"ACGTA"},
                         orthologs=[ortholog("NP_1", "CCCC"), ortholog("NP_2", "GGGG")],
                         domain_fail={"GGGG"})
        code, rows, metadata, stderr = self.cli(pipeline)
        self.assertEqual(code, 0, stderr)
        errors = self.errors()
        self.assertTrue(any(e["Stage"] == "orf"
                            and e["Error"].startswith("fragment 1: ORF search failed")
                            for e in errors))
        self.assertTrue(any(e["Stage"] == "ortholog_pfam" and e["BLAST Accession"] == "NP_2"
                            and "Pfam failed for GGGG" in e["Error"] for e in errors))
        self.assertTrue(any(r["Hit Pfam Name"] and r["Global Alignment Identity Percent"]
                            for r in rows))
        skipped = [(e["stage"], e["item"]) for e in metadata["errors"] if e["status"] == "skipped"]
        self.assertEqual(skipped, [("orf", "sequence-fragment"), ("ortholog_pfam", "blast-hit")])
        self.assertEqual(metadata["summary"], {
            "genes_total": 1, "genes_completed": 1, "genes_failed": 0,
            "genes_intentionally_stopped": 0, "genes_partial": 1})
        self.assertEqual(metadata["completion"], "completed")
        self.assertEqual(metadata["schema_version"], METADATA_SCHEMA_VERSION)
        self.assertIn("lverage: skipped sequence-fragment at orf for gene alpha:", stderr)
        self.assertIn("lverage: skipped blast-hit at ortholog_pfam for gene alpha:", stderr)

    def test_gene_with_no_usable_result_fails_and_others_continue(self):
        self.write("alpha.fa", "ACGTA")
        self.write("beta.fa", "ACGTC")
        pipeline = build(orfs={"ACGTA": ["TTTT"], "ACGTC": ["AAAA"]}, domain_fail={"TTTT"})
        code, rows, metadata, stderr = self.cli(pipeline)
        self.assertEqual(code, 1)
        self.assertEqual({r["Gene"] for r in rows}, {"alpha", "beta"})
        self.assertEqual({e["Gene"] for e in self.errors()}, {"alpha"})
        self.assertEqual(metadata["summary"]["genes_failed"], 1)
        self.assertEqual(metadata["summary"]["genes_completed"], 1)
        self.assertEqual(metadata["summary"]["genes_partial"], 0)
        self.assertEqual(metadata["completion"], "failed")
        alpha = [(e["stage"], e["status"]) for e in metadata["errors"] if e["gene"] == "alpha"]
        self.assertEqual(alpha, [("query_pfam", "skipped"), ("query_pfam", "failed")])
        self.assertIn("lverage: gene alpha failed:", stderr)

    def test_skipped_alignment_pair_is_shown_under_its_pair(self):
        self.write("alpha.fa", "ACGTA")
        pipeline = build(orfs={"ACGTA": ["AAAA"]},
                         orthologs=[ortholog("NP_1", "CCCC"), ortholog("NP_2", "GGGG")],
                         domains={"AAAA": [domain()], "CCCC": [domain()], "GGGG": [domain()]},
                         alignment=Identities([[float("nan"), 0.9]]))
        code, rows, metadata, _ = self.cli(pipeline, "--stop-after", "alignment")
        self.assertEqual(code, 0)
        failed = [e for e in self.errors() if e["Stage"] == "alignment"]
        self.assertEqual(len(failed), 1)
        self.assertEqual(failed[0]["BLAST Accession"], "NP_1")
        self.assertIn("got nan", failed[0]["Error"])
        self.assertEqual(metadata["summary"]["genes_intentionally_stopped"], 1)
        self.assertEqual(metadata["summary"]["genes_partial"], 1)
        self.assertEqual(self.compact_rows, [])

    def test_species_search_failure_row(self):
        self.write("alpha.fa", "ACGTA")

        class SpeciesFailure(OrthologSearcherTemplate):
            supports_evidence_collector = True

            def get_orthologs(self, sequence, *, evidence_collector=None):
                failure = {"stage_name": "blast", "item": "species-search",
                           "species_name": "Mus musculus", "species_tax_id": 10090,
                           "error": "blastp failed for Mus musculus (10090): engine error"}
                self.last_failures = [failure]
                evidence_collector.emit("stage_failure", status="failed", **failure)
                hit = ortholog("NP_1", "CCCC")
                evidence_collector.emit("ortholog", ortholog=hit, status="retained", error="")
                return [hit]

        pipeline = build(orfs={"ACGTA": ["AAAA"]}, searcher=SpeciesFailure())
        code, rows, metadata, stderr = self.cli(pipeline)
        self.assertEqual(code, 0)
        self.assertTrue(any(e["Stage"] == "blast" and "Mus musculus" in e["Error"]
                            for e in self.errors()))
        self.assertEqual([(e["stage"], e["item"]) for e in metadata["errors"]],
                         [("blast", "species-search")])
        self.assertIn("skipped species-search at blast for gene alpha", stderr)

    def test_gene_timings_are_recorded(self):
        self.write("alpha.fa", "ACGTA")
        _, _, metadata, _ = self.cli(build(orfs={"ACGTA": ["AAAA"]}))
        timings = metadata["gene_timings"]["alpha"]
        self.assertEqual(set(timings), set(TIMED_STAGES) | {"total"})
        self.assertTrue(all(isinstance(v, float) and v >= 0 for v in timings.values()))
        self.assertGreaterEqual(timings["total"], timings["orf"])

    def test_gene_failure_still_records_timings_and_skips(self):
        self.write("alpha.fa", "ACGTA", "ACGTC")
        code, rows, metadata, _ = self.cli(build(orf_fail={"ACGTA", "ACGTC"}))
        self.assertEqual(code, 1)
        self.assertEqual([e["Stage"] for e in self.errors()], ["orf", "orf", "orf"])
        self.assertIn("alpha", metadata["gene_timings"])
        # Two skipped fragments, then the gene-ending failure (existing format).
        self.assertEqual([e.get("status") for e in metadata["errors"]], ["skipped", "skipped", None])
        self.assertEqual(metadata["errors"][-1]["stage"], "orf")


if __name__ == "__main__":
    unittest.main()
