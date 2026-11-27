import unittest

from lverage.alignment import AlignmentTemplate
from lverage.domain_scanner import DomainRecord, DomainScannerTemplate
from lverage.evidence import EvidenceCollector
from lverage.motif_database import MotifDBRecordTemplate, MotifDBTemplate
from lverage.orf_searcher import OrfSearcherTemplate
from lverage.ortholog_searcher import OrthologRecord, OrthologSearcherTemplate
from lverage.pipeline import Lverage, LverageCode


class ExampleMotifRecord(MotifDBRecordTemplate):

    headers = ("Motif",)

    def __init__(self, motif):
        self.motif = motif

    def get_values(self):
        return [self.motif]


class StubMotifDB(MotifDBTemplate):

    def __init__(self, name="ExampleDB", motifs=None, species_available=True):
        self.name = name
        self.motifs = [] if motifs is None else motifs
        self.species_available = species_available
        self.requests = []

    def search(self, request):
        self.requests.append(request)
        return list(self.motifs)

    def check_species_validity(self, species_tax_id : int):
        return self.species_available


class StubOrfSearcher(OrfSearcherTemplate):

    def __init__(self, orfs):
        self.orfs = orfs

    def get_orfs(self, sequence : str):
        if isinstance(self.orfs, dict):
            return list(self.orfs.get(sequence, []))
        return list(self.orfs)


class StubDomainScanner(DomainScannerTemplate):

    def __init__(self, domains):
        self.domains = domains
        self.scanned = []

    def get_domains(self, sequence : str):
        self.scanned.append(sequence)
        if isinstance(self.domains, dict):
            return list(self.domains.get(sequence, []))
        return list(self.domains)


class StubOrthologSearcher(OrthologSearcherTemplate):

    def __init__(self, orthologs):
        self.orthologs = orthologs

    def get_orthologs(self, sequence : str):
        if isinstance(self.orthologs, Exception):
            raise self.orthologs
        return list(self.orthologs)


class RecordingAlignment(AlignmentTemplate):

    def __init__(self, identities=None):
        self.identities = identities
        self.calls = []

    def calc_identities(self, query_dbd, ortholog_dbds):
        self.calls.append((query_dbd, list(ortholog_dbds)))
        if self.identities is None:
            return [1.0] * len(ortholog_dbds)
        return list(self.identities[len(self.calls) - 1])


def make_ortholog(sequence="AAAA", species_tax_id=9606):
    return OrthologRecord(
        "NP_000001.1",
        "Protein [Homo sapiens]",
        "Homo sapiens",
        species_tax_id,
        sequence,
        1e-20,
        1.0,
        1.0,
    )


class LveragePipelineTests(unittest.TestCase):

    def make_pipeline(self,
                      orfs=None,
                      domains=None,
                      orthologs=None,
                      databases=None,
                      valid_pfam_list=None,
                      threshold=0.7,
                      alignment_component=None):
        if orfs is None:
            orfs = ["AAAA"]
        if domains is None:
            domains = {
                "AAAA": [DomainRecord("Homeobox", "PF00046.1", 0, 4)],
            }
        if orthologs is None:
            orthologs = [make_ortholog()]
        if databases is None:
            databases = [StubMotifDB(motifs=[ExampleMotifRecord("MA0001.1")])]
        return Lverage(
            databases,
            StubOrfSearcher(orfs),
            StubDomainScanner(domains),
            StubOrthologSearcher(orthologs),
            valid_pfam_list=valid_pfam_list,
            dbd_identity_thresh=threshold,
            alignment_component=alignment_component,
        )

    def test_no_orf_code(self):
        pipeline = self.make_pipeline(orfs=[])

        self.assertEqual(pipeline.run("QUERY"), [])
        self.assertEqual(pipeline.lverage_code, LverageCode.NO_ORF)

    def test_no_valid_domain_code(self):
        pipeline = self.make_pipeline(domains={"AAAA": []})

        self.assertEqual(pipeline.run("QUERY"), [])
        self.assertEqual(pipeline.lverage_code, LverageCode.NO_VALID_DOMAIN)

    def test_no_orthologs_code(self):
        pipeline = self.make_pipeline(orthologs=[])

        self.assertEqual(pipeline.run("QUERY"), [])
        self.assertEqual(pipeline.lverage_code, LverageCode.NO_ORTHOLOGS)

    def test_no_valid_domain_pair_code(self):
        pipeline = self.make_pipeline(domains={
            "AAAA": [DomainRecord("Homeobox", "PF00046.1", 0, 4)],
        }, orthologs=[make_ortholog("TTTT")])
        pipeline.domain_scanner.domains["TTTT"] = [DomainRecord("Homeobox", "PF00046.2", 0, 4)]

        self.assertEqual(pipeline.run("QUERY"), [])
        self.assertEqual(pipeline.lverage_code, LverageCode.NO_VALID_DBD)

    def test_no_motif_code(self):
        pipeline = self.make_pipeline(databases=[StubMotifDB(motifs=[])])

        self.assertEqual(pipeline.run("QUERY"), [])
        self.assertEqual(pipeline.lverage_code, LverageCode.NO_MOTIF)

    def test_success_returns_nested_records(self):
        pipeline = self.make_pipeline()

        records = pipeline.run("QUERY")

        self.assertEqual(pipeline.lverage_code, LverageCode.SUCCESS)
        self.assertEqual(records[0].motif_database_name, "ExampleDB")
        self.assertEqual(records[0].domain_identity, 1.0)

    def test_default_alignment_components_are_independent_per_pipeline(self):
        first_pipeline = self.make_pipeline()
        second_pipeline = self.make_pipeline()

        first_pipeline.alignment_component.match_score = 7

        self.assertIsNot(first_pipeline.alignment_component, second_pipeline.alignment_component)
        self.assertEqual(first_pipeline.alignment_component.match_score, 7)
        self.assertEqual(second_pipeline.alignment_component.match_score, 2)

    def test_identity_threshold_is_inclusive(self):
        pipeline = self.make_pipeline(threshold=1.0)

        self.assertEqual(len(pipeline.run("QUERY")), 1)

    def test_injected_alignment_preserves_occurrences_and_output_order(self):
        query_sequence = "AAAAAAAA"
        first_ortholog = make_ortholog("CCCCCCCC")
        second_ortholog = make_ortholog("GGGGGGGG", species_tax_id=10090)
        query_domains = [
            DomainRecord("Query first", "PF00046.1", 0, 2),
            DomainRecord("Query second", "PF00046.2", 2, 4),
        ]
        repeated_ortholog_domains = [
            DomainRecord("Ortholog first", "PF00046.3", 0, 2),
            DomainRecord("Ortholog second", "PF00046.4", 2, 4),
        ]
        alignment = RecordingAlignment([
            [0.80, 0.81, 0.82, 0.83],
            [0.84, 0.85, 0.86, 0.87],
        ])
        pipeline = self.make_pipeline(
            orfs=[query_sequence],
            domains={
                query_sequence: query_domains,
                first_ortholog.sequence: repeated_ortholog_domains,
                second_ortholog.sequence: repeated_ortholog_domains,
            },
            orthologs=[first_ortholog, second_ortholog],
            alignment_component=alignment,
        )

        records = pipeline.run("QUERY")

        self.assertEqual(
            alignment.calls,
            [("AA", ["CC", "CC", "GG", "GG"])] * 2,
        )
        self.assertEqual(
            [
                (record.ortholog.sequence, record.query_domain.start, record.ortholog_domain.start)
                for record in records
            ],
            [
                (ortholog.sequence, query_start, ortholog_start)
                for ortholog in (first_ortholog, second_ortholog)
                for query_start in (0, 2)
                for ortholog_start in (0, 2)
            ],
        )
        self.assertEqual(
            [record.domain_identity for record in records],
            [0.80, 0.81, 0.84, 0.85, 0.82, 0.83, 0.86, 0.87],
        )

    # Issue #21: a failing or invalid alignment skips the affected domain
    # pairs; it no longer ends the run.
    def assert_pair_skipped(self, pipeline, message):
        evidence = EvidenceCollector()
        self.assertEqual(pipeline.run("QUERY", evidence_collector=evidence), [])
        self.assertEqual(pipeline.lverage_code, LverageCode.NO_VALID_DBD)
        self.assertEqual(pipeline.run_status, "failed")
        self.assertEqual(len(pipeline.stage_failures), 1)
        failure = pipeline.stage_failures[0]
        self.assertEqual((failure["stage_name"], failure["item"]), ("alignment", "domain-pair"))
        self.assertIn(message, failure["error"])
        events = [e for e in evidence.events if e["event"] == "stage_failure"]
        self.assertEqual(len(events), 1)
        self.assertIs(events[0]["ortholog_domain"], pipeline.domain_scanner.domains["AAAA"][0])
        self.assertFalse(any(e["event"] == "domain_comparison" for e in evidence.events))
        self.assertEqual(
            [e["status"] for e in evidence.events if e["event"] == "gene_outcome"], ["failed"])

    def test_alignment_component_must_return_one_score_per_candidate(self):
        pipeline = self.make_pipeline(alignment_component=RecordingAlignment([[]]))
        self.assert_pair_skipped(pipeline, "one ratio per ortholog domain, got 0 for 1")

    def test_error_from_alignment_component_skips_its_pairs(self):
        class FailingAlignment(AlignmentTemplate):

            def calc_identities(self, query_dbd, ortholog_dbds):
                raise TypeError("alignment implementation failed")

        pipeline = self.make_pipeline(alignment_component=FailingAlignment())
        self.assert_pair_skipped(pipeline, "alignment implementation failed")
        self.assertEqual(pipeline.stage_failures[0]["exception_type"], "TypeError")

    def test_alignment_component_scores_must_be_finite_ratios(self):
        for invalid_score in [float("nan"), float("inf"), -0.1, 1.1, "1.0", True, None]:
            with self.subTest(score=invalid_score):
                pipeline = self.make_pipeline(
                    alignment_component=RecordingAlignment([[invalid_score]])
                )
                self.assert_pair_skipped(pipeline, f"got {invalid_score!r}")

    def test_longest_distinct_orf_with_an_accepted_domain_is_selected(self):
        pipeline = self.make_pipeline(
            orfs={"first": ["AAAA", "AAAAAAAA", "AAAAAAAA"], "second": ["AAAAAA"]},
            domains={
                "AAAAAAAA": [],
                "AAAAAA": [DomainRecord("Homeobox", "PF00046.1", 0, 4)],
                "AAAA": [DomainRecord("Homeobox", "PF00046.1", 0, 4)],
            },
            orthologs=[make_ortholog()],
        )

        pipeline.run(["first", "second"])

        self.assertEqual(pipeline.domain_scanner.scanned[:2], ["AAAAAAAA", "AAAAAA"])
        self.assertEqual(pipeline.motif_database_list[0].requests[0].query_sequence, "AAAAAA")

    def test_domains_match_by_base_pfam_accession(self):
        pipeline = self.make_pipeline(domains={
            "AAAA": [DomainRecord("Homeobox", "PF00046.32", 0, 4)],
            "AAAAT": [DomainRecord("Homeobox", "PF00046.2", 0, 4)],
        }, orthologs=[make_ortholog("AAAAT")])

        self.assertEqual(len(pipeline.run("QUERY")), 1)

    def test_multiple_matching_domain_pairs_are_evaluated(self):
        query_sequence = "AAAAAAAA"
        ortholog = make_ortholog(query_sequence)
        domains = [
            DomainRecord("First", "PF00046.1", 0, 4),
            DomainRecord("Second", "PF00046.2", 4, 8),
        ]
        pipeline = self.make_pipeline(orfs=[query_sequence], domains={query_sequence: domains}, orthologs=[ortholog])

        self.assertEqual(len(pipeline.run("QUERY")), 4)

    def test_unavailable_species_is_not_searched(self):
        database = StubMotifDB(motifs=[ExampleMotifRecord("MA0001.1")], species_available=False)
        pipeline = self.make_pipeline(databases=[database])

        self.assertEqual(pipeline.run("QUERY"), [])
        self.assertEqual(database.requests, [])
        self.assertEqual(pipeline.lverage_code, LverageCode.NO_MOTIF)

    def test_multiple_databases_produce_separate_records(self):
        databases = [
            StubMotifDB("First", [ExampleMotifRecord("MA0001.1")]),
            StubMotifDB("Second", [ExampleMotifRecord("MA0002.1")]),
        ]
        pipeline = self.make_pipeline(databases=databases)

        records = pipeline.run("QUERY")

        self.assertEqual([record.motif_database_name for record in records], ["First", "Second"])

    def test_repeated_runs_reset_the_code_and_keep_no_transient_evidence(self):
        pipeline = self.make_pipeline()
        pipeline.run("QUERY")
        pipeline.orf_searcher.orfs = []

        self.assertEqual(pipeline.run("QUERY"), [])
        self.assertEqual(pipeline.lverage_code, LverageCode.NO_ORF)
        self.assertFalse(hasattr(pipeline, "orf"))
        self.assertFalse(hasattr(pipeline, "orthologs"))

    def test_adapter_errors_propagate(self):
        pipeline = self.make_pipeline(orthologs=RuntimeError("service failure"))

        with self.assertRaises(RuntimeError):
            pipeline.run("QUERY")
        self.assertEqual(pipeline.lverage_code, LverageCode.NOT_SET)

    def test_no_orfs_and_below_threshold_emit_distinct_completed_evidence(self):
        no_orfs = self.make_pipeline(orfs=[])
        no_orf_evidence = EvidenceCollector()
        self.assertEqual(no_orfs.run("QUERY", evidence_collector=no_orf_evidence), [])
        self.assertIn(
            ("gene_outcome", "biological-no-hit"),
            [(event["event"], event["status"]) for event in no_orf_evidence.events],
        )

        below_threshold = self.make_pipeline(
            orthologs=[make_ortholog("TTTT")], threshold=0.75,
        )
        below_threshold.domain_scanner.domains["TTTT"] = [
            DomainRecord("Homeobox", "PF00046.2", 0, 4),
        ]
        evidence = EvidenceCollector()
        self.assertEqual(below_threshold.run("QUERY", evidence_collector=evidence), [])
        comparisons = [event for event in evidence.events if event["event"] == "domain_comparison"]
        self.assertEqual(len(comparisons), 1)
        self.assertEqual(comparisons[0]["status"], "below-threshold")
        self.assertEqual(comparisons[0]["domain_identity"], 0.0)
        self.assertTrue(any(
            event["event"] == "gene_outcome" and event["status"] == "biological-no-hit"
            for event in evidence.events
        ))

    def test_later_ortholog_domain_failure_skips_only_that_ortholog(self):
        # Rewritten from 37182ea for #21: a later ortholog's Pfam failure is
        # recorded, that ortholog is skipped, and the first ortholog is still
        # aligned and searched for motifs.
        first = make_ortholog("AAAA")
        second = make_ortholog("TTTT")
        second.accession = "NP_000002.1"

        class FailingScanner(StubDomainScanner):
            def get_domains(self, sequence):
                if sequence == "TTTT":
                    raise RuntimeError("later ortholog Pfam failed")
                return super().get_domains(sequence)

        pipeline = self.make_pipeline(orthologs=[first, second])
        pipeline.domain_scanner = FailingScanner({
            "AAAA": [DomainRecord("Homeobox", "PF00046.1", 0, 4)],
        })
        evidence = EvidenceCollector()
        records = pipeline.run("QUERY", evidence_collector=evidence)
        retained = [event for event in evidence.events if event["event"] == "ortholog"]
        domains = [event for event in evidence.events if event["event"] == "ortholog_domain"]
        comparisons = [event for event in evidence.events if event["event"] == "domain_comparison"]
        failures = [event for event in evidence.events if event["event"] == "stage_failure"]
        self.assertEqual(len(retained), 2)
        self.assertEqual(len(domains), 1)
        self.assertEqual(len(comparisons), 1)
        self.assertIs(comparisons[0]["ortholog"], first)
        self.assertEqual([record.ortholog.accession for record in records], ["NP_000001.1"])
        self.assertEqual(len(failures), 1)
        self.assertIs(failures[0]["ortholog"], second)
        self.assertEqual(failures[0]["stage"], "ortholog_pfam")
        self.assertEqual(failures[0]["error"], "later ortholog Pfam failed")
        self.assertEqual(pipeline.lverage_code, LverageCode.SUCCESS)
        self.assertEqual(pipeline.run_status, "partial")
        outcome = [event for event in evidence.events if event["event"] == "gene_outcome"]
        self.assertEqual(outcome[-1]["status"], "partial")
        self.assertIn("1 item(s) skipped", outcome[-1]["detail"])

    def test_later_motif_failure_keeps_earlier_motif_event(self):
        first_record = ExampleMotifRecord("MA0001.1")

        class FailsOnSecondSearch(StubMotifDB):
            def search(self, request):
                self.requests.append(request)
                if len(self.requests) == 2:
                    raise RuntimeError("later JASPAR request failed")
                return [first_record]

        database = FailsOnSecondSearch(motifs=[])
        sequence = "AAAAAAAA"
        pipeline = self.make_pipeline(
            orfs=[sequence],
            domains={sequence: [
                DomainRecord("First", "PF00046.1", 0, 4),
                DomainRecord("Second", "PF00046.2", 4, 8),
            ]},
            orthologs=[make_ortholog(sequence)],
            databases=[database],
        )
        evidence = EvidenceCollector()
        with self.assertRaisesRegex(RuntimeError, "later JASPAR request failed"):
            pipeline.run("QUERY", evidence_collector=evidence)
        motifs = [event for event in evidence.events if event["event"] == "motif"]
        comparisons = [event for event in evidence.events if event["event"] == "domain_comparison"]
        self.assertEqual(len(motifs), 1)
        # All four same-family domain pairs are compared before the first
        # motif search; the second motif request then fails.
        self.assertEqual(len(comparisons), 4)
        self.assertEqual(len(database.requests), 2)

    def test_stop_after_alignment_does_not_call_motif_database(self):
        database = StubMotifDB(motifs=[ExampleMotifRecord("MA0001.1")])
        pipeline = self.make_pipeline(databases=[database])
        evidence = EvidenceCollector()

        self.assertEqual(pipeline.run("QUERY", evidence_collector=evidence, stop_after="alignment"), [])

        self.assertEqual(pipeline.lverage_code, LverageCode.STOPPED_AFTER_ALIGNMENT)
        self.assertEqual(database.requests, [])
        self.assertTrue(any(
            event["event"] == "gene_outcome" and event["status"] == "intentional-stop"
            for event in evidence.events
        ))

    def test_run_requires_nonempty_sequences(self):
        pipeline = self.make_pipeline()

        for invalid in ["", "   ", []]:
            with self.subTest(invalid=invalid):
                with self.assertRaises(ValueError):
                    pipeline.run(invalid)
        with self.assertRaises(TypeError):
            pipeline.run(["QUERY", 1])
        with self.assertRaises(TypeError):
            pipeline.run(1)


if __name__ == "__main__":
    unittest.main()
