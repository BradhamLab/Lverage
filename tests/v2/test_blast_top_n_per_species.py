"""Issue #35: the BLAST top-N cap applies to each species, not to all species combined."""

import unittest
from types import SimpleNamespace
from unittest.mock import patch

from lverage.blast import DEFAULT_MAX_TARGET_SEQS, LocalBlastSearcher, _top_n_per_species
from lverage.evidence import EvidenceCollector


SPECIES_MAP = {"Homo sapiens": 9606, "Mus musculus": 10090, "Danio rerio": 7955}


def make_alignment(accession, species, expect, bits=50.0, description=None):
    return SimpleNamespace(
        accession=accession,
        hit_def=description or f"Homeobox protein [{species}]",
        hit_id=f"ref|{accession}|",
        hsps=[SimpleNamespace(
            expect=expect, bits=bits, identities=80, align_length=100,
            query_start=1, query_end=100,
        )],
    )


def hit(accession, tax_id, evalue, bit_score=50.0):
    return {"accession": accession, "hit_id": f"ref|{accession}|",
            "species_tax_id": tax_id, "evalue": evalue, "bit_score": bit_score}


def accessions(items):
    return [item["accession"] if isinstance(item, dict) else item.accession for item in items]


class TopNPerSpeciesFunctionTests(unittest.TestCase):

    def test_keeps_best_n_of_each_species_across_multiple_species(self):
        hits = [
            hit("h3", 9606, 1e-30), hit("m1", 10090, 1e-50), hit("h1", 9606, 1e-90),
            hit("z1", 7955, 1e-10), hit("m3", 10090, 1e-20), hit("h2", 9606, 1e-60),
            hit("m2", 10090, 1e-40),
        ]

        selected = _top_n_per_species(hits, 2)

        # Kept hits are reported in rank order across all species.
        self.assertEqual(accessions(selected), ["h1", "h2", "m1", "m2", "z1"])

    def test_ranking_does_not_depend_on_input_order(self):
        hits = [hit("a", 9606, 1e-5), hit("b", 9606, 1e-50), hit("c", 9606, 1e-20)]
        for ordering in (hits, list(reversed(hits)), hits[1:] + hits[:1]):
            with self.subTest(order=accessions(ordering)):
                self.assertEqual(accessions(_top_n_per_species(ordering, 2)), ["b", "c"])

    def test_ties_break_on_bit_score_then_accession(self):
        hits = [
            hit("NP_C", 9606, 1e-30, bit_score=100.0),
            hit("NP_B", 9606, 1e-30, bit_score=120.0),
            hit("NP_A", 9606, 1e-30, bit_score=100.0),
            hit("NP_Z", 9606, 1e-50, bit_score=10.0),
        ]
        expected = ["NP_Z", "NP_B", "NP_A", "NP_C"]
        for ordering in (hits, list(reversed(hits)), hits[2:] + hits[:2]):
            with self.subTest(order=accessions(ordering)):
                self.assertEqual(accessions(_top_n_per_species(ordering, 4)), expected)
                # The cut falls inside the tie: the tie-break decides who stays.
                self.assertEqual(accessions(_top_n_per_species(ordering, 3)), expected[:3])

    def test_missing_or_non_finite_bit_scores_rank_as_zero(self):
        hits = [
            hit("NP_B", 9606, 1e-30, bit_score=None),
            hit("NP_A", 9606, 1e-30, bit_score=float("nan")),
            hit("NP_C", 9606, 1e-30, bit_score=5.0),
        ]
        self.assertEqual(accessions(_top_n_per_species(hits, 3)), ["NP_C", "NP_A", "NP_B"])

    def test_species_with_fewer_hits_than_n_keep_all_of_them(self):
        hits = [hit("h1", 9606, 1e-30), hit("m1", 10090, 1e-20), hit("m2", 10090, 1e-10)]

        self.assertEqual(accessions(_top_n_per_species(hits, 5)), ["h1", "m1", "m2"])
        self.assertEqual(_top_n_per_species([], 5), [])


class LocalBlastSearcherTopNTests(unittest.TestCase):

    def setUp(self):
        which_patcher = patch("lverage.blast.shutil.which", side_effect=lambda path: f"/resolved/{path}")
        run_patcher = patch("lverage.blast.subprocess.run")
        which_patcher.start()
        self.mock_run = run_patcher.start()
        self.addCleanup(which_patcher.stop)
        self.addCleanup(run_patcher.stop)
        self.mock_run.return_value = SimpleNamespace(stdout="database information")

    def search(self, alignments, species_map=SPECIES_MAP, **kwargs):
        searcher = LocalBlastSearcher("proteins", species_map, **kwargs)
        self.mock_run.reset_mock()

        def run(command, **_):
            if command[0].endswith("blastp"):
                return SimpleNamespace(stdout="<xml>")
            return SimpleNamespace(stdout="SEQUENCE")

        self.mock_run.side_effect = run
        evidence = EvidenceCollector()
        with patch("lverage.blast.NCBIXML.parse",
                   return_value=iter([SimpleNamespace(alignments=alignments)])):
            records = searcher.get_orthologs("A" * 100, evidence_collector=evidence)
        searches = [event for event in evidence.events if event["event"] == "blast_search"]
        self.assertEqual(len(searches), 1)
        return searcher, records, searches[0]

    def blastp_command(self):
        return next(
            call.args[0] for call in self.mock_run.call_args_list
            if call.args[0][0].endswith("blastp")
        )

    def retrieved_entries(self):
        return [
            call.args[0][call.args[0].index("-entry") + 1]
            for call in self.mock_run.call_args_list if "-entry" in call.args[0]
        ]

    def test_dominant_species_does_not_crowd_out_other_species(self):
        # Every human hit is stronger than every mouse and zebrafish hit, so a
        # combined top-2 would have returned humans only.
        alignments = [make_alignment(f"NP_H{i}", "Homo sapiens", 10.0 ** -(90 - i)) for i in range(5)]
        alignments += [
            make_alignment("NP_M1", "Mus musculus", 1e-40),
            make_alignment("NP_M2", "Mus musculus", 1e-30),
            make_alignment("NP_M3", "Mus musculus", 1e-20),
            make_alignment("NP_D1", "Danio rerio", 1e-10),
        ]

        _, records, search = self.search(alignments, top_n=2)

        self.assertEqual(
            [(record.species_name, record.accession) for record in records],
            [
                ("Homo sapiens", "NP_H0"), ("Homo sapiens", "NP_H1"),
                ("Mus musculus", "NP_M1"), ("Mus musculus", "NP_M2"),
                ("Danio rerio", "NP_D1"),
            ],
        )
        self.assertNotIn("ref|NP_H2|", self.retrieved_entries())
        self.assertNotIn("ref|NP_M3|", self.retrieved_entries())
        # The search event is emitted after the per-species cut.
        self.assertEqual(search["status"], "hits-found")
        self.assertEqual(search["hit_count"], 9)
        self.assertEqual(search["retained_hit_count"], 5)
        self.assertEqual(search["top_n_per_species"], 2)

    def test_ties_within_a_species_use_bit_score_then_accession(self):
        alignments = [
            make_alignment("NP_C", "Homo sapiens", 1e-30, bits=100.0),
            make_alignment("NP_A", "Homo sapiens", 1e-30, bits=100.0),
            make_alignment("NP_B", "Homo sapiens", 1e-30, bits=120.0),
        ]

        _, records, _ = self.search(alignments, top_n=2)

        self.assertEqual(accessions(records), ["NP_B", "NP_A"])

    def test_excluded_and_unmapped_hits_do_not_use_up_a_species_quota(self):
        alignments = [
            make_alignment("NP_X1", "Homo sapiens", 1e-90, description="hypothetical protein [Homo sapiens]"),
            make_alignment("NP_X2", "Homo sapiens", 1e-80, description="uncharacterized protein [Homo sapiens]"),
            make_alignment("NP_X3", "Gallus gallus", 1e-70),
            make_alignment("NP_H1", "Homo sapiens", 1e-20),
            make_alignment("NP_H2", "Homo sapiens", 1e-19),
            make_alignment("NP_H3", "Homo sapiens", 1e-18),
        ]

        _, records, search = self.search(alignments, top_n=2)

        self.assertEqual(accessions(records), ["NP_H1", "NP_H2"])
        self.assertEqual(search["hit_count"], 6)
        self.assertEqual(search["retained_hit_count"], 2)

    def test_species_without_hits_do_not_block_the_others(self):
        _, records, search = self.search(
            [make_alignment("NP_H1", "Homo sapiens", 1e-30)], top_n=3)

        self.assertEqual([(r.species_name, r.accession) for r in records], [("Homo sapiens", "NP_H1")])
        self.assertEqual(search["retained_hit_count"], 1)

    def test_all_hits_filtered_reports_no_retained_hits(self):
        _, records, search = self.search(
            [make_alignment("NP_X1", "Gallus gallus", 1e-30)], top_n=3)

        self.assertEqual(records, [])
        self.assertEqual(search["status"], "no-retained-hits")
        self.assertEqual(search["hit_count"], 1)
        self.assertEqual(search["retained_hit_count"], 0)

    def test_blast_search_depth_is_not_limited_to_top_n(self):
        self.search([], top_n=2)

        command = self.blastp_command()
        self.assertEqual(
            command[command.index("-max_target_seqs") + 1],
            str(DEFAULT_MAX_TARGET_SEQS),
        )

    def test_default_search_depth_scales_with_top_n_and_species_count(self):
        searcher = LocalBlastSearcher("proteins", SPECIES_MAP, top_n=400)

        self.assertEqual(searcher.max_target_seqs, 400 * len(SPECIES_MAP))

    def test_explicit_search_depth_is_passed_to_blast(self):
        self.search([], top_n=2, max_target_seqs=5000)

        command = self.blastp_command()
        self.assertEqual(command[command.index("-max_target_seqs") + 1], "5000")


class CountValidationTests(unittest.TestCase):

    INVALID = (0, -1, -20, float("nan"), float("inf"), float("-inf"), 1.5, 2.0,
               True, False, "3")

    def test_top_n_none_is_rejected(self):
        # max_target_seqs=None means "use the default depth"; top_n has no such default.
        with self.assertRaisesRegex(ValueError, r"top_n must be a positive integer, got None"):
            LocalBlastSearcher("proteins", SPECIES_MAP, top_n=None)

    def setUp(self):
        which_patcher = patch("lverage.blast.shutil.which", side_effect=lambda path: f"/resolved/{path}")
        run_patcher = patch("lverage.blast.subprocess.run",
                            return_value=SimpleNamespace(stdout="database information"))
        which_patcher.start()
        run_patcher.start()
        self.addCleanup(which_patcher.stop)
        self.addCleanup(run_patcher.stop)

    def test_invalid_counts_raise_value_error_naming_parameter_and_value(self):
        for name in ("top_n", "max_target_seqs"):
            for value in self.INVALID:
                with self.subTest(name=name, value=value):
                    with self.assertRaises(ValueError) as raised:
                        LocalBlastSearcher("proteins", SPECIES_MAP, **{name: value})
                    message = str(raised.exception)
                    self.assertIn(name, message)
                    self.assertIn(repr(value), message)

    def test_smallest_valid_counts_are_accepted(self):
        searcher = LocalBlastSearcher("proteins", SPECIES_MAP, top_n=1, max_target_seqs=1)

        self.assertEqual((searcher.top_n, searcher.max_target_seqs), (1, 1))


if __name__ == "__main__":
    unittest.main()
