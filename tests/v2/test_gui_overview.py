"""Tests for the overview data shaping and markup; these never import streamlit."""

import copy
import re
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

from lverage.cli import FULL_RESULT_HEADERS, RESULT_HEADERS
from lverage.gui import overview as ov
from lverage.gui import overview_svg as svg
from lverage.gui.bundle import Bundle, filter_numeric, load_bundle, numeric_extent
from lverage.gui.theme import chart_palette

FIXTURE = Path(__file__).parent / "fixtures" / "gui_bundle"
HOSTILE = '<script>alert(1)</script>&"\'$![x](u)*_`'
LIGHT = chart_palette("light")
DARK = chart_palette("dark")


def fixture(**changes):
    """Load the fixture bundle and apply ``changes`` to a deep copy."""
    bundle = copy.deepcopy(load_bundle(FIXTURE))
    for name, value in changes.items():
        setattr(bundle, name, value)
    return bundle


def make_rows(specs):
    """Build aligned compact and full rows from ``(gene, hit, family, key, name, ratio)``."""
    compact, full = [], []
    for gene, hit, family, key, name, ratio in specs:
        row = {h: "" for h in FULL_RESULT_HEADERS}
        row.update({"Gene": gene, "BLAST Hit ID": hit, "Query Pfam Name": family,
                    "Hit Pfam Name": family, "Global Alignment Identity Percent": "90",
                    "Motif Matrix ID": key, "Motif Name": name,
                    "JASPAR Tool DBD Identity Ratio": ratio,
                    "Motif PFM JSON": '{"A":[1],"C":[1],"G":[1],"T":[1]}'})
        full.append(row)
        compact.append({h: row[h] for h in RESULT_HEADERS})
    return compact, full


def synthetic(specs, genes=None, settings=None):
    compact, full = make_rows(specs)
    metadata = {"settings": settings if settings is not None
                else {"identity_threshold_ratio": 0.7}}
    if genes is not None:
        metadata["references"] = {"input_files": [{"gene": g} for g in genes]}
    return Bundle(path=Path("."), results=compact, result_columns=list(RESULT_HEADERS),
                  full_rows=full, full_columns=list(FULL_RESULT_HEADERS), metadata=metadata)


def texts(markup):
    return ["".join(e.itertext()) for e in ET.fromstring(markup).iter()]


class SpeciesTests(unittest.TestCase):
    def test_infer_species(self):
        self.assertEqual(ov.infer_species("fly_Jra"), "fly")
        self.assertEqual(ov.infer_species("FROG_pax6"), "frog")
        self.assertEqual(ov.infer_species("Mouse_Sox2"), "mouse")
        self.assertEqual(ov.infer_species("PAX6"), "human")
        self.assertEqual(ov.infer_species("flyfoo"), "human")

    def test_inferable(self):
        self.assertTrue(ov.species_inferable(["PAX6", "fly_ey"]))
        self.assertFalse(ov.species_inferable(["PAX6", "SOX2"]))
        self.assertFalse(ov.species_inferable([]))

    def test_prefix_map_is_one_constant(self):
        self.assertEqual(set(ov.SPECIES_PREFIXES.values()), {"fly", "frog", "mouse"})
        self.assertEqual(ov.SPECIES_ORDER, ("fly", "frog", "mouse", "human"))


class GeneOrderTests(unittest.TestCase):
    def test_input_files_order_with_motifless_gene(self):
        self.assertEqual(ov.gene_order(fixture()), ["GENE1", "GENE2", "GENE3"])

    def test_input_files_order_wins_over_table_order(self):
        bundle = synthetic([("B", "h1", "x", "M1", "m1", "0.9"),
                            ("A", "h2", "x", "M1", "m1", "0.9")], genes=["A", "B", "NONE"])
        self.assertEqual(ov.gene_order(bundle), ["A", "B", "NONE"])
        spokes = {s.gene: s for s in ov.gene_spokes(bundle)}
        self.assertEqual(spokes["NONE"].dots, [])
        self.assertEqual(spokes["NONE"].family, ov.NO_DBD)

    def test_fallback_to_full_then_compact_order(self):
        bundle = fixture()
        del bundle.metadata["references"]["input_files"]
        self.assertEqual(ov.gene_order(bundle), ["GENE1", "GENE2", "GENE3"])
        bundle.full_rows, bundle.full_columns = [], []
        self.assertEqual(ov.gene_order(bundle), ["GENE1", "GENE2"])

    def test_malformed_input_files_fall_back(self):
        for bad in ("x", [], [{"path": "p"}], [{"gene": 5}], ["GENE9"], [{"gene": " "}]):
            with self.subTest(bad=bad):
                bundle = fixture()
                bundle.metadata["references"]["input_files"] = bad
                self.assertEqual(ov.gene_order(bundle), ["GENE1", "GENE2", "GENE3"])
        bundle = fixture(metadata={"references": []})
        self.assertEqual(ov.gene_order(bundle), ["GENE1", "GENE2", "GENE3"])

    def test_table_genes_not_listed_are_appended(self):
        bundle = fixture()
        bundle.metadata["references"]["input_files"] = [{"gene": "GENE2"}]
        self.assertEqual(ov.gene_order(bundle), ["GENE2", "GENE1", "GENE3"])


class SpokeTests(unittest.TestCase):
    def test_fixture_spokes(self):
        spokes = {s.gene: s for s in ov.gene_spokes(fixture())}
        self.assertEqual(spokes["GENE1"].family, "zf-C2H2")
        self.assertEqual(spokes["GENE2"].family, "Homeobox + PAX")  # two query domains
        self.assertEqual(spokes["GENE2"].pfams, ["Homeobox", "PAX"])
        self.assertEqual(spokes["GENE3"].family, "Forkhead")
        self.assertEqual([s.rows for s in spokes.values()], [3, 2, 0])
        self.assertTrue(all(s.species is None for s in spokes.values()))

    def test_zero_motif_gene_is_present_without_dots(self):
        spokes = {s.gene: s for s in ov.gene_spokes(fixture())}
        self.assertEqual(spokes["GENE3"].dots, [])
        self.assertEqual(spokes["GENE3"].rows, 0)

    def test_dots_are_distinct_motifs_with_best_ratio_and_rows(self):
        spokes = {s.gene: s for s in ov.gene_spokes(fixture())}
        dots = {d.key: d for d in spokes["GENE1"].dots}
        self.assertEqual(sorted(dots), ["MA0001.1", "MA0002.2", "MA0003.1"])
        self.assertEqual(dots["MA0001.1"].ratio, 0.95)
        only = spokes["GENE2"].dots
        self.assertEqual(len(only), 1)
        self.assertEqual((only[0].key, only[0].rows, only[0].ratio), ("MA0004.1", 2, 0.9))

    def test_best_row_supplies_ratio_and_pfm(self):
        bundle = synthetic([("G", "h1", "x", "M1", "name", "0.6"),
                            ("G", "h2", "x", "M1", "name", "0.9"),
                            ("G", "h3", "x", "M1", "name", "")])
        bundle.results[1]["Motif PFM JSON"] = '{"best": true}'
        dot = ov.gene_spokes(bundle)[0].dots[0]
        self.assertEqual((dot.rows, dot.ratio, dot.pfm), (3, 0.9, '{"best": true}'))

    def test_matrix_id_is_the_key_and_name_the_label(self):
        specs = [("G", "h1", "x", "MA1", "PAX3", "0.9"), ("G", "h2", "x", "MA2", "PAX3", "0.8")]
        bundle = synthetic(specs)
        dots = ov.gene_spokes(bundle)[0].dots
        self.assertEqual([(d.key, d.label) for d in dots], [("MA1", "PAX3"), ("MA2", "PAX3")])

    def test_name_fallback_without_full_file(self):
        specs = [("G", "h1", "x", "MA1", "PAX3", "0.9"), ("G", "h2", "x", "MA2", "PAX3", "0.8")]
        bundle = synthetic(specs)
        bundle.full_rows, bundle.full_columns = [], []
        dots = ov.gene_spokes(bundle)[0].dots
        self.assertEqual([(d.key, d.label, d.rows) for d in dots], [("PAX3", "PAX3", 2)])

    def test_name_fallback_when_full_file_does_not_line_up(self):
        bundle = synthetic([("G", "h1", "x", "MA1", "PAX3", "0.9"),
                            ("G", "h2", "x", "MA2", "PAX3", "0.8")])
        bundle.results[0]["Gene"] = "OTHER"
        self.assertIsNone(ov.aligned_full_rows(bundle))
        bundle.results[0]["Gene"] = "G"
        self.assertIsNotNone(ov.aligned_full_rows(bundle))
        bundle.results.pop()
        self.assertIsNone(ov.aligned_full_rows(bundle))

    def test_families_are_grouped_by_first_gene_position(self):
        specs = [("A", "h1", "Homeobox", "M1", "m", "0.9"), ("B", "h2", "bZIP", "M2", "n", "0.9"),
                 ("C", "h3", "Homeobox", "M3", "o", "0.9"), ("D", "h4", "bZIP", "M4", "p", "0.9")]
        bundle = synthetic(specs, genes=["A", "B", "C", "D", "E"])
        self.assertEqual([s.gene for s in ov.gene_spokes(bundle)], ["A", "C", "B", "D", "E"])
        self.assertEqual(ov.gene_spokes(bundle)[-1].family, ov.NO_DBD)

    def test_compact_only_run_still_gives_spokes(self):
        bundle = fixture()
        bundle.full_rows, bundle.full_columns = [], []
        spokes = {s.gene: s for s in ov.gene_spokes(bundle)}
        self.assertEqual(spokes["GENE2"].family, "Homeobox + PAX")
        self.assertEqual(spokes["GENE3"].dots, [])
        self.assertEqual(spokes["GENE3"].family, ov.NO_DBD)  # no rows, so no domain known

    def test_top_motifs_rank_rows_then_ratio(self):
        bundle = synthetic([("G", "h1", "x", "A", "a", "0.5"), ("G", "h2", "x", "B", "b", "0.9"),
                            ("G", "h3", "x", "C", "c", "0.7"), ("G", "h4", "x", "C", "c", "0.7")])
        ranked = ov.top_motifs(ov.gene_spokes(bundle)[0])
        self.assertEqual([d.key for d in ranked], ["C", "B", "A"])
        self.assertEqual(len(ov.top_motifs(ov.gene_spokes(bundle)[0], 2)), 2)

    def test_blank_and_bad_ratios_do_not_crash(self):
        bundle = synthetic([("G", "h1", "x", "A", "a", ""), ("G", "h2", "x", "B", "b", "oops")])
        dots = ov.gene_spokes(bundle)[0].dots
        self.assertEqual([d.ratio for d in dots], [None, None])
        self.assertIn("n/a", svg.top_motifs_html(ov.gene_spokes(bundle)[0]))
        self.assertIn("n/a", svg.wheel_svg(ov.gene_spokes(bundle), LIGHT))

    def test_species_colouring_when_inferable(self):
        bundle = synthetic([("fly_A", "h1", "x", "M1", "m", "0.9"),
                            ("PAX6", "h2", "x", "M1", "m", "0.9")])
        self.assertEqual([s.species for s in ov.gene_spokes(bundle)], ["fly", "human"])

    def test_any_below_inner(self):
        self.assertFalse(ov.any_below_inner(ov.gene_spokes(fixture())))
        bundle = synthetic([("G", "h1", "x", "A", "a", "0.2")])
        self.assertTrue(ov.any_below_inner(ov.gene_spokes(bundle)))
        self.assertEqual(ov.total_motif_rows(fixture()), 5)


class LedgerTests(unittest.TestCase):
    def rows(self, ledger):
        return {r.gene: r for r in ledger.rows}

    def test_hit_based_counts_match_hand_computation(self):
        ledger = ov.gene_ledger(fixture())
        self.assertTrue(ledger.stages)
        self.assertEqual(ledger.threshold, 50.0)
        self.assertEqual([r.gene for r in ledger.rows], ["GENE1", "GENE2", "GENE3"])
        got = {g: (r.hits, r.dbd, r.identity, r.motif, r.rows)
               for g, r in self.rows(ledger).items()}
        self.assertEqual(got, {"GENE1": (5, 4, 3, 3, 3),
                               "GENE2": (1, 1, 1, 1, 2),   # one hit, two rows
                               "GENE3": (2, 1, 1, 0, 0)})

    def test_threshold_comes_from_metadata(self):
        bundle = fixture()
        bundle.metadata["settings"]["identity_threshold_ratio"] = 0.7
        ledger = ov.gene_ledger(bundle)
        self.assertEqual(ledger.threshold, 70.0)
        # Only g1a (88.5), g1b (70.0) pass 70; GENE3's 80 passes.
        self.assertEqual([r.identity for r in ledger.rows], [2, 1, 1])

    def test_threshold_is_inclusive(self):
        bundle = synthetic([("G", "h1", "x", "A", "a", "0.9")])
        bundle.full_rows[0]["Global Alignment Identity Percent"] = "70"
        self.assertEqual(ov.gene_ledger(bundle).rows[0].identity, 1)

    def test_missing_threshold_leaves_the_column_out(self):
        bundle = fixture()
        del bundle.metadata["settings"]
        ledger = ov.gene_ledger(bundle)
        self.assertIsNone(ledger.threshold)
        self.assertTrue(ledger.stages)
        self.assertTrue(any("no identity threshold" in n for n in ledger.notes))
        html = svg.ledger_html(ledger, LIGHT)
        self.assertNotIn("≥", html)
        self.assertIn("Motif</th>", html)
        self.assertIn("no identity threshold", html)

    def test_bad_threshold_values_count_as_missing(self):
        for bad in ("0.7", True, None, 7, -1, float("nan")):
            with self.subTest(bad=bad):
                bundle = fixture()
                bundle.metadata["settings"]["identity_threshold_ratio"] = bad
                self.assertIsNone(ov.identity_threshold_percent(bundle))

    def test_missing_full_file(self):
        bundle = fixture()
        bundle.full_rows, bundle.full_columns = [], []
        ledger = ov.gene_ledger(bundle)
        self.assertFalse(ledger.stages)
        self.assertEqual([r.rows for r in ledger.rows], [3, 2, 0])
        self.assertEqual([r.hits for r in ledger.rows], [None] * 3)
        self.assertIn("results_full.csv is missing or has no BLAST Hit ID column, so "
                      "per-stage counts are unavailable.", ledger.notes)
        html = svg.ledger_html(ledger, LIGHT)
        self.assertIn("per-stage counts are unavailable", html)
        self.assertNotIn("Attrition", html)
        self.assertIn("no motif", html)

    def test_full_file_without_hit_id_column(self):
        bundle = fixture()
        bundle.full_columns = [c for c in bundle.full_columns if c != "BLAST Hit ID"]
        self.assertFalse(ov.gene_ledger(bundle).stages)

    def test_blank_hit_ids_are_not_counted(self):
        bundle = fixture()
        for row in bundle.full_rows:
            row["BLAST Hit ID"] = ""
        self.assertEqual([r.hits for r in ov.gene_ledger(bundle).rows], [0, 0, 0])

    def test_species_column_only_when_inferable(self):
        self.assertFalse(ov.gene_ledger(fixture()).species)
        bundle = synthetic([("fly_A", "h1", "x", "A", "a", "0.9")])
        ledger = ov.gene_ledger(bundle)
        self.assertEqual(ledger.rows[0].species, "fly")
        self.assertIn("<th>Species</th>", svg.ledger_html(ledger, LIGHT))
        self.assertNotIn("<th>Species</th>", svg.ledger_html(ov.gene_ledger(fixture()), LIGHT))


class FlowTests(unittest.TestCase):
    def values(self, flow):
        return {(l.layer, l.source, l.target): l.value for l in flow.links}

    def test_fixture_flow_counts_distinct_hits(self):
        flow = ov.flow_links(fixture())
        self.assertFalse(flow.fallback)
        self.assertFalse(flow.species)
        self.assertEqual(flow.titles, ["Gene", "DBD family", "Motif"])
        self.assertEqual(self.values(flow), {
            (0, "GENE1", "zf-C2H2"): 3,
            (0, "GENE2", "Homeobox"): 1, (0, "GENE2", "PAX"): 1,  # one hit, two bands
            (1, "zf-C2H2", "MA0001.1"): 1, (1, "zf-C2H2", "MA0002.2"): 1,
            (1, "zf-C2H2", "MA0003.1"): 1,
            (1, "Homeobox", "MA0004.1"): 1, (1, "PAX", "MA0004.1"): 1})
        self.assertEqual(flow.layers[0], ["GENE1", "GENE2"])  # GENE3 has no motif rows

    def test_distinct_hits_not_rows(self):
        bundle = synthetic([("G", "h1", "x", "A", "a", "0.9"), ("G", "h1", "x", "B", "b", "0.9"),
                            ("G", "h2", "x", "A", "a", "0.9")])
        values = self.values(ov.flow_links(bundle))
        self.assertEqual(values[(0, "G", "x")], 2)
        self.assertEqual(values[(1, "x", "A")], 2)
        self.assertEqual(values[(1, "x", "B")], 1)

    def test_same_hit_id_in_different_genes_counts_twice(self):
        bundle = synthetic([("G1", "h1", "x", "A", "a", "0.9"), ("G2", "h1", "x", "A", "a", "0.9")])
        self.assertEqual(self.values(ov.flow_links(bundle))[(1, "x", "A")], 2)

    def test_top_ten_plus_other(self):
        specs = []
        for i in range(12):  # motif i has i + 1 rows
            for j in range(i + 1):
                specs.append(("G", f"h{i}_{j}", "x", f"M{i:02d}", f"name{i:02d}", "0.9"))
        flow = ov.flow_links(synthetic(specs))
        motifs = flow.layers[2]
        self.assertEqual(len(motifs), 11)
        self.assertIn(ov.OTHER_MOTIFS, motifs)
        shown = {m for m in motifs if m != ov.OTHER_MOTIFS}
        self.assertEqual(shown, {f"M{i:02d}" for i in range(2, 12)})
        values = self.values(flow)
        self.assertEqual(values[(1, "x", ov.OTHER_MOTIFS)], 1 + 2)  # M00 and M01
        self.assertEqual(flow.labels["M11"], "name11")

    def test_shared_names_are_told_apart_in_labels(self):
        bundle = synthetic([("G", "h1", "x", "MA1", "PAX3", "0.9"),
                            ("G", "h2", "x", "MA2", "PAX3", "0.9"),
                            ("G", "h3", "x", "MA3", "SOX2", "0.9")])
        flow = ov.flow_links(bundle)
        self.assertEqual(flow.labels, {"MA1": "PAX3 (MA1)", "MA2": "PAX3 (MA2)",
                                       "MA3": "SOX2"})

    def test_species_first_column_when_inferable(self):
        bundle = synthetic([("PAX6", "h1", "x", "A", "a", "0.9"),
                            ("mouse_M", "h2", "x", "A", "a", "0.9"),
                            ("fly_F", "h3", "x", "A", "a", "0.9"),
                            ("frog_R", "h4", "x", "A", "a", "0.9")])
        flow = ov.flow_links(bundle)
        self.assertTrue(flow.species)
        self.assertEqual(flow.titles[0], "Species")
        self.assertEqual(flow.layers[0], ["fly", "frog", "mouse", "human"])

    def test_row_count_fallback_without_full_file(self):
        bundle = synthetic([("G", "h1", "x", "A", "a", "0.9"), ("G", "h1", "x", "B", "b", "0.9")])
        self.assertEqual(self.values(ov.flow_links(bundle))[(0, "G", "x")], 1)  # one hit
        bundle.full_rows, bundle.full_columns = [], []
        flow = ov.flow_links(bundle)
        self.assertTrue(flow.fallback)
        self.assertEqual(self.values(flow)[(0, "G", "x")], 2)  # two rows

    def test_row_count_fallback_without_hit_id_column(self):
        bundle = fixture()
        bundle.full_columns = [c for c in bundle.full_columns if c != "BLAST Hit ID"]
        self.assertTrue(ov.flow_links(bundle).fallback)

    def test_row_count_fallback_when_full_file_does_not_line_up(self):
        bundle = fixture()
        bundle.results[0]["Motif Name"] = "changed"
        self.assertTrue(ov.flow_links(bundle).fallback)

    def test_blank_hit_id_counts_each_row_once(self):
        bundle = synthetic([("G", "", "x", "A", "a", "0.9"), ("G", "", "x", "A", "a", "0.9")])
        self.assertEqual(self.values(ov.flow_links(bundle))[(0, "G", "x")], 2)

    def test_no_motif_rows(self):
        bundle = fixture(results=[])
        for row in bundle.full_rows:
            row["Motif Matrix ID"] = ""
        flow = ov.flow_links(bundle)
        self.assertEqual(flow.links, [])
        self.assertIn("No motifs in this run", svg.flow_svg(flow, LIGHT))


class NumericRangeTests(unittest.TestCase):
    def test_range_filtering_on_the_fixture_full_file(self):
        rows = fixture().full_rows
        column = "Global Alignment Identity Percent"
        extents = {column: numeric_extent(rows, column)}
        self.assertEqual(extents[column], (40.0, 91.0))
        everything = list(range(len(rows)))
        self.assertEqual(filter_numeric(rows, everything, {column: (40.0, 91.0)}, extents),
                         everything)  # blank cells survive an untouched filter
        self.assertEqual(filter_numeric(rows, everything, {column: (75.0, 91.0)}, extents),
                         [0, 5, 6, 7])  # blank cells go once the range is narrowed
        self.assertEqual(filter_numeric(rows, everything, max_column="BLAST E-value",
                                        max_value=1e-9, max_extent=5e-4),
                         [0, 1, 5, 6, 7, 8])


class MarkupTests(unittest.TestCase):
    def hostile_bundle(self):
        bundle = synthetic([(HOSTILE, "h1", HOSTILE, HOSTILE, HOSTILE, "0.9"),
                            ("fly_X", "h2", "x", "M2", "ok", "0.9")],
                           genes=[HOSTILE, "fly_X", "fly_NONE"])
        return bundle

    def test_esc(self):
        self.assertEqual(svg.esc("<a&b>"), "&lt;a&amp;b&gt;")
        self.assertEqual(svg.esc('"\''), "&quot;&#39;".replace("&quot;", "&#34;"))
        out = svg.esc("$![x](u)*_`")
        for char in "$![]*_`":
            self.assertNotIn(char, out)

    def test_hostile_names_are_escaped_and_xml_is_valid(self):
        bundle = self.hostile_bundle()
        spokes = ov.gene_spokes(bundle)
        flow = ov.flow_links(bundle)
        ledger = ov.gene_ledger(bundle)
        for palette in (LIGHT, DARK):
            for name, markup in (
                    ("wheel", svg.wheel_svg(spokes, palette)),
                    ("flow", svg.flow_svg(flow, palette)),
                    ("ledger", svg.ledger_html(ledger, palette)),
                    ("inspector", svg.inspector_html(spokes[0])),
                    ("top", svg.top_motifs_html(spokes[0]))):
                with self.subTest(figure=name):
                    self.assertNotIn("<script", markup)
                    self.assertNotIn("![", markup)
                    self.assertNotIn("$", markup)
                    root = ET.fromstring(markup)  # raises if not well-formed
                    self.assertTrue(any(HOSTILE in "".join(e.itertext()) or
                                        any(HOSTILE in v for v in e.attrib.values())
                                        for e in root.iter()))

    def test_every_figure_is_wrapped_so_markdown_leaves_it_alone(self):
        spokes = ov.gene_spokes(fixture())
        for markup in (svg.wheel_svg(spokes, LIGHT), svg.flow_svg(ov.flow_links(fixture()), LIGHT),
                       svg.ledger_html(ov.gene_ledger(fixture()), LIGHT),
                       svg.inspector_html(spokes[0]), svg.top_motifs_html(spokes[0])):
            self.assertTrue(markup.startswith("<div"))
            self.assertNotIn("\n", markup)

    def test_wheel_is_responsive_and_has_ring_labels(self):
        markup = svg.wheel_svg(ov.gene_spokes(fixture()), LIGHT, total=3738)
        root = ET.fromstring(markup)
        element = root.find("{http://www.w3.org/2000/svg}svg")
        self.assertEqual(element.get("width"), "100%")
        self.assertIsNotNone(element.get("viewBox"))
        self.assertNotIn("px", element.get("width"))
        labels = [t.text for t in root.iter("{http://www.w3.org/2000/svg}text")]
        for ring in ("0.4", "0.6", "0.8", "1.0"):
            self.assertIn(ring, labels)
        self.assertIn("3,738", labels)
        self.assertIn("motif rows", labels)
        self.assertIn("tabular-nums", markup)

    def test_wheel_centre_defaults_to_row_count(self):
        markup = svg.wheel_svg(ov.gene_spokes(fixture()), LIGHT)
        self.assertIn(">5</text>", markup)

    def test_dashed_stub_for_zero_motif_genes_only(self):
        markup = svg.wheel_svg(ov.gene_spokes(fixture()), LIGHT)
        self.assertEqual(markup.count('class="stub"'), 1)
        self.assertEqual(markup.count("stroke-dasharray"), 1)
        stub = re.search(r'<line class="stub".*?</line>', markup).group(0)
        self.assertIn("GENE3", stub)
        self.assertIn("no motif", stub)

    def test_dot_tooltips_and_area_scale(self):
        bundle = synthetic([("G", "h1", "x", "A", "a", "0.9"), ("G", "h2", "x", "B", "b", "0.7"),
                            ("G", "h3", "x", "B", "b", "0.7"), ("G", "h4", "x", "B", "b", "0.7"),
                            ("G", "h5", "x", "B", "b", "0.7")])
        markup = svg.wheel_svg(ov.gene_spokes(bundle), LIGHT)
        self.assertIn("<title>G · a · 0.90 · 1 rows</title>", markup)
        self.assertIn("<title>G · b · 0.70 · 4 rows</title>", markup)
        radii = dict(zip(("b", "a"), [float(r) for r in re.findall(r'<circle cx="[^"]+" cy="[^"]+" r="([\d.]+)" fill="#', markup)]))
        self.assertAlmostEqual(radii["a"] / radii["b"], 0.5, places=1)  # area ~ rows

    def test_ratios_below_the_inner_circle_are_clamped(self):
        low = svg.wheel_svg(ov.gene_spokes(synthetic([("G", "h", "x", "A", "a", "0.1")])), LIGHT)
        edge = svg.wheel_svg(ov.gene_spokes(synthetic([("G", "h", "x", "A", "a", "0.4")])), LIGHT)
        position = lambda markup: re.search(r'<circle cx="([\d.]+)" cy="([\d.]+)" r="[\d.]+" fill="#', markup).groups()
        self.assertEqual(position(low), position(edge))

    def test_species_legend_only_when_inferable(self):
        species = svg.wheel_svg(ov.gene_spokes(self.hostile_bundle()), LIGHT)
        self.assertIn(LIGHT["species"]["fly"], species)
        self.assertIn(">fly</text>", species)
        plain = svg.wheel_svg(ov.gene_spokes(fixture()), LIGHT)
        for name in ("fly", "frog", "mouse", "human"):
            self.assertNotIn(f">{name}</text>", plain)
        for name in ("frog", "mouse", "human"):
            self.assertNotIn(LIGHT["species"][name], plain)

    def test_both_palettes_render_valid_xml(self):
        bundle = synthetic([("fly_A", "h1", "x", "A", "a", "0.9"),
                            ("frog_B", "h2", "y", "B", "b", "0.8"),
                            ("mouse_C", "h3", "x", "B", "b", "0.8"),
                            ("PAX6", "h4", "y", "A", "a", "0.8")])
        spokes = ov.gene_spokes(bundle)
        flow = ov.flow_links(bundle)
        ledger = ov.gene_ledger(bundle)
        for name, palette in (("light", LIGHT), ("dark", DARK)):
            for figure in (svg.wheel_svg(spokes, palette), svg.flow_svg(flow, palette),
                           svg.ledger_html(ledger, palette)):
                with self.subTest(theme=name):
                    ET.fromstring(figure)
                    self.assertIn(palette["species"]["fly"], figure + svg.ledger_html(ledger, palette))
            self.assertIn(palette["bg"], svg.wheel_svg(spokes, palette))
            self.assertIn(palette["bg"], svg.flow_svg(flow, palette))
        self.assertNotEqual(svg.wheel_svg(spokes, LIGHT), svg.wheel_svg(spokes, DARK))

    def test_empty_wheel(self):
        self.assertIn("No genes in this run", svg.wheel_svg([], LIGHT))

    def test_flow_orders_columns_and_puts_other_last(self):
        specs = []
        for i in range(12):
            for j in range(i + 1):
                specs.append(("fly_G" if i % 2 else "mouse_G", f"h{i}_{j}", "x", f"M{i:02d}",
                              f"name{i:02d}", "0.9"))
        flow = ov.flow_links(synthetic(specs))
        markup = svg.flow_svg(flow, LIGHT)
        root = ET.fromstring(markup)
        ns = "{http://www.w3.org/2000/svg}"
        pairs = [[part.text for part in t.findall(ns + "tspan")]
                 for t in root.iter(ns + "text")]
        pairs = [p for p in pairs if len(p) == 2]
        motifs = [p for p in pairs if p[0].startswith(("name", "other motifs"))]
        self.assertEqual(motifs[-1][0], "other motifs")
        counts = [int(p[1]) for p in motifs[:-1]]
        self.assertEqual(counts, sorted(counts, reverse=True))
        self.assertEqual([p[0] for p in pairs if p[0] in ("fly", "mouse")], ["fly", "mouse"])
        self.assertIn("BLAST hits", markup)
        self.assertIn("tabular-nums", markup)

    def test_flow_tooltips_follow_the_unit(self):
        bundle = fixture()
        hits = svg.flow_svg(ov.flow_links(bundle), LIGHT)
        self.assertIn("GENE1 → zf-C2H2 · 3 BLAST hits", hits)
        bundle.full_rows, bundle.full_columns = [], []
        rows = svg.flow_svg(ov.flow_links(bundle), LIGHT)
        self.assertIn("result rows", rows)

    def test_flow_with_gene_first_uses_one_colour(self):
        markup = svg.flow_svg(ov.flow_links(fixture()), LIGHT)
        bands = re.findall(r'<path d="[^"]+" fill="(#[0-9A-Fa-f]{6})"', markup)
        self.assertEqual(set(bands), {LIGHT["accent"]})

    def test_ledger_greys_zero_motif_genes_and_marks_them(self):
        html = svg.ledger_html(ov.gene_ledger(fixture()), LIGHT)
        ET.fromstring(html)
        rows = re.findall(r'<tr class="([^"]*)">(.*?)</tr>', html)
        self.assertEqual([r[0] for r in rows], ["", "", "lv-zero"])
        self.assertIn("(no motif)", rows[2][1])
        self.assertNotIn("(no motif)", rows[0][1] + rows[1][1])
        self.assertIn("≥50%", html)
        self.assertIn('class="lv-n"', html)

    def test_ledger_bars_have_a_tooltip_with_the_four_counts(self):
        html = svg.ledger_html(ov.gene_ledger(fixture()), LIGHT)
        self.assertIn("<title>Hits 5, DBD 4, ≥50% 3, Motif 3</title>", html)
        self.assertEqual(html.count("<svg"), 3)

    def test_ledger_bars_scale_to_the_genes_hits(self):
        html = svg.ledger_html(ov.gene_ledger(fixture()), LIGHT)
        first = re.findall(r'<rect x="0" y="[\d.]+" width="([\d.]+)"', html)[:4]
        self.assertEqual([float(w) for w in first], [84.0, 67.2, 50.4, 50.4])

    def test_inspector_and_top_motifs(self):
        spokes = {s.gene: s for s in ov.gene_spokes(fixture())}
        info = svg.inspector_html(spokes["GENE2"])
        self.assertIn("Homeobox, PAX", info)
        self.assertIn(">2</span> rows", info)
        self.assertIn(">1</span> distinct motifs", info)
        none = svg.inspector_html(spokes["GENE3"])
        self.assertIn("No motif for this gene", none)
        self.assertIn("Forkhead", none)
        self.assertEqual(svg.top_motifs_html(spokes["GENE3"]), "")
        table = svg.top_motifs_html(spokes["GENE1"])
        self.assertIn("MA0001.1", table)
        self.assertIn("0.95", table)


if __name__ == "__main__":
    unittest.main()
