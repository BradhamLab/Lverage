"""Tests for the All Results facet rail helpers (filters, counts, histograms, chips)."""

import re
import unittest

from lverage.gui import facets
from lverage.gui.bundle import NONE_LABEL, facet_value, filter_rows
from lverage.gui.facets import FilterSpec

ROWS = [
    {"Gene": "G1", "Ortholog Species": "Homo sapiens", "Hit Pfam Name": "zf", "Motif Matrix ID": "M1",
     "Global Alignment Identity Percent": "90", "BLAST E-value": "1e-30"},
    {"Gene": "G1", "Ortholog Species": "Mus musculus", "Hit Pfam Name": "zf", "Motif Matrix ID": "M2",
     "Global Alignment Identity Percent": "70", "BLAST E-value": "1e-10"},
    {"Gene": "G2", "Ortholog Species": "Homo sapiens", "Hit Pfam Name": "", "Motif Matrix ID": "M3",
     "Global Alignment Identity Percent": "50", "BLAST E-value": "1e-5"},
    {"Gene": "G3", "Ortholog Species": "", "Hit Pfam Name": "Homeobox", "Motif Matrix ID": "",
     "Global Alignment Identity Percent": "", "BLAST E-value": ""},
]


def spec(**changes):
    base = dict(motif_only=False, motif_column="Motif Matrix ID")
    base.update(changes)
    return FilterSpec(**base)


class FilterTests(unittest.TestCase):
    def test_empty_cells_are_listed_as_none(self):
        self.assertEqual(facet_value(ROWS[2], "Hit Pfam Name"), NONE_LABEL)
        self.assertEqual(facet_value({"x": "  "}, "x"), "(none)")
        self.assertEqual(facet_value({}, "x"), "(none)")

    def test_species_and_pfam_filters(self):
        self.assertEqual(filter_rows(ROWS, species={"Homo sapiens"},
                                     species_column="Ortholog Species"), [0, 2])
        self.assertEqual(filter_rows(ROWS, species={NONE_LABEL},
                                     species_column="Ortholog Species"), [3])
        self.assertEqual(filter_rows(ROWS, pfams={"zf", NONE_LABEL},
                                     pfam_column="Hit Pfam Name"), [0, 1, 2])
        self.assertEqual(filter_rows(ROWS, species=set(), species_column="Ortholog Species"),
                         [0, 1, 2, 3])                      # nothing ticked: no filter
        self.assertEqual(filter_rows(ROWS, species={"Homo sapiens"}), [0, 1, 2, 3])  # no column

    def test_filters_combine(self):
        s = spec(genes={"G1"}, species={"Homo sapiens"})
        self.assertEqual(facets.apply_filters(ROWS, s), [0])
        self.assertEqual(facets.apply_filters(ROWS, spec(motif_only=True)), [0, 1, 2])

    def test_ranges_and_evalue_limit(self):
        column = "Global Alignment Identity Percent"
        s = spec(ranges={column: (60.0, 90.0)}, extents={column: (50.0, 90.0)})
        self.assertEqual(facets.apply_filters(ROWS, s), [0, 1])
        s = spec(evalue_column="BLAST E-value", evalue_max=1e-9, evalue_extent=1e-5)
        self.assertEqual(facets.apply_filters(ROWS, s), [0, 1])
        s = spec(evalue_column="BLAST E-value", evalue_max=1e-5, evalue_extent=1e-5)
        self.assertEqual(facets.apply_filters(ROWS, s), [0, 1, 2, 3])   # at the maximum: off

    def test_circos_rows_limit(self):
        self.assertEqual(facets.apply_filters(ROWS, spec(circos_rows={1, 3})), [1, 3])

    def test_search_matches_nickname_or_gene(self):
        nick = {"G2": "Sox2 copy B"}
        s = spec(text="sox2", nicknames=nick)
        self.assertEqual(facets.apply_filters(ROWS, s), [2])
        s = spec(text="g2", column="Gene", nicknames=nick)
        self.assertEqual(facets.apply_filters(ROWS, s), [2])
        s = spec(text="sox2", column="Hit Pfam Name", nicknames=nick)
        self.assertEqual(facets.apply_filters(ROWS, s), [])


class CountTests(unittest.TestCase):
    def test_counts_leave_out_the_facets_own_filter(self):
        s = spec(genes={"G1"}, species={"Homo sapiens"})
        # Gene counts see the species filter but not the gene filter.
        genes = dict(facets.facet_options(ROWS, facets.apply_filters(ROWS, s, skip="gene"),
                                          "Gene", s.genes))
        self.assertEqual(genes, {"G1": 1, "G2": 1})
        species = dict(facets.facet_options(
            ROWS, facets.apply_filters(ROWS, s, skip="species"), "Ortholog Species", s.species))
        self.assertEqual(species, {"Homo sapiens": 1, "Mus musculus": 1})
        pfam = dict(facets.facet_options(
            ROWS, facets.apply_filters(ROWS, s, skip="pfam"), "Hit Pfam Name", s.pfams))
        self.assertEqual(pfam, {"zf": 1})

    def test_options_sorted_by_count_and_none_label(self):
        options = facets.facet_options(ROWS, [0, 1, 2, 3], "Hit Pfam Name")
        self.assertEqual(options, [("zf", 2), ("Homeobox", 1), (NONE_LABEL, 1)])

    def test_ticked_values_with_no_rows_stay_listed(self):
        options = facets.facet_options(ROWS, [0], "Gene", {"G3"})
        self.assertEqual(options, [("G1", 1), ("G3", 0)])

    def test_facet_values_sorted_with_none_last(self):
        self.assertEqual(facets.facet_values(ROWS, "Hit Pfam Name"),
                         ["Homeobox", "zf", NONE_LABEL])

    def test_top_ten_and_more_toggle(self):
        options = [(f"g{k:02d}", 30 - k) for k in range(15)]
        shown, hidden = facets.visible_options(options, set())
        self.assertEqual((len(shown), hidden), (10, 5))
        shown, hidden = facets.visible_options(options, {"g12"})      # a ticked one stays
        self.assertEqual((len(shown), hidden), (11, 4))
        self.assertIn(("g12", 18), shown)
        shown, hidden = facets.visible_options(options, set(), expanded=True)
        self.assertEqual((len(shown), hidden), (15, 0))
        self.assertEqual(facets.visible_options(options[:10], set())[1], 0)

    def test_bar_percent_and_row_html(self):
        self.assertEqual(facets.bar_percent(5, 10), 50.0)
        self.assertEqual(facets.bar_percent(0, 10), 0.0)
        self.assertEqual(facets.bar_percent(3, 0), 0.0)
        self.assertEqual(facets.bar_percent(30, 10), 100.0)
        html = facets.facet_row_html(1234, 2468)
        self.assertIn("width:50.0%", html)
        self.assertIn("1,234", html)


class HistogramTests(unittest.TestCase):
    def test_bins(self):
        counts = facets.histogram_bins([0, 5, 10, 10], 0, 10)
        self.assertEqual(len(counts), 20)
        self.assertEqual(sum(counts), 4)
        self.assertEqual((counts[0], counts[10], counts[19]), (1, 1, 2))   # max goes in the last

    def test_empty_input(self):
        self.assertEqual(facets.histogram_bins([], 0, 1), [0] * 20)
        self.assertEqual(facets.histogram_bins([None, "", "x", float("nan")], 0, 1), [0] * 20)

    def test_all_equal_values(self):
        counts = facets.histogram_bins([3, 3, 3], 3, 3)
        self.assertEqual(sum(counts), 3)
        self.assertEqual(counts[10], 3)

    def test_string_cells_and_out_of_range_values(self):
        counts = facets.histogram_bins(["1", "2.5", "99"], 0, 5)
        self.assertEqual(sum(counts), 2)

    def test_svg_colours_follow_the_chosen_range(self):
        counts = facets.histogram_bins([0, 10], 0, 10)
        svg = facets.histogram_svg(counts, 0, 10, (5, 10), "#111111", "#999999")
        self.assertTrue(svg.startswith("<svg"))
        self.assertNotIn("<text", svg)                            # no axes or labels
        self.assertEqual(len(re.findall("<rect", svg)), 20)
        rects = re.findall(r'<rect x="([\d.]+)"[^>]*fill="(#\w+)"', svg)
        self.assertEqual(rects[0][1], "#999999")                  # outside the range
        self.assertEqual(rects[-1][1], "#111111")                 # inside the range
        self.assertIn('height="34"', svg)

    def test_svg_for_empty_and_equal_input_is_valid(self):
        import xml.dom.minidom
        for counts, low, high in ((facets.histogram_bins([], 0, 1), 0, 1),
                                  (facets.histogram_bins([2, 2], 2, 2), 2, 2)):
            xml.dom.minidom.parseString(facets.histogram_svg(counts, low, high, None, "#1", "#2"))

    def test_bin_in_range(self):
        self.assertTrue(facets.bin_in_range(0, 0, 10, None))
        self.assertTrue(facets.bin_in_range(3, 5, 5, (5, 5)))     # all-equal data: always in
        self.assertFalse(facets.bin_in_range(0, 0, 10, (6, 10)))
        self.assertTrue(facets.bin_in_range(19, 0, 10, (6, 10)))


class ChipTests(unittest.TestCase):
    def test_range_chip_text(self):
        column = "Global Alignment Identity Percent"
        self.assertEqual(facets.range_chip_text(column, (70, 91), (40, 91)), "global ≥ 70%")
        self.assertEqual(facets.range_chip_text(column, (40, 80), (40, 91)), "global ≤ 80%")
        self.assertEqual(facets.range_chip_text(column, (50, 80), (40, 91)), "global 50–80%")
        self.assertIsNone(facets.range_chip_text(column, (40, 91), (40, 91)))
        self.assertEqual(facets.range_chip_text("JASPAR Tool DBD Identity Ratio", (0.6, 1.0),
                                                (0.5, 1.0)), "JASPAR IR ≥ 0.6")

    def test_chips_for_every_active_filter(self):
        column = "Global Alignment Identity Percent"
        s = spec(genes={"G1"}, species={"Homo sapiens"}, pfams={"zf"}, text=" abd ",
                 ranges={column: (70.0, 91.0)}, extents={column: (40.0, 91.0)},
                 evalue_column="BLAST E-value", evalue_max=1e-9, evalue_extent=1e-5)
        chips = facets.filter_chips(s, lambda g: "Nick " + g)
        self.assertEqual([c[:2] for c in chips], [
            ("gene", "G1"), ("species", "Homo sapiens"), ("pfam", "zf"),
            ("range", column), ("evalue", ""), ("search", "")])
        self.assertEqual([c[2] for c in chips], [
            "gene: Nick G1", "species: Homo sapiens", "pfam: zf", "global ≥ 70%",
            "E-value ≤ 1e-09", "search: abd"])

    def test_no_chips_without_filters(self):
        self.assertEqual(facets.filter_chips(spec()), [])
        column = "Global Alignment Identity Percent"
        s = spec(ranges={column: (40.0, 91.0)}, extents={column: (40.0, 91.0)})
        self.assertEqual(facets.filter_chips(s), [])


class CssTests(unittest.TestCase):
    def test_every_rule_is_scoped_to_the_results_tab(self):
        css = facets.results_css("#2A6470")
        self.assertIn("--lv-primary: #2A6470", css)
        body = re.sub(r"@media[^{]*\{", "", css.replace("<style>", "").replace("</style>", ""))
        selectors = re.findall(r"(?:^|[{}])\s*([^{}]+)\{", body)
        self.assertGreater(len(selectors), 20)
        for text in selectors:
            for part in text.split(","):
                self.assertTrue(part.strip().startswith(".st-key-lv-results"), part)


class BinEdgeTests(unittest.TestCase):
    def test_a_bin_that_only_touches_an_edge_is_outside(self):
        # 20 bins over 0..20: bin 5 is [5, 6) and bin 9 is [9, 10).
        self.assertFalse(facets.bin_in_range(5, 0, 20, (6, 20)))      # ends exactly at the low edge
        self.assertTrue(facets.bin_in_range(6, 0, 20, (6, 20)))
        self.assertFalse(facets.bin_in_range(10, 0, 20, (0, 10)))     # starts exactly at the high edge
        self.assertTrue(facets.bin_in_range(9, 0, 20, (0, 10)))
        self.assertTrue(facets.bin_in_range(5, 0, 20, (5.5, 5.6)))    # strictly inside one bin

    def test_a_single_chosen_value_lights_one_bin(self):
        lit = [p for p in range(20) if facets.bin_in_range(p, 0, 20, (6, 6))]
        self.assertEqual(lit, [6])
        self.assertEqual([p for p in range(20) if facets.bin_in_range(p, 0, 20, (20, 20))], [19])


if __name__ == "__main__":
    unittest.main()
