"""Tests for the circos data shaping; these never import streamlit."""

import copy
import json
import unittest
from pathlib import Path

from lverage.cli import FULL_RESULT_HEADERS
from lverage.gui import circos as cc
from lverage.gui.bundle import load_bundle

FIXTURE = Path(__file__).parent / "fixtures" / "gui_bundle"
COMPONENT = Path(cc.__file__).with_name("circos_component")
PFM = '{"A":[10,0,0,5,1,1],"C":[0,10,0,5,1,1],"G":[0,0,10,0,1,8],"T":[0,0,0,0,7,0]}'


def fixture(**changes):
    bundle = copy.deepcopy(load_bundle(FIXTURE))
    for name, value in changes.items():
        setattr(bundle, name, value)
    return bundle


def row(gene, motif="", mid="", cls="", orf="orf1", hit="h1", ident="80", ratio="0.9",
        species="Homo sapiens", description="hit protein [Homo sapiens]"):
    r = {h: "" for h in FULL_RESULT_HEADERS}
    r.update({"Gene": gene, "ORF ID": orf, "BLAST Hit ID": hit, "BLAST Accession": hit,
              "BLAST Description": description, "Ortholog Species": species,
              "BLAST Identity Percent": "60", "Query Coverage Percent": "50",
              "Global Alignment Identity Percent": ident, "Motif Matrix ID": mid,
              "Motif Name": motif, "Motif Class": cls,
              "JASPAR Tool DBD Identity Ratio": ratio if mid else "",
              "Motif PFM JSON": PFM if mid else ""})
    return r


def species_bundle():
    rows = [
        row("PAX6", "PAX6", "MA0069.1", "Paired box factors", ident="95", ratio="1.0"),
        row("PAX6", "PAX6", "MA0069.1", "Paired box factors", hit="h2", ident="85"),
        row("PAX6", "Pax2", "MA0067.1", "Paired box factors", ident="75", ratio="0.8"),
        row("mouse_Pax6", "PAX6", "MA0069.1", "Paired box factors", ident="90"),
        row("fly_ey", "Pax2", "MA0067.1", "Paired box factors", ident="72"),
        row("fly_ey", hit="h9", ident="50"),
        row("frog_sox2", orf="o2", hit="", ident=""),
    ]
    return fixture(full_rows=rows, full_columns=list(FULL_RESULT_HEADERS), results=[],
                   metadata={"settings": {"identity_threshold_ratio": 0.7}})


class NamingTests(unittest.TestCase):
    def test_short_name_and_family(self):
        self.assertEqual(cc.short_name("mouse_Pax6"), "Pax6")
        self.assertEqual(cc.short_name("FLY_ey"), "ey")
        self.assertEqual(cc.short_name("PAX6"), "PAX6")
        self.assertEqual(cc.family_of("frog_pax6"), "PAX6")
        self.assertEqual(cc.family_of("fly_ey"), "EY")

    def test_describe_pin(self):
        self.assertEqual(cc.describe_pin("q:PAX6"), "gene PAX6")
        self.assertEqual(cc.describe_pin("L:fly|m:Pax2"), "species fly → motif Pax2")


class CircosDataTests(unittest.TestCase):
    def test_no_full_file_gives_none(self):
        self.assertIsNone(cc.circos_data(fixture(full_rows=[], full_columns=[])))

    def test_fixture_shape_and_json(self):
        data = cc.circos_data(load_bundle(FIXTURE))
        self.assertEqual(data["orgs"], ["human"])
        self.assertEqual([q["id"] for q in data["queries"]], ["GENE1", "GENE2", "GENE3"])
        gene3 = data["queries"][2]
        self.assertTrue(gene3["failed"])
        self.assertIn("threshold", gene3["reason"])
        self.assertEqual(sorted(l["m"] for l in data["links"]),
                         ["MA0001.1", "MA0002.2", "MA0003.1", "MA0004.1"])
        self.assertEqual(data["classOrder"], ["C2H2 zinc finger", "Homeodomain"])
        self.assertEqual(set(data["matrices"]), {"MA0001.1", "MA0002.2", "MA0003.1",
                                                 "MA0004.1"})
        json.loads(cc.data_json(data))

    def test_species_links_and_concordance(self):
        data = cc.circos_data(species_bundle())
        self.assertEqual(data["orgs"], ["human", "mouse", "frog", "fly"])
        self.assertEqual(data["species"]["fly"], "Drosophila melanogaster")
        self.assertEqual(data["threshold"], 70)
        link = [l for l in data["links"] if l["q"] == "PAX6" and l["m"] == "PAX6"][0]
        self.assertEqual(link["ident"], 95.0)
        self.assertEqual(link["jaspar"], 100.0)
        self.assertEqual(link["k"], 2)
        self.assertEqual(link["hit"], "hit protein")
        self.assertEqual([m["name"] for m in data["motifs"]], ["PAX6", "Pax2"])
        # mouse_Pax6 shares the PAX6 family; fly_ey has its own family, so no human match.
        self.assertEqual(data["vsHuman"]["mouse_Pax6"]["human"], "PAX6")
        self.assertEqual(data["vsHuman"]["mouse_Pax6"]["name"], 0.5)
        self.assertEqual(data["vsHuman"]["mouse_Pax6"]["cls"], 1.0)
        self.assertNotIn("fly_ey", data["vsHuman"])
        frog = [q for q in data["queries"] if q["id"] == "frog_sox2"][0]
        self.assertEqual((frog["failed"], frog["reason"]), (True, "no BLAST hit"))
        fly = [q for q in data["queries"] if q["id"] == "fly_ey"][0]
        self.assertEqual(fly["runs"]["orfs"], 1)
        self.assertEqual(fly["runs"]["best"], 72.0)

    def test_blank_class_and_missing_numbers(self):
        rows = [row("G1", "M1", "MA1.1", "", ident="", ratio="")]
        data = cc.circos_data(fixture(full_rows=rows, full_columns=list(FULL_RESULT_HEADERS)))
        self.assertEqual(data["classOrder"], [cc.UNCLASSIFIED])
        self.assertIsNone(data["links"][0]["ident"])
        self.assertIsNone(data["links"][0]["jaspar"])
        json.loads(cc.data_json(data))

    def test_bad_pfm_is_skipped(self):
        rows = [row("G1", "M1", "MA1.1", "C")]
        rows[0]["Motif PFM JSON"] = "not json"
        data = cc.circos_data(fixture(full_rows=rows, full_columns=list(FULL_RESULT_HEADERS)))
        self.assertEqual(data["matrices"], {})
        self.assertEqual(len(data["links"]), 1)


class SelectionTests(unittest.TestCase):
    def setUp(self):
        self.rows = species_bundle().full_rows

    def test_empty(self):
        self.assertEqual(cc.selection_indices(self.rows, []), [])
        self.assertEqual(cc.selection_indices(self.rows, ["", None]), [])

    def test_gene_includes_rows_without_motif(self):
        self.assertEqual(cc.selection_indices(self.rows, ["q:fly_ey"]), [4, 5])

    def test_motif_class_and_species(self):
        self.assertEqual(cc.selection_indices(self.rows, ["m:Pax2"]), [2, 4])
        self.assertEqual(cc.selection_indices(self.rows, ["R:Paired box factors"]),
                         [0, 1, 2, 3, 4])
        self.assertEqual(cc.selection_indices(self.rows, ["L:fly"]), [4, 5])

    def test_ribbon_needs_both_ends(self):
        self.assertEqual(cc.selection_indices(self.rows, ["q:PAX6|m:Pax2"]), [2])
        self.assertEqual(cc.selection_indices(self.rows, ["L:human|R:Paired box factors"]),
                         [0, 1, 2])

    def test_pins_are_a_union_in_file_order(self):
        self.assertEqual(cc.selection_indices(self.rows, ["m:Pax2", "q:mouse_Pax6"]),
                         [2, 3, 4])

    def test_class_pin_uses_class_map_for_rows_without_class(self):
        compact = [{"Gene": "PAX6", "Motif Name": "Pax2"}, {"Gene": "PAX6", "Motif Name": ""}]
        classes = cc.motif_classes(self.rows)
        self.assertEqual(classes["Pax2"], "Paired box factors")
        self.assertEqual(cc.selection_indices(compact, ["R:Paired box factors"], classes), [0])
        self.assertEqual(cc.selection_indices(compact, ["R:Paired box factors"]), [])

    def test_unknown_pin_matches_nothing(self):
        self.assertEqual(cc.selection_indices(self.rows, ["x:PAX6"]), [])


class ComponentFilesTests(unittest.TestCase):
    def test_files_exist_and_data_comes_from_bridge(self):
        for name in ("index.html", "bridge.js", "circos.js"):
            self.assertTrue((COMPONENT / name).is_file(), name)
        script = (COMPONENT / "circos.js").read_text(encoding="utf-8")
        self.assertTrue(script.startswith("const D = window.LV_DATA;"))
        self.assertIn("window.lvEmit", script)
        self.assertIn('src="bridge.js"', (COMPONENT / "index.html").read_text(encoding="utf-8"))



class CircosLogoTests(unittest.TestCase):
    def test_logo_matches_circos_layout_and_colours(self):
        from lverage.gui.bundle import parse_pfm
        from lverage.gui.logo import circos_logo_svg
        from lverage.gui.theme import DARK_LOGO_SCHEMES, logo_colours_for
        svg = circos_logo_svg(parse_pfm(PFM), colors={"A": "#111111", "C": "#222222",
                                                      "G": "#333333", "T": "#444444"})
        self.assertIn('viewBox="0 0 6 2"', svg)
        self.assertIn('preserveAspectRatio="none"', svg)
        self.assertIn('height="110"', svg)
        self.assertIn('fill="#333333"', svg)
        dark = logo_colours_for("Colour-blind safe", "dark")
        self.assertEqual(dark, DARK_LOGO_SCHEMES["Colour-blind safe"])
        self.assertEqual(logo_colours_for("Classic", "dark"), logo_colours_for("Classic", "light"))


class DescribePinNicknameTests(unittest.TestCase):
    def test_a_locked_gene_is_shown_by_its_nickname(self):
        names = {"GENE1": "Sox2 copy B"}
        self.assertEqual(cc.describe_pin("q:GENE1", names), "gene Sox2 copy B")
        self.assertEqual(cc.describe_pin("q:GENE2", names), "gene GENE2")
        self.assertEqual(cc.describe_pin("q:GENE1"), "gene GENE1")
        self.assertEqual(cc.describe_pin("m:MA0001", names), "motif MA0001")
        ribbon = cc.describe_pin("q:GENE1" + cc.RIBBON_SEP + "R:bHLH", names)
        self.assertEqual(ribbon, "gene Sox2 copy B \u2192 class bHLH")


if __name__ == "__main__":
    unittest.main()


class ThemeFlagsTests(unittest.TestCase):
    def test_launch_flags_define_both_themes_and_no_server_wide_switch_remains(self):
        from lverage.gui import theme
        flags = theme.theme_flags()
        for mode, values in (("light", theme.LIGHT_THEME), ("dark", theme.DARK_THEME)):
            for name, value in values.items():
                at = flags.index(f"--theme.{mode}.{name}")
                self.assertEqual(flags[at + 1], value)
        self.assertFalse(hasattr(theme, "theme_options"))   # one browser's choice never changes the server
