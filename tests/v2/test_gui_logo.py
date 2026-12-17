import unittest
import xml.etree.ElementTree as ET

from lverage.gui.bundle import Pfm
from lverage.gui.logo import COLOURS, logo_svg

NS = "{http://www.w3.org/2000/svg}"


class LogoTests(unittest.TestCase):
    def test_responsive_option(self):
        pfm = Pfm({"A": [5, 1, 3], "C": [0, 1, 0], "G": [0, 1, 0], "T": [0, 1, 0]})
        fixed = ET.fromstring(logo_svg(pfm))
        self.assertNotEqual(fixed.get("width"), "100%")
        fluid = ET.fromstring(logo_svg(pfm, max_height=150))
        self.assertEqual(fluid.get("width"), "100%")
        self.assertIn("max-height:150px", fluid.get("style"))
        self.assertIn("display:block", fluid.get("style"))
        self.assertIsNone(fixed.get("style"))
        self.assertIsNotNone(fluid.get("viewBox"))

    def test_stacks_and_full_height(self):
        pfm = Pfm({"A": [5, 1, 3], "C": [0, 1, 0], "G": [0, 1, 0], "T": [0, 1, 0]})
        svg = logo_svg(pfm, height=200)
        root = ET.fromstring(svg)
        groups = [g for g in root.iter(NS + "g")]
        self.assertEqual(len(groups), 3)
        letters = list(groups[0].iter(NS + "text"))
        self.assertEqual(len(letters), 1)
        self.assertAlmostEqual(float(letters[0].get("data-height")), 200.0, places=1)
        self.assertEqual(len(list(groups[1].iter(NS + "text"))), 0)
        self.assertIn(COLOURS["A"], svg)

    def test_all_colours(self):
        pfm = Pfm({"A": [4], "C": [3], "G": [2], "T": [1]})
        svg = logo_svg(pfm)
        for colour in COLOURS.values():
            self.assertIn(colour, svg)
        ET.fromstring(svg)

    def test_partial_colour_mapping_falls_back_per_base(self):
        pfm = Pfm({"A": [4], "C": [3], "G": [2], "T": [1]})
        svg = logo_svg(pfm, colors={"A": "#123456"})
        self.assertIn("#123456", svg)
        for base in "CGT":
            self.assertIn(COLOURS[base], svg)
        self.assertNotIn(COLOURS["A"], svg)


if __name__ == "__main__":
    unittest.main()
