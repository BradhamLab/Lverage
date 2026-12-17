import unittest
import xml.etree.ElementTree as ET

from lverage.gui.bundle import Pfm
from lverage.gui.logo import COLOURS, logo_svg
from lverage.gui.theme import (
    CLASSIC, COLOURBLIND_SAFE, DARK_THEME, LIGHT_THEME, LOGO_SCHEMES, PALETTE,
    chart_palette, contrast_ratio, footer_html, load_logo_bytes, style_block, theme_flags)

PFM = Pfm({"A": [4, 1], "C": [3, 1], "G": [2, 1], "T": [1, 1]})


class ContrastTests(unittest.TestCase):
    def test_known_ratios(self):
        self.assertAlmostEqual(contrast_ratio("#000000", "#FFFFFF"), 21.0, places=2)
        self.assertAlmostEqual(contrast_ratio("#FFFFFF", "#FFFFFF"), 1.0, places=2)

    def test_themes_meet_wcag_aa(self):
        for name, theme in (("light", LIGHT_THEME), ("dark", DARK_THEME)):
            for background in ("backgroundColor", "secondaryBackgroundColor"):
                for foreground in ("textColor", "primaryColor"):
                    with self.subTest(theme=name, fg=foreground, bg=background):
                        ratio = contrast_ratio(theme[foreground], theme[background])
                        self.assertGreaterEqual(ratio, 4.5, f"{ratio:.2f}")

    def test_logo_palette_is_used(self):
        self.assertEqual(LIGHT_THEME["primaryColor"], PALETTE["teal"])
        self.assertEqual(DARK_THEME["primaryColor"], PALETTE["seafoam"])


class ChartPaletteTests(unittest.TestCase):
    SPECIES = ("fly", "frog", "mouse", "human")

    def test_species_colours_reach_three_to_one(self):
        for theme in ("light", "dark"):
            palette = chart_palette(theme)
            self.assertEqual(tuple(palette["species"]), self.SPECIES)
            for name, colour in palette["species"].items():
                with self.subTest(theme=theme, species=name):
                    self.assertGreaterEqual(contrast_ratio(colour, palette["bg"]), 3.0)

    def test_text_and_accent_are_readable(self):
        for theme in ("light", "dark"):
            palette = chart_palette(theme)
            self.assertGreaterEqual(contrast_ratio(palette["text"], palette["bg"]), 4.5)
            self.assertGreaterEqual(contrast_ratio(palette["muted"], palette["bg"]), 4.5)
            self.assertGreaterEqual(contrast_ratio(palette["accent"], palette["bg"]), 3.0)

    def test_species_colours_are_distinguishable(self):
        def rgb(colour):
            return [int(colour[i:i + 2], 16) for i in (1, 3, 5)]
        for theme in ("light", "dark"):
            colours = list(chart_palette(theme)["species"].values())
            for i, first in enumerate(colours):
                for second in colours[i + 1:]:
                    distance = sum((a - b) ** 2 for a, b in zip(rgb(first), rgb(second))) ** 0.5
                    with self.subTest(theme=theme, pair=(first, second)):
                        self.assertGreaterEqual(distance, 40)

    def test_background_follows_theme(self):
        self.assertEqual(chart_palette("light")["bg"], LIGHT_THEME["backgroundColor"])
        self.assertEqual(chart_palette("dark")["bg"], DARK_THEME["backgroundColor"])
        self.assertEqual(chart_palette(None)["bg"], LIGHT_THEME["backgroundColor"])
        self.assertEqual(chart_palette("bogus"), chart_palette("light"))

    def test_returns_a_copy(self):
        chart_palette("light")["species"]["fly"] = "#000000"
        self.assertNotEqual(chart_palette("light")["species"]["fly"], "#000000")


class FlagTests(unittest.TestCase):
    def test_flags_cover_light_and_dark(self):
        flags = theme_flags()
        pairs = dict(zip(flags[::2], flags[1::2]))
        self.assertEqual(len(pairs) * 2, len(flags))
        for mode, theme in (("light", LIGHT_THEME), ("dark", DARK_THEME)):
            for name, value in theme.items():
                self.assertEqual(pairs[f"--theme.{mode}.{name}"], value)
        self.assertTrue(all(key.startswith(("--theme.light.", "--theme.dark."))
                            for key in pairs))


class LogoSchemeTests(unittest.TestCase):
    def test_schemes(self):
        self.assertEqual(COLOURBLIND_SAFE, {"A": "#009E73", "C": "#0072B2",
                                            "G": "#E69F00", "T": "#D55E00"})
        self.assertEqual(CLASSIC, COLOURS)
        self.assertEqual(list(LOGO_SCHEMES), ["Colour-blind safe", "Classic"])

    def test_logo_default_unchanged_and_colors_applied(self):
        default = logo_svg(PFM)
        self.assertEqual(default, logo_svg(PFM, colors=COLOURS))
        custom = logo_svg(PFM, colors=COLOURBLIND_SAFE)
        ET.fromstring(custom)
        self.assertIn(COLOURBLIND_SAFE["A"], custom)
        self.assertNotIn(COLOURS["A"], custom)


class AssetAndFooterTests(unittest.TestCase):
    def test_logo_is_packaged(self):
        data = load_logo_bytes()
        self.assertIsNotNone(data)
        self.assertTrue(data.startswith(b"\xff\xd8"))

    def test_missing_logo_is_none(self):
        from unittest.mock import patch
        with patch("lverage.gui.theme.LOGO_ASSET", "assets/does_not_exist.jpg"):
            self.assertIsNone(load_logo_bytes())

    def test_footer_has_credits_and_safe_link(self):
        html = footer_html()
        for text in ("Bradham Lab, Boston University", "Cynthia A. Bradham",
                     "Anthony B. Garza", "Stephanie P. Hao", "Yeting Li", "Thomas Shin",
                     "Source code on GitHub"):
            self.assertIn(text, html)
        self.assertIn('href="https://github.com/BradhamLab/Lverage"', html)
        self.assertIn('rel="noopener noreferrer"', html)
        self.assertNotIn("@", html)

    def test_style_has_accessibility_media_queries(self):
        css = style_block()
        for rule in ("prefers-contrast: more", "forced-colors: active",
                     "prefers-reduced-motion: reduce"):
            self.assertIn(rule, css)


if __name__ == "__main__":
    unittest.main()
