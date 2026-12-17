import unittest
import xml.etree.ElementTree as ET
from unittest.mock import patch

from lverage.gui.bundle import Pfm
from lverage.gui.logo import COLOURS, logo_svg

try:
    import PIL  # noqa: F401
    HAS_PIL = True
except ImportError:
    HAS_PIL = False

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



@unittest.skipUnless(HAS_PIL, "Pillow not installed")
class PngFontFallbackTests(unittest.TestCase):
    def pfm(self):
        return Pfm(counts={"A": [10.0, 0.0], "C": [0.0, 10.0], "G": [0.0, 0.0], "T": [0.0, 0.0]})

    def render(self):
        from lverage.gui import logo
        with patch.dict(logo._GLYPHS, clear=True):
            return logo.circos_logo_png(self.pfm(), colors={"A": "#009E73", "C": "#0072B2",
                                                            "G": "#E69F00", "T": "#D55E00"})

    def assert_png(self, data):
        self.assertTrue(data.startswith(b"\x89PNG\r\n\x1a\n"))
        from PIL import Image
        import io
        image = Image.open(io.BytesIO(data))
        image.load()
        self.assertEqual(image.size[0], 72)

    def test_png_renders_when_no_listed_font_is_installed(self):
        from PIL import ImageFont
        with patch.object(ImageFont, "truetype", side_effect=OSError("cannot open resource")):
            self.assert_png(self.render())

    def test_png_renders_when_pillow_cannot_scale_its_default_font(self):
        from PIL import ImageFont
        real = ImageFont.load_default

        def load_default(size=None):
            if size is not None:
                raise TypeError("load_default() takes no arguments")
            return real()
        with patch.object(ImageFont, "truetype", side_effect=OSError("none")), \
                patch.object(ImageFont, "load_default", load_default):
            self.assert_png(self.render())

    def test_png_renders_when_text_drawing_fails_altogether(self):
        from PIL import ImageDraw
        with patch.object(ImageDraw.ImageDraw, "text", side_effect=OSError("no freetype")):
            self.assert_png(self.render())

if __name__ == "__main__":
    unittest.main()
