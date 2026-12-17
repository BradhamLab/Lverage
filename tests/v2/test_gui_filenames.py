"""Tests for safe download file names, MIME types and files handed back by the plot."""

import base64
import unittest

from lverage.gui import filenames
from lverage.gui.filenames import (
    MAX_FILENAME_LENGTH, csv_text_bytes, decode_component_file, safe_filename, safe_full_name)


class SafeFilenameTests(unittest.TestCase):
    def test_plain_names_are_kept(self):
        self.assertEqual(safe_filename("results_filtered", ".csv"), "results_filtered.csv")
        self.assertEqual(safe_filename("results_filtered", "csv"), "results_filtered.csv")
        self.assertEqual(safe_filename("a b-c.d", ".xlsx"), "a b-c.d.xlsx")

    def test_unsafe_characters_are_replaced(self):
        for bad in '\\/:*?"<>|\x00\x07\x1f\x7f':
            with self.subTest(bad=repr(bad)):
                name = safe_filename(f"a{bad}b", ".txt")
                self.assertEqual(name, "a_b.txt")

    def test_trailing_dots_and_spaces_are_stripped(self):
        self.assertEqual(safe_filename("name. . ", ".csv"), "name.csv")
        self.assertEqual(safe_filename("  lead", ".csv"), "lead.csv")

    def test_windows_reserved_names_are_prefixed(self):
        for stem in ("CON", "con", "Prn", "AUX", "nul", "COM1", "com9", "LPT1", "lpt9",
                     "CON.report", "nul.txt"):
            with self.subTest(stem=stem):
                self.assertTrue(safe_filename(stem, ".csv").startswith("_"))
        self.assertEqual(safe_filename("COM10", ".csv"), "COM10.csv")      # not reserved
        self.assertEqual(safe_filename("console", ".csv"), "console.csv")
        self.assertEqual(safe_full_name("CON.csv"), "_CON.csv")

    def test_length_is_capped_and_extension_kept(self):
        name = safe_filename("x" * 500, ".xlsx")
        self.assertEqual(len(name), MAX_FILENAME_LENGTH)
        self.assertTrue(name.endswith(".xlsx"))
        self.assertEqual(len(safe_filename("x" * 500, ".csv", max_length=20)), 20)

    def test_never_empty(self):
        for stem in ("", "   ", "...", "///", "\x00"):
            with self.subTest(stem=stem):
                self.assertTrue(safe_filename(stem, ".csv").endswith(".csv"))
                self.assertGreater(len(safe_filename(stem, ".csv")), len(".csv"))
        self.assertTrue(safe_filename("", ""))

    def test_full_name_splits_a_short_extension_only(self):
        self.assertEqual(safe_full_name("a:b.csv"), "a_b.csv")
        self.assertEqual(safe_full_name("no_extension"), "no_extension")
        self.assertEqual(safe_full_name("version 1.2 notes"), "version 1.2 notes")


class MimeTests(unittest.TestCase):
    def test_types(self):
        self.assertEqual(filenames.MIME_CSV, "text/csv")
        self.assertEqual(filenames.MIME_XLSX,
                         "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet")
        self.assertEqual(filenames.MIME_PNG, "image/png")
        self.assertEqual(filenames.MIME_SVG, "image/svg+xml")
        self.assertEqual(filenames.MIME_HTML, "text/html")
        self.assertEqual(filenames.MIME_TEXT, "text/plain")


class CsvBytesTests(unittest.TestCase):
    def test_bom_and_crlf(self):
        data = csv_text_bytes("a,b\n1,2\r\n3,é\n")
        self.assertTrue(data.startswith(b"\xef\xbb\xbf"))
        self.assertEqual(data.decode("utf-8-sig"), "a,b\r\n1,2\r\n3,é\r\n")
        self.assertNotIn(b"\n", data.replace(b"\r\n", b""))


class ComponentFileTests(unittest.TestCase):
    def value(self, **changes):
        base = {"name": "motif_x.png", "mime": "image/png",
                "b64": base64.b64encode(b"\x89PNGdata").decode(), "id": "1:a"}
        base.update(changes)
        return base

    def test_decodes_a_file(self):
        name, mime, data, ident = decode_component_file(self.value())
        self.assertEqual((name, mime, data, ident), ("motif_x.png", "image/png",
                                                      b"\x89PNGdata", "1:a"))

    def test_name_is_made_safe_and_mime_limited(self):
        name, mime, _, _ = decode_component_file(
            self.value(name="../a:b.svg", mime="text/x-evil"))
        self.assertEqual(name, ".._a_b.svg".lstrip("."))
        self.assertEqual(mime, "application/octet-stream")

    def test_bad_values_are_ignored(self):
        for bad in (None, "x", [], {}, self.value(b64=""), self.value(b64="!!notbase64!!"),
                    self.value(name=3), self.value(id=None)):
            with self.subTest(bad=bad):
                self.assertIsNone(decode_component_file(bad))

    def test_oversize_is_ignored(self):
        huge = "A" * (filenames.MAX_COMPONENT_FILE_BYTES * 4 // 3 + 100)
        self.assertIsNone(decode_component_file(self.value(b64=huge)))


class ReservedNameTests(unittest.TestCase):
    def test_more_reserved_device_names_are_prefixed(self):
        names = ["COM\u00b9", "com\u00b2", "COM\u00b3", "LPT\u00b9", "lpt\u00b2", "LPT\u00b3",
                 "CONIN$", "conout$", "CONOUT$", "con", "Nul", "COM1", "lpt9"]
        for name in names:
            for ext in ("", ".csv"):
                with self.subTest(name=name, ext=ext):
                    self.assertEqual(safe_filename(name, ext), "_" + name + ext)
        self.assertEqual(safe_filename("COM\u00b9.backup", ".txt"), "_COM\u00b9.backup.txt")

    def test_names_that_only_start_like_a_device_are_kept(self):
        for name in ("COM10", "CONIN", "CONOUT", "console", "COM"):
            self.assertEqual(safe_filename(name, ".csv"), name + ".csv")


if __name__ == "__main__":
    unittest.main()
