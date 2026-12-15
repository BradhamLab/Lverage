import csv
import io
import unittest
from xml.etree import ElementTree
import zipfile

from Bio import motifs

from lverage.gui.bundle import Pfm, parse_pfm
from lverage.gui.motif_formats import (
    _consensus, download_basename, information_content, motif_name_for, probabilities,
    safe_identifier, to_jaspar, to_matrix_csv, to_matrix_xlsx, to_meme, to_transfac)

_NS = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}


def read_xlsx(data):
    """Read the single sheet of a workbook back as rows of strings and floats."""
    with zipfile.ZipFile(io.BytesIO(data)) as archive:
        root = ElementTree.fromstring(archive.read("xl/worksheets/sheet1.xml"))
    rows = []
    for row in root.iterfind(".//m:row", _NS):
        values = []
        for cell in row.iterfind("m:c", _NS):
            if cell.get("t") == "inlineStr":
                values.append(cell.find("m:is/m:t", _NS).text)
            else:
                values.append(float(cell.find("m:v", _NS).text))
        rows.append(values)
    return rows


PFM = parse_pfm('{"A":[12.0,1,0],"C":[0,2,1.5],"G":[1,9,0],"T":[0,1,12]}')


class MathTests(unittest.TestCase):
    def test_probabilities_sum_to_one(self):
        probs = probabilities(PFM)
        for i in range(PFM.width):
            self.assertAlmostEqual(sum(probs[b][i] for b in "ACGT"), 1.0)

    def test_information_content(self):
        pfm = Pfm({"A": [5, 1], "C": [0, 1], "G": [0, 1], "T": [0, 1]})
        ic = information_content(pfm)
        self.assertAlmostEqual(ic[0], 2.0)
        self.assertAlmostEqual(ic[1], 0.0)
        for v in information_content(PFM):
            self.assertTrue(0 <= v <= 2)


class RoundTripTests(unittest.TestCase):
    def test_meme(self):
        # Biopython rounds counts to whole sites, so use equal whole-number totals.
        pfm = parse_pfm('{"A":[12,1,0],"C":[0,2,1],"G":[1,9,0],"T":[0,1,12]}')
        motif = motifs.parse(io.StringIO(to_meme(pfm, "M1", "name | G")), "minimal")[0]
        probs = probabilities(pfm)
        for b in "ACGT":
            for got, want in zip(motif.pwm[b], probs[b]):
                self.assertAlmostEqual(got, want, places=5)

    def test_jaspar(self):
        motif = motifs.parse(io.StringIO(to_jaspar(PFM, "M1", "name")), "jaspar")[0]
        for b in "ACGT":
            self.assertEqual([float(x) for x in motif.counts[b]], PFM.counts[b])

    def test_transfac(self):
        motif = motifs.parse(io.StringIO(to_transfac(PFM, "M1", "name")), "transfac")[0]
        for b in "ACGT":
            self.assertEqual([float(x) for x in motif.counts[b]], PFM.counts[b])

    def test_matrix_csv(self):
        rows = list(csv.reader(io.StringIO(to_matrix_csv(PFM))))
        self.assertEqual(rows[0], ["base", "1", "2", "3"])
        for row in rows[1:]:
            self.assertEqual([float(x) for x in row[1:]], PFM.counts[row[0]])
        self.assertNotIn("\r", to_matrix_csv(PFM))

    def test_matrix_xlsx(self):
        data = to_matrix_xlsx(PFM)
        with zipfile.ZipFile(io.BytesIO(data)) as archive:
            self.assertIsNone(archive.testzip())
            self.assertIn("[Content_Types].xml", archive.namelist())
            self.assertIn('name="Matrix"', archive.read("xl/workbook.xml").decode())
        rows = read_xlsx(data)
        self.assertEqual(rows[0], ["base", 1.0, 2.0, 3.0])
        self.assertEqual([r[0] for r in rows[1:]], ["A", "C", "G", "T"])
        for row in rows[1:]:
            self.assertEqual(row[1:], PFM.counts[row[0]])
        self.assertEqual(data, to_matrix_xlsx(PFM))

    def test_matrix_xlsx_wide_motif_columns(self):
        width = 30
        pfm = Pfm({b: [1.0] * width for b in "ACGT"})
        with zipfile.ZipFile(io.BytesIO(to_matrix_xlsx(pfm))) as archive:
            sheet = archive.read("xl/worksheets/sheet1.xml").decode()
        self.assertIn('r="Z1"', sheet)
        self.assertIn('r="AE1"', sheet)
        self.assertEqual(len(read_xlsx(to_matrix_xlsx(pfm))[0]), width + 1)


class FormatFixTests(unittest.TestCase):
    def test_meme_motif_line_has_three_tokens(self):
        row = {"Motif Name": "MA0001.1", "Gene": "G 1", "Ortholog Species": "Homo sapiens"}
        text = to_meme(PFM, "MA0001.1_row1", motif_name_for(row))
        line = [x for x in text.splitlines() if x.startswith("MOTIF")][0]
        self.assertEqual(len(line.split()), 3)
        self.assertEqual(line.split()[2], "MA0001.1|G_1|Homo_sapiens")
        self.assertEqual(len(motifs.parse(io.StringIO(text), "minimal")), 1)

    def test_newlines_and_tabs_in_species(self):
        row = {"Motif Name": "MA1", "Gene": "G", "Ortholog Species": "Homo\nsapiens\tx"}
        name = motif_name_for(row)
        self.assertEqual(name, "MA1 | G | Homo sapiens x")
        pfm = parse_pfm('{"A":[12,1,0],"C":[0,2,1],"G":[1,9,0],"T":[0,1,12]}')
        for writer, fmt in ((to_jaspar, "jaspar"), (to_transfac, "transfac"),
                            (to_meme, "minimal")):
            with self.subTest(fmt=fmt):
                motif = motifs.parse(io.StringIO(writer(pfm, "M1", name)), fmt)[0]
                got = motif.counts if fmt != "minimal" else motif.pwm
                self.assertEqual(motif.length, 3)
                if fmt != "minimal":
                    for b in "ACGT":
                        self.assertEqual([float(x) for x in got[b]], pfm.counts[b])

    def test_transfac_consensus_matches_biopython(self):
        columns = [
            (3, 3, 0, 0), (10, 0, 0, 0), (5, 3, 1, 1), (4, 3, 2, 1), (1, 1, 1, 1),
            (6, 1, 1, 0), (0, 0, 7, 3), (2, 2, 2, 0), (8, 4, 0, 0), (1, 5, 5, 1),
        ]
        counts = {b: [c[i] for c in columns] for i, b in enumerate("ACGT")}
        expected = str(motifs.Motif(alphabet="ACGT", counts=counts).degenerate_consensus)
        got = "".join(_consensus(dict(zip("ACGT", c))) for c in columns)
        self.assertEqual(got, expected)
        self.assertEqual(_consensus({"A": 3, "C": 3, "G": 0, "T": 0}), "M")

    def test_transfac_has_xx_before_matrix(self):
        lines = to_transfac(PFM, "M1", "name").splitlines()
        self.assertEqual(lines[lines.index("DE  name") + 1], "XX")
        self.assertTrue(lines[lines.index("DE  name") + 2].startswith("P0"))

    def test_small_counts_round_trip(self):
        pfm = Pfm({"A": [0.0003, 0.0001], "C": [0.0002, 0.0004],
                   "G": [0.0001, 0.0001], "T": [0.0004, 0.0002]})
        rows = list(csv.reader(io.StringIO(to_matrix_csv(pfm))))
        for row in rows[1:]:
            self.assertEqual([float(x) for x in row[1:]], pfm.counts[row[0]])
        motif = motifs.parse(io.StringIO(to_jaspar(pfm, "M1", "n")), "jaspar")[0]
        for b in "ACGT":
            self.assertEqual([float(x) for x in motif.counts[b]], pfm.counts[b])

    def test_exact_numbers_round_trip(self):
        for value in (12.3456789, 1e-05, 123456.7891234):
            with self.subTest(value=value):
                pfm = Pfm({"A": [value, 1.0], "C": [1.0, 1.0],
                           "G": [1.0, 1.0], "T": [1.0, 1.0]})
                rows = list(csv.reader(io.StringIO(to_matrix_csv(pfm))))
                self.assertEqual([float(x) for x in rows[1][1:]], pfm.counts["A"])
                for write, fmt in ((to_jaspar, "jaspar"), (to_transfac, "transfac")):
                    motif = motifs.parse(io.StringIO(write(pfm, "M1", "n")), fmt)[0]
                    self.assertEqual([float(x) for x in motif.counts["A"]], pfm.counts["A"])

    def test_whole_numbers_stay_integers(self):
        self.assertIn("A  [ 12 1 0 ]", to_jaspar(parse_pfm(
            '{"A":[12.0,1,0],"C":[0,2,1],"G":[1,9,0],"T":[0,1,12]}'), "M1", "n"))

    def test_meme_nsites_at_least_one(self):
        pfm = Pfm({"A": [0.2, 0.1], "C": [0.1, 0.1], "G": [0.05, 0.1], "T": [0.05, 0.1]})
        self.assertIn("nsites= 1 ", to_meme(pfm, "M1", "n"))


class NamingTests(unittest.TestCase):
    def test_safe_identifier(self):
        self.assertEqual(safe_identifier("a b/c"), "a_b_c")
        self.assertEqual(safe_identifier("  "), "motif")
        self.assertEqual(safe_identifier(""), "motif")
        self.assertEqual(safe_identifier("/x/"), "x")
        self.assertEqual(safe_identifier("MA0001.1-x"), "MA0001.1-x")

    def test_download_basename(self):
        row = {"Gene": "G 1", "Motif Name": "MA0001.1"}
        self.assertEqual(download_basename(0, row), "G_1_MA0001.1_row1")


if __name__ == "__main__":
    unittest.main()
