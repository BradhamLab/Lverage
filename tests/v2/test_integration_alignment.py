"""Real-tool run of the valid FASTA fixtures up to global alignment.

Skipped unless BLAST+ and PfamScan are on PATH and these environment
variables point at real data (for example on the SCC):

    LVERAGE_TEST_BLAST_DB     protein BLAST database prefix (makeblastdb -parse_seqids)
    LVERAGE_TEST_PFAM_DB      PfamScan database directory
    LVERAGE_TEST_SPECIES_MAP  species-name -> NCBI tax ID JSON file

Run with:

    python -m unittest tests.v2.test_integration_alignment -v
"""

import csv
import io
import math
import os
import shutil
import tempfile
import unittest
from contextlib import redirect_stderr
from pathlib import Path

from lverage.cli import RESULT_HEADERS, main


FIXTURES = Path(__file__).parent / "fixtures" / "fasta" / "valid"
ENVIRONMENT = ("LVERAGE_TEST_BLAST_DB", "LVERAGE_TEST_PFAM_DB", "LVERAGE_TEST_SPECIES_MAP")
EXECUTABLES = ("blastp", "blastdbcmd", "pfam_scan.pl")
MISSING = [name for name in ENVIRONMENT if not os.environ.get(name)] + [
    name for name in EXECUTABLES if shutil.which(name) is None
]


@unittest.skipUnless(not MISSING, "real-tool integration test needs: " + ", ".join(MISSING))
class RealToolAlignmentTests(unittest.TestCase):

    def test_valid_fixtures_reach_alignment_with_finite_identities(self):
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "bundle"
            stderr = io.StringIO()
            with redirect_stderr(stderr):
                code = main([
                    "--input-dir", str(FIXTURES),
                    "--blast-db", os.environ["LVERAGE_TEST_BLAST_DB"],
                    "--pfam-db", os.environ["LVERAGE_TEST_PFAM_DB"],
                    "--species-map", os.environ["LVERAGE_TEST_SPECIES_MAP"],
                    "--output-dir", str(output),
                    "--stop-after", "alignment",
                ])
            self.assertEqual(code, 0, stderr.getvalue())
            with (output / "errors.csv").open(encoding="utf-8", newline="") as handle:
                self.assertEqual(list(csv.DictReader(handle)), [])
            with (output / "results_full.csv").open(encoding="utf-8", newline="") as handle:
                rows = list(csv.DictReader(handle))
            with (output / "results.csv").open(encoding="utf-8", newline="") as handle:
                reader = csv.reader(handle)
                self.assertEqual(next(reader), RESULT_HEADERS)
                self.assertEqual(list(reader), [])
            for value in filter(None, (row["Global Alignment Identity Percent"] for row in rows)):
                number = float(value)
                self.assertTrue(math.isfinite(number) and 0 <= number <= 100, value)
            random_rows = [row for row in rows if row["Gene"] == "random_nucleotides"]
            self.assertTrue(random_rows)
            self.assertTrue(all(not row["Global Alignment Identity Percent"] for row in random_rows))


if __name__ == "__main__":
    unittest.main()
