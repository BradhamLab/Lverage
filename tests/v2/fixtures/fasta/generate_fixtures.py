"""Regenerate the FASTA input fixtures used by tests/v2/test_fasta_inputs.py.

Run from the repository root:

    python tests/v2/fixtures/fasta/generate_fixtures.py

The output is deterministic. Files are written as bytes so byte-order marks,
CRLF line endings, and invalid UTF-8 are preserved exactly; the sibling
.gitattributes marks every fixture as binary so Git never rewrites them.
"""

import gzip
from pathlib import Path
import random
import textwrap


ROOT = Path(__file__).resolve().parent
VALID = ROOT / "valid"
INVALID = ROOT / "invalid"

# A homeodomain-like protein. The stub domain scanner in the tests reports a
# Homeobox domain for any protein containing the WFQNRR signature.
PROTEIN = (
    "MSSPRRKRTAYTRYQLLELEKEFHFNRYLTRRRRIEIAHALCLTERQIKIWFQNRRMKWKKENKTSGPGTTGQ"
)
CODONS = {
    "A": "GCT", "C": "TGC", "D": "GAC", "E": "GAA", "F": "TTC", "G": "GGT",
    "H": "CAC", "I": "ATC", "K": "AAA", "L": "CTG", "M": "ATG", "N": "AAC",
    "P": "CCG", "Q": "CAG", "R": "CGT", "S": "TCT", "T": "ACC", "V": "GTT",
    "W": "TGG", "Y": "TAC",
}
UTR5 = "GCCGCCACC"
UTR3 = "TAAGCGGCCGC"
CODING = "".join(CODONS[residue] for residue in PROTEIN)
GENE = UTR5 + CODING + UTR3
APPLEDOUBLE = b"\x00\x05\x16\x07\x00\x02\x00\x00Mac OS X        " + b"\x00" * 40


def write(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data if isinstance(data, bytes) else data.encode("utf-8"))


def wrap(sequence, width=60):
    return "\n".join(textwrap.wrap(sequence, width))


def valid_fixtures():
    write(VALID / "single_record.fa", f">single_record\n{GENE}\n")
    second_fragment = UTR5 + "".join(CODONS[r] for r in "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEK") + UTR3
    write(VALID / "multi_fragment.fa",
          f">fragment_1\n{GENE}\n>fragment_2\n{second_fragment}\n")
    write(VALID / "lowercase.fa", f">lowercase\n{GENE.lower()}\n")
    # Ambiguity codes in the UTRs and one in a codon third position inside
    # the coding sequence (GCN still translates to alanine).
    ambiguous = "NRYSWKMBDHV" + UTR5 + CODING.replace("GCT", "GCN", 1) + UTR3 + "NNNNRY"
    write(VALID / "iupac_ambiguity.fa", f">iupac_ambiguity\n{ambiguous}\n")
    write(VALID / "wrapped_lines.fa", f">wrapped_lines\n{wrap(GENE, 60)}\n")
    generator = random.Random(20261122)
    random_dna = "".join(generator.choice("ACGT") for _ in range(1500))
    write(VALID / "random_nucleotides.fa", f">random_nucleotides\n{wrap(random_dna, 70)}\n")
    # Accepted encodings/line endings (an explicit rule; see the user guide).
    write(VALID / "utf8_bom.fa", b"\xef\xbb\xbf" + f">utf8_bom\n{GENE}\n".encode())
    write(VALID / "crlf_line_endings.fa",
          f">crlf_line_endings\r\n{wrap(GENE, 60)}\r\n".replace("\n", "\r\n")
          .replace("\r\r\n", "\r\n"))
    write(VALID / "leading_blank_lines.fa", f"\n\n>leading_blank_lines\n{GENE}\n")


def invalid_fixtures():
    write(INVALID / "empty.fa", b"")
    write(INVALID / "whitespace_only.fa", "   \n\n\t\n")
    write(INVALID / "header_only.fa", ">header_only\n")
    write(INVALID / "no_header.fa", f"{GENE}\n")
    write(INVALID / "text_before_header.fa", f"Exported from a lab notebook\n>gene\n{GENE}\n")
    write(INVALID / "random_letters.fa", ">random_letters\nQWERTYUIOPLKJHGFDSAZXCVBNM\n")
    write(INVALID / "protein.fa", f">protein\n{PROTEIN}\n")
    write(INVALID / "rna.fa", f">rna\n{GENE.replace('T', 'U')}\n")
    write(INVALID / "gaps_stops_digits.fa", f">gaps\nATG-CGT..ACG*\n>digits\n1 ATGCGT 7 ACGT\n")
    write(INVALID / "second_record_empty.fa", f">ok\n{GENE}\n>empty\n")
    write(INVALID / "not_utf8.fa", b">latin1\n\xe9\xff\xfeACGT\n")
    # Multi-file cases each live in their own directory.
    write(INVALID / "duplicate_stems" / "gene.fa", f">gene\n{GENE}\n")
    write(INVALID / "duplicate_stems" / "GENE.fasta", f">GENE\n{GENE}\n")
    write(INVALID / "no_fasta_files" / "README.txt", "Not a FASTA file.\n")
    write(INVALID / "no_fasta_files" / "gene.txt", f">gene\n{GENE}\n")
    write(INVALID / "compressed_only" / "gene.fa.gz",
          gzip.compress(f">gene\n{GENE}\n".encode(), mtime=0))
    write(VALID.parent / "mixed" / "plain.fa", f">plain\n{GENE}\n")
    write(VALID.parent / "mixed" / "archived.fasta.gz",
          gzip.compress(f">archived\n{GENE}\n".encode(), mtime=0))
    # macOS AppleDouble metadata files ("._" prefix, magic 00 05 16 07) that
    # appear after copying to non-Apple file systems or into tar archives.
    write(VALID.parent / "hidden" / "plain.fa", f">plain\n{GENE}\n")
    write(VALID.parent / "hidden" / "._plain.fa", APPLEDOUBLE)
    write(VALID.parent / "hidden" / "notes.txt", "Not a FASTA file.\n")
    write(INVALID / "hidden_only" / "._gene.fa", APPLEDOUBLE)


if __name__ == "__main__":
    valid_fixtures()
    invalid_fixtures()
    print(f"wrote fixtures under {ROOT}")
