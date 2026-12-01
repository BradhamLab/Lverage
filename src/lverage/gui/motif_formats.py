"""Motif matrix maths and file writers (no streamlit)."""

import math
import re

from .bundle import BASES

_ROW_COLUMNS = ("Motif Name", "Gene", "Ortholog Species")

# IUPAC codes for sets of bases, as used by Bio.motifs degenerate_consensus.
_IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "AC": "M", "AG": "R", "AT": "W", "CG": "S", "CT": "Y", "GT": "K",
    "ACG": "V", "ACT": "H", "AGT": "D", "CGT": "B", "ACGT": "N",
}


def probabilities(pfm):
    """Convert counts to per-position probabilities.

    Parameters
    ----------
    pfm : Pfm
        Matrix whose columns all have a positive total.

    Returns
    -------
    dict of str to list of float
        Probabilities for each base; every position sums to one.
    """
    totals = [sum(pfm.counts[b][i] for b in BASES) for i in range(pfm.width)]
    return {b: [pfm.counts[b][i] / totals[i] for i in range(pfm.width)] for b in BASES}


def information_content(pfm):
    """Compute the information content of each position.

    Parameters
    ----------
    pfm : Pfm
        Matrix whose columns all have a positive total.

    Returns
    -------
    list of float
        Bits per position, between 0 and 2.
    """
    probs = probabilities(pfm)
    result = []
    for i in range(pfm.width):
        total = 2.0 + sum(p * math.log2(p) for p in (probs[b][i] for b in BASES) if p > 0)
        result.append(min(2.0, max(0.0, total)))
    return result


def _number(value):
    """Format a count: whole numbers as integers, others as the shortest exact repr."""
    if float(value).is_integer():
        return str(int(value))
    return repr(float(value))


def _text(value):
    """Collapse all whitespace (including newlines and tabs) to single spaces."""
    return " ".join(str(value or "").split())


def to_meme(pfm, motif_id, name):
    """Write a MEME minimal-format motif.

    Parameters
    ----------
    pfm : Pfm
        The motif counts.
    motif_id : str
        Motif identifier; made safe as a single token.
    name : str
        Alternate name. Parts separated by ``|`` become whitespace-free tokens
        joined with ``|``, so the ``MOTIF`` line has at most three tokens.

    Returns
    -------
    str
        The MEME file text.
    """
    probs = probabilities(pfm)
    nsites = max(1, round(sum(pfm.counts[b][0] for b in BASES)))
    alt = "|".join(safe_identifier(part) for part in _text(name).split("|") if part.strip())
    lines = [
        "MEME version 4", "", "ALPHABET= ACGT", "", "strands: + -", "",
        "Background letter frequencies", "A 0.25 C 0.25 G 0.25 T 0.25", "",
        f"MOTIF {safe_identifier(motif_id)} {alt}".rstrip(),
        f"letter-probability matrix: alength= 4 w= {pfm.width} nsites= {nsites} E= 0",
    ]
    for i in range(pfm.width):
        lines.append(" " + " ".join(f"{probs[b][i]:.6f}" for b in BASES))
    return "\n".join(lines) + "\n"


def to_jaspar(pfm, motif_id, name):
    """Write a JASPAR-format count matrix.

    Parameters
    ----------
    pfm : Pfm
        The motif counts.
    motif_id : str
        Motif identifier.
    name : str
        Readable name; whitespace is normalised to single spaces.

    Returns
    -------
    str
        The JASPAR file text.
    """
    lines = [f">{_text(motif_id)}\t{_text(name)}"]
    for b in BASES:
        lines.append(f"{b}  [ " + " ".join(_number(v) for v in pfm.counts[b]) + " ]")
    return "\n".join(lines) + "\n"


def _consensus(column):
    """Degenerate consensus of one column, matching Bio.motifs (Cavener rules)."""
    ordered = sorted(BASES, key=lambda b: column[b], reverse=True)
    counts = [column[b] for b in ordered]
    if counts[0] > sum(counts[1:]) and counts[0] > 2 * counts[1]:
        key = ordered[0]
    elif 4 * sum(counts[:2]) > 3 * sum(counts):
        key = "".join(sorted(ordered[:2]))
    elif counts[3] == 0:
        key = "".join(sorted(ordered[:3]))
    else:
        key = "ACGT"
    return _IUPAC[key]


def to_transfac(pfm, motif_id, name):
    """Write a TRANSFAC-format count matrix with a degenerate consensus column.

    Parameters
    ----------
    pfm : Pfm
        The motif counts.
    motif_id : str
        Motif identifier.
    name : str
        Readable name; whitespace is normalised to single spaces.

    Returns
    -------
    str
        The TRANSFAC file text.
    """
    motif_id = _text(motif_id)
    lines = [f"AC  {motif_id}", "XX", f"ID  {motif_id}", "XX", f"DE  {_text(name)}", "XX",
             "P0      A      C      G      T"]
    for i in range(pfm.width):
        column = {b: pfm.counts[b][i] for b in BASES}
        counts = " ".join(f"{_number(column[b]):>6}" for b in BASES)
        lines.append(f"{i + 1:02d} {counts}      {_consensus(column)}")
    lines += ["XX", "//"]
    return "\n".join(lines) + "\n"


def to_matrix_csv(pfm):
    """Write the count matrix as CSV with one row per base.

    Parameters
    ----------
    pfm : Pfm
        The motif counts.

    Returns
    -------
    str
        CSV text with ``\\n`` line endings.
    """
    lines = ["base," + ",".join(str(i + 1) for i in range(pfm.width))]
    for b in BASES:
        lines.append(b + "," + ",".join(_number(v) for v in pfm.counts[b]))
    return "\n".join(lines) + "\n"


def safe_identifier(text):
    """Make text safe as a single token or file name part.

    Parameters
    ----------
    text : str or None
        Arbitrary text.

    Returns
    -------
    str
        The text with unsafe characters replaced by ``_``, or ``motif`` if
        nothing is left.
    """
    return re.sub(r"[^A-Za-z0-9._-]", "_", text or "").strip("_") or "motif"


def download_basename(row_index, row):
    """Build the file name stem for a row's downloads.

    Parameters
    ----------
    row_index : int
        Zero-based index of the row in ``results.csv``.
    row : dict
        The results row.

    Returns
    -------
    str
        ``<gene>_<motif>_row<n>`` with safe characters only.
    """
    return (f"{safe_identifier(row.get('Gene', ''))}_"
            f"{safe_identifier(row.get('Motif Name', ''))}_row{row_index + 1}")


def motif_id_for(row_index, row):
    """Build the motif identifier for a row.

    Parameters
    ----------
    row_index : int
        Zero-based index of the row in ``results.csv``.
    row : dict
        The results row.

    Returns
    -------
    str
        A safe identifier such as ``MA0001.1_row1``.
    """
    return safe_identifier(f"{row.get('Motif Name', '')}_row{row_index + 1}")


def motif_name_for(row):
    """Build a readable motif name from the row's name, gene and species.

    Parameters
    ----------
    row : dict
        The results row.

    Returns
    -------
    str
        Non-empty parts joined by `` | ``, each with whitespace normalised.
    """
    parts = [_text(row.get(c)) for c in _ROW_COLUMNS]
    return " | ".join(p for p in parts if p)
