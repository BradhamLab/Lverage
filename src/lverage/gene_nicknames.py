"""Gene nicknames: reading and checking the user's file, and saving it with a run.

A nickname is a friendlier name shown instead of a gene's name (its FASTA file stem)
in the viewer and the HTML report. The result files keep the real gene names. This
module must not import streamlit.
"""

import csv
import io
from pathlib import Path

NICKNAMES_FILE = "gene_nicknames.csv"
MAX_NICKNAME_LENGTH = 60
HEADER = ("gene", "nickname")


class GeneNicknameError(ValueError):
    """The gene nickname file is unreadable or breaks a rule; the message names the line."""


def _has_control_characters(text):
    return any(ord(c) < 32 or ord(c) == 127 for c in text)


def _delimiter(text):
    """Return ``"\\t"`` if the first non-blank line has a tab, else a comma."""
    for line in text.splitlines():
        if line.strip():
            return "\t" if "\t" in line else ","
    return ","


def parse_gene_nicknames(path, genes):
    """Read and check a two-column gene nickname file.

    The file is CSV or TSV (the delimiter is detected from the first line) with one
    ``gene,nickname`` pair per line. A first line reading ``gene,nickname`` (any
    case) is a header. Genes not listed keep their own name.

    Parameters
    ----------
    path : str or pathlib.Path
        The nickname file; ``~`` is expanded.
    genes : iterable of str
        The run's genes (FASTA file stems); every listed gene must be one of them.

    Returns
    -------
    dict of str to str
        Nickname for each listed gene, in file order.

    Raises
    ------
    GeneNicknameError
        If the file cannot be read, has a line that is not two columns, lists an
        unknown or repeated gene, or has a nickname that is empty, longer than
        60 characters, has control characters, or repeats another ignoring case.
        Each message names the line.
    """
    path = Path(path).expanduser()
    try:
        text = path.read_text(encoding="utf-8-sig")
    except (OSError, UnicodeDecodeError) as error:
        raise GeneNicknameError(f"cannot read gene nicknames file {path}: {error}") from error
    known = set(genes)
    reader = csv.reader(io.StringIO(text, newline=""), delimiter=_delimiter(text))
    result, owner_of = {}, {}
    first = True
    for fields in reader:
        line = reader.line_num
        if not fields or all(not f.strip() for f in fields):
            continue
        if first:
            first = False
            if tuple(f.strip().lower() for f in fields) == HEADER:
                continue
        where = f"gene nicknames file {path}, line {line}"
        if len(fields) != 2:
            raise GeneNicknameError(
                f"{where}: expected 2 columns (gene, nickname), found {len(fields)}")
        gene, nickname = fields[0].strip(), fields[1].strip()
        if not gene:
            raise GeneNicknameError(f"{where}: the gene name is empty")
        if gene not in known:
            raise GeneNicknameError(f"{where}: {gene!r} is not one of the input genes")
        if gene in result:
            raise GeneNicknameError(f"{where}: gene {gene!r} is listed more than once")
        if not nickname:
            raise GeneNicknameError(f"{where}: the nickname for {gene!r} is empty")
        if len(nickname) > MAX_NICKNAME_LENGTH:
            raise GeneNicknameError(
                f"{where}: the nickname for {gene!r} is {len(nickname)} characters; "
                f"the limit is {MAX_NICKNAME_LENGTH}")
        if _has_control_characters(nickname):
            raise GeneNicknameError(
                f"{where}: the nickname for {gene!r} has control characters")
        for other_gene in known:
            if other_gene != gene and other_gene.casefold() == nickname.casefold():
                raise GeneNicknameError(
                    f"{where}: the nickname {nickname!r} is the name of another input "
                    f"gene ({other_gene!r}); a nickname must not look like a different gene")
        other = owner_of.get(nickname.casefold())
        if other is not None:
            raise GeneNicknameError(
                f"{where}: nickname {nickname!r} repeats the one for {other!r} "
                "(nicknames must be unique, ignoring case)")
        owner_of[nickname.casefold()] = gene
        result[gene] = nickname
    return result


def nicknames_csv_text(nicknames):
    """Return the normalised file text: a ``gene,nickname`` header, then one line per gene."""
    buffer = io.StringIO(newline="")
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerow(HEADER)
    for gene, nickname in nicknames.items():
        writer.writerow([gene, nickname])
    return buffer.getvalue()


def write_gene_nicknames(run_dir, nicknames):
    """Save the nicknames in a run folder as ``gene_nicknames.csv`` (UTF-8, atomically).

    Parameters
    ----------
    run_dir : str or pathlib.Path
        The run folder.
    nicknames : dict of str to str
        Nickname for each gene.

    Returns
    -------
    pathlib.Path
        The file written.
    """
    from .run_naming import write_text_atomically
    path = Path(run_dir) / NICKNAMES_FILE
    write_text_atomically(path, nicknames_csv_text(nicknames))
    return path


def clean_nicknames(value):
    """Return the usable ``{gene: nickname}`` pairs of a metadata value.

    Parameters
    ----------
    value : object
        The ``gene_nicknames`` entry of ``metadata.json``; anything but a mapping
        gives an empty result.

    Returns
    -------
    dict of str to str
        Entries whose gene and nickname are both non-blank strings.
    """
    if not isinstance(value, dict):
        return {}
    return {g: n.strip() for g, n in value.items()
            if isinstance(g, str) and g and isinstance(n, str) and n.strip()}


def display_name(gene, nicknames):
    """Return the nickname of a gene, or the gene itself if it has none.

    Parameters
    ----------
    gene : str
        The real gene name.
    nicknames : mapping of str to str, or None
        Nicknames by gene.

    Returns
    -------
    str
        The name to show.
    """
    if not nicknames:
        return gene
    return nicknames.get(gene) or gene
