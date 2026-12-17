"""Load a Lverage output folder for the read-only viewer (no streamlit)."""

import csv
from dataclasses import dataclass, field
import json
import math
from pathlib import Path

from lverage.cli import ERROR_HEADERS, FULL_RESULT_HEADERS, RESULT_HEADERS
from lverage.gene_nicknames import clean_nicknames, display_name  # noqa: F401 (re-exported)

EXPECTED_FILES = ("results.csv", "errors.csv", "metadata.json")
PFM_COLUMN = "Motif PFM JSON"
MATRIX_ID_COLUMN = "Motif Matrix ID"
FULL_FILE = "results_full.csv"
BASES = ("A", "C", "G", "T")


ENV_VAR = "LVERAGE_GUI_OUTPUT_DIR"
_MD_SPECIAL = frozenset("\\`*_{}[]()#+-.!|$:<>~")


class BundleError(Exception):
    """The folder cannot be opened as an Lverage output bundle."""


@dataclass
class Bundle:
    """The parsed contents of one Lverage output folder.

    Parameters
    ----------
    path : pathlib.Path
        The output folder.
    results : list of dict
        Rows of ``results.csv`` in file order.
    result_columns : list of str
        Header of ``results.csv``.
    errors : list of dict
        Rows of ``errors.csv`` in file order.
    error_columns : list of str
        Header of ``errors.csv``.
    full_rows : list of dict
        Rows of ``results_full.csv`` in file order; empty if that optional file
        is absent.
    full_columns : list of str
        Header of ``results_full.csv``; empty if the file is absent.
    metadata : dict
        Parsed ``metadata.json``, empty if absent or invalid.
    missing : list of str
        Names of expected files that are absent.
    warnings : list of str
        Non-fatal problems found while loading.
    gene_nicknames : dict of str to str
        Nickname by gene from ``metadata.json``; empty for runs without nicknames.
    """

    path: Path
    results: list = field(default_factory=list)
    result_columns: list = field(default_factory=list)
    errors: list = field(default_factory=list)
    error_columns: list = field(default_factory=list)
    full_rows: list = field(default_factory=list)
    full_columns: list = field(default_factory=list)
    metadata: dict = field(default_factory=dict)
    missing: list = field(default_factory=list)
    warnings: list = field(default_factory=list)
    gene_nicknames: dict = field(default_factory=dict)

    @property
    def has_full(self):
        """bool: Whether the optional ``results_full.csv`` was loaded."""
        return bool(self.full_columns)


@dataclass
class Pfm:
    """A position frequency matrix.

    Parameters
    ----------
    counts : dict of str to list of float
        One list of per-position counts for each of A, C, G and T.
    """

    counts: dict

    @property
    def width(self):
        """int: Number of positions in the matrix."""
        return len(self.counts["A"])


def _read_csv(path, expected, label, warnings):
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        columns = list(reader.fieldnames or [])
        rows = [{k: (v if v is not None else "") for k, v in row.items() if k is not None}
                for row in reader]
    if columns != list(expected):
        warnings.append(f"{label} header differs from the expected columns.")
    return columns, rows


def is_run_folder(path):
    """Return whether a path is a folder holding at least one expected file.

    Parameters
    ----------
    path : str or pathlib.Path
        Candidate output folder.

    Returns
    -------
    bool
        ``True`` if ``path`` is a directory containing ``results.csv``,
        ``errors.csv`` or ``metadata.json`` as a regular file; ``False`` if it
        cannot be read.
    """
    path = Path(path)
    try:
        return path.is_dir() and any((path / name).is_file() for name in EXPECTED_FILES)
    except OSError:
        return False


def _started_at(path):
    """Return ``started_at`` from a run's metadata as a string, else ``""``."""
    try:
        value = json.loads((path / "metadata.json").read_text(encoding="utf-8-sig")).get(
            "started_at")
    except (OSError, ValueError, AttributeError):
        return ""
    return value if isinstance(value, str) else ""


def find_runs(path):
    """List the run folders inside a parent folder.

    Parameters
    ----------
    path : str or pathlib.Path
        A folder that may hold run folders with any names.

    Returns
    -------
    list of pathlib.Path
        Direct subfolders that hold an expected file, newest first: sorted by
        ``started_at`` in ``metadata.json``, then by folder name descending
        (which is also the order for runs without metadata). Symbolic links
        and unreadable subfolders are skipped. Empty if ``path`` is not a
        folder, is itself a run folder, or cannot be listed.
    """
    path = Path(path).expanduser()
    if not path.is_dir() or is_run_folder(path):
        return []
    try:
        children = list(path.iterdir())
    except OSError:
        return []
    runs = [c for c in children if not c.is_symlink() and is_run_folder(c)]
    return sorted(runs, key=lambda c: (_started_at(c), c.name), reverse=True)


def load_bundle(path):
    """Read an output folder without modifying it.

    Parameters
    ----------
    path : str or pathlib.Path
        Folder holding ``results.csv``, ``errors.csv`` and/or ``metadata.json``.

    Returns
    -------
    Bundle
        The parsed folder; absent files are listed in ``missing``. The optional
        ``results_full.csv`` is loaded when present and is never listed in
        ``missing``.

    Raises
    ------
    BundleError
        If ``path`` is not a folder or holds none of the expected files.
    """
    path = Path(path).expanduser()
    if not path.is_dir():
        raise BundleError(f"Not a directory: {path}")
    if not is_run_folder(path):
        raise BundleError(
            f"No results.csv, errors.csv or metadata.json found in {path}, "
            "and no run folders were found in it")
    bundle = Bundle(path=path)
    bundle.missing = [n for n in EXPECTED_FILES if not (path / n).is_file()]
    if (path / "results.csv").is_file():
        bundle.result_columns, bundle.results = _read_csv(
            path / "results.csv", RESULT_HEADERS, "results.csv", bundle.warnings)
    if (path / FULL_FILE).is_file():
        bundle.full_columns, bundle.full_rows = _read_csv(
            path / FULL_FILE, FULL_RESULT_HEADERS, FULL_FILE, bundle.warnings)
    if (path / "errors.csv").is_file():
        bundle.error_columns, bundle.errors = _read_csv(
            path / "errors.csv", ERROR_HEADERS, "errors.csv", bundle.warnings)
    if (path / "metadata.json").is_file():
        try:
            data = json.loads((path / "metadata.json").read_text(encoding="utf-8-sig"))
            if isinstance(data, dict):
                bundle.metadata = data
                bundle.gene_nicknames = clean_nicknames(data.get("gene_nicknames"))
            else:
                bundle.warnings.append("metadata.json is not a JSON object.")
        except (json.JSONDecodeError, UnicodeDecodeError) as error:
            bundle.warnings.append(f"metadata.json is not valid JSON: {error}")
    return bundle


def parse_pfm(cell):
    """Parse the ``Motif PFM JSON`` cell of a results row.

    Parameters
    ----------
    cell : str or None
        JSON object mapping A, C, G and T to equal-length lists of counts.

    Returns
    -------
    Pfm or None
        The matrix, or ``None`` if the cell is blank.

    Raises
    ------
    ValueError
        If the cell is not a valid, finite, non-negative matrix whose columns
        all have a positive, finite total.
    """
    if cell is None or not str(cell).strip():
        return None
    try:
        data = json.loads(cell)
    except json.JSONDecodeError as error:
        raise ValueError(f"Motif matrix is not valid JSON: {error}") from None
    if not isinstance(data, dict):
        raise ValueError("Motif matrix must be a JSON object.")
    if set(data) != set(BASES):
        raise ValueError("Motif matrix must have exactly the keys A, C, G and T.")
    counts = {}
    for base in BASES:
        values = data[base]
        if not isinstance(values, list):
            raise ValueError(f"Motif matrix row {base} must be a list.")
        parsed = []
        for value in values:
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                raise ValueError(f"Motif matrix row {base} has a non-numeric value.")
            try:
                value = float(value)
            except OverflowError:
                raise ValueError(
                    f"Motif matrix row {base} has a value that is too large.") from None
            if not math.isfinite(value) or value < 0:
                raise ValueError(
                    f"Motif matrix row {base} has a negative or non-finite value.")
            parsed.append(value)
        counts[base] = parsed
    widths = {len(v) for v in counts.values()}
    if len(widths) != 1:
        raise ValueError("Motif matrix rows have unequal lengths.")
    if widths == {0}:
        raise ValueError("Motif matrix has width 0.")
    for i in range(len(counts["A"])):
        total = sum(counts[b][i] for b in BASES)
        if not math.isfinite(total):
            raise ValueError(f"Motif matrix position {i + 1} has a non-finite total.")
        if total == 0:
            raise ValueError(f"Motif matrix position {i + 1} has a total count of 0.")
    return Pfm(counts=counts)


def has_motif(row):
    """Return whether a results row carries a motif matrix.

    Parameters
    ----------
    row : dict
        One row of ``results.csv``.

    Returns
    -------
    bool
        ``True`` if the ``Motif PFM JSON`` cell is not blank.
    """
    return bool((row.get(PFM_COLUMN) or "").strip())


def parse_number(value):
    """Parse a table cell as a finite number.

    Parameters
    ----------
    value : object
        A cell value.

    Returns
    -------
    float or None
        The number, or ``None`` if the cell is blank, non-numeric, ``nan`` or
        infinite.
    """
    try:
        number = float(str(value).strip())
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


NICKNAME_COLUMN = "Nickname"


def filter_rows(rows, *, genes=None, column=None, text="", motif_only=False,
                motif_column=PFM_COLUMN, nicknames=None, species=None, species_column=None,
                pfams=None, pfam_column=None):
    """Select rows by gene, text and motif presence.

    Parameters
    ----------
    rows : list of dict
        Rows to filter.
    genes : collection of str, optional
        Keep only these genes; empty or ``None`` keeps all.
    column : str, optional
        Search only this column; ``None`` searches every column.
    text : str, optional
        Case-insensitive substring to look for.
    motif_only : bool, optional
        Keep only rows that have a motif.
    motif_column : str, optional
        The column that must be non-blank for a row to count as having a motif:
        ``Motif PFM JSON`` for ``results.csv``, ``Motif Matrix ID`` for
        ``results_full.csv``.
    nicknames : mapping of str to str, optional
        Nickname by gene. A search of every column, of ``Gene`` or of ``Nickname``
        then also matches the row's nickname.
    species, pfams : collection of str, optional
        Keep only rows whose ``species_column`` / ``pfam_column`` value is listed;
        an empty cell is listed as ``(none)`` (see ``facet_value``). Empty or
        ``None`` keeps all. A filter with no column given is ignored.
    species_column, pfam_column : str, optional
        The columns the ``species`` and ``pfams`` filters read.

    Returns
    -------
    list of int
        Indices into ``rows`` of the kept rows, in order.
    """
    genes = set(genes) if genes else None
    species = set(species) if species and species_column else None
    pfams = set(pfams) if pfams and pfam_column else None
    needle = (text or "").lower()
    kept = []
    for index, row in enumerate(rows):
        if genes is not None and row.get("Gene", "") not in genes:
            continue
        if species is not None and facet_value(row, species_column) not in species:
            continue
        if pfams is not None and facet_value(row, pfam_column) not in pfams:
            continue
        if motif_only and not (row.get(motif_column) or "").strip():
            continue
        if needle:
            nickname = (nicknames or {}).get(row.get("Gene", ""), "")
            if column is None:
                haystack = [str(v) for v in row.values()] + [nickname]
            elif column in ("Gene", NICKNAME_COLUMN):
                haystack = [str(row.get(column, "")), nickname]
            else:
                haystack = [str(row.get(column, ""))]
            if not any(needle in cell.lower() for cell in haystack):
                continue
        kept.append(index)
    return kept


NONE_LABEL = "(none)"


def facet_value(row, column):
    """Return a row's value in a facet column, with an empty cell shown as ``(none)``.

    Parameters
    ----------
    row : dict
        A table row.
    column : str
        The facet column, such as ``Ortholog Species``.

    Returns
    -------
    str
        The trimmed cell, or ``(none)`` when it is blank.
    """
    return str(row.get(column) or "").strip() or NONE_LABEL


def numeric_extent(rows, column):
    """Return the smallest and largest numeric value in a column.

    Parameters
    ----------
    rows : list of dict
        Table rows.
    column : str
        Column name.

    Returns
    -------
    tuple of float, or None
        ``(minimum, maximum)`` over the cells that parse as numbers, or
        ``None`` if there are none.
    """
    values = [v for v in (parse_number(r.get(column)) for r in rows) if v is not None]
    return (min(values), max(values)) if values else None


def _same(first, second):
    return math.isclose(first, second, rel_tol=1e-9, abs_tol=1e-12)


def filter_numeric(rows, indices, ranges=None, extents=None, *, max_column=None,
                   max_value=None, max_extent=None):
    """Narrow row indices by numeric ranges.

    A column's filter only applies when it is narrower than the column's full
    extent; rows with a blank or non-numeric cell in a narrowed column are
    excluded, and rows are never excluded by a column left at its full extent.

    Parameters
    ----------
    rows : list of dict
        Table rows.
    indices : sequence of int
        Candidate indices into ``rows``.
    ranges : dict of str to tuple, optional
        Chosen ``(low, high)`` per column.
    extents : dict of str to tuple, optional
        Full ``(low, high)`` per column, as from ``numeric_extent``.
    max_column : str, optional
        A column limited only from above, such as the BLAST E-value.
    max_value : float, optional
        The chosen upper limit for ``max_column``.
    max_extent : float, optional
        The column's largest value; a limit at or above it is not narrowed.

    Returns
    -------
    list of int
        The kept indices, in order.
    """
    active = []
    for column, (low, high) in (ranges or {}).items():
        full = (extents or {}).get(column)
        if full is None or (_same(low, full[0]) and _same(high, full[1])):
            continue
        active.append((column, low, high))
    if (max_column is not None and max_value is not None and max_extent is not None
            and not max_value >= max_extent):
        active.append((max_column, float("-inf"), max_value))
    kept = []
    for index in indices:
        row = rows[index]
        for column, low, high in active:
            value = parse_number(row.get(column))
            if value is None or not low <= value <= high:
                break
        else:
            kept.append(index)
    return kept


def with_nickname_column(rows, columns, nicknames):
    """Add a ``Nickname`` column right after ``Gene``, when the run has nicknames.

    Parameters
    ----------
    rows : list of dict
        Table rows.
    columns : sequence of str
        Their columns.
    nicknames : mapping of str to str, or None
        Nickname by gene.

    Returns
    -------
    tuple of (list of dict, list of str)
        New rows and columns, with the real ``Gene`` kept; unchanged (the same row
        list) when there are no nicknames, no ``Gene`` column, or a ``Nickname``
        column already.
    """
    columns = list(columns)
    if not nicknames or "Gene" not in columns or NICKNAME_COLUMN in columns:
        return rows, columns
    columns.insert(columns.index("Gene") + 1, NICKNAME_COLUMN)
    return ([{**row, NICKNAME_COLUMN: nicknames.get(row.get("Gene", ""), "")}
             for row in rows], columns)


def rows_to_csv(rows, indices, columns, *, lineterminator="\n"):
    """Serialise chosen rows as CSV text.

    Parameters
    ----------
    rows : list of dict
        Table rows.
    indices : sequence of int
        Indices into ``rows`` to write, in order.
    columns : sequence of str
        Header and column order.
    lineterminator : str, optional
        Line ending; ``\\n`` by default.

    Returns
    -------
    str
        CSV with a header line and every cell quoted as needed.
    """
    import io
    buffer = io.StringIO(newline="")
    writer = csv.writer(buffer, lineterminator=lineterminator)
    writer.writerow(columns)
    for index in indices:
        writer.writerow([rows[index].get(c, "") for c in columns])
    return buffer.getvalue()


def rows_to_csv_bytes(rows, indices, columns):
    """Serialise chosen rows as a CSV download: UTF-8 with a byte order mark, ``\\r\\n`` lines.

    The mark lets Excel open non-ASCII text correctly. Use this for download buttons
    only; files the pipeline writes to disk are not changed.

    Parameters
    ----------
    rows, indices, columns
        As for ``rows_to_csv``.

    Returns
    -------
    bytes
        The file's bytes.
    """
    return rows_to_csv(rows, indices, columns, lineterminator="\r\n").encode("utf-8-sig")


def selected_row_index(selected_positions, filtered_indices, selected_cells=()):
    """Map a selection in the filtered table to the original row index.

    Row selections win; otherwise the row of the first selected cell is used.

    Parameters
    ----------
    selected_positions : sequence of int
        Selected row positions in the filtered table.
    filtered_indices : sequence of int
        Original row index of each filtered table position.
    selected_cells : sequence of tuple, optional
        ``(row position, column name)`` pairs.

    Returns
    -------
    int or None
        The original row index, or ``None`` if nothing valid is selected.
    """
    position = None
    if selected_positions:
        position = selected_positions[0]
    elif selected_cells:
        position = selected_cells[0][0]
    if position is not None and 0 <= position < len(filtered_indices):
        return filtered_indices[position]
    return None


def md_escape(text):
    """Backslash-escape Markdown and Streamlit-specific characters.

    Parameters
    ----------
    text : str
        Untrusted text to be interpolated into Markdown.

    Returns
    -------
    str
        The text with each of ``\\ ` * _ { } [ ] ( ) # + - . ! | $ : < > ~``
        preceded by a backslash.
    """
    return "".join("\\" + c if c in _MD_SPECIAL else c for c in str(text))


def md_text(value):
    """Collapse all whitespace to single spaces, then Markdown-escape.

    Use this for any CSV- or metadata-derived text shown as Markdown, so that
    newlines in a cell cannot change the layout (headings, rules, lists).

    Parameters
    ----------
    value : object
        Untrusted value to be interpolated into Markdown.

    Returns
    -------
    str
        A single-line, escaped string.
    """
    return md_escape(" ".join(str(value).split()))


def resolve_output_dir(argv, env):
    """Choose the output folder: script arguments first, then the environment.

    Parameters
    ----------
    argv : sequence of str
        Script arguments; those after a ``--`` marker are used if it is present.
    env : mapping
        Environment variables.

    Returns
    -------
    str or None
        The folder path, or ``None`` if neither source gives one.
    """
    args = list(argv)
    if "--" in args:
        args = args[args.index("--") + 1:]
    if args:
        return args[0]
    return env.get(ENV_VAR) or None


# Columns shown first in the results tables, in this order; the rest follow in file order.
LEADING_COLUMNS = (
    "Gene", "Nickname", "Motif Name", "JASPAR Tool DBD Identity Ratio", "Ortholog Species",
    "Hit Pfam Name", "Query Pfam Name", "Global Alignment Identity Percent",
    "BLAST E-value")
_EVALUE = "BLAST E-value"
_EVALUE_KEY = ("Gene", "ORF ID", "BLAST Description", "Global Alignment Identity Percent",
               "Motif Name")


def ordered_columns(columns):
    """Return ``columns`` with ``LEADING_COLUMNS`` first, the rest in their order.

    Parameters
    ----------
    columns : sequence of str
        Column names.

    Returns
    -------
    list of str
        The same names, reordered.
    """
    lead = [c for c in LEADING_COLUMNS if c in columns]
    return lead + [c for c in columns if c not in lead]


def with_evalues(rows, columns, full_rows):
    """Add the BLAST E-value to compact result rows, looked up in the full rows.

    ``results.csv`` has no E-value column; each compact row takes the value of the
    first full row with the same gene, ORF, BLAST description, global identity and
    motif name (blank if none matches).

    Parameters
    ----------
    rows : list of dict
        Compact result rows.
    columns : sequence of str
        Their columns.
    full_rows : list of dict
        Rows of ``results_full.csv``.

    Returns
    -------
    tuple of (list of dict, list of str)
        New rows and columns; unchanged if the E-value is already there or there are
        no full rows.
    """
    if _EVALUE in columns or not full_rows:
        return rows, list(columns)
    lookup = {}
    for row in full_rows:
        key = tuple(str(row.get(c) or "").strip() for c in _EVALUE_KEY)
        lookup.setdefault(key, row.get(_EVALUE, ""))
    out = []
    for row in rows:
        key = tuple(str(row.get(c) or "").strip() for c in _EVALUE_KEY)
        out.append({**row, _EVALUE: lookup.get(key, "")})
    return out, list(columns) + [_EVALUE]
