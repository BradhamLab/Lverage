"""Load a Lverage output folder for the read-only viewer (no streamlit)."""

import csv
from dataclasses import dataclass, field
import json
import math
from pathlib import Path

from lverage.cli import ERROR_HEADERS, RESULT_HEADERS

EXPECTED_FILES = ("results.csv", "errors.csv", "metadata.json")
RUN_PREFIX = "lverage."
PFM_COLUMN = "Motif PFM JSON"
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
    metadata : dict
        Parsed ``metadata.json``, empty if absent or invalid.
    missing : list of str
        Names of expected files that are absent.
    warnings : list of str
        Non-fatal problems found while loading.
    """

    path: Path
    results: list = field(default_factory=list)
    result_columns: list = field(default_factory=list)
    errors: list = field(default_factory=list)
    error_columns: list = field(default_factory=list)
    metadata: dict = field(default_factory=dict)
    missing: list = field(default_factory=list)
    warnings: list = field(default_factory=list)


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
        ``errors.csv`` or ``metadata.json`` as a regular file.
    """
    path = Path(path)
    return path.is_dir() and any((path / name).is_file() for name in EXPECTED_FILES)


def find_runs(path):
    """List the ``lverage.*`` run folders inside a parent folder.

    Parameters
    ----------
    path : str or pathlib.Path
        A folder that may hold run folders such as ``lverage.20261130_1043``.

    Returns
    -------
    list of pathlib.Path
        Direct subfolders whose name starts with ``lverage.`` and that hold an
        expected file, sorted by name with the newest first. Empty if ``path``
        is not a folder, is itself a run folder, or cannot be listed.
    """
    path = Path(path)
    if not path.is_dir() or is_run_folder(path):
        return []
    try:
        children = list(path.iterdir())
    except OSError:
        return []
    runs = [c for c in children if c.name.startswith(RUN_PREFIX) and is_run_folder(c)]
    return sorted(runs, key=lambda c: c.name, reverse=True)


def load_bundle(path):
    """Read an output folder without modifying it.

    Parameters
    ----------
    path : str or pathlib.Path
        Folder holding ``results.csv``, ``errors.csv`` and/or ``metadata.json``.

    Returns
    -------
    Bundle
        The parsed folder; absent files are listed in ``missing``.

    Raises
    ------
    BundleError
        If ``path`` is not a folder or holds none of the expected files.
    """
    path = Path(path)
    if not path.is_dir():
        raise BundleError(f"Not a directory: {path}")
    if not is_run_folder(path):
        raise BundleError(
            f"No results.csv, errors.csv or metadata.json found in {path}, "
            f"and no {RUN_PREFIX}* run folders were found in it")
    bundle = Bundle(path=path)
    bundle.missing = [n for n in EXPECTED_FILES if not (path / n).is_file()]
    if (path / "results.csv").is_file():
        bundle.result_columns, bundle.results = _read_csv(
            path / "results.csv", RESULT_HEADERS, "results.csv", bundle.warnings)
    if (path / "errors.csv").is_file():
        bundle.error_columns, bundle.errors = _read_csv(
            path / "errors.csv", ERROR_HEADERS, "errors.csv", bundle.warnings)
    if (path / "metadata.json").is_file():
        try:
            data = json.loads((path / "metadata.json").read_text(encoding="utf-8-sig"))
            if isinstance(data, dict):
                bundle.metadata = data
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


def filter_rows(rows, *, genes=None, column=None, text="", motif_only=False):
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

    Returns
    -------
    list of int
        Indices into ``rows`` of the kept rows, in order.
    """
    genes = set(genes) if genes else None
    needle = (text or "").lower()
    kept = []
    for index, row in enumerate(rows):
        if genes is not None and row.get("Gene", "") not in genes:
            continue
        if motif_only and not has_motif(row):
            continue
        if needle:
            if column is None:
                haystack = [str(v) for v in row.values()]
            else:
                haystack = [str(row.get(column, ""))]
            if not any(needle in cell.lower() for cell in haystack):
                continue
        kept.append(index)
    return kept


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
