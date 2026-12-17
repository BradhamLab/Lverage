"""Excel export of result rows, with each row's motif logo as a picture (no streamlit)."""

import io
import re

from .bundle import MATRIX_ID_COLUMN, PFM_COLUMN, parse_number, parse_pfm
from .logo import circos_logo_png

LOGO_HEADER = "Motif Logo"
_ROW_HEIGHT = 34          # points
_LOGO_HEIGHT = 40         # pixels, drawn at twice this and shown at half size
_LOGO_COLUMN = 18         # pixels per motif position


SHEET_NAME_LIMIT = 31
_SHEET_BAD = re.compile(r"[\[\]:*?/\\\x00-\x1f]")


def safe_sheet_name(name, used=()):
    """Return a valid Excel sheet name: at most 31 characters, unique and not blank.

    The characters ``[ ] : * ? / \\`` and control characters are replaced by ``_``,
    and apostrophes at either end are removed. A name that is blank gets ``Sheet``;
    one already in ``used`` (compared ignoring case) gets a numeric suffix.

    Parameters
    ----------
    name : str
        The wanted name.
    used : iterable of str, optional
        Names already in the workbook.

    Returns
    -------
    str
        The name to use.
    """
    taken = {u.casefold() for u in used}
    base = _SHEET_BAD.sub("_", str(name)).strip().strip("'").strip()[:SHEET_NAME_LIMIT]
    base = base or "Sheet"
    candidate, number = base, 1
    while candidate.casefold() in taken:
        number += 1
        suffix = f"_{number}"
        candidate = base[:SHEET_NAME_LIMIT - len(suffix)] + suffix
    return candidate


def safe_image_name(key):
    """Return a picture name for a workbook: letters, digits, ``.``, ``_``, ``-``, at most 40."""
    return "logo_" + (re.sub(r"[^A-Za-z0-9._-]", "_", str(key))[:35] or "motif") + ".png"


# Only these columns hold numbers; every other cell is written as text, so a gene called
# "=SUM(A1)" stays text and "0042" keeps its zeros.
NUMERIC_COLUMNS = frozenset([
    "Global Alignment Identity Percent", "JASPAR Tool DBD Identity Ratio",
    "BLAST E-value", "BLAST Identity Ratio", "BLAST Identity Percent",
    "Query Coverage Ratio", "Query Coverage Percent"])


def _write_cell(sheet, line, position, column, value):
    """Write one cell: a number in a numeric column when it parses, else always a string."""
    if column in NUMERIC_COLUMNS:
        number = parse_number(value)
        if number is not None:
            sheet.write_number(line, position, number)
            return
    sheet.write_string(line, position, str(value))


def rows_to_xlsx(rows, indices, columns, colours=None):
    """Write chosen rows to an Excel workbook, with a motif logo picture per row.

    Parameters
    ----------
    rows : list of dict
        Table rows; a row's logo comes from its ``Motif PFM JSON`` cell.
    indices : sequence of int
        Indices into ``rows`` to write, in order.
    columns : sequence of str
        Columns to write, in order; the PFM column is left out.
    colours : mapping of str to str, optional
        Letter colours for A, C, G and T.

    Returns
    -------
    bytes
        The ``.xlsx`` file.
    """
    import xlsxwriter

    columns = [c for c in columns if c != PFM_COLUMN]
    buffer = io.BytesIO()
    book = xlsxwriter.Workbook(buffer, {"in_memory": True, "strings_to_numbers": True,
                                        "strings_to_urls": False})
    sheet = book.add_worksheet(safe_sheet_name("Results"))
    bold = book.add_format({"bold": True, "bg_color": "#EEF5F4", "border": 1,
                            "valign": "vcenter"})
    middle = book.add_format({"valign": "vcenter"})
    sheet.write_row(0, 0, [LOGO_HEADER] + columns, bold)
    sheet.freeze_panes(1, 1)
    widest = 1
    pictures = {}
    for line, index in enumerate(indices, start=1):
        row = rows[index]
        sheet.set_row(line, _ROW_HEIGHT, middle)
        for position, column in enumerate(columns, start=1):
            _write_cell(sheet, line, position, column, row.get(column, "") or "")
        key = row.get(MATRIX_ID_COLUMN) or row.get(PFM_COLUMN) or ""
        if not key:
            continue
        if key not in pictures:
            try:
                pfm = parse_pfm(row.get(PFM_COLUMN, ""))
            except ValueError:
                pfm = None
            pictures[key] = None if pfm is None else (
                circos_logo_png(pfm, colors=colours, column_width=2 * _LOGO_COLUMN,
                                height=2 * _LOGO_HEIGHT), pfm.width)
        if pictures[key] is None:
            continue
        data, width = pictures[key]
        widest = max(widest, width)
        sheet.insert_image(line, 0, safe_image_name(key),
                           {"image_data": io.BytesIO(data), "x_scale": 0.5, "y_scale": 0.5,
                            "x_offset": 2, "y_offset": 3, "object_position": 1})
    sheet.set_column(0, 0, max(12, widest * _LOGO_COLUMN / 7 + 2))
    for position, column in enumerate(columns, start=1):
        sheet.set_column(position, position, min(45, max(10, len(column) + 2)))
    sheet.autofilter(0, 0, max(1, len(indices)), len(columns))
    book.close()
    return buffer.getvalue()
