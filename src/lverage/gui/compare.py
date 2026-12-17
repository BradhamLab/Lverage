"""Motif comparison: logos of chosen result rows stacked on one position scale.

This module does not import streamlit, so it can be tested without the gui extra.
"""

from .bundle import MATRIX_ID_COLUMN, PFM_COLUMN, parse_pfm
from .logo import circos_logo_svg
from .overview_svg import esc

COLUMN_PX = 34      # width of one motif position, the same for every logo so they line up
LOGO_PX = 96        # logo height


def compare_entry(row, index):
    """Return the comparison entry for one result row, or None without a motif.

    Parameters
    ----------
    row : dict
        A row of ``results.csv`` or ``results_full.csv``.
    index : int
        The row's index in its file (used for download names).

    Returns
    -------
    dict or None
        ``{"row": <copy of the row>, "index": index, "label": str}``.
    """
    if not (row.get(PFM_COLUMN) or "").strip():
        return None
    matrix_id = (row.get(MATRIX_ID_COLUMN) or "").strip()
    name = (row.get("Motif Name") or "").strip()
    title = " ".join(dict.fromkeys(t for t in (matrix_id, name) if t)) or "Motif"
    gene = (row.get("Nickname") or row.get("Gene") or "").strip()
    return {"row": dict(row), "index": index,
            "label": f"{title} · {gene} · row {index + 1}" if gene else f"{title} · row {index + 1}"}


def compare_entries(rows, indices):
    """Return the comparison entries for chosen rows, skipping rows without a motif.

    Parameters
    ----------
    rows : list of dict
        Table rows.
    indices : iterable of int
        Indices into ``rows``, in the order chosen.

    Returns
    -------
    list of dict
        Entries from :func:`compare_entry`, one per distinct row.
    """
    out, seen = [], set()
    for i in indices:
        if i in seen:
            continue
        seen.add(i)
        entry = compare_entry(rows[i], i)
        if entry is not None:
            out.append(entry)
    return out


def comparison_html(entries, colours=None, card=("#FFFFFF", "#E6E6E6", "#555555")):
    """Draw the entries' logos stacked, one per line, on a shared position scale.

    Every logo uses the same width per position and starts at position 1, so
    position *k* sits at the same place in each logo.

    Parameters
    ----------
    entries : list of dict
        From :func:`compare_entries`.
    colours : mapping of str to str, optional
        Letter colours for A, C, G and T.
    card : tuple of str, optional
        Background, border and text colour of the logo card.

    Returns
    -------
    str
        HTML for ``st.markdown(..., unsafe_allow_html=True)``.
    """
    background, border, ink = card
    lines, widest = [], 1
    for entry in entries:
        row = entry["row"]
        try:
            pfm = parse_pfm(row.get(PFM_COLUMN, ""))
        except ValueError:
            pfm = None
        if pfm is None:
            continue
        widest = max(widest, pfm.width)
        details = " · ".join(esc(v) for v in (
            row.get("Nickname") or row.get("Gene"), row.get("Ortholog Species"),
            f"JASPAR IR {row.get('JASPAR Tool DBD Identity Ratio')}"
            if row.get("JASPAR Tool DBD Identity Ratio") else "",
            row.get("Motif Class")) if v)
        logo = circos_logo_svg(pfm, colors=colours, height=LOGO_PX,
                               width=pfm.width * COLUMN_PX)
        title = esc(entry["label"].split(" · ")[0])
        lines.append(f'<div class="lv-cmp-row"><div class="lv-cmp-label"><b>{title}</b>'
                     f'{details}</div><div class="lv-cmp-logo">{logo}</div></div>')
    if not lines:
        return ""
    ticks = "".join(f'<span style="width:{COLUMN_PX}px">{k}</span>'
                    for k in range(1, widest + 1))
    ruler = (f'<div class="lv-cmp-row lv-cmp-ruler"><div class="lv-cmp-label">'
             f'<span>Position</span></div><div class="lv-cmp-ticks">{ticks}</div></div>')
    return (f'<div class="lv-cmp" style="background:{background};border-color:{border};'
            f'color:{ink}">' + ruler + "".join(lines) + "</div>")
