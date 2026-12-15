"""Streamlit UI for browsing Lverage output folders; a run can also be renamed."""

import hashlib
import os
from pathlib import Path
import sys

import streamlit as st

from lverage.gui.bundle import (
    BundleError, FULL_FILE, MATRIX_ID_COLUMN, PFM_COLUMN, filter_numeric, filter_rows,
    find_runs, has_motif, load_bundle, md_text, numeric_extent, ordered_columns, parse_pfm,
    resolve_output_dir, rows_to_csv, selected_row_index, with_evalues)
from lverage.gui.circos import (
    circos_data, data_json, describe_pin, motif_classes, selection_indices)
from lverage.gui.compare import compare_entries, comparison_html
from lverage.gui.excel import rows_to_xlsx
from lverage.gui.logo import circos_logo_png, circos_logo_svg, circos_logo_svg_file
from lverage.gui.motif_formats import (
    XLSX_MIME, download_basename, motif_id_for, motif_name_for, to_jaspar, to_matrix_csv,
    to_matrix_xlsx, to_meme, to_transfac)
from lverage.gui.overview import (
    any_below_inner, flow_links, gene_ledger, gene_order, gene_spokes, top_motifs,
    total_motif_rows)
from lverage.gui.overview_svg import (
    esc, flow_svg, inspector_html, ledger_html, top_motifs_html, wheel_svg)
from lverage.gui.theme import (
    DEFAULT_LOGO_SCHEME, LOGO_CARD, LOGO_SCHEMES, chart_palette, logo_colours_for, footer_html, load_logo_bytes,
    TYPOGRAPHY,
    style_block)
from lverage.cli import RESULT_HEADERS
from lverage.gui.report import refresh_report
from lverage.run_naming import rename_block_reason, rename_run

HIDDEN_COLUMN = PFM_COLUMN
NUMERIC_COLUMNS = (
    "Global Alignment Identity Percent", "JASPAR Tool DBD Identity Ratio",
    "BLAST E-value", "BLAST Identity Ratio", "BLAST Identity Percent",
    "Query Coverage Ratio", "Query Coverage Percent")
COMPACT_CHOICE = "Compact (results.csv)"
FULL_CHOICE = "Full (results_full.csv)"
RANGE_COLUMNS = ("Global Alignment Identity Percent", "BLAST Identity Percent",
                 "JASPAR Tool DBD Identity Ratio")
EVALUE_COLUMN = "BLAST E-value"
RATIO_COLUMN = "JASPAR Tool DBD Identity Ratio"
GLOBAL_COLUMN = "Global Alignment Identity Percent"
# The circos selection table shows the compact results.csv columns plus the E-value;
# its downloads keep every column of results_full.csv.
SELECTION_COLUMNS = tuple(c for c in RESULT_HEADERS if c != PFM_COLUMN) + (EVALUE_COLUMN,)
EXCEL_FORMAT = "Excel (counts)"
CSV_FORMAT = "CSV (counts)"
FORMATS = {EXCEL_FORMAT: (None, ".xlsx"), CSV_FORMAT: (None, ".csv"),
           "MEME": (to_meme, ".meme"), "JASPAR": (to_jaspar, ".jaspar"),
           "TRANSFAC": (to_transfac, ".transfac")}
FORMAT_STATE_KEY = "motif_format_choice"
INDICES_STATE_KEY = "_results_indices"
CIRCOS_INDICES_STATE_KEY = "_circos_indices"
LOGO_SCHEME_STATE_KEY = "logo_colour_choice"
RENAMED_STATE_KEY = "_renamed_runs"
RENAME_DONE_STATE_KEY = "_rename_done"
COMPARE_STATE_KEY = "_compare_entries"
TABS_KEY = "lv_main_tab"
COMPARE_TAB = "Comparisons"
RESULTS_TAB = "All Results"
TAB_LABELS = ["Overview", COMPARE_TAB, RESULTS_TAB, "Errors", "Run Info"]
PENDING_RUN_STATE_KEY = "_pending_run_choice"
TABLE_KEY_PREFIX = "results_table_"
CIRCOS_HINT = ("Click a gene, motif, group or ribbon in the plot to lock it; its result rows "
               "appear here. Click it again to unlock it, or click the plot background to "
               "clear.")

# Streamlit cannot measure the viewport, so "equal squares" here means two equal-width
# columns with fixed pixel heights, not exact squares. The table is as tall as the two
# stacked panels plus the 1rem (16 px) gap Streamlit puts between them.
PANEL_HEIGHT = 400
PANEL_GAP = 16
# Top bar: logo, run title, run picker, logo colours, rename.
TOP_BAR_COLUMNS = [1.32, 4.78, 2, 1.6, 1.2]   # logo column 20% wider than before
TABLE_HEIGHT = 2 * PANEL_HEIGHT + PANEL_GAP
MATRIX_TABLE_HEIGHT = 180


def output_dir_from_args():
    """Return the folder from the script arguments, else from the environment."""
    return resolve_output_dir(sys.argv[1:], os.environ)


def format_index(choice):
    """Return the selectbox index for a remembered format choice (0 if unknown)."""
    names = list(FORMATS)
    return names.index(choice) if choice in names else 0


def table_key(parts):
    """Return a dataframe key that changes whenever the folder or filtered rows change.

    ``parts`` is the bundle path followed by the filtered row indices.
    """
    digest = hashlib.sha1(repr(tuple(parts)).encode()).hexdigest()[:10]
    return TABLE_KEY_PREFIX + digest


def _signature(path):
    """Return the modification times of the expected files, to refresh the cache."""
    p = Path(path)
    return tuple((n, (p / n).stat().st_mtime_ns if (p / n).exists() else None)
                 for n in ("results.csv", FULL_FILE, "errors.csv", "metadata.json"))


@st.cache_data(show_spinner=False)
def _cached_bundle(path, signature):
    """Load a bundle, cached until the files' signature changes."""
    return load_bundle(path)


def _get(metadata, *keys):
    """Look up a nested metadata value, or "unknown"."""
    node = metadata
    for key in keys:
        if not isinstance(node, dict) or key not in node:
            return "unknown"
        node = node[key]
    return "unknown" if node is None else node


def _columns_text(value):
    """Join a metadata column list, or "unknown" if it is not a list of strings."""
    if isinstance(value, (list, tuple)) and value and all(isinstance(v, str) for v in value):
        return ", ".join(value)
    return "unknown"


def _to_frame(rows, indices, columns):
    """Build the visible results table for the given row indices."""
    import pandas as pd
    shown = [c for c in ordered_columns(columns) if c != HIDDEN_COLUMN]
    frame = pd.DataFrame([{c: rows[i].get(c, "") for c in shown} for i in indices],
                         columns=shown,
                         index=pd.Index([i + 1 for i in indices], name="Row"))
    for c in NUMERIC_COLUMNS:
        if c in frame.columns:
            frame[c] = pd.to_numeric(frame[c], errors="coerce")
    return frame


def _placeholder(text):
    """Show muted placeholder text."""
    st.caption(text)


def _logo_card(pfm, colours, label=""):
    """Return a motif logo in a card styled like the circos plot's logo boxes."""
    background, border, ink = LOGO_CARD[_theme_type()]
    caption = (f'<div class="lv-logo-cap"><b>{esc(label)}</b> · sequence logo, '
               "information content (bits)</div>") if label else ""
    return (f'<div class="lv-logo-card lv-logo-circos" style="background:{background};'
            f'border-color:{border};color:{ink}">' + circos_logo_svg(pfm, colors=colours)
            + caption + "</div>")


def _section(text, level=2):
    """Show a section title: level 2 for page sections, 3 inside them (Title Case)."""
    if level == 2:
        st.header(text, anchor=False)
    else:
        st.subheader(text, anchor=False)


def _motif_panel(rows, index, logo_colours=None, key_prefix="results"):
    """Top panel: the motif logo, as on the circos plot, with PNG and SVG saving.

    Returns the parsed PFM, or None when the row has no usable motif.
    """
    _section("Motif Logo", 3)
    if index is None:
        st.info("Select a row to see its motif.")
        return None
    row = rows[index]
    if not has_motif(row):
        st.info("This row has no motif (the pipeline found no JASPAR prediction for it).")
        st.write(f"**Gene:** {md_text(row.get('Gene') or '-')}")
        st.write(f"**Species:** {md_text(row.get('Ortholog Species') or '-')}")
        st.write(f"**Hit Pfam:** {md_text(row.get('Hit Pfam Name') or '-')}")
        return None
    try:
        pfm = parse_pfm(row.get(HIDDEN_COLUMN, ""))
    except ValueError as error:
        st.error(md_text(error))
        return None
    matrix_id = row.get(MATRIX_ID_COLUMN) or ""
    name = row.get("Motif Name") or "Motif"
    title = " ".join(dict.fromkeys(t for t in (matrix_id, name) if t))
    st.markdown(
        f"**{md_text(title)}**\n\n"
        f"<small>{md_text(row.get('Gene', ''))} · "
        f"{md_text(row.get('Ortholog Species') or 'unknown species')} · "
        f"DBD identity ratio {md_text(row.get('JASPAR Tool DBD Identity Ratio') or 'unknown')}"
        "</small>", unsafe_allow_html=True)
    st.markdown(_logo_card(pfm, logo_colours, matrix_id or name), unsafe_allow_html=True)
    stem = "motif_logo_" + download_basename(index, row)
    png, svg = st.columns(2)
    with png:
        st.download_button("⬇ PNG", lambda: circos_logo_png(pfm, colors=logo_colours),
                           file_name=stem + ".png", mime="image/png",
                           key=f"{key_prefix}_save_logo_png", width="stretch")
    with svg:
        st.download_button("⬇ SVG", circos_logo_svg_file(pfm, colors=logo_colours),
                           file_name=stem + ".svg", mime="image/svg+xml",
                           key=f"{key_prefix}_save_logo_svg", width="stretch")
    return pfm


def _matrix_panel(rows, index, pfm, key_prefix="results", title=True):
    """Bottom panel: the counts matrix, saved in a chosen motif format."""
    if title:
        _section("Motif Matrix", 3)
    if index is None:
        _placeholder("The motif matrix appears here once a row is selected.")
        return
    if pfm is None:
        _placeholder("No matrix for this row.")
        return
    row = rows[index]
    import pandas as pd
    st.dataframe(pd.DataFrame(pfm.counts, index=range(1, pfm.width + 1)).T,
                 width="stretch", height=MATRIX_TABLE_HEIGHT)
    pick, save = st.columns([1, 1], vertical_alignment="bottom")
    with pick:
        choice = st.selectbox("Format", list(FORMATS),
                              index=format_index(st.session_state.get(FORMAT_STATE_KEY)),
                              key=f"{key_prefix}_motif_format")
    st.session_state[FORMAT_STATE_KEY] = choice
    writer, extension = FORMATS[choice]
    try:
        if choice == EXCEL_FORMAT:
            data, mime = to_matrix_xlsx(pfm), XLSX_MIME
        elif choice == CSV_FORMAT:
            data, mime = to_matrix_csv(pfm), "text/csv"
        else:
            data, mime = writer(pfm, motif_id_for(index, row), motif_name_for(row)), "text/plain"
    except ValueError as error:
        st.error(md_text(error))
        return
    with save:
        st.download_button("Save matrix", data,
                           file_name=download_basename(index, row) + extension,
                           mime=mime, key=f"{key_prefix}_save_matrix", width="stretch")


def _range_filters(rows):
    """Show the numeric filters of the full file; return their chosen values.

    Returns ``(ranges, extents, evalue_max, evalue_extent)`` for ``filter_numeric``.
    """
    ranges = {}
    extents = {}
    cols = st.columns(len(RANGE_COLUMNS) + 1)
    for column, holder in zip(RANGE_COLUMNS, cols):
        extent = numeric_extent(rows, column)
        with holder:
            if extent is None or not extent[1] > extent[0]:
                st.caption(f"{column}: no range to filter")
                continue
            extents[column] = extent
            ranges[column] = st.slider(column, min_value=extent[0], max_value=extent[1],
                                       value=extent)
    evalue_extent = numeric_extent(rows, EVALUE_COLUMN)
    evalue_max = None
    with cols[-1]:
        if evalue_extent is None or not evalue_extent[1] > evalue_extent[0]:
            st.caption("BLAST E-value: no range to filter")
        else:
            evalue_max = st.number_input("Max BLAST E-value", min_value=0.0,
                                         value=float(evalue_extent[1]), format="%.3g")
    return ranges, extents, evalue_max, (evalue_extent[1] if evalue_extent else None)


def _results_tab(bundle, logo_colours, pins=()):
    """Render the Results tables tab: file toggle, filters, table and the motif panels.

    ``pins`` are the items locked on the circos plot; when there are any, the table can
    be limited to their rows.
    """
    sources = {}
    if "results.csv" not in bundle.missing:
        sources[COMPACT_CHOICE] = (bundle.results, bundle.result_columns, PFM_COLUMN,
                                   "results")
    if bundle.has_full:
        sources[FULL_CHOICE] = (bundle.full_rows, bundle.full_columns, MATRIX_ID_COLUMN,
                                "results_full")
    if not sources:
        st.info("No results to show.")
        return
    digest = hashlib.sha1(str(bundle.path).encode()).hexdigest()[:10]
    if len(sources) > 1:
        choice = st.radio("File", list(sources), horizontal=True,
                          key="results_file_" + digest)
    else:
        choice = next(iter(sources))
        st.caption(f"Showing {choice} only; the other results file is not in this run.")
    rows, columns, motif_column, stem = sources[choice]
    full = choice == FULL_CHOICE
    if not full:
        rows, columns = _compact_with_evalues(bundle)
    visible = [c for c in columns if c != HIDDEN_COLUMN]
    genes = sorted({r.get("Gene", "") for r in rows})
    first, second, third, fourth = st.columns(4, vertical_alignment="bottom")
    with first:
        chosen = st.multiselect("Gene", genes)
    with second:
        column = st.selectbox("Search column", ["Any column"] + visible)
    with third:
        text = st.text_input("Search text")
    with fourth:
        motif_only = st.checkbox("Only rows with a motif", value=True)
    indices = filter_rows(rows, genes=chosen, column=None if column == "Any column" else column,
                          text=text, motif_only=motif_only, motif_column=motif_column)
    if pins:
        label = md_text("; ".join(describe_pin(p) for p in pins))
        if st.checkbox(f"Only rows in the circos selection ({label})", value=True,
                       key="results_circos_" + digest):
            chosen_rows = set(selection_indices(rows, pins, motif_classes(bundle.full_rows)))
            indices = [i for i in indices if i in chosen_rows]
    if full:
        ranges, extents, evalue_max, evalue_extent = _range_filters(rows)
        indices = filter_numeric(rows, indices, ranges, extents, max_column=EVALUE_COLUMN,
                                 max_value=evalue_max, max_extent=evalue_extent)
    count, save, excel = st.columns([4, 1, 1], vertical_alignment="center")
    with count:
        st.markdown(f'<span class="lv-num">{len(indices):,} of {len(rows):,} rows</span>',
                    unsafe_allow_html=True)
    with save:
        st.download_button("Download CSV", rows_to_csv(rows, indices, ordered_columns(columns)),
                           file_name=f"{stem}_filtered.csv", mime="text/csv",
                           width="stretch")
    with excel:
        _excel_button(rows, indices, columns, logo_colours, f"{stem}_filtered.xlsx",
                      "results_excel_" + digest)
    _table_with_panels(rows, columns, indices, (str(bundle.path), choice),
                       INDICES_STATE_KEY, logo_colours, stem=stem)


TICKED_STATE_KEY = "_ticked_rows"       # identities of the ticked rows, shared by all tables
TICK_TABLES_STATE_KEY = "_tick_tables"  # state_key -> (table key, identities, rows last set)
# Columns that results.csv and results_full.csv share, so a row ticked in one table can be
# found in the other.
IDENTITY_COLUMNS = ("Gene", "ORF ID", "Ortholog Species", "BLAST Description",
                    "Query Pfam Name", "Hit Pfam Name", GLOBAL_COLUMN, "Motif Name",
                    RATIO_COLUMN)


def _normal(value):
    text = str(value if value is not None else "").strip()
    try:
        return repr(round(float(text), 6))
    except ValueError:
        return text


def row_identities(rows):
    """Return an identity per row that matches the same result row in the other file.

    The shared columns, with numbers normalised, plus which repeat of those values the
    row is in its file (rows can differ only in columns the other file lacks).
    """
    seen, out = {}, []
    for row in rows:
        values = tuple(_normal(row.get(c)) for c in IDENTITY_COLUMNS)
        count = seen.get(values, 0)
        seen[values] = count + 1
        out.append(values + (count,))
    return out


def _sync_ticks():
    """Fold tick changes made in any table since the last run into the shared set.

    Runs before any table is drawn, so every table can then show the same ticks.
    """
    ticked = st.session_state.setdefault(TICKED_STATE_KEY, set())
    for state_key, (key, idents, last) in list(
            st.session_state.get(TICK_TABLES_STATE_KEY, {}).items()):
        state = st.session_state.get(key)
        if state is None:
            continue
        rows = [p for p in state["selection"]["rows"] if 0 <= p < len(idents)]
        if sorted(rows) == sorted(last):
            continue
        ticked.difference_update(idents[p] for p in set(last) - set(rows))
        ticked.update(idents[p] for p in rows)
        st.session_state[TICK_TABLES_STATE_KEY][state_key] = (key, idents, rows)


def _apply_ticks(state_key, key, idents):
    """Tick the table's rows that are in the shared set; return their positions."""
    ticked = st.session_state.setdefault(TICKED_STATE_KEY, set())
    rows = [p for p, ident in enumerate(idents) if ident in ticked]
    state = st.session_state.get(key)
    current = None if state is None else list(state["selection"]["rows"])
    if current is not None and sorted(current) != rows:
        chosen = state["selection"]
        st.session_state[key] = {"selection": {"rows": rows,
                                               "columns": list(chosen.get("columns", [])),
                                               "cells": list(chosen.get("cells", []))}}
    st.session_state.setdefault(TICK_TABLES_STATE_KEY, {})[state_key] = (key, idents, rows)
    return rows


def _start_compare(entries):
    """Button callback: add these entries to the comparison and open the Comparisons tab.

    Rows already compared stay, so motifs ticked in one table (say, under the circos
    plot) are kept when more are added from another (All Results).
    """
    current = list(st.session_state.get(COMPARE_STATE_KEY) or [])
    have = {e["label"] for e in current}
    current += [e for e in entries if e["label"] not in have]
    st.session_state[COMPARE_STATE_KEY] = current
    st.session_state[TABS_KEY] = COMPARE_TAB


def _clear_compare():
    """Button callback: empty the comparison."""
    st.session_state[COMPARE_STATE_KEY] = []


def _comparison_section(logo_colours):
    """Show the compared motifs' logos stacked, with their matrices folded away below."""
    entries = st.session_state.get(COMPARE_STATE_KEY) or []
    if not entries:
        st.info("Nothing to compare yet. Tick the boxes at the left of rows in a table "
                "(under the circos plot, or in All Results), then press Add to Comparison.")
        return
    labels = [e["label"] for e in entries]
    digest = hashlib.sha1(repr(labels).encode()).hexdigest()[:10]
    pick, clear = st.columns([5, 1], vertical_alignment="bottom")
    with pick:
        shown = st.multiselect("Motifs shown", labels, default=labels,
                               key="compare_shown_" + digest)
    with clear:
        st.button("Clear Comparison", on_click=_clear_compare, width="stretch",
                  key="compare_clear")
    picked = [e for e in entries if e["label"] in shown]
    _section("Motif Logos", 3)
    background, border, _ = LOGO_CARD[_theme_type()]
    ink = "#FFFFFF" if _theme_type() == "dark" else "#000000"
    html = comparison_html(picked, logo_colours, (background, border, ink))
    if html:
        st.markdown(html, unsafe_allow_html=True)
        st.markdown('<p class="lv-cmp-note">Logos share one position scale (position 1 at '
                    "the left), in information content (bits).</p>", unsafe_allow_html=True)
    _section("Motif Matrices", 3)
    with st.expander("Show Motif Matrices", expanded=False):
        choice = st.selectbox("Matrix to show", labels, key="compare_matrix_" + digest)
        entry = entries[labels.index(choice)]
        try:
            pfm = parse_pfm(entry["row"].get(HIDDEN_COLUMN, ""))
        except ValueError as error:
            st.error(md_text(error))
            return
        _matrix_panel({entry["index"]: entry["row"]}, entry["index"], pfm,
                      key_prefix="compare", title=False)


def _comparisons_tab(logo_colours):
    """Render the Comparisons tab."""
    _section("Motif Comparison")
    _comparison_section(logo_colours)


def _compact_with_evalues(bundle):
    """Return the compact rows and columns with the BLAST E-value from the full file."""
    return with_evalues(bundle.results, bundle.result_columns, bundle.full_rows)


def _excel_button(rows, indices, columns, logo_colours, file_name, key,
                  label="Download Excel", disabled=False):
    """Offer the rows as an Excel workbook with a motif logo picture in each row."""
    chosen = list(indices)
    st.download_button(
        label,
        lambda: rows_to_xlsx(rows, chosen, ordered_columns(columns), logo_colours),
        file_name=file_name,
        mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
        key=key, width="stretch", disabled=disabled,
        help="Each row has its motif logo as a picture.")


def _table_with_panels(rows, columns, indices, key_parts, state_key, logo_colours,
                       download_columns=None, stem="results"):
    """Show the rows as a selectable table beside the motif and matrix panels.

    The ticked rows can be added to the comparison or downloaded on their own, with
    ``download_columns`` (default: the shown columns) in the files named from ``stem``.

    ``key_parts`` identify the table's source; with the indices they make the table
    key, so a new source or filter result starts with nothing selected.
    ``state_key`` remembers the last table key so its stale selection is dropped.
    """
    left, right = st.columns([0.62, 0.38])   # table ~62%, logo and matrix ~38%
    key = table_key((*key_parts, *indices))
    previous = st.session_state.get(state_key)
    if previous is not None and previous != key:
        # Also covers reruns interrupted before the old widget was cleaned up.
        st.session_state.pop(previous, None)
    st.session_state[state_key] = key
    every = row_identities(rows)
    default = _apply_ticks(state_key, key, [every[i] for i in indices])
    with left:
        # The table and its buttons share a container: when the table is shown full
        # screen, the CSS in theme.py pins the button bar to the foot of the screen.
        wrap = st.container(key=f"lv-tablewrap{state_key}")
    with wrap:
        event = st.dataframe(
            _to_frame(rows, indices, columns), on_select="rerun",
            selection_mode=["multi-row", "single-cell"], hide_index=False,
            column_config={
                EVALUE_COLUMN: st.column_config.NumberColumn(format="%.3g"),
                RATIO_COLUMN: st.column_config.NumberColumn(
                    "JASPAR IR", help="JASPAR Tool DBD Identity Ratio"),
                GLOBAL_COLUMN: st.column_config.NumberColumn(
                    "Global ID %", help="Global Alignment Identity Percent")},
            width="stretch", height=TABLE_HEIGHT, key=key,
            selection_default={"selection": {"rows": default}})
    ticked = [p for p in event.selection.rows if 0 <= p < len(indices)]
    selected = selected_row_index((), indices, event.selection.cells)
    if selected is None and ticked:        # no cell clicked: show the last ticked row
        selected = indices[ticked[-1]]
    with wrap:
        picked = [indices[p] for p in ticked]
        chosen = compare_entries(rows, picked)
        saved = ordered_columns(download_columns or columns)
        bar = st.container(key=f"lv-actions{state_key}")
    with bar:
        go, csv_col, xlsx_col, note = st.columns([1.35, 1, 1, 1.6],
                                                 vertical_alignment="center")
        with csv_col:
            st.download_button(f"⬇ Ticked CSV ({len(picked)})",
                               rows_to_csv(rows, picked, saved),
                               file_name=f"{stem}_ticked.csv", mime="text/csv",
                               key=f"{state_key}_ticked_csv", disabled=not picked,
                               width="stretch", help="Only the ticked rows, every column.")
        with xlsx_col:
            _excel_button(rows, picked, saved, logo_colours, f"{stem}_ticked.xlsx",
                          f"{state_key}_ticked_xlsx", label=f"⬇ Ticked Excel ({len(picked)})",
                          disabled=not picked)
        with go:
            st.button(f"Add to Comparison ({len(chosen)})", key=f"{state_key}_compare",
                      type="primary", disabled=not chosen, width="stretch",
                      on_click=_start_compare, args=(chosen,),
                      help="Add the ticked rows' motifs to the Comparisons tab and open it. "
                           "Motifs already there stay.")
        with note:
            st.caption("Tick the boxes at the left of the rows to compare their motifs."
                       if not ticked else
                       f"{len(ticked)} row{'s' if len(ticked) != 1 else ''} ticked"
                       + ("" if len(chosen) == len(ticked) else
                          f"; {len(ticked) - len(chosen)} without a motif left out") + ".")
    with right:
        with st.container(height=PANEL_HEIGHT, border=True):
            # Both tables can show these panels at once, so their widgets need own keys.
            pfm = _motif_panel(rows, selected, logo_colours, key_prefix=state_key)
        with st.container(height=PANEL_HEIGHT, border=True):
            _matrix_panel(rows, selected, pfm, key_prefix=state_key)


def _theme_type():
    """Return ``"light"`` or ``"dark"`` for the active theme (light if unknown).

    Each browser picks its theme in Streamlit's own Settings menu (or follows the
    system); the viewer never changes the server-wide theme options.
    """
    try:
        value = st.context.theme.type
    except Exception:  # Older Streamlit, or a runtime without theme information.
        return "light"
    return value if value in ("light", "dark") else "light"


def _inspector(bundle, spokes, logo_colours, digest):
    """Gene picker under the wheel, with the chosen gene's logo and top motifs."""
    by_gene = {s.gene: s for s in spokes}
    genes = [g for g in gene_order(bundle) if g in by_gene]
    if not genes:
        return
    default = next((i for i, g in enumerate(genes) if by_gene[g].dots), 0)
    gene = st.selectbox("Gene", genes, index=default, key="inspector_gene_" + digest)
    spoke = by_gene[gene]
    st.markdown(inspector_html(spoke), unsafe_allow_html=True)
    ranked = top_motifs(spoke, 1)
    if not ranked:
        return
    try:
        pfm = parse_pfm(ranked[0].pfm)
    except ValueError as error:
        st.error(md_text(error))
        pfm = None
    if pfm is not None:
        st.markdown(_logo_card(pfm, logo_colours), unsafe_allow_html=True)
        st.caption(f"Top motif: {md_text(ranked[0].label)}")
    st.markdown(top_motifs_html(spoke), unsafe_allow_html=True)


@st.cache_data(show_spinner="Building the circos plot…")
def _cached_circos(path, signature):
    """Build the circos data for a run, cached until its files change."""
    data = circos_data(_cached_bundle(path, signature))
    return None if data is None else data_json(data)


def _circos_selection(bundle, pins, logo_colours, digest):
    """Show the result rows behind the items locked on the circos plot."""
    _section("Circos Selection Rows")
    if not pins:
        st.caption(CIRCOS_HINT)
        return
    st.caption("Locked: " + "; ".join(md_text(describe_pin(p)) for p in pins))
    rows, columns = bundle.full_rows, bundle.full_columns
    matched = selection_indices(rows, pins)
    first, second, third, fourth = st.columns([2, 3, 1, 1], vertical_alignment="center")
    with first:
        motif_only = st.checkbox("Only rows with a motif", value=True,
                                 key="circos_motif_only_" + digest)
    if motif_only:
        indices = [i for i in matched if (rows[i].get(MATRIX_ID_COLUMN) or "").strip()]
    else:
        indices = matched
    with second:
        st.markdown(f'<span class="lv-num">{len(indices):,} of {len(rows):,} rows</span>',
                    unsafe_allow_html=True)
    with third:
        st.download_button("Download CSV", rows_to_csv(rows, indices, ordered_columns(columns)),
                           file_name="results_full_circos_selection.csv", mime="text/csv",
                           key="circos_download_" + digest, width="stretch")
    with fourth:
        _excel_button(rows, indices, columns, logo_colours,
                      "results_full_circos_selection.xlsx", "circos_excel_" + digest)
    shown = [c for c in SELECTION_COLUMNS if c in columns]
    _table_with_panels(rows, shown, indices, (str(bundle.path), "circos"),
                       CIRCOS_INDICES_STATE_KEY, logo_colours, download_columns=columns,
                       stem="results_full_circos_selection")


def _overview_tab(bundle, logo_colours, circos_logos=None):
    """Render the Overview tab: the circos plot, its selected rows below, then other figures.

    Returns the items locked on the circos plot (empty without one).
    """
    data = (_cached_circos(str(bundle.path), _signature(bundle.path))
            if bundle.has_full else None)
    if data is None:
        if bundle.has_full or "results.csv" not in bundle.missing:
            st.info("The circos plot needs results_full.csv, which this run does not have.")
        _section("Summary Figures")
        _summary_figures(bundle, logo_colours)
        return []
    from lverage.gui.circos_view import circos
    digest = hashlib.sha1(str(bundle.path).encode()).hexdigest()[:10]
    _section("Run Overview")
    pins = circos(data, key="circos_" + digest, logo_colours=circos_logos)
    st.caption("Query genes linked to their predicted JASPAR motifs. "
               "Left: query genes grouped by species (inferred from the gene-name prefix). "
               "Right: predicted JASPAR motifs grouped by motif class. Each ribbon links a "
               "gene to a motif through its best-supporting BLAST hit.")
    _circos_selection(bundle, pins, logo_colours, digest)
    _section("Summary Figures")
    with st.expander("Show Summary Figures", expanded=False):
        _summary_figures(bundle, logo_colours)
    return pins


def _summary_figures(bundle, logo_colours):
    """Render the spoke wheel, the flow chart and the gene ledger."""
    if "results.csv" in bundle.missing:
        st.info("No results to show.")
        return
    palette = chart_palette(_theme_type())
    digest = hashlib.sha1(str(bundle.path).encode()).hexdigest()[:10]
    spokes = gene_spokes(bundle)
    flow = flow_links(bundle)
    ledger = gene_ledger(bundle)
    left, right = st.columns([1, 1], vertical_alignment="center")
    with left:
        _section("Motifs per Gene", 3)
        st.markdown(wheel_svg(spokes, palette, total=total_motif_rows(bundle)),
                    unsafe_allow_html=True)
        caption = ("One spoke per gene, grouped by DBD family. Distance from the centre is "
                   "the best JASPAR tool DBD identity ratio (0.4 at the inner circle, 1.0 at "
                   "the outer ring); dot area is the number of result rows; a dashed stub "
                   "means no motif.")
        if any(s.species for s in spokes):
            caption += " Colour is the query species, inferred from the gene-name prefix."
        if any_below_inner(spokes):
            caption += " Ratios below 0.4 are drawn on the inner circle."
        st.caption(caption)
        _inspector(bundle, spokes, logo_colours, digest)
    with right:
        _section("From Query to DBD Family to Motif", 3)
        st.markdown(flow_svg(flow, palette), unsafe_allow_html=True)
        if flow.fallback:
            st.caption("Band width = result rows (BLAST hit IDs unavailable for this run).")
        else:
            st.caption("Band width = distinct BLAST hits; a hit can feed more than one band.")
        st.divider()
        _section("BLAST Hits Reaching Each Stage, per Gene", 3)
        st.markdown(ledger_html(ledger, palette), unsafe_allow_html=True)
        st.caption("Counts are distinct BLAST hits per gene; the bars are scaled to the "
                   "gene's hit count.")


def _errors_tab(bundle):
    """Render the Errors tab."""
    if not bundle.errors:
        st.success("No errors were recorded.")
        return
    genes = sorted({r.get("Gene", "") for r in bundle.errors})
    chosen = st.multiselect("Gene", genes, key="err_genes")
    text = st.text_input("Search text", key="err_text")
    indices = filter_rows(bundle.errors, genes=chosen, text=text)
    st.write(f"{len(indices)} of {len(bundle.errors)} rows")
    import pandas as pd
    st.dataframe(pd.DataFrame([bundle.errors[i] for i in indices],
                              columns=bundle.error_columns),
                 hide_index=True, width="stretch")


def _info_tab(bundle):
    """Render the Run info tab."""
    md = bundle.metadata
    items = [("Completion", _get(md, "completion")),
             ("Lverage version", _get(md, "tools", "lverage", "version")),
             ("Started", _get(md, "started_at")), ("Finished", _get(md, "finished_at")),
             ("BLAST database mode", _get(md, "references", "blast_databases", "mode"))]
    items += [(f"Genes {k}", _get(md, "summary", f"genes_{k}"))
              for k in ("total", "completed", "failed", "partial", "intentionally_stopped")]
    items += [(k, _get(md, "settings", k)) for k in (
        "identity_threshold_ratio", "jaspar_hits",
        "jaspar_inference_blast_evalue_threshold", "blast_evalue", "blast_top_n",
        "blast_top_n_scope", "stop_after")]
    items += [("result_columns", _columns_text(md.get("result_columns"))),
              ("error_columns", _columns_text(md.get("error_columns")))]
    import pandas as pd
    st.dataframe(pd.DataFrame({"Field": [k for k, _ in items],
                               "Value": [str(v) for _, v in items]}),
                 hide_index=True, width="stretch")
    with st.expander("Raw metadata.json"):
        st.json(md)


def _brand_logo():
    """Show the Lverage logo in the top bar, if it is available."""
    data = load_logo_bytes()
    if data is not None:
        with st.container(key="lv-sidebar-logo"):
            st.image(data, width="stretch")


def _start_path():
    """Return the folder the viewer was started with, or from the text box (or "")."""
    path = output_dir_from_args()
    if not path:
        path = st.text_input("Output folder path")
    return path


PENDING_RENAME_STATE_KEY = "_pending_rename"


def _clear_pending_rename():
    """Forget the rename waiting for confirmation (cancel, dismiss or confirm)."""
    st.session_state.pop(PENDING_RENAME_STATE_KEY, None)


@st.dialog("Rename Run Folder?", on_dismiss=_clear_pending_rename)
def _confirm_rename(run_dir, new_name):
    """Ask before renaming: the run's folder on disk is renamed too.

    The pending rename lives in session state, so the dialog is drawn again on every
    run until it is confirmed, cancelled or dismissed.
    """
    old = Path(run_dir).name
    st.warning(f"This renames the run folder on disk from **{md_text(old)}** to "
               f"**{md_text(new_name)}**. Scripts, notes or links that use the old folder "
               "path will stop working. Are you sure?")
    yes, no = st.columns(2)
    with no:
        if st.button("Cancel", width="stretch", key="rename_cancel"):
            _clear_pending_rename()
            st.rerun()
    with yes:
        if st.button("Yes, Rename Folder", type="primary", width="stretch",
                     key="rename_confirm"):
            _clear_pending_rename()
            try:
                new_path = rename_run(run_dir, new_name)
            except (ValueError, OSError) as error:
                st.error(md_text(error))
                return
            if new_path != Path(run_dir):
                refresh_report(new_path)    # an existing HTML report gets the new title
                st.session_state[RENAME_DONE_STATE_KEY] = (str(run_dir), str(new_path))
            st.rerun()


def _rename_section(run_dir, holder):
    """Offer renaming in ``holder``; the confirmed rename is picked up by ``_page``."""
    with holder:
        st.markdown('<p class="lv-label">Rename Run</p>', unsafe_allow_html=True)
        reason = rename_block_reason(run_dir)
        if reason is not None:
            st.caption(md_text(reason))
            return None
        digest = hashlib.sha1(str(run_dir).encode()).hexdigest()[:10]
        with st.popover("✎ Rename…", width="stretch"):
            new_name = st.text_input("New name", value=_run_title(run_dir),
                                     key="rename_input_" + digest)
            clicked = st.button("Rename", key="rename_button_" + digest)
        if clicked and new_name.strip() == Path(run_dir).name:
            st.toast("That is already the run's folder name.")
        elif clicked:
            st.session_state[PENDING_RENAME_STATE_KEY] = (str(run_dir), new_name)
        pending = st.session_state.get(PENDING_RENAME_STATE_KEY)
        if pending and pending[0] != str(run_dir):   # left over from another run
            _clear_pending_rename()
        elif pending:                                # a dialog cannot open inside the popover
            _confirm_rename(run_dir, pending[1])


def _run_summary(metadata):
    """Return the one-line run summary under the title, e.g. "Completed: 25/25 genes"."""
    done = _get(metadata, "summary", "genes_completed")
    total = _get(metadata, "summary", "genes_total")
    failed = _get(metadata, "summary", "genes_failed")
    status = str(_get(metadata, "completion"))
    parts = [f"Completed: {md_text(done)}/{md_text(total)} genes"]
    if isinstance(done, int) and isinstance(total, int) and total > 0:
        parts[0] += f" ({100 * done / total:.0f}%)"
    parts.append(f"Failed: {md_text(failed)}")
    if status != "completed":
        parts.append(f"Status: {md_text(status)}")
    parts.append(f"BLAST databases: {md_text(_get(metadata, 'references', 'blast_databases', 'mode'))}")
    return " \\| ".join(parts)


def _run_title(run_dir):
    """Return the name shown for a run: its folder name.

    The folder is the run's name: Lverage names the folder after the run and a rename
    changes both. ``run_name`` in ``metadata.json`` is not used, since a folder copied
    or renamed outside the viewer keeps the old value there.
    """
    return Path(run_dir).resolve().name


def _page():
    """Render everything above the footer: the top bar, then the tabs."""
    _sync_ticks()
    top = st.container(key="lv-topbar")
    brand, heading, run_col, colour_col, rename_col = top.columns(
        TOP_BAR_COLUMNS, vertical_alignment="center")
    with brand:
        _brand_logo()
    start = _start_path()
    if not start:
        st.info("Enter the path of an Lverage output folder.")
        return
    renamed = st.session_state.get(RENAMED_STATE_KEY, {})
    done = st.session_state.pop(RENAME_DONE_STATE_KEY, None)
    if done:   # a rename confirmed in the dialog: follow the run to its new folder
        old, new = Path(done[0]), Path(done[1])
        if old.parent.resolve() == Path(start).resolve():
            st.session_state[PENDING_RUN_STATE_KEY] = new.name
        else:
            renamed = {**renamed, start: str(new)}
            st.session_state[RENAMED_STATE_KEY] = renamed
    moved = renamed.get(start)
    if moved and not os.path.lexists(start) and Path(moved).is_dir():
        path = moved
    else:
        path = start
    parent = None
    picker_key = None
    runs = find_runs(path)
    if runs:
        parent = Path(path).resolve()
        picker_key = "run_choice_" + hashlib.sha1(str(parent).encode()).hexdigest()[:10]
        folders = [r.name for r in runs]
        pending = st.session_state.pop(PENDING_RUN_STATE_KEY, None)
        if pending in folders:
            st.session_state[picker_key] = pending
        with run_col:
            chosen = st.selectbox("Run", folders, index=0, key=picker_key)
        path = str(parent / chosen)
    if Path(path).is_dir():
        _rename_section(path, rename_col)
    try:
        bundle = _cached_bundle(path, _signature(path) if Path(path).is_dir() else ())
    except BundleError as error:
        hint = ("" if Path(path).is_dir() else
                " If this run was renamed, open its new folder or the parent folder.")
        st.error(md_text(str(error) + hint))
        return
    md = bundle.metadata
    def meta(*keys):
        return md_text(_get(md, *keys))

    with heading:
        st.title(md_text(_run_title(path)))
        st.caption(_run_summary(md))
    for name in bundle.missing:
        st.warning(f"Expected file not found: {md_text(name)}")
    for warning in bundle.warnings:
        st.warning(md_text(warning))
    if "results.csv" in bundle.missing:
        st.warning("results.csv is missing: the run may still be in progress or may have "
                   f"been stopped (completion: {meta('completion')}).")
    with colour_col:
        schemes = list(LOGO_SCHEMES)
        remembered = st.session_state.get(LOGO_SCHEME_STATE_KEY, DEFAULT_LOGO_SCHEME)
        scheme = st.selectbox("Color Preference", schemes,
                              help="Letter colours of the sequence logos.",
                              index=schemes.index(remembered) if remembered in schemes else 0)
        st.session_state[LOGO_SCHEME_STATE_KEY] = scheme
    logo_colours = logo_colours_for(scheme, _theme_type())
    circos_logos = {"light": logo_colours_for(scheme, "light"),
                    "dark": logo_colours_for(scheme, "dark")}
    tab_overview, tab_compare, tab_results, tab_errors, tab_info = st.tabs(
        TAB_LABELS, key=TABS_KEY, on_change="rerun")
    with tab_overview:
        pins = _overview_tab(bundle, logo_colours, circos_logos)
    with tab_compare:
        _comparisons_tab(logo_colours)
    with tab_results:
        _results_tab(bundle, logo_colours, pins)
    with tab_errors:
        if "errors.csv" in bundle.missing:
            st.info("No errors file to show.")
        else:
            _errors_tab(bundle)
    with tab_info:
        _info_tab(bundle)


def _apply_typography():
    """Use the viewer's font and heading sizes (Streamlit config, so tables follow too)."""
    from streamlit import config
    changed = False
    for name, value in TYPOGRAPHY.items():
        if config.get_option(name) != value:
            config.set_option(name, value)
            changed = True
    if changed:
        st.rerun()


def main():
    """Render the viewer."""
    st.set_page_config(layout="wide", page_title="Lverage results",
                       initial_sidebar_state="collapsed")
    _apply_typography()
    st.markdown(style_block(_theme_type()), unsafe_allow_html=True)
    _page()
    st.markdown(footer_html(), unsafe_allow_html=True)


main()
