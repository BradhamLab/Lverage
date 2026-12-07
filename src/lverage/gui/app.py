"""Streamlit UI for browsing Lverage output folders; a run can also be renamed."""

import hashlib
import os
from pathlib import Path
import sys

import streamlit as st

from lverage.gui.bundle import (
    BundleError, FULL_FILE, MATRIX_ID_COLUMN, PFM_COLUMN, filter_numeric, filter_rows,
    find_runs, has_motif, load_bundle, md_text, numeric_extent, parse_pfm,
    resolve_output_dir, rows_to_csv, selected_row_index)
from lverage.gui.logo import logo_svg
from lverage.gui.motif_formats import (
    download_basename, motif_id_for, motif_name_for, to_jaspar, to_matrix_csv,
    to_meme, to_transfac)
from lverage.gui.overview import (
    any_below_inner, flow_links, gene_ledger, gene_order, gene_spokes, top_motifs,
    total_motif_rows)
from lverage.gui.overview_svg import (
    esc, flow_svg, inspector_html, ledger_html, top_motifs_html, wheel_svg)
from lverage.gui.theme import (
    DEFAULT_LOGO_SCHEME, LOGO_SCHEMES, chart_palette, footer_html, load_logo_bytes,
    style_block)
from lverage.run_naming import read_run_name, rename_block_reason, rename_run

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
FORMATS = {"MEME": (to_meme, ".meme"), "JASPAR": (to_jaspar, ".jaspar"),
           "TRANSFAC": (to_transfac, ".transfac")}
FORMAT_STATE_KEY = "motif_format_choice"
INDICES_STATE_KEY = "_results_indices"
LOGO_SCHEME_STATE_KEY = "logo_colour_choice"
RENAMED_STATE_KEY = "_renamed_runs"
PENDING_RUN_STATE_KEY = "_pending_run_choice"
TABLE_KEY_PREFIX = "results_table_"

# Streamlit cannot measure the viewport, so "equal squares" here means two equal-width
# columns with fixed pixel heights, not exact squares. The table is as tall as the two
# stacked panels plus the 1rem (16 px) gap Streamlit puts between them.
PANEL_HEIGHT = 400
PANEL_GAP = 16
TABLE_HEIGHT = 2 * PANEL_HEIGHT + PANEL_GAP
LOGO_MAX_HEIGHT = 135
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
    data = []
    for i in indices:
        record = {"Row": i + 1}
        for c in columns:
            if c != HIDDEN_COLUMN:
                record[c] = rows[i].get(c, "")
        data.append(record)
    frame = pd.DataFrame(data, columns=["Row"] + [c for c in columns if c != HIDDEN_COLUMN])
    for c in NUMERIC_COLUMNS:
        if c in frame.columns:
            frame[c] = pd.to_numeric(frame[c], errors="coerce")
    return frame


def _placeholder(text):
    """Show muted placeholder text."""
    st.caption(text)


def _motif_panel(rows, index, logo_colours=None):
    """Top panel: motif name, logo and the motif download. Returns the parsed PFM or None."""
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
    st.markdown(
        f"#### {md_text(row.get('Motif Name') or 'Motif')} "
        f"({md_text(row.get('Gene', ''))})\n\n"
        f"<small>Species: {md_text(row.get('Ortholog Species') or 'unknown')} \\| "
        f"DBD identity: {md_text(row.get('JASPAR Tool DBD Identity Ratio') or 'unknown')}"
        "</small>", unsafe_allow_html=True)
    st.markdown('<div class="lv-logo-card">'
                + logo_svg(pfm, max_height=LOGO_MAX_HEIGHT, colors=logo_colours)
                + "</div>", unsafe_allow_html=True)
    pick, save = st.columns([1, 1], vertical_alignment="bottom")
    with pick:
        choice = st.selectbox("Format", list(FORMATS),
                              index=format_index(st.session_state.get(FORMAT_STATE_KEY)))
    st.session_state[FORMAT_STATE_KEY] = choice
    writer, extension = FORMATS[choice]
    try:
        text = writer(pfm, motif_id_for(index, row), motif_name_for(row))
    except ValueError as error:
        st.error(md_text(error))
        return pfm
    with save:
        st.download_button("Save motif", text,
                           file_name=download_basename(index, row) + extension,
                           mime="text/plain")
    return pfm


def _matrix_panel(rows, index, pfm):
    """Bottom panel: the counts matrix and its CSV download."""
    if index is None:
        _placeholder("The motif matrix appears here once a row is selected.")
        return
    if pfm is None:
        _placeholder("No matrix for this row.")
        return
    row = rows[index]
    import pandas as pd
    st.markdown("**Matrix (counts)**")
    st.dataframe(pd.DataFrame(pfm.counts, index=range(1, pfm.width + 1)).T,
                 width="stretch", height=MATRIX_TABLE_HEIGHT)
    try:
        text = to_matrix_csv(pfm)
    except ValueError as error:
        st.error(md_text(error))
        return
    st.download_button("Save matrix (CSV)", text,
                       file_name=download_basename(index, row) + ".csv", mime="text/csv")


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


def _results_tab(bundle, logo_colours):
    """Render the Results tables tab: file toggle, filters, table and the motif panels."""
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
    if full:
        ranges, extents, evalue_max, evalue_extent = _range_filters(rows)
        indices = filter_numeric(rows, indices, ranges, extents, max_column=EVALUE_COLUMN,
                                 max_value=evalue_max, max_extent=evalue_extent)
    count, save = st.columns([3, 1], vertical_alignment="center")
    with count:
        st.markdown(f'<span class="lv-num">{len(indices):,} of {len(rows):,} rows</span>',
                    unsafe_allow_html=True)
    with save:
        st.download_button("Download filtered table (CSV)",
                           rows_to_csv(rows, indices, columns),
                           file_name=f"{stem}_filtered.csv", mime="text/csv")
    left, right = st.columns(2)
    # A new file or filter result gets a new key, so no old positional selection carries over.
    key = table_key((str(bundle.path), choice, *indices))
    previous = st.session_state.get(INDICES_STATE_KEY)
    if previous is not None and previous != key:
        # Also covers reruns interrupted before the old widget was cleaned up.
        st.session_state.pop(previous, None)
    st.session_state[INDICES_STATE_KEY] = key
    with left:
        event = st.dataframe(
            _to_frame(rows, indices, columns), on_select="rerun",
            selection_mode="single-cell", hide_index=True,
            width="stretch", height=TABLE_HEIGHT, key=key)
    selected = selected_row_index((), indices, event.selection.cells)
    with right:
        with st.container(height=PANEL_HEIGHT, border=True):
            pfm = _motif_panel(rows, selected, logo_colours)
        with st.container(height=PANEL_HEIGHT, border=True):
            _matrix_panel(rows, selected, pfm)


def _theme_type():
    """Return ``"light"`` or ``"dark"`` for the active theme (light if unknown)."""
    try:
        value = st.context.theme.type
    except Exception:  # Older Streamlit, or a runtime without theme information.
        return "light"
    return value if value in ("light", "dark") else "light"


def _fig_title(number, text):
    """Show a figure title such as "Fig. 1  Motifs per gene"."""
    st.markdown(f'<div class="lv-fig-title"><span class="lv-fig-no">Fig. {number}</span>'
                f"{esc(text)}</div>", unsafe_allow_html=True)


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
        st.markdown('<div class="lv-logo-card">'
                    + logo_svg(pfm, max_height=LOGO_MAX_HEIGHT, colors=logo_colours)
                    + "</div>", unsafe_allow_html=True)
        st.caption(f"Top motif: {md_text(ranked[0].label)}")
    st.markdown(top_motifs_html(spoke), unsafe_allow_html=True)


def _overview_tab(bundle, logo_colours):
    """Render the Overview tab: the spoke wheel, the flow chart and the gene ledger."""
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
        _fig_title(1, "Motifs per gene")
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
        _fig_title(2, "From query to DBD family to motif")
        st.markdown(flow_svg(flow, palette), unsafe_allow_html=True)
        if flow.fallback:
            st.caption("Band width = result rows (BLAST hit IDs unavailable for this run).")
        else:
            st.caption("Band width = distinct BLAST hits; a hit can feed more than one band.")
        st.divider()
        _fig_title(3, "BLAST hits reaching each stage, per gene")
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


def _sidebar_logo():
    """Show the Lverage logo at the top of the sidebar, if it is available."""
    data = load_logo_bytes()
    if data is not None:
        with st.sidebar:
            with st.container(key="lv-sidebar-logo"):
                st.image(data, width="stretch")


def _start_path():
    """Return the folder the viewer was started with, or from the text box (or "")."""
    path = output_dir_from_args()
    if not path:
        path = st.text_input("Output folder path")
    return path


def _rename_section(run_dir):
    """Offer renaming in the sidebar; return the new path after a rename, else None."""
    with st.sidebar:
        reason = rename_block_reason(run_dir)
        if reason is not None:
            st.caption(md_text(reason))
            return None
        digest = hashlib.sha1(str(run_dir).encode()).hexdigest()[:10]
        with st.expander("Rename run"):
            new_name = st.text_input("New name", value=read_run_name(run_dir),
                                     key="rename_input_" + digest)
            if not st.button("Rename", key="rename_button_" + digest):
                return None
            try:
                new_path = rename_run(run_dir, new_name)
            except (ValueError, OSError) as error:
                st.error(md_text(error))
                return None
            return new_path if new_path != Path(run_dir) else None


def _run_labels(runs):
    """Map each run folder name to a unique display name."""
    names = {r.name: read_run_name(r) for r in runs}
    counts = {}
    for label in names.values():
        counts[label] = counts.get(label, 0) + 1
    return {folder: (label if counts[label] == 1 else f"{label} ({folder})")
            for folder, label in names.items()}


def _page():
    """Render everything between the logo and the footer."""
    start = _start_path()
    if not start:
        st.info("Enter the path of an Lverage output folder.")
        return
    renamed = st.session_state.get(RENAMED_STATE_KEY, {})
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
        labels = _run_labels(runs)
        pending = st.session_state.pop(PENDING_RUN_STATE_KEY, None)
        if pending in folders:
            st.session_state[picker_key] = pending
        with st.sidebar:
            chosen = st.selectbox("Run", folders, index=0, key=picker_key,
                                  format_func=lambda folder: labels.get(folder, folder))
        path = str(parent / chosen)
    if Path(path).is_dir():
        new_path = _rename_section(path)
        if new_path is not None:
            if parent is not None:
                st.session_state[PENDING_RUN_STATE_KEY] = new_path.name
            else:
                st.session_state[RENAMED_STATE_KEY] = {**renamed, start: str(new_path)}
            st.rerun()
    try:
        bundle = _cached_bundle(path, _signature(path) if Path(path).is_dir() else ())
    except BundleError as error:
        hint = ("" if Path(path).is_dir() else
                " If this run was renamed, open its new folder or the parent folder.")
        st.error(md_text(str(error) + hint))
        return
    st.title(md_text(read_run_name(Path(path).resolve())))
    md = bundle.metadata
    def meta(*keys):
        return md_text(_get(md, *keys))

    st.caption(
        f"Completion: {meta('completion')} \\| "
        f"Genes: {meta('summary', 'genes_completed')}/{meta('summary', 'genes_total')} "
        f"completed, {meta('summary', 'genes_failed')} failed \\| "
        f"BLAST databases: {meta('references', 'blast_databases', 'mode')}")
    for name in bundle.missing:
        st.warning(f"Expected file not found: {md_text(name)}")
    for warning in bundle.warnings:
        st.warning(md_text(warning))
    if "results.csv" in bundle.missing:
        st.warning("results.csv is missing: the run may still be in progress or may have "
                   f"been stopped (completion: {meta('completion')}).")
    with st.sidebar:
        schemes = list(LOGO_SCHEMES)
        remembered = st.session_state.get(LOGO_SCHEME_STATE_KEY, DEFAULT_LOGO_SCHEME)
        scheme = st.selectbox("Logo colours", schemes,
                              index=schemes.index(remembered) if remembered in schemes else 0)
        st.session_state[LOGO_SCHEME_STATE_KEY] = scheme
    logo_colours = LOGO_SCHEMES[scheme]
    tab_overview, tab_results, tab_errors, tab_info = st.tabs(
        ["Overview", "Results tables", "Errors", "Run info"])
    with tab_overview:
        _overview_tab(bundle, logo_colours)
    with tab_results:
        _results_tab(bundle, logo_colours)
    with tab_errors:
        if "errors.csv" in bundle.missing:
            st.info("No errors file to show.")
        else:
            _errors_tab(bundle)
    with tab_info:
        _info_tab(bundle)


def main():
    """Render the viewer."""
    st.set_page_config(layout="wide", page_title="Lverage results")
    st.markdown(style_block(), unsafe_allow_html=True)
    _sidebar_logo()
    _page()
    st.markdown(footer_html(), unsafe_allow_html=True)


main()
