"""Streamlit UI for browsing an Lverage output folder (read-only)."""

import hashlib
import os
from pathlib import Path
import sys

import streamlit as st

from lverage.gui.bundle import (
    BundleError, filter_rows, find_runs, has_motif, load_bundle, md_text, parse_pfm,
    resolve_output_dir, selected_row_index)
from lverage.gui.logo import logo_svg
from lverage.gui.motif_formats import (
    download_basename, motif_id_for, motif_name_for, to_jaspar, to_matrix_csv,
    to_meme, to_transfac)

HIDDEN_COLUMN = "Motif PFM JSON"
NUMERIC_COLUMNS = ("Global Alignment Identity Percent", "JASPAR Tool DBD Identity Ratio")
FORMATS = {"MEME": (to_meme, ".meme"), "JASPAR": (to_jaspar, ".jaspar"),
           "TRANSFAC": (to_transfac, ".transfac")}
FORMAT_STATE_KEY = "motif_format_choice"
INDICES_STATE_KEY = "_results_indices"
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
                 for n in ("results.csv", "errors.csv", "metadata.json"))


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


def _motif_panel(bundle, index):
    """Top panel: motif name, logo and the motif download. Returns the parsed PFM or None."""
    if index is None:
        st.info("Select a row to see its motif.")
        return None
    row = bundle.results[index]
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
    st.markdown(logo_svg(pfm, max_height=LOGO_MAX_HEIGHT), unsafe_allow_html=True)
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


def _matrix_panel(bundle, index, pfm):
    """Bottom panel: the counts matrix and its CSV download."""
    if index is None:
        _placeholder("The motif matrix appears here once a row is selected.")
        return
    if pfm is None:
        _placeholder("No matrix for this row.")
        return
    row = bundle.results[index]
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


def _results_tab(bundle):
    """Render the Results tab: filters, table and the two motif panels."""
    rows = bundle.results
    columns = bundle.result_columns
    visible = [c for c in columns if c != HIDDEN_COLUMN]
    genes = sorted({r.get("Gene", "") for r in rows})
    with st.sidebar:
        st.header("Filters")
        chosen = st.multiselect("Gene", genes)
        column = st.selectbox("Search column", ["Any column"] + visible)
        text = st.text_input("Search text")
        motif_only = st.checkbox("Only rows with a motif", value=True)
    indices = filter_rows(rows, genes=chosen, column=None if column == "Any column" else column,
                          text=text, motif_only=motif_only)
    with st.sidebar:
        st.write(f"{len(indices)} of {len(rows)} rows")
    left, right = st.columns(2)
    # A new filter result gets a new key, so no old positional selection carries over.
    key = table_key((str(bundle.path), *indices))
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
            pfm = _motif_panel(bundle, selected)
        with st.container(height=PANEL_HEIGHT, border=True):
            _matrix_panel(bundle, selected, pfm)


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


def main():
    """Render the viewer."""
    st.set_page_config(layout="wide", page_title="Lverage results")
    path = output_dir_from_args()
    if not path:
        path = st.text_input("Output folder path")
        if not path:
            st.info("Enter the path of an Lverage output folder.")
            return
    parent = None
    runs = find_runs(path)
    if runs:
        parent = Path(path).resolve()
        key = "run_choice_" + hashlib.sha1(str(parent).encode()).hexdigest()[:10]
        with st.sidebar:
            chosen = st.selectbox("Run", [r.name for r in runs], index=0, key=key)
        path = str(parent / chosen)
    try:
        bundle = _cached_bundle(path, _signature(path) if Path(path).is_dir() else ())
    except BundleError as error:
        st.error(md_text(error))
        return
    run_name = Path(path).resolve().name
    if parent is not None:
        st.title(f"{md_text(parent.name)} / {md_text(run_name)}")
    else:
        st.title(md_text(run_name))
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
    tab_results, tab_errors, tab_info = st.tabs(["Results", "Errors", "Run info"])
    with tab_results:
        if "results.csv" in bundle.missing:
            st.info("No results to show.")
        else:
            _results_tab(bundle)
    with tab_errors:
        if "errors.csv" in bundle.missing:
            st.info("No errors file to show.")
        else:
            _errors_tab(bundle)
    with tab_info:
        _info_tab(bundle)


main()
