# Plan: Results tab layout fix and one-click selection

Status: requested by the user on 2026-11-28. This follows `docs/plans/gui-viewer.md`;
read that plan for the full GUI context. Branch: `refactor-v2`.
The GUI work is in the working tree and not yet committed. **Do not commit or push.**

## Goal

Rearrange the Results tab of the Streamlit viewer (`src/lverage/gui/app.py`) into
a stable 2×2 grid. Selecting a table row must show its motif straight away.

## Current state (as of this plan)

- `_results_tab` uses `st.columns([3, 2])`. The left column holds
  `st.dataframe(..., on_select="rerun", selection_mode="single-row", key="results_table")`.
  Its height is not fixed.
- In the right column, `_show_motif` renders the following, one after another,
  with no fixed heights:
  - subheader and caption
  - logo (`st.markdown(logo_svg(pfm), unsafe_allow_html=True)`)
  - "Matrix (counts)" dataframe
  - format selectbox
  - "Save motif" and "Save matrix (CSV)" download buttons
  
  Because nothing has a fixed height, the panels jump around when the selection
  changes.
- Selection bug: with `selection_mode="single-row"`, a row is selected only when
  the user clicks the row-selector checkbox at the left edge of the row.
  Clicking a cell does nothing, but the user expects it to select the row.
- The filters are in `st.sidebar`. The "N of M rows" text is written above the
  columns.
- Installed version: streamlit 1.67.0 in `/opt/miniconda3/envs/lverage-v2`.
  It supports the `single-cell` selection mode and
  `st.container(height=...)`. `pyproject.toml` currently pins
  `gui = ["streamlit>=1.35"]`.

## Required layout

- Keep `st.set_page_config(layout="wide", ...)`.
- `left, right = st.columns(2)`: two equal columns.
- **Left column (the table):**
  - The results table fills the left half at full height and scrolls inside
    itself.
  - Give `st.dataframe` an explicit `height` equal to the combined height of the
    two right-hand panels plus the vertical gap between them. The top and bottom
    edges should line up with the right column.
  - Keep the filters in the sidebar, where they already are, so they don't take
    height from the table.
  - Put the "N of M rows" line in the sidebar under the filters, or as a caption
    in the left column above the table. If it goes in the left column, take its
    height off the table height so the edges still line up.
- **Right column:** two containers of identical fixed height, one under the
  other, each created with `st.container(height=PANEL_HEIGHT, border=True)`.
  - **Top panel (motif):**
    - Subheader with the motif name and gene.
    - Caption with the species and DBD identity.
    - The logo, sized to fit inside the panel without scrolling for typical
      motif widths up to about 20 positions. Size the SVG from the panel height,
      and make it scale to the panel width (for example `width="100%"` with a
      `viewBox`).
    - The format selectbox and the **Save motif** button.
  - **Bottom panel (matrix):**
    - "Matrix (counts)" heading.
    - The A/C/G/T × position counts table.
    - The **Save matrix (CSV)** button.
  - Empty states go inside the panels, so the grid keeps its shape:
    - **No row selected:** an info message in the top panel, "Select a row to
      see its motif.", and an empty or placeholder bottom panel.
    - **Row without a motif:** the existing "no motif" info and row details in
      the top panel; a short placeholder in the bottom panel.
    - **Invalid PFM:** the `st.error` in the top panel; a placeholder in the
      bottom panel.
- Use module-level constants for the heights, for example
  `PANEL_HEIGHT = 380`, with `TABLE_HEIGHT` derived from it. Pick values that
  look square-ish on a typical 1440–1920 px wide screen.
- Streamlit cannot measure the viewport, so "equal squares" means equal fixed
  heights in equal-width columns, not exact squares. Note this in a code
  comment.
- Split `_show_motif` into two functions, one per panel (for example
  `_motif_panel` and `_matrix_panel`), so each renders into its own container.

## One-click selection

- Make a click on any cell of a row select that row. The motif should show in
  the same rerun, with no checkbox click.
- Use `selection_mode=["single-row", "single-cell"]`, or `"single-cell"` alone
  if combining modes misbehaves.
- Read the row from `event.selection.rows` if present, otherwise from
  `event.selection.cells`.
- Check the actual shape of `cells` in streamlit 1.67 by reading its source
  under the env's `site-packages`. It is expected to be a list of
  `(row_position, column_name)` pairs.
- Extend the pure helper `selected_row_index` in `bundle.py`, or add a new pure
  helper, that takes both the row list and the cell list and returns the
  original row index or `None`. Unit-test it for:
  - row-only
  - cell-only
  - both present (rows win)
  - empty
  - a position out of range
- Find the earliest streamlit version that supports `single-cell` selection
  (with multiple selection modes, if you use them) and the `height` argument of
  `st.container` and `st.dataframe`. Raise the `gui` extra's lower bound in
  `pyproject.toml` to that version, and update the README if it mentions a
  version.
- If the new bound is at least the version that added `width="stretch"` to
  `st.dataframe`, replace `use_container_width=True` with `width="stretch"`
  everywhere in `app.py` to remove the deprecation warning. Otherwise leave it.

## Files to touch

- `src/lverage/gui/app.py`: the layout and selection.
- `src/lverage/gui/logo.py`: only if the logo needs a responsive width or
  height option. Keep the existing `logo_svg` signature backward compatible,
  and keep its tests passing.
- `src/lverage/gui/bundle.py`: the selection helper.
- `tests/v2/test_gui_bundle.py`: helper tests.
- `tests/v2/test_gui_app.py`: AppTest checks (see below).
- `tests/v2/test_gui_logo.py`: only if `logo.py` changes.
- `pyproject.toml`: the version bound.
- `README.md`: only if a version or the layout description needs updating.

Do not touch the pipeline, `cli.py`, the output formats or the Errors and Run info
tabs (apart from the `width` change above).

## Tests

- All existing tests stay green:
  `/opt/miniconda3/envs/lverage-v2/bin/python -m unittest discover -s tests/v2 -p 'test_*.py'`.
- Unit tests for the selection helper, as listed above.
- AppTest:
  - The Results tab renders two columns.
  - The right column contains two containers. Assert on their `height` if
    AppTest exposes it.
  - With no selection, the top panel shows the "Select a row" info.
  - If AppTest can set a dataframe selection, through session state for the
    `results_table` key or otherwise, test that selecting a motif row renders the
    motif subheader and both download buttons. If it can't, say so in the report
    rather than faking it.
- Headless smoke check:
  - Run
    `python -m streamlit run src/lverage/gui/app.py --server.headless true --server.port <free port> -- tests/v2/fixtures/gui_bundle`.
  - Confirm `/_stcore/health` returns `ok`.
  - Stop the server cleanly.

## Acceptance criteria

1. Equal left and right columns. The table's height matches the two stacked
   right panels, and it scrolls internally.
2. The two right panels have identical fixed heights, and their size doesn't
   change between the states: no selection, no-motif row, invalid PFM, motif
   row.
3. Save motif (with format picker) is inside the motif panel; Save matrix (CSV)
   is inside the matrix panel.
4. Clicking a row's cell selects it and shows its motif in one step.
5. The full test suite passes; report the counts and skips.
6. No commits or pushes. Nothing outside the files listed above is changed.
