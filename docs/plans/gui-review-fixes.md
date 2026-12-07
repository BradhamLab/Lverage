# Plan: GUI viewer review fixes

Status: on 2026-11-28 the user approved review findings 1–14 plus the docstring
convention (15). This follows `docs/plans/gui-viewer.md` and
`docs/plans/gui-results-layout.md`, which are already implemented and
uncommitted. Read both plans for context. Branch: `refactor-v2`.
**Do not commit or push. Do not install or upgrade packages.**

Env: `/opt/miniconda3/envs/lverage-v2` (streamlit 1.67.0, Biopython 1.88).
The supported range is `streamlit>=1.49`. Keep it.

Files in scope:
- `src/lverage/gui/app.py`, `bundle.py`, `motif_formats.py`, `logo.py`, `__main__.py`
- `tests/v2/test_gui_*.py` and `tests/v2/fixtures/`
- `README.md`, only for the new `--host` flag

Leave `.vscode/` alone. Do not touch the pipeline or `cli.py`.

A reviewer reproduction script for findings 1 and 2 is at
`/private/tmp/claude-501/-Users-shinthomas-Projects-Lverage/8b1afb8f-8bb2-47e6-8a2f-0f493adbdf58/scratchpad/stale.py`.
It is useful as a reference for the new tests.

## Fixes

### 1. Cell clicks ignored after a row checkbox is ticked (High)
- Cause: in 1.67 the frontend blends row and cell selections additively, so
  `rows` and `cells` can both be filled. `selected_row_index` lets rows win, so
  the ticked row stays shown.
- Change: in `app.py`, set `selection_mode="single-cell"` only, with no row mode.
  Read the row from `event.selection.cells[0][0]`.
- Keep `selected_row_index` backward compatible: it still accepts rows, and the
  existing tests stay. The app should only pass cells.
- Test (AppTest): a cell selection shows that row. Also assert that the
  dataframe's selection mode no longer includes row selection, by checking the
  proto or the element's attributes.

### 2. Stale selection after a filter change (High)
- Cause: in 1.67, `st.dataframe` keeps the positional selection when its data
  changes, and that position is mapped through the new filtered indices.
- Change: store `tuple(indices)` in `st.session_state` (for example
  `"_results_indices"`). When it differs from the previous run, clear the table
  selection before the dataframe is created, so it shows nothing selected.
  - One way: delete `st.session_state["results_table"]`.
  - Another: give the table a key derived from the filter state (for example a
    short hash of the indices).
  - Pick the approach that works in both 1.49 and 1.67 semantics.
- Test (AppTest):
  - Select position 0 and confirm GENE1's motif is shown.
  - Change the Gene filter to GENE2.
  - Assert the "Select a row to see its motif." info is shown and no motif
    subheader is shown.

### 3. Matrix table clips the T row (Medium)
- Set the matrix `st.dataframe` height to fit a header plus 4 rows:
  1.67 rows are 35 px, so 35×5 + 2 = 177. Use `MATRIX_TABLE_HEIGHT = 180`.

### 4. Motif panel overflows 400 px (Medium)
- `LOGO_MAX_HEIGHT` ≈ 135.
- Merge the subheader and caption into one compact block. For example, a bold
  title line plus a small caption line, or `st.markdown` with a `####` heading.
  It must keep the motif name and gene visible; tests look for them.
- Add `display:block` to the SVG's style in `logo.py`, but only when
  `max_height` is given. This removes the inline baseline gap. Keep the default
  output unchanged.
- Keep `PANEL_HEIGHT = 400`.

### 5. CSV text rendered as Markdown (Medium)
- Add a pure helper `md_escape(text: str) -> str`, in `bundle.py` or a small new
  `gui/text.py`. It backslash-escapes the Markdown and Streamlit-specific
  characters `` \ ` * _ { } [ ] ( ) # + - . ! | $ : < > ~ ``.
- Use it for every CSV-derived value interpolated into `st.write`, `st.markdown`,
  `st.subheader`, `st.caption`, `st.info` or `st.error` text:
  - Gene, Species, Hit Pfam, Motif Name and DBD identity.
  - Any error message that includes cell content.
- Run statuses that come from `metadata.json` are also untrusted file content:
  escape those too.
- Tests:
  - Unit test for `md_escape`.
  - AppTest with a temporary bundle whose Motif Name is
    `![x](https://example.invalid/t.gif)`. Assert that the rendered markdown
    body contains the escaped form, not a raw `![`.

### 6. Launcher exposes the viewer on the network (Medium)
- `__main__.py`:
  - Pass `--server.address localhost` by default.
  - Add `--host HOST` to override it. Help text: "address to listen on; use
    0.0.0.0 to allow other machines (exposes results on the network)".
  - Always pass `--browser.gatherUsageStats false`.
- When no folder is given, `app.py` shows a folder-path text box. Keep it, but
  it now listens on localhost only by default. Note this in the README.
- README GUI section: one sentence on `--host`.
- Tests: the mocked `subprocess.run` receives `--server.address localhost` by
  default, the custom value with `--host`, and `--browser.gatherUsageStats false`.

### 7. MEME MOTIF line has a multi-word alternate name (Medium)
- The MEME minimal format is `MOTIF <id> [<alt-name>]`, where each part is a
  single whitespace-free token.
- Change `motif_name_for`, or the MEME writer specifically, so the MEME alt name
  is `"|".join(safe_identifier(part) for part in parts)`.
- JASPAR and TRANSFAC may keep the readable name, after the whitespace
  normalisation in #10.
- Test: the MEME `MOTIF` line has exactly 3 whitespace-separated tokens. Keep
  the Biopython round-trip.

### 8. Missing tests (Medium)
In `test_gui_app.py`, add a helper `_panel_heights(at)` that returns the
pixel heights of the right-column containers. Then assert `[400, 400]` for
each of:
- no selection
- a no-motif row
- an invalid-PFM row (build a temporary bundle by copying the fixture and
  putting a bad `Motif PFM JSON` in one motif row)
- a motif row

Also:
- For the motif row, assert there are two download buttons (`at.get("download_button")`
  or the equivalent): "Save motif" in the top panel and "Save matrix (CSV)" in
  the bottom one.
- For the invalid-PFM row, assert that an error element is shown and there is
  no exception.
- The new tests for #1 and #2 above.

### 9. Overflow crashes (Low)
In `parse_pfm`, raise `ValueError` for both of these:
- `float(value)` raising `OverflowError` (for example a 400-digit JSON integer)
- any column whose total is not finite (for example `[1e308]` in two bases)

Add both to the invalid-input tests.

As a safety net, the app's motif panels should catch `ValueError` from the
writers too, and show `st.error` rather than a traceback.

### 10. Newlines and tabs in CSV text corrupt the files (Low)
- In `motif_name_for` (and anywhere a CSV value goes into a writer), normalise
  each part with `" ".join(part.split())`.
- Test: Species `"Homo\nsapiens"` produces JASPAR, TRANSFAC and MEME output that
  Biopython parses back to the same counts.

### 11. TRANSFAC consensus and format (Low)
- Implement Biopython's degenerate-consensus rule per column, using frequencies:
  - If the top base's frequency is > 0.5 and > 2 × the second, use that base.
  - Otherwise, if the top two together are > 0.75, use their two-base IUPAC
    code (AC=M, AG=R, AT=W, CG=S, CT=Y, GT=K).
  - Otherwise use `N`.
- Check the exact thresholds and comparisons against
  `Bio.motifs.Motif.degenerate_consensus` in the installed Biopython 1.88, and
  match them.
- Test: compare against `Bio.motifs.Motif(counts=...).degenerate_consensus` for
  several columns, including an A=3/C=3 tie, which should give `M`.
- Add an `XX` line between `DE` and `P0`. The Biopython round-trip must still pass.

### 12. Lossy number formatting (Low)
- Use the `.6g` format for non-integer counts in JASPAR, TRANSFAC and the matrix
  CSV. Whole numbers stay integers.
- In MEME, set `nsites = max(1, round(column-1 total))`.
- Tests:
  - A PFM with values like 0.0003 round-trips exactly through the CSV and
    JASPAR writers.
  - A PFM whose column totals are below 0.5 gives `nsites= 1`.

### 13. Environment variable overrides the CLI folder (Low)
- In `app.py`, take the folder from the script arguments (after `--`) first,
  and only fall back to `LVERAGE_GUI_OUTPUT_DIR` when no argument is given.
- Test: the pure resolver function, or an AppTest with both set, shows that
  the argument wins.

### 14. Format choice resets (Low)
- Keep the chosen motif format in `st.session_state` under its own key (for
  example `"motif_format_choice"`), and set the selectbox's `index` from it.
  - Alternative: render the selectbox in every state.
- The user's choice must survive viewing a no-motif row and then a motif row
  again.
- Test this with AppTest if the selectbox can be driven. Otherwise unit-test
  the helper that picks the index.

### 15. Conventions
- Add numpydoc docstrings (summary, Parameters, Returns, Raises where relevant)
  to every public function and class in `bundle.py`, `motif_formats.py`,
  `logo.py` and `__main__.py`, matching the style in `src/lverage/alignment.py`
  and `src/lverage/jaspar.py`.
- Private helpers in `app.py` need only a one-line docstring.
- Remove the unused first element of each `FORMATS` value in `app.py`, or
  derive `WRITERS` from `FORMATS`, so there is one source of truth.

## Acceptance criteria
1. Each fix above is in place with the test named for it.
2. The full suite passes:
   `/opt/miniconda3/envs/lverage-v2/bin/python -m unittest discover -s tests/v2 -p 'test_*.py'`.
   Report the counts; the only skips should be the 2 existing real-tool tests.
3. Headless check:
   - Run `python -m lverage.gui tests/v2/fixtures/gui_bundle --port <free port>`
     with `STREAMLIT_SERVER_HEADLESS=true` set, so the first-run email prompt
     does not block.
   - Confirm `http://localhost:<port>/_stcore/health` returns `ok` and that
     the server is bound to localhost only, for example with `lsof -iTCP -sTCP:LISTEN -P`.
   - Stop only that process, by the PID listening on that port.
   - Do not touch any other process, such as an existing server on port 8501.
4. No commits or pushes. No files outside the scope list are changed.
5. The report says which items could not be verified without a real browser, or
   without MEME Suite (#7).
