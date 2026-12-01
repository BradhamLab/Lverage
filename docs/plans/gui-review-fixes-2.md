# Plan: GUI viewer, second-review fixes

Status: on 2026-11-29 the user approved second-review findings 1–6, with exact
numbers for #3. This follows the earlier GUI plans in `docs/plans/`:
`gui-viewer.md`, `gui-results-layout.md` and `gui-review-fixes.md`. All of that
work is implemented and uncommitted on `refactor-v2`.
**Do not commit or push. Do not install or upgrade packages.**

Env: `/opt/miniconda3/envs/lverage-v2` (streamlit 1.67.0, Biopython 1.88).

Files in scope:
- `src/lverage/gui/app.py`, `bundle.py`, `motif_formats.py`
- `tests/v2/test_gui_app.py`, `test_gui_bundle.py`, `test_gui_motif_formats.py`

Leave `.vscode/` alone. Do not stop any process you did not start: a
`lverage-gui` server on port 8501 (PID 83867) is not yours.

## Fixes

### 1. Escaping tests cover too little
`md_escape` is used at all of these places, but no test fails if it is removed
from any of them:
- the no-motif detail lines (`app.py` ~104-106)
- Species and DBD identity in the `<small>` caption (~116-117)
- `bundle.warnings` (~263)
- the PFM and writer error messages (~111, 129, 154)

Change `tests/v2/test_gui_app.py`:
- Put the injection string `![x](https://example.invalid/t.gif)` into Gene,
  Ortholog Species and Hit Pfam Name in a temporary bundle. Do this for a motif
  row and for a no-motif row.
- Select each row in turn and assert that no rendered markdown, caption, info,
  error or warning element contains a raw `![`.
- Add a case where the injection appears in a load warning. A non-standard
  results header is one way, if the warning text includes CSV content.
  Otherwise skip it and say so in the report.
- Add a case where an error message includes cell text. If parse errors never
  include cell content, note that in the report instead of forcing a test.

Each new assertion must fail when the `md_escape` call it covers is removed.
Check this by temporarily editing a copy, not the real file. Report which ones
you checked.

### 2. Newlines in CSV values change the Markdown layout
- Make every CSV- or metadata-derived string shown as Markdown go through one
  helper that collapses whitespace and then escapes. For example, add
  `md_text(value) = md_escape(" ".join(str(value).split()))` in `bundle.py`, or
  change `md_escape` itself if nothing relies on it keeping newlines.
- Reuse `motif_formats._text` for the whitespace collapsing if that is
  cleaner.
- Use it at every place listed in #1, plus the motif heading.
- Tests:
  - Unit test: `"Homo\n===\nx"` turns into a single line with no newline.
  - AppTest: with that Species, the caption markdown body contains no newline
    from the cell, and no `===` line on its own.

### 3. Exact number output
In `motif_formats.py` (`_number`, ~56-60):
- Format non-integer values with `repr(float(value))`, the shortest string that
  reads back to the same float. Whole numbers stay integers (`12.0` → `12`).
- Apply this everywhere `_number` is used: JASPAR, TRANSFAC and the matrix CSV.
- Leave MEME probabilities at 6 decimals. That is the MEME convention, and the
  plan for the MEME writer did not change.
- Check that no `repr` output contains an exponent that a target format can't
  read. Very small or large values such as `1e-05` are valid floats for
  Biopython's JASPAR/TRANSFAC parsers and for CSV. Confirm this with the
  round-trip tests.
- Tests:
  - `12.3456789` round-trips exactly through JASPAR, TRANSFAC and CSV.
  - `1e-05` round-trips exactly too.
  - Update existing expectations that assumed `.6g`.

### 4. Unexpected metadata types crash the page (pre-existing)
- In the Run info tab (`app.py` ~225-226), join `result_columns` and
  `error_columns` only when the value is a list or tuple of strings. Otherwise
  show `"unknown"`.
- Check every other metadata access in `app.py` that assumes a type, such as
  `summary` being a dict or `references.blast_databases` being a dict, and make
  each one fall back to `"unknown"` instead of raising.
- Test (AppTest): a temporary bundle with `"result_columns": 5`, `"summary": "x"`
  and `"references": []`. The page renders with no exception and shows
  `unknown`.

### 5. Selection carries over to a different folder
- Include the bundle path in the table key, for example
  `table_key((str(bundle.path), *indices))`, so a different folder always gets a
  new widget.
- The stale-key cleanup must still work.
- Test: a unit test that the key differs for two paths with the same indices,
  and is the same for the same path and indices. Add an AppTest too if
  switching folders can be driven through the folder text box.

### 6. Nits
- Add one-line docstrings to `_signature` and `_cached_bundle` in `app.py`.
- Leave the `pop` of the previous table key in place. Add a short comment
  saying it covers interrupted reruns.

## Acceptance criteria
1. Each fix is in place with its test.
2. The full suite passes:
   `/opt/miniconda3/envs/lverage-v2/bin/python -m unittest discover -s tests/v2 -p 'test_*.py'`.
   Report the counts; the only skips should be the 2 existing real-tool tests.
3. For #1, report the mutation check: which `md_escape` removals now fail which
   test.
4. Headless check:
   - Run `STREAMLIT_SERVER_HEADLESS=true python -m lverage.gui tests/v2/fixtures/gui_bundle --port <free port>`.
   - Confirm health is `ok` and the server listens on localhost.
   - Stop only that PID.
5. No commits or pushes. No files outside the scope list are changed.
