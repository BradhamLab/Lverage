# Plan: exact results columns, and a run picker in the GUI

Status: requested by the user on 2026-11-30. Branch `run-output-and-gui`, made
from `gui-viewer`, which is already checked out.
**Do not commit or push. Do not install or upgrade packages.**

Env: `/opt/miniconda3/envs/lverage-v2` (Python 3.11, streamlit 1.67.0, Biopython 1.88).
Test command:
`/opt/miniconda3/envs/lverage-v2/bin/python -m unittest discover -s tests/v2 -p 'test_*.py'`
The only skips should be the 2 existing real-tool tests.

Leave `.vscode/` alone. A `lverage-gui` server may be running on port 8501 and
is not yours; do not stop it.

## Background (already checked by the planner)

- `src/lverage/cli.py` defines `RESULT_HEADERS` with exactly the 10 required
  columns, in this order: Gene, Ortholog Species, BLAST Description,
  Query Pfam Name, Hit Pfam Name, Global Alignment Identity Percent,
  Motif Name, JASPAR Tool DBD Identity Ratio, Motif PFM JSON, ORF ID.
- `_Bundle.finish` is the only code that writes `results.csv`:
  - It goes through `_write_csv` with a `csv.DictWriter(fieldnames=RESULT_HEADERS)`.
    The default `extrasaction="raise"` rejects extra keys.
  - Each row starts as `{h: "" for h in RESULT_HEADERS}`.
- `LverageRecord.headers` in `records.py` (which includes "Ortholog Species
  Name" and "Ortholog Species Tax ID") is not written to any CSV. It is used only
  in two places:
  - the pipeline's in-memory `LverageRecord` objects;
  - `tests/v2/test_lverage_record.py`.
  
  The CLI reads only the motif record's own `get_headers()`/`get_values()` to
  pick out Motif Name, the DBD identity and the PFM.
- `docs/` (excluding `docs/_build/`) and `scripts/` have no example that uses
  `full-pipeline` as a folder name. The only hit is the prose "full-pipeline
  behavior" in `docs/api/pipeline.rst`, which describes the pipeline and is not a
  folder name. Do not change it.
- Do not add a default to `--output-dir`.

## 1. Results columns: tighten the test only

Do not change `cli.py`, `records.py`, `ERROR_HEADERS` or `errors.csv`.

In `tests/v2/test_cli.py`:
- Add a helper `read_header(self, output_dir)`. It returns the first row of
  `results.csv` as a list, read with `csv.reader`.
- In `test_csv_quotes_commas_newlines_and_matrix_json`, replace
  `self.assertEqual(set(rows[0]), set(RESULT_HEADERS))` with an exact
  list-and-order check:
  `self.assertEqual(self.read_header(self.root / "bundle"), RESULT_HEADERS)`.
- Also assert, as a literal list, that the header equals the 10 names above.
  This way, if someone changes `RESULT_HEADERS` itself, the test fails.
- Add the same exact-header assertion to
  `test_no_orfs_and_no_blast_hits_are_successful_with_blank_downstream_cells`,
  for the `no-orfs` folder. That covers a run with only blank downstream cells.

## 2. GUI: parent folder holding many runs

### `src/lverage/gui/bundle.py` (no streamlit import)
- `RUN_PREFIX = "lverage."`
- `is_run_folder(path) -> bool`: True if `path` is a directory that holds at least
  one of `EXPECTED_FILES` as a regular file. Use it in `load_bundle` in place of
  the inline `any(...)` check.
- `find_runs(path) -> list[Path]`:
  - If `path` is not a directory, or `is_run_folder(path)` is True, return `[]`.
    A run folder keeps today's single-run behaviour.
  - Otherwise return its direct subdirectories whose name starts with
    `RUN_PREFIX` and for which `is_run_folder` is True.
  - Sort by name, descending. `lverage.YYYYMMDD_HHMM` names sort
    chronologically, so the newest comes first.
  - Ignore plain files, other subfolders, and `lverage.*` folders with none of
    the expected files. Do not recurse.
  - Catch `OSError` from `iterdir()` and return `[]` in that case.
- Numpydoc docstrings, matching the rest of the module.
- If `load_bundle` is given a folder with no expected files, the `BundleError`
  message should also say that no `lverage.*` run folders were found in it.

### `src/lverage/gui/app.py`
- In `main()`, after the path is resolved (argument, env var or text box) and
  before `_cached_bundle`:
  - `runs = find_runs(path)`.
  - If `runs` is non-empty, render this in `st.sidebar`, above the Filters
    header: `st.selectbox("Run", [r.name for r in runs], index=0, key=...)`.
    - Derive the key from the parent path, for example
      `"run_choice_" + sha1(str(Path(path).resolve()))[:10]`. A different
      parent then starts on its own newest run.
  - Set `path` to the chosen run's folder.
  - If there are no runs, keep the existing behaviour.
- Title: when a run was picked, show `"<parent name> / <run name>"`. Otherwise
  keep the run folder's name. Escape both parts with `md_text`.
- The results table key already includes `bundle.path`, so switching runs clears
  the row selection. Keep that.

### `src/lverage/gui/__main__.py`
- Module docstring and argparse `description`: say it browses an output folder,
  or a parent folder of `lverage.*` run folders.
- Give the `output_dir` positional a `help=`, for example "an Lverage output
  folder, or a parent folder holding lverage.YYYYMMDD_HHMM run folders (the
  newest is shown first)". Keep the existing directory check.

### Docs
- `README.md`, "Viewing results (GUI)" section:
  - Explain that the folder may be a single run, or a parent holding
    `lverage.YYYYMMDD_HHMM` run folders (for example `lverage.20261130_1043`).
  - In the parent case, a sidebar "Run" picker lists the runs newest first, and
    the newest is selected by default.
  - Mention that this applies to the argument, `LVERAGE_GUI_OUTPUT_DIR` and the
    folder box alike.

### Tests
`tests/v2/test_gui_bundle.py`: use `tempfile.TemporaryDirectory`, and copy the
fixture files from `tests/v2/fixtures/gui_bundle/` where real files are needed.
- A single run folder: `is_run_folder` is True and `find_runs` returns `[]`, even
  if it also contains `lverage.*` subfolders.
- A parent holding all of the following, where `find_runs` returns exactly the
  two valid runs, newest first:
  - `lverage.20261129_0900` and `lverage.20261130_1043`, each with files;
  - `lverage.empty`, an empty directory;
  - `other_run`, which has files;
  - a plain file named `lverage.20261201_0000`.
- A folder holding only `metadata.json` counts as a run.
- `find_runs` on a non-existent path or a file returns `[]`.
- `load_bundle` on an empty parent raises `BundleError`, and the message mentions
  `lverage.`.

`tests/v2/test_gui_app.py`, as an AppTest:
- A parent with two copies of the fixture as `lverage.20261129_0900` and
  `lverage.20261130_1043`.
- In the second copy, change one Gene value so the two can be told apart.
- Check that the sidebar "Run" selectbox has options in that order, with the
  newest selected.
- Check that the title contains `lverage.20261130_1043`.
- Select the older run, rerun, and check that the title and table change.
- A single-run path renders no "Run" selectbox.

## Acceptance criteria
1. The exact header test is in place; `cli.py` and `records.py` are unchanged.
2. Run discovery is in `bundle.py`, the picker in `app.py`, and the help text and
   README are updated, with the tests above.
3. No changes for the folder naming (none needed). No `--output-dir` default.
4. The full suite passes. Report the counts.
5. Headless check:
   - Make a temporary parent folder with two `lverage.*` copies of the fixture.
   - Run `STREAMLIT_SERVER_HEADLESS=true python -m lverage.gui <parent> --port <free port>`.
   - Confirm `/_stcore/health` returns `ok`.
   - Stop only that PID.
6. No commits or pushes. The only files changed are:
   - `tests/v2/test_cli.py`
   - `src/lverage/gui/bundle.py`, `app.py`, `__main__.py`
   - `tests/v2/test_gui_bundle.py`, `tests/v2/test_gui_app.py`
   - `README.md`
   - this plan
