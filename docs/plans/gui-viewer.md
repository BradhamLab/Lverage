# Plan: `lverage-gui` — read-only results viewer

Status: approved by the user on 2026-11-28. Branch: `refactor-v2` (at `d79ad3d`).
**Do not commit or push anything.**

## Goal

A Streamlit app that opens one Lverage output folder and lets researchers who
may not be computational browse results, see each motif as a sequence logo and
as a count matrix, and download them in standard formats. It only reads the
folder; it never writes into it.

Launch: `lverage-gui <output-dir>` (also `python -m lverage.gui <output-dir>`).

## The output format it reads (confirmed in `src/lverage/cli.py`)

An output folder contains `results.csv`, `errors.csv`, `orfs.fasta`,
`metadata.json`. The GUI uses the first three files below; it ignores `orfs.fasta`.

**`results.csv`**: UTF-8 CSV, header row, columns in exactly this order
(`cli.RESULT_HEADERS`):

```
Gene, Ortholog Species, BLAST Description, Query Pfam Name, Hit Pfam Name,
Global Alignment Identity Percent, Motif Name, JASPAR Tool DBD Identity Ratio,
Motif PFM JSON, ORF ID
```

- `Motif PFM JSON` is either empty or a compact JSON object
  `{"A":[...],"C":[...],"G":[...],"T":[...]}`. The values are JASPAR position
  frequency counts: non-negative numbers, sometimes floats like `12.0`. All
  four lists have the same length (the motif width).
- Many rows have **no motif**: `Motif Name` and `Motif PFM JSON` are empty.
  Examples are a BLAST hit with no domain, or a domain pair without a
  prediction. Other cells may also be blank. A blank cell means the stage was
  not reached or does not apply.
- `Global Alignment Identity Percent` (0–100) and
  `JASPAR Tool DBD Identity Ratio` (0–1) are numeric when present.
- **There is no matrix ID and no unique row key.** Rows are not deduplicated,
  and identical-looking rows can occur. The GUI must identify a row by its
  0-based position in the file. Show it to users as a 1-based "Row" number.
- Row order: gene ascending, then DBD identity ratio descending. Keep the file
  order by default.

**`errors.csv`**: columns (`cli.ERROR_HEADERS`):
`Gene, ORF ID, Stage, BLAST Hit ID, BLAST Accession, Query Pfam Name, Hit Pfam Name, Attempted Identifier, Error`.
It may contain only the header row.

**`metadata.json`** (`schema_version` 3). The GUI uses these keys:
- `completion`: `in-progress` / `completed` / `failed` / `intentionally-stopped`
- `summary`: `genes_total`, `genes_completed`, `genes_failed`,
  `genes_partial`, `genes_intentionally_stopped`
- `references.blast_databases.mode`: `per-species` or `combined`
- `settings`: show `identity_threshold_ratio`, `jaspar_hits`,
  `jaspar_inference_blast_evalue_threshold`, `blast_evalue`, `blast_top_n`,
  `blast_top_n_scope`, `stop_after`
- `started_at`, `finished_at`, `tools.lverage.version`
- `result_columns`, `error_columns`

Look up every key defensively and show "unknown" when one is missing.

The CSVs are written only when a run finishes, so a killed or running job can
have `metadata.json` but no CSVs. The app must handle this.

## Files to add or change

| File | Purpose |
|---|---|
| `src/lverage/gui/__init__.py` | Empty package marker. Must not import streamlit. |
| `src/lverage/gui/bundle.py` | Loads the bundle. No streamlit import. |
| `src/lverage/gui/motif_formats.py` | Matrix maths and file writers. No streamlit import. |
| `src/lverage/gui/logo.py` | Draws the sequence logo as an SVG string. No streamlit import. |
| `src/lverage/gui/app.py` | The Streamlit UI. |
| `src/lverage/gui/__main__.py` | CLI launcher: `main(argv=None)`. |
| `pyproject.toml` | Optional extra `gui = ["streamlit>=1.35"]`. Script `lverage-gui = "lverage.gui.__main__:main"`. |
| `tests/v2/fixtures/gui_bundle/` | Synthetic output folder: `results.csv`, `errors.csv`, `metadata.json`, `orfs.fasta`. |
| `tests/v2/test_gui_bundle.py`, `tests/v2/test_gui_motif_formats.py`, `tests/v2/test_gui_logo.py`, `tests/v2/test_gui_app.py` | Tests. |
| `README.md` | Short "Viewing results (GUI)" section: install `pip install -e '.[gui]'`, run `lverage-gui <output-dir>`, and what the screens do. |

Do not change the pipeline, `cli.py` or any output format.

## Module specifications

### `bundle.py`

- `class BundleError(Exception)`.
- `@dataclass Bundle`, with these fields:
  - `path: Path`
  - `results: list[dict[str, str]]`: raw string cells, in file order
  - `result_columns: list[str]`
  - `errors: list[dict[str, str]]`
  - `error_columns: list[str]`
  - `metadata: dict`: `{}` if absent
  - `missing: list[str]`: names of expected files that are absent
- `load_bundle(path) -> Bundle`:
  - Raise `BundleError` if `path` is not a directory, or if none of
    `results.csv`, `errors.csv` or `metadata.json` exists.
  - Read the CSVs with `csv.DictReader` and `encoding="utf-8-sig"`.
  - If `results.csv` has a header that differs from `RESULT_HEADERS`, still
    load it. Record a warning string in `Bundle.warnings: list[str]` instead
    of failing.
  - Import the expected header lists from `lverage.cli`
    (`RESULT_HEADERS`, `ERROR_HEADERS`). `cli.py` has no heavy import-time
    side effects. If that import is ever a problem, duplicate the lists and
    add a test asserting that they equal the `cli` ones.
  - Invalid JSON in `metadata.json` adds a warning; it does not raise.
- `@dataclass Pfm` with `counts: dict[str, list[float]]` (keys exactly `A`,
  `C`, `G`, `T`), plus a `width` property.
- `parse_pfm(cell: str) -> Pfm | None`:
  - Return `None` for an empty or whitespace cell.
  - Raise `ValueError` with a clear message for any of these:
    - invalid JSON
    - not an object
    - keys other than exactly A, C, G, T
    - lists of unequal length, or width 0
    - non-numeric, negative, NaN or infinite values
    - a column whose total count is 0
- `has_motif(row) -> bool`: true when `Motif PFM JSON` is non-blank.
- `filter_rows(rows, *, genes=None, column=None, text="", motif_only=False) -> list[int]`:
  - Returns the indices of the rows that pass every filter.
  - `genes`: an exact-match set; `None` or empty means all genes.
  - `column` + `text`: case-insensitive substring match. `column=None` means
    any column.
  - Pure function. The app uses it, and it is unit-tested.

### `motif_formats.py`

All functions take a `Pfm` (from `bundle`) and return `str`. The writers take
`motif_id: str` and `name: str`.

- `probabilities(pfm) -> dict[str, list[float]]`: each column divided by its
  total.
- `information_content(pfm) -> list[float]`: per-position
  `2 + Σ p·log2 p`, using 0·log 0 = 0, with no small-sample correction. Each
  value is within [0, 2].
- `to_meme(pfm, motif_id, name)`: MEME minimal format:
  ```
  MEME version 4

  ALPHABET= ACGT

  strands: + -

  Background letter frequencies
  A 0.25 C 0.25 G 0.25 T 0.25

  MOTIF <motif_id> <name>
  letter-probability matrix: alength= 4 w= <W> nsites= <round(total of column 1)> E= 0
   <pA> <pC> <pG> <pT>      (one line per position, 6 decimals)
  ```
- `to_jaspar(pfm, motif_id, name)`:
  `>{motif_id}\t{name}` followed by one line per base,
  `A  [ c1 c2 ... ]`. Write counts as integers when they are whole numbers;
  otherwise use up to 3 decimals.
- `to_transfac(pfm, motif_id, name)`:
  - Lines `AC {motif_id}`, `XX`, `ID {motif_id}`, `XX`, `DE {name}`, then
    `P0      A      C      G      T`.
  - Then one line per position: a 2-digit 1-based index, the four counts, and
    the IUPAC consensus letter (Biopython's rule is fine; use `N` when no
    base dominates).
  - Then `XX` and `//`.
- `to_matrix_csv(pfm)`: header `base,1,2,...,W`, then rows `A,...`, `C,...`,
  `G,...`, `T,...`. Use the same number formatting as JASPAR. Newlines are
  `\n`.
- `safe_identifier(text) -> str`: replaces any character outside
  `[A-Za-z0-9._-]` with `_`, strips leading and trailing `_`, and returns
  `"motif"` if nothing is left.
- `download_basename(row_index, row) -> str`:
  `f"{safe(gene)}_{safe(motif name)}_row{row_index+1}"`.
- Motif ID and name used in the files:
  - `motif_id = safe_identifier(f"{Motif Name}_row{n}")`, so that it is
    unique within the bundle.
  - `name = f"{Motif Name} | {Gene} | {Ortholog Species}"`, leaving out
    blank parts.

### `logo.py`

- `logo_svg(pfm, *, column_width=40, height=200) -> str`: a self-contained
  `<svg>` string with a `viewBox`, `width` and `height`.
- Each position is a stack. Each letter's height is `p_base × IC`, scaled so
  that 2 bits equals the plot height. Letters are stacked with the smallest at
  the bottom and the largest on top.
- Colours: A `#109648`, C `#255C99`, G `#F7B32B`, T `#D62839`.
- Draw letters as `<text>` elements stretched with
  `transform="translate(x,y) scale(sx,sy)"`, using a bold sans-serif font.
  Skip letters with a height below 0.01 bits.
- Draw a y-axis labelled "bits" with ticks at 0, 1 and 2, and 1-based position
  numbers under the stacks.
- Must be valid XML (tests parse it with `xml.etree.ElementTree`).
- Pure function; no file I/O.

### `app.py` (Streamlit ≥ 1.35)

- Read the output directory from `sys.argv` after `--` (Streamlit passes the
  script's own arguments there).
- If no directory is given, show a text input for a folder path.
- Cache `load_bundle` with `st.cache_data`, keyed on the path and the file
  modification times.
- `st.set_page_config(layout="wide", page_title="Lverage results")`.
- Header: the folder name, plus a one-line status: completion, gene counts,
  BLAST database mode.
- Show `Bundle.missing` and `Bundle.warnings` as `st.warning`.
- If `results.csv` is missing, say that the run may still be in progress or
  may have been stopped, show the completion value, and still show the other
  tabs.
- Tabs: **Results**, **Errors**, **Run info**.

**Results tab**
- Sidebar filters, using `filter_rows`:
  - Gene multiselect (sorted unique values)
  - "Search column" selectbox (`Any column` plus each visible column)
  - Search text input
  - "Only rows with a motif" checkbox, on by default
- Show "N of M rows".
- Two columns, ratio about 3:2:
  - **Left:** `st.dataframe` of the filtered rows.
    - Add a leading 1-based `Row` column.
    - Hide `Motif PFM JSON`.
    - Show the two identity columns as numbers. Blank cells become empty, not
      `NaN` text.
    - Use `on_select="rerun"`, `selection_mode="single-row"`,
      `hide_index=True` and `use_container_width=True`.
    - Map the selected position back to the original row index through the
      filtered index list.
  - **Right**, nothing selected: an info message, "Select a row to see its
    motif."
  - **Right**, row selected, PFM blank: "This row has no motif (the pipeline
    found no JASPAR prediction for it)." Show the row's Gene, Species and Hit
    Pfam.
  - **Right**, row selected, PFM invalid: `st.error` with the `ValueError`
    message. Nothing else breaks.
  - **Right**, row selected, PFM valid:
    - **Top:** subheader with the motif name and the gene, a caption with the
      species and DBD identity, then the logo via
      `st.markdown(svg, unsafe_allow_html=True)`. If that doesn't render in the
      installed version, use `st.image` with the SVG.
    - **Bottom:** "Matrix (counts)" table, A/C/G/T rows × positions 1..W.
    - **Buttons** (`st.download_button`):
      - Format selectbox (`MEME`, `JASPAR`, `TRANSFAC`) plus "Save motif":
        file name `download_basename(...)` + `.meme` / `.jaspar` /
        `.transfac`, MIME `text/plain`.
      - "Save matrix (CSV)": `.csv`, MIME `text/csv`.

**Errors tab**
- `st.dataframe` of `errors.csv`, with its own Gene multiselect and text
  search (reuse `filter_rows`; `motif_only` does not apply).
- If there are no rows: `st.success("No errors were recorded.")`.

**Run info tab**
- The metadata fields listed above as a compact key/value table.
- `st.expander("Raw metadata.json")` with `st.json`.

### `__main__.py`

- `main(argv=None)`:
  - Parse one positional `output_dir`, plus optional `--port`.
  - Exit with code 2 and a clear message if `output_dir` is not a directory.
  - Exit with code 2 if streamlit is not installed, with this message:
    `Install the GUI extra: pip install 'lverage[gui]'`.
- Then run Streamlit on `app.py` with the directory after `--`, via
  `subprocess.run([sys.executable, "-m", "streamlit", "run", str(app_path), *port_args, "--", output_dir])`.
  Return its exit code.

## Tests (`unittest`, matching the repo; CI runs `python -m unittest discover -s tests/v2 -p 'test_*.py'`)

Fixture `tests/v2/fixtures/gui_bundle/`:
- `results.csv` with `cli.RESULT_HEADERS` and at least 6 rows:
  - 2 genes
  - rows with motifs, including one PFM with float counts like `12.0`
  - a row without a motif
  - a row with a blank species
  - two identical-looking motif rows
- `errors.csv`: 2 rows.
- A minimal schema-3 `metadata.json` with `mode: per-species`.
- A small `orfs.fasta`.

Write the fixture by hand.

- `test_gui_bundle.py`:
  - The fixture headers equal `cli.RESULT_HEADERS` / `cli.ERROR_HEADERS`;
    this guards against format drift.
  - Load the fixture: row counts and file order are preserved.
  - Missing `results.csv` goes into `missing` without raising.
  - A non-directory or an empty folder raises `BundleError`.
  - Bad metadata JSON produces a warning.
  - `parse_pfm` accepts a valid cell and returns `None` for a blank one.
  - `parse_pfm` raises `ValueError` for each invalid case listed in the spec.
  - `filter_rows`: gene, column + text (case-insensitive), any column,
    `motif_only`, and combinations.
- `test_gui_motif_formats.py`:
  - `probabilities` columns sum to 1.
  - IC is 2.0 for a one-base column and 0.0 for a uniform column.
  - Round-trip each writer through Biopython:
    - `Bio.motifs.parse(io.StringIO(text), "minimal")`: probabilities match
      within 1e-6.
    - `"jaspar"`: counts match.
    - `"transfac"`: counts match.
  - The matrix CSV parses back to the same counts.
  - `safe_identifier` handles edge cases (spaces, slashes, empty input).
  - `download_basename` format.
- `test_gui_logo.py`:
  - The SVG parses as XML.
  - There is one stack (group) per position.
  - A one-base column produces a letter at full height; a uniform column draws
    no letters.
  - The colours are present.
- `test_gui_app.py`:
  - `unittest.skipUnless(importlib.util.find_spec("streamlit"))`.
  - Use `streamlit.testing.v1.AppTest.from_file(app_path)` with `argv`
    pointing at the fixture (set `sys.argv` or a test hook such as the
    environment variable `LVERAGE_GUI_OUTPUT_DIR`, which `app.py` also
    accepts).
  - Run it and assert:
    - no exception
    - the three tabs exist
    - the default motif filter reduces the row count
  - Use `AppTest` selection if it is supported; otherwise test the
    selection-to-row mapping helper directly as a pure function in `app.py` or
    `bundle.py`.
- `__main__`: tests for a bad directory and missing streamlit (mock
  `importlib.util.find_spec`) → exit 2. Mock `subprocess.run` for the success
  path.

## Environment

- Use the conda env at `/opt/miniconda3/envs/lverage-v2`. It has Python 3.11
  and Biopython 1.88, and `lverage` is installed editable from this repo.
- The user approved installing the GUI dependency into it:
  `/opt/miniconda3/envs/lverage-v2/bin/pip install -e '.[gui]'`, run from the
  repo root. This also registers the `lverage-gui` script.
- Biopython 1.88 can **read** `minimal`, `jaspar` and `transfac`, but cannot
  write `minimal`. That is why the writers are hand-written; Biopython is used
  only in the tests.

## Acceptance criteria

1. `/opt/miniconda3/envs/lverage-v2/bin/python -m unittest discover -s tests/v2 -p 'test_*.py'`
   passes. This means the existing tests plus the new ones. Report the count
   and any skips.
2. `lverage-gui tests/v2/fixtures/gui_bundle` starts. Check it headless, for
   example with `--server.headless true` and a curl to the health endpoint.
   The `AppTest` smoke test passes.
3. In the app:
   - the filters narrow the table
   - selecting a motif row shows the logo and the counts matrix
   - selecting a row without a motif shows the empty state
   - an invalid PFM shows an error without crashing
4. All four downloads (MEME, JASPAR, TRANSFAC, CSV) round-trip to the
   original counts or probabilities.
5. Nothing is written into the output folder. No changes to the pipeline,
   `cli.py` or the output formats. No commits or pushes.

## Out of scope (possible later work)

- Reverse-complement toggle and logo PNG/SVG download.
- Grouping or deduplicating identical motifs.
- Alignment matrix view: the outputs contain no aligned sequences.
- Live refresh during a run.
- Hosting or deployment.
