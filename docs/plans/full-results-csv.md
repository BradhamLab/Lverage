# Plan: write a full results file next to the compact one

Status: designed with the user on 2026-11-30. Branch: see the implementer prompt.
**Do not commit or push. Do not install or upgrade packages.**

Env: `/opt/miniconda3/envs/lverage-v2`. Test command:
`/opt/miniconda3/envs/lverage-v2/bin/python -m unittest discover -s tests/v2 -p 'test_*.py'`
The only skips should be the 2 existing real-tool tests.

Leave `.vscode/` alone. **Do not touch `src/lverage/gui/` or the GUI tests**, because
the user is reworking the GUI separately. A `lverage-gui` server may be running on
port 8501 and is not yours.

## Goal

Every run writes two results tables built from the same rows:
- `results.csv`: the compact table. Its 10 columns and their order do not change
  (`RESULT_HEADERS` in `src/lverage/cli.py`).
- `results_full.csv`: a new 19-column table. It is written on every run, with no
  flag.

There are no Status, Error or Outcome columns. Diagnostics stay in `errors.csv`,
which does not change, and neither does `ERROR_HEADERS`.

## Full columns, in pipeline order

Add `FULL_RESULT_HEADERS` to `cli.py`, exactly as below.

| # | Column | Value |
|---|---|---|
| 1 | Gene | same as compact |
| 2 | ORF ID | same as compact |
| 3 | Query Pfam Name | same as compact |
| 4 | BLAST Hit ID | `hit.hit_id` (blank if None) |
| 5 | BLAST Accession | `hit.accession` |
| 6 | BLAST Description | same as compact |
| 7 | Ortholog Species | same as compact |
| 8 | BLAST E-value | `hit.evalue` |
| 9 | BLAST Identity Ratio | `hit.identity` (0–1) |
| 10 | BLAST Identity Percent | `hit.identity * 100` |
| 11 | Query Coverage Ratio | `hit.query_coverage` (0–1) |
| 12 | Query Coverage Percent | `hit.query_coverage * 100` |
| 13 | Hit Pfam Name | same as compact |
| 14 | Global Alignment Identity Percent | same as compact |
| 15 | Motif Matrix ID | the motif record's `Matrix ID` value (e.g. `MA0593.1`) |
| 16 | Motif Name | same as compact |
| 17 | Motif Class | the motif record's `Motif Class` value |
| 18 | JASPAR Tool DBD Identity Ratio | same as compact |
| 19 | Motif PFM JSON | same as compact |

Notes:
- Every compact column is also a full column, so the full table is a strict
  superset of the compact one.
- Format numbers the same way the existing `Global Alignment Identity Percent`
  is written: the raw Python float written by `csv`. Do not round.
- Rows from a failed ortholog retrieval (the `retrieval=` branch of `row()`):
  - take `BLAST Hit ID` and `BLAST Accession` from the event's `hit_id` /
    `accession` when present;
  - leave E-value, identity and coverage blank unless the event carries them.
- Leave cells blank wherever the value is unavailable or the stage was not
  reached, as the compact table already does.

## Implementation (`src/lverage/cli.py`)

### Build each row once, with all full columns
- In `_grouped_result_rows`, build every row with all `FULL_RESULT_HEADERS` keys,
  starting each as `""`. Fill the new keys in `row()` from `hit`, `retrieval` and
  the motif record values, which are already read through `get_headers()` and
  `get_values()`.
- The sort (`motif_rank`) and row order stay the same. Both files are written
  from this one sorted list, so row *i* of `results.csv` and row *i* of
  `results_full.csv` describe the same evidence.

### Write both files from that list
- In `_Bundle.finish`:
  - write `results_full.csv` with `FULL_RESULT_HEADERS` from the rows;
  - write `results.csv` with `RESULT_HEADERS` from a projection of each row,
    `{h: r[h] for h in RESULT_HEADERS}`.
- Keep `_write_csv`'s default `extrasaction="raise"`. Write both files with the
  existing temp-file plus `os.replace` approach.
- Write them in this order: `results_full.csv`, then `results.csv`, then
  `errors.csv`, then the rest as now.

### Metadata
- `schema_version`: 3 → 4.
- Keep `results_format: "compact-csv"`, which describes `results.csv`.
- Keep `result_columns` as the compact list, and add
  `"full_result_columns": FULL_RESULT_HEADERS.copy()`.
- Update the `limitations` sentence about the compact CSV. It should say that the
  compact CSV omits matrix IDs and BLAST statistics, and that `results_full.csv`
  includes them. Neither file has domain coordinates. Rows are not deduplicated.

### Help text
- Mention `results_full.csv` in the parser `description`, the `epilog` sentence
  "results.csv has ten columns ...", and the `--output-dir` help.
- Say that `results_full.csv` has 19 columns, with the same rows as
  `results.csv`.

## Docs
- `README.md`, around line 159: list `results_full.csv` in the output bundle,
  with one sentence on what it adds.
- `docs/user_guide.rst`:
  - the output-bundle file list (~line 100): it now has five files;
  - the `results.csv` section (~315): add a `results_full.csv` subsection that
    lists the 19 columns and their meaning, using the table above;
  - the metadata section (~412): schema 4 and `full_result_columns`.
- Do not edit `docs/_build/`.

## Tests (`tests/v2/test_cli.py`)
- Update the expected bundle file set (~line 216) to include `results_full.csv`,
  and the expected `schema_version` (~230) to 4.
- Add a `read_full_header` / `read_full_rows` helper, or generalise the existing
  ones with a filename argument.
- The exact full header equals `FULL_RESULT_HEADERS` and also a literal list of
  the 19 names above, in order.
- The compact header assertions already in place stay unchanged.
- Correspondence: in a run with several rows, including multiple motifs and a
  row with no motif:
  - the full and compact files have the same number of rows;
  - each compact row equals the projection of the matching full row onto
    `RESULT_HEADERS`.
- Values: in a matched-motif test, using the stub ortholog and motif:
  - `BLAST Hit ID`, `BLAST Accession` and `BLAST E-value` are correct;
  - both ratios are correct, and each percent is 100 × its ratio;
  - `Motif Matrix ID` and `Motif Class` are correct.
- Blanks: in the no-ORF / no-hit run, every new column is blank.
- Retrieval failure: if an existing test produces a `retrieval=` row, assert that
  the full row carries that event's hit ID or accession. If no test does, add one
  using the existing stubs.
- Metadata: `full_result_columns == FULL_RESULT_HEADERS`.
- Atomic-write tests (~517–534): extend them so `results_full.csv` behaves like
  `results.csv`. That means it is absent before finishing, present after, and
  unchanged where the test checks bytes.

## Out of scope
- No changes to:
  - the GUI (`src/lverage/gui/`, `tests/v2/test_gui_*`, the GUI fixture);
  - `errors.csv`;
  - `records.py`;
  - the pipeline;
  - `--output-dir` defaults.
- Global Alignment ID and every Status, Error and Outcome column are
  intentionally left out.

## Acceptance criteria
1. Every run writes `results.csv`, with the 10 columns unchanged, and
   `results_full.csv`, with exactly the 19 columns above in that order. The two
   files have matching rows.
2. Metadata is schema 4 with `full_result_columns`. The help text and docs are
   updated.
3. The full suite passes; report the counts.
4. No commits or pushes. Only these files change:
   - `src/lverage/cli.py`
   - `tests/v2/test_cli.py`
   - `README.md`
   - `docs/user_guide.rst`
   - this plan
