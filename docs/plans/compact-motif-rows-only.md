# Plan: results.csv keeps only motif rows

Status: requested by the user on 2026-12-01.
- Branch: `full-output-csv`. It is pushed, but no PR is open yet.
- Earlier work on this branch: `docs/plans/full-results-csv.md` and
  `docs/plans/full-results-csv-review-fixes.md`, both committed in `78d7cfc`.

**Do not commit or push. Do not install or upgrade packages.**

Env: `/opt/miniconda3/envs/lverage-v2`. CI runs three checks; all must pass:
- `python -m unittest discover -s tests/v2 -p 'test_*.py'`
- `python tests/test_jaspar_window.py`
- `python -m sphinx -W --keep-going --nitpicky -b html docs <scratch dir>`

Run all three with `/opt/miniconda3/envs/lverage-v2/bin/python`. Build Sphinx
into a scratch directory, not `docs/_build/`.

Leave `.vscode/` alone. Do not touch `src/lverage/gui/`, the GUI tests or the GUI
fixture.

## Goal

- `results.csv` (the compact file, 10 columns, unchanged headers and order) keeps
  only **complete** rows, meaning rows where a motif was found.
- `results_full.csv` keeps every row, exactly as now.

A row is complete if and only if its `Motif Matrix ID` (a full-table key) is
non-empty. A motif can exist only after every stage ran: ORF selected, query
Pfam, BLAST, hit Pfam, alignment above threshold, JASPAR. So this one test drops
all of these at once:
- ORFs that were not selected or moved forward;
- rows that stopped at any stage;
- rows below the identity threshold;
- motif searches that returned nothing;
- retrieval-failure rows;
- the no-ORF placeholder row;
- every row of a `--stop-after alignment` run.

## Implementation (`src/lverage/cli.py`)
- Add a small helper, for example `_is_complete(row)`, that returns
  `row["Motif Matrix ID"] != ""`.
- In `_Bundle.finish`, build the compact rows as
  `[{h: r[h] for h in RESULT_HEADERS} for r in rows if _is_complete(r)]`.
  - The relative order is unchanged: the same sorted list, filtered.
  - `results_full.csv` is still written from all `rows`.
- If no row is complete, `results.csv` is written with the header only.
- Metadata:
  - Add `"result_row_filter": "results.csv: only rows with a motif (Motif Matrix ID present); results_full.csv: all rows"`.
  - Keep `schema_version` 4. Schema 4 is not released yet; it is on this
    unmerged branch.
  - Update the `limitations` text if anything there now reads wrong.
- Help text:
  - Epilog: say that `results.csv` holds only rows where a motif was found, and
    that `results_full.csv` holds every row, including incomplete and unselected
    ORFs.
  - `--output-dir` help: replace "same rows" with this distinction.
  - The sentence "blank cells mean unavailable or not reached" now applies to
    `results_full.csv`. Reword it.

## Docs
- `docs/user_guide.rst`:
  - Around lines 100, 297, 316, 394-396, 455 and 488, describe the filter.
  - Remove or adjust every claim that the two files have the same rows, or that
    every `results.csv` row matches a full row. The new rule: every `results.csv`
    row equals the projection of a `results_full.csv` row with a motif, in the
    same order.
  - Note that a gene with no motif, or a `--stop-after alignment` run, has no
    rows in `results.csv`; see `results_full.csv` and `errors.csv` instead.
  - Mention `result_row_filter` in the metadata section.
- `README.md` ~159: one clause saying `results.csv` lists only rows with a motif,
  and `results_full.csv` lists every row.
- Do not change the README GUI section.

## Tests (`tests/v2/test_cli.py`, `tests/v2/test_pipeline_recovery.py`)
- Change `assert_full_matches_compact`, and the local helper in
  `test_pipeline_recovery.py`, to check that
  `compact == [project(r) for r in full if r["Motif Matrix ID"]]`, in order.
- Update every test that currently expects incomplete rows in `results.csv`
  (no-ORF, no-hit, below-threshold, candidate-ORF ordering, retrieval failure,
  stop-after, partial genes, and so on):
  - assert those rows now appear only in `results_full.csv`;
  - assert `results.csv` has just the header, or only the motif rows.
  
  Keep each test's original intent by moving its row assertions to the full file.
- New tests:
  - A gene with both motif and non-motif rows, for example an unselected
    candidate ORF plus a motif row: `results.csv` contains only the motif rows,
    and `results_full.csv` contains all of them.
  - No motifs at all: `results.csv` has the exact compact header and zero rows.
  - Metadata `result_row_filter` is present.
- The exact compact header assertions stay.

## Acceptance criteria
1. `results.csv` contains only rows with a motif, as a filtered projection of
   `results_full.csv` in the same order. `results_full.csv` is unchanged.
2. The help text, user guide, README and metadata describe the filter.
3. All three CI checks pass. Report the counts and the Sphinx result.
4. No commits or pushes. Only these files change:
   - `src/lverage/cli.py`
   - `tests/v2/test_cli.py`, `tests/v2/test_pipeline_recovery.py`, plus any other
     `tests/v2` file whose assertions on `results.csv` rows break
   - `docs/user_guide.rst`
   - `README.md`
   - this plan
