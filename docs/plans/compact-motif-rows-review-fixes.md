# Plan: compact motif-only rows, review fixes

Status: on 2026-12-01 the user approved review findings 1–8 for
`docs/plans/compact-motif-rows-only.md`. That plan is implemented and
uncommitted on branch `full-output-csv`; read it first.
- **No GUI changes:** do not touch `src/lverage/gui/`, the GUI tests, the GUI
  fixture or the README GUI section.
- **Do not commit or push. Do not install or upgrade packages.** Leave
  `.vscode/` alone.

## Environment and checks

Env: `/opt/miniconda3/envs/lverage-v2`. All three CI checks must pass:
- `-m unittest discover -s tests/v2 -p 'test_*.py'`
- `tests/test_jaspar_window.py`
- `-m sphinx -W --keep-going --nitpicky -b html docs /private/tmp/claude-501/-Users-shinthomas-Projects-Lverage/8b1afb8f-8bb2-47e6-8a2f-0f493adbdf58/scratchpad/docs_html`

Do not build Sphinx into `docs/_build/`.

## Fixes

### 1. Real-tool integration test (High)
`tests/v2/test_integration_alignment.py` ~55-62: this test runs
`--stop-after alignment`, then reads `results.csv` and asserts that
`random_rows` is non-empty. It now fails whenever the real tools are present. CI
skips it.
- Read `results_full.csv` for the identity and random-nucleotide row checks.
- Add an assertion that `results.csv` has the exact compact header and zero rows.
- Do not change the test's skip conditions. It will still be skipped locally;
  say so in the report, and check by reading the code that it would pass.

### 2. Every CLI test checks results.csv (Medium)
In `tests/v2/test_cli.py`, make `read_all_rows(output_dir)` also check the
projection rule on every call. That is, `results.csv` must equal
`[project(r) for r in full if r["Motif Matrix ID"]]`, in order. Call
`assert_full_matches_compact` from inside it.
- Every converted test then checks `results.csv`, including:
  - candidate ordering
  - no-ORF and no-hit
  - below threshold
  - alignment failure
  - hit-Pfam failure
  - retrieval failure
  - failed gene
  - stop-after
  - initialization failure
- Any test that reads a bundle without `read_all_rows` should still call
  `assert_full_matches_compact`.

### 3. Stricter completeness check (Low)
`src/lverage/cli.py` `_is_complete`: treat `None`, an empty string and a
whitespace-only string as incomplete:
`bool(str(row.get("Motif Matrix ID") or "").strip())`.
- Test: a unit test of `_is_complete` with `""`, `"  "`, `None` and `"MA0593.1"`.

### 4. Exact metadata assertion (Low)
`tests/v2/test_cli.py` ~255: assert the exact `result_row_filter` string, not a
substring.

### 5. Unused `self.compact_rows` (Low)
In `tests/v2/test_pipeline_recovery.py`, use `self.compact_rows` in the
`--stop-after` test (~458) and assert that it is `[]`. If that test does not go
through `cli()`, remove `self.compact_rows` instead.

### 6. Percent test checks the compact file again (Low)
`tests/v2/test_cli.py` ~393: the last assertion should read `results.csv`
(`self.read_rows(destination)`) and check Global Alignment Identity Percent
`"57.0"` there. That test produces a motif row.

### 7. Merge the overlapping stop-after tests (Low)
- Move the "results.csv is header-only" assertion from
  `test_stop_after_alignment_has_empty_results_csv` (~319) into the existing
  stop-after test (~645).
- Delete the duplicate test.

### 8. Docs (Low)
- In `docs/user_guide.rst`, in the `--stop-after alignment` paragraph (~511),
  add one sentence: its rows appear only in `results_full.csv`, and
  `results.csv` has the header only.
- Re-wrap `docs/user_guide.rst` lines ~299, ~376 and ~386 to the file's usual
  width.
- Re-wrap `README.md` ~159-161. Do not touch the GUI section.

## Acceptance criteria
1. Fixes 1–8 are in place.
2. All three CI checks pass. Report the counts and the Sphinx result.
3. Report the static check of the integration test.
4. No commits or pushes. Only these files change:
   - `src/lverage/cli.py`
   - `tests/v2/test_cli.py`, `tests/v2/test_pipeline_recovery.py`,
     `tests/v2/test_integration_alignment.py`
   - `docs/user_guide.rst`
   - `README.md`
   - this plan
