# Plan: full results CSV, review fixes

Status: on 2026-11-30 the user approved all review findings for
`docs/plans/full-results-csv.md`, which is already implemented and uncommitted on
branch `full-output-csv`. Read that plan first for context.
**Do not commit or push. Do not install or upgrade packages.**

Env: `/opt/miniconda3/envs/lverage-v2`. Test command:
`/opt/miniconda3/envs/lverage-v2/bin/python -m unittest discover -s tests/v2 -p 'test_*.py'`
The only skips should be the 2 existing real-tool tests.

Leave `.vscode/` alone. Do not touch `src/lverage/gui/`, the GUI tests or the GUI
fixture. A server on port 8501 is not yours.

Files in scope:
- `src/lverage/cli.py`
- `tests/v2/test_cli.py`, `tests/v2/test_blast_db.py`, `tests/v2/test_pipeline_recovery.py`
- `docs/user_guide.rst`, `README.md` (only if a sentence there becomes wrong)

## 1. Publish the output files together, and record write failures

Current state: `_Bundle.finish` (cli.py ~679-693) writes the files one after
another:
1. `_write_csv("results_full.csv")`
2. `results.csv`
3. `errors.csv`
4. `_write_orfs()` (written directly, with no temp file)
5. `flush_metadata()`

Each `_write_csv` writes a temp file and then calls `os.replace`. If a later
write fails, the bundle is left half-published, and `metadata.json` on disk still
says `"completion": "in-progress"`. `main` sets `completion` before calling
`finish()`, and `finish` flushes the metadata only at the end.

### Change (a): stage first, publish last
- Split the writing into two phases.
  - **Stage:** write every output to its own temp file in the bundle folder
    (`.<name>.tmp`), and flush and fsync each one. The outputs are
    `results_full.csv`, `results.csv`, `errors.csv` and `orfs.fasta`;
    `orfs.fasta` now also goes through a temp file.
  - **Publish:** only when all of them are staged, `os.replace` each temp file
    onto its final name, in this order: `results_full.csv`, `results.csv`,
    `errors.csv`, `orfs.fasta`.
- After publishing, call `flush_metadata()` as now.
- Every temp file that is still left must be removed in a `finally`, whatever
  happened.
- Keep `csv.DictWriter(..., extrasaction="raise")` and the existing CSV format.
- Refactor `_write_csv` and `_write_orfs` into a "write to this temp path" form.
  Remove the old helpers if nothing else uses them.

### Change (b): record a failed finish in metadata
- In `finish`, wrap the staging and publishing. On any exception:
  - set `metadata["completion"] = "failed"`, `metadata["current_stage"] = "output"`
    and `metadata["finished_at"] = _timestamp()` (only if it is unset or `None`);
  - append `{"gene": None, "stage": "output", "error": _redact_error(error)}` to
    `metadata["errors"]`;
  - try `flush_metadata()`, and swallow any error from that second attempt so the
    original error is not masked;
  - then re-raise.
- In `main`, at both `bundle.finish()` call sites (the initialization-failure
  path and the normal end), catch `Exception` from `finish()`:
  - print `lverage: writing output failed: <redacted error>` to stderr;
  - return 1.
- Docs (`docs/user_guide.rst`, where the output bundle or metadata completion is
  described): one sentence saying that the outputs are published together at the
  end, and that a bundle is complete only when `metadata.json` says `completed`
  (or `intentionally-stopped`) with `finished_at` set. If writing the outputs
  fails, `completion` is `failed` and the error is listed under stage `output`.

### Tests
- Make the staging fail at `errors.csv`, by patching the writer or `open` for that
  path, or by making the temp path a directory. Then check:
  - none of `results_full.csv`, `results.csv`, `errors.csv` or `orfs.fasta` exist;
  - no `.*.tmp` files are left;
  - `metadata.json` has `completion == "failed"` and an `errors` entry with
    `stage == "output"`;
  - `main` returns 1 and prints the `writing output failed` message.
- Update the existing atomic-write tests (~test_cli.py 517-590) to the new
  behaviour. In particular, check that `.results_full.csv.tmp` and the other temp
  files are cleaned up.
- Extend a success-path test to check that no `.*.tmp` files remain.

## 2. Round percent columns to 4 decimals

- In `cli.py`, add a helper `_percent(ratio)`. It returns `round(float(ratio) * 100, 4)`,
  or `""` for a blank or `None` input.
- Use it for every percent column in both files:
  - **Global Alignment Identity Percent**, which is also in the compact
    `results.csv`. Its values change only in the float noise, so 90.0 stays
    90.0.
  - **BLAST Identity Percent** and **Query Coverage Percent**. On hit rows,
    compute them from the hit's ratio. On retrieval rows, compute them from the
    event's `identity_ratio` / `query_coverage_ratio`, falling back to rounding
    the event's own `*_percent` value only if the ratio is missing.
- Ratio columns stay exact and unrounded, as do JASPAR Tool DBD Identity Ratio
  and the E-values.
- Docs: in the `results.csv` and `results_full.csv` column descriptions, say
  that percent columns are 100 × ratio rounded to 4 decimals, and that the ratio
  columns hold the exact values.
- Tests:
  - A hit with `identity=0.57` and `query_coverage=0.29`, which produce float
    noise when multiplied by 100. Assert that the percent cells are `"57.0"` and
    `"29.0"`, and that the ratios are `"0.57"` and `"0.29"`.
  - A domain identity such as `0.57`. Assert that Global Alignment Identity
    Percent is `"57.0"` in both files.
  - The existing expectations (`"40.0"`, `"90.0"`, `"80.0"`) still pass.

## 3. Test gaps (`tests/v2/test_cli.py`, `tests/v2/test_pipeline_recovery.py`)
- **Hit row with no domain** (`row(sequence, hit=hit)`): assert that the full
  row has the BLAST columns filled and the Hit Pfam, alignment and motif columns
  blank.
- **Query plus hit with no hit domains:** the same assertion style.
- **`CliRecoveryTests`** (test_pipeline_recovery.py ~395): read
  `results_full.csv` as well. Assert that it has the same row count as
  `results.csv` and that each compact row is the projection of its full row.
  Reuse or mirror `assert_full_matches_compact`; a small local helper is fine.
- The temp-file cleanup assertions are covered in #1.

## 4. Schema version constant
- In `cli.py`, add `METADATA_SCHEMA_VERSION = 4` and use it in the metadata
  builder.
- `tests/v2/test_cli.py`: keep a literal `4` assertion, so a bump is deliberate,
  and also assert it equals `METADATA_SCHEMA_VERSION`.
- `tests/v2/test_blast_db.py` (~905-908) and `tests/v2/test_pipeline_recovery.py`
  (~426): compare to the imported `METADATA_SCHEMA_VERSION` instead of a literal.

## 5. Doc wording (`docs/user_guide.rst`)
- Around line 189, fix the missing verb: "``results_full.csv`` contains the same
  rows with 19 columns".
- Re-wrap that line and the one around line 281 ("ordered, and written to
  results_full.csv, results.csv and errors.csv ...") to the file's usual width.
  The second one should now also say that the files are published together; see
  #1.

## Acceptance criteria
1. Fixes 1–5 are in place with their tests.
2. The full suite passes; report the counts.
3. Report how the staging failure was simulated in the #1 test.
4. No commits or pushes. Only the in-scope files and this plan change.
