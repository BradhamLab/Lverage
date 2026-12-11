# Plan: GUI updates, review fixes

Status: on 2026-12-01 the user approved the recommended review fixes for
`docs/plans/gui-updates.md`. That plan is implemented and uncommitted on branch
`gui-updates`; read it first.

Approved: fix 1–8 and 10, document 9, and apply the nits. Keep the global
reduced-motion rule.

**Do not commit or push.** Leave `.vscode/` alone, and do not stop any process
you did not start.

`<scratch>` = `/private/tmp/claude-501/-Users-shinthomas-Projects-Lverage/8b1afb8f-8bb2-47e6-8a2f-0f493adbdf58/scratchpad`

The reviewer's probe script is at `<scratch>/rv/probe.py`. Use it as a reference
for the new tests.

## Checks

All four must pass, the same as in the earlier plan:
1. `/opt/miniconda3/envs/lverage-v2/bin/python -m unittest discover -s tests/v2 -p 'test_*.py'`
2. `/opt/miniconda3/envs/lverage-v2/bin/python tests/test_jaspar_window.py`
3. `/opt/miniconda3/envs/lverage-v2/bin/python -m sphinx -W --keep-going --nitpicky -b html docs <scratch>/docs_html`
4. **Without streamlit:**
   - `<scratch>/ci-venv/bin/python -m pip install -q --no-deps --force-reinstall .`
     This is the only install allowed.
   - Run check 1 with `<scratch>/ci-venv/bin/python`.
   - Delete the `build/` folder pip leaves.

## Fixes

### 1. Temp-file symlink overwrite (Medium)
- **Where:** `src/lverage/run_naming.py`, ~182-188.
- **Problem:** the metadata temp file has the fixed name `.metadata.json.tmp`
  and is opened with `open("w")`, which follows a symlink a group member planted
  there.
- **Fix:**
  - Create the temp file with
    `tempfile.mkstemp(dir=run_dir, prefix=".metadata.json.", suffix=".tmp")`.
    This uses `O_EXCL` and does not follow symlinks.
  - Write and fsync through the returned fd, then `os.replace` it onto
    `metadata.json`.
  - Remove the temp file in a `finally` if it still exists.
  - Restoring the original metadata after a failed rename must use the same safe
    writer.
- **Also in `src/lverage/cli.py`:** `flush_metadata` (~796-802) has the same
  fixed-name pattern. Switch it to the same `mkstemp` approach; a small shared
  helper is fine. Keep the JSON format: indent 2, `ensure_ascii=False`, and a
  trailing newline.
- **Test:** plant a symlink at `RUN/.metadata.json.tmp` pointing to a separate
  "precious" file. Rename the run and assert that:
  - the precious file is unchanged;
  - the rename succeeded;
  - `metadata.json` in the renamed folder is a regular file, not a symlink.
  
  Skip the test where symlinks are unsupported.

### 2. Symlinked run folder (Medium)
- **Where:** `run_naming.py` ~228-257.
- **Fix:** if `Path(run_dir).is_symlink()`, raise
  `ValueError("refusing to rename a symbolic link; rename the real folder")`.
  This applies to the CLI and the GUI. `can_rename` should return False for a
  symlink, so the GUI shows the caption from #8.
- **Test:** for a symlink to a run folder, `rename_run` raises, and neither the
  link nor the real folder nor the metadata changes.

### 3. `.`, `..` and trailing-dot paths (Low)
- Normalise the path after the symlink check:
  `run_dir = Path(os.path.normpath(Path(run_dir).absolute()))`. The name and
  parent are then correct.
  - `rename-run . new` from inside a run must rename that run properly.
  - A path that normalises to a folder that is not a run folder gives the
    normal "not a run folder" error.
- In `cli.py` (~838), compute `run_name` from the normalised absolute
  `--output-dir`, so it is never `""`.
- **Test:** `rename_run(".", new)` with the cwd set to the run folder, restoring
  the cwd afterwards, renames that run.

### 4. Target created after the check (Low)
- Re-check `os.path.lexists(target)` immediately before `os.rename`. If the
  target now exists, restore the metadata and raise `ValueError` with the
  "already exists" message.
- Add a code comment: Python has no portable rename that refuses to replace, so
  a very small window remains.

### 5. A failed restore hides the original error (Low)
- When `os.rename` fails, wrap the restore in `try/except OSError as restore_error`.
- If the restore fails, attach a note to the original error with
  `error.add_note(f"restoring metadata.json also failed: {restore_error}")` and
  re-raise the **original** error.
- **Test:** patch `os.rename` to fail and the safe writer to fail on the restore
  call. Assert that the raised error is the rename error and that its notes
  mention the restore failure.

### 6. The ownership check is advisory (Low)
- In the folder-owner fallback (no `submitted_by`), when the uid comparison is
  available, decide by it (`stat.st_uid == os.getuid()`) instead of comparing
  names. Keep the name for the error message.
- Docs: add one sentence to the README GUI section and to `docs/user_guide.rst`
  "Naming and renaming runs". The ownership check prevents accidental renames of
  other people's runs. It is not a security boundary: anyone with write access
  to the folder can still move it.
- **Test:** the fallback with a mismatched uid refuses, and a matching uid
  allows. Patch `os.getuid`, or use the real uid with a fake stat.

### 7. UTF-8 BOM in metadata.json (Low)
- Read `metadata.json` with `encoding="utf-8-sig"` in `run_naming`
  (`_read_metadata_text` and any other reads). Writes stay plain UTF-8.
- **Test:** a run whose `metadata.json` has a BOM can be renamed, and its name is
  read correctly.

### 8. Rename offered when it cannot work (Low)
In `src/lverage/gui/app.py` ~278-296, show the "Rename run" expander only when
the run can actually be renamed. Otherwise show a caption with the reason:
- `metadata.json` missing: "This run has no metadata.json, so it cannot be
  renamed."
- `completion == "in-progress"`: "This run is still in progress; rename it after
  it finishes."
- A symlink: "This run folder is a symbolic link; rename the real folder."
- Not the owner: keep the existing "Submitted by <owner>; only they can rename
  this run."

Use a pure helper in `run_naming`, for example
`rename_block_reason(run_dir) -> str | None`. `None` means renaming is allowed,
and `can_rename` should be built on it. Unit-test each reason, and add one
AppTest for the in-progress caption.

### 9. Renames last only for the session (document)
- README GUI section: a short note. After a rename, other open tabs and a
  `lverage-gui` restarted with the old path still point at the old folder. Use
  the new path or open the parent folder.
- In `app.py`, when a single-run path does not exist, add to the error: "If this
  run was renamed, open its new folder or the parent folder."

### 10. Same-minute default name collision (Low)
- In `cli.py`, when `--runs-dir` is used without `--run-name` and the default
  folder already exists, the preflight error says:
  `output directory already exists: <path> (pass --run-name to choose a different name)`.
  Exit 2 as now.
- `docs/user_guide.rst`: one sentence saying that concurrent jobs, such as array
  jobs, should each pass `--run-name`.
- **Test:** patch the clock so the default folder already exists. Check exit 2
  and the hint in stderr.

### 11. Nits
- `cli.py:7`: put the imports in alphabetical order (`getpass` before
  `hashlib`).
- `theme.py`: derive the Classic palette from `logo.COLOURS` (import it or use
  `dict(COLOURS)`) instead of duplicating it.
- `logo.py` ~78: use `palette.get(base, COLOURS[base])`, so a partial `colors`
  mapping falls back per base instead of raising `KeyError`. Add a test.
- Keep the global `prefers-reduced-motion` rule. Add a comment in `theme.py`
  saying that it intentionally also disables Streamlit's own animations.

## Acceptance criteria
1. Fixes 1–8, 10 and 11 are in place with their tests, and the #9 docs and hint
   are added.
2. All four checks pass. Report the counts, including skips, and the Sphinx
   result.
3. Rerun `<scratch>/rv/probe.py`, or the equivalent new tests, to show that
   findings 1–3 no longer reproduce.
4. No commits or pushes. Only these files change:
   - `src/lverage/run_naming.py`, `src/lverage/cli.py`
   - `src/lverage/gui/app.py`, `theme.py`, `logo.py`
   - `tests/v2/test_run_naming.py`, `test_cli.py`, `test_gui_app.py`,
     `test_gui_logo.py`, `test_gui_theme.py`
   - `README.md`, `docs/user_guide.rst`
   - this plan
