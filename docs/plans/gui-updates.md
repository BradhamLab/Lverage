# Plan: named runs, rename, themed GUI and credits

Status: requested by the user on 2026-12-01. Branch `gui-updates`, made from
`full-output-csv` (PR #44).
**Do not commit or push.** Leave `.vscode/` alone. Do not stop any process you
did not start; a server on port 8501 is not yours.

Env: `/opt/miniconda3/envs/lverage-v2` (Python 3.11, streamlit 1.67.0). Do not
install or upgrade packages in it.

## Checks

All of these must pass:
1. `/opt/miniconda3/envs/lverage-v2/bin/python -m unittest discover -s tests/v2 -p 'test_*.py'`
2. `/opt/miniconda3/envs/lverage-v2/bin/python tests/test_jaspar_window.py`
3. `/opt/miniconda3/envs/lverage-v2/bin/python -m sphinx -W --keep-going --nitpicky -b html docs <scratch>/docs_html`
4. **Without streamlit, as CI runs:**
   - Reinstall the project into the scratch venv `<scratch>/ci-venv`:
     `<scratch>/ci-venv/bin/python -m pip install -q --no-deps --force-reinstall .`
     This is the only install allowed.
   - Run check 1 with `<scratch>/ci-venv/bin/python`.
   - Delete the `build/` folder pip leaves in the repo.

`<scratch>` = `/private/tmp/claude-501/-Users-shinthomas-Projects-Lverage/8b1afb8f-8bb2-47e6-8a2f-0f493adbdf58/scratchpad`

## 1. Naming runs on the command line

Today `--output-dir DIR` is required, and it is the exact run folder. The
`lverage.YYYYMMDD_HHMM` name comes only from the user's job script.

### New shared module `src/lverage/run_naming.py`
This module must not import streamlit. Both the CLI and the GUI use it. Give
every public function a numpydoc docstring.

- `RUN_NAME_PATTERN = r"[A-Za-z0-9][A-Za-z0-9._-]{0,99}"`: 1–100 characters. A
  name must start with a letter or digit, and may then contain letters, digits,
  `.`, `_` and `-`. No spaces and no path separators, so the name is safe as a
  folder name on the SCC.
- `validate_run_name(name) -> str`:
  - Strip surrounding whitespace.
  - Raise `ValueError` with a clear message if the name does not fully match the
    pattern, or is `.` or `..`.
  - Return the cleaned name.
- `default_run_name(now=None) -> str`: return `lverage.YYYYMMDD_HHMM` in local
  time.
- `read_run_name(run_dir) -> str`: return `metadata.json`'s `run_name` if it is a
  non-empty string, else the folder name. Read the file defensively; any error
  falls back to the folder name.
- `rename_run(run_dir, new_name) -> Path`:
  1. Validate the name.
  2. `run_dir` must be a folder containing `metadata.json`.
  3. Refuse if `metadata.json` says `"completion": "in-progress"`, because a job
     may still be writing.
  4. **Only the user who submitted the run may rename it.**
     - The current OS user is `getpass.getuser()`. It must equal the run's
       `submitted_by` from metadata.
     - For older runs without `submitted_by`, fall back to the owner of the run
       folder. Use `pwd.getpwuid(stat.st_uid).pw_name`; where `pwd` is
       unavailable, as on Windows, compare `st_uid` with `os.getuid()` if
       available. Otherwise allow it.
     - On a mismatch, raise `ValueError`:
       `"only <owner> (who submitted this run) can rename it"`.
     - Group-writable shared project folders on the SCC would otherwise let any
       group member rename anyone's run.
  5. The target `run_dir.parent / new_name` must not exist. Renaming to the same
     name is a no-op that returns the path.
  6. Write `metadata.json` with `run_name = new_name`, and append
     `{"from": old, "to": new, "at": <ISO timestamp>, "by": <user>}` to a
     `rename_history` list. Write to a temp file, then `os.replace`. Preserve every other key and
     keep the existing JSON formatting style (indent) used by `cli.py`.
  7. `os.rename` the folder. If that fails, restore the original
     `metadata.json` and re-raise.
  8. Return the new path.
  
  Raise `ValueError` for user errors (bad name, in progress, not the owner,
  target exists, not a run folder) and let `OSError` propagate.
- `run_owner(run_dir) -> str | None` and `can_rename(run_dir) -> bool` are used
  by the GUI to decide whether to offer renaming. They follow the same rules as
  step 4.

### `src/lverage/cli.py`
- Make `--output-dir DIR` and `--runs-dir PARENT` a required, mutually exclusive
  group.
- `--run-name NAME`:
  - only valid with `--runs-dir`; otherwise it is a preflight error, exit 2;
  - defaults to `default_run_name()`;
  - is validated with `validate_run_name`, also a preflight error, exit 2.
- With `--runs-dir`, the run folder is `PARENT/NAME`. The existing checks still
  apply: the parent must exist, the folder must not already exist, and it must be
  outside the repo.
- With `--output-dir`, behaviour is unchanged. The run name is the folder's name.
- Metadata gains `"run_name"` and `"submitted_by"` (`getpass.getuser()`; `null`
  if that raises). Keep `schema_version` 4, which is unreleased. Do
  not add `rename_history` at creation; `rename_run` adds it.
- New subcommand `lverage rename-run RUN_DIR NEW_NAME`:
  - Follow the existing `build-blast-db` dispatch pattern in `main`.
  - It prints the new path.
  - Exit 0 on success, and 2 with `lverage: <message>` on stderr for a
    `ValueError` or `OSError`.
- Update the parser `description`/`epilog` and the help text.

### Tests (`tests/v2/test_run_naming.py`, new, plus `tests/v2/test_cli.py`)
- `validate_run_name`:
  - valid: `lverage.20261201_1530`, `HoxA13_test-2`;
  - invalid: `""`, `" "`, `".."`, `"a/b"`, `"a b"`, `".hidden"`, `"-x"`, and
    101 characters.
- `default_run_name` with a fixed `now`.
- `read_run_name` falls back to the folder name for missing, invalid or non-string
  values.
- `rename_run`:
  - success: the folder moves, metadata is updated, history (including `by`) is
    appended and other keys are kept;
  - a different `submitted_by` is refused with the owner's name in the message
    (patch `getpass.getuser`);
  - with no `submitted_by`, the folder-owner fallback applies;
  - metadata `submitted_by` is written at run creation;
  - target exists;
  - in-progress refused;
  - not a run folder;
  - same name is a no-op;
  - a simulated `os.rename` failure restores the original metadata.
- CLI:
  - `--runs-dir` plus `--run-name` creates `PARENT/NAME`, and metadata
    `run_name` equals NAME;
  - `--runs-dir` alone creates a `lverage.YYYYMMDD_HHMM` folder (patch the
    clock);
  - `--run-name` with `--output-dir` exits 2;
  - an invalid name exits 2;
  - both `--output-dir` and `--runs-dir`, or neither, exit 2 (argparse);
  - `rename-run` success and failure exit codes and messages.
- Existing tests that use `--output-dir` must keep passing unchanged.

## 2. GUI: run names, discovery and renaming

### `src/lverage/gui/bundle.py`
- Run discovery no longer requires the `lverage.` prefix, because custom names
  are allowed.
- `find_runs(path)` returns every direct subfolder that `is_run_folder`. It is
  sorted newest first by `metadata.json` `started_at` (ISO strings sort
  correctly), then by folder name descending as the tie-break and fallback.
- Keep the existing rules: `[]` if `path` is not a folder or is itself a run
  folder; catch `OSError`.
- Also apply the earlier reviewer fixes that were never done:
  - `is_run_folder` returns `False` on `OSError`, for example an unreadable
    subfolder;
  - skip symlinked subfolders in `find_runs`.
- Update `load_bundle`'s "no run folders" message, which mentions the
  `lverage.*` prefix.

### `src/lverage/gui/app.py`
- **Title and picker:** the title shows the run name (`read_run_name`). The
  sidebar picker's options show run names, keyed by folder.
- **Rename:** add a sidebar expander, "Rename run", with a text input (prefilled
  with the current name) and a **Rename** button. It calls
  `run_naming.rename_run`.
  - Show the expander only when `can_rename(run)` is true.
  - Otherwise show a caption, "Submitted by <owner>; only they can rename this
    run."
  - On `ValueError` or `OSError`, show `st.error` with the escaped message.
  - On success:
    - in parent mode, select the renamed run in the picker;
    - in single-run mode, store the new path in `st.session_state` and use it
      in place of the original argument from then on;
    - clear the bundle cache entry if needed, then `st.rerun()`.
  
  Escape all names shown as Markdown with `md_text`.
- **Folder path:** the path the GUI was started with (the argument, the env var
  or the text box) may stop existing after a rename. Resolve the active run path
  from the session state first.

### `src/lverage/gui/__main__.py` and README
- Update the help text: a parent folder now lists any run subfolders, not only
  `lverage.*`.
- Update the README "Viewing results (GUI)" section:
  - It no longer "never writes into the folder": renaming changes the folder name
    and `metadata.json`, and nothing else.
  - Only the user who submitted a run can rename it. The GUI checks the OS user
    the GUI server runs as, so with `--host 0.0.0.0` other people reaching the
    server act as that user.

### Tests
- `test_gui_bundle.py`:
  - custom-named runs are found;
  - order follows `started_at`, with the name fallback when metadata is missing;
  - symlinked subfolders are skipped;
  - an unreadable subfolder is skipped and does not crash (`chmod 000`; skip on
    Windows or as root).
- `test_gui_app.py`, as AppTest:
  - rename in parent mode: the folder is renamed, the picker shows the new name
    and the title updates;
  - rename in single-run mode: the page still loads after the rename;
  - an invalid name shows an error and changes nothing;
  - a run with a different `submitted_by` shows the "only they can rename"
    caption and no Rename button.
- Update the existing run-picker tests for the new discovery rules.

## 3. Theme: follow system settings and use the logo colours

### Logo palette
These colours were sampled from `~/Downloads/Lverage_logo.jpg`:

| Name | Hex | Where in the logo |
|---|---|---|
| teal | `#2A6470` | "Lv" |
| warm gray | `#A9A99A` | "erage" |
| seafoam | `#A0C4C0` | urchin |
| slate | `#5F7890` | urchin |
| plum | `#2D1442` | urchin centre |

### Light and dark mode
- Streamlit 1.67 has `[theme.light]` and `[theme.dark]` config sections. When
  both are defined, the app follows the viewer's OS or browser light/dark
  preference, and the viewer can still switch it in Settings.
- Confirm this from the installed source (`streamlit/config.py` and the theme
  handling) before relying on it.
- Find the earliest streamlit version that supports `theme.light`/`theme.dark`:
  - If you can confirm it, raise the `gui` extra lower bound in
    `pyproject.toml`, and the README if it mentions a version.
  - If you cannot confirm it, keep `>=1.49` and say so in the report.
- Add `src/lverage/gui/theme.py`, with no streamlit import. It holds:
  - the palette;
  - the light and dark theme option values;
  - the nucleotide colour schemes (see below);
  - a function that returns the `--theme.*` command-line flags.
- Values to use, with text and background contrast at least WCAG AA (4.5:1)
  against each other:
  - **Light:** primary teal `#2A6470`; background white; secondary background a
    pale seafoam tint, for example `#EEF5F4`; text near-black, for example
    `#1F2A2E`.
  - **Dark:** primary seafoam `#A0C4C0`, readable on dark; background a deep
    teal-charcoal, for example `#0F1E22`; secondary background a darker teal, for
    example `#173036`; text near-white, for example `#E6EEEC`.
  - Adjust the examples if a contrast check fails. Add a unit test that computes
    the contrast ratios.
- `__main__.py` passes these as `--theme.light.*` / `--theme.dark.*` flags to
  `streamlit run`. Unit-test the generated command.
  - If Streamlit also needs a config file, write a `config.toml` into a temp
    folder and point `STREAMLIT_CONFIG_DIR`, or the cwd, at it rather than
    writing into the user's home.
  - Keep the existing flags: `--server.address`, `--browser.gatherUsageStats false`,
    and `--port`.

### Colour-blind and accessibility
Browsers do not report colour blindness. There is no media query for it, so the
GUI cannot detect it.
- The defaults are safe for colour blindness. Sequence-logo bases use a
  colour-blind-safe scheme by default, from the Okabe–Ito palette:
  - A `#009E73`
  - C `#0072B2`
  - G `#E69F00`
  - T `#D55E00`
- A sidebar selectbox, "Logo colours", offers "Colour-blind safe" (the default)
  and "Classic". Classic is A green, C blue, G orange, T red.
  - Keep the choice in `st.session_state`.
  - `logo.logo_svg` gains an optional `colors` mapping argument. The existing
    default output and tests must stay unchanged unless that argument is passed.
- Inject a small `<style>` block that honours:
  - `prefers-contrast: more`: stronger borders and full-contrast text for the
    custom footer and header;
  - `forced-colors: active`: no custom colours on those elements;
  - `prefers-reduced-motion: reduce`: no transitions.
- The sequence logo stays readable on dark backgrounds:
  - wrap the SVG in a light rounded card, or make the axis and text strokes use
    `currentColor`;
  - pick whichever keeps the base colours legible in both modes.

### Logo in the app
- Copy `~/Downloads/Lverage_logo.jpg` to `src/lverage/gui/assets/lverage_logo.jpg`.
- Add it to `[tool.setuptools.package-data]` (for example
  `"lverage" = [..., "gui/assets/*.jpg"]`).
- Show it at the top of the sidebar with `st.logo` or `st.image`. It has a white
  background, so in dark mode show it on a white rounded card, so it does not
  look like a white box.
- Load it with `importlib.resources`. If it is missing, skip it rather than
  crash.

## 4. Footer: credits and repository link
At the bottom of the main page, render a small muted footer containing:
- "Lverage, developed by the Bradham Lab, Boston University."
- Credits, as in the `src/lverage/records.py` header:
  - Cynthia A. Bradham (Principal Investigator)
  - Anthony B. Garza, Stephanie P. Hao, Yeting Li, Thomas Shin (Software Developers)
  
  Do not include email addresses.
- A link: "Source code on GitHub" → https://github.com/BradhamLab/Lverage, with
  `rel="noopener noreferrer"` and `target="_blank"`.

Requirements:
- The footer renders in every state: no folder, a load error, and normal.
- It uses the theme colours and honours the accessibility rules above.
- Test (AppTest): the footer text and link are present.

## Docs
- `docs/user_guide.rst`:
  - `--runs-dir`, `--run-name` with the naming rule and default, and
    `lverage rename-run`;
  - metadata `run_name`, `submitted_by` and `rename_history`;
  - only the submitter can rename a run.
- `README.md`:
  - a short mention of `--runs-dir`/`--run-name` near the run instructions;
  - the GUI section changes above.
- Do not edit `docs/_build/`.

## Out of scope
- Output file names stay `results.csv` and `results_full.csv`.
- No changes to the pipeline, `errors.csv` or the results columns.

## Acceptance criteria
1. `lverage --runs-dir P [--run-name N]` creates `P/N`, defaulting to
   `lverage.YYYYMMDD_HHMM`, with `run_name` in metadata. `lverage rename-run`
   renames the folder and metadata safely.
2. The GUI:
   - lists custom-named runs newest first;
   - shows run names;
   - can rename a run;
   - follows system light/dark mode with the logo palette;
   - uses colour-blind-safe logo colours by default, with a Classic option;
   - honours contrast and forced-colours settings;
   - shows the Lverage logo and the credits footer with the GitHub link.
3. All four checks pass. Report the counts, including skips, and the Sphinx
   result.
4. Run a headless check:
   - `STREAMLIT_SERVER_HEADLESS=true python -m lverage.gui <temp parent with two runs> --port <free port>`;
   - confirm `/_stcore/health` is `ok`;
   - stop only that PID.
5. Report what could not be verified without a real browser, for example the
   automatic light/dark switching and how it looks.
6. No commits or pushes.
