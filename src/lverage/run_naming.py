"""Run names: validation, defaults, reading and safe renaming of run folders.

This module is shared by the command line and the GUI, and must not import
streamlit.
"""

from datetime import datetime, timezone
import getpass
import json
import os
import stat
from pathlib import Path
import re
import tempfile

try:  # pragma: no cover - unavailable on Windows
    import pwd
except ImportError:  # pragma: no cover
    pwd = None

RUN_NAME_PATTERN = r"[A-Za-z0-9][A-Za-z0-9._-]{0,99}"
_RUN_NAME_RE = re.compile(RUN_NAME_PATTERN)
METADATA_NAME = "metadata.json"


def validate_run_name(name):
    """Check a run name and return it without surrounding whitespace.

    A name has 1 to 100 characters, starts with a letter or digit, and then
    contains only letters, digits, ``.``, ``_`` and ``-``. It has no spaces
    and no path separators, so it is safe as a folder name.

    Parameters
    ----------
    name : str
        The proposed run name.

    Returns
    -------
    str
        The cleaned name.

    Raises
    ------
    ValueError
        If the name does not fully match the pattern, or is ``.`` or ``..``.
    """
    cleaned = str(name).strip()
    if cleaned in (".", "..") or not _RUN_NAME_RE.fullmatch(cleaned):
        raise ValueError(
            f"invalid run name {cleaned!r}: use 1-100 characters, starting with a letter "
            "or digit, then letters, digits, '.', '_' or '-' (no spaces or slashes)")
    return cleaned


def default_run_name(now=None):
    """Return the default run name ``lverage.YYYYMMDD_HHMM`` in local time.

    Parameters
    ----------
    now : datetime.datetime, optional
        The time to use; defaults to the current local time.

    Returns
    -------
    str
        The default run name.
    """
    now = now if now is not None else datetime.now()
    return now.strftime("lverage.%Y%m%d_%H%M")


def _read_metadata_text(run_dir):
    return (Path(run_dir) / METADATA_NAME).read_text(encoding="utf-8-sig")


def read_run_name(run_dir):
    """Return the name of a run.

    Parameters
    ----------
    run_dir : str or pathlib.Path
        A run folder.

    Returns
    -------
    str
        ``run_name`` from ``metadata.json`` if it is a non-empty string, else
        the folder name. Any error reading the file gives the folder name.
    """
    run_dir = Path(run_dir)
    try:
        name = json.loads(_read_metadata_text(run_dir)).get("run_name")
        if isinstance(name, str) and name.strip():
            return name
    except (OSError, ValueError, AttributeError):
        pass
    return run_dir.name


def _metadata_dict(run_dir):
    """Return parsed metadata as a dict, or ``None`` if unreadable."""
    try:
        data = json.loads(_read_metadata_text(run_dir))
    except (OSError, ValueError):
        return None
    return data if isinstance(data, dict) else None


def _current_user():
    try:
        return getpass.getuser()
    except Exception:
        return None


def _folder_owner(run_dir):
    """Return ``(owner name or None, owned by current process or None)``."""
    try:
        uid = Path(run_dir).stat().st_uid
    except OSError:
        return None, None
    name = None
    if pwd is not None:
        try:
            name = pwd.getpwuid(uid).pw_name
        except KeyError:
            pass
    mine = (uid == os.getuid()) if hasattr(os, "getuid") else None
    return name, mine


def _ownership(run_dir, metadata):
    """Return ``(allowed, owner label)`` following the rename rules."""
    submitted = metadata.get("submitted_by") if metadata else None
    if isinstance(submitted, str) and submitted.strip():
        user = _current_user()
        return (user == submitted), submitted
    name, mine = _folder_owner(run_dir)
    if mine is not None:
        return mine, name or "the folder owner"
    if name is not None:
        return (name == _current_user()), name
    return True, None


def run_owner(run_dir):
    """Return who submitted a run.

    Parameters
    ----------
    run_dir : str or pathlib.Path
        A run folder.

    Returns
    -------
    str or None
        ``submitted_by`` from ``metadata.json``; for older runs the owner of
        the folder; ``None`` if neither can be determined.
    """
    return _ownership(run_dir, _metadata_dict(run_dir))[1]


def rename_block_reason(run_dir):
    """Return why a run cannot be renamed, or ``None`` if it can.

    Parameters
    ----------
    run_dir : str or pathlib.Path
        A run folder.

    Returns
    -------
    str or None
        A sentence for the user, or ``None`` if renaming is allowed.
    """
    run_dir = Path(run_dir)
    if run_dir.is_symlink():
        return "This run folder is a symbolic link; rename the real folder."
    metadata = _metadata_dict(run_dir)
    if metadata is None:
        return f"This run has no {METADATA_NAME}, so it cannot be renamed."
    if metadata.get("completion") == "in-progress":
        return "This run is still in progress; rename it after it finishes."
    allowed, owner = _ownership(run_dir, metadata)
    if not allowed:
        return f"Submitted by {owner or 'unknown'}; only they can rename this run."
    return None


def can_rename(run_dir):
    """Return whether the current OS user may rename a run.

    Parameters
    ----------
    run_dir : str or pathlib.Path
        A run folder.

    Returns
    -------
    bool
        ``True`` if the run can be renamed: it is not a symbolic link, has a
        readable ``metadata.json``, is not in progress and was submitted by
        the current user (see :func:`rename_run`).
    """
    return rename_block_reason(run_dir) is None


def _write_metadata(run_dir, metadata=None, text=None):
    """Replace ``metadata.json`` through an exclusively created temporary file."""
    if text is None:
        text = json.dumps(metadata, indent=2, ensure_ascii=False) + "\n"
    write_text_atomically(Path(run_dir) / METADATA_NAME, text)


def _match_mode(descriptor, path):
    """Give the temporary file the target's mode, or the normal new-file mode.

    ``mkstemp`` creates files readable only by their owner; a report or metadata
    file should instead keep its existing permissions, or get ``0o666`` minus the
    umask like any other new file. Skipped where ``fchmod`` does not exist.
    """
    if not hasattr(os, "fchmod"):
        return
    try:
        mode = stat.S_IMODE(os.stat(path).st_mode)
    except OSError:
        previous = os.umask(0)
        os.umask(previous)
        mode = 0o666 & ~previous
    try:
        os.fchmod(descriptor, mode)
    except OSError:
        pass


def write_text_atomically(path, text):
    """Write ``text`` to ``path`` through a new temporary file in the same folder.

    The temporary file is created with ``O_EXCL`` (``tempfile.mkstemp``), so a
    pre-planted file or symbolic link is never followed.

    Parameters
    ----------
    path : str or pathlib.Path
        The file to create or replace.
    text : str
        Contents, written as UTF-8.
    """
    path = Path(path)
    descriptor, name = tempfile.mkstemp(
        dir=path.parent, prefix=f".{path.name}.", suffix=".tmp")
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as handle:
            handle.write(text)
            handle.flush()
            os.fsync(handle.fileno())
            _match_mode(handle.fileno(), path)
        os.replace(name, path)
    finally:
        try:
            os.unlink(name)
        except OSError:
            pass


def describe_os_error(error, action):
    """Return a plain sentence for a file system error, for display to the user.

    Parameters
    ----------
    error : OSError or ValueError
        What went wrong.
    action : str
        What was being done, such as ``"rename the run folder"``.

    Returns
    -------
    str
        For a permission problem (a read-only folder, or on Windows a file that is open
        in another program) an explanation with what to do; otherwise the error text.
    """
    if isinstance(error, PermissionError):
        return (f"Could not {action}: permission was denied. The folder may be read-only, "
                "or a file in it may be open in another program (close it and try again). "
                f"({error})")
    if isinstance(error, OSError):
        return f"Could not {action}: {error}"
    return str(error)


def rename_run(run_dir, new_name):
    """Rename a run folder and record the new name in ``metadata.json``.

    Only the user who submitted the run may rename it: the current OS user
    must equal ``submitted_by``; for older runs without it, the owner of the
    folder is used (where the owner cannot be determined, renaming is
    allowed). ``metadata.json`` gets the new ``run_name`` and an appended
    ``rename_history`` entry, and the folder is then renamed; if that fails
    the original ``metadata.json`` is restored.

    Parameters
    ----------
    run_dir : str or pathlib.Path
        The run folder.
    new_name : str
        The new run name, validated with :func:`validate_run_name`.

    Returns
    -------
    pathlib.Path
        The new folder path (the same path if the name is unchanged).

    Raises
    ------
    ValueError
        For a bad name, a folder that is not a run folder, a run still in
        progress, a run submitted by someone else, a symbolic link, or an
        existing target.
    OSError
        If the files cannot be read, written or renamed.
    """
    new_name = validate_run_name(new_name)
    if Path(run_dir).is_symlink():
        raise ValueError("refusing to rename a symbolic link; rename the real folder")
    run_dir = Path(os.path.normpath(Path(run_dir).absolute()))
    if not run_dir.is_dir() or not (run_dir / METADATA_NAME).is_file():
        raise ValueError(f"not a run folder (no {METADATA_NAME}): {run_dir}")
    original_text = _read_metadata_text(run_dir)
    try:
        metadata = json.loads(original_text)
    except ValueError as error:
        raise ValueError(f"{METADATA_NAME} is not valid JSON: {error}") from None
    if not isinstance(metadata, dict):
        raise ValueError(f"{METADATA_NAME} is not a JSON object")
    if metadata.get("completion") == "in-progress":
        raise ValueError("this run is still in progress and cannot be renamed")
    allowed, owner = _ownership(run_dir, metadata)
    if not allowed:
        raise ValueError(f"only {owner} (who submitted this run) can rename it")
    if run_dir.name == new_name:
        return run_dir
    target = run_dir.parent / new_name
    if os.path.lexists(target):
        raise ValueError(f"a folder named {new_name!r} already exists in {run_dir.parent}")
    old_name = read_run_name(run_dir)
    history = metadata.get("rename_history")
    history = list(history) if isinstance(history, list) else []
    history.append({"from": old_name, "to": new_name,
                    "at": datetime.now(timezone.utc).isoformat(), "by": _current_user()})
    metadata["run_name"] = new_name
    metadata["rename_history"] = history
    _write_metadata(run_dir, metadata=metadata)
    try:
        # Python has no portable rename that refuses to replace an existing
        # target, so a very small window remains between this check and the rename.
        if os.path.lexists(target):
            raise ValueError(
                f"a folder named {new_name!r} already exists in {run_dir.parent}")
        os.rename(run_dir, target)
    except BaseException as error:
        try:
            _write_metadata(run_dir, text=original_text)
        except OSError as restore_error:
            error.add_note(f"restoring {METADATA_NAME} also failed: {restore_error}")
        raise
    return target
