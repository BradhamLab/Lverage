"""Safe download file names and MIME types for the viewer (no streamlit)."""

import re

MIME_CSV = "text/csv"
MIME_XLSX = "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"
MIME_PNG = "image/png"
MIME_SVG = "image/svg+xml"
MIME_HTML = "text/html"
MIME_TEXT = "text/plain"   # MEME, JASPAR and TRANSFAC matrix files

MAX_FILENAME_LENGTH = 120
FALLBACK_STEM = "download"
_UNSAFE = re.compile(r'[\\/:*?"<>|\x00-\x1f\x7f]')
_RESERVED = frozenset(["CON", "PRN", "AUX", "NUL", "CONIN$", "CONOUT$"]
                      + [f"COM{n}" for n in "123456789\u00b9\u00b2\u00b3"]
                      + [f"LPT{n}" for n in "123456789\u00b9\u00b2\u00b3"])


def _clean(text):
    """Replace characters that no common file system accepts, then trim."""
    return _UNSAFE.sub("_", str(text)).strip(" .")


def safe_filename(stem, ext="", max_length=MAX_FILENAME_LENGTH):
    """Return a file name that is valid on Windows, macOS and Linux.

    Characters ``\\ / : * ? " < > |`` and control characters become ``_``;
    leading and trailing spaces and trailing dots are removed; Windows reserved
    names (``CON``, ``NUL``, ``COM1``, ... in any case, with or without an
    extension) get a ``_`` prefix; the name is cut to ``max_length`` characters
    keeping the extension; it is never empty.

    Parameters
    ----------
    stem : str
        The name without its extension.
    ext : str, optional
        The extension, with or without the leading dot.
    max_length : int, optional
        Longest allowed file name, extension included.

    Returns
    -------
    str
        ``stem`` + ``ext``, made safe.
    """
    ext = _clean(ext).lstrip(".")
    ext = ("." + ext) if ext else ""
    ext = ext[:16]
    stem = _clean(stem)
    if stem.split(".")[0].strip().upper() in _RESERVED:
        stem = "_" + stem
    stem = stem[:max(1, max_length - len(ext))].rstrip(" .")
    return (stem or FALLBACK_STEM) + ext


def csv_text_bytes(text):
    """Return CSV text as download bytes: UTF-8 with a byte order mark and ``\\r\\n`` line ends."""
    return str(text).replace("\r\n", "\n").replace("\n", "\r\n").encode("utf-8-sig")


def safe_full_name(name, max_length=MAX_FILENAME_LENGTH):
    """Return ``name`` (a stem and extension) made safe, as ``safe_filename`` does.

    The extension is whatever follows the last dot of a name that has a short,
    alphanumeric one; otherwise the whole name is treated as a stem.
    """
    stem, dot, ext = str(name).rpartition(".")
    if dot and stem and re.fullmatch(r"[A-Za-z0-9]{1,10}", ext):
        return safe_filename(stem, ext, max_length)
    return safe_filename(name, "", max_length)


_DOWNLOAD_MIMES = frozenset([MIME_PNG, MIME_SVG, MIME_CSV, MIME_TEXT, MIME_HTML])
MAX_COMPONENT_FILE_BYTES = 30 * 1024 * 1024


def decode_component_file(value):
    """Decode a file the circos page handed to Python because the browser blocked its download.

    Parameters
    ----------
    value : object
        The ``file`` entry of the component value: a mapping with ``name``, ``mime``,
        ``b64`` (base64 text) and ``id`` strings.

    Returns
    -------
    tuple of (str, str, bytes, str), or None
        ``(file name, MIME type, data, id)`` with the name made safe and the MIME type
        limited to the types the plot saves; ``None`` if the value is malformed, empty
        or larger than 30 MB.
    """
    import base64
    import binascii
    if not isinstance(value, dict):
        return None
    name, mime, text, ident = (value.get(k) for k in ("name", "mime", "b64", "id"))
    if not all(isinstance(v, str) for v in (name, mime, text, ident)) or not text:
        return None
    if len(text) > MAX_COMPONENT_FILE_BYTES * 4 // 3 + 8:
        return None
    try:
        data = base64.b64decode(text, validate=True)
    except (binascii.Error, ValueError):
        return None
    if not data:
        return None
    stem, dot, ext = name.rpartition(".")
    file_name = safe_filename(stem, ext) if dot else safe_filename(name)
    return file_name, (mime if mime in _DOWNLOAD_MIMES else "application/octet-stream"), data, ident
