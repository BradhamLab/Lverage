"""Build and cache per-species BLAST protein databases.

Each species is identified by its NCBI taxonomy ID. Its RefSeq reference
proteome is downloaded with the NCBI ``datasets`` CLI, built with
``makeblastdb -parse_seqids``, checked with ``blastdbcmd -entry``, and stored
in a versioned cache directory together with a manifest::

    <cache>/blast/v1/refseq-reference/<taxid>/
        manifest.json
        proteins.p*            (BLAST database files)

Builds run in a temporary directory inside the cache and are renamed into
place only when complete, under a per-taxonomy-ID lock, so a crash or a
parallel job never sees a half-built database. An entry whose manifest is
missing, unreadable, of another manifest version or for another tax ID, or
whose database index files are missing, is treated as absent and rebuilt.
Valid entries never expire; pass ``refresh=True`` to rebuild one.

Validation errors (a bad tax ID, cache directory, ``refresh`` flag or
executable name) raise ``ValueError`` naming the parameter and the value.
Failures of the external tools raise a :class:`BlastDatabaseError` subclass.
"""

from collections import Counter
from dataclasses import dataclass
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile
from contextlib import contextmanager


CACHE_LAYOUT = ("blast", "v1", "refseq-reference")
MANIFEST_NAME = "manifest.json"
MANIFEST_VERSION = 1
DATABASE_NAME = "proteins"
CACHE_ENV_VAR = "LVERAGE_CACHE_DIR"
_SHA256 = re.compile(r"[0-9a-f]{64}")
# datasets reports a taxon with no matching assembly in several wordings
# across versions; any of these means "no reference genome", not a network error.
# Kept narrow so that network errors ("no such host") are not mistaken for it.
_NO_ASSEMBLY_PATTERNS = re.compile(
    r"no assembl(?:y|ies) (?:found|match)|no genomes? (?:found|match)", re.IGNORECASE
)


class BlastDatabaseError(Exception):
    """A per-species BLAST database could not be found or built."""


class ToolNotFoundError(BlastDatabaseError):
    """A required external tool is not on PATH."""


class DownloadError(BlastDatabaseError):
    """The ``datasets`` download failed (for example, no network access)."""


class NoReferenceGenomeError(BlastDatabaseError):
    """NCBI has no RefSeq reference genome for the taxonomy ID."""


class NoProteinAnnotationError(BlastDatabaseError):
    """The reference genome has no annotated proteins."""


class BuildError(BlastDatabaseError):
    """``makeblastdb`` or the retrieval check failed, or the proteome is unusable."""


@dataclass(frozen=True)
class SpeciesDatabase:
    """A usable per-species BLAST database.

    Parameters
    ----------
    tax_id : int
        NCBI taxonomy ID
    prefix : str
        BLAST database prefix to pass to ``blastp -db``
    manifest : dict
        Manifest describing how the database was built
    built : bool
        Whether this call built the database (as opposed to reusing the cache)
    """

    tax_id : int
    prefix : str
    manifest : dict
    built : bool = False


def _check_tax_id(tax_id):
    if isinstance(tax_id, bool) or not isinstance(tax_id, int) or tax_id < 1:
        raise ValueError(f"tax_id must be a positive integer, got {tax_id!r}")
    return tax_id


def _check_cache_dir(cache_dir):
    if isinstance(cache_dir, bool) or not isinstance(cache_dir, (str, os.PathLike)) \
            or not str(cache_dir).strip():
        raise ValueError(f"cache_dir must be a nonempty path, got {cache_dir!r}")
    return Path(cache_dir)


def _check_build_options(refresh, executables):
    if not isinstance(refresh, bool):
        raise ValueError(f"refresh must be True or False, got {refresh!r}")
    for name, value in executables.items():
        if not isinstance(value, str) or not value.strip():
            raise ValueError(f"{name} must be a nonempty executable name or path, got {value!r}")


def default_cache_dir(*, environ=None, platform=None, home=None):
    """Return the cache root used when no directory is configured.

    ``$XDG_CACHE_HOME/lverage`` when ``XDG_CACHE_HOME`` is an absolute path,
    otherwise the platform default: ``~/Library/Caches/lverage`` on macOS,
    ``%LOCALAPPDATA%\\lverage\\Cache`` on Windows and ``~/.cache/lverage``
    elsewhere.

    Parameters
    ----------
    environ : mapping, optional
        Environment variables; defaults to ``os.environ``
    platform : str, optional
        ``sys.platform`` value; defaults to the running platform
    home : str or path, optional
        Home directory; defaults to ``Path.home()``

    Returns
    -------
    pathlib.Path
        Default cache root

    Raises
    ------
    BlastDatabaseError
        If no absolute home directory is available
    """
    environ = os.environ if environ is None else environ
    platform = sys.platform if platform is None else platform
    xdg = environ.get("XDG_CACHE_HOME", "")
    if xdg and os.path.isabs(xdg):
        return Path(xdg) / "lverage"
    if platform.startswith("win"):
        local = environ.get("LOCALAPPDATA", "")
        if local:
            return Path(local) / "lverage" / "Cache"
    home = Path(home) if home is not None else Path.home()
    if not home.is_absolute():
        raise BlastDatabaseError(
            "cannot determine a home directory for the BLAST database cache; "
            f"set {CACHE_ENV_VAR} or pass --blast-db-cache"
        )
    if platform.startswith("win"):
        return home / "AppData" / "Local" / "lverage" / "Cache"
    if platform == "darwin":
        return home / "Library" / "Caches" / "lverage"
    return home / ".cache" / "lverage"


def resolve_cache_dir(configured=None, *, environ=None, platform=None, home=None):
    """Resolve the cache root: argument, then ``LVERAGE_CACHE_DIR``, then defaults.

    Parameters
    ----------
    configured : str or path, optional
        Directory given explicitly (the ``--blast-db-cache`` flag)
    environ : mapping, optional
        Environment variables; defaults to ``os.environ``
    platform : str, optional
        ``sys.platform`` value; defaults to the running platform
    home : str or path, optional
        Home directory; defaults to ``Path.home()``

    Returns
    -------
    pathlib.Path
        Absolute cache root
    """
    environ = os.environ if environ is None else environ
    if configured is not None and str(configured).strip():
        return Path(configured).expanduser().absolute()
    from_env = environ.get(CACHE_ENV_VAR, "")
    if from_env.strip():
        return Path(from_env).expanduser().absolute()
    return default_cache_dir(environ=environ, platform=platform, home=home)


def species_database_dir(cache_dir, tax_id):
    """Return the cache entry directory for one taxonomy ID.

    Parameters
    ----------
    cache_dir : str or path
        Cache root
    tax_id : int
        NCBI taxonomy ID

    Returns
    -------
    pathlib.Path
        ``<cache_dir>/blast/v1/refseq-reference/<tax_id>``
    """
    return _check_cache_dir(cache_dir).joinpath(*CACHE_LAYOUT, str(_check_tax_id(tax_id)))


def _make_private_dirs(path):
    """Create ``path`` and any missing parents with user-only permissions."""
    path = Path(path)
    missing = []
    while not path.exists():
        missing.append(path)
        if path.parent == path:
            break
        path = path.parent
    for directory in reversed(missing):
        try:
            directory.mkdir(mode=0o700)
        except FileExistsError:
            pass


def _valid_manifest(manifest, tax_id):
    if not isinstance(manifest, dict):
        return False
    if manifest.get("manifest_version") != MANIFEST_VERSION:
        return False
    if manifest.get("tax_id") != tax_id or isinstance(manifest.get("tax_id"), bool):
        return False
    for key in ("species_name", "assembly_accession", "built_at",
                "datasets_version", "makeblastdb_version"):
        if not isinstance(manifest.get(key), str) or not manifest[key].strip():
            return False
    for key in ("protein_count", "total_residues"):
        value = manifest.get(key)
        if isinstance(value, bool) or not isinstance(value, int) or value < 1:
            return False
    sha = manifest.get("fasta_sha256")
    return isinstance(sha, str) and _SHA256.fullmatch(sha) is not None


def read_manifest(entry_dir, tax_id):
    """Return a cache entry's manifest, or ``None`` if it is missing or invalid.

    An entry is valid only if its manifest parses, matches ``tax_id`` and the
    current manifest version, and the BLAST database index files exist.

    Parameters
    ----------
    entry_dir : str or path
        Cache entry directory
    tax_id : int
        Expected NCBI taxonomy ID

    Returns
    -------
    dict or None
        The manifest, or ``None`` when the entry is not usable
    """
    entry_dir = Path(entry_dir)
    try:
        with (entry_dir / MANIFEST_NAME).open(encoding="utf-8") as handle:
            manifest = json.load(handle)
    except (OSError, UnicodeError, ValueError):
        return None
    if not _valid_manifest(manifest, tax_id):
        return None
    if not any((entry_dir / f"{DATABASE_NAME}.{suffix}").is_file() for suffix in ("pin", "pal")):
        return None
    return manifest


def write_manifest(entry_dir, manifest):
    """Write ``manifest.json`` atomically into ``entry_dir``.

    Parameters
    ----------
    entry_dir : str or path
        Cache entry (or build) directory
    manifest : dict
        JSON-serializable manifest
    """
    entry_dir = Path(entry_dir)
    temporary = entry_dir / f".{MANIFEST_NAME}.tmp"
    with temporary.open("w", encoding="utf-8") as handle:
        json.dump(manifest, handle, indent=2, sort_keys=True)
        handle.write("\n")
        handle.flush()
        os.fsync(handle.fileno())
    os.replace(temporary, entry_dir / MANIFEST_NAME)


def pending_tax_ids(tax_ids, cache_dir, *, refresh=False):
    """Return the tax IDs that :func:`ensure_species_databases` would build.

    Parameters
    ----------
    tax_ids : iterable of int
        NCBI taxonomy IDs
    cache_dir : str or path
        Cache root
    refresh : bool, optional
        When true every tax ID is rebuilt

    Returns
    -------
    list of int
        Tax IDs with no valid cached database (all of them when ``refresh``)
    """
    cache_dir = _check_cache_dir(cache_dir)
    _check_build_options(refresh, {})
    tax_ids = [_check_tax_id(tax_id) for tax_id in tax_ids]
    if refresh:
        return tax_ids
    return [tax_id for tax_id in tax_ids if find_cached_database(cache_dir, tax_id) is None]


def find_cached_database(cache_dir, tax_id):
    """Return the cached database for ``tax_id`` without building it.

    Parameters
    ----------
    cache_dir : str or path
        Cache root
    tax_id : int
        NCBI taxonomy ID

    Returns
    -------
    SpeciesDatabase or None
        The valid cached database, or ``None`` if it is missing or invalid
    """
    entry = species_database_dir(cache_dir, tax_id)
    manifest = read_manifest(entry, tax_id)
    if manifest is None:
        return None
    return SpeciesDatabase(tax_id, str(entry / DATABASE_NAME), manifest, built=False)


@contextmanager
def _species_lock(cache_dir, tax_id):
    """Hold an exclusive per-taxonomy-ID lock (fcntl on POSIX, msvcrt on Windows)."""
    lock_dir = Path(cache_dir).joinpath(*CACHE_LAYOUT, ".locks")
    _make_private_dirs(lock_dir)
    handle = open(lock_dir / f"{tax_id}.lock", "a+b")
    try:
        try:
            import fcntl
        except ImportError:  # Windows
            import msvcrt
            import time
            while True:
                try:
                    handle.seek(0)
                    msvcrt.locking(handle.fileno(), msvcrt.LK_LOCK, 1)
                    break
                except OSError:
                    time.sleep(1)
            try:
                yield
            finally:
                handle.seek(0)
                msvcrt.locking(handle.fileno(), msvcrt.LK_UNLCK, 1)
        else:
            fcntl.flock(handle.fileno(), fcntl.LOCK_EX)
            try:
                yield
            finally:
                fcntl.flock(handle.fileno(), fcntl.LOCK_UN)
    finally:
        handle.close()


def _require_tools(tools):
    """Resolve executables, raising :class:`ToolNotFoundError` naming every missing one."""
    resolved = {}
    missing = []
    for role, executable in tools.items():
        path = shutil.which(executable)
        if path is None:
            missing.append(f"{role} ({executable})")
        else:
            resolved[role] = path
    if missing:
        raise ToolNotFoundError(
            "required tool(s) not found on PATH: " + ", ".join(missing)
            + ". Install BLAST+ and the NCBI datasets CLI, e.g. "
            "conda install -c conda-forge -c bioconda blast ncbi-datasets-cli"
        )
    return resolved


def _tool_version(executable, flag):
    try:
        result = subprocess.run([executable, flag], capture_output=True, text=True, check=True)
    except (OSError, subprocess.CalledProcessError):
        return "unknown"
    lines = [line.strip() for line in (result.stdout or "").splitlines() if line.strip()]
    return lines[0] if lines else "unknown"


def _stderr_text(error):
    detail = getattr(error, "stderr", None) or getattr(error, "stdout", None) or ""
    if isinstance(detail, bytes):
        detail = detail.decode("utf-8", errors="replace")
    return " ".join(str(detail).split())[:500]


def _download(datasets, tax_id, destination):
    command = [
        datasets, "download", "genome", "taxon", str(tax_id),
        "--reference", "--include", "protein", "--no-progressbar",
        "--filename", str(destination),
    ]
    try:
        subprocess.run(command, capture_output=True, text=True, check=True)
    except FileNotFoundError as error:
        raise ToolNotFoundError(f"datasets executable not found: {datasets}") from error
    except subprocess.CalledProcessError as error:
        detail = _stderr_text(error)
        if _NO_ASSEMBLY_PATTERNS.search(detail):
            raise NoReferenceGenomeError(
                f"NCBI has no reference genome for tax ID {tax_id}: {detail}"
            ) from error
        raise DownloadError(
            f"datasets download failed for tax ID {tax_id} (no network access?): "
            f"{detail or f'exit status {error.returncode}'}"
        ) from error
    if not Path(destination).is_file():
        raise DownloadError(f"datasets reported success but wrote no file for tax ID {tax_id}")


def _extract_proteome(archive_path, tax_id, fasta_path):
    """Copy the single reference protein.faa out of a datasets zip and summarize it."""
    try:
        archive = zipfile.ZipFile(archive_path)
    except (OSError, zipfile.BadZipFile) as error:
        raise DownloadError(f"datasets download for tax ID {tax_id} is not a valid zip: {error}") from error
    with archive:
        names = archive.namelist()
        reports = []
        for name in names:
            if name.endswith("assembly_data_report.jsonl"):
                for line in archive.read(name).decode("utf-8", errors="replace").splitlines():
                    if line.strip():
                        try:
                            reports.append(json.loads(line))
                        except ValueError:
                            pass
        proteins = sorted(
            name for name in names
            if re.fullmatch(r"ncbi_dataset/data/[^/]+/protein\.faa", name)
        )
        accessions = sorted({report.get("accession") for report in reports
                             if isinstance(report.get("accession"), str)})
        if not proteins:
            if not reports:
                raise NoReferenceGenomeError(
                    f"NCBI has no reference genome for tax ID {tax_id}"
                )
            raise NoProteinAnnotationError(
                f"the reference genome for tax ID {tax_id} ({', '.join(accessions) or 'unknown'}) "
                "has no protein annotation"
            )
        if len(proteins) > 1:
            found = ", ".join(name.split("/")[2] for name in proteins)
            raise BuildError(
                f"tax ID {tax_id} matched {len(proteins)} reference assemblies ({found}); "
                "use a species-level taxonomy ID"
            )
        accession = proteins[0].split("/")[2]
        if not accession.startswith("GCF_"):
            raise NoReferenceGenomeError(
                f"the reference genome for tax ID {tax_id} is {accession}, a GenBank "
                "assembly; there is no RefSeq reference genome"
            )
        organism = next((report.get("organism", {}).get("organismName")
                         for report in reports if report.get("accession") == accession), None)

        digest = hashlib.sha256()
        seen = set()
        duplicates = []
        species = Counter()
        first_id = None
        count = 0
        with archive.open(proteins[0]) as source, open(fasta_path, "wb") as target:
            for raw_line in source:
                digest.update(raw_line)
                target.write(raw_line)
                if not raw_line.startswith(b">"):
                    continue
                header = raw_line[1:].decode("utf-8", errors="replace").strip()
                identifier = header.split(None, 1)[0] if header else ""
                count += 1
                if first_id is None:
                    first_id = identifier
                if identifier in seen and len(duplicates) < 5:
                    duplicates.append(identifier)
                seen.add(identifier)
                brackets = re.findall(r"\[([^\]]+)\]", header)
                if brackets:
                    species[brackets[-1].strip()] += 1
    if count == 0 or not first_id:
        raise NoProteinAnnotationError(
            f"the reference proteome for tax ID {tax_id} ({accession}) contains no proteins"
        )
    if duplicates:
        raise BuildError(
            f"the proteome for tax ID {tax_id} has duplicate record identifiers "
            f"(makeblastdb -parse_seqids needs unique ids): {', '.join(duplicates)}"
        )
    species_name = species.most_common(1)[0][0] if species else (organism or "")
    if not species_name:
        raise BuildError(f"cannot determine the species name for tax ID {tax_id}")
    return {
        "assembly_accession": accession,
        "assembly_organism_name": organism,
        "species_name": species_name,
        "protein_count": count,
        "fasta_sha256": digest.hexdigest(),
        "first_id": first_id,
    }


def _build_in(work_dir, tax_id, tools):
    """Download and build one species database inside ``work_dir``; return its manifest."""
    work_dir = Path(work_dir)
    archive = work_dir / "download.zip"
    fasta = work_dir / f"{DATABASE_NAME}.faa"
    prefix = work_dir / DATABASE_NAME
    _download(tools["datasets"], tax_id, archive)
    summary = _extract_proteome(archive, tax_id, fasta)
    archive.unlink()
    title = (f"{summary['species_name']} RefSeq reference proteome "
             f"{summary['assembly_accession']} (taxid {tax_id})")
    try:
        subprocess.run(
            [tools["makeblastdb"], "-in", str(fasta), "-dbtype", "prot", "-parse_seqids",
             "-max_file_sz", "3GB", "-taxid", str(tax_id), "-title", title,
             "-out", str(prefix)],
            capture_output=True, text=True, check=True,
        )
    except subprocess.CalledProcessError as error:
        raise BuildError(f"makeblastdb failed for tax ID {tax_id}: {_stderr_text(error)}") from error
    try:
        retrieved = subprocess.run(
            [tools["blastdbcmd"], "-db", str(prefix), "-entry", summary["first_id"],
             "-outfmt", "%a"],
            capture_output=True, text=True, check=True,
        )
    except subprocess.CalledProcessError as error:
        raise BuildError(
            f"built the database for tax ID {tax_id} but could not retrieve "
            f"{summary['first_id']} from it: {_stderr_text(error)}"
        ) from error
    if not (retrieved.stdout or "").strip():
        raise BuildError(
            f"built the database for tax ID {tax_id} but retrieving {summary['first_id']} returned nothing"
        )
    try:
        info = subprocess.run(
            [tools["blastdbcmd"], "-db", str(prefix), "-info"],
            capture_output=True, text=True, check=True,
        )
    except subprocess.CalledProcessError as error:
        raise BuildError(f"blastdbcmd -info failed for tax ID {tax_id}: {_stderr_text(error)}") from error
    from .blast import _parse_total_residues
    residues = _parse_total_residues(info.stdout)
    if not residues:
        raise BuildError(f"could not read the residue count of the database for tax ID {tax_id}")
    fasta.unlink()
    manifest = {
        "manifest_version": MANIFEST_VERSION,
        "layout": "/".join(CACHE_LAYOUT),
        "tax_id": tax_id,
        "species_name": summary["species_name"],
        "assembly_accession": summary["assembly_accession"],
        "assembly_organism_name": summary["assembly_organism_name"],
        "protein_count": summary["protein_count"],
        "total_residues": residues,
        "fasta_sha256": summary["fasta_sha256"],
        "database_name": DATABASE_NAME,
        "built_at": datetime.now(timezone.utc).isoformat(),
        "source_command": f"datasets download genome taxon {tax_id} --reference --include protein",
        "datasets_version": _tool_version(tools["datasets"], "--version"),
        "makeblastdb_version": _tool_version(tools["makeblastdb"], "-version"),
    }
    write_manifest(work_dir, manifest)
    return manifest


def build_species_database(tax_id, cache_dir, *, refresh=False, datasets="datasets",
                           makeblastdb="makeblastdb", blastdbcmd="blastdbcmd"):
    """Return a usable database for ``tax_id``, building it if needed.

    The cache is checked under a per-taxonomy-ID lock, so concurrent callers
    build each database once; later callers wait and then reuse it. A missing
    or invalid entry, or ``refresh=True``, triggers a build in a temporary
    directory that is renamed into place only after it succeeds.

    Parameters
    ----------
    tax_id : int
        NCBI taxonomy ID
    cache_dir : str or path
        Cache root (see :func:`resolve_cache_dir`)
    refresh : bool, optional
        Rebuild even if a valid cached database exists
    datasets : str, optional
        NCBI ``datasets`` executable name or path
    makeblastdb : str, optional
        ``makeblastdb`` executable name or path
    blastdbcmd : str, optional
        ``blastdbcmd`` executable name or path

    Returns
    -------
    SpeciesDatabase
        The cached or newly built database

    Raises
    ------
    BlastDatabaseError
        One of its subclasses, describing why the database could not be built
    """
    _check_tax_id(tax_id)
    cache_dir = _check_cache_dir(cache_dir)
    _check_build_options(refresh, {"datasets": datasets, "makeblastdb": makeblastdb,
                                   "blastdbcmd": blastdbcmd})
    base = cache_dir.joinpath(*CACHE_LAYOUT)
    _make_private_dirs(base)
    with _species_lock(cache_dir, tax_id):
        if not refresh:
            cached = find_cached_database(cache_dir, tax_id)
            if cached is not None:
                return cached
        tools = _require_tools({"datasets": datasets, "makeblastdb": makeblastdb,
                                "blastdbcmd": blastdbcmd})
        scratch = base / ".tmp"
        _make_private_dirs(scratch)
        # Leftovers from a crashed build of this tax ID; safe to remove under the lock.
        for stale in scratch.glob(f"{tax_id}-*"):
            shutil.rmtree(stale, ignore_errors=True)
        work_dir = Path(tempfile.mkdtemp(prefix=f"{tax_id}-build-", dir=scratch))
        try:
            manifest = _build_in(work_dir, tax_id, tools)
            entry = species_database_dir(cache_dir, tax_id)
            retired = None
            if os.path.lexists(entry):
                retired = Path(tempfile.mkdtemp(prefix=f"{tax_id}-old-", dir=scratch))
                os.rmdir(retired)
                os.rename(entry, retired)
            os.rename(work_dir, entry)
            if retired is not None:
                shutil.rmtree(retired, ignore_errors=True)
        except BaseException:
            shutil.rmtree(work_dir, ignore_errors=True)
            raise
    return SpeciesDatabase(tax_id, str(entry / DATABASE_NAME), manifest, built=True)


def ensure_species_databases(tax_ids, cache_dir, *, refresh=False, datasets="datasets",
                             makeblastdb="makeblastdb", blastdbcmd="blastdbcmd",
                             progress=None):
    """Find or build a database for every tax ID.

    Parameters
    ----------
    tax_ids : iterable of int
        NCBI taxonomy IDs
    cache_dir : str or path
        Cache root (see :func:`resolve_cache_dir`)
    refresh : bool, optional
        Rebuild every database even if a valid cached one exists
    datasets : str, optional
        NCBI ``datasets`` executable name or path
    makeblastdb : str, optional
        ``makeblastdb`` executable name or path
    blastdbcmd : str, optional
        ``blastdbcmd`` executable name or path
    progress : callable, optional
        Called with a short message before each build

    Returns
    -------
    tuple
        ``(databases, failures)``: tax ID -> :class:`SpeciesDatabase` for the
        usable ones, and tax ID -> :class:`BlastDatabaseError` for the rest
    """
    cache_dir = _check_cache_dir(cache_dir)
    _check_build_options(refresh, {"datasets": datasets, "makeblastdb": makeblastdb,
                                   "blastdbcmd": blastdbcmd})
    tax_ids = [_check_tax_id(tax_id) for tax_id in tax_ids]
    databases = {}
    failures = {}
    for tax_id in tax_ids:
        try:
            if not refresh:
                cached = find_cached_database(cache_dir, tax_id)
                if cached is not None:
                    databases[tax_id] = cached
                    continue
            if progress is not None:
                progress(f"building BLAST database for tax ID {tax_id}")
            databases[tax_id] = build_species_database(
                tax_id, cache_dir, refresh=refresh, datasets=datasets,
                makeblastdb=makeblastdb, blastdbcmd=blastdbcmd,
            )
        except BlastDatabaseError as error:
            failures[tax_id] = error
        except OSError as error:
            failures[tax_id] = BlastDatabaseError(f"tax ID {tax_id}: {error}")
    return databases, failures
