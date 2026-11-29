"""BLAST-based ortholog searchers."""

from collections.abc import Mapping, Sequence
from io import StringIO
import logging
import math
import re
import shutil
import subprocess

from Bio.Blast import NCBIXML

from ._validation import is_finite_real, require_integer, require_real
from .ortholog_searcher import OrthologRecord, OrthologSearcherTemplate


LOGGER = logging.getLogger(__name__)
# Terms that mark a hit as not a usable, named protein. "isoform" is not in
# this list: RefSeq names most eukaryotic proteins "<name> isoform N", so
# excluding it would discard the majority of orthologs in a RefSeq-built
# database.
DEFAULT_EXCLUDED_TERMS = (
    "hypothetical",
    "unnamed",
    "uncharacterized",
    "unknown",
    "partial",
)
# BLAST+'s own default for -max_target_seqs. The search keeps at least this
# many targets so that species ranked below a dominant one still reach the
# per-species top-N filter.
DEFAULT_MAX_TARGET_SEQS = 500


def _check_positive_int(name, value):
    """Return ``value`` if it is a positive integer, otherwise raise ``ValueError``.

    ``bool`` and non-integral numbers (including NaN and infinities) are
    rejected; the message names the parameter and the rejected value.
    """
    return require_integer(value, name, minimum=1)


def _resolve_executable(executable : str) -> str:
    resolved_executable = shutil.which(executable)
    if resolved_executable is None:
        raise FileNotFoundError(f"BLAST+ executable not found: {executable}")
    return resolved_executable


def _copy_species_map(species_map : Mapping[str, int]) -> dict[str, int]:
    if not isinstance(species_map, Mapping) or not species_map:
        raise ValueError("species_map must be a nonempty mapping")

    copied_map = {}
    for species_name, species_tax_id in species_map.items():
        if not isinstance(species_name, str) or not species_name.strip():
            raise ValueError("species_map names must be nonempty strings")
        copied_map[species_name] = require_integer(
            species_tax_id, f"species_map[{species_name!r}]", minimum=1,
        )
    return copied_map


def _copy_excluded_terms(excluded_terms : Sequence[str] | None) -> list[str]:
    terms = DEFAULT_EXCLUDED_TERMS if excluded_terms is None else excluded_terms
    if isinstance(terms, str) or not isinstance(terms, Sequence):
        raise TypeError("excluded_terms must be a sequence of strings")
    if any(not isinstance(term, str) for term in terms):
        raise TypeError("excluded_terms must contain only strings")
    return list(terms)


_INFO_PATTERN = re.compile(r"([\d,]+)\s+sequences;\s+([\d,]+)\s+total\s+residues")


def _parse_total_residues(info_text):
    """Return the total residue count from ``blastdbcmd -info`` output, or None."""
    match = _INFO_PATTERN.search(info_text or "")
    if match is None:
        return None
    return int(match.group(2).replace(",", ""))


def _copy_species_databases(species_databases, species_map):
    """Validate a tax ID -> database prefix mapping against the species map."""
    if not isinstance(species_databases, Mapping) or not species_databases:
        raise ValueError(
            f"species_databases must be a nonempty mapping, got {species_databases!r}"
        )
    names_by_tax_id = {}
    for name, tax_id in species_map.items():
        names_by_tax_id.setdefault(tax_id, []).append(name)
    copied = {}
    for tax_id, prefix in species_databases.items():
        if isinstance(tax_id, bool) or not isinstance(tax_id, int) or tax_id <= 0:
            raise ValueError(
                f"species_databases keys must be positive integer tax IDs, got {tax_id!r}"
            )
        if not isinstance(prefix, str) or not prefix.strip():
            raise ValueError(
                f"species_databases prefix for tax ID {tax_id} must be a nonempty string, got {prefix!r}"
            )
        names = names_by_tax_id.get(tax_id)
        if not names:
            raise ValueError(f"species_databases tax ID {tax_id!r} is not in species_map")
        if len(names) > 1:
            raise ValueError(
                f"species_map gives tax ID {tax_id!r} more than one name ({', '.join(names)}); "
                "per-species databases need one name per tax ID"
            )
        copied[tax_id] = prefix
    missing = sorted(set(names_by_tax_id) - set(copied))
    if missing:
        raise ValueError(
            "species_databases has no database for species_map tax IDs: "
            + ", ".join(str(tax_id) for tax_id in missing)
        )
    return copied


def _parse_blast_alignments(blast_xml, query_length, species_lookup, excluded_terms,
                            fixed_species=None):
    """Parse one blastp XML result into filtered hit dictionaries.

    Returns ``(raw_alignment_count, hits)``. Hits whose description contains
    an excluded term, or whose species cannot be resolved, are dropped here,
    before the per-species top-N cut, so they never use up a species' quota.
    ``fixed_species`` is a ``(name, tax_id)`` pair for a per-species database;
    when given, every hit belongs to that species and header brackets are not
    read.
    """
    blast_records = list(NCBIXML.parse(StringIO(blast_xml)))
    if len(blast_records) != 1:
        raise ValueError("BLAST output did not contain exactly one query result")

    raw_alignments = blast_records[0].alignments
    hits = []
    for alignment in raw_alignments:
        try:
            description = alignment.hit_def
            if any(term.casefold() in description.casefold() for term in excluded_terms):
                LOGGER.warning("Skipping excluded BLAST hit: %s", description)
                continue

            if fixed_species is not None:
                species = fixed_species
            else:
                # RefSeq puts the organism in the last bracketed field; protein
                # names may contain their own brackets, e.g.
                # "superoxide dismutase [Cu-Zn] [Homo sapiens]".
                bracketed_fields = re.findall(r"\[([^\]]+)\]", description)
                if not bracketed_fields:
                    LOGGER.warning("Skipping BLAST hit without a bracketed species: %s", description)
                    continue
                species = species_lookup.get(bracketed_fields[-1].strip().casefold())
                if species is None:
                    LOGGER.warning("Skipping BLAST hit with an unresolved species: %s", description)
                    continue

            hsps = list(alignment.hsps)
            if not hsps:
                LOGGER.warning("Skipping BLAST hit without HSPs: %s", description)
                continue
            bad_expects = [hsp.expect for hsp in hsps
                           if not is_finite_real(hsp.expect, minimum=0)]
            if bad_expects:
                # min() over NaN is order dependent, so any invalid E-value
                # makes the best-HSP choice untrustworthy.
                LOGGER.warning(
                    "Skipping BLAST hit with a non-finite or negative E-value %r: %s",
                    bad_expects[0], description,
                )
                continue
            best_hsp = min(hsps, key=lambda hsp: hsp.expect)
            identity = best_hsp.identities / best_hsp.align_length
            query_coverage = (
                best_hsp.query_end - best_hsp.query_start + 1
            ) / query_length
            for metric_name, metric in (("identity", identity),
                                        ("query_coverage", query_coverage)):
                if not is_finite_real(metric, minimum=0, maximum=1):
                    raise ValueError(
                        f"BLAST {metric_name} must be a finite ratio from 0 to 1, got {metric!r}"
                    )
            hits.append({
                "accession": alignment.accession,
                "description": description,
                "hit_id": getattr(alignment, "hit_id", None),
                "species_name": species[0],
                "species_tax_id": species[1],
                "evalue": float(best_hsp.expect),
                "bit_score": getattr(best_hsp, "bits", None),
                "identity": float(identity),
                "query_coverage": float(query_coverage),
            })
        except (AttributeError, TypeError, ValueError, ZeroDivisionError):
            LOGGER.warning("Skipping malformed BLAST hit", exc_info=True)
    return len(raw_alignments), hits


def _parse_blast_hits(blast_xml, query_length, species_lookup, excluded_terms):
    """Return the filtered hits of one blastp XML result, without the top-N cut."""
    return _parse_blast_alignments(blast_xml, query_length, species_lookup, excluded_terms)[1]


def _hit_rank(hit):
    """Deterministic ranking key: E-value, then bit score (higher first), then accession."""
    bit_score = hit.get("bit_score")
    if isinstance(bit_score, bool) or not isinstance(bit_score, (int, float)) or not math.isfinite(bit_score):
        bit_score = 0.0
    return (hit["evalue"], -bit_score, hit.get("accession") or "", hit.get("hit_id") or "")


def _top_n_per_species(hits, top_n):
    """Keep at most ``top_n`` hits per species tax ID, ranked by :func:`_hit_rank`.

    The kept hits are returned in :func:`_hit_rank` order across all species.
    """
    by_species = {}
    for hit in hits:
        by_species.setdefault(hit["species_tax_id"], []).append(hit)
    kept = []
    for species_hits in by_species.values():
        species_hits.sort(key=_hit_rank)
        kept.extend(species_hits[:top_n])
    kept.sort(key=_hit_rank)
    return kept


def _make_ortholog(hit, sequence):
    return OrthologRecord(
        accession=hit["accession"],
        description=hit["description"],
        species_name=hit["species_name"],
        species_tax_id=hit["species_tax_id"],
        sequence=sequence,
        evalue=hit["evalue"],
        identity=hit["identity"],
        query_coverage=hit["query_coverage"],
        hit_id=hit.get("hit_id"),
    )


def _hit_failure(hit, reason):
    """Describe one skipped BLAST hit for ``LocalBlastSearcher.last_failures``."""
    return {
        "stage_name": "blast", "item": "hit-retrieval",
        "hit_id": hit.get("hit_id"), "accession": hit.get("accession"),
        "species_name": hit.get("species_name"), "species_tax_id": hit.get("species_tax_id"),
        "error": f"BLAST hit {hit.get('hit_id') or hit.get('accession')} skipped: {reason}",
    }


def _safe_search_reason(error):
    """Return a redacted diagnostic for a failed per-species blastp search.

    Uses the tool's stderr when there is one, otherwise the exception's own
    message (never the command line), with the same redaction as retrieval.
    """
    detail = getattr(error, "stderr", None)
    if isinstance(detail, bytes):
        detail = detail.decode("utf-8", errors="replace")
    if isinstance(detail, str) and detail.strip():
        return _safe_retrieval_reason(error)
    message = str(error) if not isinstance(error, subprocess.CalledProcessError) else ""
    return _redact(f"{type(error).__name__}: {message or 'blastp search failed'}")


def _redact(detail):
    detail = re.sub(r"https?://[^\s]+", "<url-redacted>", detail)
    detail = re.sub(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}", "<email-redacted>", detail)
    detail = re.sub(r"(?i)(token|password|secret|api[_-]?key)=([^\s&]+)", r"\1=<redacted>", detail)
    return detail.strip()


def _safe_retrieval_reason(error):
    """Return a diagnostic without echoing command arguments or credentials."""
    detail = getattr(error, "stderr", None)
    if isinstance(detail, bytes):
        detail = detail.decode("utf-8", errors="replace")
    if not isinstance(detail, str) or not detail.strip():
        detail = f"{type(error).__name__}: sequence retrieval failed"
    detail = re.sub(r"https?://[^\s]+", "<url-redacted>", detail)
    detail = re.sub(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}", "<email-redacted>", detail)
    detail = re.sub(r"(?i)(token|password|secret|api[_-]?key)=([^\s&]+)", r"\1=<redacted>", detail)
    return detail.strip()


class LocalBlastSearcher(OrthologSearcherTemplate):
    """
    Search local BLAST protein databases for orthologs.

    Two database layouts are supported, and exactly one must be given:

    * a single combined database (``database_path``), whose hit descriptions
      carry the species in their last bracketed field; or
    * one database per species (``species_databases``, NCBI tax ID mapped to
      a database prefix), searched one at a time. Each hit's species comes
      from the database it was found in, not from its description, and its
      complete sequence is retrieved from that same database.

    In per-species mode blastp is given ``-dbsize`` equal to the total residue
    count of all the species databases, so E-values (and
    ``evalue_threshold``) mean what they would against one combined database
    of the same species.

    Parameters
    ----------
    database_path : str, optional
        Combined BLAST protein database prefix. Mutually exclusive with
        ``species_databases``.
    species_map : mapping
        Scientific species names mapped to positive NCBI taxonomic identifiers
    blastp_path : str, optional
        Executable name or path for ``blastp``
    blastdbcmd_path : str, optional
        Executable name or path for ``blastdbcmd``
    evalue_threshold : float, optional
        Maximum BLAST expectation value; a finite real number greater than
        zero (``bool`` and NaN are rejected with ``ValueError``)
    top_n : int, optional
        Maximum number of hits retained per species (default 20). Hits are
        filtered by description and species first, then ranked within each
        species by E-value, bit score (higher first) and accession, so one
        species with many strong hits cannot crowd out the others.
    excluded_terms : sequence, optional
        Case-insensitive description terms to exclude; an empty sequence disables filtering
    max_target_seqs : int, optional
        Number of target sequences each blastp run reports before the
        per-species filter is applied. With a combined database it defaults to
        the larger of ``top_n`` times the number of species and
        ``DEFAULT_MAX_TARGET_SEQS``; with per-species databases (one run per
        species) to the larger of ``top_n`` and ``DEFAULT_MAX_TARGET_SEQS``.
        An explicit value applies to every run.
    species_databases : mapping, optional
        NCBI tax IDs mapped to per-species BLAST database prefixes. Every tax
        ID in ``species_map`` needs exactly one database and one species name.
        Mutually exclusive with ``database_path``.

    Notes
    -----
    With a single combined database, BLAST's own ``-max_target_seqs`` limit is
    applied across all species before Lverage sees the result, so a species
    whose hits all rank below that depth can still be cut off. Per-species
    databases avoid this: each species is searched on its own, so the
    per-species ``top_n`` cut is exact.
    """

    supports_evidence_collector = True

    def __init__(self,
                 database_path=None,
                 species_map=None,
                 blastp_path="blastp",
                 blastdbcmd_path="blastdbcmd",
                 evalue_threshold=1e-6,
                 top_n=20,
                 excluded_terms=None,
                 max_target_seqs=None,
                 *,
                 species_databases=None):
        if (database_path is None) == (species_databases is None):
            raise ValueError(
                "give exactly one of database_path or species_databases, got "
                f"database_path={database_path!r}, species_databases={species_databases!r}"
            )
        if database_path is not None and (
                not isinstance(database_path, str) or not database_path.strip()):
            raise ValueError(f"database_path must be a nonempty string, got {database_path!r}")
        evalue_threshold = require_real(
            evalue_threshold, "evalue_threshold", minimum=0, min_inclusive=False,
        )
        top_n = _check_positive_int("top_n", top_n)
        if max_target_seqs is not None:
            max_target_seqs = _check_positive_int("max_target_seqs", max_target_seqs)

        self.database_path = database_path
        self.species_map = _copy_species_map(species_map)
        self.species_databases = (
            None if species_databases is None
            else _copy_species_databases(species_databases, self.species_map)
        )
        self.blastp_path = _resolve_executable(blastp_path)
        self.blastdbcmd_path = _resolve_executable(blastdbcmd_path)
        self.evalue_threshold = evalue_threshold
        self.top_n = top_n
        if max_target_seqs is None:
            species_per_search = len(self.species_map) if self.species_databases is None else 1
            max_target_seqs = max(top_n * species_per_search, DEFAULT_MAX_TARGET_SEQS)
        self.max_target_seqs = max_target_seqs
        self.excluded_terms = _copy_excluded_terms(excluded_terms)
        self.__species_lookup = {
            species_name.casefold(): (species_name, species_tax_id)
            for species_name, species_tax_id in self.species_map.items()
        }

        species_by_tax_id = {tax_id: name for name, tax_id in self.species_map.items()}
        if self.species_databases is None:
            self._sources = [{"database_path": database_path, "species": None}]
        else:
            self._sources = [
                {"database_path": prefix, "species": (species_by_tax_id[tax_id], tax_id)}
                for tax_id, prefix in self.species_databases.items()
            ]
        self.database_residues = {}
        for source in self._sources:
            info = subprocess.run(
                [self.blastdbcmd_path, "-db", source["database_path"], "-info"],
                capture_output=True,
                check=True,
                text=True,
            )
            residues = _parse_total_residues(getattr(info, "stdout", ""))
            if self.species_databases is not None and not residues:
                raise ValueError(
                    "could not read the total residue count of BLAST database "
                    f"{source['database_path']!r} from blastdbcmd -info"
                )
            self.database_residues[source["database_path"]] = residues
        # E-values from separate per-species searches are made comparable by
        # giving every search the size of the union of the databases.
        self.last_failures = []
        self.dbsize = (
            None if self.species_databases is None
            else sum(self.database_residues.values())
        )

    @property
    def mode(self):
        """``"combined"`` or ``"per-species"``."""
        return "combined" if self.species_databases is None else "per-species"

    def get_orthologs(self, sequence : str, *, evidence_collector=None) -> list[OrthologRecord]:
        """
        Search the configured local database for complete ortholog proteins.

        Parameters
        ----------
        sequence : str
            Protein sequence used as the BLAST query
        evidence_collector : object, optional
            Evidence collector, defaulting to ``None``. When provided, BLAST
            search, retrieval attempts, and retained ortholog evidence are
            reported incrementally as the search progresses.

        Returns
        -------
        list
            Resolved ortholog records, at most ``top_n`` per species, ordered
            by E-value, then bit score (higher first), then accession

        Notes
        -----
        One failing item does not end the search. A hit whose complete
        sequence cannot be retrieved, or whose record cannot be built, is
        skipped; in per-species mode a species whose blastp run fails is
        skipped and the other species are searched. Each skipped item is
        appended to ``last_failures`` (reset on every call) as a dict with
        ``stage_name``, ``item`` (``"hit-retrieval"`` or ``"species-search"``),
        ``error`` and identifying fields. The search still raises when every
        species fails, when the combined database search fails, or when the
        evidence collector fails.
        """

        if not isinstance(sequence, str) or not sequence.strip():
            raise ValueError("sequence must be a nonempty string")

        if evidence_collector is not None:
            evidence_collector.set_stage("blast")

        self.last_failures = []
        raw_count = 0
        filtered_hits = []
        source_errors = []
        for source in self._sources:
            command = [
                self.blastp_path,
                "-db", source["database_path"],
                "-query", "-",
                "-outfmt", "5",
                "-evalue", str(self.evalue_threshold),
                "-max_target_seqs", str(self.max_target_seqs),
            ]
            if self.dbsize is not None:
                command += ["-dbsize", str(self.dbsize)]
            try:
                result = subprocess.run(
                    command,
                    input=f">query\n{sequence}\n",
                    capture_output=True,
                    check=True,
                    text=True,
                )
                source_count, source_hits = _parse_blast_alignments(
                    result.stdout,
                    len(sequence),
                    self.__species_lookup,
                    self.excluded_terms,
                    fixed_species=source["species"],
                )
            except Exception as error:
                # A combined database is the only source, so its failure
                # still ends the search. In per-species mode one species'
                # failure is recorded and the other species are searched.
                if self.species_databases is None:
                    raise
                source_errors.append(error)
                species_name, species_tax_id = source["species"]
                reason = _safe_search_reason(error)
                LOGGER.warning(
                    "BLAST search failed for %s (%s); continuing with the other species: %s",
                    species_name, species_tax_id, reason,
                )
                failure = {
                    "stage_name": "blast", "item": "species-search",
                    "species_name": species_name, "species_tax_id": species_tax_id,
                    "error": f"blastp failed for {species_name} ({species_tax_id}): {reason}",
                    "exception_type": type(error).__name__,
                }
                self.last_failures.append(failure)
                if evidence_collector is not None:
                    evidence_collector.emit("stage_failure", status="failed", **failure)
                continue
            raw_count += source_count
            for hit in source_hits:
                hit["database_path"] = source["database_path"]
            filtered_hits.extend(source_hits)
        if source_errors and len(source_errors) == len(self._sources):
            # Every species failed: there is no usable search result.
            raise source_errors[0]
        orthologs = []
        hits = _top_n_per_species(filtered_hits, self.top_n)
        if evidence_collector is not None:
            evidence_collector.emit(
                "blast_search",
                status=("no-hits" if not raw_count else "hits-found" if hits else "no-retained-hits"),
                hit_count=raw_count, retained_hit_count=len(hits),
                retrieved_count=0, skipped_count=0, error="",
                top_n_per_species=self.top_n,
                database_mode=self.mode,
            )

        skipped_count = 0
        evidence_exception = None

        def emit_evidence(event, **payload):
            nonlocal evidence_exception
            if evidence_collector is None:
                return
            try:
                evidence_collector.emit(event, **payload)
            except Exception as error:
                evidence_exception = error
                raise

        try:
            for hit_index, hit in enumerate(hits, start=1):
                retrieval_fields = {
                    "hit_group": hit_index,
                    "description": hit["description"],
                    "species_name": hit["species_name"],
                    "species_tax_id": hit["species_tax_id"],
                    "evalue": hit["evalue"],
                    "identity_ratio": hit["identity"],
                    "identity_percent": hit["identity"] * 100,
                    "query_coverage_ratio": hit["query_coverage"],
                    "query_coverage_percent": hit["query_coverage"] * 100,
                }
                complete_sequence = ""
                entries = [hit["hit_id"]]
                if hit["accession"] and hit["accession"] != hit["hit_id"]:
                    entries.append(hit["accession"])
                retrieval_errors = []
                for entry in entries:
                    if not entry:
                        continue
                    try:
                        complete_sequence = self.__get_complete_sequence(
                            entry, hit["database_path"])
                    except subprocess.CalledProcessError as error:
                        LOGGER.warning("Failed to retrieve BLAST hit: %s", entry)
                        reason = _safe_retrieval_reason(error)
                        retrieval_errors.append(f"{entry}: {reason}")
                        emit_evidence(
                            "ortholog_retrieval", status="attempt-failed",
                            hit_id=hit.get("hit_id"), accession=hit.get("accession"),
                            attempted_identifier=entry, error=reason,
                            **retrieval_fields,
                        )
                        continue
                    except Exception as error:
                        # Unexpected (not a blastdbcmd exit status): record it
                        # against this hit and move on to the next one.
                        LOGGER.warning("Unexpected error retrieving BLAST hit %s", entry,
                                       exc_info=True)
                        reason = _safe_retrieval_reason(error)
                        retrieval_errors.append(f"{entry}: {reason}")
                        emit_evidence(
                            "ortholog_retrieval", status="attempt-failed",
                            hit_id=hit.get("hit_id"), accession=hit.get("accession"),
                            attempted_identifier=entry, error=reason,
                            **retrieval_fields,
                        )
                        continue
                    if complete_sequence:
                        break
                    retrieval_errors.append(f"{entry}: empty sequence returned")
                    emit_evidence(
                        "ortholog_retrieval", status="attempt-failed",
                        hit_id=hit.get("hit_id"), accession=hit.get("accession"),
                        attempted_identifier=entry,
                        error="empty sequence returned",
                        **retrieval_fields,
                    )
                if not complete_sequence:
                    LOGGER.warning(
                        "Skipping BLAST hit whose complete protein could not be retrieved: %s",
                        hit.get("hit_id") or hit.get("accession"),
                    )
                    skipped_count += 1
                    reason = "; ".join(retrieval_errors) or "no usable hit identifier was available"
                    self.last_failures.append(_hit_failure(hit, reason))
                    emit_evidence(
                        "ortholog_retrieval", status="skipped",
                        hit_id=hit.get("hit_id"), accession=hit.get("accession"),
                        attempted_identifier="", error=reason,
                        **retrieval_fields,
                    )
                    continue
                try:
                    ortholog = _make_ortholog(hit, complete_sequence)
                except Exception as error:
                    LOGGER.warning("Skipping BLAST hit whose record could not be built: %s",
                                   hit.get("hit_id") or hit.get("accession"), exc_info=True)
                    skipped_count += 1
                    reason = f"record construction failed: {_safe_retrieval_reason(error)}"
                    self.last_failures.append(_hit_failure(hit, reason))
                    emit_evidence(
                        "ortholog_retrieval", status="skipped",
                        hit_id=hit.get("hit_id"), accession=hit.get("accession"),
                        attempted_identifier="", error=reason,
                        **retrieval_fields,
                    )
                    continue
                orthologs.append(ortholog)
                emit_evidence("ortholog", ortholog=ortholog, status="retained", error="")
        except Exception:
            if evidence_collector is not None:
                try:
                    if evidence_exception is not None:
                        failure_status = "evidence-write-failed"
                        failure_detail = "evidence callback failed while reporting BLAST results"
                    else:
                        failure_status = "processing-failed"
                        failure_detail = "unexpected BLAST hit-processing failure"
                    evidence_collector.emit(
                        "blast_search_summary",
                        status=failure_status,
                        hit_count=len(hits), retrieved_count=len(orthologs),
                        skipped_count=skipped_count,
                        error=failure_detail,
                    )
                except Exception:
                    LOGGER.exception("Failed to emit BLAST failure summary")
            raise

        if evidence_collector is not None and hits:
            retrieved_count = len(orthologs)
            search_status = (
                "retrieval-failed" if retrieved_count == 0
                else "partial-retrieval-failure" if skipped_count
                else "completed"
            )
            evidence_collector.emit(
                "blast_search_summary", status=search_status,
                hit_count=len(hits), retrieved_count=retrieved_count,
                skipped_count=skipped_count, error="",
            )
        return orthologs

    def __get_complete_sequence(self, entry, database_path):
        result = subprocess.run(
            [
                self.blastdbcmd_path,
                "-db", database_path,
                "-entry", entry,
                "-outfmt", "%s",
            ],
            capture_output=True,
            check=True,
            text=True,
        )
        return "".join(result.stdout.split())
