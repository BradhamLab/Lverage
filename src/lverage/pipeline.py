"""Core orchestration for motif inference."""

from contextlib import contextmanager
from enum import Enum
import logging
import time

from ._validation import is_finite_real, require_real
from .alignment import AlignmentTemplate, BiopythonGlobalAlignment
from .domain_scanner import DomainRecord
from .domain_scanner import DomainScannerTemplate
from .motif_database import MotifDBTemplate, MotifSearchRequest
from .orf_searcher import OrfSearcherTemplate
from .ortholog_searcher import OrthologSearcherTemplate
from .records import LverageRecord


LOGGER = logging.getLogger(__name__)
TIMED_STAGES = ("orf", "query_pfam", "blast", "ortholog_pfam", "alignment")


class LverageCode(Enum):
    """
    Outcome code for the most recent pipeline run.

    Attributes
    ----------
    NOT_SET : int
        Lverage has not been run or the current run has not completed
    SUCCESS : int
        At least one motif was found
    NO_ORF : int
        No open reading frame was found
    NO_VALID_DOMAIN : int
        No accepted domain was found in an open reading frame
    NO_ORTHOLOGS : int
        No ortholog was found
    NO_VALID_DBD : int
        No matching domain pair met the identity threshold
    NO_MOTIF : int
        Domain evidence was found but no motif was returned
    """

    NOT_SET = -1
    SUCCESS = 0
    NO_ORF = 1
    NO_VALID_DOMAIN = 2
    NO_ORTHOLOGS = 3
    NO_VALID_DBD = 4
    NO_MOTIF = 5
    STOPPED_AFTER_ALIGNMENT = 6


class Lverage:
    """
    Infer transcription factor binding motifs using injected components.

    Parameters
    ----------
    motif_database_list : list
        Concrete motif databases to search
    orf_searcher : OrfSearcherTemplate
        Component that produces protein open reading frames
    domain_scanner : DomainScannerTemplate
        Component that detects protein domains
    ortholog_searcher : OrthologSearcherTemplate
        Component that finds complete orthologous proteins
    valid_pfam_list : list, optional
        Accepted PFAM accessions; an empty list accepts every detected domain
    dbd_identity_thresh : float, optional
        Minimum domain identity ratio; a finite real number from zero to one
        inclusive. ``bool``, NaN and wrong types raise ``ValueError``.
    alignment_component : AlignmentTemplate, optional
        Component that calculates ordered query-to-ortholog domain identities

    Attributes
    ----------
    lverage_code : LverageCode
        Biological outcome code for the most recent run
    run_status : {"ok", "partial", "failed"}
        ``"ok"`` when nothing was skipped. When at least one item (a sequence
        fragment, ORF, BLAST hit or species search, ortholog domain scan or
        domain pair) failed and was skipped, ``"partial"`` if the run still
        produced a usable result (at least one domain pair at or above
        ``dbd_identity_thresh``), otherwise ``"failed"``, because a skipped
        item may explain the missing result.
    stage_failures : list of dict
        Items skipped in the most recent run. Each has ``stage_name``,
        ``item``, ``error``, ``exception_type`` (when known) and the
        identifying context that was available.
    stage_durations : dict
        Wall-clock seconds per stage (``orf``, ``query_pfam``, ``blast``,
        ``ortholog_pfam``, ``alignment``) summed over that stage's component
        calls in the most recent run; ``None`` for a stage not reached.
    """

    lverage_code_info = {
        LverageCode.NOT_SET: "Lverage has not been run yet",
        LverageCode.SUCCESS: "Motif searching was successful",
        LverageCode.NO_ORF: "No Open Reading Frame was found in the transcription factor sequence",
        LverageCode.NO_VALID_DOMAIN: "No valid domain was found in the Open Reading Frame",
        LverageCode.NO_ORTHOLOGS: "No orthologs were found",
        LverageCode.NO_VALID_DBD: "No valid DNA-binding domain was found in the orthologs",
        LverageCode.NO_MOTIF: "No motif was found in the orthologs",
        LverageCode.STOPPED_AFTER_ALIGNMENT: "Intentionally stopped after alignment",
    }

    def __init__(self,
                 motif_database_list,
                 orf_searcher,
                 domain_scanner,
                 ortholog_searcher,
                 valid_pfam_list=None,
                 dbd_identity_thresh=0.7,
                 alignment_component=None):
        if valid_pfam_list is None:
            valid_pfam_list = []

        self.motif_database_list = motif_database_list.copy() if isinstance(motif_database_list, list) else motif_database_list
        self.orf_searcher = orf_searcher
        self.domain_scanner = domain_scanner
        self.ortholog_searcher = ortholog_searcher
        self.alignment_component = (
            BiopythonGlobalAlignment()
            if alignment_component is None
            else alignment_component
        )
        self.valid_pfam_list = valid_pfam_list.copy() if isinstance(valid_pfam_list, list) else valid_pfam_list
        self.dbd_identity_thresh = dbd_identity_thresh
        self.lverage_code = LverageCode.NOT_SET
        self.run_status = "ok"
        self.stage_failures = []
        self.stage_durations = dict.fromkeys(TIMED_STAGES)

        self.validate_arguments()

    def validate_arguments(self) -> None:
        """Validate configuration supplied to the constructor."""

        if not isinstance(self.motif_database_list, list):
            raise TypeError("motif_database_list must be a list")
        if not self.motif_database_list:
            raise ValueError("motif_database_list must contain at least one motif database")
        if any(not isinstance(database, MotifDBTemplate) for database in self.motif_database_list):
            raise TypeError("motif_database_list must contain only MotifDBTemplate instances")

        if not isinstance(self.orf_searcher, OrfSearcherTemplate):
            raise TypeError("orf_searcher must be an OrfSearcherTemplate instance")
        if not isinstance(self.domain_scanner, DomainScannerTemplate):
            raise TypeError("domain_scanner must be a DomainScannerTemplate instance")
        if not isinstance(self.ortholog_searcher, OrthologSearcherTemplate):
            raise TypeError("ortholog_searcher must be an OrthologSearcherTemplate instance")
        if not isinstance(self.alignment_component, AlignmentTemplate):
            raise TypeError("alignment_component must be an AlignmentTemplate instance")

        if not isinstance(self.valid_pfam_list, list):
            raise TypeError("valid_pfam_list must be a list")
        if any(not isinstance(accession, str) for accession in self.valid_pfam_list):
            raise TypeError("valid_pfam_list must contain only strings")

        # NaN would make every ``identity >= threshold`` comparison false,
        # silently rejecting every domain pair, so it is refused here.
        self.dbd_identity_thresh = require_real(
            self.dbd_identity_thresh, "dbd_identity_thresh", minimum=0, maximum=1,
        )

    @contextmanager
    def _timed(self, stage):
        """Add the wall-clock time of the enclosed block to ``stage``."""
        started = time.perf_counter()
        try:
            yield
        finally:
            elapsed = time.perf_counter() - started
            self.stage_durations[stage] = (self.stage_durations[stage] or 0.0) + elapsed

    def _record_stage_failure(self, evidence_collector, stage_name, item, error, **context):
        """Record one skipped item and let the run continue with the next one."""
        message = str(error) or type(error).__name__
        LOGGER.warning("Skipping one %s item after a failure; continuing: %s",
                       stage_name, message)
        failure = {"stage_name": stage_name, "item": item, "error": message,
                   "exception_type": type(error).__name__, **context}
        self.stage_failures.append(failure)
        if evidence_collector is not None:
            evidence_collector.set_stage(stage_name)
            evidence_collector.emit("stage_failure", status="failed", **failure)

    def _finish(self, evidence_collector, status, detail, *, usable=False):
        """Set ``run_status`` and report the gene outcome.

        ``status``/``detail`` describe the outcome when nothing was skipped;
        ``status=None`` emits no outcome event in that case (a success).
        """
        skipped = len(self.stage_failures)
        if skipped:
            detail = detail or status or "completed"
            self.run_status = "partial" if usable else "failed"
            if self.run_status == "partial":
                status, detail = "partial", f"{detail}; {skipped} item(s) skipped after failures"
            else:
                status = "failed"
                detail = f"{detail}; {skipped} item(s) skipped after failures may explain it"
        else:
            self.run_status = "ok"
        if evidence_collector is not None and status is not None:
            evidence_collector.emit("gene_outcome", status=status, detail=detail, error="")

    def _select_query_orf(self, tf_sequences):
        return self._select_orf_from_candidates(self._get_sorted_orfs(tf_sequences))

    def _get_sorted_orfs(self, tf_sequences, evidence_collector=None):
        orf_list = []
        seen_orfs = set()
        errors = []
        for fragment_index, sequence in enumerate(tf_sequences, start=1):
            try:
                with self._timed("orf"):
                    sequence_orfs = list(self.orf_searcher.get_orfs(sequence))
            except Exception as error:
                errors.append(error)
                self._record_stage_failure(
                    evidence_collector, "orf", "sequence-fragment", error,
                    fragment_index=fragment_index,
                )
                continue
            for orf in sequence_orfs:
                if orf in seen_orfs:
                    continue
                seen_orfs.add(orf)
                orf_list.append(orf)
                if evidence_collector is not None:
                    evidence_collector.emit(
                        "orf_candidate", orf_sequence=orf,
                        orf_index=len(orf_list), status="candidate", error="",
                    )

        if errors and len(errors) == len(tf_sequences):
            # Every fragment failed: nothing usable, so the gene fails.
            raise errors[0]
        orf_list.sort(key=len, reverse=True)
        return orf_list

    def _select_orf_from_candidates(self, orf_list, evidence_collector=None):
        for orf_index, orf in enumerate(orf_list, start=1):
            if evidence_collector is not None:
                evidence_collector.emit(
                    "stage_attempt", stage_name="query_pfam", orf_sequence=orf,
                )
            try:
                with self._timed("query_pfam"):
                    domains = list(self.domain_scanner.get_domains(orf))
            except Exception as error:
                self._record_stage_failure(
                    evidence_collector, "query_pfam", "orf", error,
                    orf_sequence=orf, orf_index=orf_index,
                )
                continue
            detected_domains = list(domains)
            if self.valid_pfam_list:
                domains = [
                    domain for domain in domains
                    if any(
                        ("." in valid_pfam and domain.accession == valid_pfam)
                        or ("." not in valid_pfam and domain.accession.split(".", 1)[0] == valid_pfam)
                        for valid_pfam in self.valid_pfam_list
                    )
                ]
            if evidence_collector is not None:
                for domain in detected_domains:
                    accepted = domain in domains
                    evidence_collector.emit(
                        "query_domain", orf_sequence=orf, orf_index=orf_index,
                        domain=domain, status="accepted" if accepted else "not-selected",
                        error="",
                    )
            if domains:
                if evidence_collector is not None:
                    evidence_collector.emit(
                        "orf_selection", orf_sequence=orf, orf_index=orf_index,
                        status="selected", error="",
                    )
                return orf, domains
            if evidence_collector is not None:
                evidence_collector.emit(
                    "orf_selection", orf_sequence=orf, orf_index=orf_index,
                        status="biological-no-hit", detail="no accepted query domain",
                )
        return None, []

    @staticmethod
    def _calculate_domain_identity(query_sequence : str,
                                   query_domain : DomainRecord,
                                   ortholog_sequence : str,
                                   ortholog_domain : DomainRecord) -> float:
        """
        Calculate exact identity across a global domain alignment.

        Parameters
        ----------
        query_sequence : str
            Complete query protein sequence
        query_domain : DomainRecord
            Zero-based, half-open query domain bounds
        ortholog_sequence : str
            Complete ortholog protein sequence
        ortholog_domain : DomainRecord
            Zero-based, half-open ortholog domain bounds

        Returns
        -------
        float
            Exact-match ratio over every alignment column, including gaps

        Raises
        ------
        ValueError
            A domain has invalid bounds or produces an empty slice
        """

        query_slice = Lverage._get_domain_slice(query_sequence, query_domain)
        ortholog_slice = Lverage._get_domain_slice(ortholog_sequence, ortholog_domain)
        return BiopythonGlobalAlignment().calc_identities(query_slice, [ortholog_slice])[0]

    @staticmethod
    def _get_domain_slice(sequence, domain):
        try:
            start = domain.start
            end = domain.end
        except AttributeError as error:
            raise ValueError("domain records must provide start and end bounds") from error

        if not isinstance(sequence, str):
            raise ValueError(f"domain sequences must be strings, got {type(sequence).__name__}")
        if isinstance(start, bool) or isinstance(end, bool):
            raise ValueError(f"domain bounds must be integers, got start={start!r}, end={end!r}")
        if not isinstance(start, int) or not isinstance(end, int):
            raise ValueError(f"domain bounds must be integers, got start={start!r}, end={end!r}")
        if start < 0 or end > len(sequence) or start >= end:
            raise ValueError(
                "domain bounds must define a nonempty slice within the sequence, "
                f"got start={start!r}, end={end!r} for length {len(sequence)}"
            )
        return sequence[start:end]

    def run(self, tf_sequence : str | list[str], *, evidence_collector=None,
            stop_after=None) -> list[LverageRecord]:
        """
        Run motif inference for one transcription factor.

        Parameters
        ----------
        tf_sequence : str or list of str
            One sequence or multiple sequence fragments for one factor
        evidence_collector : object, optional
            Evidence collector, defaulting to ``None``. When provided,
            pipeline evidence is reported incrementally as stages complete.
        stop_after : {None, 'alignment'}, optional
            ``None`` (the default) runs the full pipeline, including motif
            lookup. ``'alignment'`` intentionally stops after domain
            alignment and before motif lookup.

        Returns
        -------
        list
            Motif result records. Returns an empty list when no motif records
            are found, including when stopped after alignment.

        Raises
        ------
        TypeError
            The input is not a string or a list containing only strings
        ValueError
            The input is empty, contains an empty sequence, or ``stop_after``
            is neither ``None`` nor ``'alignment'``
        Exception
            An exception from a component when nothing usable is left (every
            sequence fragment's ORF search failed, or the ortholog search
            itself failed), any motif-database exception, or an evidence
            collector exception; these propagate to the caller

        Notes
        -----
        Failures up to alignment are per item and do not end the run: a
        failed ORF search on one fragment, a failed query-domain scan on one
        candidate ORF, a skipped BLAST hit or species search (reported by the
        ortholog searcher's ``last_failures``), a failed ortholog-domain scan,
        and a failed or invalid alignment for a domain pair are each recorded
        in ``stage_failures`` and the next item is tried. ``lverage_code``
        reports the biological outcome of the remaining work and
        ``run_status`` says whether anything was skipped.
        """

        self.lverage_code = LverageCode.NOT_SET
        self.run_status = "ok"
        self.stage_failures = []
        self.stage_durations = dict.fromkeys(TIMED_STAGES)
        if stop_after not in (None, "alignment"):
            raise ValueError("stop_after must be None or 'alignment'")
        tf_sequences = self._validate_run_input(tf_sequence)

        if evidence_collector is not None:
            evidence_collector.set_stage("orf")
        orf_list = self._get_sorted_orfs(tf_sequences, evidence_collector)
        if not orf_list:
            self.lverage_code = LverageCode.NO_ORF
            self._finish(evidence_collector, "biological-no-hit", "no ORF")
            return []

        if evidence_collector is not None:
            evidence_collector.set_stage("query_pfam")
        query_orf, query_domains = self._select_orf_from_candidates(orf_list, evidence_collector)
        if query_orf is None:
            self.lverage_code = LverageCode.NO_VALID_DOMAIN
            self._finish(evidence_collector, "biological-no-hit", "no accepted query domain")
            return []

        if evidence_collector is not None:
            evidence_collector.set_stage("blast")
            if hasattr(evidence_collector, "set_context"):
                evidence_collector.set_context(orf_sequence=query_orf)
        supports_evidence = getattr(
            self.ortholog_searcher, "supports_evidence_collector", False
        )
        if evidence_collector is not None:
            evidence_collector.emit(
                "stage_attempt", stage_name="blast", orf_sequence=query_orf,
            )
        events_before = len(getattr(evidence_collector, "events", None) or [])
        with self._timed("blast"):
            if evidence_collector is not None and supports_evidence:
                orthologs = self.ortholog_searcher.get_orthologs(
                    query_orf, evidence_collector=evidence_collector
                )
            else:
                orthologs = self.ortholog_searcher.get_orthologs(query_orf)
        # Skipped hits and species searches were already reported as evidence
        # by the searcher; record them so they count towards run_status.
        searcher_failures = getattr(self.ortholog_searcher, "last_failures", None)
        if isinstance(searcher_failures, list):
            self.stage_failures.extend(dict(failure) for failure in searcher_failures)
        elif evidence_collector is not None:
            # Searchers without last_failures report skipped hits as evidence.
            for event in (getattr(evidence_collector, "events", None) or [])[events_before:]:
                if event.get("event") == "ortholog_retrieval" and event.get("status") == "skipped":
                    self.stage_failures.append({
                        "stage_name": "blast", "item": "hit-retrieval",
                        "hit_id": event.get("hit_id"), "accession": event.get("accession"),
                        "error": event.get("error", ""),
                    })
        if evidence_collector is not None and not supports_evidence:
            for ortholog_index, ortholog in enumerate(orthologs, start=1):
                evidence_collector.emit(
                    "ortholog", orf_sequence=query_orf, ortholog=ortholog,
                    ortholog_index=ortholog_index, status="retained", error="",
                )
        if not orthologs:
            self.lverage_code = LverageCode.NO_ORTHOLOGS
            retrieval_failed = evidence_collector is not None and any(
                event.get("event") == "blast_search_summary"
                and event.get("status") == "retrieval-failed"
                for event in getattr(evidence_collector, "events", [])
            )
            if retrieval_failed:
                self.run_status = "failed"
                evidence_collector.emit(
                    "gene_outcome", status="failed",
                    detail="all BLAST hits failed sequence retrieval",
                )
            else:
                self._finish(evidence_collector, "biological-no-hit", "no retained ortholog")
            return []

        ortholog_domain_sets = []
        for ortholog in orthologs:
            if evidence_collector is not None:
                evidence_collector.set_stage("ortholog_pfam")
                evidence_collector.emit(
                    "stage_attempt", stage_name="ortholog_pfam",
                    orf_sequence=query_orf, ortholog=ortholog,
                )
            try:
                with self._timed("ortholog_pfam"):
                    ortholog_domains = list(self.domain_scanner.get_domains(ortholog.sequence))
            except Exception as error:
                # The hit stays in place (so indices line up) with no domains.
                ortholog_domain_sets.append([])
                self._record_stage_failure(
                    evidence_collector, "ortholog_pfam", "blast-hit", error,
                    orf_sequence=query_orf, ortholog=ortholog,
                )
                continue
            ortholog_domain_sets.append(ortholog_domains)
            if evidence_collector is not None:
                evidence_collector.emit(
                    "stage_result", stage_name="ortholog_pfam",
                    orf_sequence=query_orf, ortholog=ortholog,
                    status="domains-found" if ortholog_domains else "no-domains",
                    domain_count=len(ortholog_domains), error="",
                )
                for domain_index, domain in enumerate(ortholog_domains, start=1):
                    evidence_collector.emit(
                        "ortholog_domain", orf_sequence=query_orf, ortholog=ortholog,
                        domain=domain, domain_index=domain_index,
                        status="retained", error="",
                    )

        if evidence_collector is not None:
            evidence_collector.set_stage("alignment")
        identities_by_query_domain = []
        for query_domain in query_domains:
            matching_positions = []
            ortholog_dbds = []

            def pair_failure(ortholog_index, domain_index, error):
                self._record_stage_failure(
                    evidence_collector, "alignment", "domain-pair", error,
                    orf_sequence=query_orf, ortholog=orthologs[ortholog_index],
                    query_domain=query_domain,
                    ortholog_domain=ortholog_domain_sets[ortholog_index][domain_index],
                )

            pending_pairs = []
            for ortholog_index, (ortholog, ortholog_domains) in enumerate(
                zip(orthologs, ortholog_domain_sets)
            ):
                for domain_index, ortholog_domain in enumerate(ortholog_domains):
                    if self._base_accession(query_domain.accession) != self._base_accession(ortholog_domain.accession):
                        continue
                    if evidence_collector is not None:
                        evidence_collector.set_stage("alignment")
                        evidence_collector.emit(
                            "stage_attempt", stage_name="alignment",
                            orf_sequence=query_orf, ortholog=ortholog,
                            query_domain=query_domain,
                            ortholog_domain=ortholog_domain,
                        )
                    pending_pairs.append((ortholog_index, domain_index))
                    try:
                        dbd = self._get_domain_slice(ortholog.sequence, ortholog_domain)
                    except ValueError as error:
                        pair_failure(ortholog_index, domain_index, error)
                        continue
                    matching_positions.append((ortholog_index, domain_index))
                    ortholog_dbds.append(dbd)

            identity_matrix = [
                [None] * len(ortholog_domains)
                for ortholog_domains in ortholog_domain_sets
            ]
            if matching_positions:
                try:
                    query_dbd = self._get_domain_slice(query_orf, query_domain)
                    with self._timed("alignment"):
                        returned_identities = self.alignment_component.calc_identities(
                            query_dbd,
                            ortholog_dbds,
                        )
                    try:
                        domain_identities = list(returned_identities)
                    except TypeError as error:
                        raise ValueError(
                            "alignment component must return an ordered sequence of ratios, "
                            f"got {type(returned_identities).__name__}"
                        ) from error
                    if len(domain_identities) != len(matching_positions):
                        raise ValueError(
                            "alignment component must return one ratio per ortholog domain, "
                            f"got {len(domain_identities)} for {len(matching_positions)}"
                        )
                except Exception as error:
                    # The whole batch for this query domain failed: every
                    # pair in it is skipped; other query domains continue.
                    for ortholog_index, domain_index in matching_positions:
                        pair_failure(ortholog_index, domain_index, error)
                else:
                    for (ortholog_index, domain_index), identity in zip(
                        matching_positions,
                        domain_identities,
                    ):
                        if not is_finite_real(identity, minimum=0, maximum=1):
                            pair_failure(ortholog_index, domain_index, ValueError(
                                "alignment identities must be finite ratios between "
                                f"zero and one, got {identity!r}"
                            ))
                            continue
                        identity_matrix[ortholog_index][domain_index] = float(identity)
            identities_by_query_domain.append(identity_matrix)

            if evidence_collector is not None:
                evidence_collector.set_stage("alignment")
                for ortholog_index, domain_index in matching_positions:
                    ortholog = orthologs[ortholog_index]
                    ortholog_domain = ortholog_domain_sets[ortholog_index][domain_index]
                    domain_identity = identity_matrix[ortholog_index][domain_index]
                    if domain_identity is None:
                        continue
                    evidence_collector.emit(
                        "domain_comparison", orf_sequence=query_orf, ortholog=ortholog,
                        query_domain=query_domain, ortholog_domain=ortholog_domain,
                        domain_identity=domain_identity,
                        threshold=self.dbd_identity_thresh,
                        status=("accepted" if domain_identity >= self.dbd_identity_thresh
                                else "below-threshold"),
                        error="",
                    )

        records = []
        has_valid_domain_pair = False
        for ortholog_index, ortholog in enumerate(orthologs):
            ortholog_domains = ortholog_domain_sets[ortholog_index]
            for query_index, query_domain in enumerate(query_domains):
                for domain_index, ortholog_domain in enumerate(ortholog_domains):
                    if self._base_accession(query_domain.accession) != self._base_accession(ortholog_domain.accession):
                        continue
                    domain_identity = identities_by_query_domain[query_index][ortholog_index][domain_index]
                    if domain_identity is None or domain_identity < self.dbd_identity_thresh:
                        continue

                    has_valid_domain_pair = True
                    request = MotifSearchRequest(
                        query_sequence=query_orf,
                        query_domain=query_domain,
                        ortholog_sequence=ortholog.sequence,
                        ortholog_domain=ortholog_domain,
                        ortholog_species_tax_id=ortholog.species_tax_id,
                    )
                    if stop_after == "alignment":
                        continue
                    for motif_database in self.motif_database_list:
                        if evidence_collector is not None:
                            evidence_collector.set_stage("motif")
                            evidence_collector.emit(
                                "stage_attempt", stage_name="motif",
                                orf_sequence=query_orf, ortholog=ortholog,
                                query_domain=query_domain,
                                ortholog_domain=ortholog_domain,
                                motif_database_name=motif_database.name,
                            )
                        if not motif_database.check_species_validity(ortholog.species_tax_id):
                            LOGGER.info(
                                "Skipping %s for unavailable species %s",
                                motif_database.name,
                                ortholog.species_tax_id,
                            )
                            if evidence_collector is not None:
                                evidence_collector.emit(
                                    "stage_result", stage_name="motif",
                                    orf_sequence=query_orf, ortholog=ortholog,
                                    query_domain=query_domain,
                                    ortholog_domain=ortholog_domain,
                                    motif_database_name=motif_database.name,
                                    status="species-unavailable", motif_count=0,
                                    error="",
                                )
                            continue
                        motif_count = 0
                        for motif_record in motif_database.search(request):
                            motif_count += 1
                            records.append(LverageRecord(
                                query_domain=query_domain,
                                ortholog=ortholog,
                                ortholog_domain=ortholog_domain,
                                domain_identity=domain_identity,
                                motif_database_name=motif_database.name,
                                motif_record=motif_record,
                            ))
                            if evidence_collector is not None:
                                evidence_collector.emit(
                                    "motif", orf_sequence=query_orf, ortholog=ortholog,
                                    query_domain=query_domain, ortholog_domain=ortholog_domain,
                                    domain_identity=domain_identity,
                                    threshold=self.dbd_identity_thresh,
                                    motif_database_name=motif_database.name,
                                    motif_record=motif_record, status="retained", error="",
                                )
                        if evidence_collector is not None:
                            evidence_collector.emit(
                                "stage_result", stage_name="motif",
                                orf_sequence=query_orf, ortholog=ortholog,
                                query_domain=query_domain,
                                ortholog_domain=ortholog_domain,
                                motif_database_name=motif_database.name,
                                status="motifs-found" if motif_count else "no-hits",
                                motif_count=motif_count, error="",
                            )

        if stop_after == "alignment":
            self.lverage_code = LverageCode.STOPPED_AFTER_ALIGNMENT
            if evidence_collector is not None:
                evidence_collector.set_stage("alignment")
            self._finish(evidence_collector, "intentional-stop", "",
                         usable=has_valid_domain_pair)
            return []

        if records:
            self.lverage_code = LverageCode.SUCCESS
        elif has_valid_domain_pair:
            self.lverage_code = LverageCode.NO_MOTIF
        else:
            self.lverage_code = LverageCode.NO_VALID_DBD
        self._finish(
            evidence_collector,
            None if self.lverage_code is LverageCode.SUCCESS else "biological-no-hit",
            self.lverage_code.name,
            usable=has_valid_domain_pair,
        )
        return records

    @staticmethod
    def _base_accession(accession):
        if not isinstance(accession, str) or not accession:
            raise ValueError("domain accessions must be nonempty strings")
        return accession.split(".", 1)[0]

    @staticmethod
    def _validate_run_input(tf_sequence):
        if isinstance(tf_sequence, str):
            if not tf_sequence.strip():
                raise ValueError("tf_sequence must be nonempty")
            return [tf_sequence]
        if not isinstance(tf_sequence, list):
            raise TypeError("tf_sequence must be a string or list of strings")
        if not tf_sequence:
            raise ValueError("tf_sequence must contain at least one sequence")
        if any(not isinstance(sequence, str) for sequence in tf_sequence):
            raise TypeError("tf_sequence must contain only strings")
        if any(not sequence.strip() for sequence in tf_sequence):
            raise ValueError("tf_sequence must contain only nonempty strings")
        return list(tf_sequence)
