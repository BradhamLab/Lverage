Pipeline
========

``Lverage`` uses direct constructor injection for ORF searching, domain
scanning, ortholog searching, motif databases, and domain alignment.
Constructors validate only local configuration and do not contact remote
services. See :doc:`alignment` for the identity contract, scoring options,
and how to inject a different alignment implementation.

Each run deduplicates ORFs, selects the first longest ORF with an accepted
domain, compares matching base PFAM accessions, and searches motif databases
for domain pairs meeting the identity threshold. Intermediate evidence is not
retained by default. Callers may pass an optional ``evidence_collector`` to
``Lverage.run()`` to receive completed stage events as they occur; this supports
incremental reporting but is not checkpoint or crash recovery. The instance
retains its copied configuration and latest :class:`lverage.pipeline.LverageCode`.

``stop_after="alignment"`` deliberately returns before motif-database searches
while preserving full-pipeline behavior when the option is omitted.

For each query-domain occurrence, the pipeline gathers matching ortholog
domains in ortholog/domain order and calls the alignment component once. It
keeps score-to-domain associations by position, including duplicate domain
sequences, and emits accepted results in the existing ortholog/query-domain/
ortholog-domain order.

Valid biological no-hit outcomes return an empty list and set a deterministic
code. Up to alignment, a failure affecting one item (a sequence fragment's ORF
search, one ORF's query-domain scan, one BLAST hit or species search reported
by the searcher's ``last_failures``, one ortholog-domain scan, or one domain
pair's alignment, identity or bounds) is recorded in ``stage_failures`` and
emitted as a ``stage_failure`` evidence event, and the run continues with the
next item. ``run_status`` is ``"ok"`` when nothing was skipped, ``"partial"``
when items were skipped but at least one domain pair met the threshold, and
``"failed"`` otherwise. Every sequence fragment failing, the ortholog search
itself failing, and motif-database failures remain exceptions.
``stage_durations`` holds per-stage wall-clock seconds for the latest run.

``dbd_identity_thresh`` must be a finite real number from 0 to 1; any other
value, including a ``bool`` or NaN, raises ``ValueError`` naming the parameter
and the value.

.. autoclass:: lverage.pipeline.LverageCode
   :members:

.. autoclass:: lverage.pipeline.Lverage
   :members:
   :show-inheritance:
