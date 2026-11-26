BLAST searchers
===============

BLAST+ is an external prerequisite and is not installed as a Python package.
Configure the executable and database locations for the environment where
Lverage is run.

Local databases must be built with ``makeblastdb -parse_seqids`` because
specific complete-sequence retrieval through ``blastdbcmd`` requires a parsed
sequence-ID index. Rebuild databases that lack this index before using them
with ``LocalBlastSearcher``.

``LocalBlastSearcher`` returns :class:`lverage.ortholog_searcher.OrthologRecord`
objects.
Identity and query coverage are ratios from zero to one. Individual malformed,
excluded, unresolved, or unretrievable hits are skipped and logged; executable,
database, subprocess, timeout, and whole-result parsing failures are raised to
the caller.

The existing ``get_orthologs(sequence)`` call remains unchanged. The shared
pipeline may additionally pass an evidence collector; in that mode each
retrieved ortholog and each failed/skipped sequence-retrieval attempt is
reported as it completes. This lets the CLI retain earlier hits if a later
retrieval fails and distinguishes a BLAST result with no alignments, alignments
filtered from retrieval, and retained hits whose sequences could not be
retrieved. The optional reporting mode does not rerun BLAST.

``top_n`` caps the hits retained for each species, not the combined result,
so every species in the species map can contribute orthologs. BLAST is run
once with ``-max_target_seqs`` set to ``max_target_seqs`` (by default the
larger of ``top_n`` times the number of species and 500). Excluded and
unresolved hits are dropped first and do not use up a species' quota. The
remaining hits of each species are ranked by E-value, then bit score (higher
first), then accession, and cut to ``top_n``; kept hits are returned in that
same order across species, so ties resolve the same way on every run. Invalid
``top_n`` or ``max_target_seqs`` values (zero, negative, non-integer, NaN,
infinite, or boolean) raise ``ValueError``. The ``blast_search`` evidence event
is emitted after the per-species cut: ``retained_hit_count`` counts the kept
hits, and ``top_n_per_species`` records the limit.

With a single combined database, BLAST's own ``-max_target_seqs`` limit is
applied across all species before Lverage sees the result, so a species whose
hits all rank below that depth is cut off before the per-species filter runs.
Raising ``max_target_seqs`` reduces this; only per-species databases (one
search per species) make the per-species limit exact.

``LocalBlastSearcher`` validates a database prefix with ``blastdbcmd -info``
and retrieves complete subject proteins from that database.

.. autoclass:: lverage.blast.LocalBlastSearcher
   :members:
   :show-inheritance:
