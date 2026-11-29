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
so every species in the species map can contribute orthologs. Each blastp run
uses ``-max_target_seqs`` set to ``max_target_seqs``: by default the larger of
``top_n`` times the number of species and 500 for a combined database, or the
larger of ``top_n`` and 500 for each per-species run; an explicit value applies
to every run. Excluded and
unresolved hits are dropped first and do not use up a species' quota. The
remaining hits of each species are ranked by E-value, then bit score (higher
first), then accession, and cut to ``top_n``; kept hits are returned in that
same order across species, so ties resolve the same way on every run. Invalid
``top_n`` or ``max_target_seqs`` values (zero, negative, non-integer, NaN,
infinite, or boolean) raise ``ValueError``. The ``blast_search`` evidence event
is emitted after the per-species cut: ``retained_hit_count`` counts the kept
hits, ``top_n_per_species`` records the limit, and ``database_mode`` is
``"combined"`` or ``"per-species"``.

``LocalBlastSearcher`` searches either one combined database
(``database_path``) or one database per species (``species_databases``, tax ID
mapped to database prefix; see :doc:`blast_db`); exactly one must be given. In
per-species mode blastp runs once per database with ``-dbsize`` set to the
total residue count of all the species databases, so E-values and
``evalue_threshold`` mean what they would against a combined database. Each
hit's species is the species of the database it came from, and its complete
sequence is retrieved from that database. An invalid ``species_databases``
(not a nonempty mapping, a non-positive-integer key, an empty prefix, a tax ID
missing from or repeated in ``species_map``) raises ``ValueError`` naming the
parameter and the value.

Per-species databases make the per-species ``top_n`` cut exact: each species
is searched on its own, so BLAST's ``-max_target_seqs`` limit applies within
that species only and a species whose hits are all weaker than another
species' hits still reaches the cut. With a single combined database
(``database_path``) the earlier limitation remains: BLAST applies
``-max_target_seqs`` across all species before Lverage sees the result, so a
species whose hits all rank below that depth is cut off before the
per-species filter runs. Raising ``max_target_seqs`` reduces this.

``evalue_threshold`` must be a finite real number greater than zero; NaN,
infinity, ``bool`` and other wrong types raise ``ValueError`` naming the
parameter and value, as do invalid ``species_map`` tax IDs. A hit whose
E-value is NaN, infinite or negative in any HSP, or whose identity or query
coverage is not a finite ratio from 0 to 1, is skipped as malformed.

One failing item does not end a search: a hit that cannot be retrieved or
whose record cannot be built is skipped, and in per-species mode a species
whose blastp run fails is skipped (a ``stage_failure`` evidence event) while
the other species are searched. Each skipped item is listed in
``last_failures``. The search raises only if every species fails or the
combined-database search fails.

``LocalBlastSearcher`` validates each database prefix with ``blastdbcmd -info``
and retrieves complete subject proteins from the database each hit came from.
A missing ``blastp`` or ``blastdbcmd`` raises ``FileNotFoundError`` and a
failing ``blastdbcmd -info`` or ``blastp`` run raises
``subprocess.CalledProcessError``; neither is retried.

.. autoclass:: lverage.blast.LocalBlastSearcher
   :members:
   :show-inheritance:
