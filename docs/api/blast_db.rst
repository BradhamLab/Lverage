Per-species BLAST database cache
================================

``lverage.blast_db`` downloads, builds and caches one BLAST protein database
per NCBI taxonomy ID. The CLI uses it whenever ``--blast-db`` is not given,
and ``lverage build-blast-db`` uses it to fill the cache in advance. See the
user guide's "Local BLAST databases" section for the cache location, layout,
disk space and offline use.

For each taxonomy ID, :func:`lverage.blast_db.build_species_database` runs
``datasets download genome taxon <taxid> --reference --include protein``,
extracts the single RefSeq (``GCF_``) reference ``protein.faa``, builds it
with ``makeblastdb -dbtype prot -parse_seqids``, checks retrieval with
``blastdbcmd -entry``, reads the residue count with ``blastdbcmd -info`` and
writes ``manifest.json``. The build runs in a temporary directory inside the
cache under a per-taxonomy-ID lock and is renamed into place when complete.
An entry whose manifest is missing, unreadable, of another manifest version
or for another tax ID, or whose index files are missing, is treated as absent
and rebuilt; valid entries never expire unless ``refresh=True``.
:func:`lverage.blast_db.pending_tax_ids` lists the tax IDs a call would build,
which the CLI uses to print a one-line notice before any download starts.

Invalid arguments (a tax ID that is not a positive integer, an empty cache
directory, a non-boolean ``refresh`` or an empty executable name) raise
``ValueError`` naming the parameter and the value, before anything is written.
Failures of the external tools raise a :class:`~lverage.blast_db.BlastDatabaseError`
subclass; :func:`~lverage.blast_db.ensure_species_databases` collects them per
tax ID instead of stopping at the first one.

The databases are searched with
:class:`lverage.blast.LocalBlastSearcher` by passing
``species_databases={tax_id: database.prefix, ...}``.

.. autofunction:: lverage.blast_db.resolve_cache_dir

.. autofunction:: lverage.blast_db.default_cache_dir

.. autofunction:: lverage.blast_db.species_database_dir

.. autofunction:: lverage.blast_db.build_species_database

.. autofunction:: lverage.blast_db.ensure_species_databases

.. autofunction:: lverage.blast_db.pending_tax_ids

.. autofunction:: lverage.blast_db.find_cached_database

.. autofunction:: lverage.blast_db.read_manifest

.. autofunction:: lverage.blast_db.write_manifest

.. autoclass:: lverage.blast_db.SpeciesDatabase

.. autoexception:: lverage.blast_db.BlastDatabaseError

.. autoexception:: lverage.blast_db.ToolNotFoundError

.. autoexception:: lverage.blast_db.DownloadError

.. autoexception:: lverage.blast_db.NoReferenceGenomeError

.. autoexception:: lverage.blast_db.NoProteinAnnotationError

.. autoexception:: lverage.blast_db.BuildError
