Gene and transcription-factor FASTA inputs
===========================================

Use nucleotide FASTA input to provide the gene or transcription-factor (TF)
sequence from which Lverage infers a protein and its DNA-binding domain.
Prepare one FASTA file per gene/TF and name the file after the gene, for
example ``geneX.fa``. Keep records for different genes in separate files. The
V2 command-line interface derives the gene identifier from each filename
stem; for the Python API, the caller reads files and supplies any identifier.

V2 command-line interface
-------------------------

The V2 CLI uses the current modular pipeline and is distinct from the legacy
command-line workflow described at the end of this guide. It can be invoked as
an installed ``lverage`` command or, from a source checkout, as
``PYTHONPATH=src python -m lverage.cli``. ``--help`` only displays arguments;
it does not construct adapters, inspect external tools, or access a network.

Prerequisites are the Python package dependencies, local BLAST+ executables
(``blastp`` and ``blastdbcmd``), local protein BLAST databases for the ortholog
species, and a local PfamScan installation/database. Lverage can build the
BLAST databases itself (see `Local BLAST databases`_); that is the only step
that uses the network, and it needs ``makeblastdb`` and the NCBI ``datasets``
CLI as well. Local motif inference uses the JASPAR profile
inference calculations adapted into Lverage from
``amathelier/JASPAR-inference-tool`` and local JASPAR 2026 reference data; it
makes no online requests. Users do not need that source checkout, its Git
history, an upstream entry point, or a separate Python environment. A run
stopped after alignment does not require or inspect JASPAR data. Every local
BLAST database must support complete protein retrieval with ``blastdbcmd``.

Configure the external inference data directory and local
``JASPAR2026.sqlite`` using CLI options or the ``LVERAGE_JASPAR_DATA_DIR`` and
``LVERAGE_JASPAR_SQLITE_DB`` environment variables. The implementation records
upstream source revision ``ac4024148f1f140c7370d7b13a70556b4d13f7a3`` and
version ``2026.1.0`` as algorithm provenance; neither is a runtime checkout
requirement. Keep reference data, databases, and temporary files outside the
repository. Configure BLASTP through ``--blastp`` and HMMER through ``--hmmscan``
and ``--hmmalign`` (or their executable names on ``PATH``); those external
programs are invoked directly with argument lists. The Python inference
implementation imports Biopython and NumPy from the normal Lverage environment.
The configured data directory is a standalone data tree, not the upstream
source checkout. If reusing its downloaded reference files, stage the data
outside the checkout; Lverage does not read the upstream source tree at runtime.

The adapted routines correspond to the upstream sequence-level inference flow:
load the per-taxon Pfam/profile/UniProt and Cis-BP models; detect and align
query Pfam domains with HMMER; search the local taxon BLAST databases and apply
the upstream Rost identity curve; remove HMM alignment insertions; calculate
the upstream positional identity and BLOSUM62 features; and apply the Cis-BP
identity or similarity-regression ``HSim`` decision before returning associated
JASPAR profiles. The upstream source revision is provenance only. The external
data directory contains the precomputed models, domain mappings, and BLAST
databases generated for the JASPAR 2026 profile set; the separate SQLite file
supplies exact-version matrices and annotations.

Create a JSON species-name-to-NCBI-tax-ID map. Tax IDs must be positive
integers. With per-species databases (the default) each tax ID must appear
once, and its name is used as the species of every hit from that species'
database. With a combined database (``--blast-db``), species names must match
the bracketed names in BLAST descriptions (case-insensitive):

.. code-block:: json

   {
     "Homo sapiens": 9606,
     "Mus musculus": 10090
   }

Example using portable placeholder paths. Without ``--blast-db``, the
per-species BLAST databases are taken from the cache, and built first if
they are missing:

.. code-block:: console

      lverage --input-dir ./inputs \
         --species-map ./config/species-taxids.json \
         --pfam-db /path/to/local-data/pfam --output-dir /path/outside/repository/results \
         --jaspar-data-dir /path/to/local-data/jaspar-inference/files \
         --jaspar-sqlite-db /path/to/local-data/jaspar/JASPAR2026.sqlite \
         --blastp /path/to/blastp --hmmscan /path/to/hmmscan \
         --hmmalign /path/to/hmmalign

For a local pre-JASPAR run that stops after domain alignment, searching a
combined BLAST database you built yourself:

.. code-block:: console

      lverage --input-dir ./inputs --blast-db /path/to/local-data/blast/proteins \
         --species-map ./config/species-taxids.json \
         --pfam-db /path/to/local-data/pfam \
         --output-dir /path/outside/repository/alignment-results \
         --stop-after alignment

Required options are ``--input-dir``, ``--species-map``, ``--pfam-db``, and
one of ``--output-dir`` or ``--runs-dir`` (see `Naming and renaming runs`_).
``--blast-db PREFIX`` selects a single combined BLAST
database; without it Lverage uses one cached database per species (see
`Local BLAST databases`_). The output directory must be new. It
contains five files: ``results.csv`` contains the compact scientific
results (only rows where a motif was found), ``results_full.csv`` contains every
row with 19 columns,
``errors.csv`` contains execution diagnostics, ``orfs.fasta`` stores each
unique candidate protein sequence once, and ``metadata.json`` records run
settings and summaries. After those are published, the run also writes
``lverage_report.html``, an interactive overview that opens in any browser
(``--no-report`` skips it; a failure to write it only prints a warning).
Optional executable
overrides are ``--blastp`` (``blastp``),
``--blastdbcmd`` (``blastdbcmd``), ``--makeblastdb`` (``makeblastdb``),
``--datasets`` (``datasets``), and ``--pfamscan`` (``pfam_scan.pl``).
The adapted motif inference also accepts ``--hmmscan`` and ``--hmmalign``
overrides.
``--identity-threshold`` defaults to ``0.7``. Repeat ``--valid-pfam`` to
restrict accepted domains; if it is omitted, every detected Pfam domain is
accepted. The pipeline selects at most one query ORF per gene: candidates from
the input fragments are deduplicated and sorted longest-first, then the first
candidate with an accepted domain is selected for downstream analysis.
JASPAR options default to 10 hits and a maximum inference-tool BLAST E-value of
``1e-6``; this cutoff applies to the BLAST E-value reported by the local
inference tool. Equivalence between that field and the former REST service's
``evalue`` field has not been established, so equivalent cutoff behavior or
identical motif results must not be assumed. The adapter retains all exact
versioned matrix IDs returned by the inference before applying the species
filter, this cutoff, and the configured hit limit. Set data paths using
``--jaspar-data-dir`` and ``--jaspar-sqlite-db``, or the corresponding
``LVERAGE_JASPAR_DATA_DIR`` and ``LVERAGE_JASPAR_SQLITE_DB`` environment
variables. Configure ``blastp``, ``hmmscan`` and ``hmmalign`` through their
executable options. The data directory must contain the locally stored JASPAR
profile-inference files, Pfam HMMs and pressed indexes, Cis-BP models, and the
per-taxon JSON and BLAST-database files used by the adapted algorithm. The
SQLite database can be the local JASPAR 2026 database distributed with
pyJASPAR; it supplies exact-version PFMs, TF classes, and species taxonomy
IDs. Other component options retain their V2 defaults: ORF minimum length
75 nucleotides; BLAST E-value ``1e-6``, at most 20 hits per species, and the standard
description filters. By default, descriptions containing ``hypothetical``,
``unnamed``, ``uncharacterized``, ``unknown``, or ``partial`` are excluded
case-insensitively. An ``isoform`` label alone does not exclude a protein:
isoform-labelled proteins are retained unless another exclusion applies.

BLAST hits per species
~~~~~~~~~~~~~~~~~~~~~~

At most 20 BLAST hits are kept for each species in the species map, not across
all species together. Hits with an excluded description term, or from a
species outside the map, are discarded first; the rest are ranked within each
species by E-value, then bit score (higher first), then accession.

With per-species databases (the default) this limit is exact: each species is
searched on its own, so a species whose hits are all weaker than another
species' hits still contributes up to 20 of them. With a single combined
database (``--blast-db``), BLAST's own ``-max_target_seqs`` limit (the larger
of 20 x the number of species and 500) is applied across all species before
Lverage sees the result, so such a species can still be cut off.

Local BLAST databases
~~~~~~~~~~~~~~~~~~~~~

Lverage searches one of two BLAST database layouts:

* **Per-species databases (default).** One protein database per tax ID in the
  species map, built automatically from the species' NCBI RefSeq reference
  proteome and cached. Each species is searched separately; a hit's species
  and tax ID come from the database it was found in, not from its
  description, and its complete sequence is retrieved from that database.
* **A combined database** (``--blast-db PREFIX``), for example one built with
  ``scripts/make_blast_db.sh``. Hit species are read from the last bracketed
  field of each description. This is the previous behaviour and is unchanged.

The two are mutually exclusive: ``--blast-db`` cannot be combined with
``--blast-db-cache`` or ``--refresh-blast-db``.

**Building.** Before any gene runs, Lverage checks the cache for every tax ID
in the species map. If any database has to be built, it first prints one
line to stderr naming the species to download and the cache directory. For
each tax ID without a valid cached database it then runs
``datasets download genome taxon <taxid> --reference --include protein``,
builds the proteome with ``makeblastdb -dbtype prot -parse_seqids``, checks
that ``blastdbcmd -entry`` can retrieve a record, and writes a manifest. A
build fails with a clear message when NCBI has no RefSeq reference genome for
the tax ID (including when the reference is a GenBank-only assembly), when the
reference genome has no protein annotation, when the tax ID matches more than
one reference assembly (use a species-level tax ID), when ``datasets``,
``makeblastdb`` or ``blastdbcmd`` is missing from ``PATH``, when the download
fails, or when ``makeblastdb`` or the retrieval check fails.

**Cache location.** The cache directory is the first of:

#. ``--blast-db-cache DIR``;
#. the ``LVERAGE_CACHE_DIR`` environment variable;
#. ``$XDG_CACHE_HOME/lverage`` (when ``XDG_CACHE_HOME`` is an absolute path);
#. the platform cache directory: ``~/Library/Caches/lverage`` on macOS,
   ``~/.cache/lverage`` on Linux, and ``%LOCALAPPDATA%\lverage\Cache`` on
   Windows.

Lverage never falls back to the current directory, refuses a cache inside the
Lverage repository, and creates the directories it needs with user-only
permissions. Databases are stored in a versioned layout,
``<cache>/blast/v1/refseq-reference/<taxid>/``, holding ``manifest.json`` and
the ``proteins.*`` BLAST files. On a shared cluster, point
``LVERAGE_CACHE_DIR`` (or ``--blast-db-cache``) at project storage rather than
a small home directory so that every job uses the same databases.

**Disk space.** Each species needs roughly the size of its uncompressed
protein FASTA for the BLAST database (from a few megabytes for a bacterium to
tens of megabytes or more for a vertebrate), and about twice that temporarily
while it is built. The downloaded archive and FASTA are deleted after the
build; the manifest keeps the FASTA's SHA-256. Check usage with
``du -sh <cache>/blast``.

**Reproducibility and safety.** Builds run in a temporary directory inside
the cache and are renamed into place only once complete, so a crash never
leaves a half-built database that looks valid. A lock file per tax ID makes
parallel jobs wait for one another instead of building the same database
twice. An entry is treated as absent and rebuilt when its manifest is
missing, unreadable, of an older manifest version or for another tax ID, or
when its BLAST index files are missing. Valid entries never expire (there is
no age limit), so later runs use exactly the same proteome;
pass ``--refresh-blast-db`` to rebuild them (for example after a new RefSeq
annotation release). Avoid refreshing while other jobs are searching the same
cache. The manifest records the tax ID, the species name found in the FASTA
headers, the assembly accession, the protein count, total residues, the
FASTA's SHA-256, the build time, and the ``datasets`` and ``makeblastdb``
versions. ``metadata.json`` copies each species database's manifest under
``references.blast_databases.species_databases``.

**Offline compute nodes.** Building needs network access, so it always
happens before any gene runs. If a needed database is missing and cannot be
built (no network, or no ``datasets``), the run stops at preflight with exit
status 2, creates no output directory, names the missing tax IDs with the
reason for each, and prints the ``lverage build-blast-db`` command to fill the
cache. Whether
your cluster's compute nodes can reach NCBI varies; to be safe, fill the
cache in advance on a machine that can (for example a login node), using the
same species map and cache directory as the jobs:

.. code-block:: console

      lverage build-blast-db --species-map ./config/species-taxids.json \
         --blast-db-cache /path/to/shared/lverage-cache

``build-blast-db`` runs no genes and needs no input, Pfam or output options.
It prints one line per tax ID (built or cached, assembly accession, protein
count and database prefix) and exits 0 when every database is usable, or 2
otherwise. It also accepts ``--refresh-blast-db``, ``--datasets``,
``--makeblastdb`` and ``--blastdbcmd``.

**Comparable E-values.** An E-value depends on the size of the database
searched. So that searching each species separately gives the same E-values
(and the same meaning for the ``1e-6`` threshold) as searching one combined
database of those species, every per-species blastp run is given ``-dbsize``
equal to the total residue count of all the species databases in the run.
``metadata.json`` records that value as ``settings.blast_dbsize``. E-values
can still differ slightly from a combined search, because BLAST's edge-effect
length adjustment uses the number of sequences in the database actually
searched. Bit scores do not depend on database size.

The CLI discovers ``.fa``, ``.fasta``, and ``.fna`` files nonrecursively,
case-insensitively, in filename order. The filename stem labels results and
must be unique ignoring case. Every FASTA record in a file is passed as an
independent sequence fragment to the same gene run. The CLI does not assemble
fragments, and it cannot determine from record headers whether they really
belong to the same gene.

Every input file is checked before any external tool runs, and all problems in
all files are reported together (exit status 2, no output directory, no gene
run). Each problem names the file and gives a short reason: an empty or
whitespace-only file, a header with no sequence, no ``>`` header at all, text
before the first header, bytes that are not UTF-8, RNA ``U``, protein letters,
gaps (``-``, ``.``), stop symbols (``*``) or digits. A UTF-8 byte-order mark,
CRLF or CR line endings, blank lines before the first header, lowercase bases
and the IUPAC ambiguity symbols are accepted. Gene names that differ only in
case are reported per file. Files whose names start with ``.`` (for example
the ``._gene.fa`` files macOS leaves behind when copying to other file
systems) are never read; compressed FASTA such as ``gene.fa.gz`` is not read
either. Both are listed as warnings on standard error and in
``metadata.json`` ``input_warnings``, or named in the error when no readable
FASTA file is left.

Skipped items and partial genes
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Up to and including alignment, one failing item no longer ends its gene. The
item is skipped and the next one is tried:

* a sequence fragment whose ORF search fails (if every fragment fails, the
  gene fails);
* a candidate ORF whose query Pfam scan fails (the next longest ORF is tried);
* a BLAST hit whose complete sequence cannot be retrieved or whose record
  cannot be built, and, with per-species databases, a species whose blastp
  run fails (the other species are still searched; if every species fails,
  the gene fails);
* a BLAST hit whose Pfam scan fails;
* a domain pair whose alignment fails or returns an identity that is not a
  finite ratio from 0 to 1, or whose domain bounds are invalid.

Each skipped item is listed as a row in ``errors.csv`` with its stage and
whatever identifying context is available (ORF ID, BLAST hit, Pfam names; a
skipped sequence fragment's number is prefixed to the error), as an entry with
``"status": "skipped"`` in ``metadata.json`` ``errors``, and as a
``lverage: skipped ...`` line on standard error. ``results_full.csv`` keeps only
the evidence that was produced, and ``results.csv`` only its motif rows. A gene
with skipped items is **partial** when it still produced a usable result,
meaning at least one domain pair at or above the identity threshold; it counts
in ``summary.genes_partial`` as well as in ``genes_completed`` or
``genes_intentionally_stopped``. Otherwise it is
**failed**, because a skipped item may explain the missing result: it counts
in ``genes_failed``, gets a ``"status": "failed"`` entry in ``errors`` and the
run exits
1. Motif-database failures, and failures of the whole ortholog search, still
end the gene as before. Values in BLAST, Pfam and JASPAR output that are NaN,
infinite or out of range (an E-value below zero, an identity or coverage
outside 0 to 1, a fractional or non-numeric domain coordinate) mark that hit,
domain or prediction as malformed: it is skipped with a logged warning.

``metadata.json`` ``gene_timings`` records, per gene, the wall-clock seconds
spent in each stage's tool calls (``orf``, ``query_pfam``, ``blast``,
``ortholog_pfam``, ``alignment``; ``null`` if the stage was not reached) and
the ``total`` for the gene.

``results.csv`` is a comma-separated UTF-8 table with exactly ten columns,
in this order. It lists only rows where a motif was found (a non-empty ``Motif
Matrix ID`` in ``results_full.csv``). A gene with no motif, or a run with
``--stop-after alignment``, has no rows in ``results.csv``; see
``results_full.csv`` and ``errors.csv`` instead. With no motif at all the file
contains only the header.

.. list-table:: Results columns
   :header-rows: 1
   :widths: 35 65

   * - Column
     - Meaning
   * - Gene
     - Input FASTA filename without its extension.
   * - Ortholog Species
     - Species assigned to the retained BLAST hit, or parsed from a hit whose
       protein retrieval failed.
   * - BLAST Description
     - Description of the local protein BLAST hit.
   * - Query Pfam Name
     - Pfam domain detected in the candidate ORF protein.
   * - Hit Pfam Name
     - Pfam domain detected in the BLAST-hit protein.
   * - Global Alignment Identity Percent
     - Exact amino-acid matches divided by all columns, including gaps, in
       the global alignment of the paired Pfam domains, multiplied by 100 and
       rounded to 4 decimals.
       Values below the configured threshold are also retained.
   * - Motif Name
     - Name of the retained JASPAR profile resolved from the local database.
   * - JASPAR Tool DBD Identity Ratio
     - Domain identity reported by the adapted JASPAR inference algorithm,
       on a 0 to 1 scale. This is separate from Lverage's global-alignment
       identity; it is not a calibrated confidence or probability.
   * - Motif PFM JSON
     - Position frequency matrix serialized as a JSON object with A, C, G,
       and T arrays. Each array gives that nucleotide's count at successive
       motif positions. Standard CSV quoting keeps the JSON in one cell.
   * - ORF ID
     - ``orf_`` followed by the full SHA-256 of the candidate protein sequence.
       Use this identifier to retrieve its sequence from ``orfs.fasta``.

Genes are listed in input-filename order (alphabetical, case-insensitive).
Within each gene, rows are sorted by ``JASPAR Tool DBD Identity Ratio`` from
highest to lowest, across all supporting ORFs, BLAST hits, and domain
comparisons. The highest-identity retained motif appears first for that gene.
Rows with blank ratios follow scored rows; zero is a valid score and precedes
blanks. Equal scores preserve the original evidence order: longest-first ORF,
query-domain occurrence, BLAST hit, hit-domain occurrence, then inference
result order. A gene's rows remain together, but its domain comparisons may be
interleaved by identity rank. This export sort does not change which ORF is
selected, which motifs pass filtering, or the configured motif hit limit.
There is one row per retained motif hit per supporting domain comparison.
Every applicable supporting field is repeated on each motif row. Associations
are taken from the actual query and hit domains, not inferred from matching
names or from preceding spreadsheet rows.

The following applies to ``results_full.csv``; ``results.csv`` omits these
rows. Completed earlier evidence remains visible when there is no downstream
result: for example, an alignment below threshold retains its identity percentage and
has blank motif fields. A failed hit-domain scan keeps the available BLAST
fields and leaves the hit-domain and later fields blank. A hit domain without
a matching query domain has a blank query-domain field. ORFs without further
evidence still have a row with their gene and ORF ID; a gene with no ORFs has
only its gene filled in. Candidate export does not run downstream analysis on
unselected candidates.

There are no status, error, or outcome columns in these tables. In
``results_full.csv`` a blank cell means that value was unavailable or that stage
did not produce a result; blanks alone do not distinguish an unexamined candidate, biological no-hit,
intentional stop, and execution failure. Do not forward-fill them. Consult
``errors.csv`` for execution failures and ``metadata.json`` for run completion
and settings. Biological no-hits are not execution errors.

The compact table intentionally omits matrix IDs, BLAST statistics (both are in
``results_full.csv``), domain coordinates, candidate
order numbers, and selection flags. Different exact matrix versions or domain
occurrences can therefore produce identical-looking rows. They are preserved
as distinct results, not deduplicated. Versioned matrix IDs are still resolved
exactly during inference, with no fallback to another version, but cannot be
reconstructed from the exported motif name alone.

``results_full.csv`` is written on every run alongside ``results.csv``. It holds
every row, including unselected ORFs and rows that stopped at any stage, and it
has exactly 19 columns in this order. Every ``results.csv`` row equals the
projection onto the compact columns of a ``results_full.csv`` row that has a
motif, in the same order. Every ``results.csv`` column is also present, so the
full table is a superset of the compact columns. Percent
columns are 100 x the ratio rounded to 4 decimals; the ratio columns hold the
exact values. Cells are blank where a value is unavailable or the stage
was not reached; for a hit whose retrieval failed, BLAST statistics are filled
only when the retrieval event carries them. It has no status, error, or outcome
columns.

.. list-table:: Full results columns
   :header-rows: 1
   :widths: 35 65

   * - Column
     - Meaning
   * - Gene
     - Input FASTA filename without its extension.
   * - ORF ID
     - ``orf_`` followed by the full SHA-256 of the candidate protein sequence.
   * - Query Pfam Name
     - Pfam domain detected in the candidate ORF protein.
   * - BLAST Hit ID
     - Hit identifier reported by BLAST; for a hit whose retrieval failed, taken from the retrieval event when present.
   * - BLAST Accession
     - Accession of the BLAST hit protein.
   * - BLAST Description
     - Description of the local protein BLAST hit.
   * - Ortholog Species
     - Species assigned to the BLAST hit.
   * - BLAST E-value
     - E-value of the BLAST hit.
   * - BLAST Identity Ratio
     - BLAST identity on a 0 to 1 scale.
   * - BLAST Identity Percent
     - BLAST identity ratio multiplied by 100, rounded to 4 decimals.
   * - Query Coverage Ratio
     - Fraction of the query covered by the BLAST alignment, 0 to 1.
   * - Query Coverage Percent
     - Query coverage ratio multiplied by 100, rounded to 4 decimals.
   * - Hit Pfam Name
     - Pfam domain detected in the BLAST-hit protein.
   * - Global Alignment Identity Percent
     - As in ``results.csv``.
   * - Motif Matrix ID
     - JASPAR matrix ID with version, for example ``MA0593.1``.
   * - Motif Name
     - As in ``results.csv``.
   * - Motif Class
     - JASPAR motif class of the retained profile.
   * - JASPAR Tool DBD Identity Ratio
     - As in ``results.csv``.
   * - Motif PFM JSON
     - As in ``results.csv``.

``errors.csv`` contains only events with an execution error, with these columns:
``Gene``, ``ORF ID``, ``Stage``, ``BLAST Hit ID``, ``BLAST Accession``,
``Query Pfam Name``, ``Hit Pfam Name``, ``Attempted Identifier``, and ``Error``.
Identifying context is included when available. Retrieval diagnostics include
failed attempts even when a subsequent attempt recovers the protein. A run
without recorded errors produces a header-only error file. Error messages do
not create additional diagnostic-only rows in ``results.csv`` or
``results_full.csv``.

``orfs.fasta`` stores each unique discovered candidate protein once under its
full-sequence SHA-256 identifier. Identical proteins share a FASTA record;
the results table retains their per-gene associations.

The input to local motif inference remains the ortholog-protein window:
at most 2,000 amino acids centered on the supporting ortholog domain, retaining
the complete domain. Species are filtered against exact local NCBI taxonomy
IDs. The inference BLAST E-value cutoff still applies, although that metric is
not exported in the compact table. Its equivalence to the former REST E-value
has not been established; identical results between those services are not
claimed. The aligned domain sequences are not exported.

Metadata schema version 4 identifies this layout with
``results_format="compact-csv"`` (describing ``results.csv``), lists the compact
columns in ``result_columns``, the 19 columns of ``results_full.csv`` in
``full_result_columns``, and the error columns, and ``result_row_filter``
describes which rows each results file holds. This replaces
the wider grouped CSV layout.
``settings.blast_top_n`` counts hits per species (``blast_top_n_scope``).
``settings.blast_dbsize`` records the ``-dbsize`` given to per-species blastp
runs (``null`` with a combined database), and ``references.blast_databases``
describes the BLAST database layout, cache directory and per-species
manifests; ``references.blast_database_prefix`` is ``null`` in per-species
mode. ``summary.genes_partial``, ``input_warnings`` and ``gene_timings`` were
added, and skipped items appear in ``errors`` with ``status`` and ``item``
fields; each skipped item is also a row in ``errors.csv``. Fields containing
commas, quotation marks, or line breaks follow standard CSV quoting rules.

``metadata.json`` records run timestamps, settings, input paths/checksums,
sequence-ID conventions, known tool versions (unknown versions are reported as
``unknown``), and completion/failure summaries. Progress metadata is updated
during execution. Scientific evidence and diagnostics are accumulated in memory,
ordered, and written to ``results_full.csv``, ``results.csv`` and
``errors.csv`` after processing all genes, together with ``orfs.fasta``. Every
output is first written to a temporary file, and the files are published
together only when all of them were written. A bundle is complete only when
``metadata.json`` says ``completed`` (or ``intentionally-stopped``) with
``finished_at`` set. If writing the outputs fails, no result file is published,
``completion`` is ``failed``, and the error is listed in ``errors`` under stage
``output``. Execution failures are caught per
gene; processing continues to the other genes and the final files include
completed evidence from failed genes. This is not checkpoint/resume or crash
recovery: forcibly terminating the process may leave progress metadata without
final CSV or FASTA files.

Use ``--stop-after alignment`` for pre-JASPAR validation. This intentional stop
does not call JASPAR and does not require the JASPAR options or data; it is not
a failure. Its rows appear only in ``results_full.csv``, and ``results.csv``
has the header only. Exit status ``0`` means every gene completed, stopped
intentionally, ended in a biological no-hit or was partial; ``2`` means
preflight validation failure (including an invalid numeric option such as
``--identity-threshold nan``); ``1`` means at least one gene failed, with
partial results preserved. Diagnostics go to standard error.

Numeric options and parameters are checked in the CLI and again in each
module: NaN, infinity, out-of-range values and wrong types (including
``True``/``False`` and floats where an integer is required) are rejected with
an error that names the parameter and the rejected value. In the Python API
every such value raises ``ValueError``.

Naming and renaming runs
------------------------

``--output-dir DIR`` makes ``DIR`` itself the run folder, and the run name is
the folder's name. Alternatively, ``--runs-dir PARENT`` (which cannot be
combined with ``--output-dir``) creates the run as ``PARENT/NAME``:

.. code-block:: console

      lverage ... --runs-dir /path/outside/repository/runs --run-name HoxA13_test-2

``--run-name`` is only valid with ``--runs-dir``. A name has 1 to 100
characters, starts with a letter or digit, and then contains only letters,
digits, ``.``, ``_`` and ``-`` (no spaces or slashes). When it is omitted, the
name is ``lverage.YYYYMMDD_HHMM`` in local time. The parent folder must exist,
the run folder must not, and it must be outside the repository. A bad name is a
preflight failure with exit code 2. Concurrent jobs, such as array jobs,
should each pass ``--run-name``, because two jobs that start in the same minute
would otherwise choose the same default name.

``metadata.json`` records ``run_name`` and ``submitted_by`` (the operating
system user who started the run, or ``null`` if it cannot be determined).

``lverage rename-run RUN_DIR NEW_NAME`` renames a finished run folder. It
updates ``run_name`` in ``metadata.json``, appends an entry to
``rename_history`` (``from``, ``to``, ``at`` and ``by``), and then renames the
folder; if the folder cannot be renamed, ``metadata.json`` is restored. It
prints the new path and exits 0, or prints ``lverage: <message>`` and exits 2.
A run that is still ``in-progress``, a target name that already exists, and a
folder without ``metadata.json`` are refused. Only the user who submitted the
run can rename it: the current user must equal ``submitted_by``; for older runs
without that field, the owner of the run folder is used. This check prevents
accidental renames of other people's runs; it is not a security boundary,
because anyone with write access to the folder can still move it. A symbolic
link to a run folder is refused; rename the real folder.

Viewing results (GUI)
---------------------

``lverage-gui RUN_OR_PARENT_DIR`` opens a read-only viewer; it needs the ``gui``
extra (``pip install -e '.[gui]'``, which installs Streamlit 1.55 or newer and
XlsxWriter). The folder may be one run or a parent folder holding runs, which adds
a "Run" picker. The viewer has five tabs: Overview, Comparisons, All Results,
Errors and Run Info. It follows the system light/dark setting; each browser can
override it in Streamlit's menu (⋮) → Settings → Theme.

**Overview** opens with the interactive circos plot, drawn from
``results_full.csv``. Query genes, grouped by species, sit on the left; predicted
JASPAR motifs, grouped by motif class, on the right; each ribbon links a gene to a
motif through its best-supporting BLAST hit. Click a gene, motif, group or ribbon
to lock it: its rows appear below, beside the motif logo and count matrix of the
clicked row. Without ``results_full.csv`` there is no plot and the summary figures
show directly; otherwise "Show Summary Figures" opens them. The three summary
figures come from ``results.csv`` and the optional ``results_full.csv``:

* *Fig. 1, motifs per gene.* A spoke wheel with one spoke per input gene, in the
  order of ``references.input_files`` in ``metadata.json``, grouped by DBD family
  (the gene's distinct query Pfam names joined with `` + ``, or "No DBD found").
  Each dot is one distinct motif, identified by its Motif Matrix ID (or by Motif
  Name if the full file is unavailable or does not line up with ``results.csv``).
  Distance from the centre is the best JASPAR Tool DBD Identity Ratio (0.4 at the
  inner circle, 1.0 at the outer ring; lower values are drawn on the inner circle)
  and dot area is the number of ``results.csv`` rows. A dashed stub marks a gene
  with no motif. The centre shows the total number of rows in ``results.csv``. A gene
  picker under the wheel shows that gene's top motif logo and its top five motifs.
* *Fig. 2, flow chart.* Bands run from query species (or gene) to DBD family to
  motif. The ten motifs with the most rows get their own node; the rest are
  grouped as "other motifs". Band width is the number of distinct BLAST hits (distinct
  gene and BLAST Hit ID pairs) on that band; one hit can feed more than one band,
  for example a hit with two query domains, so node totals need not balance. If
  ``results_full.csv`` is missing, has no BLAST Hit ID column or does not line up
  with ``results.csv``, band width is the number of result rows instead, and the
  caption says so.
* *Fig. 3, ledger.* One row per gene with the distinct BLAST hits that reach each
  stage: found (Hits), with a Hit Pfam domain (DBD), at or above the run's identity
  threshold (``settings.identity_threshold_ratio``, shown as for example ``≥70%``),
  and with a motif (Motif), plus the number of ``results.csv`` rows. Small bars show the
  four counts scaled to the gene's hits. Without ``results_full.csv`` only the row
  counts are shown.

The query species is inferred from the gene-name prefix: ``fly_``, ``frog_`` and
``mouse_`` (case-insensitive); any other name is treated as human. If no gene has
one of these prefixes, the figures show no species colours or legend and the flow
chart starts from the gene.

**Comparisons** stacks the logos of motifs added from ticked rows ("Add to
Comparison") on one position scale, and shows the count matrix of a chosen motif.

**All Results** shows the rows of either file: a toggle chooses "Compact
(results.csv)" or "Full (results_full.csv)" and appears only if both exist. The
filters work on the file shown: gene, search column and text, "Only rows with a
motif" (a non-blank Motif Matrix ID in the full file) and the circos selection. For
the full file there are also ranges for Global Alignment Identity Percent, BLAST
Identity Percent and JASPAR Tool DBD Identity Ratio, and a maximum BLAST E-value. A
row with a blank value is excluded by a range only once that range is narrowed from
its full extent. "Download CSV" and "Download Excel" save the filtered rows with
every column (the Excel file has each row's motif logo as a picture); ticked rows
can be saved on their own. Click a cell to see the motif logo (save as PNG or SVG)
and the count matrix, saved as Excel counts by default, or as CSV counts, MEME,
JASPAR or TRANSFAC.

**Errors** shows ``errors.csv`` with gene and text filters, and **Run Info** shows
the completion status, gene counts, settings and the raw ``metadata.json``.

Every run also writes ``lverage_report.html`` to its folder (skip it with
``lverage --no-report``): one self-contained page with the circos plot and its
row table that opens in any browser. ``lverage-report RUN_DIR`` writes it again,
for example for an older run.

FASTA format
------------

A FASTA record starts with a header line whose first character is ``>``.
Sequence data follows on one or more lines, up to the next header or end of
file. Sequence lines may be wrapped across lines for readability; wrapping does
not create additional records.

A single-record DNA file:

.. code-block:: text

   >geneX
   ATGCGTACGTAGCTAGCTACGATCG

A file may instead contain multiple records when they are fragments of the
same gene/TF, for example several scaffolds or contigs:

.. code-block:: text

   >geneX_fragment_1
   ATGCGTACGTAGCTAG
   CTACGATCG
   >geneX_fragment_2
   GCTAGCATCGATCGTA

Treat all records in the file as intended fragments of the same gene. The
headers themselves are not validated as evidence that fragments belong to
that gene. Keep unrelated genes or TFs in separate files.

The V2 ORF adapter accepts nonempty, case-insensitive DNA strings using the
IUPAC symbols ``A C G T R Y S W K M B D H V N``. It does not accept RNA ``U``,
gaps, or other characters. Wrapped sequence lines are fine; a DNA string passed
directly to the adapter must not contain whitespace.

Fragments are independent inputs
--------------------------------

For a multi-record gene file, read each record as a separate sequence. Lverage
searches each fragment independently for ORFs. It does **not** concatenate,
assemble, or splice fragments. Candidate protein sequences found across the
fragments are pooled, deduplicated, and sorted from longest to shortest; the
pipeline then scans candidates in that order and selects the first one with an
accepted domain. Thus, fragments are treated as alternative pieces of input for
the same gene, not as pieces that Lverage joins into a reconstructed gene.

V2 Python API: read records, pass sequence strings
---------------------------------------------------

The V2 ``Lverage.run()`` method accepts either one DNA string or a list of DNA
strings for one gene/TF. It does not accept a FASTA filename. Read the records
from the file with Biopython, then pass the record sequences to an already
configured V2 pipeline:

.. code-block:: python

   from Bio import SeqIO

   # ``pipeline`` is an already configured lverage.pipeline.Lverage instance.
   with open("inputs/geneX_homeobox.fa", encoding="utf-8") as fasta_handle:
       fragments = [
           str(record.seq)
           for record in SeqIO.parse(fasta_handle, "fasta")
       ]

   results = pipeline.run(fragments)

For a file with one record, this list contains one sequence. Passing the list
also works for that case. The configured pipeline supplies the ORF searcher,
domain scanner, ortholog searcher, and motif database; FASTA parsing is the
caller's responsibility.

Nucleotide FASTA and protein FASTA are different inputs
-------------------------------------------------------

The per-gene FASTA described above contains nucleotide DNA for motif inference.
It is not the same as a protein FASTA used by protein-analysis tools. PfamScan
(or another protein-domain scanner) operates on translated protein sequences;
a BLAST protein database is built from protein FASTA records and searched with
BLASTP. Do not use those protein records as the gene DNA input to motif
inference. The per-species BLAST databases are built from NCBI RefSeq protein
FASTA (see `Local BLAST databases`_); the README's V2 local BLAST database
section describes the protein FASTA used to build a combined database.

Legacy command-line workflow and V2 Python API
----------------------------------------------

The legacy command-line workflow is separate from the V2 Python API. Its
``-f/--fasta`` option takes a directory containing one file per gene/TF; a
file may contain one record or multiple records for fragments of that same
gene. The legacy implementation reads all FASTA records in each file.

The V2 CLI is documented above. For the V2 Python API, configure the pipeline
and call ``Lverage.run()`` with a DNA string or list of DNA strings as shown
above.
