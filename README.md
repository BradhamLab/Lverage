![Logo](static/logo.jpg "Lverage Logo")

# Lverage (WIP)
Motif Finder pipeline - searching for motifs through orthologous species.

![Workflow of Lverage. Obtaining and comparing DBDs between transcription factors to obtain motifs.](static/LVerage_v5.png "Lverage Workflow")

## Install Requirements

### Preparing the Directory
Prepare a directory for Lverage. Then either download the ZIP file or clone the repository to this directory. Once downloaded, navigate inside.
```
git clone https://github.com/BradhamLab/Lverage.git
cd Lverage
```

### Python
The legacy workflow requires Python 3.8 at minimum and was developed with
Python 3.10.12. The V2 package requires Python 3.11 or newer; see the V2 CLI
section below. To obtain Python and the required libraries, we advise using
Conda.

#### Downloading Conda
To install Conda, follow the instructions on their [website user guide](https://conda.io/projects/conda/en/latest/user-guide/install/index.html "https://conda.io/projects/conda/en/latest/user-guide/install/index.html"). We suggest downloading Miniconda.

#### Installing Python and Packages
The following command installs our configuration of Python.
```
conda env create -f conda_lverage.yml
conda activate lverage
```

#### Alternative
The user can also download Python and the required libraries themselves. Follow the instructions at the [Python website](www.python.org "www.python.org") to download Python3.10.12 (or any other alternative with a minimum of 3.8). 

Then the user must install the required libraries. Located in the repository is a requirements.txt file which contains the required libraries. Assuming that calling *python3* calls the user-downloaded python, please call the following command.

```
python3 -m pip install -r requirements.txt
```

## Local BLAST Database Setup for V2

Lverage finds orthologs by running BLAST against local protein databases of
the species you want orthologs from. If you study species A and want
orthologs from B, C, and D, the databases hold the proteomes of B, C, and D;
A is the query, not part of the databases.

### 1. Install the tools

BLAST+ and the NCBI datasets CLI are external requirements and are not
installed with the Python package. With conda:

```bash
conda install -c conda-forge -c bioconda blast ncbi-datasets-cli unzip
```

### 2. Let Lverage build per-species databases (recommended)

Look up the NCBI taxonomy ID of each ortholog species at
<https://www.ncbi.nlm.nih.gov/taxonomy> and list them in the species map:

```json
{"Homo sapiens": 9606, "Mus musculus": 10090, "Drosophila melanogaster": 7227}
```

Run `lverage` without `--blast-db`. Before any gene runs, it prints a
one-line notice naming the species to download, then downloads each
species' RefSeq reference proteome with `datasets`, builds one BLAST database
per species with `makeblastdb -parse_seqids`, checks that retrieval works, and
caches the result. Later runs reuse the cache; `--refresh-blast-db` rebuilds
it. The cache is `--blast-db-cache DIR`, else `$LVERAGE_CACHE_DIR`, else
`$XDG_CACHE_HOME/lverage`, else `~/Library/Caches/lverage` (macOS),
`~/.cache/lverage` (Linux) or `%LOCALAPPDATA%\lverage\Cache` (Windows).

Building needs network access. On a cluster whose compute nodes may be
offline, fill the cache first on a machine that has access, using the same
species map and cache directory as your jobs:

```bash
lverage build-blast-db --species-map species.json --blast-db-cache /shared/lverage-cache
```

If a database is missing and cannot be built, `lverage` stops at preflight
with exit status 2 and names the tax IDs to build. With per-species databases
each species is searched separately, the species of a hit comes from its
database, at most 20 hits are kept per species (exactly, since no other
species competes for BLAST's `-max_target_seqs` slots), and
E-values stay comparable to a combined search because blastp is given the
combined size of all the databases (`-dbsize`). See the
[user guide](docs/user_guide.rst) for disk space, reproducibility and details.

### 3. Or build one combined database yourself

`scripts/make_blast_db.sh` still builds a single combined database, which you
pass with `--blast-db PREFIX`. This example builds a human, mouse, and fruit
fly database:

```bash
scripts/make_blast_db.sh -t 9606,10090,7227 -o databases/orthologs
```

The script downloads each species' RefSeq reference proteome, combines them,
builds the database with `-parse_seqids` (Lverage needs this to retrieve each
hit's complete protein), and checks that retrieval works. It finishes by
printing the species names found in the headers.

If you already have a protein FASTA, build from it with `-i proteins.fasta`
instead. Headers must carry a unique identifier and the species in brackets:

```text
>NP_000001.1 Homeobox protein [Homo sapiens]
MPEPTIDESEQUENCE
```

If you have a taxonomy-enabled BLAST database such as NCBI `nr` on disk, add
`-n /path/to/nr` to extract the species from it rather than downloading. Run
`scripts/make_blast_db.sh -h` for all options.

With a combined database, note the database prefix you chose and the species
names the script prints at the end. Lverage needs both: the prefix says where
to search, and the species names, mapped to their taxonomy IDs, tell it which
hits count as orthologs. The names must match the headers exactly, including
any strain suffix such as `Saccharomyces cerevisiae S288C`. Bacterial
proteomes label many records with only a genus or group name, such as
`Bacillus`, so map every printed name you want to count, not just the
species. Two species of the same genus cannot be told apart by such a label,
so expect their shared proteins to be attributed to whichever taxonomy ID you
map that name to; per-species databases avoid this. BLAST's own
`-max_target_seqs` limit also applies across all species of a combined
database, so a species with only weak hits can still be crowded out. See the
[API documentation](docs/api/index.rst) for how to pass either layout to the
V2 pipeline.

## V2 Command-Line Interface

Install the V2 package from the repository root into your Python 3.11+
environment with `python -m pip install -e .`. This installs the Python
dependencies declared in `pyproject.toml`, including NumPy and the pinned
`orffinder` adapter dependency. The Python 3.10 Conda configuration above
is for the legacy workflow; it is not a V2 environment specification.
BLAST+, HMMER, PfamScan, and their reference databases are separate
requirements and are not installed by this command.

The V2 CLI is separate from the legacy workflow below. Run the installed
`lverage` command or use `PYTHONPATH=src python -m lverage.cli` from the Lverage
source checkout. It requires Python 3.11+, local BLAST+ and PfamScan tools/data,
and local protein BLAST databases (built and cached automatically from NCBI
unless you pass a combined `--blast-db`; that build is the only network step);
full motif inference uses the JASPAR calculations adapted into Lverage and
local JASPAR 2026 files, with no online requests.
Users need the external reference data directory and ``JASPAR2026.sqlite``,
but not the upstream checkout or a separate interpreter. HMMER/BLASTP remain
external executables. An alignment-only stop does not require JASPAR resources.
The cutoff is applied to the inference BLAST E-value; equivalence to the former
REST E-value has not been established, and identical motif results are not
claimed. See the [V2 FASTA and CLI guide](docs/user_guide.rst) for provenance,
local-data requirements, portable examples, output fields, selection behavior,
and exit codes. The final output bundle contains a ten-column `results.csv`
listing only rows with a motif, a 19-column `results_full.csv` listing every row
plus BLAST hit ID, accession, E-value, identity and coverage, matrix ID and
motif class, a separate `errors.csv`, candidate proteins in `orfs.fasta`, run details
in `metadata.json`, and `lverage_report.html`, an interactive overview you can open
in any browser (see [HTML report](#html-report); `--no-report` skips it). Results are
collected in memory, ordered, and written at the end; applicable parent fields repeat
on each motif row. See the local
BLAST database instructions above for database setup.

Instead of `--output-dir DIR`, `--runs-dir PARENT [--run-name NAME]` creates the
run folder `PARENT/NAME` (default name `lverage.YYYYMMDD_HHMM`; letters, digits,
`.`, `_` and `-`, starting with a letter or digit). `lverage rename-run RUN_DIR
NEW_NAME` renames a finished run; only the user who submitted it can. An existing
`lverage_report.html` is rewritten so its title shows the new name.

`--gene-nicknames FILE` gives genes short display names. FILE is a CSV or TSV with
one `gene,nickname` pair per line (a header row is optional). Every gene must be one
of the input genes; nicknames are at most 60 characters and unique ignoring case. The
file is checked before any work starts, copied into the run folder as
`gene_nicknames.csv`, and the viewer and HTML report then show a Nickname column next
to Gene (the real gene name is still used for filtering and ticking).

## HTML report

Each finished run folder gets `lverage_report.html`: one self-contained page you can
open by double-clicking it, email, or put on a shared drive. It needs no Python,
server or internet connection. It is written at the end of every run (skip it with
`--no-report`), and you can (re)build it for any run folder, for example an older
run, with:

```bash
lverage-report RUN_DIR            # writes RUN_DIR/lverage_report.html
lverage-report RUN_DIR -o FILE    # or somewhere else
```

The report needs only the base install (no `[gui]` extra). It has:

- **Run Overview**: the interactive circos plot of genes, motifs and motif classes.
  Click a gene, motif, class or ribbon to lock it; lock several to combine them.
- **Circos Selection Rows**: the result rows behind what is locked, with a logo per
  row. Click a row for its motif logo (save as PNG or SVG) and count matrix (save as
  CSV counts, MEME, JASPAR or TRANSFAC).
  "Download CSV" and "Download Excel" save the selection with every column of
  `results_full.csv` except the PFM; the Excel file has each row's motif logo as a
  picture in its first column.
- **Ticked rows**: tick the boxes at the left of rows, then "Add to Comparison" to
  stack their logos on one position scale under **Motif Comparison** (with a folded
  "Motif Matrices" section that saves the chosen matrix in the same formats), or "Ticked CSV" / "Ticked
  Excel" to save only those rows (the Excel file again with logo pictures).
- Light and dark colours follow your system or browser setting (change it per browser
  from the top-right menu, then Settings, then Theme).

The report's logos, including those in its Excel files, use the colour-blind-safe
colours. The report is a snapshot: re-run `lverage-report` after the folder's results change.

## Viewing results (GUI)

An optional viewer lets you browse a finished output folder without touching
the CSVs. It runs in your web browser, served by Streamlit from your own machine.

### Starting the viewer

1. Install it once, from the repository root, into the Python environment you use
   for Lverage (this adds Streamlit 1.51 or newer and XlsxWriter):

   ```bash
   pip install -e '.[gui]'
   ```

2. Activate that environment in each new terminal. For a virtual environment:

   ```bash
   source /path/to/your-venv/bin/activate
   ```

   (or `conda activate <env>` for Conda). If you get `lverage-gui: command not
   found`, the environment is not active: activate it, or call the command by its
   full path, for example `/path/to/your-venv/bin/lverage-gui`.

3. Start the viewer on a run folder, or on a parent folder that holds several runs
   (it then shows a "Run" picker):

   ```bash
   lverage-gui path/to/runs            # every run in the folder
   lverage-gui path/to/runs/MyRun      # one run
   ```

   `python -m lverage.gui <folder>` does the same.

4. Streamlit prints a link, usually <http://localhost:8501>, and opens it in your
   browser. If 8501 is taken it uses the next free port; the printed link is
   always the right one. Pass `--port 8600` (for example) to choose the port.

5. Press **Ctrl+C** in the terminal to stop the viewer.

To share results with someone who does not have Lverage installed, send the run's
`lverage_report.html` instead (see [HTML report](#html-report)).

### Using the viewer

It only reads the folder, with one exception: renaming a run (below) changes the
folder name and `metadata.json` (and rewrites an existing `lverage_report.html`).
It listens on localhost only; pass `--host HOST` to change the address (for
example `--host 0.0.0.0` lets other machines connect and exposes the results on
the network). If the app is started without a folder, it shows a folder-path box, which
is likewise only reachable from localhost by default.

The folder may be a single run, or a parent folder holding run folders with any
names (for example `lverage.20261130_1043` or `HoxA13_test`). In the parent
case, the "Run" picker in the top bar lists the runs newest first (by `started_at`
in `metadata.json`) and selects the newest by default. This applies to the
argument, `LVERAGE_GUI_OUTPUT_DIR` and the folder box alike. The title is always the
run's folder name, and the line under it summarises the run (completed and failed
genes, and the BLAST databases).

"Rename Run" in the top bar renames the selected run's folder, after a confirmation.
Only the user who submitted the run (`submitted_by` in `metadata.json`; for older
runs, the owner of the folder) can rename it, and a run still in progress cannot be
renamed. The GUI checks the OS user the GUI server runs as, so with `--host 0.0.0.0`
other people who reach the server act as that user. This check prevents accidental
renames of other people's runs; it is not a security boundary, because anyone
with write access to the folder can still move it. A rename lasts only for the
session in the GUI: other open tabs, and a `lverage-gui` restarted with the old
path, still point at the old folder, so use the new path or open the parent
folder.

The GUI follows your system or browser light/dark setting. To change it for this
browser only, open the top-right menu, then Settings, then Theme. Sequence logos use colour-blind-safe colours by
default; "Color Preference" in the top bar switches to the classic A/C/G/T colours.
It also respects the high-contrast, forced-colours and reduced-motion settings of
your system.

- **Overview**: the interactive circos plot (Run Overview). Click a gene, motif,
  class or ribbon to lock it; its result rows appear below under **Circos Selection
  Rows**, beside the motif logo and count matrix of the clicked row. "Show Summary
  Figures" opens the spoke wheel, flow chart and per-gene ledger. See the
  [user guide](docs/user_guide.rst).
- **Comparisons**: under **Motif Logos**, the logos of the motifs you add, stacked on
  one position scale, with a "Motifs shown" picker and "Clear Comparison"; under
  **Motif Matrices**, "Show Motif Matrices" opens the count matrix of a chosen motif
  with the same save formats.
- **All Results**: a filterable table of `results.csv` or, when it is present,
  `results_full.csv` (toggle between them). Filters cover gene, search by column,
  "only rows with a motif", the circos selection and, for the full file, numeric
  ranges. Click a cell for the motif logo (save as PNG or SVG) and count matrix
  (save as CSV counts, MEME, JASPAR or TRANSFAC).
- **Errors**: the contents of `errors.csv`, with gene and text filters.
- **Run Info**: completion status, gene counts, settings and the raw
  `metadata.json`.

Tables show the main columns first (Gene, Motif Name, JASPAR IR, Ortholog Species,
Hit and Query Pfam Name, Global ID %, BLAST E-value); hover a short header for its
full name. Downloads:

- "Download CSV" / "Download Excel" save the filtered table with every column; the
  Excel file has the motif logo as a picture in each row.
- Tick the boxes at the left of rows to work with just those rows: "Add to
  Comparison" adds their motifs to the Comparisons tab (motifs already there stay),
  and "Ticked CSV" / "Ticked Excel" save only them. Ticks are shared between the
  Overview and All Results tables, so a row ticked in one is ticked in the other.
- With a table in full screen (the ⛶ button at its top right), these buttons stay
  pinned at the bottom of the screen.

## Legacy Command-Line Workflow

This older workflow is separate from the V2 package and CLI. The options and
examples in this section refer only to the legacy implementation.

We warn against moving any file within the directory anywhere else as this will create errors. If you wish to access from other places, we suggest appending the directory to your PATH environment variable, creating an alias, or creating a shortcut.

To call Lverage, ensure that the requirements above are all met. Within the directory is a file called *lverage.py*. All calls should be made with this file.

The following table shows all arguments for Lverage.


|Argument|Description|
|---|---|
|-h/--help| Provides a description of the tool and arguments |
|-f/--fasta| Path to folder of fasta files. Each fasta file should be for a singular gene. A fasta file may contain multiple scaffolds of this gene in multi-FASTA format. The name of the file should be the gene's name. |
|-mdb/--motif_database| Motif database to search; currently only JASPAR which is default|
|-or/--orthologs|Ortholog species to search through. Povide the NCBI Tax IDs or scientific names, each one enclosed in quotes and separated by spaces|
|-o/--output|Output file path; if a directory is provided, output.tsv will be made there|
|-e/--email|Email address for EMBL Tools|
|-it/--identity_threshold| According to <insert paper here>, 70% similarity with an ortholog sequence means that the motif is conserved in the ortholog. This parameter asks that any ortholog sequence must be 70% similar to a provided gene's sequence.
|-v/--verbose|If provided, will print out every step along the way as well as intermittent reuslts|

### Input FASTA files

Lverage takes a folder of FASTA files, one file per gene or transcription factor. Name each file after its gene, since that name is used to label the output. Do not put different genes in the same file.

A file normally holds one record. If a gene's sequence is only available as fragments (for example several scaffolds or contigs), put all of the fragments in that gene's file as a multi-FASTA. Every record in the file is run through the pipeline for that gene: each fragment is searched for open reading frames on its own, the candidates from all fragments are pooled, and the best one is used. Fragments are not assembled or joined together.

```text
>geneX_fragment_1
ATGGCTAGCTAGCTAGGCTAGCTAGC...
>geneX_fragment_2
GGCTAGCATCGATCGTAGCTAGCTAG...
```

These are nucleotide sequences. They are separate from the protein FASTA used to build the local BLAST database described above. For more detail, see the [FASTA input guide](docs/user_guide.rst).



### Examples

#### Calling Lverage on Green Sea Urchin

```
python3 lverage.py -f Data/LvGenes/ -e useremail@mail.com -o ../Output/lvedge_output.tsv -v
```
Here we provide a directory of fasta files with -f. The fasta files used in this example were gathered from LvEDGE and are provided in this repository. In -e, we provide an email for any EMBL tools. We provide a path for an output file we wish to be created with -o. Finally, we ask that it prints out each step with -v.


# Contributions

Lverage is an open-source tool made for the community. As such, we are welcoming of any contributions to the project!

If a bug/error is found, we suggest adding it as an issue in the GitHub Repository.

For directly contributing (fixing the error or adding new funcionality), we suggest that the contributor follows the (https://github.com/firstcontributions/first-contributions)[standard process]. Begin by forking the repository, making local changes, and then submit a pull request to the master branch. Be sure to name your branch a meaningful name that represents what changes you have added! We suggest that if a contributor wishes to add/fix multiple parts that they create a fork for each part.

Please note that this project uses the GNU AFFERO GENERAL PUBLIC LICENSE Version 3. Any contributions made will fall under this license.

# Contact Us

The team members are available to be contacted for any queries relating to **Lverage** usage and issues. We suggest first and foremost that any issue be posted to the issue board.

To contact us, please use the following contact information.


| Name               | Email               |
|--------------------|---------------------|
| Cynthia A. Bradham | cbradham@bu.edu     |
| Anthony B. Garza   | abgarza@bu.edu      |
| Stephanie P. Hao   | sphao@bu.edu        |
| Yeting Li          | yetingli@bu.edu     |
| Nofal Ouardaoui    | naouarda@bu.edu     |
| Thomas Shin        | thshin@bu.edu       |
