"""Data shaping for the overview page: spokes, flow links and the per-gene ledger.

This module imports neither streamlit nor pandas, so it can be tested without the gui
extra. Markup lives in ``overview_svg``.
"""

from dataclasses import dataclass, field

from .bundle import MATRIX_ID_COLUMN, PFM_COLUMN, parse_number

# Gene-name prefixes that identify the query species. Genes with none of these are
# treated as human. Extend this mapping to recognise more species.
SPECIES_PREFIXES = {"fly_": "fly", "frog_": "frog", "mouse_": "mouse"}
DEFAULT_SPECIES = "human"
SPECIES_ORDER = ("fly", "frog", "mouse", "human")

NO_DBD = "No DBD found"
OTHER_MOTIFS = "other motifs"
TOP_MOTIFS = 10
BLAST_HIT_COLUMN = "BLAST Hit ID"
QUERY_PFAM_COLUMN = "Query Pfam Name"
HIT_PFAM_COLUMN = "Hit Pfam Name"
GLOBAL_IDENTITY_COLUMN = "Global Alignment Identity Percent"
RATIO_COLUMN = "JASPAR Tool DBD Identity Ratio"
NAME_COLUMN = "Motif Name"
INNER_RATIO = 0.4


def infer_species(gene):
    """Infer a gene's query species from its name prefix.

    Parameters
    ----------
    gene : str
        Gene name.

    Returns
    -------
    str
        ``fly``, ``frog`` or ``mouse`` for a case-insensitive ``fly_``, ``frog_``
        or ``mouse_`` prefix; otherwise ``human``.
    """
    lowered = str(gene).lower()
    for prefix, species in SPECIES_PREFIXES.items():
        if lowered.startswith(prefix):
            return species
    return DEFAULT_SPECIES


def species_inferable(genes):
    """Return whether any gene name carries a known species prefix.

    Parameters
    ----------
    genes : iterable of str
        Gene names.

    Returns
    -------
    bool
        ``True`` only if at least one gene has a prefix in ``SPECIES_PREFIXES``.
    """
    prefixes = tuple(SPECIES_PREFIXES)
    return any(str(g).lower().startswith(prefixes) for g in genes)


def _text(row, column):
    return (row.get(column) or "").strip()


def gene_order(bundle):
    """List the genes in display order.

    Parameters
    ----------
    bundle : Bundle
        The loaded run.

    Returns
    -------
    list of str
        The ``gene`` of each ``references.input_files`` entry in metadata order;
        if that is missing or malformed, the order genes first appear in
        ``results_full.csv`` and then ``results.csv``. Genes found only in the
        tables are appended after the listed ones.
    """
    genes = []
    seen = set()

    def add(gene):
        if gene and gene not in seen:
            seen.add(gene)
            genes.append(gene)

    files = None
    references = bundle.metadata.get("references")
    if isinstance(references, dict):
        files = references.get("input_files")
    if isinstance(files, list) and files and all(
            isinstance(f, dict) and isinstance(f.get("gene"), str) and f["gene"].strip()
            for f in files):
        for entry in files:
            add(entry["gene"])
    for rows in (bundle.full_rows, bundle.results):
        for row in rows:
            add(_text(row, "Gene"))
    return genes


def aligned_full_rows(bundle):
    """Pair ``results.csv`` rows with their ``results_full.csv`` rows.

    ``results.csv`` is the in-order projection of the full rows that have a Motif
    Matrix ID, so the two are paired by position, but only if the counts agree and
    every column they share holds the same text.

    Parameters
    ----------
    bundle : Bundle
        The loaded run.

    Returns
    -------
    list of dict or None
        The full rows with a Motif Matrix ID, one per ``results.csv`` row, or
        ``None`` if the full file is absent or does not line up.
    """
    if not bundle.has_full or MATRIX_ID_COLUMN not in bundle.full_columns:
        return None
    motif_rows = [r for r in bundle.full_rows if _text(r, MATRIX_ID_COLUMN)]
    if len(motif_rows) != len(bundle.results):
        return None
    shared = [c for c in bundle.result_columns if c in bundle.full_columns]
    for compact, full in zip(bundle.results, motif_rows):
        if any((compact.get(c) or "") != (full.get(c) or "") for c in shared):
            return None
    return motif_rows


def _has_hit_ids(bundle):
    return bundle.has_full and BLAST_HIT_COLUMN in bundle.full_columns


def _motif_key(compact, full):
    """Return the identifying key of a motif row: Matrix ID, else Motif Name."""
    if full is not None and _text(full, MATRIX_ID_COLUMN):
        return _text(full, MATRIX_ID_COLUMN)
    return _text(compact, NAME_COLUMN)


def _motif_label(compact, key):
    return _text(compact, NAME_COLUMN) or key


@dataclass
class Dot:
    """One distinct motif of one gene.

    Parameters
    ----------
    key : str
        Motif Matrix ID, or the Motif Name when no Matrix ID is available.
    label : str
        Motif Name, or the key when the name is blank.
    ratio : float or None
        Best JASPAR Tool DBD Identity Ratio over the rows, if any parses.
    rows : int
        Number of ``results.csv`` rows with this motif.
    pfm : str
        ``Motif PFM JSON`` of the best row (the first row if no ratio parses).
    """

    key: str
    label: str
    ratio: object
    rows: int
    pfm: str = ""


@dataclass
class Spoke:
    """One input gene on the wheel.

    Parameters
    ----------
    gene : str
        Gene name.
    species : str or None
        Inferred query species, or ``None`` if species cannot be inferred.
    family : str
        Distinct query Pfam names joined by `` + ``, or ``No DBD found``.
    pfams : list of str
        The sorted distinct query Pfam names.
    rows : int
        Number of ``results.csv`` rows for the gene.
    dots : list of Dot
        Distinct motifs, in order of first appearance.
    """

    gene: str
    species: object
    family: str
    pfams: list
    rows: int
    dots: list = field(default_factory=list)


def _best_ratio(first, second):
    if first is None:
        return second
    if second is None:
        return first
    return max(first, second)


def gene_spokes(bundle):
    """Build one spoke per input gene, grouped by DBD family.

    Parameters
    ----------
    bundle : Bundle
        The loaded run.

    Returns
    -------
    list of Spoke
        Genes with the same family are adjacent. Families are ordered by their
        first gene's position in the gene order, and genes within a family keep
        the gene order. Genes with no motif have no dots.
    """
    genes = gene_order(bundle)
    inferable = species_inferable(genes)
    aligned = aligned_full_rows(bundle)
    pfams = {g: set() for g in genes}
    for row in (bundle.full_rows if bundle.has_full else bundle.results):
        name = _text(row, QUERY_PFAM_COLUMN)
        gene = _text(row, "Gene")
        if name and gene in pfams:
            pfams[gene].add(name)
    dots = {g: {} for g in genes}
    rows_per_gene = {g: 0 for g in genes}
    for position, compact in enumerate(bundle.results):
        gene = _text(compact, "Gene")
        if gene not in dots:
            continue
        rows_per_gene[gene] += 1
        key = _motif_key(compact, aligned[position] if aligned else None)
        if not key:
            continue
        ratio = parse_number(compact.get(RATIO_COLUMN))
        dot = dots[gene].get(key)
        if dot is None:
            dots[gene][key] = Dot(key, _motif_label(compact, key), ratio, 1,
                                  compact.get(PFM_COLUMN) or "")
            continue
        dot.rows += 1
        if ratio is not None and (dot.ratio is None or ratio > dot.ratio):
            dot.pfm = compact.get(PFM_COLUMN) or ""
            dot.label = _motif_label(compact, key)
        dot.ratio = _best_ratio(dot.ratio, ratio)
    spokes = []
    for gene in genes:
        names = sorted(pfams[gene])
        spokes.append(Spoke(
            gene=gene, species=infer_species(gene) if inferable else None,
            family=" + ".join(names) if names else NO_DBD, pfams=names,
            rows=rows_per_gene[gene], dots=list(dots[gene].values())))
    first_seen = {}
    for spoke in spokes:
        first_seen.setdefault(spoke.family, len(first_seen))
    return sorted(spokes, key=lambda s: first_seen[s.family])


def top_motifs(spoke, limit=5):
    """Rank a gene's motifs: most rows first, then higher DBD ratio.

    Parameters
    ----------
    spoke : Spoke
        The gene.
    limit : int, optional
        Number of motifs to keep.

    Returns
    -------
    list of Dot
        At most ``limit`` motifs.
    """
    ranked = sorted(spoke.dots, key=lambda d: (
        -d.rows, -(d.ratio if d.ratio is not None else float("-inf")), d.label))
    return ranked[:limit]


@dataclass
class Link:
    """A band between two nodes in adjacent columns.

    Parameters
    ----------
    layer : int
        Index of the source column; the target is in column ``layer + 1``.
    source, target : str
        Node names.
    value : int
        Distinct BLAST hits (or result rows in the fallback).
    """

    layer: int
    source: str
    target: str
    value: int


@dataclass
class Flow:
    """The data for the flow chart.

    Parameters
    ----------
    titles : list of str
        Column titles.
    layers : list of list of str
        Node names per column. The first column is already in display order.
    links : list of Link
        Bands between adjacent columns.
    labels : dict of str to str
        Display text for motif nodes, which are named by Motif Matrix ID (or Motif
        Name without one): the Motif Name, plus the ID if two shown motifs share a
        name.
    fallback : bool
        ``True`` if bands count result rows because BLAST hit IDs are unavailable.
    species : bool
        ``True`` if the first column is the query species, else it is the gene.
    """

    titles: list
    layers: list
    links: list
    labels: dict = field(default_factory=dict)
    fallback: bool = False
    species: bool = False


def flow_links(bundle):
    """Count how motif rows flow from species or gene, to DBD family, to motif.

    Parameters
    ----------
    bundle : Bundle
        The loaded run.

    Returns
    -------
    Flow
        Link values are distinct ``(Gene, BLAST Hit ID)`` pairs, since one hit can
        feed several bands. Without ``results_full.csv`` (or its BLAST Hit ID
        column, or if it does not line up with ``results.csv``) result rows are
        counted and ``fallback`` is set. The ten motifs with the most rows get
        their own node, named by key; all others go into ``other motifs``.
    """
    genes = gene_order(bundle)
    inferable = species_inferable(genes)
    aligned = aligned_full_rows(bundle)
    hit_based = aligned is not None and _has_hit_ids(bundle)
    entries = []  # (gene, family, key, label, token)
    for position, compact in enumerate(bundle.results):
        full = aligned[position] if aligned else None
        key = _motif_key(compact, full)
        if not key:
            continue
        source = full if hit_based else compact
        gene = _text(source, "Gene")
        family = _text(source, QUERY_PFAM_COLUMN) or NO_DBD
        hit = _text(full, BLAST_HIT_COLUMN) if hit_based else ""
        token = (gene, hit) if hit else (gene, f"#row{position}")
        entries.append((gene, family, key, _motif_label(compact, key), token))
    counts = {}
    labels = {}
    for _, _, key, label, _ in entries:
        counts[key] = counts.get(key, 0) + 1
        labels.setdefault(key, label)
    ranked = sorted(counts, key=lambda k: (-counts[k], labels[k], k))
    top = set(ranked[:TOP_MOTIFS])
    shown = [labels[k] for k in ranked[:TOP_MOTIFS]]
    node_labels = {k: (labels[k] if shown.count(labels[k]) == 1 else f"{labels[k]} ({k})")
                   for k in top}
    first = {}
    second = {}
    for gene, family, key, label, token in entries:
        origin = infer_species(gene) if inferable else gene
        motif = key if key in top else OTHER_MOTIFS
        first.setdefault((origin, family), set()).add(token)
        second.setdefault((family, motif), set()).add(token)
    links = [Link(0, a, b, len(t)) for (a, b), t in first.items()]
    links += [Link(1, a, b, len(t)) for (a, b), t in second.items()]
    if inferable:
        present = {link.source for link in links if link.layer == 0}
        column = [s for s in SPECIES_ORDER if s in present]
    else:
        present = {link.source for link in links if link.layer == 0}
        column = [g for g in genes if g in present]
    families = []
    motifs = []
    for link in links:
        if link.layer == 0 and link.target not in families:
            families.append(link.target)
        if link.layer == 1 and link.target not in motifs:
            motifs.append(link.target)
    return Flow(
        titles=["Species" if inferable else "Gene", "DBD family", "Motif"],
        layers=[column, families, motifs], links=links, labels=node_labels,
        fallback=not hit_based, species=inferable)


@dataclass
class LedgerRow:
    """Per-gene counts.

    Parameters
    ----------
    gene : str
        Gene name.
    species : str or None
        Inferred species, or ``None`` if species cannot be inferred.
    rows : int
        Number of ``results.csv`` rows for the gene.
    hits, dbd, identity, motif : int or None
        Distinct BLAST hits overall, with a Hit Pfam domain, at or above the
        identity threshold, and with a motif. ``None`` without stage data.
    """

    gene: str
    species: object
    rows: int
    hits: object = None
    dbd: object = None
    identity: object = None
    motif: object = None


@dataclass
class Ledger:
    """The per-gene ledger.

    Parameters
    ----------
    rows : list of LedgerRow
        One row per gene, in gene order.
    stages : bool
        ``True`` if per-stage hit counts are available.
    threshold : float or None
        Identity threshold in percent, or ``None`` if the run does not record it.
    species : bool
        ``True`` if species are inferred and shown.
    notes : list of str
        Explanations for columns that are left out.
    """

    rows: list
    stages: bool
    threshold: object
    species: bool
    notes: list = field(default_factory=list)


def identity_threshold_percent(bundle):
    """Return the run's identity threshold as a percent, or ``None``.

    Parameters
    ----------
    bundle : Bundle
        The loaded run.

    Returns
    -------
    float or None
        ``settings.identity_threshold_ratio`` times 100, or ``None`` if it is
        missing or not a number between 0 and 1.
    """
    settings = bundle.metadata.get("settings")
    value = settings.get("identity_threshold_ratio") if isinstance(settings, dict) else None
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return None
    number = parse_number(value)
    if number is None or not 0 <= number <= 1:
        return None
    return round(number * 100, 6)


def gene_ledger(bundle):
    """Count BLAST hits that reach each stage, per gene.

    Parameters
    ----------
    bundle : Bundle
        The loaded run.

    Returns
    -------
    Ledger
        One row per gene in gene order. Counts are distinct BLAST Hit IDs from
        ``results_full.csv``. Without that file, or its BLAST Hit ID column, only
        the row counts are filled in and a note says so. Without the identity
        threshold setting, the threshold column is left out with a note.
    """
    genes = gene_order(bundle)
    inferable = species_inferable(genes)
    rows_per_gene = {g: 0 for g in genes}
    for row in bundle.results:
        gene = _text(row, "Gene")
        if gene in rows_per_gene:
            rows_per_gene[gene] += 1
    stages = _has_hit_ids(bundle)
    threshold = identity_threshold_percent(bundle)
    notes = []
    sets = {g: ([set(), set(), set(), set()]) for g in genes}
    if stages:
        for row in bundle.full_rows:
            gene = _text(row, "Gene")
            hit = _text(row, BLAST_HIT_COLUMN)
            if gene not in sets or not hit:
                continue
            hits, dbd, identity, motif = sets[gene]
            hits.add(hit)
            if _text(row, HIT_PFAM_COLUMN):
                dbd.add(hit)
            value = parse_number(row.get(GLOBAL_IDENTITY_COLUMN))
            if threshold is not None and value is not None and value >= threshold:
                identity.add(hit)
            if _text(row, MATRIX_ID_COLUMN):
                motif.add(hit)
        if threshold is None:
            notes.append("The run's metadata has no identity threshold, so the identity "
                         "column is left out.")
    else:
        notes.append("results_full.csv is missing or has no BLAST Hit ID column, so "
                     "per-stage counts are unavailable.")
    rows = []
    for gene in genes:
        counts = [len(s) for s in sets[gene]] if stages else [None] * 4
        rows.append(LedgerRow(gene, infer_species(gene) if inferable else None,
                              rows_per_gene[gene], *counts))
    return Ledger(rows=rows, stages=stages, threshold=threshold, species=inferable,
                  notes=notes)


def total_motif_rows(bundle):
    """Return the number of rows in ``results.csv``.

    Parameters
    ----------
    bundle : Bundle
        The loaded run.

    Returns
    -------
    int
        The row count shown at the centre of the wheel.
    """
    return len(bundle.results)


def any_below_inner(spokes):
    """Return whether any motif's best ratio is below the wheel's inner circle.

    Parameters
    ----------
    spokes : list of Spoke
        The wheel's genes.

    Returns
    -------
    bool
        ``True`` if a ratio under 0.4 will be drawn clamped to the inner circle.
    """
    return any(d.ratio is not None and d.ratio < INNER_RATIO
               for s in spokes for d in s.dots)
