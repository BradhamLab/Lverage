"""Data shaping for the circos plot: query genes linked to their predicted motifs.

This module imports neither streamlit nor pandas, so it can be tested without the gui
extra. The plot itself is drawn in the browser by ``circos_component``; this module
builds the JSON it draws from and turns a click on the plot back into result rows.
"""

import json

import numpy as np

from ..gene_nicknames import display_name
from .bundle import BASES, MATRIX_ID_COLUMN, PFM_COLUMN, parse_number, parse_pfm
from .overview import (
    DEFAULT_SPECIES, SPECIES_PREFIXES, gene_order, identity_threshold_percent, infer_species)

# Species drawn on the plot, in this order. Colours follow this order.
ORG_ORDER = ("human", "mouse", "frog", "fly")
# Display names for the query species inferred from the gene-name prefix.
SPECIES_NAMES = {"human": "Homo sapiens", "mouse": "Mus musculus",
                 "frog": "Xenopus sp.", "fly": "Drosophila melanogaster"}
DEFAULT_THRESHOLD = 70.0
UNCLASSIFIED = "Unclassified"
# Ribbon keys join a left and a right node id with this character.
RIBBON_SEP = "|"

GENE = "Gene"
ORF = "ORF ID"
HIT_ID = "BLAST Hit ID"
ACCESSION = "BLAST Accession"
DESCRIPTION = "BLAST Description"
ORTHOLOG_SPECIES = "Ortholog Species"
GLOBAL_IDENTITY = "Global Alignment Identity Percent"
BLAST_IDENTITY = "BLAST Identity Percent"
COVERAGE = "Query Coverage Percent"
RATIO = "JASPAR Tool DBD Identity Ratio"
MOTIF_NAME = "Motif Name"
MOTIF_CLASS = "Motif Class"


def _text(row, column):
    return (row.get(column) or "").strip()


def _num(row, column):
    return parse_number(row.get(column))


def short_name(gene):
    """Return a gene name without its species prefix.

    Parameters
    ----------
    gene : str
        Gene name, such as ``mouse_Pax6``.

    Returns
    -------
    str
        The name after a known prefix (``Pax6``), else the name unchanged.
    """
    lowered = gene.lower()
    for prefix in SPECIES_PREFIXES:
        if lowered.startswith(prefix):
            return gene[len(prefix):]
    return gene


def family_of(gene):
    """Return the family a gene is grouped with: its unprefixed name in upper case.

    ``mouse_Pax6``, ``frog_pax6`` and ``PAX6`` share the family ``PAX6``. Orthologs
    with a different name (such as fly ``ey``) form their own family.
    """
    return short_name(gene).upper()


def motif_class(row):
    """Return a row's motif class, or ``Unclassified`` if it is blank."""
    return _text(row, MOTIF_CLASS) or UNCLASSIFIED


def _round(value, digits=1):
    return None if value is None else round(value, digits)


def _probabilities(pfm):
    """Return a PFM as a positions x ACGT array of probabilities."""
    counts = np.array([pfm.counts[b] for b in BASES], float).T
    return counts / counts.sum(1, keepdims=True)


def _smoothed(pfm):
    counts = np.array([pfm.counts[b] for b in BASES], float).T
    return (counts + 0.25) / (counts.sum(1, keepdims=True) + 1)


def _column_correlation(a, b):
    a = a - a.mean(1, keepdims=True)
    b = b - b.mean(1, keepdims=True)
    denominator = np.sqrt((a * a).sum(1) * (b * b).sum(1))
    with np.errstate(invalid="ignore", divide="ignore"):
        values = (a * b).sum(1) / denominator
    return np.nan_to_num(values)


def motif_similarity(a, b, min_overlap=5):
    """Return the best mean column correlation of two motifs over all offsets.

    Both strands of ``b`` are tried. Parameters are smoothed probability arrays
    (positions x ACGT).
    """
    best = -1.0
    overlap = min(min_overlap, len(a), len(b))
    for other in (b, b[::-1, ::-1]):
        for offset in range(-(len(other) - overlap), len(a) - overlap + 1):
            start, end = max(0, offset), min(len(a), offset + len(other))
            if end - start >= overlap:
                best = max(best, float(_column_correlation(
                    a[start:end], other[start - offset:end - offset]).mean()))
    return best


def _jaccard(a, b):
    return None if not a or not b else round(len(a & b) / len(a | b), 3)


def _set_similarity(first, second, smoothed, cache):
    first = [m for m in first if m in smoothed]
    second = [m for m in second if m in smoothed]
    if not first or not second:
        return None

    def sim(a, b):
        key = (a, b) if a <= b else (b, a)
        if key not in cache:
            cache[key] = motif_similarity(smoothed[key[0]], smoothed[key[1]])
        return cache[key]

    grid = np.array([[sim(a, b) for b in second] for a in first])
    return round(float(0.5 * (grid.max(1).mean() + grid.max(0).mean())), 3)


def circos_data(bundle):
    """Build the data the circos component draws.

    Parameters
    ----------
    bundle : Bundle
        The loaded run. Only ``results_full.csv`` is used. A gene's nickname (from
        ``bundle.gene_nicknames``) replaces its unprefixed name as the label on the
        plot; ids, families and species keep using the real gene name.

    Returns
    -------
    dict or None
        JSON-ready data (queries, motifs, links, matrices, concordance and species
        names), or ``None`` if the run has no ``results_full.csv``.
    """
    if not bundle.has_full:
        return None
    rows = bundle.full_rows
    nicknames = getattr(bundle, "gene_nicknames", None) or {}
    threshold = identity_threshold_percent(bundle) or DEFAULT_THRESHOLD
    hits = [r for r in rows if _text(r, MATRIX_ID_COLUMN) and _text(r, MOTIF_NAME)]
    genes = gene_order(bundle)

    by_gene = {}
    for row in rows:
        by_gene.setdefault(_text(row, GENE), []).append(row)

    orgs_present = {infer_species(g) for g in genes}
    orgs = [o for o in ORG_ORDER if o in orgs_present]
    orgs += sorted(orgs_present - set(orgs))
    families = list(dict.fromkeys(family_of(g) for g in genes))
    family_index = {f: i for i, f in enumerate(families)}

    queries = []
    for org in orgs:
        members = sorted((g for g in genes if infer_species(g) == org),
                         key=lambda g: (family_index[family_of(g)], g))
        for gene in members:
            gene_rows = by_gene.get(gene, [])
            orfs = {}
            for row in gene_rows:
                state = orfs.setdefault(_text(row, ORF), [False, False])
                state[0] |= bool(_text(row, HIT_ID))
                state[1] |= bool(_text(row, MOTIF_NAME))
            identities = [v for v in (_num(r, GLOBAL_IDENTITY) for r in gene_rows)
                          if v is not None]
            best = max(identities) if identities else None
            motif_names = {_text(r, MOTIF_NAME) for r in gene_rows if _text(r, MOTIF_NAME)}
            reason = None
            if not motif_names:
                if not gene_rows:
                    reason = "no rows in results_full.csv (see the Errors tab)"
                elif not any(_text(r, HIT_ID) for r in gene_rows):
                    reason = "no BLAST hit"
                elif best is not None:
                    reason = (f"best DBD identity {best:.1f}% is below the "
                              f"{threshold:g}% threshold")
                else:
                    reason = "no DBD alignment"
            # The plot shows the nickname where there is one; ``id``, ``family`` and the
            # species still come from the real gene name.
            short = nicknames.get(gene) or short_name(gene)
            queries.append(dict(
                id=gene, org=org, family=family_of(gene), short=short,
                label=f"{org} {short}",
                runs=dict(orfs=len(orfs), ok=sum(1 for h, m in orfs.values() if m),
                          nohit=sum(1 for h, m in orfs.values() if not h),
                          lowdbd=sum(1 for h, m in orfs.values() if h and not m),
                          hits=len({_text(r, ACCESSION) for r in gene_rows
                                    if _text(r, ACCESSION)}),
                          best=_round(best)),
                failed=not motif_names, reason=reason))
    query_rank = {g: i for i, g in enumerate(
        sorted(genes, key=lambda g: (family_index[family_of(g)], ORG_ORDER.index(
            infer_species(g)) if infer_species(g) in ORG_ORDER else len(ORG_ORDER), g)))}

    # Links: one per (gene, motif name), from its best-supporting row.
    groups = {}
    for row in hits:
        groups.setdefault((_text(row, GENE), _text(row, MOTIF_NAME)), []).append(row)

    def support(row):
        identity, ratio = _num(row, GLOBAL_IDENTITY), _num(row, RATIO)
        return (identity or 0) * (ratio or 0)

    links = []
    for (gene, name), group in groups.items():
        best_row = max(group, key=support)
        ratio = _num(best_row, RATIO)
        species = _text(best_row, ORTHOLOG_SPECIES)
        description = _text(best_row, DESCRIPTION)
        if species:
            description = description.replace(f"[{species}]", "").strip()
        links.append(dict(
            q=gene, m=name, ident=_round(_num(best_row, GLOBAL_IDENTITY)),
            jaspar=_round(None if ratio is None else ratio * 100),
            mid=_text(best_row, MATRIX_ID_COLUMN),
            mids=sorted({_text(r, MATRIX_ID_COLUMN) for r in group}),
            sp=species, blast=_round(_num(best_row, BLAST_IDENTITY)),
            cov=_round(_num(best_row, COVERAGE)), hit=description,
            k=len({_text(r, ACCESSION) or _text(r, HIT_ID) for r in group}) or 1,
            cls=motif_class(best_row)))

    # Motifs grouped by class; classes and motifs ordered by the first query using them.
    first_motif, first_class, class_of, ids_of = {}, {}, {}, {}
    for link in links:
        rank = query_rank.get(link["q"], len(query_rank))
        first_motif[link["m"]] = min(first_motif.get(link["m"], rank), rank)
        first_class[link["cls"]] = min(first_class.get(link["cls"], rank), rank)
        class_of.setdefault(link["m"], link["cls"])
    for row in hits:
        ids_of.setdefault(_text(row, MOTIF_NAME), set()).add(_text(row, MATRIX_ID_COLUMN))
    names = sorted(first_motif, key=lambda m: (first_class[class_of[m]], class_of[m],
                                               first_motif[m], m))
    motifs = [dict(name=m, cls=class_of[m], ids=sorted(ids_of[m])) for m in names]
    class_order = list(dict.fromkeys(class_of[m] for m in names))
    for link in links:
        link.pop("cls")

    # Matrices for the logos, and smoothed copies for motif similarity.
    matrices, smoothed = {}, {}
    for row in hits:
        mid = _text(row, MATRIX_ID_COLUMN)
        if mid in matrices:
            continue
        try:
            pfm = parse_pfm(row.get(PFM_COLUMN))
        except ValueError:
            pfm = None
        if pfm is None:
            continue
        matrices[mid] = dict(name=_text(row, MOTIF_NAME),
                             p=np.round(_probabilities(pfm), 3).tolist())
        smoothed[mid] = _smoothed(pfm)

    # Concordance of each ortholog with the human gene of its family.
    names_of, classes_of, mids_of = {}, {}, {}
    for row in hits:
        gene = _text(row, GENE)
        names_of.setdefault(gene, set()).add(_text(row, MOTIF_NAME))
        classes_of.setdefault(gene, set()).add(motif_class(row))
        mids_of.setdefault(gene, set()).add(_text(row, MATRIX_ID_COLUMN))
    vs_human, cache = {}, {}
    for family in families:
        members = [g for g in genes if family_of(g) == family]
        humans = [g for g in members if infer_species(g) == DEFAULT_SPECIES]
        if len(humans) != 1:
            continue
        human = humans[0]
        for gene in members:
            if gene == human:
                continue
            vs_human[gene] = dict(
                human=nicknames.get(human) or human,
                name=_jaccard(names_of.get(human, set()), names_of.get(gene, set())),
                cls=_jaccard(classes_of.get(human, set()), classes_of.get(gene, set())),
                pfm=_set_similarity(sorted(mids_of.get(human, ())),
                                    sorted(mids_of.get(gene, ())), smoothed, cache))

    return dict(queries=queries, motifs=motifs, classOrder=class_order, links=links,
                vsHuman=vs_human, orgs=orgs,
                species={o: SPECIES_NAMES.get(o, o) for o in orgs},
                matrices=matrices, threshold=threshold)


def data_json(data):
    """Serialise circos data compactly; NaN and infinity are not allowed."""
    return json.dumps(data, separators=(",", ":"), allow_nan=False)


def motif_classes(rows):
    """Map each motif name to its class, from rows that have both.

    Used to match class pins against ``results.csv``, which has no class column.
    """
    classes = {}
    for row in rows:
        name, cls = _text(row, MOTIF_NAME), _text(row, MOTIF_CLASS)
        if name and cls:
            classes.setdefault(name, cls)
    return classes


def _node_matches(node, row, classes):
    """Return whether a result row belongs to a circos node id."""
    kind, _, value = node.partition(":")
    if kind == "q":
        return _text(row, GENE) == value
    if kind == "L":
        return infer_species(_text(row, GENE)) == value
    if kind == "m":
        return _text(row, MOTIF_NAME) == value
    if kind == "R":
        name = _text(row, MOTIF_NAME)
        if not name:
            return False
        return (_text(row, MOTIF_CLASS) or classes.get(name) or UNCLASSIFIED) == value
    return False


def selection_indices(rows, pins, classes=None):
    """Return the indices of the rows behind a circos selection.

    Parameters
    ----------
    rows : list of dict
        Rows of ``results_full.csv``.
    pins : iterable of str
        Locked circos items: node ids ``q:<gene>``, ``L:<species>``, ``m:<motif>``,
        ``R:<class>``, or ribbon keys ``<left id>|<right id>``.
    classes : dict, optional
        Motif name to class, for rows without a ``Motif Class`` value (such as
        ``results.csv``); see ``motif_classes``.

    Returns
    -------
    list of int
        Indices, in file order, of rows matching any pin. A node pin matches rows
        of that gene, species, motif or class; a ribbon matches rows that satisfy
        both of its ends. Motif and class pins only match rows with a motif.
    """
    tests = []
    for pin in pins:
        if not isinstance(pin, str) or not pin:
            continue
        if RIBBON_SEP in pin:
            left, _, right = pin.partition(RIBBON_SEP)
            tests.append((left, right))
        else:
            tests.append((pin,))
    if not tests:
        return []
    classes = classes or {}
    return [i for i, row in enumerate(rows)
            if any(all(_node_matches(node, row, classes) for node in test)
                   for test in tests)]


def describe_pin(pin, nicknames=None):
    """Return a short human-readable label for a circos pin.

    Parameters
    ----------
    pin : str
        A node id (``q:gene``, ``L:species``, ``m:motif``, ``R:class``) or a ribbon key.
    nicknames : dict of str to str, optional
        Gene nicknames; a ``q:`` gene is shown by its nickname when it has one.

    Returns
    -------
    str
        For example ``gene Eyeless`` or ``species Homo sapiens → class bHLH``.
    """
    def one(node):
        kind, _, value = node.partition(":")
        if kind == "q":
            value = display_name(value, nicknames)
        return {"q": "gene", "L": "species", "m": "motif", "R": "class"}.get(
            kind, "item") + " " + value
    if RIBBON_SEP in pin:
        left, _, right = pin.partition(RIBBON_SEP)
        return f"{one(left)} → {one(right)}"
    return one(pin)
