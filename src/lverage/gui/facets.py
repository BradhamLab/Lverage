"""Filters, facet counts and histograms for the All Results "Facet rail" (no streamlit).

The rail lists a column's values as checkboxes with row counts. A facet's counts come
from the rows that pass every OTHER active filter, so ticking a value never hides the
alternatives it could be swapped for.
"""

from collections import Counter
from dataclasses import dataclass, field
from html import escape

from .bundle import NONE_LABEL, facet_value, filter_numeric, filter_rows, parse_number

HIST_BINS = 20
HIST_HEIGHT = 34
TOP_OPTIONS = 10
# Short names for the filter chips.
CHIP_NAMES = {"Global Alignment Identity Percent": "global",
              "BLAST Identity Percent": "BLAST id",
              "JASPAR Tool DBD Identity Ratio": "JASPAR IR",
              "BLAST E-value": "E-value"}
GENE_FACET, SPECIES_FACET, PFAM_FACET = "gene", "species", "pfam"
SPECIES_COLUMN = "Ortholog Species"
PFAM_COLUMN = "Hit Pfam Name"
FACETS = ((GENE_FACET, "GENE · ROWS", "Gene"),
          (SPECIES_FACET, "ORTHOLOG SPECIES", SPECIES_COLUMN),
          (PFAM_FACET, "HIT PFAM", PFAM_COLUMN))


@dataclass
class FilterSpec:
    """Everything the All Results filters can select.

    Parameters
    ----------
    genes, species, pfams : set of str
        Ticked facet values; empty means no filter.
    column : str or None
        The column the search text looks in; ``None`` is every column.
    text : str
        Search text.
    motif_only : bool
        Keep only rows with a motif.
    motif_column : str
        The column that must be non-blank for a row to have a motif.
    nicknames : dict
        Nickname by gene, so a search also matches nicknames.
    ranges, extents : dict
        Chosen and full ``(low, high)`` range per numeric column.
    evalue_column : str or None
        The column limited only from above.
    evalue_max, evalue_extent : float or None
        The chosen limit and the column's largest value.
    circos_rows : set of int or None
        Row indices behind the circos selection; ``None`` for no such filter.
    """

    genes: set = field(default_factory=set)
    species: set = field(default_factory=set)
    pfams: set = field(default_factory=set)
    column: object = None
    text: str = ""
    motif_only: bool = True
    motif_column: str = "Motif PFM JSON"
    nicknames: dict = field(default_factory=dict)
    ranges: dict = field(default_factory=dict)
    extents: dict = field(default_factory=dict)
    evalue_column: object = None
    evalue_max: object = None
    evalue_extent: object = None
    circos_rows: object = None


def apply_filters(rows, spec, skip=None):
    """Return the indices of the rows that pass the filters.

    Parameters
    ----------
    rows : list of dict
        Table rows.
    spec : FilterSpec
        The filters.
    skip : str, optional
        A facet (``"gene"``, ``"species"`` or ``"pfam"``) whose own filter is left
        out, to count the alternatives to its ticked values.

    Returns
    -------
    list of int
        Indices into ``rows``, in order.
    """
    indices = filter_rows(
        rows, genes=None if skip == GENE_FACET else spec.genes, column=spec.column,
        text=spec.text, motif_only=spec.motif_only, motif_column=spec.motif_column,
        nicknames=spec.nicknames,
        species=None if skip == SPECIES_FACET else spec.species, species_column=SPECIES_COLUMN,
        pfams=None if skip == PFAM_FACET else spec.pfams, pfam_column=PFAM_COLUMN)
    if spec.circos_rows is not None:
        indices = [i for i in indices if i in spec.circos_rows]
    if spec.ranges or spec.evalue_column:
        indices = filter_numeric(rows, indices, spec.ranges, spec.extents,
                                 max_column=spec.evalue_column, max_value=spec.evalue_max,
                                 max_extent=spec.evalue_extent)
    return indices


def facet_values(rows, column):
    """Return every distinct value of a column (blank cells as ``(none)``), sorted."""
    return sorted({facet_value(r, column) for r in rows}, key=lambda v: (v == NONE_LABEL,
                                                                          v.casefold(), v))


def facet_options(rows, indices, column, selected=()):
    """Return a facet's values with their row counts, most rows first.

    Parameters
    ----------
    rows : list of dict
        Table rows.
    indices : sequence of int
        The rows that pass every other filter.
    column : str
        The facet column.
    selected : collection of str, optional
        Ticked values, always listed, with a count of 0 when no row matches.

    Returns
    -------
    list of tuple
        ``(value, count)``, by descending count then name (``(none)`` last among
        ties).
    """
    counts = Counter(facet_value(rows[i], column) for i in indices)
    for value in selected:
        counts.setdefault(value, 0)
    return sorted(counts.items(), key=lambda kv: (-kv[1], kv[0] == NONE_LABEL,
                                                  kv[0].casefold(), kv[0]))


def visible_options(options, selected, expanded=False, top=TOP_OPTIONS):
    """Choose the options to list: the top ones, and every ticked one.

    Parameters
    ----------
    options : list of tuple
        From ``facet_options``.
    selected : collection of str
        Ticked values, which stay visible even when they are not in the top.
    expanded : bool, optional
        List everything.
    top : int, optional
        How many of the largest to list when not expanded.

    Returns
    -------
    tuple of (list of tuple, int)
        The options to list, in order, and how many are folded away.
    """
    if expanded or len(options) <= top:
        return list(options), 0
    shown = [o for k, o in enumerate(options) if k < top or o[0] in selected]
    return shown, len(options) - len(shown)


def bar_percent(count, maximum):
    """Return a count as a percentage of the largest count (0 to 100)."""
    return 0.0 if not maximum or count <= 0 else min(100.0, 100.0 * count / maximum)


def facet_row_html(count, maximum):
    """Return the faint bar and right-aligned count drawn behind a facet's checkbox."""
    return (f'<div class="lv-fbar" style="width:{bar_percent(count, maximum):.1f}%"></div>'
            f'<span class="lv-fcount">{int(count):,}</span>')


def histogram_bins(values, low, high, bins=HIST_BINS):
    """Count values into equal-width bins between two limits.

    Parameters
    ----------
    values : iterable of float
        The values; ``None`` and non-finite values are ignored.
    low, high : float
        The range split into bins; values outside are ignored.
    bins : int, optional
        Number of bins.

    Returns
    -------
    list of int
        One count per bin. With no values the counts are all 0; if ``high <= low``
        (all values equal) they all go to the middle bin.
    """
    counts = [0] * bins
    for value in values:
        number = parse_number(value) if not isinstance(value, (int, float)) else value
        if number is None or number != number or number < low or number > high:
            continue
        if not high > low:
            counts[bins // 2] += 1
        else:
            counts[min(bins - 1, int((number - low) / (high - low) * bins))] += 1
    return counts


def bin_in_range(position, low, high, chosen, bins=HIST_BINS):
    """Return whether histogram bin ``position`` overlaps the chosen ``(low, high)`` range."""
    if chosen is None or not high > low:
        return True
    width = (high - low) / bins
    start = low + position * width
    end = start + width
    if chosen[0] >= chosen[1]:
        # A single chosen value sits in one bin: [start, end), the last bin also keeps ``high``.
        return start <= chosen[0] < end or (position == bins - 1 and chosen[0] == high)
    # Touching an edge is not overlapping: the bin must share some of the open range.
    return end > chosen[0] and start < chosen[1]


def histogram_svg(counts, low, high, chosen, primary, muted, height=HIST_HEIGHT):
    """Draw a small histogram as inline SVG with no axes.

    Parameters
    ----------
    counts : list of int
        Bin counts from ``histogram_bins``.
    low, high : float
        The range the bins cover.
    chosen : tuple of float or None
        The chosen ``(low, high)``; bars inside it use ``primary``, others ``muted``.
    primary, muted : str
        Bar colours.
    height : int, optional
        Height in pixels.

    Returns
    -------
    str
        An ``<svg>`` element that fills the width of its container.
    """
    bins = len(counts)
    top = max(counts) if counts and max(counts) else 1
    bars = []
    for k, count in enumerate(counts):
        tall = 0.0 if not count else max(1.5, (height - 2) * count / top)
        colour = primary if bin_in_range(k, low, high, chosen, bins) else muted
        bars.append(f'<rect x="{k * 10 + 0.5}" y="{height - tall:.2f}" width="9" '
                    f'height="{tall:.2f}" fill="{escape(colour)}"/>')
    return (f'<svg class="lv-hist" viewBox="0 0 {bins * 10} {height}" width="100%" '
            f'height="{height}" preserveAspectRatio="none" role="img" '
            f'aria-label="Distribution of the values">' + "".join(bars) + "</svg>")


def number_text(value):
    """Format a number for the rail and the chips: at most four significant digits."""
    return f"{value:.4g}"


_number = number_text


def range_chip_text(column, chosen, extent):
    """Return chip text for a narrowed range, such as ``global ≥ 70%``, or ``None``.

    Parameters
    ----------
    column : str
        The numeric column.
    chosen, extent : tuple of float
        The chosen and the full ``(low, high)``.

    Returns
    -------
    str or None
        ``None`` when the range is not narrower than the full extent.
    """
    name = CHIP_NAMES.get(column, column)
    unit = "%" if column.endswith("Percent") else ""
    raised = chosen[0] > extent[0] + 1e-9
    lowered = chosen[1] < extent[1] - 1e-9
    if raised and lowered:
        return f"{name} {_number(chosen[0])}–{_number(chosen[1])}{unit}"
    if raised:
        return f"{name} ≥ {_number(chosen[0])}{unit}"
    if lowered:
        return f"{name} ≤ {_number(chosen[1])}{unit}"
    return None


def filter_chips(spec, display=None):
    """List the active filters as removable chips.

    Parameters
    ----------
    spec : FilterSpec
        The filters.
    display : callable, optional
        Maps a gene to the name shown (its nickname if it has one).

    Returns
    -------
    list of tuple
        ``(kind, value, text)`` per chip, where ``kind`` is ``gene``, ``species``,
        ``pfam``, ``range``, ``evalue`` or ``search`` and ``value`` identifies what
        to clear (the facet value or the column; ``""`` for search and E-value).
    """
    show = display or (lambda gene: gene)
    chips = [(GENE_FACET, g, f"gene: {show(g)}") for g in sorted(spec.genes)]
    chips += [(SPECIES_FACET, s, f"species: {s}") for s in sorted(spec.species)]
    chips += [(PFAM_FACET, p, f"pfam: {p}") for p in sorted(spec.pfams)]
    for column, chosen in spec.ranges.items():
        extent = spec.extents.get(column)
        text = range_chip_text(column, chosen, extent) if extent else None
        if text:
            chips.append(("range", column, text))
    if (spec.evalue_column and spec.evalue_max is not None and spec.evalue_extent is not None
            and spec.evalue_max < spec.evalue_extent):
        chips.append(("evalue", "", f"E-value ≤ {_number(spec.evalue_max)}"))
    if spec.text.strip():
        chips.append(("search", "", f"search: {spec.text.strip()}"))
    return chips


RESULTS_CSS = """
.st-key-lv-results [data-testid="stSliderThumbValue"] { display: none; }
.st-key-lv-results .lv-rail-h { font-size: 0.72rem; font-weight: 700; letter-spacing: 0.08em;
  margin: 0.4rem 0 0.1rem; opacity: 0.75; }
.st-key-lv-results .lv-rail-note { font-size: 0.78rem; opacity: 0.7; margin: 0.5rem 0 0; }
.st-key-lv-results .lv-big { font-size: 1.9rem; font-weight: 700; line-height: 1.1; }
.st-key-lv-results .lv-sel-n { font-size: 0.72rem; font-weight: 700; letter-spacing: 0.08em;
  opacity: 0.75; margin: 0; }
.st-key-lv-results .lv-sel-name { font-size: 1.5rem; font-weight: 700; line-height: 1.2; margin: 0; }
.st-key-lv-results .lv-sel-sub { font-size: 0.85rem; opacity: 0.75; margin: 0 0 0.5rem; }
.st-key-lv-results .lv-rangehead { display: flex; justify-content: space-between; gap: 0.5rem;
  font-size: 0.78rem; margin-top: 0.4rem; }
.st-key-lv-results .lv-rangehead b { white-space: nowrap; }
.st-key-lv-results .lv-rangehead b { font-variant-numeric: tabular-nums; font-weight: 600; }
.st-key-lv-results .lv-rangefoot { display: flex; justify-content: space-between;
  font-size: 0.75rem; opacity: 0.75; font-variant-numeric: tabular-nums; margin-top: -0.6rem; }
.st-key-lv-results .lv-hist { display: block; margin-top: 0.15rem; }
.st-key-lv-results [class*="st-key-lv-flist"] { gap: 3px; }
.st-key-lv-results [class*="st-key-lv-frow"] { position: relative; gap: 0; min-height: 1.7rem;
  justify-content: center; }
.st-key-lv-results [class*="st-key-lv-frow"] > div:has(.lv-fbar) { position: absolute;
  inset: 0; pointer-events: none; z-index: 0; }
.st-key-lv-results [class*="st-key-lv-frow"] > div:has(.lv-fbar) [data-testid="stMarkdownContainer"],
.st-key-lv-results [class*="st-key-lv-frow"] > div:has(.lv-fbar) [data-testid="stMarkdownContainer"] > div,
.st-key-lv-results [class*="st-key-lv-frow"] > div:has(.lv-fbar) p { height: 100%; margin: 0; }
.st-key-lv-results .lv-fbar { position: absolute; left: 0; top: 2px; bottom: 2px; border-radius: 3px;
  background: color-mix(in srgb, var(--lv-primary) 16%, transparent); }
.st-key-lv-results .lv-fcount { position: absolute; right: 6px; top: 50%; transform: translateY(-50%);
  font-size: 0.8rem; font-variant-numeric: tabular-nums; opacity: 0.8; }
.st-key-lv-results [class*="st-key-lv-frow"] [data-testid="stCheckbox"] { position: relative;
  z-index: 1; padding-left: 4px; }
.st-key-lv-results [class*="st-key-lv-frow"] [data-testid="stCheckbox"] p {
  font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace; font-size: 0.82rem; }
.st-key-lv-results [class*="st-key-lv-chip"] button { min-height: 0; padding: 0.1rem 0.6rem;
  border-radius: 999px; font-size: 0.8rem;
  background: color-mix(in srgb, var(--lv-primary) 14%, transparent);
  border: 1px solid color-mix(in srgb, var(--lv-primary) 45%, transparent); }
.st-key-lv-results [class*="st-key-lv-chip"] button p { font-size: 0.8rem; }
.st-key-lv-results .st-key-lv-headrow { flex-direction: row; flex-wrap: wrap; align-items: center;
  gap: 0.4rem 0.5rem; }
.st-key-lv-results .st-key-lv-headrow > div { width: auto; flex: 0 0 auto; }
.st-key-lv-results .st-key-lv-headrow > [data-testid="stLayoutWrapper"]:has(.st-key-lv-dl) {
  margin-left: auto; width: auto; flex: 0 0 auto; }
.st-key-lv-results .st-key-lv-dl { flex-direction: row; width: auto; gap: 0.4rem; }
.st-key-lv-results .st-key-lv-dl > div { width: auto; }
.st-key-lv-results .st-key-lv-rail { border-right: 1px solid color-mix(in srgb, currentColor 18%, transparent);
  padding-right: 0.9rem; }
.st-key-lv-results .st-key-lv-side { border-left: 1px solid color-mix(in srgb, currentColor 18%, transparent);
  padding-left: 0.9rem; }
@media (max-width: 1100px) {
  .st-key-lv-results .st-key-lv-cols > [data-testid="stLayoutWrapper"] > [data-testid="stHorizontalBlock"] {
    flex-wrap: wrap; }
  .st-key-lv-results .st-key-lv-cols > [data-testid="stLayoutWrapper"] > [data-testid="stHorizontalBlock"] > [data-testid="stColumn"] {
    flex: 1 1 100% !important; width: 100% !important; min-width: 100% !important; }
  .st-key-lv-results .st-key-lv-rail { border-right: 0; padding-right: 0;
    border-bottom: 1px solid color-mix(in srgb, currentColor 18%, transparent); padding-bottom: 0.8rem; }
  .st-key-lv-results .st-key-lv-side { border-left: 0; padding-left: 0;
    border-top: 1px solid color-mix(in srgb, currentColor 18%, transparent); padding-top: 0.8rem; }
}
"""


def results_css(primary):
    """Return the ``<style>`` element for the All Results tab.

    Every rule is under ``.st-key-lv-results``, so no other tab changes.

    Parameters
    ----------
    primary : str
        The theme's primary colour, used for the bars.

    Returns
    -------
    str
        One ``<style>`` element.
    """
    return f"<style>.st-key-lv-results {{ --lv-primary: {escape(primary)}; }}{RESULTS_CSS}</style>"
