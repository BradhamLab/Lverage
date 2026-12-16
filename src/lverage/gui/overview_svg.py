"""SVG and HTML markup for the overview figures (no streamlit, no pandas).

All text that comes from the data is escaped. The figures are inline SVG with a
``viewBox`` and ``width="100%"`` so they scale with their container, and use
``<title>`` elements for tooltips instead of scripts.
"""

import math

from .overview import (
    INNER_RATIO, OTHER_MOTIFS, SPECIES_ORDER, top_motifs)

FONT = "font-family=\"sans-serif\""
NUM_STYLE = "font-variant-numeric:tabular-nums"
_XMLNS = 'xmlns="http://www.w3.org/2000/svg"'


def esc(value):
    """Escape text for use in SVG or HTML text and attributes.

    Parameters
    ----------
    value : object
        Any value; converted with ``str``.

    Returns
    -------
    str
        The text with ``& < > " '`` escaped, and the characters Markdown reads as
        syntax (``$ ! [ ] * _`` and the backtick) written as character references.
        This is defence in depth: the figures are also wrapped in a ``<div>`` so
        Markdown does not parse their contents. A browser shows the same text.
    """
    text = str(value).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    for char in ('"', "'", "$", "!", "[", "]", "*", "_", "`"):
        text = text.replace(char, f"&#{ord(char)};")
    return text


def _clip(text, limit):
    text = " ".join(str(text).split())
    return text if len(text) <= limit else text[:limit - 1] + "…"


def _fmt(number):
    return f"{number:,}"


def _empty(message, palette):
    return (f'<div class="lv-fig"><svg {_XMLNS} viewBox="0 0 400 60" width="100%" role="img" '
            f'aria-label="{esc(message)}"><text x="200" y="35" text-anchor="middle" '
            f'font-size="15" fill="{palette["muted"]}" {FONT}>{esc(message)}</text>'
            "</svg></div>")


# ---------------------------------------------------------------- spoke wheel

_W, _H = 1040, 840
_CX, _CY = 520, 420
_R0, _R1 = 44, 200
_GAP_DEG = 6.0
_DOT_MIN, _DOT_MAX = 2.5, 9.0


def _radius(ratio):
    value = INNER_RATIO if ratio is None else min(max(ratio, INNER_RATIO), 1.0)
    return _R0 + (value - INNER_RATIO) / (1.0 - INNER_RATIO) * (_R1 - _R0)


def _point(radius, degrees):
    angle = math.radians(degrees)
    return _CX + radius * math.cos(angle), _CY + radius * math.sin(angle)


def _arc(radius, start, end):
    x0, y0 = _point(radius, start)
    x1, y1 = _point(radius, end)
    large = 1 if end - start > 180 else 0
    return f"M{x0:.2f},{y0:.2f} A{radius},{radius} 0 {large} 1 {x1:.2f},{y1:.2f}"


def wheel_svg(spokes, palette, *, total=None, names=None):
    """Draw the spoke wheel: one spoke per gene, one dot per distinct motif.

    Parameters
    ----------
    spokes : list of Spoke
        Genes with adjacent family groups, as from ``gene_spokes``.
    palette : dict
        Chart colours from ``theme.chart_palette``.
    total : int, optional
        The number shown at the centre; defaults to the sum of the genes' rows.
    names : mapping of str to str, optional
        Gene nicknames; a gene with one is labelled by it.

    Returns
    -------
    str
        An HTML ``<div>`` holding the ``<svg>``; a short message if there are no
        genes. Distance from the centre is the best JASPAR Tool DBD identity
        ratio (0.4 at the inner circle, 1.0 at the outer ring), dot area is the
        row count, and a gene with no motif gets a dashed grey stub.
    """
    if not spokes:
        return _empty("No genes in this run", palette)
    names = names or {}
    if total is None:
        total = sum(s.rows for s in spokes)
    species_on = any(s.species for s in spokes)
    groups = []
    for spoke in spokes:
        if groups and groups[-1][0] == spoke.family:
            groups[-1][1].append(spoke)
        else:
            groups.append((spoke.family, [spoke]))
    gap = _GAP_DEG if len(groups) > 1 else 0.0
    step = (360.0 - gap * len(groups)) / len(spokes)
    max_rows = max([d.rows for s in spokes for d in s.dots] or [1])
    out = [f'<div class="lv-fig"><svg {_XMLNS} viewBox="0 0 {_W} {_H}" width="100%" '
           'role="img" aria-label="Motifs per gene, one spoke per gene">']
    out.append(f'<title>Motifs per gene</title>')
    for ratio in (0.6, 0.8, 1.0):
        out.append(f'<circle cx="{_CX}" cy="{_CY}" r="{_radius(ratio):.2f}" fill="none" '
                   f'stroke="{palette["grid"]}" stroke-width="1"/>')
    out.append(f'<circle cx="{_CX}" cy="{_CY}" r="{_R0}" fill="none" '
               f'stroke="{palette["muted"]}" stroke-width="1.2"/>')
    angle = -90.0 + gap / 2
    for family, members in groups:
        arc_start = angle
        for spoke in members:
            mid = angle + step / 2
            colour = (palette["species"].get(spoke.species, palette["accent"])
                      if spoke.species else palette["accent"])
            out.append(f"<g>")
            if spoke.dots:
                x0, y0 = _point(_R0, mid)
                x1, y1 = _point(_R1, mid)
                out.append(f'<line x1="{x0:.2f}" y1="{y0:.2f}" x2="{x1:.2f}" y2="{y1:.2f}" '
                           f'stroke="{colour}" stroke-width="1" opacity="0.55"/>')
                for dot in sorted(spoke.dots, key=lambda d: -d.rows):
                    x, y = _point(_radius(dot.ratio), mid)
                    r = max(_DOT_MIN, _DOT_MAX * math.sqrt(dot.rows / max_rows))
                    ratio = "n/a" if dot.ratio is None else f"{dot.ratio:.2f}"
                    tip = f"{names.get(spoke.gene, spoke.gene)} · {dot.label} · {ratio} · {dot.rows} rows"
                    out.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r:.2f}" fill="{colour}" '
                               f'fill-opacity="0.8" stroke="{palette["bg"]}" '
                               f'stroke-width="0.8"><title>{esc(tip)}</title></circle>')
            else:
                x0, y0 = _point(_R0, mid)
                x1, y1 = _point(_R0 + 22, mid)
                out.append(f'<line class="stub" x1="{x0:.2f}" y1="{y0:.2f}" x2="{x1:.2f}" '
                           f'y2="{y1:.2f}" stroke="{palette["muted"]}" stroke-width="1.5" '
                           f'stroke-dasharray="3 3"><title>{esc(names.get(spoke.gene, spoke.gene))} · no motif'
                           "</title></line>")
            lx, ly = _point(_R1 + 14, mid)
            flip = math.cos(math.radians(mid)) < 0
            rotation = (mid + 180 if flip else mid) % 360
            out.append(
                f'<text transform="translate({lx:.2f},{ly:.2f}) rotate({rotation:.2f})" '
                f'dy="0.35em" text-anchor="{"end" if flip else "start"}" font-size="14" '
                f'fill="{palette["text"] if spoke.dots else palette["muted"]}" {FONT}>'
                f'{esc(_clip(names.get(spoke.gene, spoke.gene), 18))}'
                f'<title>{esc(names.get(spoke.gene, spoke.gene))}</title></text>')
            out.append("</g>")
            angle += step
        arc_end = angle
        arc_r = _R1 + 118
        out.append(f'<path d="{_arc(arc_r, arc_start, arc_end)}" fill="none" '
                   f'stroke="{palette["muted"]}" stroke-width="2.5" stroke-linecap="butt">'
                   f'<title>{esc(family)}</title></path>')
        mid = (arc_start + arc_end) / 2
        tx, ty = _point(arc_r + 12, mid)
        cos = math.cos(math.radians(mid))
        anchor = "middle" if abs(cos) < 0.2 else ("start" if cos > 0 else "end")
        dy = "0.9em" if math.sin(math.radians(mid)) > 0.9 else "0.35em"
        if math.sin(math.radians(mid)) < -0.9:
            dy = "-0.2em"
        out.append(f'<text x="{tx:.2f}" y="{ty:.2f}" dy="{dy}" text-anchor="{anchor}" '
                   f'font-size="15" font-weight="600" fill="{palette["text"]}" {FONT}>'
                   f'{esc(_clip(family, 26))}<title>{esc(family)}</title></text>')
        angle += gap
    for ratio in (INNER_RATIO, 0.6, 0.8, 1.0):
        x, y = _point(_radius(ratio), -90.0 + gap / 2 - 1.0)
        out.append(f'<text x="{x:.2f}" y="{y:.2f}" text-anchor="middle" font-size="11" '
                   f'fill="{palette["muted"]}" stroke="{palette["bg"]}" stroke-width="3" '
                   f'paint-order="stroke" {FONT} style="{NUM_STYLE}">{ratio:.1f}</text>')
    out.append(f'<text x="{_CX}" y="{_CY + 2}" text-anchor="middle" font-size="22" '
               f'font-weight="600" fill="{palette["text"]}" {FONT} '
               f'style="{NUM_STYLE}">{esc(_fmt(total))}</text>')
    out.append(f'<text x="{_CX}" y="{_CY + 20}" text-anchor="middle" font-size="11" '
               f'fill="{palette["muted"]}" {FONT}>motif rows</text>')
    if species_on:
        present = {s.species for s in spokes if s.species}
        y = 28
        for name in [n for n in SPECIES_ORDER if n in present]:
            out.append(f'<circle cx="26" cy="{y - 4}" r="6" fill="{palette["species"][name]}"/>'
                       f'<text x="40" y="{y}" font-size="14" fill="{palette["text"]}" '
                       f'{FONT}>{esc(name)}</text>')
            y += 22
    out.append("</svg></div>")
    return "".join(out)


# ------------------------------------------------------------------ flow chart

_FW, _FPAD_L, _FPAD_R, _FNODE = 900, 120, 200, 12
_FTOP, _FBOTTOM, _FGAP, _FMIN = 28, 14, 6, 3
_FUNIT_H = 460
_FLABEL_GAP = 14


def _sorted_layer(names, totals, keep_first):
    if keep_first:
        return list(names)
    return sorted(names, key=lambda n: (n == OTHER_MOTIFS, -totals[n], n))


def flow_svg(flow, palette, nicknames=None):
    """Draw the three-column flow chart as a Sankey diagram.

    Parameters
    ----------
    flow : Flow
        Nodes and links from ``flow_links``.
    palette : dict
        Chart colours from ``theme.chart_palette``.
    nicknames : mapping of str to str, optional
        Gene nicknames, used for first-column nodes that are genes.

    Returns
    -------
    str
        An HTML ``<div>`` holding the ``<svg>``, or a short message if there are no
        motif rows. The second and third columns are sorted by total, largest
        first, with ``other motifs`` last. Bands take the colour of their source
        species, or one colour when the first column is the gene.
    """
    if not flow.links:
        return _empty("No motifs in this run", palette)
    layers = len(flow.layers)
    outgoing = [{} for _ in range(layers)]
    incoming = [{} for _ in range(layers)]
    for link in flow.links:
        outgoing[link.layer][link.source] = outgoing[link.layer].get(link.source, 0) + link.value
        incoming[link.layer + 1][link.target] = (
            incoming[link.layer + 1].get(link.target, 0) + link.value)
    totals = []
    for i in range(layers):
        names = flow.layers[i]
        totals.append({n: max(outgoing[i].get(n, 0), incoming[i].get(n, 0)) for n in names})
    order = [_sorted_layer(flow.layers[i], totals[i], keep_first=(i == 0))
             for i in range(layers)]
    plot_h = _FUNIT_H
    scale = min((plot_h - _FGAP * (len(order[i]) - 1)) / max(1, sum(totals[i].values()))
                for i in range(layers))
    heights = [{n: max(_FMIN, totals[i][n] * scale) for n in order[i]} for i in range(layers)]
    content = max(sum(h.values()) + _FGAP * (len(h) - 1) for h in heights)
    height = int(content + _FTOP + _FBOTTOM)
    usable = _FW - _FPAD_L - _FPAD_R - _FNODE
    xs = [_FPAD_L + i * usable / (layers - 1) for i in range(layers)]
    top = {}
    for i in range(layers):
        y = _FTOP + (content - (sum(heights[i].values())
                                + _FGAP * (len(heights[i]) - 1))) / 2
        for n in order[i]:
            top[(i, n)] = y
            y += heights[i][n] + _FGAP
    label_y = {}
    for i in range(layers):
        previous = float("-inf")
        for n in order[i]:
            wanted = top[(i, n)] + heights[i][n] / 2
            label_y[(i, n)] = max(wanted, previous + _FLABEL_GAP)
            previous = label_y[(i, n)]
    height = int(max(height, max(label_y.values()) + _FLABEL_GAP + _FBOTTOM))
    position = {(i, n): k for i in range(layers) for k, n in enumerate(order[i])}
    out_cursor = {}
    in_cursor = {}
    out = [f'<div class="lv-fig"><svg {_XMLNS} viewBox="0 0 {_FW} {height}" width="100%" '
           'role="img" aria-label="Flow from query to DBD family to motif">']
    out.append("<title>Flow of motif rows</title>")
    bands = []
    ordered = sorted(flow.links, key=lambda k: (k.layer, position[(k.layer, k.source)],
                                                position[(k.layer + 1, k.target)]))
    by_target = sorted(flow.links, key=lambda k: (k.layer + 1, position[(k.layer + 1, k.target)],
                                                  position[(k.layer, k.source)]))
    in_offset = {}
    for link in by_target:
        key = (link.layer + 1, link.target)
        in_offset[(link.layer, link.source, link.target)] = in_cursor.get(key, 0.0)
        in_cursor[key] = in_cursor.get(key, 0.0) + link.value * scale
    for link in ordered:
        skey = (link.layer, link.source)
        tkey = (link.layer + 1, link.target)
        thickness = link.value * scale
        y0 = top[skey] + out_cursor.get(skey, 0.0)
        out_cursor[skey] = out_cursor.get(skey, 0.0) + thickness
        y1 = top[tkey] + in_offset[(link.layer, link.source, link.target)]
        x0 = xs[link.layer] + _FNODE
        x1 = xs[link.layer + 1]
        xm = (x0 + x1) / 2
        if flow.species and link.layer == 0:
            colour = palette["species"].get(link.source, palette["accent"])
        elif flow.species:
            colour = palette["muted"]
        else:
            colour = palette["accent"]
        d = (f"M{x0:.2f},{y0:.2f} C{xm:.2f},{y0:.2f} {xm:.2f},{y1:.2f} {x1:.2f},{y1:.2f} "
             f"L{x1:.2f},{y1 + thickness:.2f} C{xm:.2f},{y1 + thickness:.2f} "
             f"{xm:.2f},{y0 + thickness:.2f} {x0:.2f},{y0 + thickness:.2f} Z")
        unit = "result rows" if flow.fallback else "BLAST hits"
        bands.append(f'<path d="{d}" fill="{colour}" fill-opacity="0.4">'
                     f'<title>{esc(_name(flow, link.source, nicknames))} → {esc(_name(flow, link.target, nicknames))} · '
                     f'{_fmt(link.value)} {unit}</title></path>')
    out.extend(bands)
    for i in range(layers):
        for n in order[i]:
            y = top[(i, n)]
            h = heights[i][n]
            if flow.species and i == 0:
                colour = palette["species"].get(n, palette["accent"])
            else:
                colour = palette["muted"] if n == OTHER_MOTIFS else palette["text"]
            out.append(f'<rect x="{xs[i]:.2f}" y="{y:.2f}" width="{_FNODE}" height="{h:.2f}" '
                       f'fill="{colour}"><title>{esc(_name(flow, n, nicknames))} · {_fmt(totals[i][n])}</title></rect>')
            label = (f'<tspan>{esc(_clip(_name(flow, n, nicknames), 24))}</tspan><tspan dx="6" '
                     f'style="{NUM_STYLE}" fill="{palette["muted"]}">{_fmt(totals[i][n])}</tspan>')
            if i == 0:
                out.append(f'<text x="{xs[i] - 6:.2f}" y="{label_y[(i, n)]:.2f}" dy="0.35em" '
                           f'text-anchor="end" font-size="13" fill="{palette["text"]}" '
                           f'{FONT}>{label}</text>')
            else:
                out.append(f'<text x="{xs[i] + _FNODE + 6:.2f}" y="{label_y[(i, n)]:.2f}" dy="0.35em" '
                           f'font-size="13" fill="{palette["text"]}" stroke="{palette["bg"]}" '
                           f'stroke-width="3" paint-order="stroke" {FONT}>{label}</text>')
    for i, title in enumerate(flow.titles):
        anchor = "end" if i == 0 else "start"
        x = xs[i] - 6 if i == 0 else xs[i]
        out.append(f'<text x="{x:.2f}" y="14" text-anchor="{anchor}" font-size="12" '
                   f'font-weight="600" fill="{palette["muted"]}" {FONT}>{esc(title)}</text>')
    out.append("</svg></div>")
    return "".join(out)


def _name(flow, node, names=None):
    label = flow.labels.get(node, node)
    return (names or {}).get(label, label)


# ---------------------------------------------------------------------- ledger

_BAR_W, _BAR_H, _BAR_GAP = 84, 3, 1.5


def _bars(row, palette, label_t):
    counts = [row.hits, row.dbd, row.identity, row.motif]
    names = ["Hits", "DBD", label_t, "Motif"]
    shades = [palette["muted"], palette["species"]["mouse"], palette["species"]["fly"],
              palette["accent"]]
    if any(c is None for c in counts[:2]):
        return ""
    scale = (row.hits or 0)
    tip = ", ".join(f"{n} {c}" for n, c in zip(names, counts) if c is not None)
    parts = []
    y = 0.0
    for count, shade in zip(counts, shades):
        if count is None:
            continue
        width = (_BAR_W * count / scale) if scale else 0
        parts.append(f'<rect x="0" y="{y:.1f}" width="{width:.2f}" height="{_BAR_H}" '
                     f'fill="{shade}"/>')
        y += _BAR_H + _BAR_GAP
    h = y - _BAR_GAP
    return (f'<svg {_XMLNS} width="{_BAR_W}" height="{h:.1f}" viewBox="0 0 {_BAR_W} {h:.1f}" '
            f'role="img" aria-label="{esc(tip)}"><title>{esc(tip)}</title>'
            + "".join(parts) + "</svg>")


def ledger_html(ledger, palette, names=None):
    """Render the per-gene ledger as an HTML table with inline SVG bars.

    Parameters
    ----------
    ledger : Ledger
        Rows and flags from ``gene_ledger``.
    palette : dict
        Chart colours from ``theme.chart_palette``.
    names : mapping of str to str, optional
        Gene nicknames; a gene with one is listed by it.

    Returns
    -------
    str
        An HTML ``<div>`` holding the table, followed by any notes. Genes with no
        motif are greyed and carry a visible ``no motif`` marker. All text is
        escaped.
    """
    threshold = ledger.threshold
    t_label = None
    if threshold is not None:
        t_label = f"≥{threshold:g}%"
    head = ["<th>Gene</th>"]
    if ledger.species:
        head.append("<th>Species</th>")
    if ledger.stages:
        head += ['<th class="lv-n">Hits</th>', '<th class="lv-n">DBD</th>']
        if t_label:
            head.append(f'<th class="lv-n">{esc(t_label)}</th>')
        head += ['<th class="lv-n">Motif</th>', "<th>Attrition</th>"]
    head.append('<th class="lv-n">Rows</th>')
    body = []
    for row in ledger.rows:
        zero = row.rows == 0
        cells = [f"<td>{esc((names or {}).get(row.gene, row.gene))}</td>"]
        if ledger.species:
            cells.append(f"<td>{esc(row.species or '')}</td>")
        marker = ' <span class="lv-flag">(no motif)</span>'
        if ledger.stages:
            cells.append(f'<td class="lv-n">{_fmt(row.hits)}</td>')
            cells.append(f'<td class="lv-n">{_fmt(row.dbd)}</td>')
            if t_label:
                cells.append(f'<td class="lv-n">{_fmt(row.identity)}</td>')
            cells.append(f'<td class="lv-n">{_fmt(row.motif)}'
                         f'{marker if zero else ""}</td>')
            cells.append(f"<td>{_bars(row, palette, t_label or '')}</td>")
            cells.append(f'<td class="lv-n">{_fmt(row.rows)}</td>')
        else:
            cells.append(f'<td class="lv-n">{_fmt(row.rows)}{marker if zero else ""}</td>')
        body.append(f'<tr class="{"lv-zero" if zero else ""}">' + "".join(cells) + "</tr>")
    html = ('<div class="lv-ledger"><table><thead><tr>' + "".join(head)
            + "</tr></thead><tbody>" + "".join(body) + "</tbody></table>")
    for note in ledger.notes:
        html += f'<p class="lv-note">{esc(note)}</p>'
    return html + "</div>"


# ------------------------------------------------------------------- inspector

def inspector_html(spoke, names=None):
    """Render the facts about one gene for the inspector.

    Parameters
    ----------
    spoke : Spoke
        The chosen gene.
    names : mapping of str to str, optional
        Gene nicknames; a gene with one is shown by it, then its real name.

    Returns
    -------
    str
        An HTML ``<div>`` with the gene, its query Pfam names, row count and
        distinct motif count, or a ``No motif for this gene`` line with its
        family. All text is escaped.
    """
    pfams = ", ".join(spoke.pfams) if spoke.pfams else "none"
    nickname = (names or {}).get(spoke.gene)
    title = f"{esc(nickname)} ({esc(spoke.gene)})" if nickname else esc(spoke.gene)
    lines = [f"<strong>{title}</strong>",
             f"Query Pfam: {esc(pfams)}"]
    if not spoke.dots:
        lines.append(f"No motif for this gene. Family: {esc(spoke.family)}")
    else:
        lines.append(f'<span class="lv-num">{_fmt(spoke.rows)}</span> rows in results.csv, '
                     f'<span class="lv-num">{_fmt(len(spoke.dots))}</span> distinct motifs')
    return '<div class="lv-inspect">' + "<br/>".join(lines) + "</div>"


def top_motifs_html(spoke, limit=5):
    """Render a gene's top motifs as a small table.

    Parameters
    ----------
    spoke : Spoke
        The chosen gene.
    limit : int, optional
        Number of motifs to list.

    Returns
    -------
    str
        An HTML table of motif name, best DBD ratio and rows, or ``""`` if the gene
        has no motif.
    """
    ranked = top_motifs(spoke, limit)
    if not ranked:
        return ""
    rows = "".join(
        f'<tr><td>{esc(d.label)}</td><td class="lv-n">'
        f'{"n/a" if d.ratio is None else f"{d.ratio:.2f}"}</td>'
        f'<td class="lv-n">{_fmt(d.rows)}</td></tr>' for d in ranked)
    return ('<div class="lv-ledger"><table><thead><tr><th>Motif</th>'
            '<th class="lv-n">Best DBD ratio</th><th class="lv-n">Rows</th></tr></thead>'
            f"<tbody>{rows}</tbody></table></div>")
