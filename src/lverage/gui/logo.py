"""Sequence logo as an SVG string (no streamlit, no file I/O)."""

from .bundle import BASES
from .motif_formats import information_content, probabilities

COLOURS = {"A": "#109648", "C": "#255C99", "G": "#F7B32B", "T": "#D62839"}
_MIN_BITS = 0.01
_LEFT = 44
_TOP = 10
_BOTTOM = 28
# Cap height of a bold sans-serif glyph relative to its font size.
_CAP = 0.72
_FONT_SIZE = 100


def logo_svg(pfm, *, column_width=40, height=200, max_height=None, colors=None):
    """Render a sequence logo as an SVG string.

    Parameters
    ----------
    pfm : Pfm
        Matrix whose columns all have a positive total.
    column_width : int, optional
        Width of one position in SVG units.
    height : int, optional
        Height of the 2-bit plot area in SVG units.
    max_height : int, optional
        If given, the SVG fills its container width but is at most this many
        pixels tall, and is laid out as a block to avoid a baseline gap.
    colors : mapping of str to str, optional
        Fill colour for each of A, C, G and T; defaults to ``COLOURS``.

    Returns
    -------
    str
        The ``<svg>`` markup.
    """
    palette = COLOURS if colors is None else colors
    probs = probabilities(pfm)
    ic = information_content(pfm)
    width = _LEFT + column_width * pfm.width + 10
    total_h = _TOP + height + _BOTTOM
    base_y = _TOP + height
    if max_height is None:
        size = f'width="{width}" height="{total_h}"'
    else:
        # Responsive: fill the container width, but never grow taller than max_height.
        size = f'width="100%" style="display:block;max-height:{max_height}px"'
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" {size} '
           f'viewBox="0 0 {width} {total_h}" role="img" aria-label="Sequence logo">']
    out.append(f'<line x1="{_LEFT}" y1="{_TOP}" x2="{_LEFT}" y2="{base_y}" '
               'stroke="#888" stroke-width="1"/>')
    for tick in (0, 1, 2):
        y = base_y - tick * height / 2
        out.append(f'<line x1="{_LEFT - 4}" y1="{y:.2f}" x2="{_LEFT}" y2="{y:.2f}" '
                   'stroke="#888" stroke-width="1"/>')
        out.append(f'<text x="{_LEFT - 8}" y="{y + 4:.2f}" font-size="11" '
                   f'text-anchor="end" fill="#888" font-family="sans-serif">{tick}</text>')
    out.append(f'<text transform="translate(12,{_TOP + height / 2:.2f}) rotate(-90)" '
               'font-size="12" text-anchor="middle" fill="#888" '
               'font-family="sans-serif">bits</text>')
    for i in range(pfm.width):
        x0 = _LEFT + i * column_width
        out.append(f'<g class="stack" data-position="{i + 1}">')
        y = base_y
        letters = sorted(BASES, key=lambda b: probs[b][i])
        for b in letters:
            bits = probs[b][i] * ic[i]
            if bits < _MIN_BITS:
                continue
            h = bits / 2 * height
            sx = column_width / (_FONT_SIZE * 0.7)
            sy = h / (_FONT_SIZE * _CAP)
            out.append(
                f'<text transform="translate({x0 + column_width / 2:.2f},{y:.2f}) '
                f'scale({sx:.4f},{sy:.4f})" font-family="Arial, Helvetica, sans-serif" '
                f'font-weight="bold" font-size="{_FONT_SIZE}" text-anchor="middle" '
                f'fill="{palette.get(b, COLOURS[b])}" data-base="{b}" data-height="{h:.3f}">{b}</text>')
            y -= h
        out.append("</g>")
        out.append(f'<text x="{x0 + column_width / 2:.2f}" y="{base_y + 16}" font-size="11" '
                   'text-anchor="middle" fill="#888" '
                   f'font-family="sans-serif">{i + 1}</text>')
    out.append("</svg>")
    return "".join(out)


# Letter widths relative to the font size, used to fit each letter to its column; these
# match the circos plot's logos (circos_component/circos.js, logoSVG).
_GLYPH_WIDTH = {"A": 0.72, "C": 0.72, "G": 0.78, "T": 0.61}
_CIRCOS_MIN_BITS = 0.03
_CIRCOS_CAP = 71.6


def circos_logo_svg(pfm, *, colors=None, height=110):
    """Render a sequence logo drawn exactly like the circos plot's logos.

    Letters are stacked by information content (bits) on a 0 to 2 bit scale with no
    axes, and the logo stretches to fill its container's width.

    Parameters
    ----------
    pfm : Pfm
        Matrix whose columns all have a positive total.
    colors : mapping of str to str, optional
        Fill colour for each of A, C, G and T; defaults to ``COLOURS``.
    height : int, optional
        Height in pixels.

    Returns
    -------
    str
        The ``<svg>`` markup.
    """
    palette = COLOURS if colors is None else colors
    probs = probabilities(pfm)
    ic = information_content(pfm)
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {pfm.width} 2" '
           f'preserveAspectRatio="none" width="100%" height="{height}" '
           'style="display:block" role="img" aria-label="Sequence logo">']
    for i in range(pfm.width):
        y = 2.0
        stack = sorted(((probs[b][i] * ic[i], b) for b in BASES))
        for bits, base in stack:
            if bits < _CIRCOS_MIN_BITS:
                continue
            y -= bits
            fill = palette.get(base, COLOURS[base])
            out.append(
                f'<text transform="translate({i + 0.04},{y + bits:.3f}) '
                f'scale({0.92 / (_GLYPH_WIDTH[base] * 100):.5f},{bits / _CIRCOS_CAP:.5f})" '
                'font-size="100" font-weight="700" font-family="Arial,Helvetica,sans-serif" '
                f'fill="{fill}" data-base="{base}" data-bits="{bits:.3f}">{base}</text>')
    out.append("</svg>")
    return "".join(out)
