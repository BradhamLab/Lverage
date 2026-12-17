"""Theme, colour schemes, logo loading and footer markup for the viewer.

This module does not import streamlit, so it can be tested without the gui extra.
"""

from importlib import resources

from .logo import COLOURS

REPOSITORY_URL = "https://github.com/BradhamLab/Lverage"

# Colours sampled from the Lverage logo.
PALETTE = {
    "teal": "#2A6470",
    "warm gray": "#A9A99A",
    "seafoam": "#A0C4C0",
    "slate": "#5F7890",
    "plum": "#2D1442",
}

LIGHT_THEME = {
    "primaryColor": PALETTE["teal"],
    "backgroundColor": "#FFFFFF",
    "secondaryBackgroundColor": "#EEF5F4",
    "textColor": "#1F2A2E",
}
DARK_THEME = {
    "primaryColor": PALETTE["seafoam"],
    "backgroundColor": "#0F1E22",
    "secondaryBackgroundColor": "#173036",
    "textColor": "#E6EEEC",
}

# One font everywhere, the same system font stack as the circos plot (San Francisco on
# macOS, Segoe UI on Windows), and one heading scale: page title, section, sub-section.
FONT_STACK = ("-apple-system, BlinkMacSystemFont, Segoe UI, Roboto, Helvetica Neue, "
              "Arial, sans-serif")
TYPOGRAPHY = {
    "theme.font": FONT_STACK,
    "theme.headingFont": FONT_STACK,
    "theme.headingFontSizes": ["2rem", "1.45rem", "1.15rem", "1rem", "0.95rem", "0.9rem"],
    "theme.headingFontWeights": [700, 650, 600, 600, 600, 600],
}

# Sequence-logo base colours. Okabe-Ito is safe for the common kinds of colour blindness.
COLOURBLIND_SAFE = {"A": "#009E73", "C": "#0072B2", "G": "#E69F00", "T": "#D55E00"}
CLASSIC = dict(COLOURS)
LOGO_SCHEMES = {"Colour-blind safe": COLOURBLIND_SAFE, "Classic": CLASSIC}
DEFAULT_LOGO_SCHEME = "Colour-blind safe"
# Brighter letters for logos on a dark background, as on the circos plot. Schemes not
# listed here use the same colours in both themes.
DARK_LOGO_SCHEMES = {"Colour-blind safe": {"A": "#00C795", "C": "#5FB4F0", "G": "#F0A800",
                                           "T": "#F07C3C"}}
# Logo card colours (background, border, text), matching the circos plot's logo boxes.
LOGO_CARD = {"light": ("#FFFFFF", "#E6E6E6", "#555555"),
             "dark": ("#0C0C0C", "#4D4D4D", "#D0D0D0")}


def logo_colours_for(scheme, theme_type):
    """Return the letter colours for a logo scheme in the light or dark theme.

    Parameters
    ----------
    scheme : str
        A key of ``LOGO_SCHEMES``.
    theme_type : str
        ``"light"`` or ``"dark"``.

    Returns
    -------
    dict of str to str
        Colour for each of A, C, G and T.
    """
    if theme_type == "dark" and scheme in DARK_LOGO_SCHEMES:
        return DARK_LOGO_SCHEMES[scheme]
    return LOGO_SCHEMES[scheme]

# Chart colours, derived from PALETTE plus neutrals tinted toward it. The dark variants
# are lightened so that every species colour reaches 3:1 against the dark background.
CHART_PALETTES = {
    "light": {
        "bg": LIGHT_THEME["backgroundColor"], "text": LIGHT_THEME["textColor"],
        "muted": "#5A6A6D", "grid": "#C9D6D4", "accent": PALETTE["teal"],
        "species": {"fly": PALETTE["teal"], "frog": PALETTE["plum"],
                    "mouse": PALETTE["slate"], "human": "#7C7C6C"},
    },
    "dark": {
        "bg": DARK_THEME["backgroundColor"], "text": DARK_THEME["textColor"],
        "muted": "#9BB0B0", "grid": "#35545A", "accent": PALETTE["seafoam"],
        "species": {"fly": "#5BA7B8", "frog": "#B08ACB",
                    "mouse": "#8FA9C8", "human": "#CFCFBE"},
    },
}


def chart_palette(theme_type):
    """Return the chart colours for a light or dark theme.

    Parameters
    ----------
    theme_type : str or None
        ``"light"`` or ``"dark"``; anything else is treated as light.

    Returns
    -------
    dict
        A copy with ``bg``, ``text``, ``muted``, ``grid`` and ``accent`` colours
        and ``species``, a mapping of ``fly``, ``frog``, ``mouse`` and ``human``
        to colours. Species colours have at least 3:1 contrast against ``bg``.
    """
    base = CHART_PALETTES["dark" if theme_type == "dark" else "light"]
    return {**base, "species": dict(base["species"])}


LOGO_ASSET = "assets/lverage_logo.jpg"

CREDIT_LINE = "Lverage, developed by the Bradham Lab, Boston University."
PI_CREDIT = "Cynthia A. Bradham (Principal Investigator)"
DEVELOPER_CREDIT = ("Anthony B. Garza, Stephanie P. Hao, Yeting Li, Thomas Shin "
                    "(Software Developers)")


def _channel(value):
    value /= 255
    return value / 12.92 if value <= 0.03928 else ((value + 0.055) / 1.055) ** 2.4


def relative_luminance(colour):
    """Return the WCAG relative luminance of a ``#RRGGBB`` colour.

    Parameters
    ----------
    colour : str
        Colour as ``#RRGGBB``.

    Returns
    -------
    float
        Luminance from 0 (black) to 1 (white).
    """
    red, green, blue = (int(colour[i:i + 2], 16) for i in (1, 3, 5))
    return 0.2126 * _channel(red) + 0.7152 * _channel(green) + 0.0722 * _channel(blue)


def contrast_ratio(first, second):
    """Return the WCAG contrast ratio between two ``#RRGGBB`` colours.

    Parameters
    ----------
    first, second : str
        Colours as ``#RRGGBB``.

    Returns
    -------
    float
        Ratio from 1 to 21; 4.5 is the WCAG AA minimum for body text.
    """
    high, low = sorted((relative_luminance(first), relative_luminance(second)), reverse=True)
    return (high + 0.05) / (low + 0.05)


def theme_flags():
    """Return the ``streamlit run`` flags that set the light and dark themes.

    Returns
    -------
    list of str
        ``--theme.light.*`` and ``--theme.dark.*`` options with their values.
        With both defined, Streamlit follows the viewer's system preference.
    """
    flags = []
    for mode, values in (("light", LIGHT_THEME), ("dark", DARK_THEME)):
        for name, value in values.items():
            flags += [f"--theme.{mode}.{name}", value]
    return flags


def theme_options(theme_type):
    """Return the Streamlit config options that show the whole viewer in one theme.

    Parameters
    ----------
    theme_type : str
        ``"light"`` or ``"dark"``.

    Returns
    -------
    dict
        Option name to value: ``theme.base`` and both the ``theme.light.*`` and
        ``theme.dark.*`` colours, so the choice wins over the system preference.
    """
    values = DARK_THEME if theme_type == "dark" else LIGHT_THEME
    options = {"theme.base": "dark" if theme_type == "dark" else "light"}
    for mode in ("light", "dark"):
        for name, value in values.items():
            options[f"theme.{mode}.{name}"] = value
    return options


def load_logo_bytes():
    """Return the Lverage logo image bytes, or ``None`` if it is not available.

    Returns
    -------
    bytes or None
        The packaged JPEG, or ``None`` if it cannot be read.
    """
    try:
        return resources.files("lverage.gui").joinpath(LOGO_ASSET).read_bytes()
    except (OSError, ModuleNotFoundError, ValueError):
        return None


STYLE_CSS = """
[data-testid="stMainBlockContainer"] { padding: 3rem 1.25rem 1rem; max-width: none; }
[data-testid="stMainBlockContainer"] h1 { padding: 0 0 0.25rem; }
[data-testid="stMainBlockContainer"] h2 { padding: 1rem 0 0.25rem; }
[data-testid="stMainBlockContainer"] h3 { padding: 0.25rem 0 0.4rem; }
/* Top bar: a band in the tan of the Lverage logo, with dark text and bold control titles. */
.st-key-lv-topbar { background: #A9A99A; border-radius: 12px; padding: 14px 20px 16px;
  margin-bottom: 0.5rem; }
.st-key-lv-topbar h1, .st-key-lv-topbar [data-testid="stCaptionContainer"],
.st-key-lv-topbar [data-testid="stCaptionContainer"] p { color: #1F2A2E; }
.st-key-lv-topbar [data-testid="stCaptionContainer"] { opacity: 0.9; }
.st-key-lv-topbar [data-testid="stWidgetLabel"] p, .st-key-lv-topbar .lv-label {
  color: #1F2A2E; font-weight: 700; font-size: 0.95rem; }
/* Motif comparison: logos stacked on one position scale. */
.lv-cmp { border: 1px solid; border-radius: 8px; padding: 10px 14px; overflow-x: auto;
  forced-color-adjust: none; }
.lv-cmp-row { display: grid; grid-template-columns: 230px max-content; align-items: center;
  gap: 14px; padding: 6px 0; border-bottom: 1px solid color-mix(in srgb, currentColor 15%, transparent); }
.lv-cmp-row:last-child { border-bottom: 0; }
.lv-cmp-label { font-size: 0.85rem; line-height: 1.35; }
.lv-cmp-label b { display: block; font-size: 0.95rem; }
.lv-cmp-ruler { padding: 0 0 2px; }
.lv-cmp-ticks { display: flex; font-size: 0.75rem; font-variant-numeric: tabular-nums; }
.lv-cmp-note { font-size: 0.85rem; margin: 0.35rem 0 0; }
.lv-cmp-ticks span { text-align: center; }
.lv-label { margin: 0 0 0.25rem; line-height: 1.6; }
.st-key-lv-topbar [data-testid="stMarkdownContainer"]:has(.lv-label) { margin-bottom: -0.75rem; }
.lv-footer { margin-top: 2rem; padding-top: 0.75rem; font-size: 0.8rem; line-height: 1.5;
  border-top: 1px solid color-mix(in srgb, currentColor 25%, transparent); }
.lv-footer p { margin: 0 0 0.25rem 0; opacity: 0.8; }
.lv-logo-card { background: #FFFFFF; color: #333333; border-radius: 10px; padding: 8px 10px;
  border: 1px solid #D5DDDC; forced-color-adjust: none; }
.lv-logo-card.lv-logo-circos { border-radius: 8px; padding: 12px 14px; max-width: 560px; }
.lv-logo-circos .lv-logo-cap { font-size: 12px; margin-top: 6px; }
.st-key-lv-sidebar-logo img { background: #FFFFFF; border-radius: 10px; padding: 8px 10px;
  box-sizing: border-box; forced-color-adjust: none; }
@media (prefers-contrast: more) {
  .lv-footer { border-top: 2px solid currentColor; }
  .lv-footer p { opacity: 1; }
  .lv-logo-card { border: 2px solid #000000; }
}
@media (forced-colors: active) {
  .lv-footer, .lv-footer p, .lv-footer a { color: CanvasText; background: transparent;
    opacity: 1; border-color: CanvasText; }
  .lv-footer a { color: LinkText; }
}
.lv-fig svg { display: block; width: 100%; height: auto; }
.lv-num { font-variant-numeric: tabular-nums; }
.lv-ledger { overflow-x: auto; }
.lv-ledger table { border-collapse: collapse; width: 100%; font-size: 0.85rem; }
.lv-ledger th, .lv-ledger td { padding: 0.2rem 0.5rem; text-align: left; vertical-align: middle;
  border-bottom: 1px solid color-mix(in srgb, currentColor 18%, transparent); }
.lv-ledger th { font-weight: 600; border-bottom: 1px solid currentColor; }
.lv-ledger .lv-n { text-align: right; font-variant-numeric: tabular-nums; }
.lv-ledger tr.lv-zero td { opacity: 0.7; }
.lv-ledger svg { display: block; }
.lv-ledger .lv-flag { font-style: italic; }
.lv-note { margin: 0.4rem 0 0 0; font-size: 0.8rem; opacity: 0.8; }
.lv-inspect { margin: 0.25rem 0; font-size: 0.9rem; }
@media (forced-colors: active) {
  .lv-fig svg, .lv-ledger svg { forced-color-adjust: none; }
}
/* Intentionally global: this also disables Streamlit's own animations. */
@media (prefers-reduced-motion: reduce) {
  *, *::before, *::after { transition: none !important; animation: none !important;
    scroll-behavior: auto !important; }
}
"""


# In the dark theme the primary colour is the light seafoam, so the text on it (chips
# in multiselects, primary buttons) must be dark, not Streamlit's default white.
DARK_ON_PRIMARY_CSS = """
[data-baseweb="tag"], [data-baseweb="tag"] span, [data-baseweb="tag"] svg {
  color: #0F1E22 !important; fill: #0F1E22 !important; }
[data-testid="stBaseButton-primary"], [data-testid="stBaseButton-primary"] p {
  color: #0F1E22 !important; }
"""


# A table shown full screen covers the page, buttons included. While it is (its toolbar
# then has "Close fullscreen"), the table leaves room at the bottom and its button bar
# (Add to Comparison, ticked downloads) is pinned there, above the full-screen frame.
FULLSCREEN_BAR_HEIGHT = 72
_FULLSCREEN = '[class*="st-key-lv-tablewrap"]:has(button[aria-label="Close fullscreen"])'


def fullscreen_bar_css(background, border):
    """Return the CSS that keeps a table's buttons on screen while it is full screen."""
    return (
        f'{_FULLSCREEN} [data-testid="stFullScreenFrame"]:has(button[aria-label="Close fullscreen"]) '
        f"{{ padding-bottom: {FULLSCREEN_BAR_HEIGHT + 8}px !important; }}"
        f'{_FULLSCREEN} [class*="st-key-lv-actions"] {{ position: fixed; left: 0; right: 0; '
        f"bottom: 0; z-index: 1000100; height: {FULLSCREEN_BAR_HEIGHT}px; box-sizing: border-box; "
        f"padding: 12px 24px; background: {background}; border-top: 1px solid {border}; "
        "display: flex; align-items: center; }"
        f'{_FULLSCREEN} [class*="st-key-lv-actions"] > div {{ width: 100%; }}'
    )


def style_block(theme_type="light"):
    """Return the ``<style>`` element for the footer, logo card and accessibility rules.

    Parameters
    ----------
    theme_type : str, optional
        ``"light"`` or ``"dark"``; the dark theme also gets dark text on the primary
        colour.

    Returns
    -------
    str
        HTML for one ``<style>`` element.
    """
    extra = DARK_ON_PRIMARY_CSS if theme_type == "dark" else ""
    if theme_type == "dark":
        extra += fullscreen_bar_css(DARK_THEME["backgroundColor"], "#2E4A50")
    else:
        extra += fullscreen_bar_css(LIGHT_THEME["backgroundColor"], "#D5DEDC")
    return f"<style>{STYLE_CSS}{extra}</style>"


def footer_html():
    """Return the footer markup with the credits and the repository link.

    Returns
    -------
    str
        HTML for the footer element.
    """
    return (
        '<div class="lv-footer" role="contentinfo">'
        f"<p>{CREDIT_LINE}</p>"
        f"<p>{PI_CREDIT}<br>{DEVELOPER_CREDIT}</p>"
        f'<p><a href="{REPOSITORY_URL}" target="_blank" rel="noopener noreferrer">'
        "Source code on GitHub</a></p></div>"
    )
