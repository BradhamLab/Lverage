"""Streamlit wrapper for the circos component (``circos_component/``)."""

from pathlib import Path

import streamlit.components.v1 as components

COMPONENT_DIR = Path(__file__).with_name("circos_component")
_component = components.declare_component("lverage_circos", path=str(COMPONENT_DIR))


def circos(data_json, key, logo_colours=None, on_theme=None):
    """Draw the circos plot and return the items the user has locked.

    Parameters
    ----------
    data_json : str
        The plot data from ``circos.data_json``.
    key : str
        Widget key; use a new key for each run so the plot is rebuilt.
    logo_colours : dict, optional
        ``{"light": {...}, "dark": {...}}`` letter colours for A, C, G and T, so the
        plot's logos match the rest of the viewer.
    on_theme : callable, optional
        Called with ``(theme, request_id)`` when the plot's light/dark button has been
        used; ``theme`` is ``"light"`` or ``"dark"`` and ``request_id`` changes with
        each click, so a caller can act on each request once.

    Returns
    -------
    list of str
        The locked node ids and ribbon keys, most recent last (empty until the
        user locks something).
    """
    value = _component(data=data_json, logo_colours=logo_colours, key=key, default=None)
    if on_theme is not None and isinstance(value, dict):
        theme, request = value.get("theme"), value.get("themeRequest")
        if theme in ("light", "dark") and isinstance(request, str):
            on_theme(theme, request)
    pins = value.get("pins") if isinstance(value, dict) else None
    return [p for p in pins if isinstance(p, str)] if isinstance(pins, list) else []
