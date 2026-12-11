"""Streamlit wrapper for the circos component (``circos_component/``)."""

from pathlib import Path

import streamlit.components.v1 as components

COMPONENT_DIR = Path(__file__).with_name("circos_component")
_component = components.declare_component("lverage_circos", path=str(COMPONENT_DIR))


def circos(data_json, key, logo_colours=None):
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

    Returns
    -------
    list of str
        The locked node ids and ribbon keys, most recent last (empty until the
        user locks something).
    """
    value = _component(data=data_json, logo_colours=logo_colours, key=key, default=None)
    pins = value.get("pins") if isinstance(value, dict) else None
    return [p for p in pins if isinstance(p, str)] if isinstance(pins, list) else []
