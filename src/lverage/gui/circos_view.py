"""Streamlit wrapper for the circos component (``circos_component/``)."""

from pathlib import Path

import streamlit as st
import streamlit.components.v1 as components

from lverage.gui.bundle import md_text
from lverage.gui.filenames import decode_component_file

COMPONENT_DIR = Path(__file__).with_name("circos_component")
_component = components.declare_component("lverage_circos", path=str(COMPONENT_DIR))
FILE_STATE_SUFFIX = "_blocked_file"
HANDLED_STATE_SUFFIX = "_blocked_handled"


def circos(data_json, key, logo_colours=None):
    """Draw the circos plot and return the items the user has locked.

    The plot follows the theme Streamlit sends with each render (each browser has its
    own); its own light/dark button is hidden. If a browser blocks one of the plot's
    downloads, the page hands the file back and ``blocked_download`` offers it.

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
    if isinstance(value, dict):
        _remember_file(key, value.get("file"))
    pins = value.get("pins") if isinstance(value, dict) else None
    return [p for p in pins if isinstance(p, str)] if isinstance(pins, list) else []


def _remember_file(key, file_value):
    """Store a file the page handed over, once: the component keeps sending the same value."""
    ident = file_value.get("id") if isinstance(file_value, dict) else None
    if not isinstance(ident, str) or st.session_state.get(key + HANDLED_STATE_SUFFIX) == ident:
        return
    received = decode_component_file(file_value)
    if received is not None:
        st.session_state[key + HANDLED_STATE_SUFFIX] = ident
        st.session_state[key + FILE_STATE_SUFFIX] = received


def _dismiss(key):
    st.session_state[key + FILE_STATE_SUFFIX] = None


def blocked_download(key):
    """Offer the last file the browser refused to download from the plot, if there is one.

    Parameters
    ----------
    key : str
        The key the plot was drawn with.
    """
    received = st.session_state.get(key + FILE_STATE_SUFFIX)
    if received is None:
        return
    name, mime, data, _ = received
    st.warning("Your browser blocked a download from the plot. Save the file here instead:")
    st.download_button(md_text(f"Save {name}"), data, file_name=name, mime=mime,
                       key=key + "_blocked_save", on_click=_dismiss, args=(key,))
