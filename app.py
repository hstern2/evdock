from pathlib import Path

import streamlit as st
from streamlit.components.v1 import declare_component

ROOT = Path(__file__).parent
DIST = ROOT / "dist"

st.set_page_config(page_title="EvDock", page_icon="⚛", layout="wide", initial_sidebar_state="collapsed")

st.markdown("""<style>
    header[data-testid="stHeader"], #MainMenu, footer {display:none}
    .block-container {padding:0!important;max-width:none!important}
    [data-testid="stVerticalBlock"] {gap:0!important}
    iframe {display:block}
</style>""", unsafe_allow_html=True)

if not (DIST / "index.html").is_file():
    st.error("Viewer assets are missing. Run `npm install && npm run build` in this directory.")
    st.stop()

viewer = declare_component("evdock_viewer", path=str(DIST))
viewer(key="viewer", height=850)
