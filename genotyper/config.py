"""Shared paths, palette, CSS and chart theming."""

import os
import sys

# Racine des ressources livrées avec l'application. Sous PyInstaller, les données
# sont extraites dans sys._MEIPASS : sans ça, l'app figée cherchait ses FASTA à
# côté de l'exécutable et ne trouvait rien.
_ROOT = getattr(sys, "_MEIPASS", None) or os.path.dirname(
    os.path.dirname(os.path.abspath(__file__))
)

DATA_FOLDER = os.path.join(_ROOT, "data")
SEQ_FOLDER = os.path.join(DATA_FOLDER, "sequences")
LOCATION_FOLDER = os.path.join(DATA_FOLDER, "locations")
HOSTS_FOLDER = os.path.join(DATA_FOLDER, "hosts")
MISC_FOLDER = os.path.join(_ROOT, "misc")
TOOLS_FOLDER = os.path.join(_ROOT, "tools")
ICON_PATH = os.path.join(MISC_FOLDER, "icon.png")
NOTIFICATION_SOUND = os.path.join(MISC_FOLDER, "notification.wav")

# palette importé depuis ColorBrewer (Spectral 11 + Set1/Dark2 extensions)
PALETTE = [
    "#9e0142",
    "#d53e4f",
    "#f46d43",
    "#fdae61",
    "#d4a017",
    "#a8b400",
    "#5fb300",
    "#3d9e6b",
    "#66c2a5",
    "#3288bd",
    "#5e4fa2",
    "#377eb8",
    "#4daf4a",
    "#984ea3",
    "#ff7f00",
    "#a65628",
    "#f781bf",
    "#b15928",
    "#cab2d6",
]

# Palette de couleur sans conotation sémantique pour les stats
PATHO_PALETTE = [
    "#A855F7",
    "#0BF5F1",
    "#0609D4",
    "#EC4899",
    "#FF006F",
]

# Look de l'appli
_CSS_COMMON = """
    [data-testid="stAppDeployButton"] { display: none !important; }
    [data-testid="stSelectboxVirtualDropdownEmpty"] { display: none !important; }
    [data-testid="stStatusWidget"] { display: none !important; }


    /* Plotly toolbar transparent */
    .js-plotly-plot .plotly .modebar-container,
    .js-plotly-plot .plotly .modebar-group,
    .js-plotly-plot .plotly .modebar,
    .js-plotly-plot .plotly .modebar-btn {
        background: rgba(0,0,0,0) !important;
    }
    .stProgress > div > div > div > div {
        background-color: #00aebc;
    }
"""

_CSS_DARK = """
    h1 {
        letter-spacing: 3px;
        font-weight: 600 !important;
        background: linear-gradient(90deg, #00c9a7, #0099cc, #6699cc);
        -webkit-background-clip: text;
        -webkit-text-fill-color: transparent;
        filter: drop-shadow(0 0 20px rgba(0, 201, 167, 0.2));
    }
    h2, h3 {
        letter-spacing: 3px;
        font-weight: 200;
        background: linear-gradient(90deg, #00c9a7, #0099cc, #6699cc);
        -webkit-background-clip: text;
        -webkit-text-fill-color: transparent;
        filter: drop-shadow(0 0 20px rgba(0, 201, 167, 0.2));
    }
    section[data-testid="stMain"] {
        background: radial-gradient(ellipse at top, #0c1a24 0%, #060d14 70%);
    }
    .js-plotly-plot .plotly .modebar-btn path {
        fill: rgba(0, 201, 167, 0.4) !important;
    }
    .js-plotly-plot .plotly .modebar-btn:hover path {
        fill: rgba(0, 201, 167, 0.9) !important;
    }
"""

_CSS_LIGHT = """
    h1 {
        letter-spacing: 3px;
        font-weight: 600 !important;
        background: linear-gradient(90deg, #007a66, #0066aa, #3355aa);
        -webkit-background-clip: text;
        -webkit-text-fill-color: transparent;
        filter: drop-shadow(0 0 10px rgba(0, 122, 102, 0.15));
    }
    h2, h3 {
        letter-spacing: 3px;
        font-weight: 200;
        background: linear-gradient(90deg, #007a66, #0066aa, #3355aa);
        -webkit-background-clip: text;
        -webkit-text-fill-color: transparent;
        filter: drop-shadow(0 0 10px rgba(0, 122, 102, 0.15));
    }
    .js-plotly-plot .plotly .modebar-btn path {
        fill: rgba(0, 122, 102, 0.5) !important;
    }
    .js-plotly-plot .plotly .modebar-btn:hover path {
        fill: rgba(0, 122, 102, 1.0) !important;
    }
    /* Plotly text (axes, legends, titles) en sombre sur fond clair */
    .js-plotly-plot .plotly text {
        fill: #1a2e3d !important;
    }
"""


def get_custom_css(theme: str = "Dark") -> str:
    theme_css = _CSS_LIGHT if theme == "Light" else _CSS_DARK
    return f"<style>{_CSS_COMMON}{theme_css}</style>"


# ============================================================================
# Thème
# ============================================================================

# Fichiers de configuration Streamlit, par ordre de priorité décroissante :
# celui du projet l'emporte sur celui de l'utilisateur.
PROJECT_THEME_CONFIG = os.path.join(_ROOT, ".streamlit", "config.toml")
USER_THEME_CONFIG = os.path.join(os.path.expanduser("~"), ".streamlit", "config.toml")

# Couleurs des graphiques. Les figures Plotly ne suivent PAS le thème Streamlit :
# elles étaient codées en dur en sombre, ce qui donnait des rectangles noirs et du
# texte blanc illisible dès que l'utilisateur passait en thème clair.
_CHART_DARK = {
    "paper": "rgba(0,0,0,0)",
    "plot": "#060d14",
    "text": "#b8d4e8",
    "title": "#ffffff",
    "border": "rgba(255,255,255,0.3)",
    "branch": "rgba(150,150,150,0.3)",
    "tip": "#ffffff",
    # nombres de support des nœuds internes : la couleur du texte, atténuée
    "support": "rgba(184,212,232,0.55)",
    "query": "#2ECC71",
    "hover_bg": "#0c1a24",
}

_CHART_LIGHT = {
    "paper": "rgba(0,0,0,0)",
    "plot": "#ffffff",
    "text": "#1a2e3d",
    "title": "#13222e",
    "border": "rgba(26,46,61,0.25)",
    "branch": "rgba(60,80,95,0.45)",
    "tip": "#13222e",
    "support": "rgba(26,46,61,0.55)",
    "query": "#0f8a5f",
    "hover_bg": "#eef4f9",
}


def _theme_from_file(path: str) -> str | None:
    try:
        with open(path, encoding="utf-8") as f:
            content = f.read()
    except OSError:
        return None
    if 'base = "light"' in content:
        return "Light"
    if 'base = "dark"' in content:
        return "Dark"
    return None


def current_theme() -> str:
    """Thème actif : configuration du projet, sinon celle de l'utilisateur."""
    for path in (PROJECT_THEME_CONFIG, USER_THEME_CONFIG):
        theme = _theme_from_file(path)
        if theme:
            return theme
    return "Dark"


def chart_theme(theme: str | None = None) -> dict:
    """Couleurs à appliquer aux figures Plotly pour le thème demandé."""
    name = theme or current_theme()
    return dict(_CHART_LIGHT if name == "Light" else _CHART_DARK)
