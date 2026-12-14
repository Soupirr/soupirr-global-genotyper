"""Streamlit Web Application - GENOTYPER"""

import json
import os
import shutil

import streamlit as st

from genotyper import __version__
from genotyper.analyzer import load_entry_config
from genotyper.config import (
    ICON_PATH,
    MISC_FOLDER,
    PROJECT_THEME_CONFIG,
    SEQ_FOLDER,
    USER_THEME_CONFIG,
    current_theme,
    get_custom_css,
)
from genotyper.registry import (
    RegistryError,
    create_mono_entry,
    create_multi_entry,
    list_entries,
)
from genotyper.tabs import analyze_tab, stats_tab, tree_tab, validation_tab

# Page configuration
# Chemin absolu : avec un chemin relatif, l'icône ne se chargeait que si
# l'application était lancée depuis son propre dossier.
st.set_page_config(
    page_title="Soupirr's Genotyper",
    page_icon=ICON_PATH,
    layout="wide",
    initial_sidebar_state="expanded",
)

st.markdown(get_custom_css(current_theme()), unsafe_allow_html=True)


# st.components.v1.html est déprécié (suppression annoncée après le 2026-06-01) :
# st.iframe le remplace et détecte tout seul qu'on lui passe du HTML.
def _run_script(script: str) -> None:
    st.iframe(f"<script>{script}</script>", height=1)


# def des onglets
tab_labels = [
    "Analyze Sequences",
    "Phylogenetic Trees",
    "Statistics",
    "Precision Validation",
]


st.html("""
    <style>

        /* Cache le menu kebab (trois petits points) en haut à droite */
        #MainMenu, [data-testid="stMainMenu"] {
            visibility: hidden;
        }

        /* Top bar transparente pour se fondre avec le fond de l'app */
        [data-testid="stHeader"] {
            position: relative;
            background-color: rgba(14, 17, 23, 0.3);
            backdrop-filter: blur(4px);
        }

        /* Réduit l'espace sous la top bar */
        [data-testid="stMain"] > div,
        [data-testid="block-container"],
        .block-container,
        .stMainBlockContainer {
            padding-top: 0.5rem !important;
        }
    </style>
""")


def reset_app():
    st.cache_resource.clear()
    st.cache_data.clear()
    st.session_state.pop("data_loaded", None)
    st.write("Cache cleared!")


# ============================================================================
# SIDEBAR

if "form_key" not in st.session_state:
    st.session_state["form_key"] = 0


if "sidebar_closed" not in st.session_state:
    st.session_state["sidebar_closed"] = False

if "sidebar_opened" not in st.session_state:
    st.session_state["sidebar_opened"] = True
    _run_script("""
        setTimeout(function() {
            var sidebar = window.parent.document.querySelector('[data-testid="stSidebar"]');
            var collapseBtn = window.parent.document.querySelector('[data-testid="stSidebarCollapseButton"] button');
            if (sidebar && sidebar.getAttribute('aria-expanded') === 'false' && collapseBtn) {
                collapseBtn.click();
            }
        }, 150);
    """)


with st.sidebar:
    # list_entries ne renvoie que des dossiers : avec os.listdir, un fichier
    # égaré dans data/sequences (Thumbs.db, un FASTA déposé à la racine)
    # apparaissait dans la liste et faisait planter l'application à la sélection.
    entry = list_entries(SEQ_FOLDER)

    selection = st.selectbox(
        "Select an entry", entry, index=None, placeholder="Select an entry..."
    )

    if not entry:
        st.warning(
            "No reference dataset found in data/sequences. Add one with the form below."
        )

    if selection is not None and not st.session_state.get("sidebar_closed"):
        st.session_state["sidebar_closed"] = True
        _run_script("""
            setTimeout(function() {
                var btn = window.parent.document.querySelector('[data-testid="stSidebarCollapseButton"] button');
                if (btn) btn.click();
            });
        """)

    if selection is None:
        st.session_state["sidebar_closed"] = False

    st.write("")
    with st.expander("Add new references datasets"):
        col1_side, col2_side = st.columns(2)

        with col1_side:
            if st.button("Single gene", width="stretch"):
                st.session_state["mode"] = "mono"
                st.session_state.pop("gene_count", None)

        with col2_side:
            if st.button("Multi-gene", width="stretch"):
                st.session_state["mode"] = "dual"
                st.session_state.pop("gene_count", None)

        adding_button = False

        # ====================================================================================
        # =======================================MONO=========================================
        # ====================================================================================

        if st.session_state.get("mode") == "mono":
            entry_name = st.text_input(
                "Enter the name of the entry",
                key=f"name_{st.session_state['form_key']}",
            )
            upload_file = st.file_uploader(
                "Upload the reference FASTA file",
                accept_multiple_files=True,
                type=["fasta", "fas", "fa", "txt"],
                key=f"fasta_{st.session_state['form_key']}",
            )

            st.divider()
            st.markdown(
                "**Pathogenicity configuration** *(optional - leave blank to skip)*"
            )

            cleavage_start = st.number_input(
                "bp before the virulence motif area",
                min_value=0,
                step=1,
                help="0-indexed nucleotide position where the cleavage/virulence site starts in the sequence.",
                key=f"cleavage_start_{st.session_state['form_key']}",
            )

            motif_file = st.file_uploader(
                "Upload virulence motif file",
                type=["csv", "txt"],
                help="CSV with columns: motif, label, type - where type is 'virulent' or 'avirulent'",
                key=f"csv_{st.session_state['form_key']}",
            )
            st.caption(
                "Expected format: `motif,label,type` - e.g. `RRQKRF,VFcs-1,virulent`"
            )
            st.divider()
            mono_but_1, mono_but_2 = st.columns([2, 1])
            with mono_but_1:
                adding_button = st.button(
                    "Add to the registry", type="primary", width="stretch"
                )
            with mono_but_2:
                clear_input_mono = st.button("Clear", width="stretch")
            st.write("")
            if clear_input_mono:
                st.session_state["form_key"] += 1
                st.rerun()

        # ====================================================================================
        # =======================================DUAL=========================================
        # ====================================================================================

        if st.session_state.get("mode") == "dual":
            entry_name = st.text_input(
                "Enter the name of the entry",
                key=f"name_{st.session_state['form_key']}",
            )

            if "gene_count" not in st.session_state:
                st.session_state["gene_count"] = 1

            for i in range(st.session_state["gene_count"]):
                st.divider()
                st.markdown(f"**Gene {i + 1}**")
                st.text_input(
                    "Gene name", key=f"gene_name_{i}_{st.session_state['form_key']}"
                )
                st.file_uploader(
                    "Fasta file(s)",
                    accept_multiple_files=True,
                    type=["fasta", "fas", "fa"],
                    key=f"gene_fasta_{i}_{st.session_state['form_key']}",
                )
                st.text_input(
                    "Genotype pattern (ex: 'H\\d+' for H1/H2/H3/...)",
                    key=f"gene_patern_{i}_{st.session_state['form_key']}",
                )
                st.write("")
                st.markdown(
                    "**Pathogenicity configuration** *(optional - leave blank to skip)*"
                )
                st.number_input(
                    "Cleavage start (optional)",
                    min_value=0,
                    step=1,
                    key=f"cleavage_{i}_{st.session_state['form_key']}",
                )
                st.file_uploader(
                    "Motif file (optional)",
                    type=["csv", "txt"],
                    key=f"motif_{i}_{st.session_state['form_key']}",
                )
                st.caption(
                    "Expected format: `motif,label,type` - e.g. `RRQKRF,VFcs-1,virulent`"
                )

            if st.button("+ Add gene"):
                st.session_state["gene_count"] += 1
                st.rerun()
            st.divider()
            multi_but_1, multi_but_2 = st.columns([2, 1])
            with multi_but_1:
                adding_button = st.button(
                    "Add to the registry", type="primary", width="stretch"
                )
            with multi_but_2:
                clear_input_multi = st.button("Clear", width="stretch")
            st.write("")
            if clear_input_multi:
                st.session_state["form_key"] += 1
                st.session_state["gene_count"] = 1
                st.rerun()

        # ====================================================================================
        # =====================================VALIDATION=====================================
        # ====================================================================================

        if adding_button:
            # =====================================================================MONO
            if st.session_state.get("mode") == "mono":
                if not upload_file:
                    st.error("Please select at least one FASTA file")
                elif not entry_name.strip():
                    st.error("Please enter a name")
                else:
                    try:
                        mig_report = create_mono_entry(
                            SEQ_FOLDER,
                            entry_name,
                            [(f.name, f.getbuffer().tobytes()) for f in upload_file],
                            cleavage_start=cleavage_start,
                            motif_bytes=(
                                motif_file.getbuffer().tobytes() if motif_file else None
                            ),
                        )
                    except RegistryError as exc:
                        st.error(str(exc))
                    except OSError as exc:
                        # Typiquement une installation dans Program Files :
                        # le dossier des entrées n'est pas accessible en écriture.
                        st.error(
                            f"Could not write the new entry: {exc}. "
                            "The application folder is probably read-only — "
                            "install it somewhere writable (e.g. your user folder)."
                        )
                    else:
                        st.session_state["form_key"] += 1
                        st.session_state["success_msg"] = f"Entry '{entry_name}' added!"
                        st.session_state["mig_reports"] = mig_report
                        st.rerun()

            # ======================================================================DUAL
            elif st.session_state.get("mode") == "dual":
                gene_count = st.session_state.get("gene_count", 1)
                entry_name_dual = entry_name.strip()

                # collecte des données de chaque gènes depuis la ss
                genes = []
                for i in range(gene_count):
                    genes.append(
                        {
                            "name": st.session_state.get(
                                f"gene_name_{i}_{st.session_state['form_key']}", ""
                            ).strip(),
                            "files": st.session_state.get(
                                f"gene_fasta_{i}_{st.session_state['form_key']}", []
                            ),
                            "pattern": st.session_state.get(
                                f"gene_patern_{i}_{st.session_state['form_key']}", ""
                            ).strip(),
                            "cleavage": st.session_state.get(
                                f"cleavage_{i}_{st.session_state['form_key']}", 0
                            ),
                            "motif": st.session_state.get(
                                f"motif_{i}_{st.session_state['form_key']}", None
                            ),
                        }
                    )

                # Validation des données
                if not entry_name_dual:
                    st.error("Please enter an entry name")
                elif any(not g["name"] for g in genes):
                    st.error("Please enter a name for each gene")
                elif any(not g["files"] for g in genes):
                    st.error("Please upload at least one FASTA per gene")

                else:
                    try:
                        mig_report = create_multi_entry(
                            SEQ_FOLDER,
                            entry_name_dual,
                            [
                                {
                                    "name": g["name"],
                                    "files": [
                                        (f.name, f.getbuffer().tobytes())
                                        for f in g["files"]
                                    ],
                                    "cleavage": g["cleavage"],
                                    "pattern": g["pattern"],
                                    "motif": (
                                        g["motif"].getbuffer().tobytes()
                                        if g["motif"]
                                        else None
                                    ),
                                }
                                for g in genes
                            ],
                        )
                    except RegistryError as exc:
                        st.error(str(exc))
                    except OSError as exc:
                        # Typiquement une installation dans Program Files :
                        # le dossier des entrées n'est pas accessible en écriture.
                        st.error(
                            f"Could not write the new entry: {exc}. "
                            "The application folder is probably read-only — "
                            "install it somewhere writable (e.g. your user folder)."
                        )
                    else:
                        st.session_state["form_key"] += 1
                        st.session_state["success_msg"] = (
                            f"Entry '{entry_name_dual}' added!"
                        )
                        st.session_state["mig_reports"] = mig_report
                        st.rerun()

        if "success_msg" in st.session_state:
            st.success(st.session_state["success_msg"])
            del st.session_state["success_msg"]
        if "mig_reports" in st.session_state:
            for fname, mig_stats in st.session_state["mig_reports"]:
                with st.expander(f"Migration report - {fname}"):
                    st.write(
                        f"**{mig_stats['converted']} / {mig_stats['input']}** sequences kept"
                    )
                    st.write(
                        f"- {mig_stats['duplicates']} dropped - duplicate sequence"
                    )
                    st.write(f"- {mig_stats['no_genotype']} dropped - missing genotype")
                    st.write(
                        f"- {mig_stats['malformed']} dropped - malformed header (<7 fields)"
                    )
                    if mig_stats.get("already_migrated"):
                        st.write(
                            f"- {mig_stats['already_migrated']} already in the "
                            "toolbox format, kept unchanged"
                        )
            del st.session_state["mig_reports"]
    st.divider()

    # ── Theme switcher ────────────────────────────────────────────────────────
    active_theme = current_theme()
    theme_choice = st.segmented_control(
        "Theme", ["Dark", "Light"], default=active_theme, key="theme_choice"
    )

    if theme_choice and theme_choice != active_theme:
        src = os.path.join(
            MISC_FOLDER, f"config_{'dark' if theme_choice == 'Dark' else 'light'}.toml"
        )
        # Le thème s'écrivait dans le dossier d'installation : refusé si
        # l'application est installée dans Program Files, et le bouton ne faisait
        # alors rien du tout. On se rabat sur la configuration Streamlit de
        # l'utilisateur, toujours accessible en écriture.
        written = None
        for destination in (PROJECT_THEME_CONFIG, USER_THEME_CONFIG):
            try:
                os.makedirs(os.path.dirname(destination), exist_ok=True)
                shutil.copy(src, destination)
                written = destination
                break
            except OSError:
                continue

        if written is None:
            st.error(
                "Could not save the theme: no writable configuration folder. "
                f"You can copy {src} to your .streamlit folder by hand."
            )
        else:
            st.info("Restart the app to apply the theme.")

    st.divider()

    st.markdown(
        "##### **If you encounter any issues feel free to report them "
        "[here](https://github.com/Soupirr/soupirr-global-genotyper/issues).**"
    )
    st.write("")
    st.link_button(
        "Documentation",
        "https://github.com/Soupirr/soupirr-global-genotyper/wiki/Getting-Started-%E2%80%90-Adding-a-New-Entry",
    )
    reset_button = st.button("Reset Cache", on_click=reset_app)
    # Version affichée : indispensable pour savoir ce qui tourne quand un utilisateur
    # remonte un bug (les releases sont publiées, le code ne les connaissait pas).
    st.caption(f"SGG v{__version__}")

    # Injection du titre dans la top bar (dans la sidebar pour ne pas polluer le layout principal)
    if selection:
        # json.dumps échappe tout : une entrée nommée avec une apostrophe, un
        # antislash ou un retour à la ligne cassait le script injecté.
        _escaped = json.dumps(selection)
        _gradient = (
            "linear-gradient(90deg,#007a66,#0066aa,#3355aa)"
            if active_theme == "Light"
            else "linear-gradient(90deg,#00c9a7,#0099cc,#6699cc)"
        )
        _script = f"""
            (function() {{
                var header = window.parent.document.querySelector('[data-testid="stHeader"]');
                if (!header) return;
                var el = header.querySelector('.entry-title-badge');
                if (!el) {{
                    el = window.parent.document.createElement('span');
                    el.className = 'entry-title-badge';
                    el.style.cssText = [
                        'position:absolute', 'left:50%', 'top:50%',
                        'transform:translate(-50%,-50%)',
                        'font-weight:600', 'letter-spacing:3px',
                        'font-size:1.9rem', 'white-space:nowrap',
                        'pointer-events:none',
                        'background:{_gradient}',
                        '-webkit-background-clip:text',
                        '-webkit-text-fill-color:transparent',
                    ].join(';');
                    header.appendChild(el);
                }}
                el.textContent = {_escaped};
                el.style.display = 'block';
            }})();
        """
    else:
        _script = """
            (function() {
                var el = window.parent.document.querySelector('.entry-title-badge');
                if (el) el.style.display = 'none';
            })();
        """
    _run_script(_script)

# ============================================================================
# TITRE

if selection is None:
    st.title("Soupirr's Genotyper")
    st.markdown("""
    Analyze Virus sequences to identify genotypes and pathogenicity.
    """)
    st.divider()
# ============================================================================
# TABS

if not selection:
    st.info(
        "No reference dataset is selected. Use the sidebar to pick one, or add a new entry."
    )

else:
    tabs = st.tabs(tab_labels)
    tab_analyze, tab_tree, tab_help, tab_val = tabs[0], tabs[1], tabs[2], tabs[3]
    selected_path = os.path.join(SEQ_FOLDER, selection)
    entry_config = load_entry_config(selected_path)
    with tab_help:
        stats_tab.render(selected_path, entry_config)
    with tab_analyze:
        analyze_tab.render(selected_path, entry_config)
    with tab_tree:
        tree_tab.render(selected_path)
    with tab_val:
        validation_tab.render(selected_path, entry_config)
# ============================================================================
