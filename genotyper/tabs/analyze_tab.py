"""Analyze Sequences tab."""

import os
import platform
import re
import time

import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from genotyper.analyzer import (
    FASTAParser,
    analyze_sequence,
    find_mutations,
    score_all,
    unpack_top_match,
)
from genotyper.config import NOTIFICATION_SOUND, chart_theme
from genotyper.exports import timestamped

if platform.system() == "Windows":
    import winsound


# Le son de fin d'analyse se chargeait depuis un chemin relatif : il ne marchait
# que si l'application était lancée depuis son propre dossier, et échouait
# silencieusement sinon.
def _play_done_sound():
    if platform.system() != "Windows" or not os.path.exists(NOTIFICATION_SOUND):
        return
    try:
        winsound.PlaySound(
            NOTIFICATION_SOUND, winsound.SND_FILENAME | winsound.SND_ASYNC
        )
    except RuntimeError:
        pass  # un son muet ne doit jamais interrompre une analyse


def _matrix_png_bytes(fig_matrix):
    """Rend la matrice en PNG sur fond blanc (lisible et imprimable)."""
    fig_export = go.Figure(fig_matrix)
    fig_export.update_layout(
        paper_bgcolor="white",
        plot_bgcolor="white",
        font={"color": "#111111"},
        margin={"t": 50, "l": 100, "r": 60, "b": 100},
    )
    fig_export.update_xaxes(
        tickfont={"color": "#111111"}, tickangle=-45, automargin=True
    )
    fig_export.update_yaxes(tickfont={"color": "#111111"}, automargin=True)
    fig_export.update_traces(
        colorbar={
            "title": {"text": "Similarity %", "font": {"color": "#111111"}},
            "tickfont": {"color": "#111111"},
        }
    )
    return fig_export.to_image(format="png", width=800, height=700)


# Étiquette d'un sélecteur ou d'un axe. Les étiquettes étaient simplement
# tronquées (20 caractères) : avec des en-têtes qui commencent pareil, elles
# devenaient identiques, et comme la sélection se faisait par recherche de
# l'étiquette, l'application affichait toujours la première séquence. Le numéro
# en préfixe garantit qu'elles restent distinctes.
def option_label(header: str, index: int, width: int = 24) -> str:
    text = str(header)
    if len(text) > width:
        text = text[: width - 1] + "…"
    return f"{index + 1}. {text}"


# La matrice était construite deux fois (mono et multi-gènes), avec les mêmes
# couleurs sombres codées en dur et les mêmes étiquettes tronquées à 10
# caractères — donc illisibles et ambiguës dès que les en-têtes se ressemblaient.
def similarity_matrix_figure(headers, sequences):
    colors = chart_theme()
    labels = [option_label(h, i, width=14) for i, h in enumerate(headers)]

    matrix = []
    for seq in sequences:
        matrix.append(score_all(seq, list(sequences), "pairwise"))

    hover_text = [
        [
            f"{headers[i]}<br>{headers[j]}<br>Similarity: {matrix[i][j]:.1f}%"
            for j in range(len(headers))
        ]
        for i in range(len(headers))
    ]

    fig = go.Figure(
        data=go.Heatmap(
            z=matrix,
            x=labels,
            y=labels,
            colorscale="RdYlGn_r",
            zmid=85,
            text=[[f"{val:.2f}%" for val in row] for row in matrix],
            texttemplate="%{text}",
            textfont={"size": 10},
            colorbar={"title": "Similarity %"},
            hovertext=hover_text,
            hovertemplate="%{hovertext}<extra></extra>",
        )
    )
    fig.update_layout(
        height=500,
        width=640,
        plot_bgcolor=colors["plot"],
        paper_bgcolor=colors["paper"],
        font={"color": colors["text"]},
        margin={"t": 40, "l": 50, "r": 50, "b": 50},
    )
    return fig


# Téléchargement plutôt qu'écriture dans un dossier du serveur : l'utilisateur
# récupère le fichier dans son navigateur, y compris si l'application n'est pas
# lancée sur sa machine. Le PNG n'est calculé qu'à la demande (~3 s).
def matrix_download_button(fig_matrix, stem: str) -> None:
    state_key = f"png_{stem}"
    if st.button("Prepare PNG export", key=f"prepare_{stem}"):
        try:
            st.session_state[state_key] = _matrix_png_bytes(fig_matrix)
        except Exception as exc:  # noqa: BLE001 - kaleido absent ou en échec
            st.session_state.pop(state_key, None)
            st.error(f"Could not render the PNG: {exc}")
    if state_key in st.session_state:
        st.download_button(
            "Download matrix (PNG)",
            data=st.session_state[state_key],
            file_name=timestamped(stem, "png"),
            mime="image/png",
            key=f"download_{stem}",
        )


# Affichage d'un cadre de lecture. Cette fonction existait en double (mono et
# multi-gènes) et recherchait elle-même la position du motif, avec une méthode
# différente de celle de l'analyse : elle surlignait la PREMIÈRE occurrence,
# alors que le verdict retient celle la plus proche du site attendu. Sur une
# séquence avec deux occurrences, le surlignage ne montrait donc pas le motif
# qui a décidé du résultat. On réutilise maintenant la position calculée par
# l'analyse (motif_position).
def display_reading_frame(cleavage: dict) -> None:
    if not cleavage["cleavage_region_found"]:
        st.warning("Could not analyze cleavage site. Sequence may be incomplete.")
        return

    colors = chart_theme()
    motif = cleavage["motif_type"]
    protein = cleavage["cleavage_protein"] or ""
    match_idx = cleavage.get("motif_position")
    motif_found = match_idx is not None and bool(motif)

    box = (
        "font-size:20px; text-align:center; font-family:monospace; "
        f"background-color:{colors['plot']}; padding:8px; border-radius:4px; "
        f"border:1px solid {colors['border']}; color:{colors['text']};"
    )

    col1, col2, col3 = st.columns([3, 1, 1])
    with col1:
        st.write("**Cleavage Region (protein):**")
        if motif_found:
            before = protein[:match_idx]
            matched = protein[match_idx : match_idx + len(motif)]
            after = protein[match_idx + len(motif) :]
            st.markdown(
                f"<div style='{box}'>{before}"
                f"<span style='color:#00dac7'>{matched}</span>{after}</div>",
                unsafe_allow_html=True,
            )
        else:
            st.markdown(f"<div style='{box}'>{protein}</div>", unsafe_allow_html=True)
    with col2:
        st.write("**Motif Found:**")
        st.code(motif if motif_found else "Not found", language="text")
    with col3:
        st.write("**Motif Category:**")
        st.code(f"{cleavage['motif_category'] or 'Unknown'}", language="text")

    pathogenicity = cleavage["pathogenicity"]
    if pathogenicity == "Undetermined":
        st.warning("Undetermined")
        st.write(
            "No known cleavage site motif was found in the expected region. "
            "The sequence may be incomplete or represent an unusual strain."
        )
    else:
        st.info(f"**{pathogenicity.capitalize()}**")


# ============================================================================
# Mutations nucléotidiques
# ============================================================================

MUTATION_COLUMNS = {
    "position": "Position",
    "reference": "Reference",
    "query": "Query",
    "kind": "Type",
    "change": "Substitution",
    "codon": "Codon",
    "amino_acid": "Amino acid",
    "effect": "Effect",
    "in_cleavage_region": "Cleavage site",
}


# Un même couple (séquence, référence) est recalculé à chaque interaction avec
# un widget : 0,2 s à chaque clic sur un filtre. Le cache l'évite, et la
# fonction appelée ne connaît pas Streamlit.
@st.cache_data(show_spinner=False, max_entries=32)
def _mutations(query_sequence, reference_sequence, frame_offset, cleavage_start):
    return find_mutations(
        query_sequence,
        reference_sequence,
        frame_offset=frame_offset,
        cleavage_start=cleavage_start,
    )


def mutations_dataframe(mutations: list[dict]) -> pd.DataFrame:
    frame = pd.DataFrame(mutations, columns=list(MUTATION_COLUMNS))
    frame["in_cleavage_region"] = frame["in_cleavage_region"].map(
        lambda flag: "Yes" if flag else ""
    )
    return frame.rename(columns=MUTATION_COLUMNS)


def display_mutations(result, query_sequence, references, config, key_prefix) -> None:
    """Mutations de la séquence analysée par rapport à UNE référence.

    Par défaut sa meilleure correspondance : c'est la comparaison qui a un sens
    sans rien configurer, et le reste (autre référence, cadre de lecture,
    filtres) est replié pour ne pas encombrer."""
    st.subheader("Nucleotide Mutations")

    matches = result.get("genotype_matches") or []
    if not matches or not references:
        st.info("No reference to compare with.")
        return

    best_header = unpack_top_match(matches[0])["best_header"]
    headers = list(references)
    with st.expander("Options"):
        reference_header = st.selectbox(
            "Compare with",
            headers,
            index=headers.index(best_header) if best_header in headers else 0,
            key=f"{key_prefix}_ref",
            help="Any reference of this dataset. Default: the best match.",
        )
        frame_offset = (
            st.radio(
                "Reading frame",
                [1, 2, 3],
                horizontal=True,
                key=f"{key_prefix}_frame",
                help="Where the first codon of the reference starts. Only affects "
                "the codon, amino acid and effect columns.",
            )
            - 1
        )
        only_coding = st.checkbox(
            "Protein-changing only",
            value=False,
            key=f"{key_prefix}_coding",
            help="Hide synonymous substitutions.",
        )
        cleavage_only = False
        if config.get("cleavage_start") is not None:
            cleavage_only = st.checkbox(
                "Cleavage site only",
                value=False,
                key=f"{key_prefix}_cleavage",
            )

    with st.spinner("Comparing with the reference..."):
        report = _mutations(
            query_sequence,
            references[reference_header],
            frame_offset,
            config.get("cleavage_start"),
        )

    mutations = report["mutations"]
    substitutions = [m for m in mutations if m["kind"] == "Substitution"]
    col1, col2, col3, col4 = st.columns(4)
    with col1:
        st.metric("Mutations", len(mutations))
    with col2:
        st.metric("Substitutions", len(substitutions))
    with col3:
        st.metric("Insertions / deletions", len(mutations) - len(substitutions))
    with col4:
        st.metric(
            "Identity",
            "-" if report["identity"] is None else f"{report['identity']}%",
        )

    if report["covered_length"] < report["reference_length"]:
        st.warning(
            f"The query only covers positions {report['covered_start']}-"
            f"{report['covered_end']} of the reference "
            f"({report['reference_length']} bp). What it does not cover is not "
            "reported as a deletion."
        )

    shown = mutations
    if only_coding:
        shown = [m for m in shown if m["effect"] not in ("Synonymous", "")]
    if cleavage_only:
        shown = [m for m in shown if m["in_cleavage_region"]]

    if not mutations:
        st.success("No difference with this reference over the covered region.")
        return
    if not shown:
        st.info("No mutation left with these filters.")
    else:
        # Les compteurs ci-dessus décrivent la comparaison entière : sans cette
        # ligne, un tableau filtré semblait les contredire.
        if len(shown) < len(mutations):
            st.caption(f"Showing {len(shown)} of {len(mutations)} mutations.")
        # Hauteur laissée à Streamlit ("auto") : le tableau fait la taille de son
        # contenu, jusqu'à dix lignes, puis défile. Une hauteur fixe donnait un
        # grand cadre vide quand il n'y avait qu'une mutation.
        st.dataframe(mutations_dataframe(shown), width="stretch", hide_index=True)

    st.caption(
        f"Positions are counted on the reference **{reference_header}**, from 1. "
        "Identity is measured over compared positions only, so insertions and "
        "deletions are excluded from it"
        + (
            f" — {report['ambiguous_positions']} ambiguous position(s) (N, R, Y…) "
            "are excluded too."
            if report["ambiguous_positions"]
            else "."
        )
    )

    full = mutations_dataframe(mutations)
    st.download_button(
        "Download mutations (CSV)",
        data=full.to_csv(index=False).encode("utf-8"),
        file_name=timestamped(f"mutations_{result['input_header']}", "csv"),
        mime="text/csv",
        key=f"{key_prefix}_csv",
    )
    # repris tel quel par le rapport HTML, comme les figures de l'arbre
    st.session_state.setdefault("report_mutation_tables", {})[
        result["input_header"]
    ] = (reference_header, full)


def display_reading_frames(result: dict) -> None:
    frames = st.tabs(["Main Reading Frame", "Reading Frame +1", "Reading Frame -1"])
    for tab, key in zip(
        frames, ("cleavage_main", "cleavage_plus_one", "cleavage_minus_one")
    ):
        with tab:
            display_reading_frame(result[key])


# ============================================================================

# Charge les datasets de référence / reset les dictionnaires
_FASTA_EXTS = {".fasta", ".fas", ".fa", ".txt"}


# Charge les datasets de référence / reset les dictionnaires
@st.cache_resource
def load_all_references(path):
    # Détection si multi gene avec detection de dossier classique
    subdir = [f for f in os.listdir(path) if os.path.isdir(os.path.join(path, f))]
    if subdir:
        # mode multi-gene
        genes_ref = {}
        genes_count = {}
        all_errors = []
        for gene in sorted(subdir):
            # reset des variables pour chaque gene
            gene_path = os.path.join(path, gene)  # le path avec les dossiers
            combined = {}  # combine le parsing des differents fasta des genes
            errors = []
            fas_file = [
                f
                for f in os.listdir(gene_path)
                if os.path.splitext(f)[1].lower() in _FASTA_EXTS
            ]  # splitext sépare le nom du fichier de son extension
            for filename in fas_file:
                try:
                    seqs = FASTAParser.parse_file(os.path.join(gene_path, filename))
                    if seqs:
                        combined.update(seqs)
                except (OSError, ValueError, UnicodeDecodeError) as e:
                    errors.append(
                        f"{gene}/{filename}: {e}"
                    )  # si un fichier ne passe pas il est retourné
            genes_ref[gene] = (
                combined  # on remplis le dictionnaire genes_ref avec les listes combined
            )
            genes_count[gene] = len(combined)  # on compte juste le nombre de gene
            all_errors.extend(errors)
        total = sum(genes_count.values())
        return genes_ref, len(subdir), total, all_errors

    else:
        # mode mono gene
        combined_sequences = {}  # dictionnaire qui contient les séquences
        errors = []
        fas_files = [
            f for f in os.listdir(path) if os.path.splitext(f)[1].lower() in _FASTA_EXTS
        ]
        for filename in fas_files:
            try:
                seqs = FASTAParser.parse_file(os.path.join(path, filename))
                if seqs:
                    combined_sequences.update(seqs)
            except (OSError, ValueError, UnicodeDecodeError) as e:
                errors.append(f"{filename}: {e}")
        return combined_sequences, len(fas_files), len(combined_sequences), errors


# ============================================================================


def _combined_genotype(gene_results, gene_configs):
    # Extrait et combine les génotypes de chaque gène via regex
    parts = []
    for gene, result in gene_results.items():
        config = gene_configs.get(gene, {})
        pattern = config.get("genotype_pattern", "")
        if not result["genotype_matches"]:
            parts.append("?")
            continue
        top_geno = result["genotype_matches"][0][0]  # génotype du meilleur match
        if pattern:
            m_reg = re.search(pattern, top_geno)
            parts.append(m_reg.group(0) if m_reg else top_geno)
        else:
            parts.append(top_geno)
    return "".join(parts)


# ============================================================================

# Libellés courts des statuts d'attribution (voir analyze_sequence)
STATUS_LABEL = {
    "assigned": "OK",
    "low_coverage": "low coverage",
    "unassigned": "unassigned",
    "no_reference": "no reference",
}


# Message à afficher quand le résultat ne doit pas être lu comme une attribution
# fiable. Renvoie None quand tout va bien.
def assignment_notice(result) -> str | None:
    status = result.get("assignment_status")
    if status == "low_coverage":
        return (
            f"⚠ Partial sequence: {result['coverage']:.0%} of the reference length "
            f"(median {result['median_ref_length']} bp, minimum "
            f"{result['min_coverage']:.0%}). Similarity is measured on the overlapping "
            "region only, so a high score here does **not** confirm the genotype. "
            "Treat the call as indicative."
        )
    if status == "unassigned":
        return (
            "⚠ Unassigned: the best reference stays below the similarity floor set for "
            "this dataset. The query may belong to a genotype absent from the database."
        )
    if status == "no_reference":
        return "⚠ No reference sequence could be compared."
    return None


# ============================================================================


def render(path, config=None):
    references, _files_count, total_count, load_errors = load_all_references(path)
    pathogenicity_config = config or {}

    # Détection si l'entré est mono ou multi
    is_multi = bool(pathogenicity_config.get("multi", False))

    st.header(
        f"Sequence Analyzer Tool \u00a0\u00a0\u00a0({total_count} Sequences Loaded)",
        help="files can be found in '.../data/sequences/*'",
    )

    if (
        not references or total_count == 0
    ):  # Failsafe si il n'y a pas les fasta dans le dossier
        st.error("Error: Could not load any reference datasets")
        for error in load_errors:
            st.warning(f"⚠ {error}")
        st.info("""
        **How to fix:**
        1. Download the reference datasets from: https://www.ncbi.nlm.nih.gov/labs/virus/vssi/#/
        2. Place these files in the "sequences" folder
        3. Restart the app
        """)
        st.stop()

    st.divider()

    # layout: Configuration sur la gauche, Input/Results sur la droite
    col_config, col_content = st.columns([0.2, 0.8])

    with col_config:
        st.subheader("⚙ Configuration")

        similarity_method = (
            st.radio(  # bouton radio pour selectionner la méthode d'analyse
                "Similarity Method",
                ["Pairwise", "Hamming"],
                help=(
                    "Hamming: position-by-position comparison, fast, needs sequences "
                    "already aligned to the references. Pairwise: Needleman-Wunsch "
                    "alignment with free end gaps, handles insertions and deletions."
                ),
            )
        )

        # Avertissement propre à la méthode Hamming
        if "Hamming" in similarity_method:
            st.warning(
                "Faster but only works if sequences are already aligned to references."
            )

        st.write("")

        # Scroll pour choisir le nombre de Matches à afficher
        top_n_matches = st.slider(
            "Number of Top Matches",
            min_value=1,
            max_value=10,
            value=3,
            help="Show this many best-matching genotypes  (Default = 3)",
        )

        st.write("")

        show_matrix = st.checkbox(
            "Compute Similarity Matrix",
            value=True,
            help="This should be turned off when analysing more than ~20 sequences at once",
        )

    method = "hamming" if "Hamming" in similarity_method else "pairwise"

    with col_content:
        st.subheader("Input Sequence")

        # ================================================================ MULTI-GÈNE
        if is_multi:
            gene_names = list(references.keys())
            gene_configs = pathogenicity_config.get("genes", {})

            def clear_input_multi():
                for k in [
                    "multi_results",
                    "trees",
                    "load_tree",
                    "n_neighbours",
                    "combined_tree",
                    "report_tree_figs",
                    "report_html",
                    "report_matrix_fig",
                    "report_export_df",
                    "report_mutation_tables",
                ]:
                    st.session_state.pop(k, None)
                for gene in gene_names:
                    st.session_state[f"fasta_input_{gene}"] = ""

            with st.form("analyze_from_multi", border=False):
                # une colonne d'input par gene
                cols = st.columns(len(gene_names))
                gene_inputs = {}
                for col, gene in zip(cols, gene_names):
                    with col:
                        paste_tab, upload_tab = st.tabs(
                            [f"Gene **{gene}**", "Upload File"]
                        )
                        with paste_tab:
                            gene_inputs[gene] = st.text_area(
                                f"Gene **{gene}**",
                                height=200,
                                placeholder=">specimen_1\nATGGGC...",
                                key=f"fasta_input_{gene}",
                                label_visibility="collapsed",
                            )
                        with upload_tab:
                            st.file_uploader(
                                f"FASTA file for {gene}",
                                type=["fasta", "fas", "fa", "txt"],
                                key=f"fasta_upload_{gene}",
                            )
                col_btn1, col_btn2 = st.columns([0.7, 0.3])
                with col_btn1:
                    analyze_button = st.form_submit_button(
                        "Analyze Sequence", type="primary", width="stretch"
                    )
                with col_btn2:
                    st.form_submit_button(
                        "Clear Input", width="stretch", on_click=clear_input_multi
                    )

            if analyze_button:
                for elements in ["multi_results", "trees", "load_tree"]:
                    st.session_state.pop(elements, None)

                # Résolution fichier uploadé vs texte collé
                for gene in gene_names:
                    uploaded = st.session_state.get(f"fasta_upload_{gene}")
                    if uploaded:
                        gene_inputs[gene] = uploaded.read().decode("utf-8")

                # Validation que tout les gènes ont un FASTA
                if any(not v or not v.strip() for v in gene_inputs.values()):
                    st.error("Please provide sequences for all genes.")
                elif any(not v.strip().startswith(">") for v in gene_inputs.values()):
                    st.error("All inputs must be in FASTA format (start with '>').")
                else:
                    # Parsing de tout les gènes -> dict {header: seq}
                    gene_sequences = {
                        gene: FASTAParser.parse_text(fasta)
                        for gene, fasta in gene_inputs.items()
                    }

                    # Verification que chaque gène à le meme nombres de séquences
                    counts = {gene: len(seqs) for gene, seqs in gene_sequences.items()}
                    if len(set(counts.values())) > 1:
                        details = ", ".join(f"{g}: {c}" for g, c in counts.items())
                        st.error(
                            f"Each gene must have the same amount of sequences. Got:{details}"
                        )
                    else:
                        # Partie de l'analyse
                        n_specimens = next(iter(counts.values()))
                        progress_bar = st.progress(0, text="Starting Analysis ...")
                        start_time = time.time()
                        multi_results = []

                        for idx in range(n_specimens):
                            # Progress bar
                            progress_bar.progress(
                                (idx + 1) / n_specimens,
                                text=f"Analyzing specimen {idx + 1}/{n_specimens}...",
                            )

                            # Analyse par gène pour une entry
                            gene_results = {}
                            for gene in gene_names:
                                headers = list(gene_sequences[gene].keys())
                                seqs = list(gene_sequences[gene].values())
                                header, seq = headers[idx], seqs[idx]
                                gene_results[gene] = analyze_sequence(
                                    input_fasta=f">{header}\n{seq}",
                                    reference_sequences=references[gene],
                                    top_matches=top_n_matches,
                                    similarity_method=method,
                                    pathogenicity_config=gene_configs.get(gene, {}),
                                )

                            # combinaisons des génotypes par regex
                            combined_geno_multi = _combined_genotype(
                                gene_results, gene_configs
                            )
                            multi_results.append(
                                {
                                    "genes": gene_results,
                                    "combined_genotype": combined_geno_multi,
                                }
                            )

                        _play_done_sound()

                        progress_bar.progress(1, text="Analysis complete!")
                        progress_bar.empty()
                        st.session_state["multi_results"] = multi_results
                        st.session_state["elapsed_time"] = time.time() - start_time
                        st.session_state["method"] = method
                        st.session_state["multi_gene_sequences"] = gene_sequences
                        st.rerun()

        # ================================================================ MONO
        else:
            input_fasta = None

            def clear_input():
                st.session_state["fasta_input_area"] = ""
                for k in [
                    "all_sequences",
                    "all_results",
                    "trees",
                    "load_tree",
                    "n_neighbours",
                    "combined_tree",
                    "report_tree_figs",
                    "report_html",
                    "report_matrix_fig",
                    "report_export_df",
                    "report_mutation_tables",
                ]:
                    st.session_state.pop(k, None)

            with st.form("analyze_form", border=False):
                input_tab1, input_tab2 = st.tabs(["Paste FASTA", "Upload File"])

                # Input sous forme de texte
                with input_tab1:
                    input_fasta = st.text_area(
                        "Paste your sequence in FASTA format:",
                        height=200,
                        placeholder=">your_sequence_name\nATGGGCTCCAGATCCTCTAC...",
                        help="Should be a complete gene sequence",
                        key="fasta_input_area",
                    )

                # Input via upload de fichier
                with input_tab2:
                    uploaded_file = st.file_uploader(  # fichier ouvert en mode binaire.
                        "Or upload a FASTA file", type=["fasta", "fas", "fa", "txt"]
                    )
                    if uploaded_file:
                        input_fasta = uploaded_file.read().decode(
                            "utf-8"
                        )  # transforme le fichier uploadé (bytes) en texte

                # bouton d'analyse
                col_btn1, col_btn2 = st.columns([0.7, 0.3])
                with col_btn1:
                    analyze_button = st.form_submit_button(
                        "Analyze Sequences", type="primary", width="stretch"
                    )
                # bouton de reset
                with col_btn2:
                    st.form_submit_button(
                        "Clear Input",
                        width="stretch",
                        on_click=clear_input,
                    )

            if analyze_button:
                for k in [
                    "load_tree",
                    "n_neighbours",
                    "combined_tree",
                    "report_tree_figs",
                    "report_html",
                    "report_matrix_fig",
                    "report_export_df",
                    "report_mutation_tables",
                ]:
                    st.session_state.pop(k, None)

                if not input_fasta or input_fasta.strip() == "":
                    st.error("Please provide a sequence to analyze")
                elif not input_fasta.strip().startswith(">"):
                    st.error(
                        "The input must be in FASTA format: a header line starting "
                        "with '>', then the sequence."
                    )
                else:
                    all_sequences = FASTAParser.parse_text(input_fasta)
                    all_results = []
                    start_time = time.time()
                    progress_bar = st.progress(0, text="Starting analysis...")
                    for index, (header, sequence) in enumerate(all_sequences.items()):
                        progress = (index + 1) / len(all_sequences)
                        progress_bar.progress(
                            progress,
                            text=f"Analyzing {index + 1}/{len(all_sequences)}: {header[:30]}...",
                        )
                        result = analyze_sequence(
                            input_fasta=f">{header}\n{sequence}",
                            reference_sequences=references,
                            top_matches=top_n_matches,
                            similarity_method=method,
                            pathogenicity_config=pathogenicity_config,
                        )
                        all_results.append(result)
                    _play_done_sound()
                    progress_bar.progress(1, text="Analysis complete!")
                    progress_bar.empty()

                    # sauvegarde des informations de l'analyse
                    st.session_state["all_results"] = all_results
                    st.session_state["all_sequences"] = all_sequences
                    st.session_state["elapsed_time"] = time.time() - start_time
                    st.session_state["method"] = method

    # ======================================================== RÉSULTATS MULTI-GÈNE

    if (
        is_multi
        and "multi_results" in st.session_state
        and st.session_state["multi_results"]
    ):
        multi_results = st.session_state["multi_results"]
        elapsed_time = st.session_state.get("elapsed_time", 0)
        method = st.session_state.get("method", "pairwise")

        st.write("")
        st.success(f"Analysis of {len(multi_results)} specimen(s) completed!")
        st.info(f"Analysis took **{elapsed_time:.2f} seconds**")
        st.divider()

        # Sélection du specimen via segmented control. On sélectionne par indice :
        # chercher l'étiquette renvoyait le premier spécimen dès que deux
        # en-têtes commençaient pareil.
        specimen_headers = [
            next(iter(r["genes"].values()))["input_header"] for r in multi_results
        ]
        selected_idx = st.segmented_control(
            "Specimen",
            list(range(len(multi_results))),
            default=0,
            format_func=lambda i: option_label(specimen_headers[i], i),
            key="multi_specimen_select",
        )
        if selected_idx is None:
            selected_idx = 0
        specimen = multi_results[selected_idx]

        gene_results = specimen["genes"]
        combined_geno = specimen["combined_genotype"]

        # affichage  des génotypes combiné
        st.markdown(
            f"""
            <div style='text-align:center; padding:20px;
                        border:2px solid rgba(0,201,167,0.4);
                        border-radius:10px;
                        background:rgba(0,201,167,0.04);
                        max-width:350px; margin:0 auto;
                        box-sizing:border-box;'>
                <div style='font-size:0.85em; color:#888; margin-bottom:8px;'>
                    Identified Genotype
                </div>
                <div style='font-size:2.5em; font-weight:bold;
                            color:rgba(0,201,167,0.8); letter-spacing:4px;'>
                    {combined_geno}
                </div>
            </div>
        """,
            unsafe_allow_html=True,
        )

        # un sous onglet par gene
        gene_tabs = st.tabs(list(gene_results.keys()))
        for gene_tab, (gene, result) in zip(gene_tabs, gene_results.items()):
            with gene_tab:
                col1_multi, col2_multi = st.columns([0.8, 0.2])
                with col1_multi:
                    st.write(f"**Header:** {result['input_header']}")
                with col2_multi:
                    st.write(f"**Length:** {result['sequence_length']} bp")

                st.divider()
                st.subheader("Genotype Identification")
                matches = result["genotype_matches"]
                if matches:
                    top_match = unpack_top_match(matches[0])
                    col1x, col2x, col3x, col4x, col5x = st.columns(5)
                    with col1x:
                        st.metric("Best Match Genotype", top_match["genotype"])
                    with col2x:
                        st.metric("Reference Sequences", top_match["sample_count"])
                    with col3x:
                        st.metric("Avg Match Score", f"{top_match['avg_similarity']}%")
                    with col4x:
                        st.metric("Best Match Score", f"{top_match['best_score']}%")
                    with col5x:
                        st.metric(
                            "Similarity Method",
                            "Hamming" if method == "hamming" else "Pairwise",
                        )
                    notice_multi = assignment_notice(result)
                    if notice_multi:
                        st.warning(notice_multi)

                    if method == "hamming" and top_match["avg_similarity"] < 95:
                        st.warning(
                            "⚠ Average Similarity below 95% — consider Pairwise method."
                        )

                    matches_df = pd.DataFrame(
                        matches,
                        columns=[
                            "Genotype",
                            "Avg Similarity (%)",
                            "Reference Count",
                            "Best Match Header",
                            "Best Match Score (%)",
                        ],
                    )
                    matches_df = matches_df[
                        [
                            "Genotype",
                            "Avg Similarity (%)",
                            "Best Match Score (%)",
                            "Best Match Header",
                            "Reference Count",
                        ]
                    ]
                    st.dataframe(matches_df, width="stretch", hide_index=True)
                st.divider()

                st.subheader("Pathogenicity Analysis")
                if not result.get("pathogenicity_configured"):
                    st.info("No pathogenicity configuration for this gene.")
                else:
                    display_reading_frames(result)

                st.divider()
                gene_sequences = st.session_state.get("multi_gene_sequences", {}).get(
                    gene, {}
                )
                display_mutations(
                    result,
                    gene_sequences.get(result["input_header"], ""),
                    references.get(gene, {}),
                    pathogenicity_config.get("genes", {}).get(gene, {}),
                    key_prefix=f"mut_multi_{gene}_{selected_idx}",
                )

        if show_matrix and "multi_gene_sequences" in st.session_state:
            multi_gene_sequences = st.session_state["multi_gene_sequences"]
            n_specimens = len(next(iter(multi_gene_sequences.values())))
            if n_specimens > 1:
                st.divider()
                st.subheader("Input Sequences Comparison Matrix")
                matrix_gene_tabs = st.tabs(list(multi_gene_sequences.keys()))
                for matrix_tab, (gene, gene_seqs) in zip(
                    matrix_gene_tabs, multi_gene_sequences.items()
                ):
                    with matrix_tab:
                        headers = list(gene_seqs.keys())
                        seqs = list(gene_seqs.values())
                        fig_matrix = similarity_matrix_figure(headers, seqs)
                        st.plotly_chart(
                            fig_matrix, width="content", key=f"matrix_{gene}"
                        )
                        matrix_download_button(fig_matrix, f"matrix_{gene}")

        st.divider()
        st.subheader("Full Analysis Details")
        export_rows = []
        for specimen in multi_results:
            gene_results = specimen["genes"]
            row = {"Combined Genotype": specimen["combined_genotype"]}
            for gene, result in gene_results.items():
                matches = result["genotype_matches"]
                top = unpack_top_match(matches[0]) if matches else None
                row[f"{gene} - Header"] = result["input_header"]
                row[f"{gene} - Best Match"] = top["genotype"] if top else "N/A"
                row[f"{gene} - Avg Score (%)"] = top["avg_similarity"] if top else "N/A"
                row[f"{gene} - Best Score (%)"] = top["best_score"] if top else "N/A"
                if result.get("pathogenicity_configured"):
                    # Verdict = cadre principal uniquement (voir le mode mono)
                    row[f"{gene} - Pathogenicity"] = result["cleavage_main"][
                        "pathogenicity"
                    ]
            # Une seule colonne de statut pour le spécimen : la liste des gènes dont le
            # génotype n'est pas interprétable tel quel (couverture, plancher, références)
            flagged = [
                f"{gene} ({STATUS_LABEL.get(res['assignment_status'], res['assignment_status'])})"
                for gene, res in gene_results.items()
                if res.get("assignment_status") != "assigned"
            ]
            row["Status"] = "OK" if not flagged else ", ".join(flagged)
            export_rows.append(row)
        export_df = pd.DataFrame(export_rows)
        st.dataframe(export_df, width="stretch", hide_index=True)
        st.session_state["report_export_df"] = export_df

        # ============================================================= RÉSULTATS MONO

    elif (
        not is_multi
        and "all_results" in st.session_state
        and st.session_state["all_results"]
    ):
        all_results = st.session_state["all_results"]
        all_sequences = st.session_state.get("all_sequences", {})
        method = st.session_state.get("method", "hamming")
        elapsed_time = st.session_state.get("elapsed_time", 0)

        st.write("")
        st.success(f"Analysis of {len(all_results)} sequence(s) completed!")
        st.info(f"Analysis took **{elapsed_time:.2f} seconds**")
        st.divider()

        # Sélection de la séquence via segmented control, par indice : voir le
        # commentaire du mode multi-gènes (deux en-têtes au même début donnaient
        # deux étiquettes identiques et la mauvaise séquence était affichée).
        seq_headers = [r["input_header"] for r in all_results]
        selected_idx = st.segmented_control(
            "Sequence",
            list(range(len(all_results))),
            default=0,
            format_func=lambda i: option_label(seq_headers[i], i),
            key="mono_seq_select",
        )
        if selected_idx is None:
            selected_idx = 0
        results = all_results[selected_idx]

        st.subheader("Sequence Information")
        col1, col2 = st.columns([0.8, 0.2])
        with col1:
            st.write(f"**Header:** {results['input_header']}")
        with col2:
            st.write(f"**Length:** {results['sequence_length']} bp")
        st.divider()

        st.subheader("Genotype Identification")
        matches = results["genotype_matches"]

        if matches:
            top_match_raw = matches[0]
            top_match = unpack_top_match(top_match_raw)
            col1, col2, col3, col4, col5 = st.columns(5)
            with col1:
                st.metric("Best Match Genotype", top_match["genotype"])
            with col2:
                st.metric("Reference Sequences", top_match["sample_count"])
            with col3:
                st.metric("Avg Match Score", f"{top_match['avg_similarity']}%")
            with col4:
                st.metric("Best Match Score", f"{top_match['best_score']}%")
            with col5:
                st.metric(
                    "Similarity Method",
                    "Hamming" if "Hamming" in similarity_method else "Pairwise",
                )

            notice = assignment_notice(results)
            if notice:
                st.warning(notice)

            if method == "hamming" and matches and top_match["avg_similarity"] < 95:
                st.warning(
                    "⚠ Average Similarity score is below 95% - result may not be interpretable with the Hamming method. "
                    "Consider using the Pairwise method for more accurate results."
                )

            st.write("**Top Matching Genotypes:**")
            matches_df = pd.DataFrame(
                matches,
                columns=[
                    "Genotype",
                    "Avg Similarity (%)",
                    "Reference Count",
                    "Best Match Header",
                    "Best Match Score (%)",
                ],
            )
            matches_df = matches_df[
                [
                    "Genotype",
                    "Avg Similarity (%)",
                    "Best Match Score (%)",
                    "Best Match Header",
                    "Reference Count",
                ]
            ]
            st.dataframe(matches_df, width="stretch", hide_index=True)
            st.caption(
                "Reference Count = number of reference sequences for each genotype in reference Dataset"
            )

        st.divider()

        st.subheader("Pathogenicity Analysis")

        if not results.get("pathogenicity_configured"):
            st.info(
                "No pathogenicity configuration for this entry. "
                "Add a cleavage site position and motif file when creating the entry to enable this analysis."
            )
        else:
            display_reading_frames(results)

            st.caption(
                "Pathogenicity prediction is based on cleavage site motif matching and should be "
                "interpreted as indicative only. Results must be validated by biological assays "
                "before any clinical or regulatory conclusion."
            )

        st.divider()
        display_mutations(
            results,
            all_sequences[results["input_header"]],
            references,
            config or {},
            key_prefix=f"mut_mono_{selected_idx}",
        )

        # Matrice de similitude
        if len(all_sequences) > 1 and show_matrix:
            st.divider()
            st.subheader("Input Sequences Comparison Matrix")

            fig_matrix = similarity_matrix_figure(
                list(all_sequences.keys()), list(all_sequences.values())
            )
            st.plotly_chart(fig_matrix, width="content")
            matrix_download_button(fig_matrix, "matrix")
            st.session_state["report_matrix_fig"] = fig_matrix

        st.divider()
        st.subheader("Full Analysis Details:")

        export_rows = []  # Tableau de fin
        for results in all_results:
            matches = results["genotype_matches"]
            # Le verdict vient UNIQUEMENT du cadre principal : un motif trouvé dans un
            # cadre décalé est un indice de décalage de lecture, pas une pathogénicité.
            # Les cadres décalés restent consultables dans les onglets ci-dessus.
            main_cleavage = results["cleavage_main"]
            has_call = main_cleavage["pathogenicity"] not in (
                "Undetermined",
                "Not configured",
            )
            shifted_hits = [
                label
                for cleavage, label in (
                    (results["cleavage_plus_one"], "+1"),
                    (results["cleavage_minus_one"], "-1"),
                )
                if cleavage["pathogenicity"] not in ("Undetermined", "Not configured")
            ]

            top = unpack_top_match(matches[0]) if matches else None
            export_rows.append(
                {
                    "Header": results["input_header"],
                    "Length": results["sequence_length"],
                    "Best Genotype": top["genotype"] if top else "N/A",
                    "Ref Seq": top["sample_count"] if top else "N/A",
                    "Avg Match Score (%)": top["avg_similarity"] if top else "N/A",
                    "Best Match Score (%)": top["best_score"] if top else "N/A",
                    "Coverage (%)": round(results["coverage"] * 100, 1),
                    "Status": STATUS_LABEL.get(
                        results["assignment_status"], results["assignment_status"]
                    ),
                    "Pathogenicity": main_cleavage["pathogenicity"],
                    "Cleavage Motif": main_cleavage["motif_type"]
                    if has_call
                    else "N/A",
                    "Motif Category": main_cleavage["motif_category"]
                    if has_call
                    else "N/A",
                    "Shifted Frames": ", ".join(shifted_hits) if shifted_hits else "-",
                }
            )

        export_df = pd.DataFrame(export_rows)
        st.dataframe(export_df, width="stretch", hide_index=True)
        st.session_state["report_export_df"] = export_df
