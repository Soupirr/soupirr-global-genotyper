"""Phylogenetic Tree tab."""

import os
import tempfile

import plotly.graph_objects as go
import streamlit as st

from genotyper import report
from genotyper.analyzer import (
    ExternalToolError,
    align_sequences_mafft,
    build_tree_fasttree,
    build_tree_iqtree2,
    clean_sequence,
    find_closest_neighbours,
    get_color,
    missing_tools,
    tree_safe_name,
    tree_to_newick,
    write_temp_fasta,
)
from genotyper.config import PALETTE, chart_theme, current_theme
from genotyper.exports import timestamped
from genotyper.tabs.analyze_tab import load_all_references, option_label

# Les fichiers de travail allaient dans data/tmp, à l'intérieur du dossier de
# l'application : ils se retrouvaient embarqués dans l'archive publiée (avec les
# séquences analysées et les chemins de la machine de build). Ils vont
# maintenant dans le dossier temporaire du système, nettoyé automatiquement.
TMP_PREFIX = "sgg_tree_"

# ============================================================================


def tree_to_plotly(tree):

    # initialisation des listes / coordonnées
    x_lines, y_lines, x_nodes, y_nodes, labels = [], [], [], [], []
    y_pos = {}
    counter = [0]

    # fonction qui équilibre les espaces entre les feuilles de l'arbre
    def get_y(clade):
        if clade.is_terminal():
            y_pos[clade] = counter[0]
            counter[0] += 1
        else:
            for c in clade.clades:
                get_y(c)
            y_pos[clade] = sum(y_pos[c] for c in clade.clades) / len(clade.clades)

    # fonction qui assigne la profondeur dans l'arbre (racine = 0, parents = 1 ...)
    def get_x(clade, x=0):
        clade.x = x
        for c in clade.clades:
            if st.session_state.get("tree_mode") == "Phylogram":
                get_x(c, x + (c.branch_length or 0))
            else:
                get_x(c, x + 1)

    # calcul des positions
    get_y(tree.root)
    get_x(tree.root)

    # trouve la profondeur max de l'arbre
    max_x = max(c.x for c in tree.find_clades())

    # construit chaque trait de l'arbre pour l'affichage
    def collect(clade):
        for c in clade.clades:
            x_lines.append(clade.x)
            x_lines.append(c.x)
            x_lines.append(None)
            y_lines.append(y_pos[clade])
            y_lines.append(y_pos[clade])
            y_lines.append(None)
            x_lines.append(c.x)
            x_lines.append(c.x)
            x_lines.append(None)
            y_lines.append(y_pos[clade])
            y_lines.append(y_pos[c])
            y_lines.append(None)
            collect(c)

        # étent la ligne final pour afficher correctement le header
        if clade.is_terminal():
            x_lines.append(clade.x)
            x_lines.append(clade.x + 0.5)  # l'extension
            x_lines.append(None)
            y_lines.append(y_pos[clade])
            y_lines.append(y_pos[clade])
            y_lines.append(None)
            x_nodes.append(clade.x + 0.5)  # l'extension
            labels.append((clade.name or "")[:70])
        else:
            x_nodes.append(clade.x)  # position normal des nodes
            confidence = clade.confidence  # calcul et affiche les bootstraps
            if confidence is not None and confidence >= 0.5:
                labels.append(f"{confidence * 100:.1f}")
            else:
                labels.append("")

        y_nodes.append(y_pos[clade])

    # récupère toute les coordonnées pour ploty
    collect(tree.root)
    return x_lines, y_lines, x_nodes, y_nodes, labels, counter[0], max_x


def draw_tree(tree, title, multi_query=False):
    x_lines, y_lines, x_nodes, y_nodes, labels, n_leaves, _max_x = tree_to_plotly(tree)
    colors = chart_theme()

    if multi_query:
        q_labels = list(
            dict.fromkeys(lab for lab in labels if lab.startswith("QUERY_"))
        )
        q_colors = {lab: PALETTE[i % len(PALETTE)] for i, lab in enumerate(q_labels)}
    else:
        q_colors = {}

    node_colors = [
        q_colors.get(lab, "#00FF00") if lab.startswith("QUERY_") else get_color(lab)
        for lab in labels
    ]

    fig = go.Figure()
    # Les paramètres des lignes
    fig.add_trace(
        go.Scatter(
            x=x_lines,
            y=y_lines,
            mode="lines",
            line={"color": colors["branch"], "width": 1.5},
            hoverinfo="none",
        )
    )
    # les paramètres du texte
    fig.add_trace(
        go.Scatter(
            x=x_nodes,
            y=y_nodes,
            mode="markers+text",
            marker={"size": 6, "color": node_colors},
            text=labels,
            textposition="middle right",
            textfont={
                "size": 12,
                "color": [
                    q_colors.get(lab, colors["query"])
                    if lab.startswith("QUERY_")
                    else colors["tip"]
                    for lab in labels
                ],
            },
            hoverinfo="text",
        )
    )
    # les paramètres du graph
    fig.update_layout(
        title={
            "text": f"{title[:66]}",
            "font": {"size": 24, "color": colors["title"]},
            "x": 0,
            "xanchor": "left",
        },
        showlegend=False,
        height=max(400, n_leaves * 25),
        width=1800,
        margin={"l": 0, "r": 0, "t": 40, "b": 0},
        xaxis={
            "showgrid": False,
            "zeroline": False,
            "showticklabels": False,
            "fixedrange": False,
        },
        yaxis={
            "showgrid": False,
            "zeroline": False,
            "showticklabels": False,
            "fixedrange": False,
        },
        plot_bgcolor=colors["plot"],
        paper_bgcolor=colors["paper"],
        shapes=[
            {
                "type": "rect",
                "xref": "paper",
                "yref": "paper",
                "x0": 0,
                "y0": 0,
                "x1": 1,
                "y1": 1,
                "line": {"color": colors["border"], "width": 1},
            }
        ],
        dragmode="pan",
    )
    # stash the figure so the report can embed it (identical to what's shown)
    st.session_state.setdefault("report_tree_figs", {})[title] = fig
    st.plotly_chart(
        fig,
        width="stretch",
        config={"scrollZoom": True, "displayModeBar": True},
    )
    # Téléchargement direct : le nom de fichier venait de l'en-tête FASTA, qui
    # contient `|`, `?` et parfois `/` — l'écriture échouait sous Windows.
    st.download_button(
        "Download tree (Newick)",
        data=tree_to_newick(tree),
        file_name=timestamped(title, "nwk", max_length=50),
        mime="text/plain",
        key=f"newick_dl_{title}",
    )


# ============================================================================


def render(path):
    references, _, _, _ = load_all_references(path)
    # détect si multi gene ou mono
    is_multi = bool(references and isinstance(next(iter(references.values())), dict))

    st.header("Phylogenetic Tree")

    # Vérification des outils externes avant de proposer quoi que ce soit : sans ça,
    # l'absence de MAFFT ne se voyait qu'à la fin, sous forme d'arbre vide.
    for missing in missing_tools():
        st.warning(f"⚠ {missing}")

    has_analysis = (
        "multi_results" in st.session_state
        if is_multi
        else ("all_sequences" in st.session_state and "all_results" in st.session_state)
    )

    if not has_analysis:
        st.info("Run an analysis first to display the phylogenetic tree.")

    elif "load_tree" not in st.session_state:
        # sélection du gène en mode multi
        if is_multi:
            selected_gene = st.selectbox(
                "Select gene for tree", list(references.keys())
            )
        else:
            selected_gene = None

        col_slider_tree, col_button_tree = st.columns([3, 1])
        with col_slider_tree:
            tree_type = st.radio(
                "Tree type",
                ["Combined", "Per-query"],
                horizontal=True,
                help="Per-query: one tree each. Combined: all queries in a single tree.",
            )
            if tree_type == "Combined":
                n_per_query = st.slider(
                    "Neighbours per query",
                    0,
                    20,
                    5,
                    help="Closest references added per query (keep low to stay readable).",
                )
            else:
                n_neighbours = st.slider("Number of Neighbours", 5, 100, 20, step=5)
            tree_mode = st.radio(
                "Tree Mode",
                ["Cladogram", "Phylogram"],
                horizontal=True,
                help="Cladogram: uniform branch lengths. Phylogram: real evolutionary distances.",
            )
            tree_method = st.radio(
                "Tree Method",
                ["FastTree", "IQ-TREE2"],
                horizontal=True,
                help="FastTree: fast, approximate. IQ-TREE2: full ML + ModelFinder + bootstrap, slower for publication.",
            )
            if tree_method == "IQ-TREE2":
                st.caption("IQ-TREE2 might be slower than FastTree.")

        with col_button_tree:
            st.write("")
            if st.button("Create Trees", type="primary"):
                st.session_state["load_tree"] = True
                st.session_state["tree_type"] = tree_type
                st.session_state["tree_mode"] = tree_mode
                st.session_state["tree_method"] = tree_method
                if is_multi:
                    st.session_state["tree_gene"] = selected_gene
                if tree_type == "Combined":
                    st.session_state["n_per_query"] = n_per_query
                else:
                    st.session_state["n_neighbours"] = n_neighbours
                st.rerun()

    else:
        # Récupère les séquences et références selon le mode
        if is_multi:
            gene = st.session_state.get("tree_gene", next(iter(references.keys())))
            active_refs = references[gene]
            multi_gene_seqs = st.session_state.get("multi_gene_sequences", {})
            all_sequences = multi_gene_seqs.get(gene, {})
            st.caption(f"Showing trees for gene: **{gene}**")
        else:
            active_refs = references
            all_sequences = st.session_state["all_sequences"]

        tree_type = st.session_state.get("tree_type", "Per-query")
        # La méthode de similarité choisie dans l'onglet d'analyse sert aussi à
        # choisir les voisins : la sélection se faisait toujours en Hamming, ce
        # qui donnait des voisins arbitraires pour une séquence partielle.
        neighbour_method = st.session_state.get("method", "hamming")

        if tree_type == "Combined":
            if "combined_tree" not in st.session_state:
                with st.spinner("Building combined tree..."):
                    n_per = st.session_state["n_per_query"]
                    pool = {}
                    for qseq in all_sequences.values():
                        for h, s, _ in find_closest_neighbours(
                            qseq, active_refs, n=n_per, method=neighbour_method
                        ):
                            pool[h] = s
                    # Dossier temporaire propre à ce calcul : les noms étaient fixes et
                    # partagés, donc deux onglets ouverts en même temps mélangeaient
                    # leurs alignements et les fichiers annexes d'IQ-TREE.
                    with tempfile.TemporaryDirectory(prefix=TMP_PREFIX) as work_dir:
                        tmp_fasta = os.path.join(work_dir, "combined_input.fasta")
                        tmp_align = os.path.join(work_dir, "combined_aligned.fasta")
                        # tree_safe_name : MAFFT et FastTree coupent les noms au
                        # premier espace, ce qui effaçait le génotype des feuilles
                        # (et donc leur couleur) sur trois jeux sur quatre.
                        with open(tmp_fasta, "w", encoding="utf-8") as f:
                            f.writelines(
                                f">QUERY_{tree_safe_name(qh)}\n{clean_sequence(qs)}\n"
                                for qh, qs in all_sequences.items()
                            )
                            for h, s in pool.items():
                                f.write(f">{tree_safe_name(h)}\n{clean_sequence(s)}\n")
                        tree_builder = (
                            build_tree_iqtree2
                            if st.session_state.get("tree_method") == "IQ-TREE2"
                            else build_tree_fasttree
                        )
                        try:
                            align_sequences_mafft(tmp_fasta, tmp_align)
                            st.session_state["combined_tree"] = tree_builder(tmp_align)
                            st.session_state.pop("combined_tree_error", None)
                        except ExternalToolError as exc:
                            st.session_state["combined_tree"] = None
                            st.session_state["combined_tree_error"] = str(exc)

            tree = st.session_state["combined_tree"]
            if tree is None:
                st.error(
                    st.session_state.get(
                        "combined_tree_error",
                        "Could not build the combined tree - try re-running the analysis.",
                    )
                )
            else:
                draw_tree(tree, "Combined tree - All queries", multi_query=True)

        else:
            if "trees" not in st.session_state:
                st.session_state["trees"] = {}

            tree_errors = st.session_state.setdefault("tree_errors", {})

            for header, sequence in all_sequences.items():
                if header not in st.session_state["trees"]:
                    with st.spinner(f"Building tree for {header[:40]}..."):
                        neighbours = find_closest_neighbours(
                            sequence,
                            active_refs,
                            n=st.session_state["n_neighbours"],
                            method=neighbour_method,
                        )
                        # Un dossier temporaire par arbre (voir le mode Combined)
                        with tempfile.TemporaryDirectory(prefix=TMP_PREFIX) as work_dir:
                            tmp_fasta = os.path.join(work_dir, "input.fasta")
                            tmp_aligned = os.path.join(work_dir, "aligned.fasta")
                            write_temp_fasta(header, sequence, neighbours, tmp_fasta)
                            tree_builder = (
                                build_tree_iqtree2
                                if st.session_state.get("tree_method") == "IQ-TREE2"
                                else build_tree_fasttree
                            )
                            try:
                                align_sequences_mafft(tmp_fasta, tmp_aligned)
                                st.session_state["trees"][header] = tree_builder(
                                    tmp_aligned
                                )
                                tree_errors.pop(header, None)
                            except ExternalToolError as exc:
                                tree_errors[header] = str(exc)
                                st.error(f"{header[:40]}: {exc}")

            tree_tabs = st.tabs(
                [option_label(h, i, width=28) for i, h in enumerate(all_sequences)]
            )
            for i, (header, sequence) in enumerate(all_sequences.items()):
                with tree_tabs[i]:
                    if header not in st.session_state["trees"]:
                        st.error(
                            tree_errors.get(
                                header, f"Tree unavailable for {header[:40]}"
                            )
                        )
                        continue
                    draw_tree(st.session_state["trees"][header], header)

    # --- Export Report ---
    # Le rapport était réservé au mode mono-gène : l'entrée multi-gènes, la plus
    # riche du projet, était la seule à ne pas pouvoir en produire.
    if "report_export_df" in st.session_state:
        st.divider()
        st.subheader("Export Report")
        tree_figs = st.session_state.get("report_tree_figs", {})
        matrix_fig = st.session_state.get("report_matrix_fig")
        results = st.session_state.get(
            "multi_results" if is_multi else "all_results", []
        )
        method = st.session_state.get("method", "hamming")
        elapsed_time = st.session_state.get("elapsed_time", 0)
        export_df = st.session_state["report_export_df"]

        if not tree_figs:
            st.caption("Tip: build trees above first to include them in the report.")
        if st.button("Generate Report", type="primary"):
            st.session_state["report_html"] = report.build_report_html(
                all_results=results,
                export_df=export_df,
                method=method,
                elapsed_time=elapsed_time,
                matrix_fig=matrix_fig,
                tree_figs=tree_figs,
                entry_name=os.path.basename(path),
                theme=current_theme(),
            )
        if "report_html" in st.session_state:
            st.download_button(
                "Download Report (HTML)",
                data=st.session_state["report_html"],
                file_name=timestamped(
                    f"genotyper_report_{os.path.basename(path)}", "html"
                ),
                mime="text/html",
                key="report_download",
            )
