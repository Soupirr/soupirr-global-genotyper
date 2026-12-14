"""Phylogenetic Tree tab."""

import html
import math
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

# Support affiché en nombre sur l'arbre à partir de ce seuil (0-1) : en dessous,
# le nombre encombre sans rien affirmer. Toutes les valeurs restent au survol.
SUPPORT_LABEL_MIN = 0.7
# Voisins listés au survol d'une requête
HOVER_NEIGHBOURS = 5
# Part de la largeur gardée pour les étiquettes des feuilles (70 caractères max)
LABEL_ROOM = 0.45
# Écart minimal (part de la profondeur de l'arbre) entre un nœud et ses feuilles
# pour y écrire son support : en phylogramme, les nœuds d'un génotype très
# homogène sont collés à leurs feuilles et leurs nombres recouvraient les
# étiquettes. Ces valeurs restent au survol.
SUPPORT_LABEL_ROOM = 0.04

# ============================================================================


def tree_to_plotly(tree):

    # initialisation des listes / coordonnées
    x_lines, y_lines, x_nodes, y_nodes, labels = [], [], [], [], []
    node_clades = []  # le clade de chaque nœud, dans le même ordre que labels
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

    # Prolongement entre la pointe d'une feuille et son étiquette : une
    # demi-profondeur en cladogramme, AUCUN en phylogramme. Là, l'axe horizontal
    # est une distance ; l'ancien prolongement fixe de 0,5 (pour des branches de
    # 0,01 à 0,3) passait pour une vraie branche et tassait l'arbre à gauche.
    tip_pad = 0 if st.session_state.get("tree_mode") == "Phylogram" else 0.5

    # Tracé rectangulaire classique : un trait vertical au niveau du nœud relie
    # ses enfants, puis chaque branche part à l'horizontale à la hauteur de
    # l'enfant. Avant, les branches étaient tracées à la hauteur du parent : les
    # sœurs se superposaient et leur longueur ne se lisait pas.
    reach = {}  # abscisse de la feuille la plus lointaine sous chaque nœud
    span = max_x + tip_pad

    def collect(clade):
        if clade.clades:
            children_y = [y_pos[c] for c in clade.clades]
            x_lines.extend([clade.x, clade.x, None])
            y_lines.extend([min(children_y), max(children_y), None])
        for c in clade.clades:
            x_lines.extend([clade.x, c.x, None])
            y_lines.extend([y_pos[c], y_pos[c], None])
            collect(c)

        if clade.is_terminal():
            if tip_pad:
                x_lines.extend([clade.x, clade.x + tip_pad, None])
                y_lines.extend([y_pos[clade], y_pos[clade], None])
            x_nodes.append(clade.x + tip_pad)
            labels.append((clade.name or "")[:70])
            reach[clade] = clade.x + tip_pad
        else:
            x_nodes.append(clade.x)  # position normal des nodes
            reach[clade] = max(reach[c] for c in clade.clades)
            confidence = clade.confidence  # calcul et affiche les supports
            if (
                confidence is not None
                and confidence >= SUPPORT_LABEL_MIN
                and reach[clade] - clade.x >= SUPPORT_LABEL_ROOM * span
            ):
                labels.append(f"{confidence * 100:.0f}")
            else:
                labels.append("")

        y_nodes.append(y_pos[clade])
        node_clades.append(clade)

    # récupère toute les coordonnées pour ploty
    collect(tree.root)
    return (
        x_lines,
        y_lines,
        x_nodes,
        y_nodes,
        labels,
        counter[0],
        max_x,
        node_clades,
    )


def _support_name(tree):
    # FastTree donne un support local de type SH (0-1), pas un bootstrap ;
    # IQ-TREE un bootstrap ultrafast (UFBoot), ramené en 0-1 dans analyzer.py.
    method = getattr(tree, "sgg_method", st.session_state.get("tree_method"))
    return "UFBoot support" if method == "IQ-TREE" else "SH-like support"


def _nice_scale(span):
    """Longueur ronde (1, 2 ou 5 × 10^n) d'environ un cinquième de `span`."""
    target = span / 5
    base = 10 ** math.floor(math.log10(target))
    return next(m * base for m in (5, 2, 1) if m * base <= target)


def _keep_context(tree, similarity):
    """Range avec l'arbre ce que son dessin ne peut pas recalculer : les % de
    similarité ({feuille requête: {feuille référence: %}}) et la méthode qui a
    produit le support. Attachés à l'arbre, ils vivent et disparaissent avec lui
    dans session_state, sans nouvelle clé à nettoyer ailleurs."""
    tree.sgg_similarity = similarity
    tree.sgg_method = st.session_state.get("tree_method")
    return tree


def _short(name, width):
    return name if len(name) <= width else name[: width - 1] + "…"


def _query_distances(tree):
    """Distance patristique (somme des longueurs de branche) de chaque requête
    à chaque autre feuille, indépendante du mode d'affichage choisi."""
    leaves = tree.get_terminals()
    queries = [c for c in leaves if (c.name or "").startswith("QUERY_")]
    return {
        q: {leaf: tree.distance(q, leaf) for leaf in leaves if leaf is not q}
        for q in queries
    }


def draw_tree(tree, title, multi_query=False, show_paths=False, show_scale=True):
    (x_lines, y_lines, x_nodes, y_nodes, labels, n_leaves, max_x, node_clades) = (
        tree_to_plotly(tree)
    )
    colors = chart_theme()

    # Feuilles et nœuds internes passent sur deux traces : elles partageaient les
    # mêmes listes de texte et de couleurs, ce qui empêchait de styler le support
    # sans toucher aux étiquettes (et à la couleur de génotype qu'elles portent).
    leaf_idx = [i for i, c in enumerate(node_clades) if c.is_terminal()]
    node_idx = [i for i, c in enumerate(node_clades) if not c.is_terminal()]

    def is_query(clade):
        return (clade.name or "").startswith("QUERY_")

    # couleur par nom complet : deux étiquettes tronquées pouvaient se confondre
    if multi_query:
        q_names = dict.fromkeys(
            node_clades[i].name for i in leaf_idx if is_query(node_clades[i])
        )
        q_colors = {name: PALETTE[i % len(PALETTE)] for i, name in enumerate(q_names)}
    else:
        q_colors = {}

    # --- lecture des distances -------------------------------------------------
    # Distance patristique calculée sur l'arbre, et % de similarité calculé en
    # amont par find_closest_neighbours (gardé avec l'arbre, voir render).
    distances = _query_distances(tree)
    similarity = getattr(tree, "sgg_similarity", {})
    refs = [node_clades[i] for i in leaf_idx if not is_query(node_clades[i])]

    def reading(query, leaf):
        text = f"d = {distances[query][leaf]:.4f}"
        pct = similarity.get(query.name, {}).get(leaf.name)
        if pct is not None:
            text += f" · {pct:.1f} % similarity"
        return text

    def leaf_hover(leaf):
        lines = [f"<b>{html.escape(leaf.name or '')}</b>"]
        if leaf in distances:  # une requête : ses références les plus proches
            nearest = sorted(refs, key=distances[leaf].get)[:HOVER_NEIGHBOURS]
            if nearest:
                lines.append("Nearest references (patristic distance, subst./site):")
                lines += [
                    f"{rank}. {html.escape(_short(ref.name or '', 60))}  "
                    f"{reading(leaf, ref)}"
                    for rank, ref in enumerate(nearest, 1)
                ]
        elif distances:  # une référence : sa distance à chaque requête
            ranked = sorted(distances, key=lambda q: distances[q][leaf])
            lines.append("Patristic distance to queries (subst./site):")
            lines += [
                f"{html.escape(_short(q.name, 40))}  {reading(q, leaf)}"
                for q in ranked[:HOVER_NEIGHBOURS]
            ]
            if len(ranked) > HOVER_NEIGHBOURS:
                lines.append(f"… {len(ranked) - HOVER_NEIGHBOURS} more queries")
        return "<br>".join(lines)

    support_name = _support_name(tree)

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
    # Chemin de chaque requête jusqu'à sa référence la plus proche sur l'arbre,
    # tracé avec les mêmes coudes que les branches, dans la couleur de la requête.
    if show_paths and refs:
        y_of = dict(zip(node_clades, y_nodes))
        parents = {child: p for p in tree.find_clades() for child in p.clades}
        for query in distances:
            nearest = min(refs, key=distances[query].get)
            ancestor = tree.common_ancestor(query, nearest)
            xs, ys = [], []
            for node in (query, nearest):
                while node is not ancestor:
                    p = parents[node]
                    xs += [p.x, p.x, node.x, None]
                    ys += [y_of[p], y_of[node], y_of[node], None]
                    node = p
            fig.add_trace(
                go.Scatter(
                    x=xs,
                    y=ys,
                    mode="lines",
                    line={
                        "color": q_colors.get(query.name, colors["query"]),
                        "width": 3.5,
                    },
                    hoverinfo="skip",
                )
            )
    # nœuds internes : support en petit et atténué, valeur exacte au survol
    fig.add_trace(
        go.Scatter(
            x=[x_nodes[i] for i in node_idx],
            y=[y_nodes[i] for i in node_idx],
            mode="markers+text",
            marker={"size": 6, "color": get_color(None)},  # gris neutre, comme avant
            text=[labels[i] for i in node_idx],
            textposition="middle right",
            textfont={"size": 10, "color": colors["support"]},
            hovertext=[
                f"{support_name}: {node_clades[i].confidence * 100:.0f}"
                if node_clades[i].confidence is not None
                else ""
                for i in node_idx
            ],
            hoverinfo=[
                "text" if node_clades[i].confidence is not None else "skip"
                for i in node_idx
            ],
        )
    )
    # feuilles : en-tête complet, couleur de génotype ou de requête
    fig.add_trace(
        go.Scatter(
            x=[x_nodes[i] for i in leaf_idx],
            y=[y_nodes[i] for i in leaf_idx],
            mode="markers+text",
            marker={
                "size": 6,
                "color": [
                    q_colors.get(node_clades[i].name, "#00FF00")
                    if is_query(node_clades[i])
                    else get_color(node_clades[i].name)
                    for i in leaf_idx
                ],
            },
            text=[labels[i] for i in leaf_idx],
            textposition="middle right",
            textfont={
                "size": 12,
                "color": [
                    q_colors.get(node_clades[i].name, colors["query"])
                    if is_query(node_clades[i])
                    else colors["tip"]
                    for i in leaf_idx
                ],
            },
            hovertext=[leaf_hover(node_clades[i]) for i in leaf_idx],
            hoverinfo="text",
        )
    )
    # Barre d'échelle : en phylogramme, l'écart horizontal est une distance
    # (subst./site) ; en cladogramme il ne l'est pas, donc pas de barre.
    if show_scale and st.session_state.get("tree_mode") == "Phylogram" and max_x > 0:
        length = _nice_scale(max_x)
        fig.add_trace(
            go.Scatter(
                x=[0, length],
                y=[-1, -1],
                mode="lines",
                line={"color": colors["text"], "width": 2},
                hoverinfo="skip",
            )
        )
        fig.add_annotation(
            x=length / 2,
            y=-1,
            text=f"{length:g} subst./site",
            showarrow=False,
            yanchor="top",
            yshift=-4,
            font={"size": 11, "color": colors["text"]},
        )
    # Place réservée aux étiquettes à droite : Plotly ne compte pas la largeur du
    # texte dans l'échelle, et les étiquettes des feuilles les plus profondes
    # sortaient du cadre. L'arbre garde un peu plus de la moitié de la largeur.
    span = max(x_nodes) or 1
    x_range = [-0.02 * span, span / (1 - LABEL_ROOM)]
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
            "range": x_range,
        },
        yaxis={
            "showgrid": False,
            "zeroline": False,
            "showticklabels": False,
            "fixedrange": False,
        },
        plot_bgcolor=colors["plot"],
        paper_bgcolor=colors["paper"],
        hoverlabel={
            "bgcolor": colors["hover_bg"],
            "bordercolor": colors["border"],
            "font": {"color": colors["text"], "size": 12},
            "align": "left",
        },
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


# "New tree" : retour aux réglages, et les arbres déjà construits sont jetés.
# Sans ça, un arbre par requête déjà en cache était réutilisé tel quel même si
# l'on changeait le nombre de voisins ou la méthode. Les figures et le rapport
# déjà générés partent aussi : ils décrivaient l'ancien arbre.
_TREE_STATE_KEYS = (
    "load_tree",
    "trees",
    "tree_errors",
    "combined_tree",
    "combined_tree_error",
    "report_tree_figs",
    "report_html",
)


def _reset_trees():
    for key in _TREE_STATE_KEYS:
        st.session_state.pop(key, None)


def _tree_controls(has_tree):
    """Ligne de réglages, affichée seulement une fois les arbres terminés.
    Basculer redessine sans recalculer, et le rapport reprend la figure
    affichée. Si aucun arbre n'a pu être construit, seul "New tree" reste."""
    show_paths = show_scale = False
    with st.container(horizontal=True, vertical_alignment="center", gap="large"):
        if has_tree:
            show_paths = st.toggle(
                "Nearest-reference paths",
                value=False,
                key="tree_show_paths",
                help="Highlight the branches between each query and its closest reference.",
            )
            # en cladogramme, l'axe horizontal n'est pas une distance : pas de barre
            show_scale = st.session_state.get("tree_mode") == "Phylogram" and st.toggle(
                "Scale bar",
                value=True,
                key="tree_show_scale",
                help="Length of a branch, in substitutions per site.",
            )
        st.button(
            "New tree",
            icon=":material/restart_alt:",
            key="tree_reset",
            on_click=_reset_trees,
            help="Back to the tree settings to build another tree.",
        )
    return show_paths, show_scale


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
        n_queries = len(
            st.session_state.get("multi_gene_sequences", {}).get(selected_gene, {})
            if is_multi
            else st.session_state["all_sequences"]
        )

        col_slider_tree, col_button_tree = st.columns([3, 1])
        with col_slider_tree:
            # Une seule séquence : "Combined" et "Per-query" donnent le même arbre,
            # le choix ne ferait qu'encombrer. Per-query est gardé : l'arbre porte
            # le nom de la séquence et accepte jusqu'à 100 voisins.
            if n_queries > 1:
                tree_type = st.radio(
                    "Tree type",
                    ["Combined", "Per-query"],
                    horizontal=True,
                    help="Per-query: one tree each. Combined: all queries in a single tree.",
                )
            else:
                tree_type = "Per-query"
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
                ["FastTree", "IQ-TREE"],
                horizontal=True,
                help="FastTree: fast, approximate. IQ-TREE: full ML + ModelFinder + bootstrap, slower for publication.",
            )
            if tree_method == "IQ-TREE":
                st.caption("IQ-TREE might be slower than FastTree.")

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
                    ranked_by_query = {}
                    for qh, qseq in all_sequences.items():
                        # find_closest_neighbours score déjà toutes les références :
                        # on garde le classement complet pour connaître la similarité
                        # de chaque requête aux voisins retenus pour les autres.
                        ranked = find_closest_neighbours(
                            qseq,
                            active_refs,
                            n=len(active_refs),
                            method=neighbour_method,
                        )
                        ranked_by_query[qh] = ranked
                        for h, s, _ in ranked[:n_per]:
                            pool[h] = s
                    similarity = {
                        f"QUERY_{tree_safe_name(qh)}": {
                            tree_safe_name(h): score
                            for h, _, score in ranked
                            if h in pool
                        }
                        for qh, ranked in ranked_by_query.items()
                    }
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
                            if st.session_state.get("tree_method") == "IQ-TREE"
                            else build_tree_fasttree
                        )
                        try:
                            align_sequences_mafft(tmp_fasta, tmp_align)
                            st.session_state["combined_tree"] = _keep_context(
                                tree_builder(tmp_align), similarity
                            )
                            st.session_state.pop("combined_tree_error", None)
                        except ExternalToolError as exc:
                            st.session_state["combined_tree"] = None
                            st.session_state["combined_tree_error"] = str(exc)

            tree = st.session_state["combined_tree"]
            show_paths, show_scale = _tree_controls(has_tree=tree is not None)
            if tree is None:
                st.error(
                    st.session_state.get(
                        "combined_tree_error",
                        "Could not build the combined tree - try re-running the analysis.",
                    )
                )
            else:
                draw_tree(
                    tree,
                    "Combined tree - All queries",
                    multi_query=True,
                    show_paths=show_paths,
                    show_scale=show_scale,
                )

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
                                if st.session_state.get("tree_method") == "IQ-TREE"
                                else build_tree_fasttree
                            )
                            try:
                                align_sequences_mafft(tmp_fasta, tmp_aligned)
                                st.session_state["trees"][header] = _keep_context(
                                    tree_builder(tmp_aligned),
                                    {
                                        f"QUERY_{tree_safe_name(header)}": {
                                            tree_safe_name(h): score
                                            for h, _, score in neighbours
                                        }
                                    },
                                )
                                tree_errors.pop(header, None)
                            except ExternalToolError as exc:
                                tree_errors[header] = str(exc)
                                st.error(f"{header[:40]}: {exc}")

            show_paths, show_scale = _tree_controls(
                has_tree=any(h in st.session_state["trees"] for h in all_sequences)
            )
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
                    draw_tree(
                        st.session_state["trees"][header],
                        header,
                        show_paths=show_paths,
                        show_scale=show_scale,
                    )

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
                mutation_tables=st.session_state.get("report_mutation_tables"),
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
