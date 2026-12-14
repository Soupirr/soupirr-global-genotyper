"""Core analysis module"""

import csv
import io
import json
import os
import platform
import re
import shutil
import statistics
import subprocess
import zlib
from concurrent.futures import ProcessPoolExecutor
from typing import ClassVar

from Bio import Phylo

from genotyper.config import PALETTE, TOOLS_FOLDER

# Couverture minimale (longueur de la requête / longueur médiane des références)
# en dessous de laquelle le génotype n'est pas considéré comme interprétable.
# Surchargeable par entrée via "min_coverage" dans _config.json.
DEFAULT_MIN_COVERAGE = 0.8

# ============================================================================
# ============================================================================

# Fonctions qui permet d'importer les package FastTree, Mafft et IQ-TREE2 sur Linux peut import ou ils sont


# Levée quand un outil externe est introuvable ou qu'il a échoué.
# Le message est écrit pour être affiché tel quel à l'utilisateur.
class ExternalToolError(RuntimeError):
    pass


# Comment installer chaque outil, affiché quand il manque. Aucun de ces paquets
# n'existe dans les dépôts officiels d'Arch : l'ancien conseil "pacman -S ..."
# échouait systématiquement. conda/bioconda marche sur les trois systèmes.
_INSTALL_HINT = {
    "MAFFT": (
        "conda install -c bioconda mafft  |  Debian/Ubuntu: sudo apt install mafft"
        "  |  Arch: yay -S mafft"
    ),
    "FastTree": (
        "conda install -c bioconda fasttree  |  Debian/Ubuntu: sudo apt install fasttree"
        "  |  Arch: yay -S fasttree"
    ),
    "IQ-TREE": (
        "conda install -c bioconda iqtree  |  Debian/Ubuntu: sudo apt install iqtree"
        "  |  Arch: yay -S iq-tree"
    ),
}


def _bundled(*parts):
    # TOOLS_FOLDER suit sys._MEIPASS quand l'application est figée : les outils
    # Windows embarqués sont dans le dossier des ressources, pas à côté du .exe.
    return os.path.join(TOOLS_FOLDER, *parts)


# Cherche l'outil sur le PATH, puis dans tools/ (version Windows packagée).
# Avant, on renvoyait le chemin Windows même sur Linux quand l'outil manquait :
# l'utilisateur se prenait un FileNotFoundError brut au lieu d'un message clair.
def _resolve_tool(label: str, names: list[str], bundled_path: str) -> str:
    for name in names:
        found = shutil.which(name)
        if found:
            return found
    if os.path.exists(bundled_path):
        return bundled_path
    raise ExternalToolError(
        f"{label} not found. Install it and restart the app — {_INSTALL_HINT[label]}"
    )


def get_mafft_cmd():
    return _resolve_tool("MAFFT", ["mafft"], _bundled("mafft-win", "mafft.bat"))


def get_fasttree_cmd():
    return _resolve_tool("FastTree", ["FastTree", "fasttree"], _bundled("FastTree.exe"))


def get_iqtree_cmd():
    return _resolve_tool(
        "IQ-TREE",
        ["iqtree2", "iqtree"],
        _bundled("iqtree-2.4.0-Windows", "bin", "iqtree2.exe"),
    )


# Renvoie True si les trois outils sont disponibles, sinon la liste des manquants
def missing_tools() -> list[str]:
    missing = []
    for getter in (get_mafft_cmd, get_fasttree_cmd, get_iqtree_cmd):
        try:
            getter()
        except ExternalToolError as exc:
            missing.append(str(exc))
    return missing


# Lance un outil externe et lève une erreur lisible s'il échoue.
# Avant : check=False, stderr jamais lu, code retour jamais testé -> un échec de MAFFT
# donnait un alignement vide et un message qui envoyait dans la mauvaise direction.
def _run_tool(label: str, cmd: list, stdout=None) -> subprocess.CompletedProcess:
    win_flags = (
        {"creationflags": subprocess.CREATE_NO_WINDOW}
        if platform.system() == "Windows"
        else {}
    )
    try:
        completed = subprocess.run(
            cmd,
            stdout=stdout if stdout is not None else subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            check=False,
            **win_flags,
        )
    except OSError as exc:  # binaire illisible, droits, etc.
        raise ExternalToolError(f"{label} could not be started: {exc}") from exc

    if completed.returncode != 0:
        lines = [
            ln.strip() for ln in (completed.stderr or "").splitlines() if ln.strip()
        ]
        # MAFFT écrit son erreur en PREMIER puis déroule 26 lignes d'aide, FastTree
        # l'écrit en DERNIER : on garde donc la première et la dernière ligne.
        if not lines:
            detail = "no error message"
        elif len(lines) == 1:
            detail = lines[0][:200]
        else:
            detail = f"{lines[0][:200]} […] {lines[-1][:200]}"
        raise ExternalToolError(
            f"{label} failed (exit code {completed.returncode}): {detail}"
        )
    return completed


# ============================================================================
# ============================================================================


# Charge les config de pathogénécité et les motifs depuis les dossier d'entrée
def load_gene_config(gene_path: str) -> dict:
    config = {}  # vide initial
    config_path = os.path.join(gene_path, "_config.json")  # chemin
    if os.path.exists(config_path):  # verif
        # encoding explicite : sous Windows l'encodage par défaut n'est pas UTF-8,
        # un fichier contenant un accent levait une UnicodeDecodeError chez
        # l'utilisateur et jamais sur la machine de développement.
        with open(config_path, encoding="utf-8-sig") as f:
            raw = json.load(f)  # charge les config
        if "cleavage_start" in raw:
            config["cleavage_start"] = raw["cleavage_start"]
        if "genotype_pattern" in raw:
            config["genotype_pattern"] = raw["genotype_pattern"]
        # Seuils d'attribution, optionnels (voir analyze_sequence)
        if "min_coverage" in raw:
            config["min_coverage"] = float(raw["min_coverage"])
        if "min_similarity" in raw:
            config["min_similarity"] = float(raw["min_similarity"])

    motifs_files = [
        f for f in os.listdir(gene_path) if f.endswith("_motifs.csv")
    ]  # charge les fichier qui finissent par "motif"
    if motifs_files:  # verif
        motifs_by_type = {}  # reset
        with open(
            os.path.join(gene_path, motifs_files[0]),
            newline="",
            encoding="utf-8-sig",
        ) as f:
            for row in csv.DictReader(f):  # utilise DictReader sur chaque fichier motif
                motif = row["motif"].strip().upper()
                label = row["label"].strip()
                type_name = row["type"].strip().lower()
                if type_name not in motifs_by_type:
                    motifs_by_type[type_name] = {}
                motifs_by_type[type_name][motif] = label
        if motifs_by_type:
            config["motifs_by_type"] = (
                motifs_by_type  # import les config dans la variable config
            )
    return config


def load_entry_config(entry_path: str) -> dict:
    genes = [
        f for f in os.listdir(entry_path) if os.path.isdir(os.path.join(entry_path, f))
    ]  # import les fichier des différents genes

    if genes:
        # si il y a des genes retourne un dict avec "multi": True et une config par gène
        return {
            "multi": True,
            "genes": {
                gene: load_gene_config(os.path.join(entry_path, gene))
                for gene in sorted(genes)
            },
        }
    else:
        return load_gene_config(entry_path)


# ============================================================================
# ============================================================================


# Nucléotides acceptés : bases + codes d'ambiguïté IUPAC.
_VALID_NUCLEOTIDES = "ATCGNRYSWKMBDHV"
# Les fichiers de référence livrés sont alignés et contiennent des gaps, sur
# lesquels la méthode Hamming s'appuie (comparaison position par position) :
# on les conserve à la lecture d'un fichier, et on les retire d'une séquence
# collée, qui est une requête brute.
_VALID_NUCLEOTIDES_ALIGNED = _VALID_NUCLEOTIDES + "-"


# Deux séquences ne peuvent pas partager le même en-tête dans un dictionnaire :
# avant, la seconde écrasait silencieusement la première et l'utilisateur
# analysait moins de séquences qu'il n'en avait collées, sans aucun message.
def _unique_header(header: str, taken: dict) -> str:
    if header not in taken:
        return header
    index = 2
    while f"{header} ({index})" in taken:
        index += 1
    return f"{header} ({index})"


# parse_file lit un fichier .fas sur le disque et le transforme en dictionnaire {header: séquence}.
# parse_text même chose mais à partir d'un texte collé. Filtre les caractères illégaux en plus.
class FASTAParser:
    @staticmethod
    def parse_file(filepath: str) -> dict[str, str]:
        # Les erreurs de lecture ne sont PAS avalées ici : les appelants les attrapent
        # déjà et les affichent. Avant, un print() invisible dans Streamlit renvoyait un
        # dictionnaire vide, donc la liste d'erreurs de l'interface restait toujours vide.
        # utf-8-sig retire le BOM ajouté par le Bloc-notes et Excel sous Windows.
        with open(filepath, encoding="utf-8-sig", errors="replace") as f:
            return FASTAParser.parse_text(f.read(), keep_gaps=True)

    @staticmethod
    def parse_text(fasta_text: str, keep_gaps: bool = False) -> dict[str, str]:
        sequences = {}
        allowed = _VALID_NUCLEOTIDES_ALIGNED if keep_gaps else _VALID_NUCLEOTIDES
        # lstrip du BOM : un fichier téléversé est décodé par l'appelant, qui ne
        # retire pas forcément la marque d'ordre des octets.
        lines = (fasta_text or "").lstrip("﻿").strip().splitlines()

        current_header = None
        current_seq = []

        def flush():
            if current_header is not None:
                sequences[_unique_header(current_header, sequences)] = "".join(
                    current_seq
                )

        for line in lines:
            line = line.strip()
            if not line:
                continue

            if line.startswith(">"):
                flush()
                current_header = line[1:].strip()
                current_seq = []
            else:
                # L'ARN est converti en ADN : avant, les U étaient simplement
                # supprimés, ce qui raccourcissait la séquence sans rien dire et
                # faussait toutes les comparaisons.
                cleaned = line.upper().replace("U", "T")
                current_seq.append("".join(c for c in cleaned if c in allowed))

        flush()

        return sequences


# Class contenant les deux fonction d'analyse (Hamming et Pairwise)
class SequenceSimilarity:
    # Hamming :
    # Compare deux séquences position par position et compte les correspondances.
    # Très rapide mais si les séquences n'ont pas la même longueur, elle tronque simplement à la plus courte
    # ce qui peut fausser les résultats en cas d'insertions/délétions.

    @staticmethod
    def hamming_distance(seq1: str, seq2: str) -> float:
        if len(seq1) != len(seq2):
            # Align to shorter length
            min_len = min(len(seq1), len(seq2))
            seq1 = seq1[:min_len]
            seq2 = seq2[:min_len]

        if len(seq1) == 0:
            return 0.0

        matches = sum(1 for a, b in zip(seq1, seq2) if a == b)
        similarity = (matches / len(seq1)) * 100

        return round(similarity, 2)

    # Pairwise :
    # Alignement global à extrémités libres ("glocal") : les gaps terminaux ne sont pas
    # pénalisés, donc une séquence partielle n'est plus punie pour ce qui lui manque.
    # Score : match=1, mismatch=0, gap interne -1 à l'ouverture et 0 en extension.
    # Normalisé sur la longueur de la plus courte des deux séquences : le résultat se lit
    # comme un % d'identité sur la zone de recouvrement, PAS sur la séquence entière.
    # -> la couverture doit être lue à part (voir analyze_sequence / assignment_status).
    # Sur deux séquences de même longueur, le résultat est identique à l'ancienne formule.

    _ALIGNER: ClassVar = None

    @staticmethod
    def _get_aligner():
        # L'aligner ne porte que de la configuration : on le crée une seule fois
        # (2 745 créations par requête coûtaient ~450 ms pour rien).
        if SequenceSimilarity._ALIGNER is None:
            from Bio.Align import PairwiseAligner

            aligner = PairwiseAligner()
            aligner.mode = "global"
            aligner.match_score = 1
            aligner.mismatch_score = 0
            aligner.open_gap_score = -1
            aligner.extend_gap_score = 0
            # Gaps terminaux gratuits. Biopython 1.86 a renommé ces deux attributs,
            # on tente le nouveau nom puis l'ancien pour rester compatible.
            for new_name, old_name in (
                ("end_insertion_score", "target_end_gap_score"),
                ("end_deletion_score", "query_end_gap_score"),
            ):
                try:
                    setattr(aligner, new_name, 0.0)
                except AttributeError:
                    setattr(aligner, old_name, 0.0)
            SequenceSimilarity._ALIGNER = aligner
        return SequenceSimilarity._ALIGNER

    @staticmethod
    def pairwise_similarity(seq1: str, seq2: str) -> float:
        if len(seq1) == 0 and len(seq2) == 0:
            return 100.0
        if len(seq1) == 0 or len(seq2) == 0:
            return 0.0

        score = SequenceSimilarity._get_aligner().score(seq1, seq2)
        overlap = min(len(seq1), len(seq2))
        similarity = (score / overlap) * 100

        return round(min(similarity, 100.0), 2)


# Class d'analyse du site de cleavage pour l'analyse de la virulence
class CleavageSiteAnalyzer:
    # Cleavage site positions (approximate in nucleotides)
    # Position ~334-357 bp in F gene (codons 112-119)
    # Longueur de la région analysée. La position de départ, elle, vient de la
    # configuration de l'entrée (cleavage_start) : les constantes de classe qui
    # la codaient en dur n'étaient plus lues nulle part.
    CLEAVAGE_LENGTH = 24  # 8 codons = 24 nucleotides

    CODON_TABLE: ClassVar[dict[str, str]] = {
        "ATA": "I",
        "ATC": "I",
        "ATT": "I",
        "ATG": "M",
        "ACA": "T",
        "ACC": "T",
        "ACG": "T",
        "ACT": "T",
        "AAC": "N",
        "AAT": "N",
        "AAA": "K",
        "AAG": "K",
        "AGC": "S",
        "AGT": "S",
        "AGA": "R",
        "AGG": "R",
        "CTA": "L",
        "CTC": "L",
        "CTG": "L",
        "CTT": "L",
        "CCA": "P",
        "CCC": "P",
        "CCG": "P",
        "CCT": "P",
        "CAC": "H",
        "CAT": "H",
        "CAA": "Q",
        "CAG": "Q",
        "CGA": "R",
        "CGC": "R",
        "CGG": "R",
        "CGT": "R",
        "GTA": "V",
        "GTC": "V",
        "GTG": "V",
        "GTT": "V",
        "GCA": "A",
        "GCC": "A",
        "GCG": "A",
        "GCT": "A",
        "GAC": "D",
        "GAT": "D",
        "GAA": "E",
        "GAG": "E",
        "GGA": "G",
        "GGC": "G",
        "GGG": "G",
        "GGT": "G",
        "TCA": "S",
        "TCC": "S",
        "TCG": "S",
        "TCT": "S",
        "TTC": "F",
        "TTT": "F",
        "TTA": "L",
        "TTG": "L",
        "TAC": "Y",
        "TAT": "Y",
        "TAA": "*",
        "TAG": "*",
        "TGC": "C",
        "TGT": "C",
        "TGA": "*",
        "TGG": "W",
    }
    # https://gist.github.com/juanfal/09d7fb53bd367742127e17284b9c47bf

    # Traduit une séquence ADN en protéine codon par codon (3 nucléotides à la fois).
    # Si le codon contient un N (nucléotide ambigu) ou est incomplet, il retourne X.
    @staticmethod
    def translate_to_protein(dna_sequence: str) -> str:
        protein = []
        for i in range(0, len(dna_sequence) - 2, 3):
            codon = dna_sequence[i : i + 3].upper()
            # Handle ambiguous nucleotides
            if "N" in codon or len(codon) < 3:
                protein.append("X")
            else:
                aa = CleavageSiteAnalyzer.CODON_TABLE.get(codon, "X")
                protein.append(aa)
        return "".join(protein)

    # Toutes les positions (index acide aminé) où le motif correspond.
    # X dans le motif = joker.
    @staticmethod
    def find_motif_positions(motif: str, sequence: str) -> list[int]:
        if not motif or len(motif) > len(sequence):
            return []
        positions = []
        for i in range(len(sequence) - len(motif) + 1):
            match = True
            for j, aa in enumerate(motif):
                if aa != "X" and sequence[i + j] != aa:
                    match = False
                    break
            if match:
                positions.append(i)
        return positions

    # Retourne la position du PREMIER match, ou None. Conservée telle quelle pour
    # les appels qui veulent juste savoir « est-ce que ça matche quelque part ».
    @staticmethod
    def find_motif(motif: str, sequence: str) -> int | None:
        positions = CleavageSiteAnalyzer.find_motif_positions(motif, sequence)
        return positions[0] if positions else None

    # Verification pour que X match avec tout les acides aminés
    @staticmethod
    def motif_matches(motif: str, sequence: str) -> bool:
        return CleavageSiteAnalyzer.find_motif(motif, sequence) is not None

    # Annote UN cadre de lecture, indépendamment des autres.
    # Parmi tous les motifs qui matchent dans ce cadre, garde celui dont la position
    # est la plus proche du site de clivage attendu (puis, à égalité, le plus long).
    # expected_aa = position attendue du site dans la protéine traduite de ce cadre.
    @staticmethod
    def _annotate_frame(
        result_dict: dict,
        protein: str,
        motifs_by_type: dict,
        expected_aa: int,
    ) -> None:
        best_key = None
        for type_name, motifs in motifs_by_type.items():
            for motif, label in motifs.items():
                # TOUTES les occurrences sont examinées : en ne regardant que la
                # première, la règle « le plus proche du site attendu » ne jouait
                # qu'entre motifs différents, et un motif présent deux fois était
                # rapporté à sa position la plus précoce, loin du site.
                for position in CleavageSiteAnalyzer.find_motif_positions(
                    motif, protein
                ):
                    # Plus proche du site attendu d'abord, puis motif le plus spécifique
                    key = (abs(position - expected_aa), -len(motif))
                    if best_key is None or key < best_key:
                        best_key = key
                        result_dict["pathogenicity"] = type_name
                        result_dict["motif_type"] = motif
                        result_dict["motif_category"] = label
                        result_dict["motif_position"] = position

    @staticmethod
    def analyze(
        sequence: str,
        cleavage_start: int,
        motifs_by_type: dict | None = None,
    ):
        motifs_by_type = motifs_by_type or {}

        WINDOW = 29 * 3  # ± tolerance for indels

        result = {
            "cleavage_region_found": False,
            "cleavage_nucleotides": None,
            "cleavage_protein": None,
            "pathogenicity": "Undetermined",
            "motif_type": "No known motif found in cleavage region",
            "motif_category": None,
            "motif_position": None,
        }

        result_plus_one = result.copy()
        result_minus_one = result.copy()

        # Vérifie que la séquence couvre bien TOUT le site de clivage attendu.
        # (avant, on ne testait que le début de la fenêtre de tolérance : une séquence
        # tronquée était déclarée "région trouvée" avec une protéine vide ou de 1 aa)
        if len(sequence) < cleavage_start + CleavageSiteAnalyzer.CLEAVAGE_LENGTH:
            return result, result_plus_one, result_minus_one

        # Extrait la région autour du site de clivage avec la fenêtre de tolérance
        region_start = max(0, cleavage_start - WINDOW)
        region_end = min(len(sequence), cleavage_start + WINDOW)
        cleavage_region_nuc = sequence[region_start:region_end]
        # Extraction des cadres de lecture +1 -1
        region_start_plus_one = max(0, cleavage_start + 1 - WINDOW)
        region_end_plus_one = min(len(sequence), cleavage_start + 1 + WINDOW)
        cleavage_region_nuc_plus_one = sequence[
            region_start_plus_one:region_end_plus_one
        ]
        region_start_minus_one = max(0, cleavage_start - 1 - WINDOW)
        region_end_minus_one = min(len(sequence), cleavage_start - 1 + WINDOW)
        cleavage_region_nuc_minus_one = sequence[
            region_start_minus_one:region_end_minus_one
        ]

        # Traduit la région principale en protéine
        cleavage_region_prot = CleavageSiteAnalyzer.translate_to_protein(
            cleavage_region_nuc
        )
        cleavage_region_prot_plus_one = CleavageSiteAnalyzer.translate_to_protein(
            cleavage_region_nuc_plus_one
        )
        cleavage_region_prot_minus_one = CleavageSiteAnalyzer.translate_to_protein(
            cleavage_region_nuc_minus_one
        )

        result["cleavage_region_found"] = True
        result["cleavage_nucleotides"] = cleavage_region_nuc
        result["cleavage_protein"] = cleavage_region_prot

        result_plus_one["cleavage_region_found"] = True
        result_plus_one["cleavage_nucleotides"] = cleavage_region_nuc_plus_one
        result_plus_one["cleavage_protein"] = cleavage_region_prot_plus_one

        result_minus_one["cleavage_region_found"] = True
        result_minus_one["cleavage_nucleotides"] = cleavage_region_nuc_minus_one
        result_minus_one["cleavage_protein"] = cleavage_region_prot_minus_one

        # Chaque cadre est annoté séparément : le cadre principal n'est plus écrasé
        # par un match parasite dans un cadre décalé, et un motif "avirulent" peut
        # gagner face à un motif "virulent" d'un autre cadre.
        for result_dict, protein, frame_start in [
            (result, cleavage_region_prot, region_start),
            (result_plus_one, cleavage_region_prot_plus_one, region_start_plus_one),
            (result_minus_one, cleavage_region_prot_minus_one, region_start_minus_one),
        ]:
            CleavageSiteAnalyzer._annotate_frame(
                result_dict,
                protein,
                motifs_by_type,
                expected_aa=(cleavage_start - frame_start) // 3,
            )

        return result, result_plus_one, result_minus_one


# ============================================================================
# Calcul des scores, éventuellement sur plusieurs cœurs
# ============================================================================

# Nombre de comparaisons en dessous duquel paralléliser coûte plus cher que ça
# ne rapporte (démarrage des processus + envoi des séquences).
_PARALLEL_MIN_REFERENCES = 300


def similarity_function(method: str):
    if method == "hamming":
        return SequenceSimilarity.hamming_distance
    return SequenceSimilarity.pairwise_similarity


# Exécutée telle quelle dans les processus de travail : définie au niveau du
# module (donc picklable) et sans aucune dépendance à Streamlit.
def _score_chunk(args) -> list[float]:
    query, sequences, method = args
    func = similarity_function(method)
    return [func(query, seq) for seq in sequences]


def worker_count() -> int:
    """Nombre de processus à utiliser. SGG_WORKERS=1 désactive le parallélisme."""
    raw = os.environ.get("SGG_WORKERS", "").strip()
    if raw.isdigit() and int(raw) > 0:
        return int(raw)
    return max(1, min(8, (os.cpu_count() or 1) - 1))


def score_all(query: str, sequences: list[str], method: str) -> list[float]:
    """Compare la requête à toutes les séquences, en parallèle si ça vaut le coup.

    Le calcul était purement séquentiel : une séquence contre 2 745 références en
    pairwise prenait ~53 s sur une machine à 16 cœurs dont 15 inactifs. En cas de
    problème (processus indisponibles, environnement figé exotique), on retombe
    silencieusement sur le calcul séquentiel : c'est plus lent, jamais faux.
    """
    workers = worker_count()
    if workers < 2 or method == "hamming" or len(sequences) < _PARALLEL_MIN_REFERENCES:
        return _score_chunk((query, sequences, method))

    size = (len(sequences) + workers - 1) // workers
    chunks = [sequences[i : i + size] for i in range(0, len(sequences), size)]
    try:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            scores = []
            for part in pool.map(
                _score_chunk, [(query, chunk, method) for chunk in chunks]
            ):
                scores.extend(part)
        return scores
    except Exception:  # noqa: BLE001 - tout échec de pool doit rester récupérable
        return _score_chunk((query, sequences, method))


# Class qui comparer une séquence inconnue contre toute la base de données
# et retourner les génotypes les plus similaires avec leurs statistiques.
class GenotypeIdentifier:
    def __init__(self, references: dict[str, str]):
        # Initialise la classe avec le dictionnaire de séquences de référence
        self.references = references

    def identify(self, input_sequence: str, method="hamming", top_n=3) -> list[tuple]:
        results = []

        headers = list(self.references.keys())
        scores = score_all(
            input_sequence, [self.references[h] for h in headers], method
        )

        # Regroupe les scores par génotype et calcule la moyenne
        genotype_scores = {}
        genotype_best_match = {}

        for header, similarity in zip(headers, scores):
            # Header : ID_GENOTYPE_...
            parts = header.split("|")
            genotype = parts[2] if len(parts) >= 3 else "Unknown"

            if genotype not in genotype_scores:
                genotype_scores[genotype] = []
                genotype_best_match[genotype] = (0, header)

            genotype_scores[genotype].append(similarity)

            # Garde en mémoire le meilleur match individuel pour chaque génotype
            if similarity > genotype_best_match[genotype][0]:
                genotype_best_match[genotype] = (similarity, header)

        # Calculate averages and prepare results
        for genotype, scores in genotype_scores.items():
            avg_score = sum(scores) / len(scores)
            best_score, best_header = genotype_best_match[genotype]

            results.append(
                (
                    genotype,
                    round(avg_score, 2),
                    len(scores),
                    best_header,
                    round(best_score, 2),
                )
            )

        # Trie les génotypes par score moyen décroissant
        results.sort(key=lambda x: x[1], reverse=True)

        return results[:top_n]


# ============================================================================
# ============================================================================


# fonction qui orchestre l'ensemble du pipeline :
# parse la séquence d'entrée,
# identifie le génotype via GenotypeIdentifier,
# analyse le site de clivage via CleavageSiteAnalyzer,
# et retourne tous les résultats dans un seul dictionnaire.
def analyze_sequence(
    input_fasta: str,
    reference_sequences: dict[str, str],
    top_matches: int = 3,
    similarity_method: str = "hamming",
    pathogenicity_config: dict | None = None,  # utilisation de Hamming par default
) -> dict:

    # Parse input
    parsed_input = FASTAParser.parse_text(input_fasta)

    if not parsed_input:
        return {"error": "Could not parse input FASTA"}

    # obtenir la première séquence
    input_header = next(iter(parsed_input.keys()))
    input_sequence = parsed_input[input_header]

    # Identifier le génotype
    identifier = GenotypeIdentifier(reference_sequences)
    genotype_matches = identifier.identify(
        input_sequence, method=similarity_method, top_n=top_matches
    )

    cfg = pathogenicity_config or {}
    pathogenicity_configured = "cleavage_start" in cfg

    # ── Couverture et statut d'attribution ──
    # La similarité est calculée sur la zone de recouvrement : une séquence partielle
    # peut donc sortir à 100 % tout en ne couvrant qu'un cinquième du gène. La couverture
    # est le garde-fou qui empêche de lire ce 100 % comme une attribution fiable.
    ref_lengths = [len(s) for s in reference_sequences.values()]
    median_ref_length = int(statistics.median(ref_lengths)) if ref_lengths else 0
    coverage = len(input_sequence) / median_ref_length if median_ref_length else 0.0
    min_coverage = cfg.get("min_coverage", DEFAULT_MIN_COVERAGE)
    # Plancher de similarité : pas de valeur universelle défendable (elle dépend du gène
    # et de la longueur de la requête), donc désactivé tant qu'une entrée n'en fixe pas un
    # dans son _config.json, calibré sur l'onglet Validation.
    min_similarity = cfg.get("min_similarity")

    best_score = genotype_matches[0][4] if genotype_matches else None
    score_margin = (
        round(genotype_matches[0][1] - genotype_matches[1][1], 2)
        if len(genotype_matches) >= 2
        else None
    )

    if not genotype_matches:
        assignment_status = "no_reference"
    elif coverage < min_coverage:
        assignment_status = "low_coverage"
    elif min_similarity is not None and best_score < min_similarity:
        assignment_status = "unassigned"
    else:
        assignment_status = "assigned"

    if pathogenicity_configured:
        cleavage_main, cleavage_plus_one, cleavage_minus_one = (
            CleavageSiteAnalyzer.analyze(
                input_sequence,
                cleavage_start=cfg["cleavage_start"],
                motifs_by_type=cfg.get("motifs_by_type"),
            )
        )
    else:
        _empty = {
            "cleavage_region_found": False,
            "cleavage_nucleotides": None,
            "cleavage_protein": None,
            "pathogenicity": "Not configured",
            "motif_type": None,
            "motif_category": None,
        }
        cleavage_main = cleavage_plus_one = cleavage_minus_one = _empty.copy()

    return {
        "input_header": input_header,
        "sequence_length": len(input_sequence),
        "genotype_matches": genotype_matches,
        "median_ref_length": median_ref_length,
        "coverage": round(coverage, 4),
        "min_coverage": min_coverage,
        "score_margin": score_margin,
        "assignment_status": assignment_status,
        "pathogenicity_configured": pathogenicity_configured,
        "cleavage_main": cleavage_main,
        "cleavage_plus_one": cleavage_plus_one,
        "cleavage_minus_one": cleavage_minus_one,
        "error": None,
    }


# fonction qui convertit le tuple brut retourné par GenotypeIdentifier.identify() en dictionnaire
def unpack_top_match(top_match):
    return {
        "genotype": top_match[0],
        "avg_similarity": top_match[1],
        "sample_count": top_match[2],
        "best_header": top_match[3],
        "best_score": top_match[4],
    }


def tree_to_newick(tree) -> str:
    buf = io.StringIO()
    Phylo.write(tree, buf, "newick")
    return buf.getvalue()


# fonction de construction de l'arbre avec FastTree
# root_at_midpoint() plante (UnboundLocalError dans Biopython) sur un arbre à moins de
# 3 feuilles : on le dit clairement au lieu de laisser passer une traceback.
def _check_rootable(tree, label: str) -> None:
    n_tips = len(tree.get_terminals())
    if n_tips < 3:
        raise ExternalToolError(
            f"{label} returned a tree with only {n_tips} sequence(s): at least 3 are "
            "needed to root and draw a tree. Add reference sequences or increase the "
            "number of neighbours."
        )


def build_tree_fasttree(aln_file):
    result = _run_tool("FastTree", [get_fasttree_cmd(), "-nt", "-gtr", aln_file])
    newick_str = result.stdout
    if not newick_str or not newick_str.strip():
        raise ExternalToolError(
            "FastTree returned an empty tree — the alignment is probably empty "
            "or has fewer than 3 sequences."
        )
    tree = Phylo.read(io.StringIO(newick_str), "newick")
    _check_rootable(tree, "FastTree")
    # L'enracinement au point médian est indispensable : sans lui, FastTree rend
    # un arbre non enraciné que Plotly dessine à partir d'un nœud arbitraire.
    tree.root_at_midpoint()
    return tree


# fonction de construction de l'arbre avec IQ-TREE2 (ModelFinder + ultrafast bootstrap)
# même principe que pour fasttree
def build_tree_iqtree2(aln_file):
    _run_tool(
        "IQ-TREE",
        [
            get_iqtree_cmd(),
            "-s",
            aln_file,
            "-m",
            "MFP",
            "-bb",
            "1000",
            "-nt",
            "AUTO",
            "-redo",
        ],
    )
    treefile = aln_file + ".treefile"
    if not os.path.exists(treefile):
        raise ExternalToolError(
            "IQ-TREE finished without writing a tree file — check the alignment "
            "(at least 3 distinct sequences are needed for a bootstrap run)."
        )
    tree = Phylo.read(treefile, "newick")
    _check_rootable(tree, "IQ-TREE")
    tree.root_at_midpoint()  # même raison que pour FastTree
    # IQ-TREE2 exprime le bootstrap ultrafast en 0-100, FastTree en 0-1 (voir tree_to_plotly) - on normalise ici
    for clade in tree.find_clades():
        if clade.confidence is not None:
            clade.confidence = clade.confidence / 100
    return tree


# alignement des séquences avec Mafft
def align_sequences_mafft(input_fasta_path, output_fasta_path):
    with open(output_fasta_path, "w", encoding="utf-8") as out:
        _run_tool(
            "MAFFT", [get_mafft_cmd(), "--localpair", input_fasta_path], stdout=out
        )
    if os.path.getsize(output_fasta_path) == 0:
        raise ExternalToolError(
            "MAFFT produced an empty alignment — check that the input sequences "
            "are not empty."
        )


# trouve les voisins les plus proche de notre input (par default: 20)
# La méthode suit celle choisie par l'utilisateur : la sélection était toujours
# faite en Hamming, qui compare position par position. Sur une séquence partielle,
# les 20 "voisins" retenus n'avaient alors plus rien à voir avec les références les
# plus proches (mesuré : aucun voisin commun avec un classement pairwise), et
# l'arbre affiché ne contenait pas les vrais parents de la requête.
def find_closest_neighbours(
    query_sequence, reference_sequences, n=20, method="hamming"
):
    headers = list(reference_sequences.keys())
    sequences = [reference_sequences[h] for h in headers]
    scores = score_all(query_sequence, sequences, method)

    similarities = list(zip(headers, sequences, scores))
    # Sort by similarity descending, take top N
    similarities.sort(key=lambda x: x[2], reverse=True)
    return similarities[:n]


# fonction qui permet de nettoyé notre input
def clean_sequence(seq):
    valid = set("ATCGNatcgnRYSWKMBDHVryswkmbdhv")
    return "".join(c for c in seq if c in valid)


# MAFFT, FastTree et IQ-TREE coupent les noms de séquence au premier espace, et
# le format Newick réserve ( ) , : ; ' . Les en-têtes livrés contiennent des
# espaces : les feuilles de l'arbre perdaient alors le génotype, donc aussi leur
# couleur (toutes grises). On remplace ces caractères avant d'écrire le FASTA.
_TREE_NAME_RE = re.compile(r"[\s(),:;'\"\[\]]+")


def tree_safe_name(header: str) -> str:
    cleaned = _TREE_NAME_RE.sub("_", str(header).strip()).strip("_")
    return cleaned[:90] or "sequence"


# écrit les fichier fasta temporaires qui seront utilisé par FastTree
def write_temp_fasta(query_header, query_sequence, neighbours, output_path):
    with open(output_path, "w", encoding="utf-8") as f:
        f.write(
            f">QUERY_{tree_safe_name(query_header)}\n{clean_sequence(query_sequence)}\n"
        )
        f.writelines(
            f">{tree_safe_name(header)}\n{clean_sequence(seq)}\n"
            for header, seq, _score in neighbours
        )


# ============================================================================
# ============================================================================


# Color mapping (generated)
def get_color(name):
    if not name:
        return "#888888"
    parts = name.split("|")
    if len(parts) < 3:
        return "#888888"
    genotype = parts[2]
    if genotype in ("?", "UNKNOWN", "") or genotype.startswith("UNCL"):
        return "#888888"
    idx = zlib.crc32(genotype.encode()) % len(PALETTE)
    return PALETTE[idx]
