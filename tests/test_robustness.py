"""Tests des corrections de robustesse de la version 2.3.0.

Chaque test correspond à un problème constaté sur l'application livrée : il
échoue sur le code d'avant et passe sur celui d'après.
"""

import pytest

from genotyper.analyzer import (
    FASTAParser,
    find_closest_neighbours,
    score_all,
    tree_safe_name,
)
from genotyper.exports import safe_name, timestamped
from genotyper.migration import find_region, load_migration_data, normalize_place
from genotyper.tabs.analyze_tab import option_label

# ---------------------------------------------------------------- lecture FASTA


def test_rna_is_converted_not_dropped():
    # Avant : les U étaient supprimés, la séquence raccourcissait sans message.
    assert FASTAParser.parse_text(">r\nACGUACGU") == {"r": "ACGTACGT"}


def test_byte_order_mark_is_ignored():
    # Un FASTA enregistré par le Bloc-notes Windows commence par un BOM.
    assert FASTAParser.parse_text("﻿>b\nACGT") == {"b": "ACGT"}


def test_duplicate_headers_are_kept_apart():
    # Avant : la deuxième séquence écrasait la première, silencieusement.
    parsed = FASTAParser.parse_text(">a\nAC\n>a\nGT")
    assert len(parsed) == 2
    assert list(parsed.values()) == ["AC", "GT"]


def test_pasted_sequence_drops_alignment_gaps():
    assert FASTAParser.parse_text(">g\nAC-GT") == {"g": "ACGT"}


def test_file_keeps_alignment_gaps(tmp_path):
    # Les références livrées sont alignées : Hamming compare position par
    # position et a besoin des gaps.
    path = tmp_path / "refs.fas"
    path.write_text(">v|X|1|h|c|r|2020\nAC-GT\n", encoding="utf-8")
    assert FASTAParser.parse_file(str(path)) == {"v|X|1|h|c|r|2020": "AC-GT"}


def test_file_with_accents_and_bom_is_read(tmp_path):
    path = tmp_path / "accents.fas"
    path.write_bytes(">échantillon|A|1|h|c|r|2020\nACGT\n".encode("utf-8-sig"))
    assert FASTAParser.parse_file(str(path)) == {"échantillon|A|1|h|c|r|2020": "ACGT"}


def test_unknown_characters_are_ignored():
    assert FASTAParser.parse_text(">x\nAC9GT*") == {"x": "ACGT"}


# ------------------------------------------------------------- noms de fichiers


@pytest.mark.parametrize(
    "header",
    [
        "NDV|AF217084|I.1.1|Chicken|Australia|?|1966",
        "isolate ovine/Morocco/2024",
        'weird:"name"*',
        "   ",
        "CON",
    ],
)
def test_export_names_are_valid_on_windows(header):
    name = timestamped(header, "nwk")
    assert not set(name) & set('<>:"/\\|?*')
    assert name.split("_")[0] not in {"", "CON"}
    assert name.endswith(".nwk")


def test_safe_name_falls_back_when_everything_is_stripped():
    assert safe_name("///") == "export"


# ------------------------------------------------------------------- étiquettes


def test_option_labels_stay_unique_when_headers_share_a_prefix():
    # Avant : tronquées à 20 caractères, elles devenaient identiques et la
    # sélection renvoyait toujours la première séquence.
    headers = [f"sample_from_farm_Agadir_2026_{i}" for i in range(3)]
    labels = [option_label(h, i) for i, h in enumerate(headers)]
    assert len(set(labels)) == 3


# ------------------------------------------------------------------- arbres


@pytest.mark.parametrize(
    "header, forbidden",
    [
        ("MF384503.1|Orbivirus caerulinguae|23||Indonesia|?|2017", " "),
        ("name(with)parens", "("),
        ("name,with,commas", ","),
        ("name:with:colons", ":"),
    ],
)
def test_tree_names_lose_separators_that_truncate_leaves(header, forbidden):
    # MAFFT et FastTree coupent au premier espace : le génotype disparaissait
    # des feuilles, et leur couleur avec.
    assert forbidden not in tree_safe_name(header)


def test_tree_name_keeps_the_genotype_field():
    name = tree_safe_name("MF384503.1|Orbivirus caerulinguae|23||Indonesia|?|2017")
    assert name.split("|")[2] == "23"


# ------------------------------------------------------- voisins et parallélisme


def _refs():
    return {
        f"v|ACC{i}|G{i % 3}|host|country|?|2020": base
        for i, base in enumerate(
            ["ACGTACGTAC", "ACGTACGTAA", "TTTTTTTTTT", "ACGTACGTAG", "GGGGGGGGGG"]
        )
    }


def test_neighbours_follow_the_requested_method():
    refs = _refs()
    query = "ACGTACGTAC"
    hamming = [
        h for h, _, _ in find_closest_neighbours(query, refs, n=2, method="hamming")
    ]
    pairwise = [
        h for h, _, _ in find_closest_neighbours(query, refs, n=2, method="pairwise")
    ]
    assert hamming[0] == pairwise[0]  # la meilleure reference reste la meme
    assert all(isinstance(h, str) for h in hamming + pairwise)


def test_parallel_and_sequential_scores_match(monkeypatch):
    refs = [f"ACGTACGTAC{i % 4}" for i in range(400)]
    query = "ACGTACGTAC"
    monkeypatch.setenv("SGG_WORKERS", "1")
    sequential = score_all(query, refs, "pairwise")
    monkeypatch.delenv("SGG_WORKERS")
    parallel = score_all(query, refs, "pairwise")
    assert sequential == parallel


# -------------------------------------------------------------- géolocalisation


def test_multi_word_regions_are_recognised():
    # Avant : la recherche se faisait mot à mot, « New York » ne matchait jamais.
    _hosts, regions, _countries = load_migration_data()
    assert find_region("USA: New York", regions) == "New_York"
    # Le nom canonique est celui du référentiel (NeiMongol), car c'est lui que
    # la carte recherche ensuite dans china_provinces.csv.
    assert find_region("China: Inner Mongolia", regions) == "NeiMongol"
    assert find_region("China: Nei Mongol", regions) == "NeiMongol"
    assert find_region("Russia: Novosibirsk region", regions) == "Novosibirsk_region"


def test_single_word_regions_still_work():
    _hosts, regions, _countries = load_migration_data()
    assert find_region("China: Guangdong", regions) == "Guangdong"
    assert find_region("Nowhere: Atlantis", regions) == "?"


def test_country_matching_ignores_accents():
    _hosts, _regions, countries = load_migration_data()
    assert countries[normalize_place("Cote d'Ivoire")] == "Côte d'Ivoire"
    assert countries[normalize_place("Côte_d'Ivoire")] == "Côte d'Ivoire"


# ------------------------------------------------- re-import d'un fichier migré


def test_already_migrated_headers_are_left_untouched():
    from genotyper.migration import is_migrated_header, migrate_fasta_text

    header = "NDV|AF217084|I.1.1|Chicken|Australia|?|1966"
    assert is_migrated_header(header)
    text, stats = migrate_fasta_text(f">{header}\nACGTACGT\n")
    assert f">{header}\n" in text
    assert stats["already_migrated"] == 1
    assert stats["converted"] == 1


def test_ncbi_headers_are_not_mistaken_for_migrated_ones():
    from genotyper.migration import is_migrated_header

    assert not is_migrated_header(
        "MH169357.1|Alphainfluenzavirus influenzae|H7N7|Anatidae|South_Korea|?|2020"
    )
    assert not is_migrated_header("too|few|fields")


# ------------------------------------------------------- durée de la validation


def test_duration_is_human_readable():
    from genotyper.tabs.validation_tab import _format_duration

    assert _format_duration(45) == "45s"
    assert _format_duration(125) == "2min 05s"
    assert _format_duration(7400) == "2h 03min"


def test_eta_is_empty_before_the_first_result():
    import time as _time

    from genotyper.tabs.validation_tab import _eta

    assert _eta(_time.time(), 0, 10) == ""
    assert "left" in _eta(_time.time() - 10, 5, 10)


# ------------------------------------- surlignage du motif dans l'interface


def test_display_uses_the_position_chosen_by_the_analysis():
    """Le surlignage prenait la PREMIÈRE occurrence, l'analyse retient celle la
    plus proche du site attendu : sur deux occurrences, l'interface ne montrait
    pas le motif qui a décidé du verdict."""
    from genotyper.analyzer import CleavageSiteAnalyzer

    protein = "AAKKRAAAAAAAAAKKRAA"
    motifs = {"virulent": {"KKR": "test-motif"}}
    result = {"pathogenicity": "Undetermined", "motif_type": None}
    # site attendu proche de la deuxième occurrence (index 14)
    CleavageSiteAnalyzer._annotate_frame(result, protein, motifs, expected_aa=14)
    assert result["motif_position"] == 14
    assert protein.find("KKR") == 2  # la première occurrence n'est pas celle-ci
