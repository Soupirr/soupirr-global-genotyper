"""Traduction, recherche de motifs et analyse du site de clivage.

Les motifs utilisés ici sont fictifs (Ala / Cys) : on teste la mécanique, pas la biologie.
"""

import pytest

from genotyper.analyzer import CleavageSiteAnalyzer as C

START = 333
ALPHA = "AAAAAA"  # 6 x Ala  -> codon GCT
BETA = "CCCCCC"  # 6 x Cys  -> codon TGT
# "beta" en premier : l'ancien code le faisait gagner dans tous les cadres
MOTIFS = {"beta": {BETA: "beta-1"}, "alpha": {ALPHA: "alpha-1"}}


def build_sequence(length=500, main_motif=True, shifted_motif=True):
    """Séquence de test : filler sans C ni T, motifs posés à des positions connues."""
    seq = list("GGA" * (length // 3 + 2))[:length]

    def put(pos, codon, times):
        for k in range(times):
            seq[pos + 3 * k : pos + 3 * k + 3] = list(codon)

    if main_motif:
        put(START, "GCT", 6)  # cadre principal, pile sur le site attendu -> alpha
    if shifted_motif:
        put(400, "TGT", 6)  # aligné sur le cadre +1 seulement -> beta
    return "".join(seq)


class TestTranslation:
    def test_translates_codons(self):
        assert C.translate_to_protein("ATGGCTTGT") == "MAC"

    def test_ambiguous_codon_becomes_x(self):
        assert C.translate_to_protein("ATGNNNGCT") == "MXA"

    def test_trailing_incomplete_codon_is_dropped(self):
        assert C.translate_to_protein("ATGGC") == "M"

    def test_stop_codon(self):
        assert C.translate_to_protein("ATGTAA") == "M*"


class TestFindMotif:
    def test_returns_position(self):
        assert C.find_motif("AAA", "QQAAAQ") == 2

    def test_absent_motif_returns_none(self):
        assert C.find_motif("AAA", "QQQQ") is None

    def test_x_is_a_wildcard_in_the_motif(self):
        assert C.find_motif("AXA", "QAWAQ") == 1

    def test_motif_longer_than_sequence(self):
        assert C.find_motif("AAAAAA", "AAA") is None

    def test_empty_motif(self):
        assert C.find_motif("", "AAA") is None

    def test_motif_matches_wraps_find_motif(self):
        assert C.motif_matches("AAA", "QQAAAQ") is True
        assert C.motif_matches("AAA", "QQQ") is False


class TestReadingFrames:
    """Bug corrigé : un motif trouvé dans un cadre décalé écrasait le cadre principal."""

    def test_each_frame_is_annotated_on_its_own(self):
        main, plus, minus = C.analyze(
            build_sequence(), cleavage_start=START, motifs_by_type=MOTIFS
        )
        assert main["pathogenicity"] == "alpha"
        assert plus["pathogenicity"] == "beta"
        assert minus["pathogenicity"] == "Undetermined"

    def test_main_frame_keeps_the_motif_nearest_the_expected_site(self):
        main, _, _ = C.analyze(
            build_sequence(), cleavage_start=START, motifs_by_type=MOTIFS
        )
        assert main["motif_type"] == ALPHA
        assert main["motif_position"] == 29  # 29 codons = la fenêtre de tolérance

    def test_a_shifted_hit_does_not_create_a_main_frame_call(self):
        main, plus, _ = C.analyze(
            build_sequence(main_motif=False),
            cleavage_start=START,
            motifs_by_type=MOTIFS,
        )
        assert main["pathogenicity"] == "Undetermined"
        assert main["motif_position"] is None
        assert plus["pathogenicity"] == "beta"

    def test_no_motif_at_all(self):
        main, plus, minus = C.analyze(
            build_sequence(main_motif=False, shifted_motif=False),
            cleavage_start=START,
            motifs_by_type=MOTIFS,
        )
        for frame in (main, plus, minus):
            assert frame["pathogenicity"] == "Undetermined"
            assert frame["cleavage_region_found"] is True


class TestLengthGuard:
    """Bug corrigé : seul le DÉBUT de la fenêtre était vérifié."""

    @pytest.mark.parametrize("length", [0, 246, 250, 300, 356])
    def test_sequence_too_short_is_not_analysed(self, length):
        main, plus, minus = C.analyze(
            build_sequence()[:length], cleavage_start=START, motifs_by_type=MOTIFS
        )
        for frame in (main, plus, minus):
            assert frame["cleavage_region_found"] is False
            assert frame["cleavage_protein"] is None

    def test_sequence_covering_the_whole_site_is_analysed(self):
        main, _, _ = C.analyze(
            build_sequence()[: START + C.CLEAVAGE_LENGTH],
            cleavage_start=START,
            motifs_by_type=MOTIFS,
        )
        assert main["cleavage_region_found"] is True
        assert main["cleavage_protein"]
