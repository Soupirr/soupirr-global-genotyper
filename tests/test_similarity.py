"""Mesures de similarité et pipeline d'attribution (couverture, statut, marge)."""

import pytest

from genotyper.analyzer import (
    DEFAULT_MIN_COVERAGE,
    FASTAParser,
    GenotypeIdentifier,
    SequenceSimilarity,
    analyze_sequence,
)

REF_A = "ATCG" * 400  # 1600 nt
REF_B = "ATCGATCA" * 200  # 1600 nt, ~12,5 % de différence
REFS = {"R|A1|G1|host|country|?|2000": REF_A, "R|A2|G2|host|country|?|2001": REF_B}


class TestHamming:
    def test_identical(self):
        assert SequenceSimilarity.hamming_distance("ATCG", "ATCG") == 100.0

    def test_half_matching(self):
        assert SequenceSimilarity.hamming_distance("ATCG", "ATGA") == 50.0

    def test_truncates_to_the_shorter_sequence(self):
        assert SequenceSimilarity.hamming_distance("ATCGATCG", "ATCG") == 100.0

    def test_empty(self):
        assert SequenceSimilarity.hamming_distance("", "ATCG") == 0.0


class TestPairwise:
    def test_identical(self):
        assert SequenceSimilarity.pairwise_similarity(REF_A, REF_A) == 100.0

    def test_never_above_100(self):
        assert SequenceSimilarity.pairwise_similarity("ATCGATCG", "ATCGATCA") <= 100.0

    def test_perfect_fragment_scores_100(self):
        """Avec les gaps terminaux gratuits, un fragment parfait n'est plus pénalisé
        pour ce qui lui manque (il tombait à ~18 % auparavant)."""
        fragment = REF_A[400:700]
        assert SequenceSimilarity.pairwise_similarity(fragment, REF_A) == 100.0

    def test_equal_length_matches_the_historical_formula(self):
        """À longueur égale, min() == max() : le score ne change pas."""
        score = SequenceSimilarity.pairwise_similarity(REF_A, REF_B)
        assert score == pytest.approx(87.5, abs=0.5)

    def test_empty_sequences(self):
        assert SequenceSimilarity.pairwise_similarity("", "") == 100.0
        assert SequenceSimilarity.pairwise_similarity("", "ATCG") == 0.0

    def test_unrelated_fragment_stays_below_a_perfect_match(self):
        fragment = REF_A[400:700]
        assert SequenceSimilarity.pairwise_similarity(
            fragment, REF_B
        ) < SequenceSimilarity.pairwise_similarity(fragment, REF_A)


class TestGenotypeIdentifier:
    def test_ranks_the_matching_genotype_first(self):
        matches = GenotypeIdentifier(REFS).identify(REF_A, method="pairwise", top_n=2)
        assert matches[0][0] == "G1"
        assert matches[0][1] >= matches[1][1]

    def test_tuple_layout(self):
        genotype, avg, count, best_header, best_score = GenotypeIdentifier(
            REFS
        ).identify(REF_A, method="hamming", top_n=1)[0]
        assert genotype == "G1"
        assert count == 1
        assert best_header in REFS
        assert 0 <= avg <= 100 and 0 <= best_score <= 100

    def test_header_without_genotype_field(self):
        matches = GenotypeIdentifier({"sans_pipe": REF_A}).identify(
            REF_A, method="hamming", top_n=1
        )
        assert matches[0][0] == "Unknown"


class TestAssignmentStatus:
    def test_full_length_query_is_assigned(self):
        result = analyze_sequence(f">q\n{REF_A}", REFS, similarity_method="pairwise")
        assert result["assignment_status"] == "assigned"
        assert result["coverage"] == 1.0
        assert result["median_ref_length"] == 1600

    def test_partial_query_is_flagged(self):
        result = analyze_sequence(
            f">q\n{REF_A[:200]}", REFS, similarity_method="pairwise"
        )
        assert result["assignment_status"] == "low_coverage"
        assert result["coverage"] < DEFAULT_MIN_COVERAGE

    def test_coverage_threshold_is_configurable(self):
        result = analyze_sequence(
            f">q\n{REF_A[:200]}",
            REFS,
            similarity_method="pairwise",
            pathogenicity_config={"min_coverage": 0.1},
        )
        assert result["assignment_status"] == "assigned"

    def test_similarity_floor_marks_unassigned(self):
        mutated = list(REF_A)
        for i in range(0, len(mutated), 25):
            mutated[i] = "T" if mutated[i] != "T" else "A"
        result = analyze_sequence(
            f">q\n{''.join(mutated)}",
            REFS,
            similarity_method="pairwise",
            pathogenicity_config={"min_similarity": 97.0},
        )
        assert result["assignment_status"] == "unassigned"

    def test_no_similarity_floor_by_default(self):
        result = analyze_sequence(f">q\n{REF_B}", REFS, similarity_method="pairwise")
        assert result["assignment_status"] == "assigned"

    def test_empty_reference_set(self):
        result = analyze_sequence(f">q\n{REF_A}", {}, similarity_method="pairwise")
        assert result["assignment_status"] == "no_reference"
        assert result["coverage"] == 0.0

    def test_margin_between_top_two(self):
        result = analyze_sequence(f">q\n{REF_A}", REFS, similarity_method="pairwise")
        assert result["score_margin"] > 0

    def test_margin_is_none_with_a_single_genotype(self):
        result = analyze_sequence(
            f">q\n{REF_A}",
            {"R|A1|G1|h|c|?|2000": REF_A},
            similarity_method="pairwise",
        )
        assert result["score_margin"] is None


class TestFastaParsing:
    def test_parse_text_keeps_only_valid_nucleotides(self):
        parsed = FASTAParser.parse_text(">h\nAT-CG 123\nNNRY\n")
        assert parsed["h"] == "ATCGNNRY"

    def test_parse_text_reads_several_records(self):
        parsed = FASTAParser.parse_text(">a\nATCG\n>b\nGGGG\n")
        assert parsed == {"a": "ATCG", "b": "GGGG"}

    def test_parse_file_raises_instead_of_swallowing(self, tmp_path):
        """Avant : print() invisible et dictionnaire vide, donc aucune erreur affichée."""
        with pytest.raises(OSError):
            FASTAParser.parse_file(str(tmp_path / "absent.fas"))

    def test_parse_file_reads_a_normal_file(self, tmp_path):
        path = tmp_path / "ok.fas"
        path.write_text(">h|A|G1|x|y|?|2000\nATCG\n")
        assert FASTAParser.parse_file(str(path)) == {"h|A|G1|x|y|?|2000": "ATCG"}
