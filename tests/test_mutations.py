"""Détection et localisation des mutations nucléotidiques."""

from genotyper.analyzer import find_mutations

# 36 nt, 12 codons, sans répétition gênante pour l'alignement
REF = "ATGAAACCCGGGTTTAAACCCGGGTTTAAACCCGGG"


def mutate(sequence, index, base):
    chars = list(sequence)
    chars[index] = base
    return "".join(chars)


def only(report):
    assert len(report["mutations"]) == 1, report["mutations"]
    return report["mutations"][0]


class TestSubstitutions:
    def test_identical_sequences_have_no_mutation(self):
        report = find_mutations(REF, REF)
        assert report["mutations"] == []
        assert report["identity"] == 100.0
        assert report["covered_length"] == len(REF)

    def test_position_is_one_based_on_the_reference(self):
        mutation = only(find_mutations(mutate(REF, 10, "T"), REF))
        assert mutation["position"] == 11
        assert (mutation["reference"], mutation["query"]) == ("G", "T")
        assert mutation["kind"] == "Substitution"

    def test_synonymous_change_is_named(self):
        # AAA -> AAG : lysine dans les deux cas
        mutation = only(find_mutations(mutate(REF, 5, "G"), REF))
        assert mutation["codon"] == 2
        assert mutation["amino_acid"] == "K>K"
        assert mutation["effect"] == "Synonymous"

    def test_missense_change_is_named(self):
        mutation = only(find_mutations(mutate(REF, 10, "T"), REF))
        assert mutation["amino_acid"] == "G>V"
        assert mutation["effect"] == "Missense"

    def test_stop_gained_is_named(self):
        query = mutate(mutate(mutate(REF, 12, "T"), 13, "A"), 14, "A")
        effects = {m["effect"] for m in find_mutations(query, REF)["mutations"]}
        assert effects == {"Nonsense (stop gained)"}

    def test_transition_and_transversion(self):
        transition = only(find_mutations(mutate(REF, 3, "G"), REF))  # A -> G
        transversion = only(find_mutations(mutate(REF, 3, "C"), REF))  # A -> C
        assert transition["change"] == "Transition"
        assert transversion["change"] == "Transversion"

    def test_reading_frame_shifts_the_codon_numbering(self):
        query = mutate(REF, 10, "T")
        assert only(find_mutations(query, REF, frame_offset=0))["codon"] == 4
        assert only(find_mutations(query, REF, frame_offset=1))["codon"] == 4
        assert only(find_mutations(query, REF, frame_offset=2))["codon"] == 3


class TestIndels:
    def test_a_deletion_is_one_row_not_one_per_base(self):
        mutation = only(find_mutations(REF[:9] + REF[12:], REF))
        assert mutation["kind"] == "Deletion (3 nt)"
        assert mutation["reference"] == "GGG"
        assert mutation["effect"] == "In-frame"

    def test_a_single_base_insertion_is_a_frameshift(self):
        mutation = only(find_mutations(REF[:9] + "T" + REF[9:], REF))
        assert mutation["kind"] == "Insertion (1 nt)"
        assert mutation["query"] == "T"
        assert "Frameshift" in mutation["effect"]


class TestPartialSequences:
    def test_missing_ends_are_not_deletions(self):
        """Le piège principal : une séquence partielle ne doit pas produire des
        centaines de fausses délétions."""
        report = find_mutations(REF[9:27], REF)
        assert report["mutations"] == []
        assert (report["covered_start"], report["covered_end"]) == (10, 27)
        assert report["covered_length"] == 18

    def test_a_mutation_inside_a_fragment_keeps_reference_numbering(self):
        fragment = mutate(REF[9:27], 1, "A" if REF[10] != "A" else "C")
        mutation = only(find_mutations(fragment, REF))
        assert mutation["position"] == 11


class TestAmbiguityAndEdgeCases:
    def test_ambiguous_bases_are_counted_apart_not_reported(self):
        report = find_mutations(mutate(REF, 7, "N"), REF)
        assert report["mutations"] == []
        assert report["ambiguous_positions"] == 1

    def test_empty_input_is_handled(self):
        for query, reference in (("", REF), (REF, ""), ("", "")):
            report = find_mutations(query, reference)
            assert report["mutations"] == []
            assert report["identity"] is None

    def test_lowercase_input_is_accepted(self):
        assert find_mutations(REF.lower(), REF)["mutations"] == []


class TestCleavageRegion:
    def test_mutation_inside_the_configured_site_is_flagged(self):
        inside = only(find_mutations(mutate(REF, 13, "A"), REF, cleavage_start=12))
        outside = only(find_mutations(mutate(REF, 3, "G"), REF, cleavage_start=12))
        assert inside["in_cleavage_region"] is True
        assert outside["in_cleavage_region"] is False

    def test_no_flag_without_configuration(self):
        mutation = only(find_mutations(mutate(REF, 13, "A"), REF))
        assert mutation["in_cleavage_region"] is False
