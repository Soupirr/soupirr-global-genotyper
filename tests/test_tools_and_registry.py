"""Outils externes (messages d'échec) et création d'entrées du registre."""

import json
import os

import pytest

from genotyper import analyzer as A
from genotyper.registry import (
    RegistryError,
    create_mono_entry,
    create_multi_entry,
    list_entries,
    safe_filename,
    validate_name,
)

FASTA = b">NDV|AF000001|I.1.1|Chicken|Australia|?|1966\nATCGATCGATCG\n"


class TestExternalTools:
    def test_missing_tool_raises_with_an_install_hint(self, monkeypatch):
        """Avant : on renvoyait le chemin du .bat Windows même sur Linux."""
        monkeypatch.setenv("PATH", "/nonexistent")
        monkeypatch.setattr(os.path, "exists", lambda _p: False)
        with pytest.raises(A.ExternalToolError) as err:
            A.get_mafft_cmd()
        assert "MAFFT not found" in str(err.value)
        assert "conda install" in str(err.value)

    def test_missing_tools_lists_all_of_them(self, monkeypatch):
        monkeypatch.setenv("PATH", "/nonexistent")
        monkeypatch.setattr(os.path, "exists", lambda _p: False)
        assert len(A.missing_tools()) == 3

    def test_failing_tool_reports_its_own_error(self):
        """Le message garde la première ET la dernière ligne de stderr : MAFFT met
        son erreur en premier puis déroule son aide, FastTree la met en dernier."""
        import sys

        code = (
            "import sys; print('premiere ligne', file=sys.stderr); "
            "print('bruit', file=sys.stderr); "
            "print('derniere ligne', file=sys.stderr); sys.exit(3)"
        )
        with pytest.raises(A.ExternalToolError) as err:
            A._run_tool("FAKE", [sys.executable, "-c", code])
        message = str(err.value)
        assert "exit code 3" in message
        assert "premiere ligne" in message
        assert "derniere ligne" in message

    def test_tool_that_cannot_start(self):
        with pytest.raises(A.ExternalToolError):
            A._run_tool("FAKE", ["/nonexistent/binaire", "--version"])

    def test_tree_with_too_few_leaves(self):
        """root_at_midpoint() de Biopython lève un UnboundLocalError sous 3 feuilles."""
        import io

        from Bio import Phylo

        tree = Phylo.read(io.StringIO("(a:0.1);"), "newick")
        with pytest.raises(A.ExternalToolError) as err:
            A._check_rootable(tree, "FastTree")
        assert "at least 3" in str(err.value)


class TestNameValidation:
    @pytest.mark.parametrize("bad", ["", "   ", ".", "..", "../escape", "a/b", "a\\b"])
    def test_rejects_dangerous_names(self, bad):
        with pytest.raises(RegistryError):
            validate_name(bad)

    def test_keeps_a_normal_name_and_strips_spaces(self):
        assert validate_name("  Newcastle Disease Virus F gene  ") == (
            "Newcastle Disease Virus F gene"
        )

    def test_safe_filename_keeps_only_the_base_name(self):
        assert safe_filename("../../etc/passwd.fas") == "passwd.fas"
        assert safe_filename("refs.fas") == "refs.fas"

    @pytest.mark.parametrize("bad", ["", "..", "/"])
    def test_safe_filename_rejects_empty_names(self, bad):
        with pytest.raises(RegistryError):
            safe_filename(bad)


class TestCreateEntry:
    def test_mono_entry_writes_fasta_config_and_motifs(self, tmp_path):
        seq_folder = str(tmp_path)
        report = create_mono_entry(
            seq_folder,
            "My Virus",
            [("refs.fas", FASTA)],
            cleavage_start=333,
            motif_bytes=b"motif,label,type\nAAAAAA,alpha-1,alpha\n",
        )
        entry = tmp_path / "My Virus"
        assert (entry / "refs.fas").exists()
        assert json.loads((entry / "_config.json").read_text()) == {
            "cleavage_start": 333
        }
        assert (entry / "My Virus_motifs.csv").exists()
        assert report and report[0][0] == "refs.fas"

    def test_mono_entry_without_cleavage_writes_no_config(self, tmp_path):
        create_mono_entry(str(tmp_path), "Plain", [("refs.fas", FASTA)])
        assert not (tmp_path / "Plain" / "_config.json").exists()

    def test_mono_entry_requires_a_file(self, tmp_path):
        with pytest.raises(RegistryError):
            create_mono_entry(str(tmp_path), "Empty", [])

    def test_entry_name_cannot_escape_the_folder(self, tmp_path):
        with pytest.raises(RegistryError):
            create_mono_entry(str(tmp_path), "../escaped", [("refs.fas", FASTA)])
        assert not (tmp_path.parent / "escaped").exists()

    def test_uploaded_file_name_cannot_escape_the_folder(self, tmp_path):
        create_mono_entry(str(tmp_path), "Safe", [("../../evil.fas", FASTA)])
        assert (tmp_path / "Safe" / "evil.fas").exists()

    def test_multi_entry_creates_one_folder_per_gene(self, tmp_path):
        report = create_multi_entry(
            str(tmp_path),
            "Influenza",
            [
                {
                    "name": "HA",
                    "files": [("ha.fas", FASTA)],
                    "cleavage": 1017,
                    "pattern": r"H\d+",
                    "motif": None,
                },
                {
                    "name": "NA",
                    "files": [("na.fas", FASTA)],
                    "cleavage": 0,
                    "pattern": r"N\d+",
                    "motif": None,
                },
            ],
        )
        entry = tmp_path / "Influenza"
        assert (entry / "HA" / "ha.fas").exists()
        assert (entry / "NA" / "na.fas").exists()
        assert json.loads((entry / "HA" / "_config.json").read_text()) == {
            "cleavage_start": 1017,
            "genotype_pattern": r"H\d+",
        }
        assert json.loads((entry / "NA" / "_config.json").read_text()) == {
            "genotype_pattern": r"N\d+"
        }
        assert [name for name, _ in report] == ["HA/ha.fas", "NA/na.fas"]

    def test_multi_entry_validates_everything_before_writing(self, tmp_path):
        """Un gène invalide ne doit pas laisser une entrée à moitié créée."""
        with pytest.raises(RegistryError):
            create_multi_entry(
                str(tmp_path),
                "Partial",
                [
                    {"name": "HA", "files": [("ha.fas", FASTA)]},
                    {"name": "", "files": [("na.fas", FASTA)]},
                ],
            )
        assert not (tmp_path / "Partial").exists()

    def test_multi_entry_refuses_duplicate_gene_names(self, tmp_path):
        with pytest.raises(RegistryError):
            create_multi_entry(
                str(tmp_path),
                "Dup",
                [
                    {"name": "HA", "files": [("a.fas", FASTA)]},
                    {"name": "HA", "files": [("b.fas", FASTA)]},
                ],
            )

    def test_accepts_what_app_py_passes(self, tmp_path):
        """app.py convertit les fichiers Streamlit en (nom, octets) :
        on vérifie ce contrat avec un objet qui expose la même interface."""
        import io

        uploaded = io.BytesIO(FASTA)
        uploaded.name = "upload.fas"
        create_mono_entry(
            str(tmp_path),
            "From UI",
            [(uploaded.name, uploaded.getbuffer().tobytes())],
            motif_bytes=io.BytesIO(b"motif,label,type\n").getbuffer().tobytes(),
        )
        assert (tmp_path / "From UI" / "upload.fas").exists()
        assert (tmp_path / "From UI" / "From UI_motifs.csv").exists()

    def test_list_entries(self, tmp_path):
        assert list_entries(str(tmp_path / "absent")) == []
        create_mono_entry(str(tmp_path), "B entry", [("refs.fas", FASTA)])
        create_mono_entry(str(tmp_path), "A entry", [("refs.fas", FASTA)])
        assert list_entries(str(tmp_path)) == ["A entry", "B entry"]


class TestGeneConfig:
    def test_reads_the_assignment_thresholds(self, tmp_path):
        (tmp_path / "_config.json").write_text(
            json.dumps(
                {
                    "cleavage_start": 333,
                    "genotype_pattern": r"H\d+",
                    "min_coverage": 0.5,
                    "min_similarity": 92.5,
                }
            )
        )
        config = A.load_gene_config(str(tmp_path))
        assert config["cleavage_start"] == 333
        assert config["min_coverage"] == 0.5
        assert config["min_similarity"] == 92.5

    def test_missing_config_is_not_an_error(self, tmp_path):
        assert A.load_gene_config(str(tmp_path)) == {}


# --------------------------------------------------------- noms des binaires


def test_iqtree_is_found_under_each_distribution_name(monkeypatch):
    """Arch (AUR iqtree-bin) installe `iqtree3`, Debian `iqtree`, conda
    `iqtree2` : les trois doivent être reconnus."""
    from genotyper import analyzer

    for installed in ("iqtree2", "iqtree3", "iqtree"):
        monkeypatch.setattr(
            analyzer.shutil,
            "which",
            lambda name, _want=installed: f"/usr/bin/{name}" if name == _want else None,
        )
        assert analyzer.get_iqtree_cmd() == f"/usr/bin/{installed}"


def test_iqtree2_wins_when_several_versions_are_installed(monkeypatch):
    """La v2 est celle embarquée dans l'archive Windows : à égalité on la
    préfère, pour que les arbres restent comparables d'une plateforme à l'autre."""
    from genotyper import analyzer

    monkeypatch.setattr(analyzer.shutil, "which", lambda name: f"/usr/bin/{name}")
    assert analyzer.get_iqtree_cmd() == "/usr/bin/iqtree2"


def test_missing_iqtree_names_the_right_arch_package(monkeypatch):
    from genotyper import analyzer

    monkeypatch.setattr(analyzer.shutil, "which", lambda name: None)
    monkeypatch.setattr(analyzer.os.path, "exists", lambda path: False)
    with pytest.raises(analyzer.ExternalToolError) as err:
        analyzer.get_iqtree_cmd()
    assert "iqtree-bin" in str(err.value)
