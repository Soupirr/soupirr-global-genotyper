"""Création et listage des entrées du registre de références.

Ce module ne dépend PAS de Streamlit : il reçoit des (nom de fichier, octets) et
écrit sur le disque, ce qui le rend testable. Toute la validation des noms est ici,
y compris le refus des noms qui sortiraient du dossier des entrées.
"""

import json
import os

from genotyper.migration import migrate_fasta_text


# Levée quand une entrée ne peut pas être créée. Le message est destiné à l'utilisateur.
class RegistryError(ValueError):
    pass


# Un nom d'entrée ou de gène devient un nom de dossier : il ne doit donc contenir
# ni séparateur de chemin, ni "..", sous peine d'écrire n'importe où sur le disque.
def validate_name(name: str, label: str = "entry") -> str:
    cleaned = (name or "").strip()
    if not cleaned:
        raise RegistryError(f"Please enter a {label} name.")
    separators = {os.path.sep, os.path.altsep, "/", "\\"} - {None}
    if cleaned in {".", ".."} or any(sep in cleaned for sep in separators):
        raise RegistryError(
            f"Invalid {label} name {cleaned!r}: it must not contain a path separator."
        )
    if cleaned.startswith("."):
        raise RegistryError(
            f"Invalid {label} name {cleaned!r}: it must not start with a dot."
        )
    if "\x00" in cleaned:
        raise RegistryError(f"Invalid {label} name: it contains a null byte.")
    return cleaned


# Le nom d'un fichier téléversé vient du client : on ne garde que le nom de base.
def safe_filename(filename: str) -> str:
    base = os.path.basename((filename or "").strip().replace("\\", "/").split("/")[-1])
    if not base or base in {".", ".."}:
        raise RegistryError(f"Invalid file name {filename!r}.")
    return base


# Garde-fou final : le chemin construit doit rester sous le dossier des entrées.
def _resolve_under(root: str, *parts: str) -> str:
    target = os.path.realpath(os.path.join(root, *parts))
    root_real = os.path.realpath(root)
    if target != root_real and not target.startswith(root_real + os.path.sep):
        raise RegistryError("Invalid name: the path would escape the entries folder.")
    return target


# Écrit les FASTA migrés d'un gène (ou d'une entrée mono) et renvoie le rapport
def _write_fasta_files(dest_dir: str, files, report_prefix: str = "") -> list:
    report = []
    for filename, raw_bytes in files:
        name = safe_filename(filename)
        raw_text = bytes(raw_bytes).decode("utf-8-sig", errors="ignore")
        migrated_text, mig_stats = migrate_fasta_text(raw_text)
        with open(os.path.join(dest_dir, name), "w", encoding="utf-8") as f:
            f.write(migrated_text)
        report.append((f"{report_prefix}{name}", mig_stats))
    return report


def _write_config(dest_dir: str, cleavage_start=0, pattern: str = "") -> None:
    config = {}
    if cleavage_start:
        config["cleavage_start"] = int(cleavage_start)
    if pattern:
        config["genotype_pattern"] = pattern
    if config:
        with open(os.path.join(dest_dir, "_config.json"), "w", encoding="utf-8") as f:
            json.dump(config, f, indent=2)


def _write_motifs(dest_dir: str, basename: str, motif_bytes) -> None:
    if motif_bytes is None:
        return
    with open(os.path.join(dest_dir, f"{basename}_motifs.csv"), "wb") as f:
        f.write(bytes(motif_bytes))


# Entrée mono-gène : les FASTA vont à la racine de l'entrée.
# files = liste de (nom de fichier, octets)
def create_mono_entry(
    seq_folder: str,
    entry_name: str,
    files,
    cleavage_start=0,
    motif_bytes=None,
) -> list:
    name = validate_name(entry_name)
    if not files:
        raise RegistryError("Please select at least one FASTA file.")
    entry_path = _resolve_under(seq_folder, name)
    os.makedirs(entry_path, exist_ok=True)
    report = _write_fasta_files(entry_path, files)
    _write_config(entry_path, cleavage_start=cleavage_start)
    _write_motifs(entry_path, name, motif_bytes)
    return report


# Entrée multi-gènes : un sous-dossier par gène.
# genes = liste de dicts {name, files, cleavage, pattern, motif}
def create_multi_entry(seq_folder: str, entry_name: str, genes) -> list:
    name = validate_name(entry_name)
    if not genes:
        raise RegistryError("Please add at least one gene.")

    # On valide TOUT avant d'écrire quoi que ce soit, pour ne pas laisser une
    # entrée à moitié créée derrière soi.
    checked = []
    for gene in genes:
        gene_name = validate_name(gene.get("name", ""), label="gene")
        if not gene.get("files"):
            raise RegistryError(
                f"Please upload at least one FASTA file for gene {gene_name!r}."
            )
        checked.append((gene_name, gene))
    if len({gene_name for gene_name, _ in checked}) != len(checked):
        raise RegistryError("Two genes cannot have the same name.")

    entry_path = _resolve_under(seq_folder, name)
    os.makedirs(entry_path, exist_ok=True)
    report = []
    for gene_name, gene in checked:
        gene_path = _resolve_under(seq_folder, name, gene_name)
        os.makedirs(gene_path, exist_ok=True)
        report += _write_fasta_files(gene_path, gene["files"], f"{gene_name}/")
        _write_config(
            gene_path,
            cleavage_start=gene.get("cleavage", 0),
            pattern=(gene.get("pattern") or "").strip(),
        )
        _write_motifs(gene_path, gene_name, gene.get("motif"))
    return report


# Liste les entrées disponibles (dossiers du registre), triées
def list_entries(seq_folder: str) -> list:
    if not os.path.isdir(seq_folder):
        return []
    return sorted(
        d for d in os.listdir(seq_folder) if os.path.isdir(os.path.join(seq_folder, d))
    )
