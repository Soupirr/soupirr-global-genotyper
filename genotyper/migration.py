"""NCBI Virus -> Toolbox FASTA header migration."""

import os
import unicodedata

import pandas as pd

from genotyper.analyzer import FASTAParser
from genotyper.config import HOSTS_FOLDER, LOCATION_FOLDER

# Nombre maximal de mots d'un nom de lieu ("United Arab Emirates" = 3).
_MAX_PLACE_WORDS = 4


def normalize_place(text: str) -> str:
    """Clé de comparaison : sans accent, sans tiret bas, en minuscules.

    NCBI écrit « Cote d'Ivoire » là où le référentiel dit « Côte_d'Ivoire » : sans
    cette normalisation, le pays n'était pas reconnu et la séquence disparaissait
    de la carte.
    """
    stripped = unicodedata.normalize("NFKD", str(text or ""))
    stripped = "".join(c for c in stripped if not unicodedata.combining(c))
    return " ".join(stripped.replace("_", " ").lower().split())


def compact_place(text: str) -> str:
    """Même clé, sans les espaces : le référentiel chinois écrit « NeiMongol »
    et « HongKong » en un seul mot, là où NCBI les écrit en deux."""
    return normalize_place(text).replace(" ", "")


def _register(mapping: dict, name: str, canonical: str) -> None:
    mapping[normalize_place(name)] = canonical
    mapping.setdefault(compact_place(name), canonical)


# Noms employés par NCBI qui n'existent pas tels quels dans les référentiels.
_REGION_ALIASES = {
    "inner mongolia": "NeiMongol",
    "tibet": "Xizang",
    "xinjiang": "XinjiangUygur",
    "ningxia": "NingxiaHui",
}


def load_migration_data():
    df_hosts = pd.read_csv(
        os.path.join(HOSTS_FOLDER, "host_normalize.csv"), encoding="utf-8"
    )
    host_normalize = dict(
        zip(df_hosts["raw_host"].str.lower(), df_hosts["normalized_host"])
    )

    known_regions = {}
    df_us = pd.read_csv(
        os.path.join(LOCATION_FOLDER, "US_capitals.csv"), encoding="utf-8"
    )
    for name in df_us["state"]:
        _register(known_regions, name, name)

    df_cn = pd.read_csv(
        os.path.join(LOCATION_FOLDER, "china_provinces.csv"), encoding="utf-8"
    )
    for name in df_cn["province"]:
        _register(known_regions, name, name)

    df_ru = pd.read_csv(
        os.path.join(LOCATION_FOLDER, "russia_regions.csv"), encoding="utf-8"
    )
    for name in df_ru["region_ru"]:
        _register(known_regions, name, name.replace("_", " "))

    for alias, canonical in _REGION_ALIASES.items():
        known_regions.setdefault(alias, canonical)
        known_regions.setdefault(compact_place(alias), canonical)

    df_world = pd.read_csv(
        os.path.join(LOCATION_FOLDER, "countries.csv"), encoding="utf-8"
    )
    known_countries = {}
    for name in df_world["country"]:
        _register(known_countries, name, name.replace("_", " "))
    # overrides manuels
    for alias, canonical in (
        ("usa", "United States"),
        ("us", "United States"),
        ("korea", "South Korea"),
        ("viet nam", "Vietnam"),
        ("czech republic", "Czechia"),
    ):
        known_countries[alias] = canonical

    return host_normalize, known_regions, known_countries


def extract_year(date_str):
    return date_str.strip().split("-")[0]


# Les noms de lieux en plusieurs mots (New York, Inner Mongolia, Primorsky Krai)
# n'étaient jamais reconnus : la recherche se faisait mot à mot. On essaie
# maintenant les groupes de mots les plus longs d'abord, pour que « New York »
# l'emporte sur « New ». 10 États américains sur 50 étaient concernés.
def find_region(geo_location, known_regions):
    tokens = str(geo_location or "").replace(":", " ").replace(",", " ").split()
    for size in range(min(_MAX_PLACE_WORDS, len(tokens)), 0, -1):
        for start in range(len(tokens) - size + 1):
            fragment = " ".join(tokens[start : start + size])
            for key in (normalize_place(fragment), compact_place(fragment)):
                if key in known_regions:
                    return known_regions[key].replace(" ", "_")
    return "?"


def convert_header(header, host_normalize, known_regions, known_countries):
    parts = [p.strip() for p in header.split("|")]
    if len(parts) < 7:
        return None

    virus = parts[0].replace(" ", "_")
    accession = parts[1].split(".")[0]
    genotype = parts[2].replace(" ", "_")
    host_raw = parts[3].lower()
    host = host_normalize.get(host_raw, parts[3]).replace(" ", "_")
    country_raw = normalize_place(parts[4])
    country = known_countries.get(country_raw, parts[4]).replace(" ", "_")
    region = find_region(parts[5], known_regions)
    year = extract_year(parts[6])

    return f"{virus}|{accession}|{genotype}|{host}|{country}|{region}|{year}"


# Un en-tête déjà au format maison : 7 champs, aucun espace, et une année sur
# 4 chiffres. Le re-migrer retouchait discrètement certains champs (la casse de
# l'hôte, par exemple) au lieu de le laisser tel quel.
def is_migrated_header(header: str) -> bool:
    parts = header.split("|")
    if len(parts) != 7 or any(" " in part for part in parts):
        return False
    year = parts[6].strip()
    return len(year) == 4 and year.isdigit()


# migre un texte FASTA brut NCBI vers le format toolbox :
# conversion des headers, suppression des séquences sans génotype,
# dédup par contenu de séquence identique (accession différente, séquence identique)
def migrate_fasta_text(raw_text: str):
    host_normalize, known_regions, known_countries = load_migration_data()
    parsed = FASTAParser.parse_text(raw_text)

    stats = {
        "input": len(parsed),
        "converted": 0,
        "already_migrated": 0,
        "no_genotype": 0,
        "duplicates": 0,
        "malformed": 0,
    }
    seen_sequences = set()
    lines = []

    for header, sequence in parsed.items():
        if is_migrated_header(header):
            # Fichier déjà converti (ré-import d'une entrée existante) :
            # on le garde intact, on se contente de le compter.
            new_header = header
            stats["already_migrated"] += 1
        else:
            new_header = convert_header(
                header, host_normalize, known_regions, known_countries
            )
        if new_header is None:
            stats["malformed"] += 1
            continue

        genotype = new_header.split("|")[2]
        if not genotype:
            stats["no_genotype"] += 1
            continue

        if sequence in seen_sequences:
            stats["duplicates"] += 1
            continue
        seen_sequences.add(sequence)

        lines.append(f">{new_header}\n{sequence}\n")
        stats["converted"] += 1

    return "".join(lines), stats
