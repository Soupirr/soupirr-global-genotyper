"""Noms de fichiers des exports.

Les exports passaient par un bouton « Save … » qui écrivait dans un dossier
`exports/` à côté de l'application, en construisant le nom du fichier
directement à partir de l'en-tête FASTA. Deux problèmes :

1. ces en-têtes contiennent `|`, `?` et parfois `/`, interdits dans un nom de
   fichier Windows (`/` l'est partout) : l'export plantait sur les jeux de
   référence livrés avec l'application ;
2. écrire sur le disque du serveur ne rend rien à l'utilisateur dès que
   l'application n'est plus lancée sur sa propre machine.

L'application utilise maintenant `st.download_button`, et ce module ne garde
que la fabrication d'un nom de fichier propre.
"""

import re
import time

# Caractères refusés par Windows dans un nom de fichier, plus les séparateurs
# et les caractères de contrôle.
_FORBIDDEN_RE = re.compile(r'[<>:"/\\|?*\x00-\x1f]')

# Noms réservés par Windows, quelle que soit l'extension.
_RESERVED = {
    "CON",
    "PRN",
    "AUX",
    "NUL",
    *(f"COM{i}" for i in range(1, 10)),
    *(f"LPT{i}" for i in range(1, 10)),
}


def safe_name(text: str, max_length: int = 60, fallback: str = "export") -> str:
    """Transforme un texte quelconque (en-tête FASTA, nom d'entrée) en fragment
    de nom de fichier utilisable sur Windows comme sur Linux."""
    cleaned = _FORBIDDEN_RE.sub("-", str(text or ""))
    cleaned = cleaned.replace(" ", "_").strip("._- ")
    cleaned = re.sub(r"[-_]{2,}", "_", cleaned)[:max_length].strip("._- ")
    if not cleaned or cleaned.upper().split(".")[0] in _RESERVED:
        return fallback
    return cleaned


def timestamped(stem: str, extension: str, max_length: int = 60) -> str:
    """Nom de fichier horodaté et assaini. `extension` avec ou sans point."""
    ext = extension if extension.startswith(".") else f".{extension}"
    return f"{safe_name(stem, max_length)}_{time.strftime('%Y%m%d_%H%M%S')}{ext}"
