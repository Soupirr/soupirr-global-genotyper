# Building the Windows release

The published archive is built with PyInstaller on Windows. Until v2.2.3 the
build files lived only on the build machine (`launcher.py` and the `.spec` were
in `.gitignore`), so nobody — including a jury — could rebuild the application
from this repository. They are tracked from v2.3.0 on.

## What goes in the archive

```
Soupirr's Genotyper/
├── Soupirr's Genotyper.exe      <- launcher (PyInstaller, onedir)
└── _internal/
    ├── app.py, genotyper/       <- application code
    ├── data/                    <- reference datasets, locations, hosts
    ├── misc/                    <- icon, sound, theme files
    ├── tools/                   <- MAFFT, FastTree, IQ-TREE (see third_party/)
    ├── third_party/             <- licences of the bundled tools (mandatory)
    ├── LICENSE, README.md
    └── .streamlit/config.toml   <- active theme
```

## Checklist before publishing

1. **No work files.** `data/tmp/` must not be in the archive. Up to v2.2.3 it
   was shipped, and it contained the absolute paths of the build machine plus
   the sequences of the last analysis run on it. The application no longer
   writes there at all (it uses the system temporary folder), so just make sure
   the folder is not picked up by the spec.
2. **Licences.** `third_party/` and `LICENSE` must be in the archive — see
   `third_party/README.md`.
3. **No duplicate binaries.** `iqtree2-click.exe` is the same binary as
   `iqtree2.exe`; shipping one of them saves 12 MB.
4. **Version.** `genotyper/__init__.py` and `pyproject.toml` must carry the
   version of the tag. It is displayed in the sidebar.
5. **Tests.** `pytest -q` and `ruff check .` must pass (the CI runs both).

## Multiprocessing

Since v2.3.0 the similarity computation runs in several processes
(`genotyper/analyzer.py`, `score_all`). In a frozen application this **requires**
`multiprocessing.freeze_support()` to be the first statement executed in the
launcher — otherwise each worker process restarts the whole application.
`launcher.py` does it; do not move that line.

If anything goes wrong on a given machine, `SGG_WORKERS=1` in the environment
disables parallelism and falls back to the sequential computation.

## Build command

```bat
py -3.11 -m venv .venv
.venv\Scripts\activate
pip install -r requirements.txt pyinstaller
pyinstaller sgg.spec --noconfirm
```

The result is in `dist/Soupirr's Genotyper/`. Zip that folder and attach it to
the GitHub release, naming it after the tag (`vX.Y.Z-SGG-win.zip`).

## Linux and macOS

No binary is published for them. On Linux the application runs from source
(see `README.md`), with MAFFT, FastTree and IQ-TREE installed through the
system package manager or conda. macOS is untested.
