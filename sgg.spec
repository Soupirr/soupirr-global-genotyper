# -*- mode: python ; coding: utf-8 -*-
"""Recette PyInstaller de l'archive Windows (voir BUILD.md).

Reconstituée à partir du binaire v2.2.3 : le .spec n'était pas suivi par git.
Compare-la avec ta copie locale avant de reconstruire.

Point important : data/tmp est explicitement exclu. Les archives jusqu'à la
v2.2.3 l'embarquaient, avec les chemins absolus de la machine de build et les
séquences de la dernière analyse qui y avait tourné.
"""

from PyInstaller.utils.hooks import collect_all

block_cipher = None

streamlit_datas, streamlit_binaries, streamlit_hidden = collect_all("streamlit")


def _data(source, destination):
    return (source, destination)


datas = [
    _data("app.py", "."),
    _data("genotyper", "genotyper"),
    _data("data/sequences", "data/sequences"),
    _data("data/locations", "data/locations"),
    _data("data/hosts", "data/hosts"),
    _data("misc", "misc"),
    _data("tools", "tools"),
    _data("third_party", "third_party"),
    _data(".streamlit/config.toml", ".streamlit"),
    _data("LICENSE", "."),
    _data("README.md", "."),
    *streamlit_datas,
]

a = Analysis(
    ["launcher.py"],
    pathex=[],
    binaries=streamlit_binaries,
    datas=datas,
    hiddenimports=[
        "streamlit",
        "streamlit.web.cli",
        "streamlit.runtime.scriptrunner.magic_funcs",
        "webview",
        "pydeck",
        "plotly",
        "kaleido",
        "Bio",
        "genotyper",
        *streamlit_hidden,
    ],
    hookspath=[],
    runtime_hooks=[],
    # data/tmp ne doit jamais partir dans l'archive.
    excludes=["data.tmp", "tkinter", "pytest"],
    cipher=block_cipher,
    noarchive=False,
)

pyz = PYZ(a.pure, a.zipped_data, cipher=block_cipher)

exe = EXE(
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name="Soupirr's Genotyper",
    debug=False,
    strip=False,
    upx=False,
    console=False,
    icon="misc/icon.ico" if __import__("os").path.exists("misc/icon.ico") else None,
)

coll = COLLECT(
    exe,
    a.binaries,
    a.datas,
    strip=False,
    upx=False,
    name="Soupirr's Genotyper",
)
