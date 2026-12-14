"""Point d'entrée de l'application empaquetée (Windows).

Démarre Streamlit dans son propre processus, puis affiche l'interface dans une
fenêtre WebView au lieu d'un onglet de navigateur.

⚠ Ce fichier est reconstitué à partir du binaire publié en v2.2.3, car il
n'était pas suivi par git (voir BUILD.md). Compare-le avec ta copie locale
avant de reconstruire : les différences voulues doivent être reportées ici, et
c'est désormais cette version-ci qui fait foi.

Deux changements par rapport au binaire v2.2.3 :
  * le port n'est plus figé à 8501 — s'il est déjà pris (autre instance, autre
    application Streamlit), l'application démarrait dans le vide ;
  * freeze_support() est explicitement la première instruction exécutée : le
    calcul des similarités tourne sur plusieurs processus depuis la v2.3.0, et
    sans cet appel chaque processus de travail relancerait l'application entière.
"""

import multiprocessing
import os
import socket
import sys
import time
import urllib.request

HOST = "127.0.0.1"
WINDOW_TITLE = "Soupirr's Genotyper"


def get_base_path() -> str:
    if getattr(sys, "frozen", False):
        return sys._MEIPASS
    return os.path.dirname(os.path.abspath(__file__))


def free_port() -> int:
    """Port libre choisi par le système, plutôt qu'un 8501 figé."""
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as sock:
        sock.bind((HOST, 0))
        return sock.getsockname()[1]


def unblock_dlls(base_path: str) -> None:
    """Retire la marque « fichier téléchargé » (Zone.Identifier) des DLL
    embarquées : sans ça Windows refuse de charger les assemblys .NET."""
    if not getattr(sys, "frozen", False) or os.name != "nt":
        return
    import ctypes

    for root, _dirs, files in os.walk(base_path):
        for name in files:
            if name.endswith(".dll"):
                ctypes.windll.kernel32.DeleteFileW(
                    os.path.join(root, name) + ":Zone.Identifier"
                )


def streamlit_process(app_path: str, port: int) -> None:
    """Exécute Streamlit : il lui faut son propre processus pour disposer d'un
    vrai thread principal."""
    os.chdir(os.path.dirname(app_path))
    sys.argv = [
        "streamlit",
        "run",
        app_path,
        "--server.headless=true",
        "--global.developmentMode=false",
        f"--server.port={port}",
        f"--server.address={HOST}",
    ]
    from streamlit.web import cli

    cli.main()


def wait_for_streamlit(url: str, timeout: float = 60.0) -> bool:
    deadline = time.time() + timeout
    while time.time() < deadline:
        try:
            urllib.request.urlopen(url, timeout=1)
            return True
        except Exception:
            time.sleep(0.5)
    return False


def set_icon(base_path: str) -> None:
    if os.name != "nt":
        return
    import ctypes

    icon_path = os.path.join(base_path, "misc", "icon.png")
    if not os.path.exists(icon_path):
        return
    handle = ctypes.windll.user32.FindWindowW(None, WINDOW_TITLE)
    if not handle:
        return
    image = ctypes.windll.user32.LoadImageW(None, icon_path, 1, 0, 0, 16)
    if image:
        ctypes.windll.user32.SendMessageW(handle, 128, 1, image)


def main() -> None:
    base_path = get_base_path()
    os.chdir(base_path)
    unblock_dlls(base_path)

    app_path = os.path.join(base_path, "app.py")
    port = free_port()
    url = f"http://{HOST}:{port}"

    server = multiprocessing.Process(
        target=streamlit_process, args=(app_path, port), daemon=True
    )
    server.start()

    try:
        if not wait_for_streamlit(url):
            raise RuntimeError(f"Streamlit did not start on {url}")

        import webview

        webview.create_window(WINDOW_TITLE, url, width=1400, height=900)
        webview.start(set_icon, (base_path,), gui="edgechromium")
    finally:
        server.terminate()
        server.join(timeout=5)

    # Streamlit laisse des threads derrière lui : on coupe court.
    os._exit(0)


if __name__ == "__main__":
    # DOIT rester la première instruction exécutée : voir BUILD.md.
    multiprocessing.freeze_support()
    main()
