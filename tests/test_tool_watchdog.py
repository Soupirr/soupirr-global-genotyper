"""Garde-fou des outils externes : couper un outil muet, jamais un outil lent."""

import os
import sys
import time

import pytest

from genotyper import analyzer as A

PY = sys.executable


def test_silent_tool_is_stopped():
    """Le cas d'IQ-TREE 3.1.4 : l'outil tourne mais n'écrit plus rien."""
    started = time.monotonic()
    with pytest.raises(A.ExternalToolError) as err:
        A._run_tool(
            "FAKE",
            [PY, "-c", "print('Seed: 1', flush=True); import time; time.sleep(60)"],
            stall_seconds=1.5,
        )
    assert time.monotonic() - started < 15
    message = str(err.value)
    assert "stopped responding" in message
    assert "Seed: 1" in message  # dernier message de l'outil, utile au diagnostic


def test_long_run_that_reports_progress_is_not_stopped():
    """Pas de durée maximale : 4 s de calcul avec un délai de 1 s passent, tant
    que l'outil donne des nouvelles."""
    code = (
        "import sys, time\n"
        "for i in range(20):\n"
        "    print(f'step {i}', file=sys.stderr, flush=True); time.sleep(0.2)\n"
        "print('(a,b,c);')"
    )
    result = A._run_tool("FAKE", [PY, "-c", code], stall_seconds=1)
    assert result.stdout.strip() == "(a,b,c);"


def test_writing_files_counts_as_progress(tmp_path):
    """IQ-TREE peut se taire longtemps mais met à jour son journal et ses points
    de reprise dans le dossier de travail."""
    code = (
        "import sys, time\n"
        "for i in range(15):\n"
        "    open(sys.argv[1], 'a').write('x'); time.sleep(0.25)\n"
    )
    log = tmp_path / "run.log"
    A._run_tool(
        "FAKE", [PY, "-c", code, str(log)], watch_dir=str(tmp_path), stall_seconds=1
    )
    assert log.read_text() == "x" * 15


def test_zero_disables_the_limit(monkeypatch):
    monkeypatch.setenv("SGG_TOOL_STALL_MINUTES", "0")
    assert A.stall_limit_seconds() is None
    monkeypatch.setenv("SGG_TOOL_STALL_MINUTES", "2.5")
    assert A.stall_limit_seconds() == 150
    monkeypatch.setenv("SGG_TOOL_STALL_MINUTES", "n'importe quoi")
    assert A.stall_limit_seconds() == A.DEFAULT_STALL_MINUTES * 60


@pytest.mark.skipif(sys.platform == "win32", reason="vérifie les PID POSIX")
def test_child_processes_are_stopped_too(tmp_path):
    """MAFFT est un script qui lance d'autres programmes : ils doivent mourir aussi."""
    pid_file = tmp_path / "child.pid"
    code = (
        "import subprocess, sys, time\n"
        "child = subprocess.Popen([sys.executable, '-c', 'import time; time.sleep(60)'])\n"
        "open(sys.argv[1], 'w').write(str(child.pid))\n"
        "time.sleep(60)\n"
    )
    with pytest.raises(A.ExternalToolError):
        A._run_tool("FAKE", [PY, "-c", code, str(pid_file)], stall_seconds=1.5)
    child = int(pid_file.read_text())
    for _ in range(50):  # laisse au noyau le temps de récupérer le processus
        try:
            os.kill(child, 0)
        except ProcessLookupError:
            break
        # zombie possible tant que personne ne l'a récupéré : vérifier son état
        try:
            with open(f"/proc/{child}/stat") as f:
                if f.read().split(")")[-1].split()[0] == "Z":
                    break
        except OSError:
            break
        time.sleep(0.1)
    else:
        pytest.fail(f"child process {child} still running")
