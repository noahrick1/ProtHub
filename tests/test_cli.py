"""Command-line flags that must answer without starting the GUI.
Run: .venv/bin/python tests/test_cli.py
"""
import os, subprocess, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def run(*flags):
    env = {**os.environ, "QT_QPA_PLATFORM": "offscreen", "PYTHONPATH": str(ROOT)}
    return subprocess.run([sys.executable, "-m", "prothub.app", *flags], capture_output=True,
                          text=True, timeout=120, env=env, cwd=ROOT)


def main():
    for flag in ("--version", "-V"):
        out = run(flag)
        assert out.returncode == 0, (flag, out.stderr[-300:])
        first = out.stdout.strip().splitlines()[0]
        assert first.startswith("ProtHub ") and len(first.split()) == 2, first
    print("--version PRINTS THE VERSION AND EXITS OK")
    print("\nCLI OK")


main()
