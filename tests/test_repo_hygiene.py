"""Publication guard: nothing we are not allowed to redistribute is tracked by git.
Skips when not inside a git checkout (e.g. an sdist). Run: .venv/bin/python tests/test_repo_hygiene.py
"""
import re, subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

# NAMD/VMD distribution files (UIUC license) and licensed archives.
FORBIDDEN = [
    r"(^|/)libpsfgen\.so$",
    r"(^|/)namdcph(\.tcl|/)",
    r"(^|/)fep\.tcl$",
    r"(^|/)containers/[^/]+/dist/",
    r"\.(tar\.gz|tgz|tar\.bz2)$",
]


def main():
    try:
        files = subprocess.run(["git", "ls-files"], cwd=ROOT, capture_output=True, text=True,
                               check=True).stdout.splitlines()
    except (OSError, subprocess.CalledProcessError):
        print("SKIP: not a git checkout -- repo hygiene unchecked")
        return
    bad = [f for f in files for pat in FORBIDDEN if re.search(pat, f)]
    assert not bad, f"licensed/non-redistributable files are tracked: {bad}"
    assert (ROOT / "prothub/resources/namd_engine/LICENSE").exists(), "NAMD_AutoConf MIT notice missing"
    print("REPO HYGIENE OK (%d tracked files checked)" % len(files))


main()
