"""Headless tests for prothub.settings (the stdlib JSON config store) and its
hook into prothub.core.toolfind. Qt-free.

Run: .venv/bin/python tests/test_settings.py
"""
import os
import tempfile
import warnings
warnings.simplefilter("ignore")

# Redirect the whole store into a temp dir before importing anything that
# resolves it, so nothing touches the developer's real ~/.config/prothub/.
os.environ["XDG_CONFIG_HOME"] = tempfile.mkdtemp()

from pathlib import Path

from prothub import settings
from prothub.core import toolfind


def main():
    p = settings.settings_path()
    assert str(p).startswith(os.environ["XDG_CONFIG_HOME"]), p
    assert not p.exists(), "should start empty"

    # -- round-trip + deep merge + delete --------------------------------------
    assert settings.get("tools.vmd", "x") == "x"
    settings.set_many({"tools": {"vmd": "/opt/vmd/bin/vmd"}, "scratch_dir": "/scratch"})
    assert settings.get("tools.vmd") == "/opt/vmd/bin/vmd"
    assert settings.scratch_dir() == "/scratch"
    assert p.exists()
    settings.set_many({"tools": {"obabel": "/usr/bin/obabel"}})
    assert settings.get("tools.vmd") == "/opt/vmd/bin/vmd", "merge must not drop siblings"
    assert settings.get("tools.obabel") == "/usr/bin/obabel"
    settings.set_many({"tools": {"vmd": None}})
    assert settings.get("tools.vmd", "gone") == "gone", "None deletes the key"
    print("round-trip / deep-merge / delete OK")

    # -- corrupt file -> {} ---------------------------------------------------
    p.write_text("{ not json")
    assert settings.get("tools.obabel", "def") == "def", "corrupt store must read as empty"
    p.unlink()
    print("corrupt-store tolerance OK")

    # -- find_binary honours an explicit, existing path; ignores a bogus one --
    real = Path(tempfile.mkdtemp()) / "vmd"
    real.write_text("#!/bin/sh\n")
    real.chmod(0o755)
    settings.set_many({"tools": {"vmd": str(real)}})
    assert toolfind.find_binary("vmd") == str(real), "configured existing path must win"
    settings.set_many({"tools": {"vmd": "/no/such/vmd/anywhere"}})
    got = toolfind.find_binary("vmd")
    assert got != "/no/such/vmd/anywhere", "a non-existent configured path must be ignored"
    settings.set_many({"tools": {"vmd": None}})
    print("find_binary explicit-path hook OK")

    # -- tool_prefixes feeds find_binary ------------------------------------
    # a made-up name so PATH / this env / /usr/local/bin never shadow the prefix
    toolname = "prothub_settings_test_faketool"
    prefdir = Path(tempfile.mkdtemp())
    (prefdir / "bin").mkdir()
    fake = prefdir / "bin" / toolname
    fake.write_text("#!/bin/sh\n")
    fake.chmod(0o755)
    settings.set_many({"tools": {"amberhome": str(prefdir)}})
    assert str(prefdir) in settings.tool_prefixes()
    assert toolfind.find_binary(toolname) == str(fake)
    settings.set_many({"tools": {"amberhome": None}})
    assert toolfind.find_binary(toolname) is None
    print("tool_prefixes -> find_binary OK")

    # -- apply_process_defaults ------------------------------------------------
    import tempfile as _t
    orig = _t.tempdir
    try:
        good = _t.mkdtemp()
        settings.set_many({"scratch_dir": good})
        settings.apply_process_defaults()
        assert _t.tempdir == good
        _t.tempdir = orig
        settings.set_many({"scratch_dir": "/no/such/scratch"})
        settings.apply_process_defaults()
        assert _t.tempdir == orig, "a bogus scratch dir must be left alone"
    finally:
        _t.tempdir = orig
        settings.set_many({"scratch_dir": None})
    print("apply_process_defaults OK")

    # -- downloads_dir / downloads_subdir --------------------------------------
    default = Path("/some/built-in/default")
    assert settings.downloads_dir() == ""
    assert settings.downloads_subdir("rcsb_cache", default) == default, \
        "unset downloads_dir must leave the caller's own default alone"
    settings.set_many({"downloads_dir": "/data/prothub_downloads"})
    assert settings.downloads_dir() == "/data/prothub_downloads"
    assert (settings.downloads_subdir("rcsb_cache", default)
            == Path("/data/prothub_downloads/rcsb_cache"))
    assert (settings.downloads_subdir("toppar/charmm36", default)
            == Path("/data/prothub_downloads/toppar/charmm36"))
    settings.set_many({"downloads_dir": None})
    assert settings.downloads_subdir("rcsb_cache", default) == default
    print("downloads_dir / downloads_subdir OK")

    print("\nSETTINGS OK")


if __name__ == "__main__":
    main()
