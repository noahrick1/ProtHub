"""Headless tests for prothub.core.tunables (the algorithm-parameter registry).
Qt-free.

Run: .venv/bin/python tests/test_tunables.py
"""
import importlib
import os
import tempfile
import warnings
warnings.simplefilter("ignore")

os.environ["XDG_CONFIG_HOME"] = tempfile.mkdtemp()

from prothub import settings
from prothub.core import tunables as T


def main():
    # -- every entry is coherent -------------------------------------------
    for t in T.REGISTRY:
        assert t.key and t.label and t.group, t
        assert t.kind in ("float", "int", "choice", "color"), t
        assert T.value(t.key) == t.default, ("clean default", t.key, T.value(t.key), t.default)
        assert T.default(t.key) == t.default
        if t.kind in ("float", "int") and t.minimum is not None and t.maximum is not None:
            assert t.minimum <= t.default <= t.maximum, ("range", t.key)
        if t.kind == "choice":
            assert t.default in t.choices, ("choice", t.key)
    assert len({t.key for t in T.REGISTRY}) == len(T.REGISTRY), "duplicate key"
    assert T.groups() and all(T.in_group(g) for g in T.groups())
    print(f"{len(T.REGISTRY)} tunables, {len(T.groups())} groups, all coherent OK")

    # -- an override flows through value() ---------------------------------
    settings.set_many({"clash": {"tolerance": 1.25}})
    assert T.value("clash.tolerance") == 1.25
    settings.set_many({"clash": {"tolerance": None}})
    assert T.value("clash.tolerance") == 0.6
    # bad type in the store → fall back to the default
    settings.set_many({"burial": {"neighbours": "not a number"}})
    assert T.value("burial.neighbours") == 12
    settings.set_many({"burial": {"neighbours": None}})
    print("settings override / coercion OK")

    # -- behavioural: bonds.py actually consults the registry --------------
    import numpy as np
    import MDAnalysis as mda
    u = mda.Universe.empty(2, n_residues=1, atom_resindex=[0, 0], trajectory=True)
    u.add_TopologyAttr("names", ["C", "C"])
    u.add_TopologyAttr("elements", ["C", "C"])
    u.atoms.positions = np.array([[0.0, 0, 0], [1.7, 0, 0]])  # ~borderline C–C
    from prothub.core import bonds
    importlib.reload(bonds)
    base = len(bonds.perceive_bonds(u))
    settings.set_many({"bonds": {"fudge": 0.30}})
    importlib.reload(bonds)
    tight = len(bonds.perceive_bonds(u))
    settings.set_many({"bonds": {"fudge": None}})
    importlib.reload(bonds)
    assert tight <= base, ("a smaller bond factor should perceive no more bonds", base, tight)
    assert base == 1 and tight == 0, (base, tight)
    print("bonds.py reads bonds.fudge OK")

    print("\nTUNABLES OK")


if __name__ == "__main__":
    main()
