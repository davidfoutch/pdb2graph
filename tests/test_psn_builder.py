import importlib.util
import sys
import types
from pathlib import Path


def _load_psn_builder_without_pymol():
    pymol = types.ModuleType("pymol")
    pymol.cmd = object()
    sys.modules.setdefault("pymol", pymol)

    module_path = Path(__file__).parents[1] / "graph" / "psn_builder.py"
    spec = importlib.util.spec_from_file_location(
        "graph.psn_builder",
        module_path,
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_ligand_selection_excludes_solvent_and_nonorganic_ions():
    psn_builder = _load_psn_builder_without_pymol()

    selection = psn_builder.build_atom_selection("1yok", include_ligands=True)

    assert "polymer.protein" in selection
    assert "organic" in selection
    assert "not solvent" in selection
    assert "not polymer" in selection


def test_protein_only_selection_excludes_all_hetero_groups():
    psn_builder = _load_psn_builder_without_pymol()

    selection = psn_builder.build_atom_selection("1yok", include_ligands=False)

    assert selection == "(1yok) and polymer.protein"
