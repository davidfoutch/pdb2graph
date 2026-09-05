import pandas as pd

from graph.psn_graph import filter_edge_table, ligand_residues


def test_protein_only_edges_exclude_non_amino_acid_endpoints():
    ala = ("A", 1, "ALA")
    gly = ("A", 2, "GLY")
    ligand = ("A", 501, "LIG")
    water = ("A", 601, "HOH")
    edges = pd.DataFrame(
        [
            (ala, gly),
            (gly, ligand),
            (ala, water),
        ],
        columns=["Residue1", "Residue2"],
    )

    filtered = filter_edge_table(edges, protein_only=True)

    assert list(filtered.itertuples(index=False, name=None)) == [(ala, gly)]


def test_ligand_inclusive_edges_preserve_raw_heavy_atom_contacts():
    ala = ("A", 1, "ALA")
    ligand = ("A", 501, "LIG")
    edges = pd.DataFrame(
        [(ala, ligand)],
        columns=["Residue1", "Residue2"],
    )

    filtered = filter_edge_table(edges, protein_only=False)

    assert filtered.equals(edges)
    assert filtered is not edges
    assert ligand_residues(filtered) == [ligand]
