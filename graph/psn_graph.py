import networkx as nx

STANDARD_AA = {
    "ALA", "ARG", "ASN", "ASP", "CYS",
    "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO",
    "SER", "THR", "TRP", "TYR", "VAL",
}

def is_standard_residue(residue):
    try:
        chain, resi, resn = residue
        return resn in STANDARD_AA
    except Exception:
        return False


def filter_edge_table(edge_df, protein_only=True):
    """Return the edges that belong to the requested PSN mode.

    Protein-only PSNs contain only contacts for which both residue endpoints
    are standard amino acids.  Returning a copy keeps the analytical graph and
    the PyMOL rendering on the same edge set without mutating the raw contact
    table used for ligand-inclusive analysis.
    """
    if not protein_only:
        return edge_df.copy().reset_index(drop=True)

    mask = (
        edge_df["Residue1"].map(is_standard_residue)
        & edge_df["Residue2"].map(is_standard_residue)
    )
    return edge_df.loc[mask].copy().reset_index(drop=True)


def ligand_residues(edge_df):
    """Return non-amino-acid nodes retained in a ligand-inclusive edge table."""
    residues = set(edge_df["Residue1"]).union(set(edge_df["Residue2"]))
    return sorted(residue for residue in residues if not is_standard_residue(residue))

def create_internal_graph(wdf, protein_only=True):
    G = nx.Graph()

    for _, row in wdf.iterrows():
        u = row["Residue1"]
        v = row["Residue2"]

        if protein_only:
            if not is_standard_residue(u) or not is_standard_residue(v):
                continue

        G.add_edge(
            u,
            v,
            weight=row["Weight"],
            contacts=row["Contacts"],
            avg_dist=row["AvgDist"],
        )

    return G
