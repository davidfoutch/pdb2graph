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