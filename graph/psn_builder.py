from pymol import cmd
import numpy as np
import pandas as pd
from collections import defaultdict
from scipy.spatial import cKDTree
from .psn_graph import is_standard_residue


def build_atom_selection(object_name, include_ligands=True):
    """Build the PyMOL selection used for PSN contact detection.

    Ligand-inclusive mode keeps the protein plus non-polymer organic groups.
    PyMOL's ``solvent`` selector removes crystallographic waters, while
    ``organic`` excludes elemental ions.  Hydrogen removal is handled
    independently by ``heavy_only`` during coordinate collection.
    """
    if include_ligands:
        return (
            f"({object_name}) and "
            "(polymer.protein or ((not polymer) and organic and not solvent))"
        )
    return f"({object_name}) and polymer.protein"


def get_residue_atom_coords(
    object_name,
    chains=None,
    heavy_only=True,
    state=1,
    include_ligands=True,
):
    atoms = []
    chain_filter = set(chains) if chains else None

    space = {
        "atoms": atoms,
        "chain_filter": chain_filter,
        "heavy_only": heavy_only,
    }

    atom_selection = build_atom_selection(
        object_name,
        include_ligands=include_ligands,
    )

    cmd.iterate_state(
        state,
        atom_selection,
        "if (not chain_filter or chain in chain_filter) and resi and resn and name:\n"
        "    if (not heavy_only) or elem != 'H':\n"
        "        try:\n"
        "            rid = (chain, int(resi), resn)\n"
        "            atoms.append((rid, (x, y, z)))\n"
        "        except:\n"
        "            pass",
        space=space,
    )

    if not atoms:
        return [], np.empty((0, 3), dtype=float)

    res_ids = [rid for rid, coord in atoms]
    coords = np.asarray([coord for rid, coord in atoms], dtype=float)
    return res_ids, coords


def build_psn_from_object(
    object_name,
    cutoff=4.5,
    chains=None,
    heavy_only=True,
    state=1,
    include_ligands=True,
):
    res_ids, coords = get_residue_atom_coords(
        object_name=object_name,
        chains=chains,
        heavy_only=heavy_only,
        state=state,
        include_ligands=include_ligands,
    )

    if len(coords) == 0:
        empty_w = pd.DataFrame(columns=["Residue1", "Residue2", "Weight", "Contacts", "AvgDist"])
        empty_u = pd.DataFrame(columns=["Residue1", "Residue2"])
        return empty_w, empty_u

    tree = cKDTree(coords)
    pairs = tree.query_pairs(r=cutoff)

    edge_dict = defaultdict(list)

    for i, j in pairs:
        a = res_ids[i]
        b = res_ids[j]
        if a == b:
            continue
        u, v = (a, b) if a < b else (b, a)
        d = float(np.linalg.norm(coords[i] - coords[j]))
        edge_dict[(u, v)].append(d)

    weighted_rows = []
    unweighted_rows = []

    for (u, v), ds in edge_dict.items():
        contacts = len(ds)
        avg_dist = float(np.mean(ds))
        weight = contacts
        weighted_rows.append((u, v, weight, contacts, avg_dist))
        unweighted_rows.append((u, v))

    wdf = pd.DataFrame(
        weighted_rows,
        columns=["Residue1", "Residue2", "Weight", "Contacts", "AvgDist"]
    )
    udf = pd.DataFrame(
        unweighted_rows,
        columns=["Residue1", "Residue2"]
    )

    return wdf, udf


def get_display_coord(object_name, residue):
    chain, resi, resn = residue

    ca_model = cmd.get_model(
        f"{object_name} and chain {chain} and resi {resi} and name CA"
    )

    if ca_model.atom:
        return ca_model.atom[0].coord

    model = cmd.get_model(
        f"{object_name} and chain {chain} and resi {resi} and resn {resn} and not elem H"
    )

    if not model.atom:
        return None

    coords = np.asarray([atom.coord for atom in model.atom], dtype=float)
    return coords.mean(axis=0).tolist()


def draw_psn_graph(
    object_name,
    udf,
    wdf=None,
    weighted=False,
    graph_object="PSN_GRAPH",
    node_scale=0.25,
    edge_radius=0.08,
    node_color="yellow",
    edge_color="red",
    ligand_node_color="cyan",
    zoom_buffer=10,
):
    cmd.delete(graph_object)

    edge_df = wdf if weighted and wdf is not None else udf

    residues = sorted(set(edge_df["Residue1"]).union(set(edge_df["Residue2"])))
    cmd.create(graph_object, "none")

    node_map = {}

    for i, rid in enumerate(residues):
        coord = get_display_coord(object_name, rid)
        if coord is None:
            continue

        chain, resi, resn = rid
        atom_name = f"N{i}"

        cmd.pseudoatom(
            graph_object,
            name=atom_name,
            pos=list(coord),
            chain=str(chain),
            resi=str(resi),
            resn=str(resn),
            segi="PROT" if is_standard_residue(rid) else "LIG",
        )
        node_map[rid] = atom_name

    max_weight = 1.0
    if weighted and wdf is not None and "Weight" in wdf.columns:
        max_weight = max(float(wdf["Weight"].max()), 1.0)

    for _, row in edge_df.iterrows():
        r1 = row["Residue1"]
        r2 = row["Residue2"]

        if r1 not in node_map or r2 not in node_map:
            continue

        sel1 = f"{graph_object} and name {node_map[r1]}"
        sel2 = f"{graph_object} and name {node_map[r2]}"

        cmd.bond(sel1, sel2)

        if weighted and "Weight" in row:
            weight = float(row["Weight"])
            radius = edge_radius + 0.20 * (weight / max_weight)
        else:
            radius = edge_radius

        cmd.set_bond("stick_radius", radius, sel1, sel2)
        cmd.set_bond("stick_color", edge_color, sel1, sel2)

    cmd.show("spheres", graph_object)
    cmd.show("sticks", graph_object)
    cmd.hide("labels", graph_object)

    cmd.set("sphere_scale", node_scale, graph_object)
    cmd.color(node_color, graph_object)
    cmd.color(ligand_node_color, f"{graph_object} and segi LIG")

    cmd.hide("everything", f"{object_name} and not chain A")
    cmd.show("cartoon", f"{object_name} and chain A")

    cmd.zoom(graph_object, zoom_buffer)
    cmd.rebuild()
    cmd.refresh()

    print(f"[PDB2Graph] Rendered graph: {graph_object}")


