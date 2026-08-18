import pandas as pd
from pymol import cmd
import networkx as nx


def _include_edge_weights(self):
    return (
        hasattr(self, "include_edge_weights_checkbox")
        and self.include_edge_weights_checkbox.isChecked()
    )


def _edge_key(u, v):
    return tuple(sorted((u, v)))


def _build_contact_weight_lookup(self, protein):
    weight_lookup = {}

    data = self.get_active_psn_data(protein)

    if data is None:
        return weight_lookup

    G = data.get("G")
    if G is not None:
        for u, v, attrs in G.edges(data=True):
            weight = (
                attrs.get("weight")
                or attrs.get("contact_count")
                or attrs.get("count")
                or attrs.get("contacts")
                or 1
            )
            weight_lookup[_edge_key(u, v)] = float(weight)

    # Fall back to wdf if available.
    wdf = data.get("wdf")
    if wdf is not None:
        possible_weight_cols = [
            "weight",
            "Weight",
            "contact_count",
            "ContactCount",
            "contacts",
            "Contacts",
            "count",
            "Count",
        ]

        weight_col = None
        for col in possible_weight_cols:
            if col in wdf.columns:
                weight_col = col
                break

        if weight_col is not None:
            for _, row in wdf.iterrows():
                try:
                    u = row["Residue1"]
                    v = row["Residue2"]
                    weight_lookup[_edge_key(u, v)] = float(row[weight_col])
                except Exception:
                    continue

    return weight_lookup


def _scaled_radius(value, max_value, base_radius=0.04, scale_radius=0.50):
    if max_value <= 0:
        return base_radius
    return base_radius + scale_radius * (float(value) / float(max_value))


def apply_weighted_edge_widths_to_object(
    self,
    protein,
    object_name,
    base_radius=0.04,
    scale_radius=0.20,
):
    """
    Apply contact-count-based widths to an already-created PSN object.
    This does not change graph construction or centrality calculation.
    """

    weight_lookup = _build_contact_weight_lookup(self, protein)

    if not weight_lookup:
        print(f"[PDB2Graph] No edge weights found for {protein}. Using default PSN width.")
        cmd.set_bond("stick_radius", 0.08, object_name, object_name)
        return

    max_weight = max(weight_lookup.values()) if weight_lookup else 1.0

    for edge, weight in weight_lookup.items():
        u, v = edge
        chain1, resi1, *_ = u
        chain2, resi2, *_ = v

        sel1 = (
            f"{object_name} and chain {chain1} "
            f"and resi {resi1} and name CA"
        )
        sel2 = (
            f"{object_name} and chain {chain2} "
            f"and resi {resi2} and name CA"
        )

        radius = _scaled_radius(
            weight,
            max_weight,
            base_radius=base_radius,
            scale_radius=scale_radius,
        )

        try:
            cmd.set_bond("stick_radius", radius, sel1, sel2)
        except Exception:
            continue


def create_weighted_edges(self, dropdown3):
    protein = dropdown3.currentText().strip()

    data = self.get_active_psn_data(protein)

    if data is None:
        print("[PDB2Graph] Graph has not been created for this protein.")
        return

    if "G" not in data:
        print("[PDB2Graph] Graph has not been created for this protein.")
        return

    G = data["G"]
    centralities = data.setdefault("centralities", {})

    if "edge_betweenness" not in centralities:
        edgebetw = nx.edge_betweenness_centrality(
            G,
            normalized=True,
            weight=None
        )
        centralities["edge_betweenness"] = edgebetw
        print(f"[PDB2Graph] Edge betweenness calculated: {protein}")
    else:
        edgebetw = centralities["edge_betweenness"]
        print(f"[PDB2Graph] Edge betweenness loaded from cache: {protein}")

    cmd.hide("lines", protein)

    top_percent = float(self.input_field.text())

    if top_percent <= 0:
        print("[PDB2Graph] Top percent must be greater than 0.")
        return

    if top_percent > 1:
        top_percent = top_percent / 100.0

    sorted_edges = sorted(
        edgebetw.items(),
        key=lambda item: item[1],
        reverse=True
    )

    n_keep = max(1, int(len(sorted_edges) * top_percent))
    top_edges = sorted_edges[:n_keep]

    for psn_object in [
        f"{protein}_PSN_protein_only",
        f"{protein}_PSN_protein_only_weighted",
        f"{protein}_PSN_ligand_inclusive",
        f"{protein}_PSN_ligand_inclusive_weighted",
    ]:
        if psn_object in cmd.get_names("objects"):
            cmd.hide("everything", psn_object)


    ebc_object = f"{protein}_EBC"
    cmd.delete(ebc_object)
    cmd.create(ebc_object, "none")

    use_contact_weights = _include_edge_weights(self)
    weight_lookup = _build_contact_weight_lookup(self, protein)

    max_ebc = max(edgebetw.values()) if edgebetw else 1.0
    max_weight = max(weight_lookup.values()) if weight_lookup else 1.0

    for i, ((u, v), score) in enumerate(top_edges):
        chain1, resi1, resn1 = u
        chain2, resi2, resn2 = v

        atom1_name = f"E{i}_A"
        atom2_name = f"E{i}_B"

        sel1 = (
            f"model {protein} "
            f"and chain {chain1} "
            f"and resi {resi1} "
            f"and name CA "
            f"and alt ''+A"
        )

        sel2 = (
            f"model {protein} "
            f"and chain {chain2} "
            f"and resi {resi2} "
            f"and name CA "
            f"and alt ''+A"
        )

        n1 = cmd.count_atoms(sel1)
        n2 = cmd.count_atoms(sel2)

        if n1 != 1 or n2 != 1:
            print(f"[PDB2Graph] Bad selection:")
            print(sel1, "->", n1)
            print(sel2, "->", n2)
            continue

        coord1 = cmd.get_atom_coords(sel1)
        coord2 = cmd.get_atom_coords(sel2)

        ebc_radius = _scaled_radius(
            score,
            max_ebc,
            base_radius=0.04,
            scale_radius=0.50,
        )

        if use_contact_weights:
            contact_weight = weight_lookup.get(_edge_key(u, v), 1.0)
            contact_factor = contact_weight / max_weight if max_weight > 0 else 1.0
            radius = ebc_radius * (0.50 + contact_factor)
        else:
            radius = ebc_radius

        atom1_sel = f"{ebc_object} and name {atom1_name}"
        atom2_sel = f"{ebc_object} and name {atom2_name}"

        cmd.pseudoatom(ebc_object, name=atom1_name, pos=coord1)
        cmd.pseudoatom(ebc_object, name=atom2_name, pos=coord2)

        try:
            cmd.bond(atom1_sel, atom2_sel)
            cmd.set_bond("stick_radius", radius, atom1_sel, atom2_sel)
            cmd.set_bond("stick_color", "red", atom1_sel, atom2_sel)
            cmd.show("sticks", ebc_object)
            cmd.hide("spheres", ebc_object)
        except Exception as e:
            print(f"[PDB2Graph] Could not render edge {u} - {v}: {e}")

    cmd.bg_color("white")
    cmd.remove("resn HOH")
    cmd.hide("sticks", f"{protein} and polymer and not name CA")

    cmd.rebuild()
    cmd.refresh()

    if use_contact_weights:
        print(f"[PDB2Graph] Weighted EBC rendered for {protein}.")
    else:
        print(f"[PDB2Graph] Edge betweenness rendered for {protein}.")