from pymol import cmd
import networkx as nx
import pandas as pd

def clear_comparison_bonds(protein):
    """
    Remove previously drawn CA-CA comparison bonds from a protein object.
    """
    cmd.unbond(
        f"{protein} and polymer and name CA",
        f"{protein} and polymer and name CA"
    )

    cmd.hide("sticks", f"{protein} and polymer and name CA")

def draw_background_psn_edges(protein, edge_df, color="gray80", radius=0.035, transparency=0.65):
    """
    Draw full PSN as thin gray background edges.
    PyMOL bond transparency support can vary, so color/radius are the reliable part.
    """
    for _, row in edge_df.iterrows():
        chain1, resi1, _ = row["Residue1"]
        chain2, resi2, _ = row["Residue2"]

        sel1 = f"{protein} and chain {chain1} and resi {resi1} and name CA"
        sel2 = f"{protein} and chain {chain2} and resi {resi2} and name CA"

        if cmd.count_atoms(sel1) == 0 or cmd.count_atoms(sel2) == 0:
            continue

        cmd.bond(sel1, sel2)
        cmd.set_bond("stick_color", color, sel1, sel2)
        cmd.set_bond("stick_radius", radius, sel1, sel2)

def create_comparison_edges(self, dropdown1, dropdown2):
    protein1 = dropdown1.currentText().strip()
    protein2 = dropdown2.currentText().strip()

    if not hasattr(self, "comparison_store"):
        self.comparison_store = {}

    data1 = self.get_active_psn_data(protein1)
    data2 = self.get_active_psn_data(protein2)

    if data1 is None or "udf" not in data1:
        print(f"[PDB2Graph] No active PSN data found for {protein1}.")
        return set(), set(), set()

    if data2 is None or "udf" not in data2:
        print(f"[PDB2Graph] No active PSN data found for {protein2}.")
        return set(), set(), set()

    udf1 = data1["udf"]
    udf2 = data2["udf"]

    def residue_key(residue):
        chain, resi, resn = residue
        return (chain, resi)

    edges1 = set(
        tuple(sorted((residue_key(row["Residue1"]), residue_key(row["Residue2"]))))
        for _, row in udf1.iterrows()
    )

    edges2 = set(
        tuple(sorted((residue_key(row["Residue1"]), residue_key(row["Residue2"]))))
        for _, row in udf2.iterrows()
    )

    mode = self.get_active_psn_mode()
    comparison_key = (protein1, protein2, mode)

    if comparison_key not in self.comparison_store:
        unique_to_protein1 = edges1 - edges2
        unique_to_protein2 = edges2 - edges1
        common_to_both = edges1 & edges2

        self.comparison_store[comparison_key] = {
            "unique_to_protein1": unique_to_protein1,
            "unique_to_protein2": unique_to_protein2,
            "common_to_both": common_to_both,
        }
    else:
        cached = self.comparison_store[comparison_key]
        unique_to_protein1 = cached["unique_to_protein1"]
        unique_to_protein2 = cached["unique_to_protein2"]
        common_to_both = cached["common_to_both"]
    return unique_to_protein1, unique_to_protein2, common_to_both

def edges_unique_to_protein1(self, dropdown1, dropdown2):
    protein1 = dropdown1.currentText().strip()

    unique_to_protein1, _, _ = create_comparison_edges(self, dropdown1, dropdown2)

    # Clear previous direct CA-CA comparison bonds on the protein
    cmd.unbond(
        f"{protein1} and polymer and name CA",
        f"{protein1} and polymer and name CA"
    )

    # Optional: show PSN as gray background if it exists
    mode = self.get_active_psn_mode()
    use_weights = (
        hasattr(self, "include_edge_weights_checkbox")
        and self.include_edge_weights_checkbox.isChecked()
    )

    psn_object = f"{protein1}_PSN_{mode}"
    if use_weights:
        psn_object += "_weighted"

    if psn_object in cmd.get_names("objects"):
        cmd.show("sticks", psn_object)
        cmd.hide("spheres", psn_object)
        cmd.set_bond("stick_color", "gray70", psn_object, psn_object)
        cmd.set_bond("stick_radius", 0.025, psn_object, psn_object)

    rendered = 0

    for u, v in unique_to_protein1:
        chain1, resi1 = u
        chain2, resi2 = v

        sel1 = f"model {protein1} and chain {chain1} and resi {resi1} and name CA"
        sel2 = f"model {protein1} and chain {chain2} and resi {resi2} and name CA"

        if cmd.count_atoms(sel1) < 1 or cmd.count_atoms(sel2) < 1:
            continue

        cmd.bond(sel1, sel2)
        cmd.set_bond("stick_radius", 0.2, sel1, sel2)
        cmd.set_bond("stick_color", "blue", sel1, sel2)
        rendered += 1

    cmd.show("sticks", f"{protein1} and polymer and name CA")
    cmd.rebuild()
    cmd.refresh()

    print(f"[PDB2Graph] Unique edges rendered for {protein1}: {rendered}/{len(unique_to_protein1)}")

def edges_unique_to_protein2(self, dropdown1, dropdown2):
    protein2 = dropdown2.currentText().strip()

    _, unique_to_protein2, _ = create_comparison_edges(self, dropdown1, dropdown2)

    cmd.unbond(
        f"{protein2} and polymer and name CA",
        f"{protein2} and polymer and name CA"
    )

    mode = self.get_active_psn_mode()
    use_weights = (
        hasattr(self, "include_edge_weights_checkbox")
        and self.include_edge_weights_checkbox.isChecked()
    )

    psn_object = f"{protein2}_PSN_{mode}"
    if use_weights:
        psn_object += "_weighted"

    if psn_object in cmd.get_names("objects"):
        cmd.show("sticks", psn_object)
        cmd.hide("spheres", psn_object)
        cmd.set_bond("stick_color", "gray70", psn_object, psn_object)
        cmd.set_bond("stick_radius", 0.025, psn_object, psn_object)

    rendered = 0

    for u, v in unique_to_protein2:
        chain1, resi1 = u
        chain2, resi2 = v

        sel1 = f"model {protein2} and chain {chain1} and resi {resi1} and name CA"
        sel2 = f"model {protein2} and chain {chain2} and resi {resi2} and name CA"

        if cmd.count_atoms(sel1) < 1 or cmd.count_atoms(sel2) < 1:
            continue

        cmd.bond(sel1, sel2)
        cmd.set_bond("stick_radius", 0.2, sel1, sel2)
        cmd.set_bond("stick_color", "purple", sel1, sel2)
        rendered += 1

    cmd.show("sticks", f"{protein2} and polymer and name CA")
    cmd.rebuild()
    cmd.refresh()

    print(f"[PDB2Graph] Unique edges rendered for {protein2}: {rendered}/{len(unique_to_protein2)}")

def show_edge_comparison(self, dropdown1, dropdown2):
    protein1 = dropdown1.currentText().strip()
    protein2 = dropdown2.currentText().strip()

    unique1, unique2, common = create_comparison_edges(self, dropdown1, dropdown2)

    display_protein = protein1

    # Always reset comparison/network state first
    for obj in [
        f"{display_protein}_PSN_protein_only",
        f"{display_protein}_PSN_protein_only_weighted",
        f"{display_protein}_PSN_ligand_inclusive",
        f"{display_protein}_PSN_ligand_inclusive_weighted",
        f"{display_protein}_EBC",
    ]:
        if obj in cmd.get_names("objects"):
            cmd.hide("everything", obj)

    cmd.unbond(
        f"{display_protein} and polymer and name CA",
        f"{display_protein} and polymer and name CA"
    )

    cmd.color("lightorange", f"{display_protein} and polymer")
    cmd.hide("everything", display_protein)
    cmd.show("cartoon", f"{display_protein} and polymer")

    show_common = self.show_common_edges_checkbox.isChecked()

    #     --- 1. Draw shared edges (background) ---
    if show_common:
        for u, v in common:
            chain1, resi1 = u
            chain2, resi2 = v

            sel1 = f"{display_protein} and chain {chain1} and resi {resi1} and name CA"
            sel2 = f"{display_protein} and chain {chain2} and resi {resi2} and name CA"

            if cmd.count_atoms(sel1) == 0 or cmd.count_atoms(sel2) == 0:
                continue

            cmd.bond(sel1, sel2)
            cmd.set_bond("stick_color", "gray90", sel1, sel2)
            cmd.set_bond("stick_radius", 0.025, sel1, sel2)

    # --- 2. Overlay unique edges from protein1 ---
    for u, v in unique1:
        chain1, resi1 = u
        chain2, resi2 = v

        sel1 = f"{display_protein} and chain {chain1} and resi {resi1} and name CA"
        sel2 = f"{display_protein} and chain {chain2} and resi {resi2} and name CA"

        if cmd.count_atoms(sel1) == 0 or cmd.count_atoms(sel2) == 0:
            continue

        cmd.bond(sel1, sel2)
        cmd.set_bond("stick_color", "blue", sel1, sel2)
        cmd.set_bond("stick_radius", 0.2, sel1, sel2)

    # --- 3. Overlay unique edges from protein2 (mapped onto protein1) ---
    for u, v in unique2:
        chain1, resi1 = u
        chain2, resi2 = v

        sel1 = f"{display_protein} and chain {chain1} and resi {resi1} and name CA"
        sel2 = f"{display_protein} and chain {chain2} and resi {resi2} and name CA"

        if cmd.count_atoms(sel1) == 0 or cmd.count_atoms(sel2) == 0:
            continue

        cmd.bond(sel1, sel2)
        cmd.set_bond("stick_color", "purple", sel1, sel2)
        cmd.set_bond("stick_radius", 0.2, sel1, sel2)

    # Show only CA sticks for clarity
    cmd.show("sticks", f"{display_protein} and polymer and name CA")
    cmd.hide("sticks", f"{display_protein} and polymer and not name CA")

    cmd.rebuild()
    cmd.refresh()