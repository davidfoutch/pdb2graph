from pymol import cmd


def _show_selected_psn(psn_obj, mode):
    cmd.enable(psn_obj)
    cmd.show("sticks", psn_obj)
    cmd.hide("spheres", psn_obj)

    if mode == "ligand_inclusive":
        cmd.show("spheres", f"{psn_obj} and segi LIG")
        cmd.set("sphere_scale", 0.35, f"{psn_obj} and segi LIG")
        cmd.color("cyan", f"{psn_obj} and segi LIG")


def _show_original_ligands(protein, mode):
    if mode == "ligand_inclusive":
        cmd.show(
            "sticks",
            f"{protein} and chain A and (not polymer) and organic and not solvent",
        )

def reset_centrality_visualization(self, protein):
    # Reset protein chain A to neutral baseline
    cmd.color("white", f"{protein} and chain A")
    cmd.hide("spheres", f"{protein} and chain A")
    cmd.show("cartoon", f"{protein} and chain A")

    # Reset CA atoms to baseline if spheres will be used
    cmd.select("ca_atoms", f"{protein} and chain A and name CA")
    cmd.set("sphere_scale", 0.4, f"{protein} and ca_atoms")

    # Hide non-chain-A material
    cmd.hide("everything", f"{protein} and not chain A")

def show_as_network(self):
    protein = self.dropdown3.currentText().strip()

    mode = self.get_active_psn_mode()

    use_weights = (
        hasattr(self, "include_edge_weights_checkbox")
        and self.include_edge_weights_checkbox.isChecked()
    )

    psn_obj = f"{protein}_PSN_{mode}"
    if use_weights:
        psn_obj += "_weighted"

    cmd.hide("everything", protein)
    cmd.show("spheres", f"{protein} and chain A and polymer.protein and name CA")
    cmd.set("sphere_scale", 0.5, f"{protein} and name CA")
    cmd.color("lightorange", f"{protein} and chain A")
    cmd.hide("everything", f"{protein} and not chain A")
    _show_original_ligands(protein, mode)

    for obj in [
        f"{protein}_PSN_protein_only",
        f"{protein}_PSN_protein_only_weighted",
        f"{protein}_PSN_ligand_inclusive",
        f"{protein}_PSN_ligand_inclusive_weighted",
    ]:
        if obj in cmd.get_names("objects"):
            cmd.hide("everything", obj)

    if psn_obj in cmd.get_names("objects"):
        _show_selected_psn(psn_obj, mode)
    else:
        print(f"[PDB2Graph] No PSN object found: {psn_obj}")

    cmd.rebuild()
    cmd.refresh()

def show_as_cartoon(self):
    protein = self.dropdown3.currentText().strip()

    mode = self.get_active_psn_mode()

    use_weights = (
        hasattr(self, "include_edge_weights_checkbox")
        and self.include_edge_weights_checkbox.isChecked()
    )

    psn_obj = f"{protein}_PSN_{mode}"
    if use_weights:
        psn_obj += "_weighted"

    # Show ribbon protein background
    cmd.hide("everything", protein)
    cmd.show("cartoon", f"{protein} and chain A and polymer.protein")
    cmd.color("lightorange", f"{protein} and chain A")
    cmd.hide("everything", f"{protein} and not chain A")
    _show_original_ligands(protein, mode)

    # Hide the PSN object not selected by checkbox
    for obj in [
        f"{protein}_PSN_protein_only",
        f"{protein}_PSN_protein_only_weighted",
        f"{protein}_PSN_ligand_inclusive",
        f"{protein}_PSN_ligand_inclusive_weighted",
    ]:
        if obj in cmd.get_names("objects"):
            cmd.hide("everything", obj)
    # Show selected PSN object
    if psn_obj in cmd.get_names("objects"):
        _show_selected_psn(psn_obj, mode)
    else:
        print(f"[PDB2Graph] No PSN object found: {psn_obj}")

    # Hide EBC overlay
    ebc_obj = f"{protein}_EBC"
    if ebc_obj in cmd.get_names("objects"):
        cmd.hide("everything", ebc_obj)

    cmd.rebuild()
    cmd.refresh()

def hide_all_overlays_for_protein(self, protein):
    objects = cmd.get_names("objects")

    overlays = [
        f"{protein}_PSN_protein_only",
        f"{protein}_PSN_protein_only_weighted",
        f"{protein}_PSN_ligand_inclusive",
        f"{protein}_PSN_ligand_inclusive_weighted",
        f"{protein}_EBC",
    ]

    castp_surfaces = [
        obj for obj in objects
        if obj.startswith(f"{protein}_CASTp_pocket_")
        and obj.endswith("_surface")
    ]

    overlays.extend(castp_surfaces)

    for obj in overlays:
        if obj in objects:
            cmd.hide("everything", obj)

    cmd.set("cartoon_transparency", 0, protein)

def clear_overlays_clicked(self):
    protein = self.dropdown3.currentText().strip()

    if not protein:
        print("[PDB2Graph] No protein selected.")
        return

    cmd.hide("everything", protein)
    cmd.show("cartoon", f"{protein} and chain A")
    cmd.color("lightorange", f"{protein} and chain A")

    for obj in [
        f"{protein}_PSN_protein_only",
        f"{protein}_PSN_protein_only_weighted",
        f"{protein}_PSN_ligand_inclusive",
        f"{protein}_PSN_ligand_inclusive_weighted",
        f"{protein}_EBC",
    ]:
        if obj in cmd.get_names("objects"):
            cmd.hide("everything", obj)

    cmd.rebuild()
    cmd.refresh()

    print(f"[PDB2Graph] Reset visualization for {protein}.")
