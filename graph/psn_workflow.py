from . import psn_builder
from . import psn_graph
from ..visualization import view

def create_graph_edges(self):
    object_name = self.dropdown3.currentText().strip()
    if not object_name:
        print("[PDB2Graph] No object selected.")
        return

    wdf, udf = psn_builder.build_psn_from_object(
        object_name=object_name,
        cutoff=4.5,
        chains=["A"],
        heavy_only=True,
        state=1,
        include_ligands=True,
    )

    protein_wdf = psn_graph.filter_edge_table(wdf, protein_only=True)
    protein_udf = psn_graph.filter_edge_table(udf, protein_only=True)
    ligand_wdf = psn_graph.filter_edge_table(wdf, protein_only=False)
    ligand_udf = psn_graph.filter_edge_table(udf, protein_only=False)
    detected_ligands = psn_graph.ligand_residues(ligand_udf)

    print(
        f"[PDB2Graph] Built PSN for {object_name}: "
        f"{len(protein_udf)} protein-only edges; "
        f"{len(ligand_udf)} ligand-inclusive edges"
    )
    if detected_ligands:
        ligand_labels = ", ".join(
            f"{resn} chain {chain} residue {resi}"
            for chain, resi, resn in detected_ligands
        )
        print(f"[PDB2Graph] Detected contacting ligand(s): {ligand_labels}")
    else:
        print("[PDB2Graph] No contacting organic ligand detected.")

    if len(protein_udf) == 0:
        print("[PDB2Graph] No edges found. Nothing drawn.")
        return

    psn_builder.draw_psn_graph(
        object_name=object_name,
        udf=protein_udf,
        wdf=protein_wdf,
        weighted=False,
        graph_object=f"{object_name}_PSN_protein_only",
        node_scale=0.15,
        edge_radius=0.03,
        node_color="yellow",
        edge_color="red",
    )

    psn_builder.draw_psn_graph(
        object_name=object_name,
        udf=protein_udf,
        wdf=protein_wdf,
        weighted=True,
        graph_object=f"{object_name}_PSN_protein_only_weighted",
        node_scale=0.15,
        edge_radius=0.03,
        node_color="yellow",
        edge_color="red",
    )

    psn_builder.draw_psn_graph(
        object_name=object_name,
        udf=ligand_udf,
        wdf=ligand_wdf,
        weighted=False,
        graph_object=f"{object_name}_PSN_ligand_inclusive",
        node_scale=0.15,
        edge_radius=0.03,
        node_color="yellow",
        edge_color="orange",
    )

    psn_builder.draw_psn_graph(
        object_name=object_name,
        udf=ligand_udf,
        wdf=ligand_wdf,
        weighted=True,
        graph_object=f"{object_name}_PSN_ligand_inclusive_weighted",
        node_scale=0.15,
        edge_radius=0.03,
        node_color="yellow",
        edge_color="orange",
    )

    if not hasattr(self, "psn_store"):
        self.psn_store = {}

    include_ligand = self.include_ligand_checkbox.isChecked()
    print(f"[PDB2Graph] Include ligand checkbox: {include_ligand}")


    G_protein = psn_graph.create_internal_graph(
        protein_wdf,
        protein_only=False
    )

    G_ligand = psn_graph.create_internal_graph(
        ligand_wdf,
        protein_only=False
    )

    self.psn_store[object_name] = {
        "protein_only": {
            "wdf": protein_wdf,
            "udf": protein_udf,
            "G": G_protein,
            "centralities": {},
        },
        "ligand_inclusive": {
            "wdf": ligand_wdf,
            "udf": ligand_udf,
            "G": G_ligand,
            "centralities": {},
        },
    }

    print("[PDB2Graph] PSN Summary")
    print(f"  Protein: {object_name}")
    print(f"  Active graph mode: {self.get_active_psn_mode()}")
    print(f"  Raw edges in udf: {len(udf)}")
    print(f"  Raw weighted edges in wdf: {len(wdf)}")

    for mode_name, mode_data in self.psn_store[object_name].items():
        G = mode_data["G"]
        print(f"  {mode_name} graph nodes: {G.number_of_nodes()}")
        print(f"  {mode_name} graph edges: {G.number_of_edges()}")

    active_mode = self.get_active_psn_mode()
    self.current_wdf = self.psn_store[object_name][active_mode]["wdf"]
    self.current_udf = self.psn_store[object_name][active_mode]["udf"]
    self.current_object_name = object_name

    # Only one PSN visualization is shown at a time. The checkboxes determine
    # whether that view is protein-only or ligand-inclusive and weighted or
    # unweighted.
    view.show_as_cartoon(self)
