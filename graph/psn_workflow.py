from . import psn_builder
from . import psn_graph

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
    )

    print(f"[PDB2Graph] Built PSN for {object_name}: {len(udf)} edges")

    if len(udf) == 0:
        print("[PDB2Graph] No edges found. Nothing drawn.")
        return

    psn_builder.draw_psn_graph(
        object_name=object_name,
        udf=udf,
        wdf=wdf,
        weighted=False,
        graph_object=f"{object_name}_PSN_protein_only",
        node_scale=0.15,
        edge_radius=0.03,
        node_color="yellow",
        edge_color="red",
    )

    psn_builder.draw_psn_graph(
        object_name=object_name,
        udf=udf,
        wdf=wdf,
        weighted=True,
        graph_object=f"{object_name}_PSN_protein_only_weighted",
        node_scale=0.15,
        edge_radius=0.03,
        node_color="yellow",
        edge_color="red",
    )

    psn_builder.draw_psn_graph(
        object_name=object_name,
        udf=udf,
        wdf=wdf,
        weighted=False,
        graph_object=f"{object_name}_PSN_ligand_inclusive",
        node_scale=0.15,
        edge_radius=0.03,
        node_color="yellow",
        edge_color="orange",
    )

    psn_builder.draw_psn_graph(
        object_name=object_name,
        udf=udf,
        wdf=wdf,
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
        wdf,
        protein_only=True
    )

    G_ligand = psn_graph.create_internal_graph(
        wdf,
        protein_only=False
    )

    self.psn_store[object_name] = {
        "protein_only": {
            "wdf": wdf,
            "udf": udf,
            "G": G_protein,
            "centralities": {},
        },
        "ligand_inclusive": {
            "wdf": wdf,
            "udf": udf,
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

    self.current_wdf = wdf
    self.current_udf = udf
    self.current_object_name = object_name
