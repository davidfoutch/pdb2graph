import networkx as nx
from pymol import cmd
import pandas as pd
from ..visualization import view

def calculate_betweenness_centrality(G, top_percent, exclude_key=100):
    betwcentr = nx.betweenness_centrality(G)
    sorted_data = dict(sorted(betwcentr.items()))
    bcvalues = pd.DataFrame(list(sorted_data.items()), columns=['key', 'value'])
    bcvalues = bcvalues[bcvalues['key'] != exclude_key]

    bcvalues_sorted = bcvalues.sort_values(by='value', ascending=False)
    top_percent_count = int(top_percent * len(bcvalues_sorted))
    top_bc_vals = bcvalues_sorted.head(top_percent_count)

    return betwcentr, bcvalues_sorted, top_bc_vals

def color_by_betw(self, dropdown3, top_percent):
    protein = dropdown3.currentText().strip()

    data = self.get_active_psn_data(protein)

    if data is None:
        print("[PDB2Graph] Graph has not been created for this protein.")
        return

    if "G" not in data:
        print("[PDB2Graph] Graph has not been created for this protein.")
        return

    view.reset_centrality_visualization(self,protein)

    G = data["G"]
    centralities = data.setdefault("centralities", {})


    if "betweenness" not in centralities:
        betwcentr, bcvalues_sorted, _ = calculate_betweenness_centrality(G, top_percent)
        centralities["betweenness"] = {
            "values": betwcentr,
            "sorted_df": bcvalues_sorted
        }
        print(f"[PDB2Graph] Betweenness calculated: {protein}")
    else:
        bcvalues_sorted = centralities["betweenness"]["sorted_df"]
        print(f"[PDB2Graph] Betweenness loaded from cache: {protein}")

    top_percent_count = int(top_percent * len(bcvalues_sorted))
    top_bc_vals = bcvalues_sorted.head(top_percent_count)

    for index, row in top_bc_vals.iterrows():
        i = str(index)
        chain, resi, resn = row["key"]
        k = float(row["value"]) / top_bc_vals["value"].max()
        color_name = "col" + i
        base = [0.0, 0.0, 1.0]

        cmd.set_color(color_name, [
            base[0] + (1 - base[0]) * (1 - k),
            base[1] + (1 - base[1]) * (1 - k),
            base[2] + (1 - base[2]) * (1 - k),
        ])
        cmd.color(color_name, f"{protein} and chain {chain} and resi {resi}")

    cmd.select("ca_atoms", f"{protein} and name CA")
    cmd.hide("spheres", f"{protein} and ca_atoms")
    cmd.show("cartoon", f"{protein} and chain A")


def size_by_betw(self, dropdown3, top_percent):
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

    if "betweenness" not in centralities:
        betwcentr, bcvalues_sorted, _ = calculate_betweenness_centrality(G, top_percent)
        centralities["betweenness"] = {
            "values": betwcentr,
            "sorted_df": bcvalues_sorted
        }
        print(f"[PDB2Graph] Betweenness calculated: {protein}")
    else:
        bcvalues_sorted = centralities["betweenness"]["sorted_df"]
        print(f"[PDB2Graph] Betweenness loaded from cache: {protein}")

    top_percent_count = int(top_percent * len(bcvalues_sorted))
    top_bc_vals = bcvalues_sorted.head(top_percent_count)

    view.reset_centrality_visualization(self, protein)

    cmd.color("white", f"{protein} and chain A")
    cmd.select("ca_atoms", f"{protein} and name CA")
    cmd.show("spheres", f"{protein} and ca_atoms")
    cmd.set("sphere_scale", 0.4, f"{protein} and ca_atoms")
    cmd.hide("cartoon", f"{protein} and all")
    cmd.color("white", f"{protein} and chain A")

    bcvalues_dict = dict(zip(top_bc_vals["key"], top_bc_vals["value"]))

#     max_bc_factor = max(bcvalues_dict.values())
#     min_bc_factor = min(bcvalues_dict.values())
    max_bc_factor = top_bc_vals["value"].max()
    min_bc_factor = top_bc_vals["value"].min()

    min_scale = 0.25
    max_scale = 1.20

    for residue, bc_factor in bcvalues_dict.items():
        chain, resi, resn = residue

        scaled_size = (bc_factor - min_bc_factor) / (max_bc_factor - min_bc_factor + 1e-6)
        sphere_size = min_scale + scaled_size * (max_scale - min_scale)

        cmd.set(
            "sphere_scale",
            sphere_size,
            f"{protein} and chain {chain} and resi {resi} and name CA"
        )

    cmd.hide("everything", f"{protein} and not chain A")

    for index, row in top_bc_vals.iterrows():
        i = str(index)
        chain, resi, resn = row["key"]
        k = float(row["value"]) / top_bc_vals["value"].max()
        color_name = "col" + i
        base = [0.0, 0.0, 1.0]

        cmd.set_color(color_name, [
            base[0] + (1 - base[0]) * (1 - k),
            base[1] + (1 - base[1]) * (1 - k),
            base[2] + (1 - base[2]) * (1 - k),
        ])
        cmd.color(
            color_name,
            f"{protein} and chain {chain} and resi {resi} and name CA"
        )
