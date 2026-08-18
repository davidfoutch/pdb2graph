import networkx as nx
from pymol import cmd
import pandas as pd
from ..visualization import view

def calculate_eigenvector_centrality(G, top_percent, exclude_key=100):
    eigencentr = nx.eigenvector_centrality(G, max_iter=1000, tol=1e-6)
    sorted_data = dict(sorted(eigencentr.items()))
    ecvalues = pd.DataFrame(list(sorted_data.items()), columns=['key', 'value'])
    ecvalues = ecvalues[ecvalues['key'] != exclude_key]

    ecvalues_sorted = ecvalues.sort_values(by='value', ascending=False)
    top_percent_count = int(top_percent * len(ecvalues_sorted))
    top_ec_vals = ecvalues_sorted.head(top_percent_count)

    return eigencentr, ecvalues_sorted, top_ec_vals


def color_by_eigen(self, dropdown3, top_percent):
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


    if "eigenvector" not in centralities:
        eigencentr, ecvalues_sorted, _ = calculate_eigenvector_centrality(G, top_percent)
        centralities["eigenvector"] = {
            "values": eigencentr,
            "sorted_df": ecvalues_sorted
        }
        print(f"[PDB2Graph] eigenvector calculated: {protein}")
    else:
        ecvalues_sorted = centralities["eigenvector"]["sorted_df"]
        print(f"[PDB2Graph] eigenvector loaded from cache: {protein}")

    top_percent_count = int(top_percent * len(ecvalues_sorted))
    top_ec_vals = ecvalues_sorted.head(top_percent_count)

    for index, row in top_ec_vals.iterrows():
        i = str(index)
        chain, resi, resn = row["key"]
        k = float(row['value']) / top_ec_vals['value'].max()
        color_name = "col" + i
        base = [1.0, 0.8, 0.0]  # orange

        cmd.set_color(color_name, [
            base[0] + (1.0 - base[0]) * (1.0 - k),
            base[1] + (1.0 - base[1]) * (1.0 - k),
            base[2] + (1.0 - base[2]) * (1.0 - k),
        ])
        cmd.color(color_name, f'{protein} and chain {chain} and resi {resi}')

    cmd.select('ca_atoms', f'{protein} and name CA')
    cmd.hide('spheres', f'{protein} and ca_atoms')
    cmd.show('cartoon', f'{protein} and chain A')


def size_by_eigen(self, dropdown3, top_percent):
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


    if "eigenvector" not in centralities:
        eigencentr, ecvalues_sorted, _ = calculate_eigenvector_centrality(G, top_percent)
        centralities["eigenvector"] = {
            "values": eigencentr,
            "sorted_df": ecvalues_sorted
        }
        print(f"[PDB2Graph] eigenvector calculated: {protein}")
    else:
        ecvalues_sorted = centralities["eigenvector"]["sorted_df"]
        print(f"[PDB2Graph] eigenvector loaded from cache: {protein}")

    top_percent_count = int(top_percent * len(ecvalues_sorted))
    top_ec_vals = ecvalues_sorted.head(top_percent_count)

    cmd.color('white', f'{protein} and Chain A')
    cmd.select('ca_atoms', f'{protein} and name CA')
    cmd.show('spheres', f'{protein} and ca_atoms')
    cmd.set('sphere_scale', 0.4, f'{protein} and ca_atoms')
    cmd.hide('cartoon', f'{protein} and all')
    cmd.color('white', f'{protein} and Chain A')

    ecvalues_dict = dict(zip(top_ec_vals['key'], top_ec_vals['value']))

    max_ec_factor = top_ec_vals["value"].max()
    min_ec_factor = top_ec_vals["value"].min()

    for residue, ec_factor in ecvalues_dict.items():
        chain, resi, resn = residue
        scaled_size = (ec_factor - min_ec_factor) / (max_ec_factor - min_ec_factor + 1e-6)
        cmd.set(
            'sphere_scale',
            scaled_size,
            f'{protein} and chain {chain} and resi {resi} and name CA'
        )
    cmd.hide("everything", f'{protein} and not Chain A')

    for index, row in top_ec_vals.iterrows():
        i = str(index)
        chain, resi, resn = row["key"]
        k = float(row["value"]) / top_ec_vals["value"].max()
        color_name = "col" + i
        base = [1.0, 0.8, 0.0]  # orange

        cmd.set_color(color_name, [
            base[0] + (1.0 - base[0]) * (1.0 - k),
            base[1] + (1.0 - base[1]) * (1.0 - k),
            base[2] + (1.0 - base[2]) * (1.0 - k),
        ])

        cmd.color(
            color_name,
            f"{protein} and chain {chain} and resi {resi} and name CA"
        )
