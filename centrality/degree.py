import networkx as nx
from pymol import cmd
import pandas as pd
from ..visualization import view

def calculate_degree_centrality(G, top_percent, exclude_key=100):
    degrcentr = nx.degree_centrality(G)
    sorted_data = dict(sorted(degrcentr.items()))
    dcvalues = pd.DataFrame(list(sorted_data.items()), columns=['key', 'value'])
    dcvalues = dcvalues[dcvalues['key'] != exclude_key]

    dcvalues_sorted = dcvalues.sort_values(by='value', ascending=False)
    top_percent_count = int(top_percent * len(dcvalues_sorted))
    top_dc_vals = dcvalues_sorted.head(top_percent_count)

    return degrcentr, dcvalues_sorted, top_dc_vals

def color_by_degree(self, dropdown3, top_percent):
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


    if "degree" not in centralities:
        degrcentr, dcvalues_sorted, _ = calculate_degree_centrality(G, top_percent)
        centralities["degree"] = {
            "values": degrcentr,
            "sorted_df": dcvalues_sorted
        }
        print(f"[PDB2Graph] degree calculated: {protein}")
    else:
        dcvalues_sorted = centralities["degree"]["sorted_df"]
        print(f"[PDB2Graph] degree loaded from cache: {protein}")

    top_percent_count = int(top_percent * len(dcvalues_sorted))
    top_dc_vals = dcvalues_sorted.head(top_percent_count)

    for index, row in top_dc_vals.iterrows():
        i = str(index)
        chain, resi, resn = row["key"]
        k = float(row['value']) / top_dc_vals['value'].max()
        color_name = 'col' + i
        base = [0.0, 1.0, 0.0]

        cmd.set_color(color_name, [
            base[0] + (1 - base[0]) * (1 - k),
            base[1] + (1 - base[1]) * (1 - k),
            base[2] + (1 - base[2]) * (1 - k),
        ])
        cmd.color(color_name, f'{protein} and chain {chain} and resi {resi}')

    cmd.select('ca_atoms', f'{protein} and name CA')
    cmd.hide('spheres', f'{protein} and ca_atoms')
    cmd.show('cartoon', f'{protein} and chain A')

def size_by_degree(self, dropdown3, top_percent):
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


    if "degree" not in centralities:
        degrcentr, dcvalues_sorted, _ = calculate_degree_centrality(G, top_percent)
        centralities["degree"] = {
            "values": degrcentr,
            "sorted_df": dcvalues_sorted
        }
        print(f"[PDB2Graph] degree calculated: {protein}")
    else:
        dcvalues_sorted = centralities["degree"]["sorted_df"]
        print(f"[PDB2Graph] degree loaded from cache: {protein}")

    top_percent_count = int(top_percent * len(dcvalues_sorted))
    top_dc_vals = dcvalues_sorted.head(top_percent_count)

    cmd.color('white', f'{protein} and Chain A')
    cmd.select('ca_atoms', f'{protein} and name CA')
    cmd.show('spheres', f'{protein} and ca_atoms')
    cmd.set('sphere_scale', 0.4, f'{protein} and ca_atoms')
    cmd.hide('cartoon', f'{protein} and all')
    cmd.color('white', f'{protein} and Chain A')

    dcvalues_dict = dict(zip(top_dc_vals['key'], top_dc_vals['value']))
    scale_factor = 1.0  # You can adjust this factor as needed

    max_dc_factor = top_dc_vals["value"].max()
    min_dc_factor = top_dc_vals["value"].min()

    for residue, dc_factor in dcvalues_dict.items():
        chain, resi, resn = residue
        scaled_size = (dc_factor - min_dc_factor) / (max_dc_factor - min_dc_factor + 1e-6)
        cmd.set(
            'sphere_scale',
            scaled_size,
            f'{protein} and chain {chain} and resi {resi} and name CA'
        )
    cmd.hide('everything', f'{protein} and not Chain A')

    for index, row in top_dc_vals.iterrows():
        i = str(index)
        chain, resi, resn = row["key"]
        k = float(row['value']) / top_dc_vals['value'].max()
        color_name = 'col' + i
        base = [0.0, 1.0, 0.0]

        cmd.set_color(color_name, [
            base[0] + (1 - base[0]) * (1 - k),
            base[1] + (1 - base[1]) * (1 - k),
            base[2] + (1 - base[2]) * (1 - k),
        ])
        cmd.color(
            color_name,
            f'{protein} and chain {chain} and resi {resi} and name CA'
        )


