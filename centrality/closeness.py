import networkx as nx
from pymol import cmd
import pandas as pd
from ..visualization import view

def calculate_closeness_centrality(G, top_percent,  exclude_key=100):
    closecentr = nx.closeness_centrality(G)
    sorted_data = dict(sorted(closecentr.items()))
    ccvalues = pd.DataFrame(list(sorted_data.items()), columns=['key', 'value'])
    ccvalues = ccvalues[ccvalues['key'] != exclude_key]

    ccvalues_sorted = ccvalues.sort_values(by='value', ascending=False)
    top_percent_count = int(top_percent * len(ccvalues_sorted))
    top_cc_vals = ccvalues_sorted.head(top_percent_count)

    return closecentr, ccvalues_sorted, top_cc_vals

def color_by_close(self, dropdown3, top_percent):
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


    if "closeness" not in centralities:
        closecentr, ccvalues_sorted, _ = calculate_closeness_centrality(G, top_percent)
        centralities["closeness"] = {
            "values": closecentr,
            "sorted_df": ccvalues_sorted
        }
        print(f"[PDB2Graph] closeness calculated: {protein}")
    else:
        ccvalues_sorted = centralities["closeness"]["sorted_df"]
        print(f"[PDB2Graph] closeness loaded from cache: {protein}")

    top_percent_count = int(top_percent * len(ccvalues_sorted))
    top_cc_vals = ccvalues_sorted.head(top_percent_count)

    for index, row in top_cc_vals.iterrows():
        i = str(index)
        chain, resi, resn = row["key"]
        k = float(row['value']) / top_cc_vals['value'].max()
        color_name = 'col' + i
        base = [1.0, 0.0, 0.0]

        cmd.set_color(color_name, [
            base[0] + (1 - base[0]) * (1 - k),
            base[1] + (1 - base[1]) * (1 - k),
            base[2] + (1 - base[2]) * (1 - k),
        ])
        cmd.color(color_name, f'{protein} and chain {chain} and resi {resi}')

    cmd.select('ca_atoms', f'{protein} and name CA')
    cmd.hide('spheres', f'{protein} and ca_atoms')
    cmd.show('cartoon', f'{protein} and chain A')


def size_by_close(self, dropdown3, top_percent):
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

    if "closeness" not in centralities:
        closecentr, ccvalues_sorted, _ = calculate_closeness_centrality(G, top_percent)
        centralities["closeness"] = {
            "values": closecentr,
            "sorted_df": ccvalues_sorted
        }
        print(f"[PDB2Graph] closeness calculated: {protein}")
    else:
        ccvalues_sorted = centralities["closeness"]["sorted_df"]
        print(f"[PDB2Graph] closeness loaded from cache: {protein}")

    top_percent_count = int(top_percent * len(ccvalues_sorted))
    top_cc_vals = ccvalues_sorted.head(top_percent_count)

    cmd.color('white', f'{protein} and Chain A')
    cmd.select('ca_atoms', f'{protein} and name CA')
    cmd.show('spheres', f'{protein} and ca_atoms')
    cmd.set('sphere_scale', 0.4, f'{protein} and ca_atoms')
    cmd.hide('cartoon', f'{protein} and all')
    cmd.color('white', f'{protein} and Chain A')

    ccvalues_dict = dict(zip(top_cc_vals['key'], top_cc_vals['value']))

    max_cc_factor = top_cc_vals["value"].max()
    min_cc_factor = top_cc_vals["value"].min()

    for residue, cc_factor in ccvalues_dict.items():
        chain, resi, resn = residue
        scaled_size = (cc_factor - min_cc_factor) / (max_cc_factor - min_cc_factor + 1e-6)
        cmd.set(
            'sphere_scale',
            scaled_size,
            f'{protein} and chain {chain} and resi {resi} and name CA'
        )
    cmd.hide('everything', f'{protein} and not Chain A')

    for index, row in top_cc_vals.iterrows():
        i = str(index)
        chain, resi, resn = row["key"]
        k = float(row['value']) / top_cc_vals['value'].max()
        color_name = 'col' + i

        base = [1.0, 0.0, 0.0]

        cmd.set_color(color_name, [
            base[0] + (1 - base[0]) * (1 - k),
            base[1] + (1 - base[1]) * (1 - k),
            base[2] + (1 - base[2]) * (1 - k),
        ])

        cmd.color(
            color_name,
            f"{protein} and chain {chain} and resi {resi} and name CA"
        )





