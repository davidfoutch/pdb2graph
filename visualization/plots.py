import matplotlib.pyplot as plt
from scipy.stats import linregress
import pandas as pd
import plotly.graph_objects as go
import numpy as np

def normalize_centrality_dict(data):
    """
    Ensures centrality data is a clean:
    {node: float}
    """
    if isinstance(data, dict):
        cleaned = {}

        for k, v in data.items():
            # Standard case
            if isinstance(v, (int, float)):
                cleaned[k] = float(v)

            # Nested dict case
            elif isinstance(v, dict):
                for key in ["value", "centrality", "score", "norm_val"]:
                    if key in v:
                        cleaned[k] = float(v[key])
                        break

        return cleaned

    return {}

def plot_top_n_all_centralities(self, protein, top_n=15):
    data = self.get_active_psn_data(protein)

    if data is None:
        print(f"[PDB2Graph] No active PSN data for {protein}.")
        return

    centralities = data.get("centralities", {})

    if not centralities:
        print(f"[PDB2Graph] No centralities computed for {protein}.")
        return

    names = list(centralities.keys())
    n = len(names)

    fig, axes = plt.subplots(n, 1, figsize=(10, 4 * n))

    if n == 1:
        axes = [axes]

    for ax, name in zip(axes, names):
        data = centralities[name]

        # Handle stored format like {"values": ..., "sorted_df": ...}
        if isinstance(data, dict) and "values" in data:
            data = data["values"]

        sorted_items = sorted(data.items(), key=lambda x: x[1], reverse=True)
        top_items = sorted_items[:top_n]

        labels = []
        values = []

        for residue, value in top_items:
            try:
                chain, resi, resn = residue
                label = f"{chain}:{resi}-{resn}"
            except ValueError:
                chain, resi = residue
                label = f"{chain}:{resi}"

            labels.append(label)
            values.append(value)

        ax.bar(
            labels,
            values,
            edgecolor="black",   # border
            linewidth=0.5
        )
        ax.set_title(f"Top {top_n} {name} centrality")
        ax.set_ylabel(name)
        ax.tick_params(axis="x", rotation=45)

    fig.suptitle(f"{protein}: Top {top_n} residues by centrality", fontsize=14)
    plt.tight_layout()
    plt.show()

def plot_centrality_scatter(self, protein):
    protein = self.dropdown3.currentText().strip()

    data = self.get_active_psn_data(protein)

    if data is None:
        print(f"[PDB2Graph] No active PSN data for {protein}.")
        return

    centralities = data.get("centralities", {})

    required = ["betweenness", "closeness", "degree", "eigenvector"]
    missing = [name for name in required if name not in centralities]

    if missing:
        print(f"[PDB2Graph] Missing centralities for scatter plot: {missing}")
        return

    metric_map = {
        "Betweenness": "betweenness",
        "Closeness": "closeness",
        "Degree": "degree",
        "Eigenvector": "eigenvector",
    }

    fig = go.Figure()
    pair_info = []

    # -------- BUILD ALL TRACES FIRST --------
    for x_label, x_key in metric_map.items():
        for y_label, y_key in metric_map.items():

            if x_key not in centralities or y_key not in centralities:
                continue

            x_dict = centralities[x_key]["values"]
            y_dict = centralities[y_key]["values"]

            nodes = sorted(
                set(x_dict.keys()) & set(y_dict.keys()),
                key=lambda t: t[1]  # residue number
            )

            if len(nodes) < 3:
                continue

            x_vals = [x_dict[n] for n in nodes]
            y_vals = [y_dict[n] for n in nodes]

            slope, intercept, r_value, *_ = linregress(x_vals, y_vals)

            # sort for regression line
            pairs = sorted(zip(x_vals, y_vals), key=lambda t: t[0])
            x_sorted = np.array([p[0] for p in pairs])
            y_line = slope * x_sorted + intercept

            visible = len(pair_info) == 0

            # scatter
            fig.add_trace(go.Scatter(
                x=x_vals,
                y=y_vals,
                mode="markers",
                text=[f"{c}:{r}:{aa}" for (c, r, aa) in nodes],
                name="Residues",
                visible=visible,
                hovertemplate=(
                    "Node: %{text}<br>"
                    f"{x_label}: " + "%{x:.4f}<br>"
                    f"{y_label}: " + "%{y:.4f}<extra></extra>"
                )
            ))

            # regression line
            fig.add_trace(go.Scatter(
                x=x_sorted,
                y=y_line,
                mode="lines",
                name=f"R={r_value:.2f}, R²={r_value**2:.2f}",
                visible=visible
            ))

            pair_info.append((x_label, y_label))

    if not pair_info:
        print("No valid centrality pairs found.")
        return

    # -------- BUILD DROPDOWN --------
    buttons = []
    for i, (x_label, y_label) in enumerate(pair_info):
        visibility = [False] * len(fig.data)
        visibility[2 * i] = True
        visibility[2 * i + 1] = True

        buttons.append(dict(
            label=f"{x_label} vs {y_label}",
            method="update",
            args=[
                {"visible": visibility},
                {
                    "title": f"{protein}: {x_label} vs {y_label}",
                    "xaxis": {"title": x_label},
                    "yaxis": {"title": y_label},
                }
            ]
        ))

    # -------- LAYOUT --------
    first_x, first_y = pair_info[0]

    fig.update_layout(
        title=f"{protein}: {first_x} vs {first_y}",
        xaxis_title=first_x,
        yaxis_title=first_y,
        width=900,
        height=700,
        template="plotly_white",
        updatemenus=[dict(
            type="dropdown",
            buttons=buttons,
            direction="down",
            x=0.01,
            xanchor="left",
            y=1.05,
            yanchor="top"
        )]
    )

    html_path = f"{protein}_centrality_corr.html"
    fig.write_html(html_path, auto_open=True)

    print(f"Saved: {html_path}")


def plot_all_centralities_sequence(self, protein):
    fig = go.Figure()

    metrics = ["betweenness", "closeness", "degree", "eigenvector"]

    data = self.get_active_psn_data(protein)

    if data is None:
        print(f"[PDB2Graph] No active PSN data for {protein}.")
        return

    centralities = data.get("centralities", {})

    if not centralities:
        print(f"[PDB2Graph] No centralities computed for {protein}.")
        return

    for metric in metrics:
        if metric not in centralities:
            continue

        values = centralities[metric]

        if isinstance(values, dict) and "values" in values:
            values = values["values"]

        rows = []
        for residue, value in values.items():
            try:
                chain, resi, resn = residue

                if chain != "A":
                    continue

                if not is_standard_residue(residue):
                    continue

                rows.append({
                    "resi": int(resi),
                    "label": f"{chain}:{resi}-{resn}",
                    "value": value,
                })
            except Exception:
                continue

        if not rows:
            continue

        df = pd.DataFrame(rows).sort_values("resi")

        fig.add_trace(
            go.Scatter(
                x=df["resi"],
                y=df["value"],
                mode="lines+markers",
                name=f"{protein} {metric}",
                text=df["label"],
                hovertemplate=(
                    "Residue: %{text}<br>"
                    "Centrality: %{y}<extra></extra>"
                ),
            )
        )

    fig.update_layout(
        height=700,
        width=1300,
        title=f"{protein}: Centrality Values Along Sequence",
        template="plotly_white",
        xaxis_title="Residue Index",
        yaxis_title="Centrality Value",
        font=dict(size=14),
    )

    fig.show()

def is_standard_residue(residue):
    standard_aa = {
        "ALA", "ARG", "ASN", "ASP", "CYS",
        "GLN", "GLU", "GLY", "HIS", "ILE",
        "LEU", "LYS", "MET", "PHE", "PRO",
        "SER", "THR", "TRP", "TYR", "VAL",
    }

    try:
        chain, resi, resn = residue
        return resn in standard_aa
    except Exception:
        return False