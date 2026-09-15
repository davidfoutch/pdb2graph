# PDB2Graph tutorial: protein-only analysis of 1YOK

This tutorial constructs a protein structure network (PSN) for chain A of the
LRH-1 structure 1YOK, maps eigenvector centrality onto the structure, displays
high-edge-betweenness contacts, and exports the underlying data.

## What this tutorial produces

- A protein-only PSN containing 236 residue nodes and 1,108 residue-contact edges
- Eigenvector centrality values for all 236 residues
- Edge-betweenness values for all 1,108 edges
- A structural view highlighting the top 15% of residues by eigenvector
  centrality and the top 3% of contacts by edge betweenness
- Weighted, unweighted, node-centrality, and edge-centrality CSV files

## 1. Install PDB2Graph

1. [Download `pdb2graph.zip`](https://raw.githubusercontent.com/AgenticGraphAI/pdb2graph/main/pdb2graph.zip).
2. Open PyMOL.
3. Select **Plugin > Plugin Manager > Install New Plugin**.
4. Select the downloaded `pdb2graph.zip` file and complete the installation.
5. If PDB2Graph offers to install missing Python dependencies, allow the
   installation and restart PyMOL when prompted.
6. Open PDB2Graph from the **Plugin** menu.

## 2. Load 1YOK

At the PyMOL command line, enter:

```pymol
fetch 1yok
```

PDB2Graph should list `1yok` in the protein selector. If it does not, click
**Refresh Protein List**.

## 3. Generate the protein-only network

1. Select `1yok` under **Generate Protein Structure Network**.
2. Leave **Include ligand** unchecked.
3. Leave **Include edge weights** unchecked.
4. Click **Generate PSN Network**.

For 1YOK, the PyMOL console should report:

```text
protein_only graph nodes: 236
protein_only graph edges: 1108
```

The graph is initially displayed over the cartoon structure.

![1YOK protein-only PSN over the cartoon structure](images/1yok-psn-cartoon-view.png)

## 4. Inspect the network representation

Click **Show network view**. PDB2Graph displays residues as spheres positioned
at their C-alpha coordinates and residue contacts as red edges.

![1YOK protein-only network view](images/1yok-psn-network-view.png)

Click **Show as cartoon** to return to the structural representation while
retaining the PSN overlay.

## 5. Calculate eigenvector centrality

1. Enter `0.15` in **Enter a decimal percentage**. The value is a fraction, so
   `0.15` means the top 15% of residues.
2. Leave **Set as network** unchecked.
3. Click **Eigenvector centrality**.

PDB2Graph calculates eigenvector centrality for every residue and maps the top
15% onto the cartoon in yellow. More strongly colored residues have higher
values within the selected subset.

![Top 15% eigenvector-central residues mapped onto 1YOK](images/1yok-eigenvector-cartoon-top15.png)

To see a node-link version instead, check **Set as network** and click
**Eigenvector centrality** again. The centrality values are loaded from cache;
the selected residues are shown as yellow nodes with centrality-scaled sizes.

![Top 15% eigenvector-central residues in network view](images/1yok-eigenvector-network-top15.png)

## 6. Display high-edge-betweenness contacts

1. Return to the cartoon centrality view by unchecking **Set as network** and
   clicking **Eigenvector centrality** if necessary.
2. Change the fraction to `0.03`.
3. Leave **Include edge weights** unchecked.
4. Click **Edge betweenness centrality**.

The full PSN overlay is hidden and the top 3% of edges by normalized edge
betweenness are retained in red. Edge thickness is scaled by edge-betweenness
value. This produces a combined node- and edge-centrality view.

![Top 15% eigenvector-central residues and top 3% edge-betweenness contacts](images/1yok-eigenvector15-ebc3-cartoon.png)

Centrality highlights are candidates for structural interpretation. They do
not, by themselves, establish physical communication or causality.

## 7. Export the analysis

1. Click **Download Data**.
2. Choose an output directory.
3. Use `1yok_tutorial.csv` as the base filename.

PDB2Graph writes four files:

| File | Contents | Expected data rows |
| --- | --- | ---: |
| `1yok_tutorial_protein_only_udf.csv` | Unweighted residue-contact edges | 1,108 |
| `1yok_tutorial_protein_only_wdf.csv` | Contact count and mean contact distance for each edge | 1,108 |
| `1yok_tutorial_protein_only_eigenvector.csv` | Eigenvector centrality by residue | 236 |
| `1yok_tutorial_protein_only_edge_betweenness.csv` | Normalized edge betweenness by residue pair | 1,108 |

## Graph definition used in this tutorial

- **Structure:** the first coordinate state of PyMOL object `1yok`
- **Chain:** chain A
- **Nodes:** resolved standard amino-acid residues
- **Contacts:** pairs of non-hydrogen atoms from different residues separated
  by no more than 4.5 angstroms
- **Unweighted edge:** present when at least one qualifying atom pair is found
- **Weight/Contacts:** number of qualifying heavy-atom pairs for the residue pair
- **AvgDist:** mean distance across those qualifying atom pairs
- **Display coordinate:** C-alpha coordinate of each protein residue

When **Include ligand** is selected, PDB2Graph automatically adds contacting
non-polymer organic residues to the graph. Hydrogens, solvent molecules, and
non-organic ions are excluded. Each detected ligand residue is represented as
one node and displayed at its heavy-atom centroid. The ligand participates in
the centrality calculation, so protein-residue centralities can differ from
their protein-only values. PDB2Graph reports the detected ligand identifiers in
the PyMOL console; for 1YOK, the detected ligand is `P6L`, chain A, residue 100.

`Weight` is contact multiplicity, not an energetic interaction strength.
Unresolved residues absent from the experimental model cannot appear as nodes.

## Comparing two structures

Pairwise edge comparison matches residues by chain identifier and residue
number; PDB2Graph does not calculate residue correspondence from a sequence or
structural alignment. Comparison structures must therefore use corresponding
chain IDs and residue numbering. The **Align + Space** control superposes the
chain-A C-alpha atoms for visualization, but it does not renumber residues or
alter the identifiers used for edge matching.

## Resetting the display

- **Restore PSN** restores the selected PSN overlay.
- **Reset to protein** removes PDB2Graph overlays and returns to the protein
  cartoon.
- If PyMOL begins rotating the structure automatically, enter `rock off` at
  the PyMOL command line.
