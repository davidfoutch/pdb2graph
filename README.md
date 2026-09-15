# PDB2Graph

## A Structural Reasoning Interface for PyMOL

![PDB2Graph icon](assets/pdb2graph_icon.png)

PDB2Graph is a PyMOL plugin for constructing, visualizing, and analyzing
protein structure networks (PSNs) directly from protein structures.

The plugin enables topology-aware exploration of:
- residue interaction networks,
- communication pathways,
- graph centralities,
- ligand-inclusive PSNs,
- and comparative structural analysis.

PDB2Graph is designed to support structure-constrained reasoning about
protein organization, communication topology, and ligand-mediated effects.

---

# Features

- Internal protein structure network (PSN) generation
- Protein-only and automatically detected ligand-inclusive graph construction
- Betweenness centrality visualization
- Edge betweenness communication pathway visualization
- Closeness, degree, and eigenvector centrality analysis
- Comparative PSN analysis between structures
- Interactive visualization directly inside PyMOL
- Sequence-centrality plotting
- Cached overlay rendering for rapid visualization reset

---

## Core Analysis Modes

### Protein Structure Networks

Generate residue interaction graphs directly from structures.

Protein-only mode contains standard amino-acid residues. Ligand-inclusive mode
automatically adds contacting non-polymer organic ligands as graph nodes while
excluding hydrogens, crystallographic waters, and non-organic ions. Detected
ligands are reported in the PyMOL console and displayed at their heavy-atom
centroids.

### Centrality Analysis

Visualize betweenness, closeness, degree, and eigenvector centrality.

### Communication Pathways

Highlight edge betweenness communication backbones.

### Comparative Topology

Compare graph organization between structures or ligand states.

### Pocket-Aware Visualization

Overlay CASTp pockets and communication topology.

---

# Quick Installation

## Requirements

- PyMOL
- Python 3.x

## Install PDB2Graph

1. [Download the installable `pdb2graph.zip` archive](https://raw.githubusercontent.com/AgenticGraphAI/pdb2graph/main/pdb2graph.zip).
2. Open PyMOL.
3. Go to:
   `Plugin → Plugin Manager → Install New Plugin`
4. Select the downloaded `pdb2graph.zip` file.
5. Follow prompts to complete installation.
6. Launch PDB2Graph from the Plugin menu.
7. If dependencies are missing, PDB2Graph will offer to install them automatically into PyMOL’s Python environment.
8. Restart PyMOL after dependency installation if prompted.

## Tutorial

Follow the [complete 1YOK protein-only tutorial](docs/1yok-tutorial.md) to
generate a PSN, calculate node and edge centralities, visualize the results,
and export the underlying CSV data.

Maintainers preparing an archived version should follow the
[`v1.0.0` release checklist](docs/release-checklist.md).

## Analysis settings and controls

PDB2Graph currently uses the following fixed graph-construction settings:

- PyMOL coordinate state 1
- chain A
- non-hydrogen atoms
- a 4.5 Å atom–atom contact cutoff
- one node per resolved standard amino-acid residue in protein-only mode
- optional non-polymer organic ligand nodes in ligand-inclusive mode

The centrality threshold accepts either a fraction (`0.15`) or, for edge
betweenness, a percentage greater than one (`15`). Values between zero and one
are recommended consistently across the interface. **Set as network** switches
node-centrality output from the cartoon mapping to the node-link view.
**Include ligand** selects the ligand-inclusive graph, and **Include edge
weights** scales displayed edge widths using heavy-atom contact multiplicity;
it does not make the NetworkX centrality calculations weighted.

CASTp visualization accepts a CASTp `.poc` file and either comma-separated
pocket IDs (`1,2,3`) or inclusive ranges (`1-4`). **Show common edges** adds
contacts shared by both structures to the pairwise-comparison display.

## Pairwise-comparison requirement

Pairwise edge comparison matches residues by PyMOL chain identifier and residue
number. It does not perform sequence alignment or establish residue
correspondence automatically. Before comparing two structures, use models with
corresponding chain IDs and residue numbering (renumber or otherwise prepare
the structures first when necessary). **Align + Space** superposes chain-A
C-alpha atoms for display, but it does not change the identifiers used to match
network edges.




---

# Example Workflow

1. Load a PDB structure into PyMOL
2. Generate a protein structure network
3. Compute graph centralities
4. Visualize top communication pathways
5. Compare multiple structures or ligand states

---

# Example Applications

- Identification of communication bottlenecks
- Comparison of apo vs holo network topology
- Visualization of ligand-mediated communication pathways
- Exploration of allosteric communication regions
- Structure-constrained reasoning about ligandable regions

---

# Design Philosophy

PDB2Graph treats protein structures as residue interaction networks and
provides topology-aware visualization directly inside PyMOL.

Rather than focusing solely on geometric structure, the plugin emphasizes:
- communication topology,
- graph organization,
- and interaction architecture.

---

# Planned Features

- PyVOL pocket support
- Pocket–pathway overlap analysis
- Communication corridor scoring
- Enhanced topology-aware reasoning workflows

---

# Citation

If you use PDB2Graph in your work, please use the metadata in
[`CITATION.cff`](CITATION.cff). A version-specific DOI will be added when the
first archived release is published.

---

# License

MIT License

---

# Author

David Foutch
AgenticGraphAI
