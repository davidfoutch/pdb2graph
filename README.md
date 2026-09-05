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

# Planned Features (v2.0)

- Pocket/cavity integration
- CASTp and PyVOL support
- Pocket–pathway overlap analysis
- Communication corridor scoring
- Enhanced topology-aware reasoning workflows

---

# Citation

If you use PDB2Graph in your work, please cite this repository.

---

# License

MIT License

---

# Author

David Foutch
AgenticGraphAI
