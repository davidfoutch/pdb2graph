import sys
from PyQt5.QtWidgets import QApplication, QFileDialog, QLineEdit, QScrollArea, QLabel, QDialog, QComboBox, \
QPushButton, QVBoxLayout, QHBoxLayout, QGridLayout, QGroupBox, QCheckBox, QProgressBar, QMessageBox, QToolTip
from PyQt5.QtGui import QIcon, QFont
from pymol import cmd
from pymol.Qt import QtWidgets
import os
import inspect
import importlib
import pandas as pd
from pathlib import Path

from .centrality import betweenness, closeness, degree, eigenvector
from .graph import psn_graph, edge_betweenness, psn_builder, psn_workflow
from .analysis import network_comparisons
from .visualization import plots, view
from .ui.themes import DEFAULT_THEME, GRAY_THEME, DARK_THEME, NEON_THEME

from .pockets.castp import (
    parse_castp_poc,
    make_selection_expression,
    make_single_pocket_script,
    dedupe_preserve_order,
    residue_sort_key,
    toggle_pocket_surfaces
)

script_path = inspect.currentframe().f_code.co_filename
plugin_path = os.path.dirname(os.path.abspath(script_path))
cwd = os.getcwd()

if cwd not in sys.path:
    sys.path.insert(0, cwd)
if plugin_path not in sys.path:
    sys.path.insert(0, plugin_path)

print("SCRIPT PATH:", script_path)
print("PLUGIN PATH:", plugin_path)
print("ui_layout exists:", os.path.exists(os.path.join(plugin_path, "ui_layout.py")))


PSN_STORE = {}

def check_dependencies():
    import sys
    import subprocess
    import importlib
    from pymol.Qt import QtWidgets

    required_packages = [
        "networkx",
        "pandas",
        "numpy",
        "scipy",
        "plotly",
        "matplotlib",
    ]

    missing = []

    for package in required_packages:
        try:
            importlib.import_module(package)
        except ImportError:
            missing.append(package)

    if not missing:
        return True

    reply = QtWidgets.QMessageBox.question(
        None,
        "Missing PDB2Graph Dependencies",
        "PDB2Graph requires the following missing packages:\n\n"
        + "\n".join(missing)
        + "\n\nInstall them into PyMOL's Python environment now?",
        QtWidgets.QMessageBox.Yes | QtWidgets.QMessageBox.No,
    )

    if reply != QtWidgets.QMessageBox.Yes:
        return False

    try:
        subprocess.check_call([
            sys.executable,
            "-m",
            "pip",
            "install",
            *missing,
        ])

        QtWidgets.QMessageBox.information(
            None,
            "PDB2Graph Dependencies Installed",
            "Dependencies installed successfully.\n\n"
            "Please restart PyMOL before launching PDB2Graph."
        )

        return False

    except Exception as e:
        QtWidgets.QMessageBox.critical(
            None,
            "Dependency Installation Failed",
            f"Could not install dependencies:\n\n{e}"
        )
        return False



class PDB2GraphDialog(QtWidgets.QDialog):
    def __init__(self):
        super(PDB2GraphDialog, self).__init__()
        self.setWindowTitle("PDB2Graph")

        icon_path = Path(__file__).parent / "assets" / "pdb2graph_icon.png"

        if icon_path.exists():
            self.setWindowIcon(QIcon(str(icon_path)))
        else:
            print(f"[PDB2Graph] Icon not found: {icon_path}")


        self.psn_store = PSN_STORE

        self.setWindowTitle('Python Graph Analysis App')

        # Initialize Protein List and GUI Elements
        self.protein_list = []
        self.update_dropdown()
        self.setup_ui()

    def ensure_centrality_store(self, protein):
        data = self.get_active_psn_data(protein)

        if data is None:
            print(f"[PDB2Graph] No active PSN data found for {protein}. Generate PSN first.")
            return None

        return data.setdefault("centralities", {})

    def setup_ui(self):

        self.setStyleSheet(DARK_THEME)

        # Create and setup all UI elements
        self.create_psn_group_box()
        self.create_display_group_box()
        self.create_centrality_group_box()
        self.create_surface_group_box()
        self.create_plot_group_box()
        self.create_compare_group_box()

        # Initialize the progress bar
        self.progress = QProgressBar(self)
        self.progress.setRange(0, 0)
        self.progress.hide()

        # Row 1: PSN + display controls
        top_layout = QHBoxLayout()
        top_layout.addWidget(self.psn_group)
        top_layout.addWidget(self.display_group)

        # Row 2: centrality + surface/pocket controls
        analysis_layout = QHBoxLayout()
        analysis_layout.addWidget(self.centrality_group)
        analysis_layout.addWidget(self.surface_group)

        # Main vertical layout
        main_layout = QVBoxLayout(self)
        main_layout.addLayout(top_layout)
        main_layout.addLayout(analysis_layout)
        main_layout.addWidget(self.plot_group)
        main_layout.addWidget(self.compare_group)
        main_layout.addWidget(self.progress)

        self.setLayout(main_layout)

        # Populate dropdowns
        self.update_dropdown()

    def create_psn_group_box(self):
        '''
        Group Box for generating protein structure network
        '''

        self.psn_group = QGroupBox('Generate Protein Structure Network:')
        self.psn_group.setStyleSheet("QGroupBox { font-size: 16pt; }")

        # Protein dropdown
        self.dropdown3 = QComboBox(self)

        # Generate PSN button
        self.net = QPushButton('Generate PSN Network', self)
        self.net.clicked.connect(self.create_graph_edges)

        # Refresh protein list button
        self.refresh_button = QPushButton('Refresh Protein List', self)
        self.refresh_button.clicked.connect(self.update_dropdown)


        # Vertical layout
        psn_layout = QVBoxLayout()

        psn_layout.addWidget(self.dropdown3)
        psn_layout.addWidget(self.net)
        psn_layout.addWidget(self.refresh_button)

        self.psn_group.setLayout(psn_layout)

    def create_display_group_box(self):
        '''
        GroupBox for selecting the appearance of the network visualization
        '''
        self.display_group = QGroupBox('Select Visualization:')
        self.display_group.setStyleSheet("QGroupBox { font-size: 16pt; }")

        grid_layout = QGridLayout()


        self.show_cartoon = QPushButton('Show as cartoon', self)
        self.show_cartoon.clicked.connect(self.show_as_cartoon)

        self.show_network = QPushButton('Show network view', self)
        self.show_network.clicked.connect(self.show_as_network)

        self.reset_psn = QPushButton('Restore PSN', self)
        self.reset_psn.clicked.connect(self.show_psn_overlay)

        self.reset_protein = QPushButton('Reset to protein', self)
        self.reset_protein.clicked.connect(self.show_as_protein)

        self.theme_dropdown = QComboBox(self)
        self.theme_dropdown.addItems(["Default", "Gray", "Dark", "Neon"])
        self.theme_dropdown.setCurrentText("Dark")
        self.theme_dropdown.currentTextChanged.connect(self.apply_theme)
        self.theme_dropdown.setToolTip("Select color theme.")

        self.include_ligand_checkbox = QCheckBox("Include ligand")
        self.include_ligand_checkbox.setChecked(False)
        self.include_ligand_checkbox.setToolTip(
            "Use the ligand-inclusive PSN cache when available."
        )

        self.include_edge_weights_checkbox = QCheckBox("Include edge weights")
        self.include_edge_weights_checkbox.setChecked(False)
        self.include_edge_weights_checkbox.setToolTip(
            "Scale PSN/EBC edge widths by residue-residue contact count."
        )

        grid_layout.addWidget(self.show_cartoon, 1, 0)
        grid_layout.addWidget(self.show_network, 2, 0)
        grid_layout.addWidget(self.reset_psn, 3, 0)
        grid_layout.addWidget(self.reset_protein, 4, 0)
        grid_layout.addWidget(self.theme_dropdown, 5, 0)
        grid_layout.addWidget(self.include_ligand_checkbox, 6, 0)
        grid_layout.addWidget(self.include_edge_weights_checkbox, 7, 0)

        self.display_group.setLayout(grid_layout)


    def create_centrality_group_box(self):
        '''
        GroupBox for selecting network centralities
        '''
        self.centrality_group = QGroupBox('Select a Network Centrality:')
        self.centrality_group.setStyleSheet("QGroupBox { font-size: 16pt; }")

        grid2_layout = QGridLayout()

        self.label = QLabel("Enter a decimal percentage:", self)
        self.input_field = QLineEdit(self)
        default_float_value = 0.4
        self.input_field.setText(f'{default_float_value}')

        self.checkbox_centr = QCheckBox('Set as network')

        self.button_bc = QPushButton('Betweenness centrality', self)
        self.button_bc.clicked.connect(self.button_bc_clicked)

        self.button_cc = QPushButton('Closeness centrality', self)
        self.button_cc.clicked.connect(self.button_cc_clicked)

        self.button_dc = QPushButton('Degree centrality', self)
        self.button_dc.clicked.connect(self.button_dc_clicked)

        self.button_ec = QPushButton('Eigenvector centrality', self)
        self.button_ec.clicked.connect(self.button_ec_clicked)

        self.button_ebc = QPushButton('Edge betweenness centrality', self)
        self.button_ebc.clicked.connect(self.button_ebc_clicked)

        self.button_bc.setToolTip("Betweenness centrality highlights residues that lie on many shortest paths through the network.")
        self.button_cc.setToolTip("Closeness centrality highlights residues with short average distance to all other residues.")
        self.button_dc.setToolTip("Degree centrality highlights residues with many direct contacts.")
        self.button_ec.setToolTip("Eigenvector centrality highlights residues connected to other important residues.")
        self.button_ebc.setToolTip("Edge betweenness highlights contacts that lie on many shortest paths.")

        grid2_layout.addWidget(self.label, 0, 0)
        grid2_layout.addWidget(self.input_field, 0, 1)
        grid2_layout.addWidget(self.button_bc, 1, 0)
        grid2_layout.addWidget(self.button_cc, 1, 1)
        grid2_layout.addWidget(self.button_dc, 2, 0)
        grid2_layout.addWidget(self.button_ec, 2, 1)
        grid2_layout.addWidget(self.button_ebc, 3, 0)
        grid2_layout.addWidget(self.checkbox_centr, 3, 1)
        self.centrality_group.setLayout(grid2_layout)

    def create_surface_group_box(self):
        '''
        GroupBox for CASTp pocket visualization
        '''
        self.surface_group = QGroupBox('CASTp Pocket Visualization:')
        self.surface_group.setStyleSheet("QGroupBox { font-size: 16pt; }")

        grid4_layout = QGridLayout()

        self.castp_file_path = None

        self.castp_load_button = QPushButton("Load CASTp .poc File", self)
        self.castp_load_button.clicked.connect(self.load_castp_file)

        self.castp_input = QLineEdit(self)
        self.castp_input.setPlaceholderText("Pocket IDs: 1,2,3 or 1-4")
        self.castp_input.setMinimumHeight(32)

        self.castp_show_button = QPushButton("Show CASTp Pockets", self)
        self.castp_show_button.clicked.connect(self.show_castp_pockets)
        self.toggle_surface_button = QPushButton("Toggle Pocket Surfaces", self)
        self.toggle_surface_button.setToolTip(
            "Show or hide CASTp pocket surfaces."
        )

        self.castp_load_button.setToolTip("Select a CASTp .poc file for pocket surface visualization.")
        self.castp_input.setToolTip("Enter pocket IDs from the CASTp file.")
        self.castp_show_button.setToolTip("Display selected CASTp pockets.")
        self.toggle_surface_button.clicked.connect(
            lambda: toggle_pocket_surfaces(self)
        )

        grid4_layout.addWidget(self.castp_load_button, 0, 0)
        grid4_layout.addWidget(self.castp_input, 1, 0)
        grid4_layout.addWidget(self.castp_show_button, 2, 0)
        grid4_layout.addWidget(self.toggle_surface_button, 3, 0)


        self.surface_group.setLayout(grid4_layout)

    def create_plot_group_box(self):
        '''
        Guide for customizing the visualization
        '''
        self.plot_group = QGroupBox("Analysis & Export Tools:")
        self.plot_group.setStyleSheet("QGroupBox { font-size: 16pt; }")
        plot_layout = QVBoxLayout()

        self.export_button = QPushButton("Download Data", self)
        self.export_button.clicked.connect(self.export_data_clicked)

        self.plot_button = QPushButton("Centrality plots", self)
        self.plot_button.clicked.connect(self.plot_centrality_clicked)

        self.sequence_plot_button = QPushButton("Sequence Plot", self)
        self.sequence_plot_button.clicked.connect(self.plot_sequence_clicked)

        self.progressBar = QProgressBar(self)
        self.progressBar.setRange(0, 100)
        self.progressBar.setValue(0)

        plot_layout.addWidget(self.export_button)
        plot_layout.addWidget(self.plot_button)
        plot_layout.addWidget(self.sequence_plot_button)
        plot_layout.addWidget(self.progressBar)
        self.plot_group.setLayout(plot_layout)

    def create_compare_group_box(self):
        '''
        Compares the set of edges between any two PSNs
        '''
        self.compare_group = QGroupBox("Comparing two PSNs:")
        self.compare_group.setStyleSheet("QGroupBox { font-size: 16pt; }")

        grid3_layout = QGridLayout()


        self.dropdown1 = QComboBox(self)
        self.dropdown2 = QComboBox(self)
        self.align_space_button = QPushButton('Align + Space', self)
        self.align_space_button.clicked.connect(self.align_and_space_clicked)

        self.prot1_button = QPushButton("Edges unique to protein 1 (blue)", self)
        self.prot1_button.clicked.connect(self.prot1_uniq_edges)

        self.prot2_button = QPushButton("Edges unique to protein 2 (purple)", self)
        self.prot2_button.clicked.connect(self.prot2_uniq_edges)

        self.comm_button = QPushButton("Show edge comparisons", self)
        self.comm_button.clicked.connect(self.common_edges)
        self.show_common_edges_checkbox = QCheckBox("Show common edges")
        self.show_common_edges_checkbox.setChecked(False)

        grid3_layout.addWidget(self.dropdown1, 0, 0)
        grid3_layout.addWidget(self.dropdown2, 0, 1)
        grid3_layout.addWidget(self.align_space_button, 0, 2)
        grid3_layout.addWidget(self.prot1_button, 1, 0)
        grid3_layout.addWidget(self.prot2_button, 1, 1)
        grid3_layout.addWidget(self.comm_button, 1, 2)
        grid3_layout.addWidget(self.show_common_edges_checkbox, 1, 3)
        self.compare_group.setLayout(grid3_layout)


        # Initialize the protein list
        self.protein_list = []


        # Set up the initial dropdown lists
        self.update_dropdown()

    def get_active_psn_mode(self):
        return (
            "ligand_inclusive"
            if self.include_ligand_checkbox.isChecked()
            else "protein_only"
        )

    def get_active_psn_data(self, protein):
        mode = self.get_active_psn_mode()

        if protein not in self.psn_store:
            return None

        return self.psn_store[protein].get(mode)

    def update_protein_list(self):

        if not all(hasattr(self, name) for name in ["dropdown1", "dropdown2", "dropdown3"]):
            return

        current1 = self.dropdown1.currentText()
        current2 = self.dropdown2.currentText()
        current3 = self.dropdown3.currentText()

        def is_primary_structure_object(o):
            excluded_patterns = [
                "_PSN",
                "_EBC",
                "_CASTp_pocket_",
                "_unique",
                "_comparison",
            ]

            return not any(pattern in o for pattern in excluded_patterns)

        new_protein_list = sorted([
            o for o in cmd.get_names("objects")
            if is_primary_structure_object(o)
        ])

        if new_protein_list != self.protein_list:
            self.protein_list = new_protein_list

            self.dropdown1.blockSignals(True)
            self.dropdown2.blockSignals(True)
            self.dropdown3.blockSignals(True)

            self.dropdown1.clear()
            self.dropdown2.clear()
            self.dropdown3.clear()

            self.dropdown1.addItems(self.protein_list)
            self.dropdown2.addItems(self.protein_list)
            self.dropdown3.addItems(self.protein_list)

            if current1 in self.protein_list:
                self.dropdown1.setCurrentText(current1)
            if current2 in self.protein_list:
                self.dropdown2.setCurrentText(current2)
            if current3 in self.protein_list:
                self.dropdown3.setCurrentText(current3)

            self.dropdown1.blockSignals(False)
            self.dropdown2.blockSignals(False)
            self.dropdown3.blockSignals(False)

            print(f"[PDB2Graph] Protein list updated: {self.protein_list}")

    def apply_theme(self, theme_name):
        if theme_name == "Default":
            self.setStyleSheet(DEFAULT_THEME)
        elif theme_name == "Gray":
            self.setStyleSheet(GRAY_THEME)
        elif theme_name == "Dark":
            self.setStyleSheet(DARK_THEME)
        elif theme_name == "Neon":
            self.setStyleSheet(NEON_THEME)

    def update_dropdown(self):
        self.update_protein_list()

    def align_and_space_clicked(self):
        protein1 = self.dropdown1.currentText().strip()
        protein2 = self.dropdown2.currentText().strip()

        if protein1 == protein2:
            print("[PDB2Graph] Cannot align a protein to itself. Please select two different proteins.")
            return

        cmd.remove(f"not chain A")
        sel1 = f"{protein1} and polymer and name CA"
        sel2 = f"{protein2} and polymer and name CA"

        if cmd.count_atoms(sel1) == 0:
            print(f"[PDB2Graph] No CA atoms found for {protein1}.")
            return

        if cmd.count_atoms(sel2) == 0:
            print(f"[PDB2Graph] No CA atoms found for {protein2}.")
            return

        cmd.matrix_reset(protein1)
        cmd.matrix_reset(protein2)

        cmd.super(sel2, sel1)

        offset = [50, 0, 0]
        cmd.translate(offset, protein2)

        for suffix in ["_PSN", "_EBC"]:
            obj = f"{protein2}{suffix}"
            if obj in cmd.get_names("objects"):
                cmd.translate(offset, obj)

        cmd.center(protein1)

    def create_graph_edges(self):
        psn_workflow.create_graph_edges(self)

    def show_as_cartoon(self):
        view.show_as_cartoon(self)

    def show_as_network(self):
        view.show_as_network(self)

    def show_psn_overlay(self):
        protein = self.dropdown3.currentText().strip()

        if not protein:
            print("[PDB2Graph] No protein selected.")
            return

        mode = self.get_active_psn_mode()

        use_weights = (
            hasattr(self, "include_edge_weights_checkbox")
            and self.include_edge_weights_checkbox.isChecked()
        )

        suffix = f"_PSN_{mode}"
        if use_weights:
            suffix += "_weighted"

        psn_obj = f"{protein}{suffix}"

        objects = cmd.get_names("objects")

        # Hide all cached PSN variants for this protein first
        psn_variants = [
            f"{protein}_PSN_protein_only",
            f"{protein}_PSN_protein_only_weighted",
            f"{protein}_PSN_ligand_inclusive",
            f"{protein}_PSN_ligand_inclusive_weighted",
        ]

        overlays_to_hide = [
            f"{protein}_EBC",
            *psn_variants,
        ]

        overlays_to_hide.extend([
            obj for obj in objects
            if obj.startswith(f"{protein}_unique")
            or obj.startswith(f"{protein}_comparison")
            or obj.startswith(f"{protein}_CASTp_pocket_")
        ])

        for obj in overlays_to_hide:
            if obj in objects:
                cmd.hide("everything", obj)

        cmd.unbond(
            f"{protein} and polymer and name CA",
            f"{protein} and polymer and name CA"
        )
        cmd.hide("sticks", f"{protein} and polymer and name CA")

        if psn_obj not in objects:
            print(f"[PDB2Graph] No cached PSN object found: {psn_obj}. Generate PSN first.")
            return

        cmd.enable(psn_obj)
        cmd.show("sticks", psn_obj)
        cmd.hide("spheres", psn_obj)

        cmd.rebuild()
        cmd.refresh()

        print(f"[PDB2Graph] Restored PSN overlay: {psn_obj}")

    def show_as_protein(self):
        view.clear_overlays_clicked(self)


    def load_castp_file(self):
        file_path, _ = QFileDialog.getOpenFileName(
            self,
            "Select CASTp .poc File",
            "",
            "CASTp Pocket Files (*.poc)"
        )

        if not file_path:
            return

        self.castp_file_path = file_path
        print(f"[PDB2Graph] Loaded CASTp file: {file_path}")

    def parse_pocket_id_input(self, text):
        pocket_ids = set()

        for part in text.replace(" ", "").split(","):
            if not part:
                continue

            if "-" in part:
                start, end = part.split("-")
                pocket_ids.update(range(int(start), int(end) + 1))
            else:
                pocket_ids.add(int(part))

        return sorted(pocket_ids)

    def show_castp_pockets(self):
        protein = self.dropdown3.currentText().strip()

        if not protein:
            print("[PDB2Graph] No protein selected.")
            return

        if not self.castp_file_path:
            print("[PDB2Graph] No CASTp .poc file loaded.")
            return

        pocket_text = self.castp_input.text().strip()

        if not pocket_text:
            print("[PDB2Graph] Enter pocket IDs, e.g. 1,2,3 or 1-4.")
            return

        text = Path(self.castp_file_path).read_text()
        pockets = parse_castp_poc(text)

        pocket_ids = self.parse_pocket_id_input(pocket_text)

        colors = ["yellow", "cyan", "orange", "magenta", "green", "marine"]

        for i, pocket_id in enumerate(pocket_ids):
            if pocket_id not in pockets:
                print(f"[PDB2Graph] Pocket {pocket_id} not found.")
                continue

            residues = dedupe_preserve_order(
                sorted(pockets[pocket_id], key=residue_sort_key)
            )

            pocket_name = f"{protein}_CASTp_pocket_{pocket_id}"
            color = colors[i % len(colors)]

            lines = make_single_pocket_script(
                residues=residues,
                object_name=protein,
                pocket_name=pocket_name,
                color=color,
                clean_display=False,
                zoom=False,
                make_surface_object=True,
            )

            for line in lines:
                line = line.strip()
                if line and not line.startswith("#"):
                    cmd.do(line)

            print(f"[PDB2Graph] Displayed CASTp pocket {pocket_id}")

#         cmd.hide("surface", f"{protein}_PSN")
#         cmd.hide("surface", f"{protein}_EBC")
        cmd.rebuild()


    def button_bc_clicked(self):
        top_percent = float(self.input_field.text())
        if not self.checkbox_centr.isChecked():
            betweenness.color_by_betw(self, self.dropdown3, top_percent)
        else:
            betweenness.size_by_betw(self, self.dropdown3, top_percent)

    def button_cc_clicked(self):
        top_percent = float(self.input_field.text())
        if not self.checkbox_centr.isChecked():
            closeness.color_by_close(self, self.dropdown3, top_percent)
        else:
            closeness.size_by_close(self, self.dropdown3, top_percent)

    def button_dc_clicked(self):
        top_percent = float(self.input_field.text())
        if not self.checkbox_centr.isChecked():
            degree.color_by_degree(self, self.dropdown3, top_percent)
        else:
            degree.size_by_degree(self, self.dropdown3, top_percent)

    def button_ec_clicked(self):
        top_percent = float(self.input_field.text())
        if not self.checkbox_centr.isChecked():
            eigenvector.color_by_eigen(self, self.dropdown3, top_percent)
        else:
            eigenvector.size_by_eigen(self, self.dropdown3, top_percent)

    def button_ebc_clicked(self):
        edge_betweenness.create_weighted_edges(self, self.dropdown3)

    def plot_centrality_clicked(self):
        protein = self.dropdown3.currentText().strip()

        data = self.get_active_psn_data(protein)

        if data is None:
            print(f"[PDB2Graph] No active PSN data for {protein}.")
            return

        centralities = data.get("centralities", {})

        if not centralities:
            print(f"[PDB2Graph] No centralities computed for {protein}.")
            return

        # For now, use eigenvector for Top-N if available
        top_n_centrality = "eigenvector" if "eigenvector" in centralities else list(centralities.keys())[0]

        plots.plot_top_n_all_centralities(self, protein, top_n=15)

        # Scatter: eigenvector vs betweenness if both exist
        if all(name in centralities for name in ["eigenvector", "betweenness", "closeness", "degree"]):
            plots.plot_centrality_scatter(self, protein)
        else:
            print("[PDB2Graph] Need eigenvector, betweenness, closeness, and degree for scatter multiplot.")

    def plot_sequence_clicked(self):
        protein = self.dropdown3.currentText()

        if not protein:
            print("[PDB2Graph] No protein selected.")
            return

        data = self.get_active_psn_data(protein)

        if data is None:
            print(f"[PDB2Graph] No active PSN data for {protein}.")
            return

        centralities = data.get("centralities", {})

        print("[PDB2Graph] Sequence plot centralities:", centralities.keys())

        if all(name in centralities for name in ["eigenvector", "betweenness", "closeness", "degree"]):
            plots.plot_all_centralities_sequence(self, protein)
        else:
            print("[PDB2Graph] Need eigenvector, betweenness, closeness, and degree for scatter multiplot.")

    def export_data_clicked(self):
        protein = self.dropdown3.currentText().strip()

        data = self.get_active_psn_data(protein)

        if data is None:
            print(f"[PDB2Graph] No active PSN data for {protein}.")
            return

        base_path, _ = QFileDialog.getSaveFileName(
            self,
            "Save Data (base name)",
            f"{protein}_data.csv",
            "CSV Files (*.csv)"
        )

        if not base_path:
            return

        base_dir = os.path.dirname(base_path)
        base_name = os.path.splitext(os.path.basename(base_path))[0]

        mode = self.get_active_psn_mode()

        # Export weighted dataframe
        if "wdf" in data:
            data["wdf"].to_csv(
                os.path.join(base_dir, f"{base_name}_{mode}_wdf.csv"),
                index=False
            )

        # Export unweighted dataframe
        if "udf" in data:
            data["udf"].to_csv(
                os.path.join(base_dir, f"{base_name}_{mode}_udf.csv"),
                index=False
            )

        # Export centralities
        centralities = data.get("centralities", {})

        for name, values in centralities.items():

            if isinstance(values, dict) and "values" in values:
                values = values["values"]

            df = pd.DataFrame(
                list(values.items()),
                columns=["Residue", name]
            )

            df.to_csv(
                os.path.join(base_dir, f"{base_name}_{mode}_{name}.csv"),
                index=False
            )

        print(f"[PDB2Graph] Exported {mode} data for {protein}")

    def prot1_uniq_edges(self):
        network_comparisons.edges_unique_to_protein1(
            self,
            self.dropdown1,
            self.dropdown2
        )

    def prot2_uniq_edges(self):
        network_comparisons.edges_unique_to_protein2(
            self,
            self.dropdown1,
            self.dropdown2
        )

    def common_edges(self):
        network_comparisons.show_edge_comparison(self, self.dropdown1, self.dropdown2)



def show_window():
    global window
    app = QApplication.instance()
    if not app:
        app = QApplication(sys.argv)

    window = PDB2GraphDialog()
    window.update_dropdown()
    window.setWindowTitle("PDB to Graph Plugin")
    window.resize(500, 400)
    window.setModal(False)          # make sure it is non-modal
    window.show()
    window.raise_()
    window.activateWindow()

_dialog = None

def launch_plugin():
    global _dialog

    if not check_dependencies():
        return

    if _dialog is None:
        _dialog = PDB2GraphDialog()

    _dialog.update_dropdown()   # <-- ADD THIS

    _dialog.setWindowTitle("PDB2Graph")
    _dialog.resize(500, 400)
    _dialog.setModal(False)

    _dialog.show()
    _dialog.raise_()
    _dialog.activateWindow()

if __name__ == "__main__":
    show_window()
