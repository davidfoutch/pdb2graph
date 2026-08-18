import re
from pymol import cmd

from collections import defaultdict

from typing import (
    Dict,
    Iterable,
    List,
    Sequence,
    Set,
    Tuple,
)

Residue = Tuple[str, str, str]
PocketMap = Dict[int, Set[Residue]]

def parse_castp_poc(text: str) -> PocketMap:
    """Parse CASTp .poc ATOM/HETATM records and group residues by pocket ID."""
    pockets: PocketMap = defaultdict(set)

    for line in text.splitlines():
        if not (line.startswith("ATOM") or line.startswith("HETATM")):
            continue

        parts = line.split()
        if len(parts) < 12 or parts[-1].upper() != "POC":
            continue

        try:
            pocket_id = int(parts[-2])
            resn = parts[3]
            chain = parts[4]
            resi = parts[5]
        except (ValueError, IndexError):
            continue

        pockets[pocket_id].add((chain, resi, resn))

    return dict(pockets)

def make_selection_expression(residues, object_name, restrict_chain="A"):

    grouped = defaultdict(list)

    for chain, resi, _resn in sorted(residues, key=residue_sort_key):

        if restrict_chain is not None and chain != restrict_chain:
            continue

        grouped[chain].append(resi)

    selections = []

    for chain, resis in grouped.items():

        unique_resis = []
        seen = set()

        for r in resis:
            if r not in seen:
                unique_resis.append(r)
                seen.add(r)

        resi_expr = "+".join(unique_resis)

        if chain:
            selections.append(
                f"(model {object_name} and chain {chain} and resi {resi_expr})"
            )
        else:
            selections.append(
                f"(model {object_name} and resi {resi_expr})"
            )

    if not selections:
        print(f"[PDB2Graph] No pocket residues found for chain {restrict_chain}.")
        return "none"

    return " or ".join(selections)

def make_single_pocket_script(
    residues: Sequence[Residue],
    object_name: str,
    pocket_name: str,
    color: str = "orange",
    clean_display: bool = True,
    zoom: bool = True,
    make_surface_object: bool = False,
) -> List[str]:
    """
    Make PyMOL commands for one pocket.

    Important: this does NOT create duplicate PyMOL objects by default.
    It only creates selections on the original protein object, matching the
    manual workflow that does not interfere with PDB2Graph edge selections.
    """
    pocket_selection = make_selection_expression(residues, object_name)
    surface_obj = f"{pocket_name}_surface"

    lines = [
        f"# Pocket visualization for {object_name}: {pocket_name}",
        f"select {pocket_name}, {pocket_selection}",
        "",
    ]

    if clean_display:
        lines.extend([
            "# Clean display",
            f"hide everything, {object_name}",
            f"show cartoon, {object_name}",
            f"color gray70, {object_name}",
            f"show sticks, {object_name} and organic",
            f"color cyan, {object_name} and organic",
            "",
        ])

    lines.extend([
        "# Pocket lining residues",
        f"show sticks, {pocket_name}",
        f"show spheres, name CA and {pocket_name}",
        f"color {color}, {pocket_name}",
        f"set sphere_scale, 0.45, name CA and {pocket_name}",
        "",
    ])

    if make_surface_object:
        lines.extend([
            "# Optional separate residue-surface object for this pocket only",
            "# WARNING: this duplicates atoms and may interfere with PDB2Graph selections.",
            f"delete {surface_obj}",
            f"create {surface_obj}, {pocket_name}",
            f"hide everything, {surface_obj}",
            f"show surface, {surface_obj}",
            f"color {color}, {surface_obj}",
            f"set transparency, 0.55, {surface_obj}",
            "",
        ])
    else:
        lines.extend([
            "# Surface on original protein selection only; no duplicate atoms/objects",
            f"show surface, {pocket_name}",
            f"color {color}, {pocket_name}",
            f"set transparency, 0.55, {pocket_name}",
            "",
        ])

    if zoom:
        lines.extend(["orient", f"zoom {pocket_name}, 12", ""])

    return lines

def dedupe_preserve_order(residues: Iterable[Residue]) -> List[Residue]:
    seen = set()
    out: List[Residue] = []
    for chain, resi, resn in residues:
        key = (chain, resi, resn)
        if key not in seen:
            out.append((chain, resi, resn))
            seen.add(key)
    return out

def residue_sort_key(residue: Residue):
    chain, resi, resn = residue
    m = re.match(r"^(\d+)([A-Za-z]?)$", resi)
    if m:
        return (chain, int(m.group(1)), m.group(2), resn)
    return (chain, 10**9, resi, resn)

def print_chain_a_pocket_summary(pocket_dict, object_name):

    print(f"\n[PDB2Graph] Chain A pocket summary for {object_name}")
    print("-" * 50)

    chain_a_count = 0

    for pocket_name, residues in pocket_dict.items():

        chain_a_residues = [
            r for r in residues
            if r[0] == "A"
        ]

        if not chain_a_residues:
            continue

        unique_resis = sorted(
            set(r[1] for r in chain_a_residues)
        )

        print(
            f"{pocket_name} | "
            f"{len(unique_resis)} residues"
        )

        chain_a_count += 1

    print("-" * 50)
    print(f"Total Chain A pockets: {chain_a_count}\n")

def toggle_pocket_surfaces(self):
    """
    Toggle visibility of CASTp/pocket surface objects without altering
    PSN, EBC, unique-edge, cartoon, or centrality visualization state.
    """

    # Adjust these patterns to match your actual CASTp object names
    surface_patterns = [
        "_CASTp",
        "_pocket",
        "_surface",
        "pocket_"
    ]

    surface_objects = []

    for obj in cmd.get_names("objects"):
        if any(pattern in obj for pattern in surface_patterns):
            surface_objects.append(obj)

    if not surface_objects:
        print("[PDB2Graph] No pocket/surface objects found.")
        return

    any_visible = False

    for obj in surface_objects:
        if cmd.get_object_list(f"visible and {obj}"):
            any_visible = True
            break

    if any_visible:
        for obj in surface_objects:
            cmd.hide("everything", obj)
        print(f"[PDB2Graph] Pocket surfaces hidden: {len(surface_objects)} object(s).")
    else:
        for obj in surface_objects:
            cmd.show("surface", obj)
            cmd.set("transparency", 0.45, obj)
        print(f"[PDB2Graph] Pocket surfaces shown: {len(surface_objects)} object(s).")

    cmd.rebuild()
    cmd.refresh()
