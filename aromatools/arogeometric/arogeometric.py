#!/usr/bin/python3
# -*- coding: utf-8 -*-

import math
import numpy as np
import pandas as pd
import networkx as nx
import plotly.graph_objects as go
from ase.data import covalent_radii, atomic_numbers, chemical_symbols


BANNER = r"""
======================================================================
                           AROGEOMETRIC
            Geometric Criteria for Aromaticity Evaluation
======================================================================

AroGeometric implements widely used geometric descriptors of aromaticity:

 • HOMA93 (Harmonic Oscillator Model of Aromaticity with experimental data)
 • HOMAc (Harmonic Oscillator Model of Aromaticity with computational data)
 • HOMER (excited-state aromaticity)

Capabilities:

 • Automatic ring detection from molecular geometry
 • Quantification of bond-length equalization (BLA)
 • Analysis of mono- and polycyclic systems
 • Graph-based ring identification
 • Interactive 3D visualization of rings

Geometric indices complement magnetic criteria by providing structural
evidence of electron delocalization in cyclic molecules.

----------------------------------------------------------------------
Developed by:

   Fernando Martínez-Villarino
   Joan Grèbol-Tomàs
   Pedro Salvador
   Mesías Orozco-Ic
   Eduard Matito
   Gabriel Merino

   Cinvestav – Mérida
   Centro de Investigación y de Estudios Avanzados del IPN

----------------------------------------------------------------------
Citation:

   Martínez-Villarino, F.; Grèbol-Tomàs, J.; Salvador, P.; Orozco-Ic, M.; Matito, E.; Merino, G.
   AromaTools 1.0, Cinvestav Mérida, Mérida, Mexico, 2025.

======================================================================
"""

R_opt = {'HOMA93': {'CC': 1.388, 'CN': 1.334, 'NN': 1.309, 'CO': 1.265},
         'HOMER':  {'CC': 1.437, 'CN': 1.39,  'NN': 1.375, 'CO': 1.379},
         'HOMAC':  {'CC': 1.392, 'CN': 1.333, 'NN': 1.318, 'CO': 1.315,
                    'SiSi': 2.163, 'CSi': 1.752}}

alpha = {'HOMA93': {'CC': 257.7,  'CN': 93.52,  'NN': 130.33, 'CO': 157.38},
         'HOMER':  {'CC': 950.74, 'CN': 506.43, 'NN': 187.36, 'CO': 164.96},
         'HOMAC':  {'CC': 153.37, 'CN': 111.83, 'NN': 98.99,  'CO': 335.16,
                    'SiSi': 325.6, 'CSi': 115.41}}


def build_graph(atoms, tol=0.45):
    G = nx.Graph()
    for idx, (sym, _, _, _) in enumerate(atoms):
        G.add_node(idx, element=sym)
    for i in range(len(atoms)):
        sym1, x1, y1, z1 = atoms[i]
        r1 = covalent_radii[atomic_numbers[sym1]]
        for j in range(i + 1, len(atoms)):
            sym2, x2, y2, z2 = atoms[j]
            r2 = covalent_radii[atomic_numbers[sym2]]
            dist = math.sqrt((x1 - x2)**2 + (y1 - y2)**2 + (z1 - z2)**2)
            if dist <= r1 + r2 + tol:
                bond_type = ''.join(sorted([sym1, sym2]))
                G.add_edge(i, j, length=dist, bond_type=bond_type)
    return G


def find_rings(G, max_size=8):
    rings = set()
    sizes = tuple(range(3, max_size + 1))

    def canon_ring(path):
        seq1 = list(path)
        seq2 = list(reversed(path))
        def normalize(seq):
            m = min(seq)
            i = seq.index(m)
            return tuple(seq[i:] + seq[:i])
        return min(normalize(seq1), normalize(seq2))

    def dfs(path, depth):
        if depth > max_size:
            return
        current = path[-1]
        for neighbor in G.neighbors(current):
            if neighbor == path[0] and len(path) in sizes:
                rings.add(canon_ring(path))
            elif neighbor not in path:
                dfs(path + [neighbor], depth + 1)

    for start in G.nodes():
        dfs([start], 1)

    return [list(r) for r in rings]


def find_equivalent_rings(symbols, coords, rings, tol=0.01):
    """
    Group the rings that are equivalent by symmetry.

    Two rings are equivalent when a symmetry operation of the molecule (any rotation, reflection
    or inversion of its point group) maps the atoms of one onto the atoms of the other. Their
    bond lengths, and therefore their geometric indices, are then the same.

    symbols, coords: ALL the atoms of the molecule (hydrogens included), as in the file.
    rings: list of rings, each one a list of indices of those atoms.
    Returns (orbits, point_group): the orbits are lists of positions in 'rings' (starting at 0, in
    ascending order), the first one of each list being the representative ring.
    """
    n = len(rings)
    singletons = [[i] for i in range(n)]
    try:
        from pymatgen.core import Molecule
        from pymatgen.symmetry.analyzer import PointGroupAnalyzer
        coords = np.asarray(coords, float)
        mol = Molecule(list(symbols), coords)
        pga = PointGroupAnalyzer(mol, tolerance=tol)
        point_group = str(getattr(pga, "sch_symbol", "unknown"))
        center = mol.center_of_mass
        rotations = [np.array(op.rotation_matrix, float) for op in pga.get_symmetry_operations()]
    except Exception:
        return singletons, "unknown"

    perms = []
    for R in rotations:
        moved = (coords - center) @ R.T + center
        perm = []
        for pos, sym in zip(moved, symbols):
            d = np.linalg.norm(coords - pos, axis=1)
            j = int(np.argmin(d))
            if d[j] > max(tol, 1e-3) or symbols[j] != sym:
                perm = None
                break
            perm.append(j)
        if perm is not None:
            perms.append(perm)

    ring_sets = [frozenset(int(i) for i in r) for r in rings]
    orbits, seen = [], set()
    for i, ring in enumerate(ring_sets):
        if i in seen:
            continue
        orbit = [j for j, other in enumerate(ring_sets)
                 if any(frozenset(perm[a] for a in ring) == other for perm in perms)]
        orbit = sorted(set(orbit) | {i})
        seen.update(orbit)
        orbits.append(orbit)
    return orbits, point_group


def _join_numbers(numbers):
    """[1, 2, 3] -> '1, 2 and 3'"""
    labels = [str(k) for k in numbers]
    return labels[0] if len(labels) == 1 else ", ".join(labels[:-1]) + " and " + labels[-1]


def report_equivalent_rings(elements, df_atoms, rings, atom_to_node):
    """Print which of the rings are equivalent by symmetry (the indices are still computed for all)."""
    if len(rings) < 2:
        return
    node_to_atom = {node: number - 1 for number, node in atom_to_node.items()}
    full_rings = [[node_to_atom[a] for a in ring] for ring in rings]
    coords = df_atoms[["X", "Y", "Z"]].to_numpy(float)
    orbits, point_group = find_equivalent_rings(elements, coords, full_rings)
    if all(len(o) == 1 for o in orbits):
        return
    print(f"\nSymmetry: point group {point_group}; {len(orbits)} different ring type(s) for {len(rings)} ring(s).")
    for orbit in orbits:
        if len(orbit) > 1:
            print(f"Ring {orbit[0] + 1} is equivalent by symmetry to ring(s) "
                  f"{_join_numbers([j + 1 for j in orbit[1:]])}; their indices are the same.")


def order_ring_nodes(G, ring):
    ordered = [ring[0]]
    used = set(ordered)
    while len(ordered) < len(ring):
        current = ordered[-1]
        for neighbor in G.neighbors(current):
            if neighbor in ring and neighbor not in used:
                ordered.append(neighbor)
                used.add(neighbor)
                break
        else:
            raise ValueError(f"Could not consistently order ring nodes: {ring}")
    return ordered


def parse_manual_ring(text, elements, G, atom_to_node):
    """Ring typed by the user: atom numbers (1 = first atom of the file, hydrogens included), in the
    order of the ring, separated by spaces or commas. Returns the ring as nodes of the graph G, which
    has no hydrogens. Raises ValueError with a message for the user if the ring is not valid."""
    try:
        numbers = [int(t) for t in text.replace(",", " ").split()]
    except ValueError:
        raise ValueError("The ring must be a list of atom numbers separated by spaces, for example: 1 2 3 4 5 6")
    if len(numbers) < 3:
        raise ValueError("A ring needs at least 3 atoms.")
    if len(set(numbers)) != len(numbers):
        raise ValueError("An atom appears more than once in the ring.")
    nodes = []
    for n in numbers:
        if n < 1 or n > len(elements):
            raise ValueError(f"Atom {n} does not exist (the file has {len(elements)} atoms).")
        if n not in atom_to_node:
            raise ValueError(f"Atom {n} is a hydrogen; hydrogens are not part of the rings.")
        nodes.append(atom_to_node[n])
    for k in range(len(nodes)):
        a, b = nodes[k], nodes[(k + 1) % len(nodes)]
        if not G.has_edge(a, b):
            na, nb = numbers[k], numbers[(k + 1) % len(numbers)]
            print(f"[!] Atoms {na} ({elements[na - 1]}) and {nb} ({elements[nb - 1]}) are not bonded; "
                  f"check the order of the ring.")
    return nodes


def compute_index(G, atoms, index_type, rings=None):
    # rings: rings given by the user, already ordered (nodes of G); if None they are detected.
    manual = rings is not None
    if not manual:
        rings = find_rings(G)
    ring_data = []
    bond_rows = []
    coords = {i: (x, y, z) for i, (_, x, y, z) in enumerate(atoms)}
    symbols = {i: sym for i, (sym, _, _, _) in enumerate(atoms)}

    if index_type == "HOMA":
        sub_indices = ["HOMA93", "HOMAC"]
    elif index_type == "HOMER":
        sub_indices = ["HOMER"]
    else:
        raise ValueError("Invalid index_type. Choose 'HOMA' or 'HOMER'.")

    for idx, ring in enumerate(rings, start=1):
        ordered_ring = list(ring) if manual else order_ring_nodes(G, ring)
        ring_atoms = ordered_ring + [ordered_ring[0]]
        distances = []
        bond_info = []
        completo = True

        for i in range(len(ring)):
            a1, a2 = ring_atoms[i], ring_atoms[i + 1]
            if a1 not in coords or a2 not in coords:
                completo = False
                break
            x1, y1, z1 = coords[a1]
            x2, y2, z2 = coords[a2]
            sym1, sym2 = symbols[a1], symbols[a2]
            dist = math.sqrt((x1 - x2)**2 + (y1 - y2)**2 + (z1 - z2)**2)
            bond_type = ''.join(sorted([sym1, sym2]))
            bond_info.append({"type": bond_type, "length": dist})
            distances.append(dist)

        if not completo or len(distances) != len(ring):
            continue

        for b in bond_info:
            bond_rows.append({
                "Ring": idx,
                "Type_Bond": b["type"],
                "Length (Å)": round(b["length"], 4)
            })

        row = {"Ring": f"Ring {idx}", "Bonds": [round(d, 4) for d in distances]}

        for sub_index in sub_indices:
            contribs = []
            for b in bond_info:
                bt = b["type"]
                if bt in R_opt[sub_index]:
                    contribs.append(alpha[sub_index][bt] * (b["length"] - R_opt[sub_index][bt])**2)
                else:
                    print(f"[!] Bond type {bt} not supported for {sub_index}")
            if contribs:
                row[sub_index] = round(1.0 - sum(contribs) / len(contribs), 4)

        if len(distances) >= 3:
            n = len(distances)
            bla = sum(abs(distances[i] - distances[(i + 1) % n]) for i in range(n)) / n
            row["BLA"] = round(bla, 4)

        ring_data.append(row)

    df_main = pd.DataFrame(ring_data)
    df_main.index += 1
    df_bonds = pd.DataFrame(bond_rows)
    df_bonds.index += 1
    ring_indices = [
        (i, row.get("HOMAC", row.get("HOMA93", row.get("HOMER", 0.0))))
        for i, row in enumerate(ring_data)
    ]

    return rings, ring_indices, df_main, df_bonds


def get_3Dgraph(G, atoms, rings, ring_indices):
    if not isinstance(ring_indices, dict):
        ring_indices = dict(ring_indices)

    node_xyz = [(x, y, z) for _, x, y, z in atoms]
    symbols = [atoms[i][0] for i in range(len(atoms))]

    x_edges, y_edges, z_edges = [], [], []
    for u, v in G.edges():
        x_edges += [node_xyz[u][0], node_xyz[v][0], None]
        y_edges += [node_xyz[u][1], node_xyz[v][1], None]
        z_edges += [node_xyz[u][2], node_xyz[v][2], None]

    node_trace = go.Scatter3d(
        x=[c[0] for c in node_xyz],
        y=[c[1] for c in node_xyz],
        z=[c[2] for c in node_xyz],
        mode='markers+text',
        text=symbols,
        textposition='top center',
        marker=dict(size=5, color='lightblue'),
        name="Atoms"
    )
    edge_trace = go.Scatter3d(
        x=x_edges, y=y_edges, z=z_edges,
        mode='lines',
        line=dict(width=2, color='gray'),
        name="Bonds"
    )

    cx_list, cy_list, cz_list = [], [], []
    value_labels, ring_labels = [], []

    for i, ring in enumerate(rings):
        ring_coords = [node_xyz[a] for a in ring]
        cx = sum(c[0] for c in ring_coords) / len(ring_coords)
        cy = sum(c[1] for c in ring_coords) / len(ring_coords)
        cz = sum(c[2] for c in ring_coords) / len(ring_coords)
        cx_list.append(cx)
        cy_list.append(cy)
        cz_list.append(cz)
        value = ring_indices.get(i)
        value_labels.append(f"{value:.3f}" if value is not None else "")
        ring_labels.append(f"Ring {i + 1}")

    value_trace = go.Scatter3d(
        x=cx_list, y=cy_list, z=cz_list,
        mode='text',
        text=value_labels,
        textfont=dict(size=10, color='red'),
        textposition='middle center',
        name="Indices"
    )
    label_trace = go.Scatter3d(
        x=cx_list, y=cy_list, z=cz_list,
        mode='text',
        text=ring_labels,
        textfont=dict(size=12, color='black'),
        textposition='top center',
        hoverinfo='none',
        showlegend=False
    )

    fig = go.Figure(data=[edge_trace, node_trace, value_trace, label_trace])
    fig.update_layout(
        margin=dict(l=0, r=0, b=0, t=30),
        showlegend=False,
        scene=dict(
            xaxis=dict(visible=False),
            yaxis=dict(visible=False),
            zaxis=dict(visible=False)
        )
    )
    return fig


def extract_atoms_from_output(fileout):
    atoms = []
    with open(fileout, 'r') as f:
        lines = f.readlines()

    if fileout.endswith(".xyz"):
        for line in lines[2:]:
            parts = line.strip().split()
            if len(parts) == 4:
                symbol = parts[0]
                x, y, z = map(float, parts[1:])
                atoms.append((symbol, x, y, z))
    elif any("Entering Gaussian System" in line for line in lines):
        # Gaussian prints the "Standard orientation" unless the job used symmetry=None (nosymm): then
        # only the "Input orientation" is printed ("Z-Matrix orientation" for a Z-matrix input).
        # The distances, and so the indices, are the same in all of them.
        for title in ("Standard orientation", "Input orientation", "Z-Matrix orientation"):
            if any(title in line for line in lines):
                break
        for i in range(len(lines) - 5):
            if title in lines[i]:
                atoms = []
                j = i + 5
                while "---" not in lines[j]:
                    parts = lines[j].split()
                    symbol = chemical_symbols[int(parts[1])]
                    x, y, z = map(float, parts[3:6])
                    atoms.append((symbol, x, y, z))
                    j += 1
    elif any("O   R   C   A" in line for line in lines):
        start = False
        for line in lines:
            if "CARTESIAN COORDINATES (ANGSTROEM)" in line:
                atoms = []
                start = True
                continue
            if start:
                if "---" in line or not line.strip():
                    # The dashes under the title come before the atoms: they do not end the block.
                    if atoms:
                        start = False
                    continue
                parts = line.strip().split()
                if len(parts) == 4:
                    symbol = parts[0]
                    x, y, z = map(float, parts[1:])
                    atoms.append((symbol, x, y, z))

    return pd.DataFrame(atoms, columns=["Element", "X", "Y", "Z"])


def main():
    print(BANNER)

    fileout = input("Output file (Gaussian or ORCA): ").strip()
    index_type = input("Index type [HOMA/HOMER]: ").strip().upper()

    while True:
        answer = input("Would you like to insert the ring sequence? [yes/no]: ").strip().lower()
        if answer in ("yes", "y", "si", "sí"):
            manual_ring = True
            break
        if answer in ("no", "n", ""):
            manual_ring = False
            break
        print("Please answer yes or no.")
    ring_text = input("Ring sequence (atom numbers in order, separated by spaces): ") if manual_ring else None

    df_atoms = extract_atoms_from_output(fileout)
    elements = list(df_atoms["Element"])
    atoms_list = [
        (row.Element, row.X, row.Y, row.Z)
        for row in df_atoms.itertuples(index=False)
        if row.Element != 'H'
    ]
    # atom number of the file (starting at 1) -> node of the graph, which has no hydrogens
    atom_to_node = {}
    for number, element in enumerate(elements, start=1):
        if element != 'H':
            atom_to_node[number] = len(atom_to_node)

    G = build_graph(atoms_list)

    manual_rings = None
    if manual_ring:
        while True:
            try:
                manual_rings = [parse_manual_ring(ring_text, elements, G, atom_to_node)]
                break
            except ValueError as e:
                print(f"ERROR: {e}")
                ring_text = input("Ring sequence (atom numbers in order, separated by spaces): ")

    rings, ring_indices, df_main, df_bonds = compute_index(G, atoms_list, index_type, rings=manual_rings)

    if index_type == "HOMA":
        cols = [c for c in ["Ring", "HOMA93", "HOMAC", "BLA"] if c in df_main.columns]
    else:
        cols = [c for c in ["Ring", "HOMER", "BLA"] if c in df_main.columns]

    print("\n" + "=" * 50)
    print(df_main[cols].to_string())
    print("\n" + "=" * 50)
    print(df_bonds.to_string())
    if manual_rings is None:
        report_equivalent_rings(elements, df_atoms, rings, atom_to_node)

    base = fileout.rsplit(".", 1)[0]
    df_main[cols].to_csv(f"{base}_indices.csv", index=False)
    df_bonds.to_csv(f"{base}_bonds.csv", index=False)
    print(f"\nSaved: {base}_indices.csv")
    print(f"Saved: {base}_bonds.csv")

    show = input("\nShow 3D visualization? [y/n]: ").strip().lower()
    if show == 'y':
        fig = get_3Dgraph(G, atoms_list, rings, dict(ring_indices))
        fig.show()


if __name__ == "__main__":
    main()

