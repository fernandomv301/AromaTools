import os
import re
import shutil
import subprocess
from math import comb

import numpy as np

from .amg_read_input import read_input
from .amg_write_inputs import _parse_memory_gb

BOHR2ANG = 0.529177210903

_SYMBOLS = (
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr "
    "Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm "
    "Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No "
    "Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og"
).split()

_COVALENT_RADII = [
    0.31, 0.28, 1.28, 0.96, 0.84, 0.76, 0.71, 0.66, 0.57, 0.58, 1.66, 1.41, 1.21, 1.11, 1.07, 1.05,
    1.02, 1.06, 2.03, 1.76, 1.70, 1.60, 1.53, 1.39, 1.39, 1.32, 1.26, 1.24, 1.32, 1.22, 1.22, 1.20,
    1.19, 1.20, 1.20, 1.16, 2.20, 1.95, 1.90, 1.75, 1.64, 1.54, 1.47, 1.46, 1.42, 1.39, 1.45, 1.44,
    1.42, 1.39, 1.39, 1.38, 1.39, 1.40, 2.44, 2.15, 2.07, 2.04, 2.03, 2.01, 1.99, 1.98, 1.98, 1.96,
    1.94, 1.92, 1.92, 1.89, 1.90, 1.87, 1.87, 1.75, 1.70, 1.62, 1.51, 1.44, 1.41, 1.36, 1.36, 1.32,
    1.45, 1.46, 1.48, 1.40, 1.50, 1.50,
]

_GAUSSIAN_CARTESIAN = {
    2: [(2, 0, 0), (0, 2, 0), (0, 0, 2), (1, 1, 0), (1, 0, 1), (0, 1, 1)],
    3: [(3, 0, 0), (0, 3, 0), (0, 0, 3), (1, 2, 0), (2, 1, 0), (2, 0, 1), (1, 0, 2), (0, 1, 2),
        (0, 2, 1), (1, 1, 1)],
}

_FCHK_HEADER = re.compile(r"^\S.{39}\s{3}[IRCHL]\s")

_REQUIRED = (
    "Atomic numbers",
    "Multiplicity",
    "Number of basis functions",
    "Current cartesian coordinates",
    "Shell types",
    "Number of primitives per shell",
    "Shell to atom map",
    "Primitive exponents",
    "Contraction coefficients",
    "Total SCF Density",
)

_PERTURBED = "Magnetic Field P1 (GIAO)"

_BLOCK_KEYS = {"SPACING", "MARGIN", "MAGNETIC_FIELD", "FCHK_FILE"}

_REFERENCES = """\
The current density was computed with the GIMIC method. Please cite:
  J. Juselius, D. Sundholm, J. Gauss, J. Chem. Phys. 2004, 121, 3952.
  H. Fliegl, S. Taubert, O. Lehtonen, D. Sundholm, Phys. Chem. Chem. Phys. 2011, 13, 20500.
  D. Sundholm, H. Fliegl, R. J. F. Berger, WIREs Comput. Mol. Sci. 2016, 6, 639."""

_OPEN_SHELL_REFERENCE = """\
  S. Taubert, D. Sundholm, J. Juselius, J. Chem. Phys. 2011, 134, 054123."""


def _settings():
    cfg = read_input()
    general = cfg.get("general", {})
    block = cfg.get("JVEC", {})

    program = str(general.get("PROGRAM") or "GAUSSIAN").strip().upper()
    if not program.startswith("G"):
        raise SystemExit("ERROR: BEGIN_JVEC is only available with PROGRAM GAUSSIAN.")

    unknown = sorted(set(block) - _BLOCK_KEYS)
    if unknown:
        print(f"[WARNING] Unknown keys in BEGIN_JVEC were ignored: {', '.join(unknown)}")

    try:
        spacing = float(block.get("SPACING", 0.25))
        margin = float(block.get("MARGIN", 4.0))
        raw_field = block.get("MAGNETIC_FIELD", [0.0, 0.0, 1.0])
        if isinstance(raw_field, str):
            raw_field = raw_field.replace(",", " ").split()
        field = np.array([float(v) for v in raw_field], dtype=float)
    except (TypeError, ValueError):
        raise SystemExit("ERROR: check SPACING, MARGIN and MAGNETIC_FIELD Bx By Bz in BEGIN_JVEC.")

    if spacing <= 0 or margin <= 0:
        raise SystemExit("ERROR: SPACING and MARGIN must be positive (in angstrom).")
    if field.shape != (3,) or np.linalg.norm(field) == 0:
        raise SystemExit("ERROR: MAGNETIC_FIELD needs three components, for example 0 0 1.")

    fchk = block.get("FCHK_FILE")

    return {
        "general": general,
        "name": str(general.get("NAME_MOLECULE") or "molecule"),
        "spacing": spacing,
        "margin": margin,
        "field": field / np.linalg.norm(field),
        "fchk": str(fchk) if fchk else None,
    }


def _orient(path):
    from ase import io
    from pymatgen.core import Molecule
    from pymatgen.symmetry.analyzer import PointGroupAnalyzer

    from .get_grid import _snap_vertical_mirror, orient_molecule

    original = io.read(path, index=-1).get_positions()
    atoms, coords, _, _ = orient_molecule(path, margin=0.0)
    species = atoms.get_chemical_symbols()
    analyzer = PointGroupAnalyzer(Molecule(species, coords), tolerance=1e-3)
    coords, _ = _snap_vertical_mirror(coords, analyzer)
    coords = np.array(coords, dtype=float)

    before = original - original.mean(axis=0)
    after = coords - coords.mean(axis=0)
    if np.linalg.matrix_rank(before, tol=1e-3) == 3:
        if np.linalg.det(np.linalg.lstsq(before, after, rcond=None)[0]) < 0:
            coords[:, 2] *= -1

    return species, coords


def write_xyz(path, species, coords):
    with open(path, "w", encoding="utf-8") as f:
        f.write(f"{len(species)}\n")
        f.write("Oriented molecule (angstrom)\n")
        for symbol, (x, y, z) in zip(species, coords):
            f.write(f"{symbol:<2s} {x:14.8f} {y:14.8f} {z:14.8f}\n")


def _radius_bohr(symbol):
    index = _SYMBOLS.index(symbol) if symbol in _SYMBOLS else len(_COVALENT_RADII)
    radius = _COVALENT_RADII[index] if index < len(_COVALENT_RADII) else 1.5
    return radius / BOHR2ANG


def write_cml(path, species, coords_bohr, title):
    bonds = []
    for i in range(len(species)):
        for j in range(i + 1, len(species)):
            distance = np.linalg.norm(coords_bohr[i] - coords_bohr[j])
            if distance <= 1.15 * (_radius_bohr(species[i]) + _radius_bohr(species[j])):
                bonds.append((i + 1, j + 1))

    safe = title.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    with open(path, "w", encoding="utf-8") as f:
        f.write('<?xml version="1.0" encoding="UTF-8"?>\n')
        f.write('<molecule xmlns="http://www.xml-cml.org/schema" id="mol">\n')
        f.write(f"  <name>{safe}</name>\n")
        f.write('  <atomArray units3="bohr">\n')
        for index, (symbol, (x, y, z)) in enumerate(zip(species, coords_bohr), start=1):
            f.write(f'    <atom id="a{index}" elementType="{symbol}" x3="{x:.10f}" y3="{y:.10f}" z3="{z:.10f}"/>\n')
        f.write("  </atomArray>\n")
        if bonds:
            f.write("  <bondArray>\n")
            for i, j in bonds:
                f.write(f'    <bond atomRefs2="a{i} a{j}" order="1"/>\n')
            f.write("  </bondArray>\n")
        f.write("</molecule>\n")


def run():
    settings = _settings()
    general = settings["general"]
    name = settings["name"]

    molecule = str(general.get("MOLECULAR_COORDINATES") or "")
    if not os.path.isfile(molecule):
        raise SystemExit(f"ERROR: MOLECULAR_COORDINATES file not found: '{molecule}'")

    route = str(general.get("KEYWORD_LINE") or "").strip()
    if not route:
        raise SystemExit("ERROR: KEYWORD_LINE is empty.")
    if not route.startswith("#"):
        route = f"# {route}"
    charge = int(general.get("CHARGE", 0) or 0)
    multiplicity = int(general.get("MULTIPLICITY", 1) or 1)
    procs = int(general.get("PROCS") or general.get("NPROC") or general.get("NPROCS") or 1)
    memory = _parse_memory_gb(general.get("MEMORY_GB") or general.get("MEMORY"), default=16)

    basis = ""
    if re.search(r"\bgen(ecp)?\b", route, re.IGNORECASE):
        with open("basis.txt", "r", encoding="utf-8") as f:
            basis = f.read().strip("\n")

    species, coords = _orient(molecule)

    xyz = f"{name}_oriented.xyz"
    cml = f"{name}_oriented.cml"
    inp = f"{name}_jvec.inp"
    write_xyz(xyz, species, coords)
    write_cml(cml, species, coords / BOHR2ANG, name)

    with open(inp, "w", encoding="utf-8") as f:
        if procs > 1:
            f.write(f"%NProcShared={procs}\n")
        f.write(f"%MEM={memory}GB\n")
        f.write(f"%chk={name}_jvec.chk\n")
        f.write(f"{route}\n\n")
        f.write("Generated by aromagnetic\n\n")
        f.write(f"{charge} {multiplicity}\n")
        for symbol, (x, y, z) in zip(species, coords):
            f.write(f"{symbol:<2s} {x:14.8f} {y:14.8f} {z:14.8f}\n")
        f.write("\n")
        if basis:
            f.write(f"{basis}\n\n")

    print("\n=== CURRENT DENSITY (BEGIN_JVEC) ===")
    print(f"Gaussian input      : {inp}")
    print(f"Route               : {route}")
    print(f"Oriented molecule   : {xyz} (angstrom), {cml} (bohr)")
    print("\nNext steps:")
    print(f"  1. Run Gaussian with {inp}")
    print(f"  2. formchk {name}_jvec.chk {name}_jvec.fchk")
    print("  3. amg get")


def read_fchk(path):
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        lines = f.read().splitlines()

    data = {}
    i = 2
    while i < len(lines):
        line = lines[i]
        i += 1
        if not _FCHK_HEADER.match(line):
            continue
        name = line[:40].strip()
        kind = line[43]
        if "N=" in line[44:]:
            if kind not in "IR":
                continue
            count = int(line.split("N=")[1])
            values = []
            while len(values) < count and i < len(lines):
                values.extend(lines[i].split())
                i += 1
            if len(values) != count:
                raise SystemExit(f"ERROR: {path} is incomplete (section '{name}').")
            data[name] = np.array(values, dtype=float)
        else:
            tokens = line[44:].split()
            if tokens:
                data[name] = tokens[-1]

    missing = [key for key in _REQUIRED if key not in data]
    if missing:
        raise SystemExit(f"ERROR: {path} does not contain: {', '.join(missing)}")
    if _PERTURBED not in data:
        raise SystemExit(
            f"ERROR: {path} has no '{_PERTURBED}'.\n"
            "Add NMR Int=NoBasisTransform IOp(10/33=2) Symmetry=None to KEYWORD_LINE and run Gaussian again."
        )
    return data


def _powers(l):
    return [(lx, ly, l - lx - ly) for lx in range(l, -1, -1) for ly in range(l - lx, -1, -1)]


def _double_factorial(n):
    result = 1
    while n > 1:
        result *= n
        n -= 2
    return result


def _solid_harmonic(l, m):
    am = abs(m)
    shift = 0.0 if m >= 0 else 0.5
    last = int(np.floor(am / 2.0 - shift)) + shift
    polynomial = {}
    for t in range((l - am) // 2 + 1):
        for u in range(t + 1):
            v = shift
            while v <= last + 1e-9:
                coefficient = (
                    (-1) ** (t + int(round(v - shift)))
                    * 0.25 ** t
                    * comb(l, t)
                    * comb(l - t, am + t)
                    * comb(t, u)
                    * comb(am, int(round(2 * v)))
                )
                y_power = int(round(2 * (u + v)))
                key = (2 * t + am - y_power, y_power, l - 2 * t - am)
                polynomial[key] = polynomial.get(key, 0.0) + coefficient
                v += 1.0
    return polynomial


def _spherical_block(l):
    powers = _powers(l)
    orders = [0]
    for m in range(1, l + 1):
        orders += [m, -m]

    overlap = np.zeros((len(powers), len(powers)))
    for a, first in enumerate(powers):
        for b, second in enumerate(powers):
            total = [first[k] + second[k] for k in range(3)]
            if all(value % 2 == 0 for value in total):
                overlap[a, b] = np.prod([_double_factorial(value - 1) for value in total])

    block = np.zeros((len(powers), len(orders)))
    for column, m in enumerate(orders):
        vector = np.zeros(len(powers))
        for key, coefficient in _solid_harmonic(l, m).items():
            vector[powers.index(key)] += coefficient
        block[:, column] = vector / np.sqrt(vector @ overlap @ vector)
    return block


def _cartesian_block(l):
    powers = _powers(l)
    if l <= 1:
        return np.eye(len(powers))
    if l not in _GAUSSIAN_CARTESIAN:
        raise SystemExit("ERROR: Cartesian functions beyond f are not supported. Use 5D 7F 9G.")
    gaussian = _GAUSSIAN_CARTESIAN[l]
    block = np.zeros((len(powers), len(gaussian)))
    for row, power in enumerate(powers):
        norm = np.prod([_double_factorial(2 * n - 1) for n in power])
        block[row, gaussian.index(power)] = 1.0 / np.sqrt(norm)
    return block


def build_basis(fchk):
    coords = fchk["Current cartesian coordinates"].reshape(-1, 3)
    types = fchk["Shell types"].astype(int)
    primitives = fchk["Number of primitives per shell"].astype(int)
    atom_of_shell = fchk["Shell to atom map"].astype(int) - 1
    exponents = fchk["Primitive exponents"]
    contraction = fchk["Contraction coefficients"]
    contraction_p = fchk.get("P(S=P) Contraction coefficients")
    size = int(fchk["Number of basis functions"])
    start = np.concatenate([[0], np.cumsum(primitives)])

    pieces = []
    column = 0
    for shell, kind in enumerate(types):
        atom = atom_of_shell[shell]
        span = slice(start[shell], start[shell + 1])
        a, d = exponents[span], contraction[span]
        if kind == -1:
            pieces.append((atom, 0, a, d, column, False))
            pieces.append((atom, 1, a, contraction_p[span], column + 1, False))
            column += 4
        elif kind < -1:
            l = -kind
            if l > 4:
                raise SystemExit("ERROR: functions beyond g are not supported.")
            pieces.append((atom, l, a, d, column, True))
            column += 2 * l + 1
        else:
            pieces.append((atom, kind, a, d, column, False))
            column += (kind + 1) * (kind + 2) // 2
    if column != size:
        raise SystemExit("ERROR: the basis set in the fchk file could not be interpreted.")

    rows = sum(len(_powers(piece[1])) for piece in pieces)
    transform = np.zeros((rows, size))
    shells = []
    row = 0
    for atom, l, a, d, column, spherical in pieces:
        block = _spherical_block(l) if spherical else _cartesian_block(l)
        transform[row:row + block.shape[0], column:column + block.shape[1]] = block
        row += block.shape[0]

        norm = (2 * a / np.pi) ** 0.75 * (4 * a) ** (l / 2.0)
        pair = a[:, None] + a[None, :]
        weights = d * norm
        self_overlap = (np.outer(weights, weights) * (np.pi / pair) ** 1.5 / (2 * pair) ** l).sum()
        shells.append((coords[atom], l, a, weights / np.sqrt(self_overlap)))

    return shells, transform


def _unpack_lower(values, size):
    matrix = np.zeros((size, size))
    matrix[np.tril_indices(size)] = values
    return matrix


def build_densities(fchk, transform, field):
    size = transform.shape[1]
    triangle = size * (size + 1) // 2

    lower = _unpack_lower(fchk["Total SCF Density"], size)
    density = lower + lower.T - np.diag(np.diag(lower))

    if fchk[_PERTURBED].size != 3 * triangle:
        raise SystemExit("ERROR: unexpected size of the perturbed density matrices in the fchk file.")
    perturbed = np.zeros((size, size))
    for component, strength in zip(fchk[_PERTURBED].reshape(3, triangle), field):
        lower = _unpack_lower(component, size)
        perturbed += strength * (lower - lower.T)

    return (
        transform @ density @ transform.T,
        2.0 * (transform @ perturbed @ transform.T),
    )


def _evaluate_basis(shells, points, size):
    count = points.shape[0]
    values = np.empty((count, size))
    gradient = np.empty((3, count, size))
    column = 0
    for center, l, exponents, weights in shells:
        d = points - center
        gaussians = np.exp(-(d ** 2).sum(axis=1)[:, None] * exponents[None, :])
        radial = gaussians @ weights
        slope = gaussians @ (-2.0 * exponents * weights)
        powers = [[np.ones(count)] for _ in range(3)]
        for axis in range(3):
            for _ in range(l):
                powers[axis].append(powers[axis][-1] * d[:, axis])
        for power in _powers(l):
            angular = powers[0][power[0]] * powers[1][power[1]] * powers[2][power[2]]
            values[:, column] = angular * radial
            for axis in range(3):
                derivative = angular * d[:, axis] * slope
                if power[axis]:
                    lowered = list(power)
                    lowered[axis] -= 1
                    derivative = derivative + power[axis] * radial * (
                        powers[0][lowered[0]] * powers[1][lowered[1]] * powers[2][lowered[2]]
                    )
                gradient[axis, :, column] = derivative
            column += 1
    return values, gradient


def current_density(shells, density, perturbed, field, points):
    centers = np.array([center for center, l, _, _ in shells for _ in _powers(l)])
    size = centers.shape[0]
    chunk = max(128, min(4000, 4_000_000 // size))
    current = np.empty((points.shape[0], 3))

    for first in range(0, points.shape[0], chunk):
        r = points[first:first + chunk]
        values, gradient = _evaluate_basis(shells, r, size)

        contracted = values @ density
        weight = contracted * values
        moment = r * weight.sum(axis=1)[:, None] - weight @ centers
        total = np.cross(field, moment)

        lever = np.cross(r, field)
        response = values @ perturbed - contracted * (lever @ centers.T)
        for axis in range(3):
            if np.any(lever[:, axis]):
                response += lever[:, axis, None] * ((values * centers[:, axis]) @ density)

        for axis in range(3):
            total[:, axis] += (response * gradient[axis]).sum(axis=1)

        current[first:first + chunk] = -0.5 * total

    return current


def make_grid(coords, margin, spacing):
    low = coords.min(axis=0) - margin
    high = coords.max(axis=0) + margin
    half = np.ceil(0.5 * (high - low) / spacing - 1e-9).astype(int)
    origin = 0.5 * (low + high) - half * spacing
    return origin, 2 * half + 1


def grid_points(origin, counts, spacing):
    axes = [origin[k] + np.arange(counts[k]) * spacing for k in range(3)]
    iz, iy, ix = np.meshgrid(*[np.arange(counts[k]) for k in (2, 1, 0)], indexing="ij")
    return np.stack([axes[0][ix], axes[1][iy], axes[2][iz]], axis=-1).reshape(-1, 3)


def write_vti(path, origin, counts, spacing, vectors):
    extent = f"0 {counts[0] - 1} 0 {counts[1] - 1} 0 {counts[2] - 1}"
    start = " ".join(f"{v:.12f}" for v in origin)
    step = " ".join(f"{spacing:.12f}" for _ in range(3))
    with open(path, "w", encoding="utf-8") as f:
        f.write('<?xml version="1.0"?>\n')
        f.write('<VTKFile type="ImageData" version="0.1" byte_order="LittleEndian">\n')
        f.write(f'<ImageData WholeExtent="{extent}" Origin="{start}" Spacing="{step}">\n')
        f.write(f'<Piece Extent="{extent}">\n')
        f.write('<PointData Vectors="vectors">\n')
        f.write('<DataArray Name="vectors" type="Float64" NumberOfComponents="3" Format="ascii">\n')
        np.savetxt(f, vectors, fmt="%13.6E")
        f.write("</DataArray>\n</PointData>\n</Piece>\n</ImageData>\n</VTKFile>\n")


def _locate_fchk(settings):
    path = settings["fchk"] or f"{settings['name']}_jvec.fchk"
    stem = os.path.splitext(path)[0]

    for output in (stem + ".out", stem + ".log"):
        if os.path.isfile(output):
            with open(output, "rb") as f:
                f.seek(0, os.SEEK_END)
                f.seek(max(0, f.tell() - 4096))
                if b"Normal termination" not in f.read():
                    raise SystemExit(f"ERROR: {output} did not finish with 'Normal termination'.")
            break

    checkpoint = stem + ".chk"
    outdated = os.path.isfile(path) and os.path.isfile(checkpoint) and os.path.getmtime(checkpoint) > os.path.getmtime(path)
    if os.path.isfile(checkpoint) and (outdated or not os.path.isfile(path)) and shutil.which("formchk"):
        print(f"[info] Converting {checkpoint} with formchk")
        subprocess.run(["formchk", checkpoint, path], check=True)

    if os.path.isfile(path):
        return path

    raise SystemExit(
        f"ERROR: {path} not found.\n"
        f"Run Gaussian and then: formchk {checkpoint} {path}"
    )


def get():
    settings = _settings()
    path = _locate_fchk(settings)
    fchk = read_fchk(path)

    shells, transform = build_basis(fchk)
    density, perturbed = build_densities(fchk, transform, settings["field"])

    coords = fchk["Current cartesian coordinates"].reshape(-1, 3)
    species = [_SYMBOLS[int(z) - 1] for z in fchk["Atomic numbers"]]
    open_shell = "Spin SCF Density" in fchk
    spacing = settings["spacing"] / BOHR2ANG
    origin, counts = make_grid(coords, settings["margin"] / BOHR2ANG, spacing)
    points = grid_points(origin, counts, spacing)

    print("\n=== CURRENT DENSITY (BEGIN_JVEC) ===")
    print(f"Wavefunction file   : {path}")
    print(f"Shell type          : {'open shell (total current)' if open_shell else 'closed shell'}")
    print(f"Atoms / functions   : {len(species)} / {transform.shape[0]} Cartesian")
    print(f"Magnetic field      : {' '.join(f'{v:.3f}' for v in settings['field'])}")
    print(f"Grid points         : {counts[0]} x {counts[1]} x {counts[2]} = {points.shape[0]}")
    print(f"Grid spacing        : {spacing:.6f} bohr ({settings['spacing']} angstrom)")

    current = current_density(shells, density, perturbed, settings["field"], points)

    cml = f"{settings['name']}_oriented.cml"
    write_vti("jvec.vti", origin, counts, spacing, current)
    write_cml(cml, species, coords, settings["name"])

    print("Written             : jvec.vti (grid in bohr)")
    print(f"Written             : {cml} (bohr)")
    print()
    print(_REFERENCES)
    if open_shell:
        print(_OPEN_SHELL_REFERENCE)
