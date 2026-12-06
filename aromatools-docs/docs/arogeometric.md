# AroGeometric

AroGeometric is the AromaTools module for evaluating aromaticity using **geometric descriptors** derived from molecular structure.

The module provides an automated workflow for detecting molecular rings, evaluating bond-length equalization, and computing aromaticity indices commonly used in computational chemistry.

---

## Overview

AroGeometric automatically:

- Detects molecular rings
- Detects the rings that are equivalent by symmetry
- Constructs the molecular graph
- Computes bond distances
- Evaluates geometric aromaticity indices
- Generates tables with bond-length information
- Saves results as CSV files
- Produces graphical representations of cyclic systems

Only the molecular geometry is required as input. The geometric indices are defined for rings, so open chains are not supported.

Supported file formats:

- Gaussian output files (`.log`)
- ORCA output files (`.out`)
- XYZ files (`.xyz`)

---

## Implemented indices

The following geometric descriptors are implemented:

- HOMA93: harmonic oscillator model of aromaticity (HOMA) with the original, experimental parameters
- HOMAc: HOMA reparameterized with aromatic and antiaromatic reference systems
- HOMER: HOMA reparameterized for the lowest triplet excited state (T₁)
- BLA: bond-length alternation

These indices quantify aromaticity through the degree of bond-length equalization in cyclic systems.

---

## Quick start

AroGeometric runs directly from the terminal; no scripting is required.

### Run the program

```bash
arogeometric
```

Or, if you are working directly with the script:

```bash
python3 arogeometric.py
```

### Provide the required inputs

The program prompts for the following information:

```
Output file (Gaussian or ORCA): benzene.log
Index type [HOMA/HOMER]: HOMA
Would you like to insert the ring sequence? [yes/no]: no
```

| Input | Description |
|-------|-------------|
| Output file | Path to your Gaussian (`.log`), ORCA (`.out`), or XYZ (`.xyz`) file |
| Index type | `HOMA` for the ground state (S₀) or `HOMER` for the lowest triplet state (T₁) |
| Ring sequence | `no` to detect all the rings automatically, or `yes` to give a ring yourself (see [Choosing the ring manually](#choosing-the-ring-manually)) |

### Choosing the ring manually

By default, AroGeometric detects all the rings of up to 8 atoms. If you answer `yes` to *Would you like to insert the ring sequence?*, the program asks for the ring on the next line and computes the indices **only for that ring**:

```
Would you like to insert the ring sequence? [yes/no]: yes
Ring sequence (atom numbers in order, separated by spaces): 1 2 6 10 7 3
```

- The atoms are numbered as in the file, starting at **1**, with the hydrogens included in the count (so the numbers are the ones you see in the Gaussian/ORCA output or in the `.xyz` file, which in ORCA are one more than its own labels, because ORCA starts at 0).
- Write the atoms **in the order in which they are bonded around the ring**. The closing bond (last atom to first) is added automatically. Spaces or commas can separate the numbers, and the direction and the starting atom do not matter.
- The ring needs at least 3 atoms, without repeated atoms and without hydrogens. If something is wrong, the program explains the problem and asks again.
- If two consecutive atoms are not bonded, the program shows a warning (usually the order is wrong), but the calculation continues with the distances between them.
- This option is useful for large systems, for a specific ring of a fused system, or for rings of more than 8 atoms, which are not detected automatically.

### Results

After the calculation, the results are printed to the screen and saved automatically as CSV files in the same folder as the input file:

```
benzene_indices.csv
benzene_bonds.csv
```

When the rings are detected automatically, the program also reports the rings that are equivalent by symmetry (see below). The program then asks whether you want to open the interactive 3D visualization:

```
Show 3D visualization? [y/n]:
```

### Rings equivalent by symmetry

In symmetric molecules, several rings are the same ring repeated by a symmetry operation. After the tables, AroGeometric finds the point group of the molecule and tells you which rings are equivalent, so you do not have to compare their rows one by one. For coronene, for example:

```
Symmetry: point group D6h; 2 different ring type(s) for 7 ring(s).
Ring 1 is equivalent by symmetry to ring(s) 2, 3, 4, 5 and 6; their indices are the same.
```

Two rings are equivalent when a symmetry operation of the molecule (rotation, reflection or inversion) maps the atoms of one onto the atoms of the other, hydrogens included. The detection uses a tolerance of 0.01 Å, so it requires a geometry that is symmetric within that tolerance: in a slightly distorted structure the rings are not grouped, and nothing is printed. The indices of all the rings are always calculated and saved; the message is only informative. It is not shown when there is a single ring, when no ring is equivalent to another, or when you give the ring manually.

---

## Workflow

The module follows these steps:

1. Read the molecular geometry from the input file.
2. Build the molecular graph based on covalent radii.
3. Detect rings (up to 8-membered).
4. Compute bond distances.
5. Evaluate aromaticity indices.
6. Print and save the results.
7. Find the rings that are equivalent by symmetry (automatic detection of rings only).
8. Generate the visualization (optional).

---

## Theoretical background

### HOMA index

The harmonic oscillator model of aromaticity (HOMA) index is defined as:

$$
HOMA = 1 - \frac{1}{n}\sum_{i=1}^{n} \alpha (R_i - R_{opt})^2
$$

where:

- $n$ is the number of bonds
- $R_i$ is the length of bond $i$
- $R_{opt}$ is the optimal aromatic bond length
- $\alpha$ is a normalization constant

HOMA values close to 1 indicate aromatic character, values near 0 correspond to non-aromatic systems, and negative values indicate antiaromaticity.

### BLA index

Bond-length alternation is computed as the average of the absolute differences between the lengths of consecutive bonds of the ring:

$$
BLA = \frac{1}{n}\sum_{i=1}^{n} \left| R_i - R_{i+1} \right|, \qquad R_{n+1} \equiv R_1
$$

where $n$ is the number of bonds of the ring. BLA is zero when all the bonds have the same length and increases with the degree of bond alternation. Because it is built from consecutive differences, it does not depend on which bond is numbered first.

---

### Parameter sets

**HOMA93 parameters**

| Bond | Ropt (Å) | α (Å⁻²) |
|------|----------|---------|
| CC   | 1.388    | 257.70  |
| CN   | 1.334    | 93.52   |
| NN   | 1.309    | 130.33  |
| CO   | 1.265    | 157.38  |

Reference: [HOMA article](https://www.sciencedirect.com/science/article/pii/S0040403901941759)

**HOMAc parameters (ground state S₀)**

| Bond | Ropt (Å) | α (Å⁻²) |
|------|----------|---------|
| CC   | 1.392    | 153.37  |
| CN   | 1.333    | 111.83  |
| NN   | 1.318    | 98.99   |
| CO   | 1.315    | 335.16  |

Reference: [HOMAc article](https://pubs.acs.org/doi/full/10.1021/acs.joc.4c02475)

**HOMER parameters (excited state T₁)**

| Bond | Ropt (Å) | α (Å⁻²) |
|------|----------|---------|
| CC   | 1.437    | 950.74  |
| CN   | 1.390    | 506.43  |
| NN   | 1.375    | 187.36  |
| CO   | 1.379    | 164.96  |

Reference: [HOMER article](https://pubs.rsc.org/en/content/articlehtml/2023/cp/d3cp00842h)

---

## Output

### Aromaticity indices

Printed to the screen and saved as `<filename>_indices.csv`.

| Column | Description |
|--------|-------------|
| Ring | Ring identifier |
| HOMA93 | HOMA index with experimental parameters |
| HOMAc | HOMA index with computational parameters |
| HOMER | HOMER index (only when `index_type="HOMER"`) |
| BLA | Bond-length alternation |

HOMA93 and HOMAc are both reported when `index_type="HOMA"`. Only HOMER is reported when `index_type="HOMER"`.


### Bond lengths

Printed to the screen and saved as `<filename>_bonds.csv`.

| Column | Description |
|--------|-------------|
| Ring | Ring identifier |
| Type_Bond | Bond type (e.g., CC, CN, CO) |
| Length (Å) | Bond length in ångströms |


### Graphical output

If the 3D visualization is requested, an interactive plot opens in your web browser, showing:

- Molecular connectivity
- Detected rings with their index values
- Ring labels

