# Methods and references

AromaTools brings together methodologies that were developed by different research groups. This page lists each method implemented in the program together with the work in which it was proposed. **If you use a method through AromaTools, please cite AromaTools and the works of the methods you used.**

Numbers in brackets refer to the [reference list](#reference-list) at the end of this page.

---

## AroGeometric

| Method | Description | References |
|--------|-------------|------------|
| HOMA93 | Harmonic oscillator model of aromaticity, based on bond-length equalization | [1,2,3] |
| HOMAc | HOMA reparameterized with aromatic **and antiaromatic** reference systems | [4] |
| HOMER | HOMA reparameterized for the excited state (T₁) | [5] |
| BLA | Bond-length alternation: difference between the lengths of consecutive bonds of the ring | [6] |

---

## AroMagnetic

| Method | Description | References |
|--------|-------------|------------|
| NICS | Nucleus-independent chemical shift, calculated with ghost atoms | [7,8] |
| NICS-scan | NICS profiles along the axis perpendicular to the ring | [9] |
| INICS | Integral of the NICS profile along the normal to the ring, independent of the height of the probe | [10,11] |
| NICS-XY-scan | NICS probes placed along the X (and Y) axis, to identify local and global ring currents in multi-ring systems | [12] |
| Predi-XY | Automated generation of NICS-XY-scans for polycyclic aromatic systems using an additivity scheme. AroMagnetic uses its ring-path construction and calculates the NICS quantum chemically | [13] |
| Induced magnetic field (B<sup>ind</sup>) | Graphical representation of the induced magnetic field under an external field | [14] |
| NICS isosurfaces (ICSS) | Iso-chemical shielding surfaces: surfaces of constant NICS, which show the shielding and deshielding regions in three dimensions | [56] |
| σ and π contributions to B<sup>ind</sup> | Separation of the σ and π contributions to the induced magnetic field | [15] |
| Ring current strength | Integration of the shielding tensor along a profile of dummy atoms, using the Ampère–Maxwell law | [16] |
| Operations between grids | Addition and subtraction of scalar fields (`amg add`, `amg sub`); for example, the difference between the pseudo-π and the true π contributions to B<sup>ind</sup><sub>z</sub> | [45] |
| Molecular orbital decomposition | Partition of the shielding tensor (and, therefore, of B<sup>ind</sup>, NICS, INICS and the ring current strength) into the contributions of groups of canonical molecular orbitals, with the natural chemical shielding analysis of NBO6 (Gaussian only) | [43,44] |
| Pseudo-π model | π-electron magnetic response from a hydrogen-atom model of the carbon framework; its use for ring current strengths is described in [45] | [17,45] |

!!! note
    The induced magnetic field is evaluated from the shielding tensor [18] obtained with Gaussian [19] or ORCA [20,21,22], which are the programs that perform the magnetic calculations, using gauge-including atomic orbitals (GIAO) [46,47,48].

### Methods under development

| Method | Description | References |
|--------|-------------|------------|
| NICS2BC | Bond currents obtained from NICS values; it is planned for a future version of AroMagnetic | [49] |

### Support in the implementation

The following are not aromaticity descriptors, but they are part of how AroMagnetic works. The detection of the rings that are equivalent by symmetry (`UNIQUE_RINGS`) uses the point-group analysis of pymatgen [55], and the molecular geometries are handled with ASE [54].

---

## AroElectronic

AroElectronic **does not reimplement the electronic indices**. It imports from [ESIpy](https://github.com/jgrebol/ESIpy) the functions needed to build the atomic overlap matrices and to compute the indices (`ESI`, the wavefunction reader and the reader of AIMAll files), and adds the AromaTools workflow around them: the `INPUT.txt` file, the detection of rings, the selection of indices and partitions, and the output files. The values obtained with AroElectronic are therefore those of ESIpy [23], and the works in which the indices and partitions were introduced must be cited.

### Indices

| Method | Description | References |
|--------|-------------|------------|
| Delocalization index (DI) | Number of electron pairs shared between two atoms; the basis of the electronic indices | [24,40] |
| Iring | Multicenter bond index of a ring | [25] |
| MCI | Multicenter index (sum of Iring over the permutations of the ring atoms) | [26] |
| PDI | Para-delocalization index (six-membered rings) | [27] |
| FLU | Aromatic fluctuation index | [28] |
| AV1245 | Average of the four-center indices of atoms 1-2-4-5 of the ring, for large rings | [29] |
| AV<sub>min</sub> | Minimum of the four-center indices of atoms 1-2-4-5 of the ring | [39] |
| BOA | Bond-order alternation, the electronic counterpart of BLA (uses the DI instead of the bond length) | [6] |

### Atomic partitions

| `PARTITION` | References |
|-------------|------------|
| `mulliken` | [30] |
| `lowdin` | [31] |
| `meta-lowdin` | [32] |
| `nao` | [33] |
| `iao` | [34] |
| `qtaim` | Bader's Quantum Theory of Atoms in Molecules [35]; the AOMs are obtained with AIMAll [36] |

PySCF [37] is used to run the calculations from scratch, and wavefunction files are read with IOData [38].

### General reviews

To become familiar with the electronic aromaticity indices without reading the original paper of each one, see the reviews [41,42].

---

## Python libraries

AromaTools also relies on NumPy [50], pandas [51], Matplotlib [52] and NetworkX [53], in addition to ASE [54] and pymatgen [55] (mentioned above), which are installed automatically with the package.

---

## Reference list

1. Kruszewski, J.; Krygowski, T. M. Definition of aromaticity basing on the harmonic oscillator model. *Tetrahedron Lett.* **1972**, *13*, 3839–3842.
2. Krygowski, T. M. Crystallographic studies of inter- and intramolecular interactions reflected in aromatic character of π-electron systems. *J. Chem. Inf. Comput. Sci.* **1993**, *33*, 70–78.
3. Krygowski, T. M.; Cyrański, M. K. Structural aspects of aromaticity. *Chem. Rev.* **2001**, *101*, 1385–1419.
4. Arpa, E. M.; Stafström, S.; Durbeej, B. HOMAc: A Parameterization of the Harmonic Oscillator Model of Aromaticity (HOMA) That Includes Antiaromaticity. *J. Org. Chem.* **2025**, *90*, 1297–1308.
5. Arpa, E. M.; Durbeej, B. HOMER: a reparameterization of the harmonic oscillator model of aromaticity (HOMA) for excited states. *Phys. Chem. Chem. Phys.* **2023**, *25*, 16763.
6. Casademont-Reig, I.; Ramos-Cordoba, E.; Torrent-Sucarrat, M.; Matito, E. How do the Hückel and Baird Rules Fade Away in Annulenes? *Molecules* **2020**, *25*, 711.
7. Schleyer, P. v. R.; Maerker, C.; Dransfeld, A.; Jiao, H.; van Eikema Hommes, N. J. R. Nucleus-Independent Chemical Shifts: A Simple and Efficient Aromaticity Probe. *J. Am. Chem. Soc.* **1996**, *118*, 6317–6318.
8. Chen, Z.; Wannere, C. S.; Corminboeuf, C.; Puchta, R.; Schleyer, P. v. R. Nucleus-Independent Chemical Shifts (NICS) as an Aromaticity Criterion. *Chem. Rev.* **2005**, *105*, 3842–3888.
9. Stanger, A. Nucleus-Independent Chemical Shifts (NICS): Distance Dependence and Revised Criteria for Aromaticity and Antiaromaticity. *J. Org. Chem.* **2006**, *71*, 883–893.
10. Stanger, A. Reexamination of NICSπ,zz: Height Dependence, Off-Center Values, and Integration. *J. Phys. Chem. A* **2019**, *123*, 3922–3927.
11. Dudek, W. M.; Ostrowski, S.; Dobrowolski, J. Cz. On Aromaticity of the Aromatic α-Amino Acids and Tuning of the NICS Indices to Find the Aromaticity Order. *J. Phys. Chem. A* **2022**, *126*, 3433–3444.
12. Gershoni-Poranne, R.; Stanger, A. The NICS-XY-Scan: Identification of Local and Global Ring Currents in Multi-Ring Systems. *Chem. Eur. J.* **2014**, *20*, 5673–5688. DOI: 10.1002/chem.201304307.
13. Wahab, A.; Fleckenstein, F.; Feusi, S.; Gershoni-Poranne, R. Predi-XY: a python program for automated generation of NICS-XY-scans based on an additivity scheme. *Electron. Struct.* **2020**, *2* (4), 047002. DOI: 10.1088/2516-1075/abd081.
14. Merino, G.; Heine, T.; Seifert, G. The Induced Magnetic Field in Cyclic Molecules. *Chem. Eur. J.* **2004**, *10*, 4367–4371.
15. Heine, T.; Islas, R.; Merino, G. σ and π Contributions to the Induced Magnetic Field: Indicators for the Mobility of Electrons in Molecules. *J. Comput. Chem.* **2007**, *28*, 302–309.
16. Berger, R. J. F.; Dimitrova, M.; Nasibullin, R. T.; Valiev, R. R.; Sundholm, D. Integration of global ring currents using the Ampère–Maxwell law. *Phys. Chem. Chem. Phys.* **2022**, *24*, 624–628.
17. Fowler, P. W.; Steiner, E. Pseudo-π currents: rapid and accurate visualisation of ring currents in conjugated hydrocarbons. *Chem. Phys. Lett.* **2002**, *364*, 259–266.
18. Anet, F. A. L.; O'Leary, D. J. The Shielding Tensor. Part I: Understanding its Symmetry Properties. *Concepts Magn. Reson.* **1991**, *3*, 193–214.
19. Frisch, M. J.; Trucks, G. W.; Schlegel, H. B.; *et al.* *Gaussian 16*, Revision C.01; Gaussian, Inc.: Wallingford, CT, 2016.
20. Neese, F. The ORCA program system. *WIREs Comput. Mol. Sci.* **2012**, *2*, 73–78.
21. Neese, F. Software update: The ORCA program system—Version 5.0. *WIREs Comput. Mol. Sci.* **2022**, *12*, e1606.
22. Neese, F. Software update: The ORCA program system—Version 6. *WIREs Comput. Mol. Sci.* **2025**, *15*, e70019.
23. Grèbol-Tomàs, J.; Matito, E.; Salvador, P. Can Aromaticity Be Evaluated Using Atomic Partitions Based on the Hilbert-Space? *Chem. Eur. J.* **2024**, *30*, e202401282.
24. Fradera, X.; Austen, M. A.; Bader, R. F. W. The Lewis Model and Beyond. *J. Phys. Chem. A* **1999**, *103*, 304–314.
25. Giambiagi, M.; de Giambiagi, M. S.; dos Santos Silva, C. D.; de Figueiredo, A. P. Multicenter bond indices as a measure of aromaticity. *Phys. Chem. Chem. Phys.* **2000**, *2*, 3381–3392.
26. Bultinck, P.; Ponec, R.; Van Damme, S. Multicenter bond indices as a new measure of aromaticity in polycyclic aromatic hydrocarbons. *J. Phys. Org. Chem.* **2005**, *18*, 706–718.
27. Poater, J.; Fradera, X.; Duran, M.; Solà, M. The Delocalization Index as an Electronic Aromaticity Criterion: Application to a Series of Planar Polycyclic Aromatic Hydrocarbons. *Chem. Eur. J.* **2003**, *9*, 400–406.
28. Matito, E.; Duran, M.; Solà, M. The aromatic fluctuation index (FLU): A new aromaticity index based on electron delocalization. *J. Chem. Phys.* **2005**, *122*, 014109.
29. Matito, E. An electronic aromaticity index for large rings. *Phys. Chem. Chem. Phys.* **2016**, *18*, 11839–11846.
30. Mulliken, R. S. Electronic Population Analysis on LCAO–MO Molecular Wave Functions. I. *J. Chem. Phys.* **1955**, *23*, 1833–1840.
31. Löwdin, P.-O. On the Non-Orthogonality Problem Connected with the Use of Atomic Wave Functions in the Theory of Molecules and Crystals. *J. Chem. Phys.* **1950**, *18*, 365–375.
32. Sun, Q.; Chan, G. K.-L. Exact and Optimal Quantum Mechanics/Molecular Mechanics Boundaries. *J. Chem. Theory Comput.* **2014**, *10*, 3784–3790.
33. Reed, A. E.; Weinstock, R. B.; Weinhold, F. Natural population analysis. *J. Chem. Phys.* **1985**, *83*, 735–746.
34. Knizia, G. Intrinsic Atomic Orbitals: An Unbiased Bridge between Quantum Theory and Chemical Concepts. *J. Chem. Theory Comput.* **2013**, *9*, 4834–4843.
35. Bader, R. F. W. *Atoms in Molecules: A Quantum Theory*; Oxford University Press: Oxford, 1990.
36. Keith, T. A. *AIMAll*, TK Gristmill Software: Overland Park, KS, USA. aim.tkgristmill.com.
37. Sun, Q.; Berkelbach, T. C.; Blunt, N. S.; *et al.* PySCF: the Python-based simulations of chemistry framework. *WIREs Comput. Mol. Sci.* **2018**, *8*, e1340.
38. Verstraelen, T.; *et al.* IOData: A python library for reading, writing, and converting computational chemistry file formats and generating input files. *J. Comput. Chem.* **2021**, *42*, 458–464.
39. García-Fernández, C.; Sierda, E.; Abadía, M.; Bugenhagen, B.; Prosenc, M. H.; Wiesendanger, R.; Bazarnik, M.; Ortega, J. E.; Brede, J.; Matito, E.; Arnau, A. Exploring the Relation between Intramolecular Conjugation and Band Dispersion in One-Dimensional Polymers. *J. Phys. Chem. C* **2017**, *121*, 27118–27125. DOI: 10.1021/acs.jpcc.7b08668.
40. Matito, E.; Solà, M.; Salvador, P.; Duran, M. Electron Sharing Indexes at the Correlated Level. Application to Aromaticity Measures. *Faraday Discuss.* **2007**, *135*, 325–345. DOI: 10.1039/b605086g.
41. Feixas, F.; Matito, E.; Poater, J.; Solà, M. Quantifying aromaticity with electron delocalization measures. *Chem. Soc. Rev.* **2015**, *44*, 6434–6451. DOI: 10.1039/C5CS00066A.
42. Casademont-Reig, I.; Ramos-Cordoba, E.; Torrent-Sucarrat, M.; Matito, E. Aromaticity descriptors based on electron delocalization. In *Aromaticity: Modern Computational Methods and Applications*; Fernández, I., Ed.; Elsevier: The Netherlands, 2021; pp 235–259. DOI: 10.1016/B978-0-12-822723-7.00007-8.
43. Bohmann, J. A.; Weinhold, F.; Farrar, T. C. Natural chemical shielding analysis of nuclear magnetic resonance shielding tensors from gauge-including atomic orbital calculations. *J. Chem. Phys.* **1997**, *107*, 1173–1184.
44. Glendening, E. D.; Landis, C. R.; Weinhold, F. NBO 6.0: Natural Bond Orbital Analysis Program. *J. Comput. Chem.* **2013**, *34*, 1429–1437.
45. Orozco-Ic, M.; Dimitrova, M.; Barroso, J.; Sundholm, D.; Merino, G. Magnetically Induced Ring-Current Strengths of Planar and Nonplanar Molecules: New Insights from the Pseudo-π Model. *J. Phys. Chem. A* **2021**, *125*, 5753–5764.
46. London, F. Théorie quantique des courants interatomiques dans les combinaisons aromatiques. *J. Phys. Radium* **1937**, *8*, 397–409.
47. Ditchfield, R. Self-Consistent Perturbation Theory of Diamagnetism: I. A Gauge-Invariant LCAO Method for N.M.R. Chemical Shifts. *Mol. Phys.* **1974**, *27*, 789–807.
48. Wolinski, K.; Hinton, J. F.; Pulay, P. Efficient implementation of the gauge-independent atomic orbital method for NMR chemical shift calculations. *J. Am. Chem. Soc.* **1990**, *112*, 8251–8260.
49. Paenurk, E.; Gershoni-Poranne, R. Simple and efficient visualization of aromaticity: bond currents calculated from NICS values. *Phys. Chem. Chem. Phys.* **2022**, *24*, 8631–8644. DOI: 10.1039/D1CP05757J.
50. Harris, C. R.; Millman, K. J.; van der Walt, S. J.; *et al.* Array programming with NumPy. *Nature* **2020**, *585*, 357–362.
51. McKinney, W. Data Structures for Statistical Computing in Python. In *Proceedings of the 9th Python in Science Conference*; 2010; pp 56–61.
52. Hunter, J. D. Matplotlib: A 2D Graphics Environment. *Comput. Sci. Eng.* **2007**, *9*, 90–95.
53. Hagberg, A. A.; Schult, D. A.; Swart, P. J. Exploring Network Structure, Dynamics, and Function using NetworkX. In *Proceedings of the 7th Python in Science Conference*; 2008; pp 11–15.
54. Larsen, A. H.; Mortensen, J. J.; Blomqvist, J.; *et al.* The atomic simulation environment—a Python library for working with atoms. *J. Phys.: Condens. Matter* **2017**, *29*, 273002.
55. Ong, S. P.; Richards, W. D.; Jain, A.; *et al.* Python Materials Genomics (pymatgen): A robust, open-source python library for materials analysis. *Comput. Mater. Sci.* **2013**, *68*, 314–319.
56. Klod, S.; Kleinpeter, E. Ab initio calculation of the anisotropy effect of multiple bonds and the ring current effect of arenes—application in conformational and configurational analysis. *J. Chem. Soc., Perkin Trans. 2* **2001**, 1893–1898.
