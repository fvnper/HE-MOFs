# HE-MOFs

Structures, data and Python code for:

> S. K. A. Kumar, D. F. Sava Gallis, D. S. Sholl, "Computational Analysis of the Energetic Stability of High-Entropy Structures of a Prototypical Lanthanide-Based Metal-Organic Framework", *J. Phys. Chem. C* **2025**, 129, 19124-19133. https://doi.org/10.1021/acs.jpcc.5c04892

The prototype MOF is REQDIB, with six metal sites per unit cell. The study covers all arrangements of up to five metals from two sets, Ce-Nd-Sm-Tb-Er and Pr-Nd-Sm-Tb-Er. Energies come from the machine-learned potentials CHGNet and M3GNet and from DFT.

Folders are named after the figure or table they belong to.

## Main text

| Figure / table | Folder in `main_text/` | Structures and data | Code |
|---|---|---|---|
| Table 1, Fig. 3 | `Table1_Fig3_structure_dataset` | All 15,620 Ce-Nd-Sm-Tb-Er structures and their CHGNet energies | `generate_structures.ipynb`, `chgnet_relax_composition.py`; the Fig. 3 histogram is in `convex_hull_Ce.ipynb` in the Fig. 4-6 folder |
| Fig. 2 | `Fig2_parity_MLIPs_vs_DFT` | 26 structures (initial, CHGNet-relaxed, DFT-relaxed) | `chgnet_relax_single.py`, `chgnet_d3_relax.py`, `m3gnet_relax.py`, `plot_Fig2.ipynb` |
| Figs. 4, 5, 6 | `Fig4_Fig5_Fig6_convex_hull` | `hull_structures/`: the mixed-metal hull structures in Fig. 4a (92) and Fig. 4b (202) | `convex_hull_Ce.ipynb` (hull, Figs. 3 and 6), `plot_Fig4.ipynb`, `plot_Fig5.ipynb` |
| Fig. 7 | `Fig7_parity_convex_hull` | 24 structures (initial, CHGNet-relaxed, DFT-relaxed) | `plot_Fig7.ipynb`, `vasp_bandgap.py` (band gaps given in the text) |
| Fig. 8 | `Fig8_metal_swapping_CeNd2SmTbEr` | 2x1x1 supercell before and after swapping, energies per iteration | `metal_swapping.py` |

## Supporting Information

| Figure / table | Folder in `supporting_information/` | Structures and data | Code |
|---|---|---|---|
| Table S1 | `TableS1_homometallic` | 15 homometallic MOFs (initial, CHGNet-relaxed, DFT-relaxed) | |
| Table S2 | `TableS2_convex_hull_Ce_set` | The 92 mixed-metal structures on the Ce-Nd-Sm-Tb-Er hull (initial and CHGNet-relaxed) | `convex_hull_Ce.ipynb` |
| Table S3 | `TableS3_convex_hull_Pr_set` | The 108 mixed-metal structures on the Pr-Nd-Sm-Tb-Er hull (initial; CHGNet-relaxed for the 37 without Pr) | `convex_hull_Pr.ipynb` |
| Figs. S1, S2, S3 | `FigS1_FigS2_FigS3_convex_hull_Ce_entropy` | `hull_structures/`: the mixed-metal hull structures in Fig. S1 (205) | `plot_FigS1.ipynb`, `plot_FigS2.ipynb`; S3 uses `convex_hull_Ce.ipynb` (Fig. 4-6 folder) with `Temp` set to 300 or 900 |
| Fig. S4 | `FigS4_parity_Pr_substituted` | 15 Pr structures (initial, CHGNet-relaxed, DFT-relaxed); the other 11 structures are in the Fig. 2 folder | `plot_FigS4.ipynb` |
| Fig. S5 | `FigS5_structure_dataset_Pr` | The 11,528 Pr-containing structures (initial) and their CHGNet energies | the histogram is in `convex_hull_Pr.ipynb` |
| Figs. S6, S7, S8 | `FigS6_FigS7_FigS8_convex_hull_Pr` | `hull_structures/`: the mixed-metal hull structures in Fig. S6a (108) and Fig. S6b (199); Pr structures are initial only | `convex_hull_Pr.ipynb` (hull, Figs. S5 and S8), `plot_FigS6.ipynb`, `plot_FigS7.ipynb` |
| Fig. S9 | `FigS9_parity_convex_hull_Pr` | 24 initial structures in three energy categories | `plot_FigS9.ipynb` |
| Fig. S10 | `FigS10_metal_swapping_metastable` | Swapping runs for three metastable structures (a-c) | `metal_swapping.py` in each folder |
| Fig. S11 | `FigS11_metal_swapping_stable` | Swapping runs for four stable structures (a-d) | `metal_swapping.py` in each folder |

`jp5c04892_si_002_corrected.xlsx` is the published SI spreadsheet with the numbers behind the figures. The composition lists in sheets `Fig4` (part a) and `FigS6` are corrected to match the published figures; the row order and colors in `FigS1` are also fixed. All other sheets are unchanged.

## File conventions

- `*_initial.vasp`: starting structure. `*_CHGNet_relaxed.cif` and `*_DFT_relaxed.vasp`: relaxed structures.
- The full datasets are archives, one per number of metals. Extract with, for example, `tar xzf 4_metal.tar.gz`. Inside, `<n>_metal/<composition>/Structure_<i>.vasp` is the starting structure and `Structure_<i>_CHGNETrelax.cif` (Ce set only) the relaxed one.
- `structure_index` is the `<i>` in the file name.
- `energies_per_composition_*.tar.gz`: CHGNet total energies (eV per unit cell), one file per composition and one line per structure. These are the input for the convex hull notebooks.
- `hull_structures/` files are named `<composition>_Structure_<i>_Emix_<value>`. The value is the CHGNet energy of mixing (kJ/mol per unit cell) of the relaxed structure, including the entropy term at 300 K for Figs. 4b and S6b and at 900 K for Fig. S1.
- `hull_structures.csv`: which dataset structure each hull entry is. `Ce_set` and `Pr_set` in Table S3 refer to the Fig. 3 and Fig. S5 datasets.
- Metal swapping folders: `*_fromrelaxed.vasp` is the starting supercell, `final_*.vasp` the lowest-energy structure found, and `output_<iteration>.csv` the energy of mixing of each swap in eV per unit cell.
- 1 eV = 96.485 kJ/mol.

## Running the code

Tested with Python 3.9:

```
pip install chgnet==0.3.8 pymatgen==2024.8.9 ase numpy pandas matplotlib scipy scikit-learn openpyxl torch-dftd jupyter
```

**Different version from the paper:** the paper used CHGNet v0.3.0, but the command above installs package version 0.3.8. This is because the 0.3.0 package on PyPI installs without its model file, so the scripts cannot run with it. Version 0.3.8 loads the same v0.3.0 model by default, so the model is the one used in the paper.

The pymatgen (2024.8.9) and M3GNet (0.2.4) versions are the same as in the paper. The paper does not give versions for the other packages.

`m3gnet_relax.py` needs its own environment (tested with Python 3.9):

```
pip install m3gnet==0.2.4 tensorflow==2.13.1 numpy==1.24.3 "ase<3.23"
```

- **Plots**: the `plot_*.ipynb` notebooks read all values from `jp5c04892_si_002_corrected.xlsx`. Run each one from its own folder.
- **Convex hull**: extract the per-composition energies, copy the notebook into the extracted folder and run it there. `Temp` sets the temperature (K) of the ideal configurational entropy term; use 0 for no entropy. A run takes a few minutes.
- **Relaxation, swapping and band gap scripts**: the input file names, index ranges and reference energies set inside these scripts are examples. Place the required files (structure files, or `vasprun.xml` for `vasp_bandgap.py`) in the same folder as the script and change the names to match.
- **Structure generation**: structure numbers can differ between runs, so use the archives to match the published numbering.

The notebooks were taken from the original analysis and reduced to the cells needed for each figure. File paths and output names were made general.

## DFT settings

VASP 5.4.4, PBEsol-D3(BJ), 520 eV cutoff, Gamma point only. Each structure was relaxed in three steps: fixed cell, flexible cell, fixed cell. The potentials were potpaw_PBE.54 C, H, O and La, and the `_3` versions for all other lanthanides. POTCAR files are licensed by VASP and are not included.

The INCAR parameters are listed in the SI. Two runs used different settings: Eu6 (Table S1) used `LREAL = .FALSE.`, and step 3 of Ce4SmEr (Fig. 7) was a single-point calculation with `EDIFF = 1E-6` and `PREC = Accurate`.

## Not included

- DFT-relaxed structures for Fig. S9
- CHGNet-relaxed Pr structures other than those for Fig. S4 (all energies are included)

## Citation

Please cite the paper above if you use these files.
