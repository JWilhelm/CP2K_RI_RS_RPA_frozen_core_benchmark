# Frozen core for all-electron RI-RS RPA with k-points in CP2K: benchmark

Inputs, outputs and scripts for the CP2K pull request https://github.com/cp2k/cp2k/pull/7085. The pull request adds the keyword `RI_RS_RPA%FROZEN_CORE_BELOW_FERMI_LEVEL [eV]` to the section `DFT%XC%WF_CORRELATION%RI_RS_RPA`. Frozen core means: the bands more than the given energy below the Fermi level at every k-point (core bands) are left out of the polarizability χ, so the core electrons are not correlated and the correlation between core and valence electrons is left out as well. The core bands stay in the exact exchange E^EXX and in the DFT energy.

All runs were made with the current CP2K master plus this pull request. Cluster paths in the outputs are replaced by `<run_dir>`, `<user>` etc.

## What is tested

1. Analytic forces and stress with a frozen core against central finite differences of the energy, for all-electron LiH at zero temperature and for metallic Li with Fermi-Dirac smearing.
2. The exact exchange energy E^EXX does not change when the core is frozen.
3. The effect of the frozen 1s core on the RPA lattice constants of bcc Li and hcp Be.

## Folders

| folder | content |
|---|---|
| `finite_differences_LiH/` | all-electron LiH (GAPW), frozen Li 1s, `RUN_TYPE DEBUG` with displacements 0.002 and 0.001 bohr |
| `finite_differences_Li_metal/` | one-atom Li cell (orthorhombic, 2.90 x 3.00 x 3.10 Å), Fermi-Dirac smearing 3000 K, frozen Li 1s, same two displacements |
| `Li_bcc/frozen_core/`, `Li_bcc/all_electrons/` | RPA energies of bcc Li at 7 lattice constants: `.inp`, `.out` and the RI-RS grid restart files read by the inputs |
| `Be_hcp/frozen_core/`, `Be_hcp/all_electrons/` | RPA energies of hcp Be at 9 points (a, c): same files |
| `data/` | basis set and potential files used by the inputs |
| `scripts/` | `analyse_fd.py` (tables 1 and 2), `collect_frozen_core.py` (reads the energies, fits the equations of state, writes `frozen_core_eos.txt`), `plot_frozen_core.py` (draws `fig_frozen_core.pdf`) |

## 1. Forces and stress against finite differences

The finite-difference values are central differences with 0.002 and 0.001 bohr, Richardson extrapolated. The tables are printed by `python3 ../scripts/analyse_fd.py rt08c300` in `finite_differences_LiH/` and `python3 ../scripts/analyse_fd.py Li1_metal_smear3000K` in `finite_differences_Li_metal/` (Python standard library only).

Table 1: all-electron LiH, frozen Li 1s, zero temperature. All force components agree within 4e-8 Ha/bohr, all stress components within 0.12 bar.

| force (Ha/bohr) | finite differences | analytic | difference |
|---|---|---|---|
| atom 1 x | 0.01255339 | 0.01255338 | -1.00e-08 |
| atom 1 y | 0.00673505 | 0.00673505 | -3.33e-09 |
| atom 1 z | 0.00124086 | 0.00124090 | 3.67e-08 |
| atom 2 x | -0.01254981 | -0.01254982 | -6.67e-09 |
| atom 2 y | -0.00673979 | -0.00673978 | 6.67e-09 |
| atom 2 z | -0.00124408 | -0.00124408 | 0.00e+00 |

| stress (bar) | finite differences | analytic | difference |
|---|---|---|---|
| xx | -176894.060 | -176894.174 | -0.113 |
| xy | -7046.748 | -7046.765 | -0.017 |
| xz | -1319.637 | -1319.753 | -0.117 |
| yx | -7046.748 | -7046.765 | -0.017 |
| yy | -158622.919 | -158623.028 | -0.109 |
| yz | -713.955 | -713.977 | -0.023 |
| zx | -1319.637 | -1319.753 | -0.117 |
| zy | -713.955 | -713.977 | -0.023 |
| zz | -136311.257 | -136311.366 | -0.110 |

Table 2: metallic Li, one atom per cell, Fermi-Dirac smearing 3000 K, frozen Li 1s. All stress components agree within 0.4 bar. The single atom has no force by symmetry.

| stress (bar) | finite differences | analytic | difference |
|---|---|---|---|
| xx | -369739.948 | -369739.882 | 0.066 |
| xy | 2.516 | 2.437 | -0.079 |
| xz | -5.942 | -5.768 | 0.174 |
| yx | 2.516 | 2.437 | -0.079 |
| yy | -172065.646 | -172065.287 | 0.359 |
| yz | -1.413 | -1.458 | -0.045 |
| zx | -5.942 | -5.768 | 0.174 |
| zy | -1.413 | -1.458 | -0.045 |
| zz | 117333.930 | 117333.886 | -0.043 |

## 2. Lattice constants of bcc Li and hcp Be

All-electron RPA, basis QZ-RPA-AE, Fermi-Dirac smearing 1000 K, k mesh 12x12x12 (Li) and MACDONALD 16x16x10 (Be). "Frozen core" freezes the 1s band of each atom. The experimental values are without zero-point and thermal effects; deviations from them are in brackets.

Table 3:

| | all electrons | frozen 1s core | experiment |
|---|---|---|---|
| Li a₀ (Å) | 3.4268 (-0.70 %) | 3.4795 (+0.83 %) | 3.4510 |
| Li B₀ (GPa) | 14.2 | 13.5 | |
| Be a₀ (Å) | 2.2643 (-0.15 %) | 2.2809 (+0.59 %) | 2.2676 |
| Be c₀ (Å) | 3.5462 (-0.36 %) | 3.5707 (+0.33 %) | 3.5590 |

The correlation energy of the 1s core (with the correlation between 1s and valence electrons) is 2.40 eV per cell in Li and 5.04 eV per cell in Be. It grows under compression, by 8.7 meV over the Li scan and by about 17 meV over the Be scan, so the all-electron lattice constants are 0.7–1.5 % smaller than the frozen-core ones. The frozen core is an approximation that saves cost, mainly for heavier elements with many core bands. The figure `scripts/fig_frozen_core.pdf` shows the energies of table 4 against the lattice constants.

## 3. All points of the equations of state

Energies per unit cell (Li: 1 atom, Be: 2 atoms), from `scripts/frozen_core_eos.txt` (there in Hartree, with the total energies). E_c is the RPA correlation energy; the core correlation is E_c(all electrons) − E_c(frozen core). E^EXX is identical with and without frozen core to all printed digits at every geometry, so it has one column.

Table 4a: bcc Li.

| a (Å) | E_c frozen core (eV) | E_c all electrons (eV) | core correlation (meV) | E^EXX (eV) |
|---|---|---|---|---|
| 3.380 | -1.4985 | -3.9069 | -2408.36 | -47.8170 |
| 3.400 | -1.4934 | -3.9002 | -2406.83 | -47.7947 |
| 3.420 | -1.4883 | -3.8937 | -2405.34 | -47.7727 |
| 3.440 | -1.4833 | -3.8872 | -2403.88 | -47.7510 |
| 3.460 | -1.4784 | -3.8808 | -2402.45 | -47.7297 |
| 3.480 | -1.4735 | -3.8745 | -2401.06 | -47.7086 |
| 3.500 | -1.4687 | -3.8684 | -2399.69 | -47.6879 |

Table 4b: hcp Be.

| a (Å) | c (Å) | E_c frozen core (eV) | E_c all electrons (eV) | core correlation (meV) | E^EXX (eV) |
|---|---|---|---|---|---|
| 2.240 | 3.520 | -6.3554 | -11.4071 | -5051.69 | -151.7848 |
| 2.240 | 3.556 | -6.3525 | -11.4014 | -5048.81 | -151.7281 |
| 2.240 | 3.592 | -6.3503 | -11.3963 | -5046.02 | -151.6728 |
| 2.264 | 3.520 | -6.3452 | -11.3912 | -5046.00 | -151.5126 |
| 2.264 | 3.556 | -6.3419 | -11.3851 | -5043.15 | -151.4557 |
| 2.264 | 3.592 | -6.3392 | -11.3796 | -5040.39 | -151.4003 |
| 2.288 | 3.520 | -6.3358 | -11.3763 | -5040.53 | -151.2470 |
| 2.288 | 3.556 | -6.3321 | -11.3698 | -5037.72 | -151.1899 |
| 2.288 | 3.592 | -6.3289 | -11.3639 | -5034.99 | -151.1343 |
