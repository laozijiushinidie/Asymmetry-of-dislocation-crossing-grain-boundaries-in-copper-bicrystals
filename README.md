# Data and code for: "Asymmetry of dislocation crossing grain boundaries in copper bicrystals"

This repository contains the input files, interatomic potential and modeling scripts used in the molecular dynamics (MD) simulations reported in the paper:

**"Asymmetry of dislocation crossing grain boundaries in copper bicrystals"**  
Y. Guo, X.Y. Zhang, Y.L. Chen, J.B. Yang, Z.F. Zhang  
*Computational Materials Science* (2026)

## Repository contents

| File | Description |
|------|-------------|
| `Atomsk Modeling Script.txt` | Atomsk scripts for constructing Cu bicrystal models with tilt grain boundaries (θ = –45° to 45°) and pre‑inserted edge dislocations |
| `Cu01.eam.alloy` | Embedded‑atom method (EAM) potential for Cu (Williams et al., 2006) |
| `in.pileups` | LAMMPS input script for shear deformation simulations (dislocation‑GB interactions) |
| `README.md` | This file |

## Requirements

- [LAMMPS](https://www.lammps.org/) (version 2 Aug 2023 or later)
- [Atomsk](https://atomsk.univ-lille.fr/) (version 0.11 or later) for model construction
- [OVITO](https://www.ovito.org/) (version 3.0 or later) for trajectory visualization and analysis

## Usage

### 1. Model construction

Use the Atomsk scripts in `Atomsk Modeling Script.txt` to generate the initial bicrystal configurations. The scripts create symmetrical tilt GBs with rotation angles θ from –45° to 45° (in steps of 5°) and insert four parallel edge dislocations in the left grain.

Example command for a 5° GB:

```bash
atomsk Cu_unitcell.xsf -rotate y 5.00914360074115 -orthogonal-cell -duplicate 1 1 1 Cu_right5.xsf
atomsk Cu_right5.xsf -cut above 500 x -cut below 262 z -cut above 762 z -cell set 500 H1 -cell set 500 H3 -center com -duplicate 1 3 1 Cu_tilt5.xsf
atomsk --merge X 2 Cu_4edge.xsf Cu_tilt5.xsf Cu_final5.xsf
```

### 2. MD simulation

Place the `Cu01.eam.alloy` potential file in the same directory as the LAMMPS input script. Run the shear simulation with:

```bash
mpirun -np N lmp -in in.pileups
```

where `N` is the number of MPI processes.

The simulation performs the following steps:
- Energy minimization (conjugate gradient)
- NPT equilibration at 10 K and zero pressure (5 ps)
- Shear deformation at a constant strain rate of 10⁸ s⁻¹
- Output of stress‑strain data (`stress-strain.dat`) and atomic trajectories (`dump.shear_stress.*`)

### 3. Analysis

Atomic trajectories can be analyzed using OVITO to:
- Visualize dislocation motion and GB interactions
- Calculate local atomic energy in the GB region
- Identify dislocation core structures using the DXA (Dislocation Extraction Algorithm) or Wigner‑Seitz defect analysis

The energy barrier data reported in the manuscript were obtained by computing the total energy of the GB‑adjacent region (12 nm × 5 nm) relative to the initial state.

## Data availability

All raw data and additional analysis scripts are available from the corresponding author upon reasonable request.

## Version compatibility

- LAMMPS: tested with version 2 Aug 2023 and later
- Atomsk: tested with version 0.11
- OVITO: tested with version 3.7

## Citation

If you use these scripts or data in your own research, please cite our paper:

> Y. Guo, X.Y. Zhang, Y.L. Chen, J.B. Yang, Z.F. Zhang, Asymmetry of dislocation crossing grain boundaries in copper bicrystals, *Computational Materials Science* (2026).

## License

This work is provided under the [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) license.

## Contact

For questions or issues, please contact the corresponding author:  
**Z.F. Zhang** · zhfzhang@imr.ac.cn · Shenyang National Laboratory for Materials Science, Institute of Metal Research, Chinese Academy of Sciences
