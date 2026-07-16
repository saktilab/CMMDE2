# CMMDE Manual

## Overview
CMMDE, the Computational Molecular and Material Design Environment, is a Python-based toolkit for preparing, running, and post-processing molecular and materials-design calculations.

The repository contains command-line programs, reusable Python modules, a Panel GUI, and example calculations. The main supported engines and helper programs are Orca, NWChem, xTB, DFTB+, DCDFTBMD, Quantum Espresso, GROMACS, DOCK6, Open Babel, Packmol, AmberTools, AFLOW, GNUPlot, and NCIPlot.

## Repository Layout
- `bin/cmmde.py`: main calculation launcher and input generator.
- `bin/cmmdepre.py`: preparation tools for geometries, slabs, adsorbates, supercells, and clusters.
- `bin/cmmdepost.py`: post-processing and plotting tools.
- `bin/cmmde_adsorbate.py`: direct adsorbate-site generator for slab models.
- `lib/`: backend modules for engines, formats, surfaces, crystals, clusters, docking, solution building, RDF, and MSD analysis.
- `cmmde_gui/`: Panel-based graphical interface and transition-state path helper.
- `examples/`: completed example workflows for energetics, xTB, transition-state search, nanoparticles, and solution systems.
- `docs/`: manual source and generated PDF manual.

## Environment
CMMDE delegates calculation execution to external programs through environment variables. Configure only the tools you intend to use.

Common variables:

- `ORCA_COMMAND`: Orca executable command.
- `NWCHEM_COMMAND`: NWChem executable command.
- `XTB_COMMAND`: xTB executable command.
- `DFTB_COMMAND`: DFTB+ executable command.
- `DCDFTB_COMMAND`: DCDFTBMD executable command.
- `QE_COMMAND`: Quantum Espresso `pw.x` command.
- `QE_DOS_COMMAND`: Quantum Espresso DOS command.
- `QE_PP_COMMAND`: Quantum Espresso post-processing command.
- `GROMACS_COMMAND`: usually points to `lib/cmmde_solution.py`.
- `DOCK_DIR`: DOCK6 binary directory.
- `DOCK_PARM`: DOCK6 parameter directory.
- `DMS_COMMAND`: DMS surface-generation command.
- `DPTOOLS_DIR`: DFTB+ helper tools directory.
- `NCI_COMMAND`: NCIPlot command.

Most run scripts are written for Slurm by default. Use `-q false` in `cmmde.py` where direct execution is supported.

## Installation
Install the external engines first, then install CMMDE:

```bash
git clone https://git.mki.or.id/coredev/cmmde
cd cmmde
./install.sh
```

If the installer expects `/usr/bin/pip3.9` and it is missing:

```bash
ln -s /usr/bin/pip /usr/bin/pip3.9
```

For the GUI:

```bash
pip install -Iv panel-chemistry==0.0.11
cd cmmde_gui
panel serve gui.py --autoreload
```

## Main Calculation CLI
Use `cmmde.py` to create `cmmd.in`, write a run script, and run or submit a calculation.

General form:

```bash
cmmde.py -i INPUT -s SOFTWARE -j JOB -m METHOD [options]
```

Core options:

- `-i`, `--input`: geometry input. XYZ, PDB, POSCAR, VASP, GEN, MOL2, or a SMILES string are handled in different paths.
- `-s`, `--software`: `orca`, `nwchem`, `xtb`, `dftb`, `dcdftb`, `qe`, `dock`, `gromacs`, or `gmx`.
- `-j`, `--job`: workflow type. Common values include `sp`, `opt`, `freq`, `td`, `md`, `mtd`, `optcell`, `dock`, `path`, `scan`, `fix`, `neb`, `neb-ts`, `irc`, `goat`, and `docker`.
- `-m`, `--method`: engine method, such as `XTB2`, `GFN2-xTB`, `DFTB3`, `DFTB3-diag`, `B3LYP/def2-svp`, or Quantum Espresso functional settings.
- `-c`, `--charge`: molecular charge.
- `-mult`, `--mult`: spin multiplicity.
- `-np`, `--nproc`: CPU count.
- `-q`, `--queue`: `true` for Slurm submission, `false` for direct execution where implemented.

## Orca Workflows
The Orca backend writes an Orca input file with method keywords, parallel settings, coordinates, and optional blocks.

Supported job families:

- Single point: `-j sp`
- Geometry optimization: `-j opt`
- Frequency calculation: `-j freq`
- Transition-state optimization: `-j ts`
- NEB variants: `-j neb`, `-j neb-ts`, `-j neb-ci`
- IRC: `-j irc`
- TD-DFT: `-j td`
- AIM: use `-aim true`
- QMMM: use `-qmatoms`, `-tc`, `-tmult`, `-qm2method`, `-qm2basis`, and `-activeatoms`
- Solvation: implicit CPCM, CPCMC, SMD, ALPB, GBSA, DRACO, and Orca 6 SOLVATOR options
- Docking through Orca 6 DOCKER: jobs containing `docker`
- Conformer search and reaction exploration: `goat`, `goat-react`, `goat-explore`

Examples:

```bash
cmmde.py -i geom.xyz -s orca -j sp -m "B3LYP/def2-svp" -np 8
cmmde.py -i geom.xyz -s orca -j opt -m XTB2 -solvent water -q false
cmmde.py -i reactant.xyz -s orca -j neb-ts -m "B3LYP/def2-svp" -produk product.xyz -trans ts_guess.xyz
cmmde.py -i geom.xyz -s orca -j td -m "B3LYP/def2-svp" -nr 10 -tda true
cmmde.py -i geom.xyz -s orca -j goat -m GFN2XTB -goat_iter 128
```

## xTB Workflows
The xTB backend writes `run.sh` and optional `cmmd.in` control files.

Supported jobs:

- `opt`: geometry optimization.
- `freq`: Hessian or frequency calculation.
- `opt,freq`: optimization followed by Hessian calculation.
- `fix`: constrained optimization with fixed distances, angles, dihedrals, atoms, or elements.
- `scan`: constrained geometry scan.
- `path`: reaction-path search using reactant and product geometries.

Examples:

```bash
cmmde.py -i geom.xyz -s xtb -j opt -m XTB2 -c 0 -mult 1 -q false
cmmde.py -i geom.xyz -s xtb -j opt,freq -m XTB2 -t 298.15
cmmde.py -i reactant.xyz -s xtb -j path -produk product.xyz -nrun 4 -npoint 25
cmmde.py -i geom.xyz -s xtb -j scan -dist 1,2,1.2 -scan 1.0,2.0,21 -scanmode sequential
```

## DFTB+ Workflows
The DFTB+ backend converts structures to GEN when needed and writes `cmmd.in` for DFTB+.

Supported inputs:

- XYZ
- GEN
- POSCAR or VASP, converted to `in.gen`

Supported jobs:

- `opt`: geometry optimization.
- `optcell`: lattice optimization.

Supported Hamiltonian families:

- `XTB1`
- `DFTB2`
- `DFTB3`
- `DFTB3diag`

Useful options:

- `-activeatoms`: atom range moved during optimization.
- `-kpts`: periodic k-point grid such as `2x2x2`.
- `-hcorr`: hydrogen-bond correction, usually `hdamp`.
- `-para`: parameter directory.

Example:

```bash
cmmde.py -i POSCAR -s dftb -j optcell -m DFTB3 -kpts 2x2x2 -activeatoms 1:-1
```

## DCDFTBMD Workflows
The DCDFTBMD backend writes `cmmd.in`, copies SKF parameter files, and supports DFTB and divide-and-conquer DFTB variants.

Supported method keywords include:

- `DFTB2`, `DFTB2_gammah`
- `DFTB3`, `DFTB3-diag`
- `DCDFTB2`, `DCDFTB2_gammah`
- `DCDFTB3`, `DCDFTB3-diag`

Supported jobs:

- `opt`: geometry optimization.
- `cell`: lattice optimization.
- `freq`: vibrational frequency calculation.
- `td`: excited-state calculation.
- `md`: molecular dynamics.
- `mtd`: metadynamics.

Important options:

- `-disp`: dispersion model such as `D3`, `D3BJ`, `D3H5`, or `D4`.
- `-para`: SKF parameter directory.
- `-ens`: `NVE`, `NVT`, or `NPT` style ensemble option.
- `-tstat`: thermostat, such as `andersen`, `berendsen`, or `nose`.
- `-dt`, `-ns`, `-mdprint`: MD time step, number of steps, and print interval.
- `-soft true`: enable a virtual potential wall.
- `-cv`, `-ag1`, `-ag2`, `-ag3`, `-ag4`: metadynamics collective variables and atom groups.
- `-bufrad`, `-delta`: divide-and-conquer subsystem controls.

Examples:

```bash
cmmde.py -i geom.xyz -s dcdftb -j opt -m DFTB3 -disp D3BJ
cmmde.py -i geom.xyz -s dcdftb -j md -m DFTB3 -ens NVT -tstat andersen -t 300 -ns 50000
cmmde.py -i geom.xyz -s dcdftb -j mtd -m DFTB3 -cv distance -ag1 "1" -ag2 "2" -fesstart 1.0 -fesend 3.0
```

## Quantum Espresso Workflows
The Quantum Espresso backend writes `cmmd.in` for `pw.x` and related post-processing commands.

Supported jobs:

- `sp`: mapped to `scf`.
- `opt`: mapped to `relax`.
- `optcell`: mapped to `vc-relax`.
- `md`: mapped to `md`.
- `mdnpt`: mapped to `vc-md`.
- `band`: mapped to `bands`.
- `nscf`: separate NSCF input generation.
- `charge`: charge-density cube generation.

Important options:

- `-pseudo`: pseudopotential directory.
- `-outdir`: Quantum Espresso output directory.
- `-bravais`: Bravais index.
- `-unit`: `angstrom` or `bohr`.
- `-ecutwfc`, `-ecutrho`: wavefunction and density cutoffs.
- `-kpts`: k-point grid.
- `-dftfunc`, `-extpseudo`: pseudopotential naming.
- `-optalgo`: ion or cell optimization algorithm.

Examples:

```bash
cmmde.py -i POSCAR -s qe -j sp -kpts 4x4x4 -ecutwfc 60 -ecutrho 720
cmmde.py -i POSCAR -s qe -j optcell -optalgo bfgs -cpress 0.0
cmmdepost.py -s qe -j dos -outdir ./out -emin -9 -emax 16
cmmdepost.py -s qe -j charge -outdir ./out
```

## NWChem
The NWChem path is available through `-s nwchem`. It writes NWChem inputs through `lib/cmmde_nw.py` and supports basic job/method setup with charge, multiplicity, frequency scale, restart, convergence threshold, and iteration controls.

Example:

```bash
cmmde.py -i geom.xyz -s nwchem -j opt -m "b3lyp 6-31g" -np 4
```

## DOCK6 Workflows
The docking backend prepares receptor and ligand files, grids, sphere selections, and rigid or flexible docking inputs.

Supported `cmmde.py -s dock` jobs:

- `readpdb`: list ligands in a PDB file.
- `splitpdb`: extract a named ligand to `lig_NAME.pdb`.
- `addH`: protonate a small molecule with Open Babel.
- `addcharge`: assign ligand partial charges with Open Babel.
- `sphgen`: create DMS/sphere input files.
- `showsphere`: convert selected spheres to PDB.
- `gridgen`: write DOCK grid input.
- `rigiddock`: prepare and run rigid docking.
- `flexdock`: prepare and run flexible docking.
- `translig`: translate ligand coordinates to the docking box center.
- `sdf2xyz`: split SDF ligands into XYZ files.
- `multiopt`, `checkopt`, `multiflexdock`: multi-ligand optimization and docking helper workflows.

Typical sequence:

```bash
cmmde.py -s dock -j readpdb -i receptor.pdb
cmmde.py -s dock -j splitpdb -i receptor.pdb -ligname LIG
cmmde.py -s dock -j addH -i ligand.pdb
cmmde.py -s dock -j addcharge -i ligand_withH.pdb -chargetype gasteiger
cmmde.py -s dock -j sphgen -i protein.pdb -ligand ligand.mol2 -dockrange 10
cmmde.py -s dock -j showsphere
cmmde.py -s dock -j gridgen -i protein.mol2
cmmde.py -s dock -j flexdock -ligand ligand.mol2 -calcrmsd no
```

Use `cmmdepost.py -j rigiddock` or `cmmdepost.py -j flexdock` to summarize docking scores from generated `RigidDock_*` or `FlexDock_*` directories.

## GROMACS and Solution Builder
The `gromacs` workflow delegates to `lib/cmmde_solution.py`. It prepares solute and solvent molecules, assigns GAFF parameters through AmberTools, packs the solution with Packmol, converts topology with ACPYPE, and writes GROMACS input files for minimization, NVE, NVT, NPT, and production runs.

Key options:

- `-mt`, `--solute`: comma-separated solute names without `.xyz`.
- `-mp`, `--solvent_molecule`: solvent name without `.xyz`.
- `-ct`, `--solute_charge`: comma-separated solute charges.
- `-cp`, `--solvent_charge`: solvent charge.
- `-pt`, `--solute_percent`: solute mass percentage.
- `-pp`, `--solvent_percent`: solvent mass percentage.
- `-Nump`, `--max_solvent`: maximum number of solvent molecules.
- `-ctype`, `--charge_type`: `gas`, `bcc`, or `dftb`.
- `-prod`: production ensemble, such as `nve`, `nvt`, or `npt`.
- `-nprod`, `-nequil`, `-nnpt`, `-dt`: run length and time-step controls.
- `-cat`: optional cation for neutralization.

Example:

```bash
cmmde.py -s gromacs -mt urea -mp water -ct 0 -pt 30 -pp 70 -Nump 100 -prod nve -nprod 10000 -ctype bcc
```

The examples under `examples/larutan/` show urea-water and urea-water-ammonia solution systems.

## Pre-Processing CLI
Use `cmmdepre.py` to prepare structures before calculation.

Supported jobs:

- `smi2xyz`: convert a SMILES string to `geom.xyz` using Open Babel.
- `mol2xyz`, `pdb2xyz`: convert molecule files to XYZ.
- `gen2poscar`: convert DFTB GEN to POSCAR.
- `combinexyz`: combine several XYZ files into `geom.xyz`.
- `supercell`: build a supercell with AFLOW.
- `surface`: create a slab from a bulk structure, write XYZ, GEN, and VASP outputs.
- `adsorb`: call the adsorbate builder for a slab.
- `clusadsorb`: convert cluster XYZ to POSCAR and place adsorbates.
- `poscar2xyz`: convert POSCAR to XYZ through GEN.
- `surfinfo`: print frozen and active atom serial numbers from a selective-dynamics POSCAR.
- `cluster`: generate simple cluster models.

Examples:

```bash
cmmdepre.py -j smi2xyz -i "CCO"
cmmdepre.py -j combinexyz -i "solute.xyz solvent.xyz"
cmmdepre.py -j supercell -i POSCAR -s 2x2x2
cmmdepre.py -j surface -i bulk.vasp -hkl 111 -s 2x2 -n 4 -v 20
cmmdepre.py -j surfinfo -i slab_111.vasp
cmmdepre.py -j cluster -e Au -t icosahedron -n 3 -lc 4.08
cmmdepre.py -j cluster -e Au -t decahedron -npar 4 -nper 3 -lc 4.08
```

## Adsorbate Builder
`bin/cmmde_adsorbate.py` uses pymatgen to locate possible adsorption sites and place adsorbate molecules on slabs.

Inputs:

- `-s`, `--slab`: slab POSCAR file.
- `-ad`, `--ad`: adsorbate structure file.
- `-height`: surface-site selection height.
- `-d`, `--distance`: adsorbate distance from the slab.
- `-t`, `--type`: adsorption type, such as `ontop`, `bridge`, or `hollow`.
- `-all true`: generate all supported site types.
- `-dyn`: height cutoff for selective-dynamics flags.

Examples:

```bash
cmmde_adsorbate.py -s slab.vasp -ad co.xyz -height 2.0 -d 1.8 -t ontop
cmmde_adsorbate.py -s slab.vasp -ad h2o.xyz -height 2.0 -d 2.0 -all true
```

Generated files include `adsorbent.vasp`, `ontop_*.vasp`, `bridge_*.vasp`, and `hollow_*.vasp`.

## Post-Processing CLI
Use `cmmdepost.py` after a calculation has produced engine output files.

General form:

```bash
cmmdepost.py -s SOFTWARE -j JOB [options]
```

Common molecular post-processing jobs:

- `sp`: print final single-point energy.
- `opt`: extract optimized energy, HOMO/LUMO gap, optimization curve, and optimized structure when supported.
- `ir`: generate `IR.pdf` and `IR_fit.dat` from Orca vibrational output.
- `thermo`: print electronic energy, ZPE, thermal corrections, enthalpy, and Gibbs free energy.
- `gap`: print HOMO, LUMO, and gap.
- `td`: generate UV/Vis spectrum plot from Orca or DCDFTB output.
- `force`: extract Orca gradient data.
- `reax`: compute reaction energies from subdirectories.
- `ts`: compute forward and backward activation energies from reactant, transition-state, and product directories.

Examples:

```bash
cmmdepost.py -s orca -j opt -m XTB2
cmmdepost.py -s orca -j ir
cmmdepost.py -s orca -j thermo
cmmdepost.py -s orca -j reax -irx "1h2+1o2->1h2o"
cmmdepost.py -s orca -j ts -irx "1reactant->1ts->1product"
```

Molecular dynamics and metadynamics post-processing:

- `msdcom`: center-of-mass mean-square displacement from a trajectory.
- `msdfit`: fit MSD data.
- `rdf`: radial distribution function.
- `cv`: plot metadynamics collective variable history from `biaspot`.
- `fes`: extract and plot a free-energy surface from `fes.dat`.
- `barrier`: estimate barriers from `fes_N.dat`.

Examples:

```bash
cmmdepost.py -j rdf -traj traject.xyz -l cmmd.in -p O-O -r 10 -res 0.01
cmmdepost.py -j msdcom -g "URA*8*10:SLV*3*100" -traj traject.xyz -l cmmd.in -dt 0.5
cmmdepost.py -s dcdftb -j cv -cv distance -metafreq 100
cmmdepost.py -s dcdftb -j fes -ngaus 50 -fesstart 1.0 -fesend 3.0 -fesbin 0.01
cmmdepost.py -s dcdftb -j barrier -ngaus 50
```

Docking post-processing:

- `rigiddock`: summarize rigid docking scores.
- `flexdock`: summarize flexible docking scores.
- `checkopt`: check multi-ligand optimization status.
- `dock` with `-s dcdftb`: compute docking or interaction energies from a reaction expression.

Electronic-structure and plotting helpers:

- `cell`: call AFLOW cell-data analysis.
- `dos` with `-s dftb`: run `dp_dos` on DFTB+ `band.out`.
- `pdos` with `-s dftb`: run projected DOS conversion.
- `plot`: plot a two-column `.dat` file to PDF.
- `nci2d`: write NCIPlot input and Slurm script.
- `nciplot`: create NCI plot image from `cmmd.dat`.
- `dos` with `-s qe`: write and run Quantum Espresso DOS input.
- `charge` with `-s qe`: write and submit Quantum Espresso charge-density post-processing.

Examples:

```bash
cmmdepost.py -j plot -file optimized.dat -xlabel Step -ylabel Energy
cmmdepost.py -s dftb -j dos
cmmdepost.py -s qe -j dos -outdir ./out -emin -9 -emax 16
cmmdepost.py -j nci2d -np 4 -grid FINE
cmmdepost.py -j nciplot
```

## GUI Workflows
The GUI in `cmmde_gui/gui.py` exposes common tasks:

- user and work-directory creation;
- molecule upload or sketch-to-3D preparation;
- main calculations for Orca, xTB, DCDFTBMD, Quantum Espresso, and GROMACS;
- post-calculation jobs such as frequency, RDF, MSD, TD, thermochemistry, optimized energy, and IR plotting;
- surface builder with material upload, Miller index, supercell size, and layer controls;
- solution builder with solute and solvent uploads;
- structure visualization.

Start it with:

```bash
cd cmmde_gui
panel serve gui.py --autoreload
```

The transition-state path helper in `cmmde_gui/ts_finder.py` accepts reactant and product XYZ files, path parameters, and creates an xTB path workflow.

## Library Functionality
The `lib/` directory contains reusable functionality used by the CLIs:

- `cmmde_orca.py`, `cmmde_nw.py`, `cmmde_xtb.py`, `cmmde_dftb.py`, `cmmde_dcdftb.py`, `cmmde_qe.py`: engine input generators.
- `cmmde_dock.py`: DOCK6 preparation, docking, and multi-ligand helper functions.
- `cmmde_solution.py`: GROMACS solution-system builder and AmberTools/Packmol integration.
- `cmmde_rdf.py`, `cmmde_msd_com.py`: MD trajectory analysis.
- `cmmde_surface.py`, `cmmde_surface_with_termination.py`, `cmmde_tools.py`: slab, surface, cell, sorting, stacking, and geometry helpers.
- `cmmde_atoms.py`, `cmmde_cell.py`, `cmmde_formats.py`, `cmmde_unit.py`: ASE-like atoms, cells, and file I/O utilities.
- `cmmde_bravais.py`, `cmmde_cubic.py`, `cmmde_hexagonal.py`, `cmmde_tetragonal.py`, `cmmde_orthorhombic.py`, `cmmde_monoclinic.py`, `cmmde_triclinic.py`: lattice factories.
- `cmmde_icosahedron.py`, `cmmde_decahedron.py`, `cmmde_tetrahedron.py`, `cmmde_octahedron.py`: cluster builders.
- `cmmde_mass.py`, `cmmde_hubbard.py`, `cmmde_symbols.py`, `cmmde_data.py`: element, mass, symbol, and DFTB parameter helpers.

## Examples
The `examples/` directory provides reference outputs and run scripts:

- `examples/energetics/`: Orca energetic examples for `h2o`, `o2`, `ch4`, and `co2`.
- `examples/xtb/`: xTB optimization and scan outputs.
- `examples/ts/`: transition-state workflow files.
- `examples/nano/`: nanoparticle structure example.
- `examples/larutan/`: solution-system setup and GROMACS run examples.

Example run scripts show the expected generated Slurm structure and engine commands.

## Generated Files
Common generated files:

- `geom.xyz`: geometry file generated from SMILES or conversion.
- `geom.smi`: SMILES input file generated before Open Babel conversion.
- `cmmd.in`: engine input file.
- `cmmd.out`: engine output file.
- `run.sh`: execution script.
- `run_babel.sh`, `run_grid.sh`, `run_sphgen.sh`, `run_nci.sh`: helper run scripts.
- `cmmd.xyz`: optimized or parsed geometry.
- `cmmd.opt`, `cmmd_trj.xyz`, `traject.xyz`, `velocity`, `biaspot`, `fes.dat`: engine-specific outputs.
- `optimized.dat`, `optimized.pdf`: optimization summary and plot.
- `IR_fit.dat`, `IR.pdf`: IR spectrum data and plot.
- `uv.dat`, `plot_uv.pdf`: UV/Vis spectrum data and plot.
- `cv.dat`, `cv.pdf`, `fes_N.dat`, `fes.pdf`: metadynamics analysis outputs.
- `DockTable.dat`: docking score table for large ligand sets.
- `SistemLarutan/`: generated solution-system directory.

Run separate projects in separate directories because CMMDE intentionally writes many standard filenames.

## Practical Notes
- Use `PYTHONPATH=lib` when running scripts directly from the repository without installation.
- Use one calculation directory per molecule or material to avoid overwriting `cmmd.in`, `cmmd.out`, and `run.sh`.
- Some helper workflows assume Slurm and write `sbatch` scripts.
- Some functionality requires large external stacks, especially AmberTools, Packmol, GROMACS, pymatgen, ASE, scipy, matplotlib, prettytable, gmxscript, AFLOW, DOCK6, and NCIPlot.
- The old Indonesian option aliases for some solution-builder inputs remain available for compatibility, but the visible help now prefers English names.
