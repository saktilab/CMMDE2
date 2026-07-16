#!/usr/bin/env python3
import sys
import os
import argparse
from cmmde_orca import orca
from cmmde_dcdftb import dcdftb
from cmmde_dock import readpdb, splitpdb, addH, addcharge, sphgen, showsphere, gridgen, rigiddock,flexdock, translig, sdf2xyz, multiopt, checkopt, multiflexdock
from cmmde_mdpro import proprep, ligprep
from cmmde_dftb import poscar2gen, vasp2gen, dftb
from cmmde_qe import qe
from cmmde_nw import nwchem
from cmmde_xtb import xtb
import time



class CMMDEApplication:
    def run(self, argv=None):
        if argv is None:
            argv = sys.argv[1:]

        parser = argparse.ArgumentParser(description='Computational Molecular & Material Design Interface')
        # Geometry input file, without this, your calculation won't proceed.
        parser.add_argument('-i','--input',type=str,default='geom.xyz',help='Geometry input in Cartesian coordinate or SMILES format.')
        parser.add_argument('-cons','--constraints',type=str,default='None',help='Constraints to freeze the bonds, angles, and  dihedral.')
        # Charge and spin multiplicity of the molecule.
        parser.add_argument('-c','--charge',type=int,default=0, help='Net charge of molecule/material.')
        parser.add_argument('-mult','--mult',type=int,default=1, help='Spin multiplicity of molecule/material')
        # Inputs about the software, type of job, and computational methods.
        parser.add_argument('-s','--software',type=str,default='orca',help='Software to be utilized. Options: orca, dcdftb, gromacs')
        parser.add_argument('-j','--job',type=str,default='sp',help='Type of jobs to be performed. Options: sp, opt, freq, md, mtd, td, dock.')
        parser.add_argument('-m','--method',type=str,default='XTB2',help='Calculation methods (Level of theory). Options: XTB, XTB2, DFTB, DFTB2, DFTB3-diag, etc.')
        # Inputs about the frequency calculations in Orca.
        parser.add_argument('-sfreq','--scalefreq',type=float,default=1, help='Scaling factor in frequency calculations.')
        # DCDFTBMD related inputs
        parser.add_argument('-disp','--dispersion',type=str,default='None', help='Dispersion corrections. Options: None, D3, D3BJ, D3H5, etc.')
        parser.add_argument('-para','--parapath',type=str,default='/Users/adit/opt/dftbplus/external/slakos/origin/3ob-3-1',help='Path to the DFTB parameter set.')
        parser.add_argument('-iter','--iter',type=int,default=9999, help='Number of maximum iterations in geometry optimization, SCF, or SCC.')
        parser.add_argument('-ens','--ensemble',type=str,default='NVE', help='Ensemble to be used in molecular dynamics simulations. Options: NVE, NVT, and NPT.')
        parser.add_argument('-tstat','--thermostat',type=str,default='andersen', help='Thermostat to be used in NVT ensemble. Options: andersen,berendsen,and nose')
        parser.add_argument('-t','--temp', type=str, default='298.15',help='Temperature used for frequency calculations and MD simulations in Kelvin.')
        parser.add_argument('-dt','--deltat',type=float, default=1.0, help='Integration time step for molecular dynamics simulations in femtoseconds.')
        parser.add_argument('-mdprint','--mdprint',type=int,default=10, help='Print the structure every N MD steps. Default=10.')
        parser.add_argument('-rest','--restart',type=str,default='false',help='Restart the MD simulation?')
        parser.add_argument('-nvtdir','--nvtdir',type=str,default='../NVT')
        parser.add_argument('-ns','--nstep', type=int, default=50000,help='Number of MD simulation steps.')
        parser.add_argument('-np','--nproc',type=int,default=1, help='Number of CPUs to use')
        # PBC condition options
        parser.add_argument('-a1','--a1',type=float, default=0, help='length of vector a1')

        parser.add_argument('-a2','--a2',type=float, default=0, help='length of vector a2')
        parser.add_argument('-a3','--a3',type=float, default=0, help='length of vector a3')
        parser.add_argument('-b1','--b1',type=float, default=0, help='length of vector b1')
        parser.add_argument('-b2','--b2',type=float, default=0, help='length of vector b2')
        parser.add_argument('-b3','--b3',type=float, default=0, help='length of vector b3')
        parser.add_argument('-c1','--c1',type=float, default=0, help='length of vector c1')
        parser.add_argument('-c2','--c2',type=float, default=0, help='length of vector c2')
        parser.add_argument('-c3','--c3',type=float, default=0, help='length of vector c3')
        # DFTB+ specific inputs
        parser.add_argument('-hcorr','--hcorr',type=str, default='hdamp',help='Hydrogen-bond correction. Default: hdamp. Options: H5.')
        # Solution-system setup inputs
        parser.add_argument('-mt', '--solute', dest='solute', type=str, help='Solute molecule filename in .xyz format, written without extension.')
        parser.add_argument('--terlarut', dest='solute', help=argparse.SUPPRESS)
        parser.add_argument('-ct', '--solute_charge', dest='solute_charge', type=str, help='Net charge of the solute molecule.',default=0)
        parser.add_argument('--c_terlarut', dest='solute_charge', help=argparse.SUPPRESS)
        parser.add_argument('-pt', '--solute_percent', dest='solute_percent', type=str, default=50, help='Solute mass percentage. Separate multiple solutes with commas.')
        parser.add_argument('--persen_terlarut', dest='solute_percent', help=argparse.SUPPRESS)
        parser.add_argument('-pp', '--solvent_percent', dest='solvent_percent', type=str, default=50, help='Solvent mass percentage. Default: 50')
        parser.add_argument('--persen_pelarut', dest='solvent_percent', help=argparse.SUPPRESS)
        parser.add_argument('-l', '--box_padding', dest='box_padding', type=float, default=5, help='Additional cube-edge length in angstrom to avoid bad contacts. Default: 10.0.')
        parser.add_argument('--lapang', dest='box_padding', help=argparse.SUPPRESS)
        parser.add_argument('-rc','--rcol',type=float,default=0, help='Additional Coulombic radius for PME calculation')
        parser.add_argument('-gen','--generate_dftbinp',type=str,default='false',help='Convert to XYZ coordinate format?')
        parser.add_argument('-mp', '--solvent_molecule', dest='solvent_molecule', type=str, help='Solvent molecule filename in .xyz format, written without extension.')
        parser.add_argument('--pelarut', dest='solvent_molecule', help=argparse.SUPPRESS)
        parser.add_argument('-nequil','--nequil',type=int, default=50000, help='Number of equilibration steps.')
        parser.add_argument('-nnpt','--nnpt',type=int, default=50000, help='Number of NPT equilibration steps.')
        parser.add_argument('-comp','--compress',type=float, default=4.5e-6, help='Compressibility value. Default=4.5e-6.')
        parser.add_argument('-nprod','--nprod',type=int, default=400000, help='Number of production steps.')
        parser.add_argument('-prod', '--production', type=str, default='None', help='Ensemble used for the production run. Options: nve, npt, nvt.')
        parser.add_argument('-cp', '--solvent_charge', dest='solvent_charge', type=int, default=0, help='Net charge of the solvent molecule')
        parser.add_argument('--c_pelarut', dest='solvent_charge', help=argparse.SUPPRESS)
        parser.add_argument('-ctype','--charge_type',type=str, default='gas', help='Charge type used for charge parameterization.')
        parser.add_argument('-Nump','--max_solvent', dest='max_solvent', type=int, default=100, help='Maximum number of solvent molecules in the solution system. Default = 100.')
        parser.add_argument('--NumPelarut', dest='max_solvent', help=argparse.SUPPRESS)
        parser.add_argument('-cat','--cation',type=str, default='none',help='Cation used to neutralize the solution-system charge.')
        parser.add_argument('-p', '--pressure', default=1.0, type=float, help='Pressure in bar')
        parser.add_argument('--packmol', type=str, default='/Users/adit/opt/packmol/packmol')
        # MD restart options
        parser.add_argument('-traj','--traject',type=str, default='../NVT/traject',help='Trajectory file from the previous simulation')
        parser.add_argument('-vel','--velocity',type=str, default='../NVT/velocity',help='Atomic velocity file from the previous simulation')
        parser.add_argument('-inp','--dftbinp',type=str, default='../NVT/dftb.inp',help='dftb.inp file from the previous simulation.')

        # Virtual potential wall options
        parser.add_argument('-soft','--soft',type=str,default='false',help='Use a potential wall? Options: true, false.')
        parser.add_argument('-softtype','--softtype',type=str,default='SPHERE',help='Potential wall type to use. See the DCDFTBMD manual for details.')
        parser.add_argument('-softrange','--softrange',type=float,default=10,help='Potential wall size. Default = 10 angstrom')
        parser.add_argument('-softcenter','--softcenter',type=str,default='COM',help='Potential wall coordinate-center type. Default = COM')
        parser.add_argument('-metarest','--metarest',type=str,default='false',help='Restart the metadynamics simulation? Options: true, false.')
        parser.add_argument('-metafreq','--metafreq',type=int,default=100, help='Add the Gaussian potential every N steps?')
        parser.add_argument('-metaheight','--metaheight',type=float,default=3.0e-3,help='Gaussian potential height in Hartree. Default = 3.0e-3')
        parser.add_argument('-cv','--cvtype',type=str,default='coordnum',help='Collective variable (CV) to use. Options: coordnum, distance, angle, dihedral, distancediff, distanceadd, meandistance, pointplanedistance.')
        parser.add_argument('-metawidth','--metawidth',type=float,default=0.1,help='Gaussian potential width in the same unit as the CV. Default = 0.1')
        parser.add_argument('-pow1','--pow1',type=float,default=6,help='First exponent in the rational coordination-number definition. Default = 6')
        parser.add_argument('-pow2','--pow2',type=float,default=12,help='Second exponent in the rational coordination-number definition. Default = 12')
        parser.add_argument('-rcut','--rcut',type=float,default=1.6,help='Cutoff distance for the coordination-number definition in angstrom. Default = 1.6')
        parser.add_argument('-fesstart','--fesstart',type=float,default=0, help='Minimum CV value. Default = 0.')
        parser.add_argument('-fesend','--fesend',type=float,default=1, help='Maximum CV value. Default = 1.')
        parser.add_argument('-fesbin','--fesbin',type=float,default=0.01,help='CV interval. Default = 0.01')
        parser.add_argument('-ag1','--ag1',type=str,help='First atom group in a CV.')
        parser.add_argument('-ag2','--ag2',type=str,help='Second atom group in a CV.')
        parser.add_argument('-ag3','--ag3',type=str,help='Third atom group in a CV.')
        parser.add_argument('-ag4','--ag4',type=str,help='Fourth atom group in a CV.')
        # DC setup inputs
        parser.add_argument('-bufrad','--bufrad',type=float,default=3.0,help='Buffer radius used in a subsystem. Default: 3.0')
        parser.add_argument('-delta','--delta',type=float,default=3.0,help='Virtual cube edge length used to split subsystems. Default: 3.0')
        parser.add_argument('-opttype','--opttype',type=str,default='bfgs', help='Geometry optimization algorithm for DFTBUP or DCDFTBMD. Default: bfgs. Options: sd, cg, qm, fire.')
        parser.add_argument('-freqtype','--freqtype',type=int,default=1, help='Vibrational frequency calculation type: analytic (1) or numeric (2). Default: 1; option: 2.')
        parser.add_argument('-econv','--econv',type=float,default=1e-6, help='Energy convergence threshold.')
        parser.add_argument('-dconv','--dconv',type=float,default=1e-6, help='Gradient convergence threshold.')
        # Docking preparation inputs
        parser.add_argument('-ligname','--ligname',type=str,help='Ligand name whose structure should be extracted')
        parser.add_argument('-ligand','--ligand',type=str,help='Ligand file in .mol2 format. Use .xyz if the ligand is not a native ligand.')
        parser.add_argument('-dockrange','--dockrange',type=float,default=10,help='Radius around the native ligand treated as the active site.')
        parser.add_argument('-chargetype','--chargetype',type=str,default='qtpie',help='Partial charge type for the ligand. Options: qtpie, gasteiger, eem, eem2015ba, eem2015bm, eem2015bn, eem2015ha, eem2015hm, eem2015hn, eqeq, mmff94, and qeq.')
        parser.add_argument('-calcrmsd','--calcrmsd',type=str,default='no',help='Calculate RMSD during docking?')
        parser.add_argument('-nlig','--nligands',type=int,help='Number of ligands to dock.')
        # Implicit solvent model
        parser.add_argument('-solvent','--solvent',type=str,default='none',help='Solvent used in the calculation.')
        parser.add_argument('-solvtype','--solvtype',type=str,default='CPCM', help='Implicit solvent model to use. Options: CPCM, CPCMC, and GBSA.')
        parser.add_argument('-cpcmsurf','--cpcmsurface',type=str,default='VDW',help='Point-charge scheme model for implicit solvent modeling. Options: VDW and SES.')
        parser.add_argument('-draco','--draco',type=bool,default=False,help='Use the DRACO model? Default: False.')
        parser.add_argument('-draco_c','--draco_charges',type=str,default='eeq',help='Charge type for the DRACO model. Default: eeq; alternative: ceh.')
        # Input for the solvator module in Orca6
        parser.add_argument('-solvator','--solvator',type=bool,default=False, help='Use explicit solvent? Default: False.')
        parser.add_argument('-nsolv','--nsolv',type=int,default=5, help='Number of solvent molecules used in the explicit solvent model. Default: 5.')
        parser.add_argument('-solventfile','--solventfile',type=str,default='none',help='Solvent file to use when the solvent is not available in the ALPB model.')
        parser.add_argument('-solvprint','--solvprint',type=str,default='NORMAL',help='Solvator output detail level. Default: NORMAL; options: LOW, HIGH.')
        parser.add_argument('-randomsolv','--randomsolv',type=str, default='True', help='Place solvent molecules randomly? Default: False.')
        parser.add_argument('-fixsolute','--fixsolute',type=str, default='True',help='Keep the solute position fixed during solvation? Default: True.')
        parser.add_argument('-use_eeq','--use_eeq',type=str, default='True', help='Use the EEQ charge model in the stochastic model? Default: True.')
        parser.add_argument('-droplet','--droplet',type=str,default='False',help='Build a droplet model? Default: False.')
        parser.add_argument('-r_droplet','--droplet_radius',type=float,default=8.0, help='Droplet radius in angstrom. Default: 10.0.')
        # DOCKER module in Orca 6
        parser.add_argument('-guest','--guest',type=str, default='none',help='File for docking with Orca.')
        parser.add_argument('-guestcharge','--guestcharge',type=int, default=0,help='Charge of the ligand or guest molecule to dock. Default: 0.')
        parser.add_argument('-docklevel','--docklevel',type=str,default='NORMAL', help='Docking accuracy level. Default: NORMAL. Options: SCREENING, COMPLETE.')
        parser.add_argument('-nrepeatguest','--nrepeatguest',type=int,default=1, help='Number of ligands included in docking. Default: 1.')
        parser.add_argument('-cumulativeguest','--cumulativeguest',type=str,default='False',help='Update the ligand file used for docking. Default: False.')
        parser.add_argument('-fixhost','--fixhost',type=str,default='False', help='Do not optimize the host structure? Default: False.')
        parser.add_argument('-evpes','--evpes',type=str,default='GFNFF',help='Method used for docking. Default: GFNFF. Options: GFNFF, GFN0XTB, GFN1XTB, GFN2XTB.')
        parser.add_argument('-nopt','--nopt',type=int,default=10,help='Number of structures to optimize after docking. Default: 10.')
        parser.add_argument('-no_opt','--no_opt',type=str,default='False',help='Skip optimization after docking. Default: False.')
        # GOAT module related in Orca 6
        parser.add_argument('-goat_iter','--goat_iter',type=int, default=128, help='Maximum GOAT iterations. Default: 128.')
        parser.add_argument('-goat_opt_iter','--goat_opt_iter',type=int,default=256,help='Maximum geometry optimizations per GOAT iteration. Default: 256.')
        parser.add_argument('-skip_initopt','--skip_initopt',type=str,default='False', help='Skip geometry optimization before GOAT. Default: False.')
        parser.add_argument('-randomseed','--randomseed',type=str,default='True',help='Use random-number sampling in GOAT? Default: True.')
        parser.add_argument('-readensemble','--readensemble',type=str,default='none',help='Conformer ensemble file, if available, in GOAT output format.')
        parser.add_argument('-autowall','--autowall',type=str,default='False',help='Automatically add a potential wall about 5 angstrom from the molecular center of mass. Default: False.')
        parser.add_argument('-mintemplist','--mintemplist',type=str,default='none',help='Enter four comma-separated numbers that define temperatures for initializing basic workers. Leave empty if unknown.')
        parser.add_argument('-nworkers','--nworkers',type=str,default='AUTO',help='Number of workers to use. Default: AUTO. Options: multiples of 4 based on initialization temperatures.')
        parser.add_argument('-maxitermult','--maxitermult',type=str,default='none',help='Geometry-optimization multiplier per worker. Enter a number if needed.')
        parser.add_argument('-keepworker','--keepworker',type=str,default='False',help='Keep worker optimization files. Default: False.')
        parser.add_argument('-worker_randstart','--worker_randstart',type=str,default='True', help='Start workers randomly. Default: True.')
        parser.add_argument('-up_atoms','--uphill_atoms',type=str,default='none',help='Run GOAT only for selected atoms. For atoms 1-3, 5, and 14, enter zero-based indices 0:2, 4, 13 in braces.')
        parser.add_argument('-gfn_up','--gfn_uphill',type=str,default='GFNFF',help='XTB method used to vary conformers. Default: GFNFF. Options: GFN0XTB, GFN1XTB, GFN2XTB.')
        parser.add_argument('-align','--align',type=str,default='False',help='Compare conformer energies with the lowest conformer energy. Default: False.')
        parser.add_argument('-en_diff','--en_diff',type=float,default=0.5,help='Energy difference between conformers in kcal/mol. Default: 0.5.')
        parser.add_argument('-max_en','--max_en',type=float,default=6.0,help='Maximum conformer energy to search in kcal/mol. Default: 6.0.')
        parser.add_argument('-max_S','--max_entropy',type=str,default='False',help='Use free energy as the GOAT convergence criterion? Default: False.')
        parser.add_argument('-conf_temp','--conf_temp',type=float,default=298.15,help='Temperature in Kelvin used for free-energy calculations. Default: 298.15.')
        parser.add_argument('-min_delta_S','--min_delta_S',type=float,default=0.1, help='Minimum entropy difference in cal/mol/K for GOAT convergence. Default: 0.1.')
        parser.add_argument('-conf_degen','--conf_degen',type=str,default='AUTO',help='Number of conformer degeneracy states. Default: AUTO. Options: an integer such as 2, AUTO, or AUTOMAX.')
        parser.add_argument('-free_heteroatoms','--free_heteroatoms',type=str,default='False',help='Relax all atoms except H and C. Default: False.')
        parser.add_argument('-free_nonh_atoms','--free_nonh_atoms',type=str,default='False',help='Relax all non-hydrogen atoms. Default: False.')
        parser.add_argument('-free_fragments','--free_fragments',type=str,default='False',help='Relax between molecular fragments. Default: False.')
        parser.add_argument('-freeze_bonds','--freeze_bonds',type=str,default='True',help='Freeze bonds during GOAT. Default: True.')
        parser.add_argument('-freeze_angles','--freeze_angles',type=str,default='False',help='Freeze bond angles during GOAT. Default: False.')
        parser.add_argument('-freeze_cistrans','--freeze_cistrans',type=str,default='False',help='Freeze cis-trans isomers during GOAT. Default: False.')
        parser.add_argument('-freeze_amides','--freeze_amides',type=str,default='False',help='Freeze amide groups during GOAT. Default: False.')
        parser.add_argument('-maxcoordnum','--maxcoordnum',type=str,default='none',help='Maximum coordination numbers in the format AtomLabel1,CoordinationNumber1,AtomLabel2,CoordinationNumber2,etc. Default: none.')
        parser.add_argument('-max_topo_diff','--max_topo_diff',type=str,default='none',help='Maximum topology difference, if desired. Default: none.')
        # Protein MD simulation inputs
        parser.add_argument('-protein','--protein',type=str,help='Protein structure in PDB format')
        # Reaction-path estimation inputs using xTB
        parser.add_argument('-nrun','--nrun',type=int,default=1,help='Number of path-sampling runs. Default: 1.')
        parser.add_argument('-npoint','--npoint',type=int,default=25,help='Number of points for reaction-path interpolation. Default: 25.')
        parser.add_argument('-anopt','--anopt',type=int,default=10,help='Maximum number of geometry optimization steps. Default: 10.')
        parser.add_argument('-kpush','--kpush',type=float,default=0.003,help='Scale factor for RMSD variation. Default: 0.003 atomic unit.')
        parser.add_argument('-kpull','--kpull',type=float,default=-0.015,help='Spring constant used to pull atomic positions. Default: -0.015 atomic unit.')
        parser.add_argument('-ppull','--ppull',type=float,default=0.05,help='Optimized pulling spring strength. Default: 0.05 atomic unit.')
        parser.add_argument('-alp','--alp',type=float,default=1.2,help='Gaussian potential width in angstrom. Default: 1.2 Angstrom.')
        # Geometry scans using standalone xTB
        parser.add_argument('-dist','--distance',type=str,default='None',help='Distance between two atoms in the format: Serial1,Serial2,Distance. Example: 4,1,1.5.')
        parser.add_argument('-ang','--angle',type=str,default='None',help='Angle between three atoms in the format: Serial1,Serial2,Serial3,Angle. Example: 4,1,3,180.')
        parser.add_argument('-dih','--dihedral',type=str, default='None',help='Dihedral angle between four atoms in the format: Serial1,Serial2,Serial4,Dihedral. Example: 4,1,3,2,120.')
        parser.add_argument('-scanmode','--scanmode',type=str,default='None',help='Geometry scan mode. Options: concerted, sequential.')
        parser.add_argument('-scan','--scan',type=str,default='None',help='Scan range in the format: Point1,Point2,NumberOfPoints. Example: 2.5,1.0,100.')
        # Konstrain and Fixing Atom pada Program XTB Standalone
        parser.add_argument('-fixatm','--fixedatoms',type=str,default='None',help='Atom labels to fix.')
        parser.add_argument('-fixele','--fixedelements',type=str,default='None',help='Element symbols to fix.')
        # NEB calculation inputs
        parser.add_argument('-produk','--produk',type=str,help='Product structure used for NEB interpolation in Cartesian coordinates.')
        parser.add_argument('-trans','--transitionstate',default='None',type=str,help='Estimated transition-state structure in Cartesian coordinates.')
        # IRC inputs
        parser.add_argument('-irciter','--irciter',type=int,default=20,help='Maximum Orca IRC iterations.')
        parser.add_argument('-printlevel','--printlevel',type=str,default='1',help='Print level in Orca IRC. Default=1')
        parser.add_argument('-inithess','--inithess',type=str,default='Read',help='Hessian initialization mode. Default: Read.')
        parser.add_argument('-grid','--grid',type=int,default=2,help='Grid size for Orca integration.')
        parser.add_argument('-finalgrid','--finalgrid',type=int,default=4,help='Final grid size for Orca integration.')


        # Time-dependent calculation inputs
        parser.add_argument('-nr','--nroots',type=int,default=5,help='Number of active orbitals in the time-dependent calculation.')
        parser.add_argument('-tda','--tda',type=str,default='false',help='Use the Tamm-Dancoff approximation? Default = false.')
        # TD-DFTB calculation inputs
        parser.add_argument('-ts','--targetstate',type=int,default=0, help='Target transition orbital.')
        parser.add_argument('-multtrans','--multtrans',type=int,default=1, help='Spin multiplicity of the electronic transition.')
        parser.add_argument('-ocsstr','--ocsstr',type=str,default='true', help='Calculate oscillator strength and electronic transition dipole moments.')
        parser.add_argument('-wt','--writetrans',type=str,default='true', help='Write detailed information about electronic transitions.')
        parser.add_argument('-lc','--longrange',type=str,default='false', help='Apply long-range interaction correction?')
        # Multiscale-method inputs
        parser.add_argument('-qmatoms','--qmatoms',type=str,default='None',help='Indices of atoms in the QM layer. Indices start from zero.')
        parser.add_argument('-activeatoms','--activeatoms',type=str,default='1:-1',help='Active atom indices used for the calculation.')
        parser.add_argument('-hessfile','--hessfile',type=str,default='None',help='Hessian file from geometry optimization or previous calculations.')
        parser.add_argument('-tc','--totalcharge',type=int,default=0,help='Total molecular charge.')
        parser.add_argument('-tmult','--totalmult',type=int,default=1,help='Total molecular spin multiplicity.')
        parser.add_argument('-qm2method','--qm2method',type=str,default='None',help='Custom method for the QM2 layer')
        parser.add_argument('-qm2basis','--qm2basis',type=str,default='None',help='Custom basis set for the QM2 layer')
        # Solid-state input information
        parser.add_argument('-kpts','--kpts',type=str,default='1x1x1',help='K-point information to use, written as 1x1x1, 2x2x2, etc.')
        # Atom-in-molecules calculation inputs
        parser.add_argument('-aim','--aim',type=str, default='false',help='Run AIM calculation for non-covalent interactions?')
        # Input terkait penggunaan Quantum-Espresso
        parser.add_argument('-mode','--mode',type=str,default='from_scratch',help='Calculation mode in Quantum Espresso. Default: from_scratch. Options: from_scratch, restart. ')
        parser.add_argument('-pseudo','--pseudo',type=str,default='/home/adit/opt/qe-7.0/pseudo',help='Folder containing pseudopotential files.')
        parser.add_argument('-outdir','--outdir',type=str,default='./out',help='Output folder.')
        parser.add_argument('-unit','--unit',type=str,default='angstrom',help='Unit used for cell parameters and atomic positions. Default: angstrom. Options: angstrom, bohr')
        parser.add_argument('-bravais','--bravais',type=int,default=0,help='Bravais index used to identify the crystal in Quantum Espresso.')
        parser.add_argument('-ecutwfc','--ecutwfc',type=float,default=60.0,help='Kinetic-energy cutoff for wavefunctions in Ry. Default: 60.0 Ry.')
        parser.add_argument('-ecutrho','--ecutrho',type=float,default=720.0,help='Kinetic-energy cutoff for charge density and potential in Ry. Default: 720.0 Ry.')
        parser.add_argument('-mix','--mixing_beta',type=float,default=0.7,help='Mixing coefficient for self-consistency.')
        parser.add_argument('-conv_thr','--conv_thr',type=float,default=1e-8,help='Convergence threshold.')
        parser.add_argument('-dftfunc','--dftfunc',type=str,default='pbe',help='DFT functional to use. Default: pbe')
        parser.add_argument('-extpseudo','--extpseudo',type=str,default='UPF',help='Pseudopotential file extension. Default: UPF.')
        parser.add_argument('-optalgo','--optalgo',type=str,default='bfgs',help='Geometry optimization algorithm. Default: bfgs. Options: damp, fire, verlet, langevin, langevin-smc, beeman.')
        parser.add_argument('-cpress','--cellpress',type=float,default=0.0,help='Cell pressure in kilobar used in Quantum Espresso. Default: 0.0.')
        parser.add_argument('-press_conv','--press_conv_thr',type=float,default=0.5,help='Convergence criterion for cell pressure. Default=0.5 kbar.')
        parser.add_argument('-nband','--nband',type=int,default=8,help='Number of energy levels to plot in the DOS.')
        parser.add_argument('-occ','--occ',type=str,default='tetrahedra',help='Smearing method to use. Default: tetrahedra. Options: smearing, tetrahedra_lin, tetrahedra_opt, fixed, from_input.')
        parser.add_argument("-q","--queue",type=str,default="true",help="Use the queue system? Default: true")

        opt = parser.parse_args(argv)

        # Use molecules supplied as SMILES when no coordinate-file extension is present
        coordinate_extensions = ('.xyz', '.pdb', 'POSCAR', '.vasp', '.poscar', '.gen')
        if any(ext in opt.input for ext in coordinate_extensions):
            geom = opt.input
        elif '.mol2' in opt.input:
            if opt.queue == "true":
                with open('run_babel.sh','w') as fout:
                    print("""#!/bin/bash
        #SBATCH --nodes=1
        #SBATCH --ntasks=1
        #SBATCH --cpus-per-task=1
        #SBATCH --time=168:0:0
        export OMP_NUM_THREADS={}
        cd $PWD
        obabel {} -O geom.xyz""".format(opt.nproc,opt.input),file=fout)
                os.system('sbatch run_babel.sh')
            else:
                with open('run_babel.sh','w') as fout:
                    print("""#!/bin/bash
        export OMP_NUM_THREADS={}
        cd $PWD
        obabel {} -O geom.xyz""".format(opt.nproc,opt.input),file=fout)
                os.system("chmod +x run_babel.sh")
                os.system('./run_babel.sh')
            geom = 'geom.xyz'
        elif ('.mol2' not in opt.input and '.xyz' not in opt.input and '.pdb' not in opt.input and '.vasp' not in opt.input and '.poscar' not in opt.input and 'POSCAR' not in opt.input and '.gen' not in opt.input):
            os.system("echo '{}' > geom.smi".format(opt.input))
            if opt.queue == "true":
                with open('run_babel.sh','w') as fout:
                    print("""#!/bin/bash
            #SBATCH --nodes=1
            #SBATCH --ntasks=1
            #SBATCH --cpus-per-task=1
            #SBATCH --time=168:0:0
            export OMP_NUM_THREADS={}
            cd $PWD
            obabel geom.smi -O geom.xyz --gen3d""".format(opt.nproc),file=fout)
                os.system('sbatch run_babel.sh')
            else:
                with open('run_babel.sh','w') as fout:
                    print("""#!/bin/bash
            export OMP_NUM_THREADS={}
            cd $PWD
            obabel geom.smi -O geom.xyz --gen3d""".format(opt.nproc),file=fout)
                os.system("chmod +x run_babel.sh")
                os.system('./run_babel.sh')
            while not os.path.exists('geom.xyz'):
                time.sleep(3)
            geom = 'geom.xyz'
        ### ORCA
        if opt.software == 'orca':
            orca(opt.job,opt.method,opt.nproc,geom,opt.charge,opt.mult,opt.scalefreq,opt.temp,opt.pressure,opt.nroots,opt.tda,opt.solvent,opt.constraints,opt.qmatoms,opt.totalcharge,opt.totalmult,opt.qm2method,opt.qm2basis,opt.activeatoms,opt.hessfile,opt.dispersion,opt.aim,opt.produk,opt.transitionstate,opt.irciter,opt.printlevel, opt.inithess,opt.grid, opt.finalgrid,opt.iter,opt.solvtype,opt.cpcmsurface,opt.draco,opt.draco_charges,opt.solvator,opt.nsolv,opt.solventfile,opt.solvprint,opt.randomsolv,opt.fixsolute,opt.use_eeq,opt.droplet,opt.droplet_radius,opt.guest,opt.guestcharge,opt.docklevel,opt.nrepeatguest,opt.cumulativeguest,opt.fixhost,opt.evpes,opt.nopt,opt.no_opt,opt.goat_iter,opt.goat_opt_iter,opt.skip_initopt,opt.randomseed,opt.readensemble,opt.autowall,opt.mintemplist,opt.nworkers,opt.maxitermult,opt.keepworker,opt.worker_randstart,opt.uphill_atoms,opt.gfn_uphill,opt.align,opt.en_diff,opt.max_en,opt.max_entropy,opt.conf_temp,opt.min_delta_S,opt.conf_degen,opt.free_heteroatoms,opt.free_nonh_atoms,opt.free_fragments,opt.freeze_bonds,opt.freeze_angles,opt.freeze_cistrans,opt.freeze_amides,opt.maxcoordnum,opt.max_topo_diff)

        ### NWChem
        if opt.software == 'nwchem':
            nwchem(opt.job,opt.method,opt.nproc,geom,opt.charge,opt.mult,opt.scalefreq,opt.restart,opt.conv_thr,opt.iter)

        ### DCDFTBMD
        if opt.software == 'dcdftb':
            dcdftb(opt.job,opt.method,geom,opt.charge,opt.mult,opt.dispersion,opt.parapath,opt.temp,opt.pressure,opt.ensemble,opt.thermostat,opt.deltat,opt.nstep,opt.mdprint,opt.a1,opt.a2,opt.a3,opt.b1,opt.b2,opt.b3,opt.c1,opt.c2,opt.c3,opt.restart,opt.traject,opt.velocity,opt.dftbinp,opt.soft,opt.softtype,opt.softrange,opt.softcenter,opt.metarest,opt.metafreq,opt.metaheight,opt.cvtype,opt.metawidth,opt.pow1,opt.pow2,opt.rcut,opt.fesstart,opt.fesend,opt.fesbin,opt.ag1,opt.ag2,opt.ag3,opt.ag4,opt.solvent,opt.nroots,opt.targetstate,opt.multtrans,opt.ocsstr,opt.writetrans,opt.longrange,opt.bufrad,opt.delta,opt.opttype,opt.freqtype,opt.econv, opt.dconv)

        if opt.software == 'dock':
            if opt.job == 'readpdb':
                readpdb(opt.input)
            if opt.job == 'splitpdb':
                splitpdb(opt.input,opt.ligname)
            if opt.job == 'addH':
                addH(opt.input)
            if opt.job == 'addcharge':
                addcharge(opt.input,opt.chargetype)
            if opt.job == 'sphgen':
                sphgen(opt.input)
            if opt.queue == 'true':
                with open('run_sphgen.sh','w') as fout:
                    print("""#!/bin/bash
        #SBATCH --nodes=1
        #SBATCH --ntasks=1
        #SBATCH --cpus-per-task=1
        #SBATCH --time=168:0:0
        export OMP_NUM_THREADS={}
        cd $PWD
        $DOCK_DIR/sphgen
        $DOCK_DIR/sphere_selector protein.sph {} {}""".format(opt.nproc,opt.ligand,opt.dockrange),file=fout)
                os.system("sbatch run_sphgen.sh")
            else:
                with open('run_sphgen.sh','w') as fout:
                    print("""#!/bin/bash
        export OMP_NUM_THREADS={}
        cd $PWD
        $DOCK_DIR/sphgen
        $DOCK_DIR/sphere_selector protein.sph {} {}""".format(opt.nproc,opt.ligand,opt.dockrange),file=fout)
                os.system("chmod +x run_sphgen.sh")
                os.system("./run_sphgen.sh")
            if opt.job == 'showsphere':
                showsphere()
            if opt.job == 'gridgen':
                gridgen(opt.input)
                if opt.queue == "true":
                    with open('run_grid.sh','w') as fout:
                        print("""#!/bin/bash
            #SBATCH --nodes=1
            #SBATCH --ntasks=1
            #SBATCH --cpus-per-task=1
            #SBATCH --time=168:0:0
            export OMP_NUM_THREADS={}
            cd $PWD
            $DOCK_DIR/grid -i grid.in""".format(opt.nproc),file=fout)
                    os.system("sbatch run_grid.sh")
                else:
                    with open('run_grid.sh','w') as fout:
                        print("""#!/bin/bash
            export OMP_NUM_THREADS={}
            cd $PWD
            $DOCK_DIR/grid -i grid.in""".format(opt.nproc),file=fout)
                    os.system("chmod +x run_grid.sh")
                    os.system("./run_grid.sh")
            
            if opt.job == 'rigiddock':
                rigiddock(opt.ligand,opt.calcrmsd)
                if opt.queue == "true":
                    with open('run_rigiddock.sh','w') as fout:
                        print("""#!/bin/bash
            #SBATCH --nodes=1
            #SBATCH --ntasks=1
            #SBATCH --cpus-per-task=1
            #SBATCH --time=168:0:0
            export OMP_NUM_THREADS={}
            cd $PWD
            $DOCK_DIR/dock6 -i rigid.in -o rigid.out""".format(opt.nproc),file=fout)
                    os.system("sbatch run_rigiddock.sh")
                else:
                    with open('run_rigiddock.sh','w') as fout:
                        print("""#!/bin/bash
            export OMP_NUM_THREADS={}
            cd $PWD
            $DOCK_DIR/dock6 -i rigid.in -o rigid.out""".format(opt.nproc),file=fout)
                    os.system("chmod +x run_rigiddock.sh")
                    os.system("./run_rigiddock.sh")
            if opt.job == 'flexdock':
                flexdock(opt.ligand,opt.calcrmsd)
                if opt.queue == "true":
                    with open('run_flexdock.sh','w') as fout:
                        print("""#!/bin/bash
            #SBATCH --nodes=1
            #SBATCH --ntasks=1
            #SBATCH --cpus-per-task=1
            #SBATCH --time=168:0:0
            export OMP_NUM_THREADS={}
            cd $PWD
            $DOCK_DIR/dock6 -i flex.in -o flex.out""".format(opt.nproc),file=fout)
                    os.system("sbatch run_flexdock.sh")
                else:
                    with open('run_flexdock.sh','w') as fout:
                        print("""#!/bin/bash
            export OMP_NUM_THREADS={}
            cd $PWD
            $DOCK_DIR/dock6 -i flex.in -o flex.out""".format(opt.nproc),file=fout)
                    os.system("chmod +x run_flexdock.sh")
                    os.system("./run_flexdock.sh")
            if opt.job == 'translig':
                translig(opt.ligand)

        if opt.job=='sdf2xyz' and opt.software == 'dock':
            sdf2xyz(opt.ligand)

        if opt.job == 'multiflexdock' and opt.software == 'dock':
            multiflexdock(opt.nligands,opt.chargetype)

        if opt.job == 'multiopt' and opt.software == 'dock':
            multiopt(opt.nligands)
        if opt.job == 'checkopt' and opt.software == 'dock':
            checkopt(opt.nligands)

        if opt.software == 'dftb':
            if '.xyz' in opt.input or '.gen' in opt.input:
                geom = opt.input
            elif 'POSCAR' in opt.input or '.poscar' in opt.input:
                poscar2gen(opt.input)
                geom = 'in.gen'
            elif 'vasp' in opt.input:
                vasp2gen(opt.input)
                geom = 'in.gen'

            dftb(geom,opt.job,opt.activeatoms,opt.method,opt.parapath,opt.dispersion,opt.kpts,opt.hcorr)
            if opt.queue == "true":
                with open('run.sh','w') as fout:
                    print("""#!/bin/bash
            #SBATCH --nodes=1
            #SBATCH --ntasks=1
            #SBATCH --cpus-per-task=1
            #SBATCH --time=168:0:0
            export OMP_NUM_THREADS={}
            cd $PWD
            cp cmmd.in dftb_in.hsd
            $DFTB_COMMAND cmmd.in > cmmd.out""".format(opt.nproc),file=fout)
                os.system('sbatch run.sh')
            else:
                with open('run.sh','w') as fout:
                    print("""#!/bin/bash
            export OMP_NUM_THREADS={}
            cd $PWD
            cp cmmd.in dftb_in.hsd
            $DFTB_COMMAND cmmd.in > cmmd.out""".format(opt.nproc),file=fout)
                os.system("chmod +x run.sh")
                os.system('./run.sh')


        if opt.software == 'qe':
            qe(opt.input,opt.job,opt.mode,opt.pseudo,opt.outdir,opt.bravais,opt.unit,opt.ecutwfc,opt.ecutrho,opt.mixing_beta,opt.conv_thr,opt.dftfunc,opt.extpseudo,opt.kpts,opt.optalgo,opt.cellpress,opt.press_conv_thr,opt.nband,opt.occ)

        # RUNNING SCRIPT
        if opt.software == 'orca':
            if opt.queue=="true":
                with open('run.sh','w') as fout:
                    print("""#!/bin/bash
            #SBATCH --nodes=1
            #SBATCH --ntasks=1
            #SBATCH --cpus-per-task={}
            #SBATCH --time=168:0:0
            export LD_LIBRARY_PATH=/home/adit/opt/openmpi411/lib:$LD_LIBRARY_PATH
            export PATH=/home/adit/opt/openmpi411/bin:$PATH
            export OMP_NUM_THREADS=1
            cd $PWD
            $ORCA_COMMAND cmmd.in > cmmd.out --oversubscribe""".format(opt.nproc),file=fout)
                os.system('sbatch run.sh')
            else:
                with open('run.sh','w') as fout:
                    print("""#!/bin/bash
            cd $PWD
            $ORCA_COMMAND cmmd.in > cmmd.out --oversubscribe""",file=fout)
                os.system("chmod +x run.sh")
                os.system('./run.sh')
        if opt.software == 'nwchem':
            if opt.queue=="true":
                with open('run.sh','w') as fout:
                    print("""#!/bin/bash
            #SBATCH --nodes=1
            #SBATCH --ntasks=1
            #SBATCH --cpus-per-task={}
            #SBATCH --time=168:0:0
            export LD_LIBRARY_PATH=/home/adit/opt/openmpi411/lib:$LD_LIBRARY_PATH
            export PATH=/home/adit/opt/openmpi411/bin:$PATH
            export OMP_NUM_THREADS=1
            cd $PWD
            $NWCHEM_COMMAND cmmd.in > cmmd.out""".format(opt.nproc),file=fout)
                os.system('sbatch run.sh')
            else:
                with open('run.sh','w') as fout:
                    print("""#!/bin/bash
            cd $PWD
            $NWCHEM_COMMAND cmmd.in > cmmd.out""",file=fout)
                os.system("chmod +x run.sh")
                os.system('./run.sh')
        if opt.software == 'qe':
            with open('run.sh','w') as fout:
                print("""#!/bin/bash
        #SBATCH --nodes=1
        #SBATCH --ntasks=1
        #SBATCH --cpus-per-task={}
        #SBATCH --time=168:0:0
        export OMP_NUM_THREADS=1
        cd $PWD
        mpirun -np {} $QE_COMMAND < cmmd.in > cmmd.out""".format(opt.nproc,opt.nproc),file=fout)
            os.system('sbatch run.sh')

        if opt.software == 'dcdftb':
            if opt.queue == 'true':
                os.system("cp cmmd.in dftb.inp")
                with open('run.sh','w') as fout:
                    print("""#!/bin/bash
            #SBATCH --nodes=1
            #SBATCH --ntasks=1
            #SBATCH --cpus-per-task=1
            #SBATCH --time=168:0:0
            export OMP_NUM_THREADS={}
            cd $PWD
            $DCDFTB_COMMAND
            mv dftb.out cmmd.out
            mv traject traject.xyz""".format(opt.nproc),file=fout)
                os.system('sbatch run.sh')
            else:
                os.system("cp cmmd.in dftb.inp")
                with open('run.sh','w') as fout:
                    print("""#!/bin/bash
        cd $PWD
        $DCDFTB_COMMAND
        mv dftb.out cmmd.out
        if [ -f traject.xyz ]; then
        mv traject traject.xyz
        fi""",file=fout)
                os.system("chmod +x run.sh")
                os.system('./run.sh')

        if opt.software == 'gromacs':
        	if opt.queue == 'true':
        		with open('run.sh','w') as fout:
        			print("""#!/bin/bash
        #SBATCH --nodes=1
        #SBATCH --ntasks=1
        #SBATCH --cpus-per-task=1
        #SBATCH --time=168:0:0
        export OMP_NUM_THREADS=1
        cd $PWD
        $GROMACS_COMMAND -mt {} -mp {} -ct {} -pt {} -pp {} -l {} -cat {} -gen {} -Nump {} -prod {} -nprod {} -nequil {} -dt {} -ctype  {} -nnpt {} -comp {} -np {} -rc {} -t {}""".format(opt.solute,opt.solvent_molecule,opt.solute_charge,opt.solute_percent,opt.solvent_percent,opt.box_padding,opt.cation,opt.generate_dftbinp,opt.max_solvent,opt.production,opt.nprod,opt.nequil,opt.deltat,opt.charge_type,opt.nnpt,opt.compress,opt.nproc,opt.rcol,opt.temp),file=fout)
        		os.system('sbatch run.sh')
        	else:
        		with open('run.sh','w') as fout:
        			print("""#!/bin/bash
        export OMP_NUM_THREADS=1
        cd $PWD
        $GROMACS_COMMAND -mt {} -mp {} -ct {} -pt {} -pp {} -l {} -cat {} -gen {} -Nump {} -prod {} -nprod {} -nequil {} -dt {} -ctype  {} -nnpt {} -comp {} -np {} -rc {} -t {}""".format(opt.solute,opt.solvent_molecule,opt.solute_charge,opt.solute_percent,opt.solvent_percent,opt.box_padding,opt.cation,opt.generate_dftbinp,opt.max_solvent,opt.production,opt.nprod,opt.nequil,opt.deltat,opt.charge_type,opt.nnpt,opt.compress,opt.nproc,opt.rcol,opt.temp),file=fout)
        		os.system('chmod +x run.sh')
        		os.system('./run.sh')		


        if opt.job == 'proprep' and opt.software == 'gmx':
            proprep(opt.protein)
        if opt.job == 'ligprep' and opt.software == 'gmx':
            ligprep(opt.ligand,opt.charge)

        # Standalone XTB program
        if opt.software == 'xtb':
            xtb(opt.job,geom,opt.nproc,opt.produk,opt.temp,opt.nrun,opt.npoint,opt.anopt,opt.kpush,opt.kpull,opt.ppull,opt.alp,opt.distance,opt.angle,opt.dihedral,opt.scanmode,opt.iter,opt.scan,opt.solvent,opt.charge,opt.mult,opt.method,opt.fixedatoms,opt.fixedelements,opt.queue)


def main(argv=None):
    return CMMDEApplication().run(argv)


if __name__ == '__main__':
    main()
