# Computational Molecular and Material Design Environment (CMMDE)

## Background
CMMDE lowers the barrier to running common open-source computational chemistry and materials-science software. It can prepare, run, and post-process calculations for:

1. [Orca](https://orcaforum.kofo.mpg.de/app.php/portal)
2. [DFTB+](https://dftbplus.org/)
3. [GROMACS](https://manual.gromacs.org/current/download.html)
4. [DOCK6](https://dock.compbio.ucsf.edu/DOCK_6/index.htm)
5. [DCDFTBMD](http://www.chem.waseda.ac.jp/dcdftbmd/?lang=en)
6. [Quantum Espresso](https://www.quantum-espresso.org/)
7. [xTB](https://github.com/grimme-lab/xtb)
8. [Open Babel](http://openbabel.org/wiki/Main_Page)

## About CMMDE
CMMDE is a Python-based toolkit for running computational jobs and for analyzing, visualizing, and post-processing molecular and materials-design results using free, libre, and open-source applications.

- Core developers: Aditya Wibawa Sakti, Atthar Luqman Ivansyah, Hasan Al Rasyid, Muhamad Abdulkadir Martoprawiro, Aulia Sukma Hutama
- Contributors: Athiya Mahmud Hanna, Arifin, Daniel Sethio
- Core reviewers: Rahmat Gunawan, Imam Siswanto, Parsaoran Siahaan, Nova Pratiwi Indriyani
- Committed users: Yusthinus Thobias Male, Veliyana Londong, Mirella Fonda, Riyanto, Badra Sanditya Rattyananda, Suci Zulaikha Hildayani, Rustaman, Eduardus

The original CMMDE launch was followed by these workshops:

**Saturday, 17 September 2022, 10:00 WIB:**</br>
Computing Server Setup</br>
Link: [https://mki.ac/CMMD-server](https://mki.ac/CMMD-server)

**Saturday, 24 September 2022, 10:00 WIB:**</br>
Workshop on Text-Based CMMDE</br>
Link: [https://mki.ac/CMMDE-text](https://mki.ac/CMMDE-text)

**Saturday, 1 October 2022, 10:00 WIB:**</br>
Workshop on Web-Based CMMDE</br>
Link: [https://mki.ac/CMMDE-web](https://mki.ac/CMMDE-web)

More information: cmmde@mki.or.id

## Requirements
Before installing CMMDE, install `slurm` if you plan to submit computational jobs through a queue system. One straightforward single-node Slurm setup guide is available [here](https://drtailor.medium.com/how-to-setup-slurm-on-ubuntu-20-04-for-single-node-work-scheduling-6cc909574365).

CMMDE also expects the external engines you plan to use, such as Orca, DFTB+, GROMACS, DOCK6, DCDFTBMD, Quantum Espresso, xTB, and Open Babel, to be installed and available through the environment variables used by the scripts.

## Installation
1. Clone the repository:
```bash
git clone https://git.mki.or.id/coredev/cmmde
```

2. Change into the CMMDE directory:
```bash
cd cmmde
```

3. Install CMMDE:
```bash
./install.sh
```

If this error appears:
```bash
FileNotFoundError: [Errno 2] No such file or directory: '/usr/bin/pip3.9'
```

Create the expected `pip3.9` link:
```bash
ln -s /usr/bin/pip /usr/bin/pip3.9
```

4. To run the CMMDE GUI:
```bash
cd cmmde_gui
panel serve gui.py --autoreload
```

## Notes
For the text-based CMMDE tools, steps 1-3 are enough. Step 4 is only needed for the graphical user interface. The GUI requires `panel-chemistry` version `0.0.11`:

```bash
pip install -Iv panel-chemistry==0.0.11
```

## Command-Line Usage
The main command is `cmmde.py`. It accepts molecular or materials input, prepares the selected calculation, writes the relevant input files, and runs the external engine either directly or through Slurm.

Common examples:

```bash
cmmde.py -i geom.xyz -s orca -j opt -m XTB2 -np 4
cmmde.py -i "O" -s xtb -j opt -m GFN2-xTB -q false
cmmde.py -i POSCAR -s qe -j opt -kpts 2x2x2
```

Use `cmmdepre.py` for preparation tasks such as SMILES conversion, supercells, slabs, adsorbate placement, and cluster generation:

```bash
cmmdepre.py -j smi2xyz -i "CCO"
cmmdepre.py -j surface -i bulk.vasp -hkl 111 -s 2x2 -n 4
cmmdepre.py -j cluster -e Au -t icosahedron -n 3 -lc 4.08
```

## Generated Files
Typical CMMDE runs create files such as:

- `cmmd.in`: input file for the selected computational engine.
- `cmmd.out`: calculation output.
- `run.sh`: generated run script.
- `geom.xyz`: generated or converted geometry file.
- `cmmd_property.txt`: extracted property summary, when supported.

Generated calculation outputs and example results are intentionally kept separate from source code changes.
