# wild_md_project

This folder contains the Wildtype MD simulation and analysis workflow.

Commands:

- `python run_openmm_md.py` — run GPU-accelerated OpenMM simulation using Wildtype_1_D.pdb
- `python analyze_md.py` — analyze trajectory.dcd and final.pdb, producing plots and analysis_summary.txt

Requirements:
- openmm
- mdtraj
- MDAnalysis
- matplotlib
- numpy
