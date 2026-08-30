# MD Workflow: Input to Final Results

This document explains the `wild_md_project` workflow in simple steps. The main input is the starting structure file and the same analysis procedure is used.

## 1. Input files
- `Wildtype_1_D.pdb` — the starting protein structure.
- `run_openmm_md.py` — the MD simulation script.
- `analyze_md.py` — the analysis script.
- `compute_mmgbsa.py` — the binding energy calculation script.

## 2. Run molecular dynamics simulation
Command:
```bash
python run_openmm_md.py
```
What happens:
- The script reads the input PDB file.
- It prepares the OpenMM system and runs the simulation.
- It saves the trajectory and final structure.

Outputs produced:
- `trajectory.dcd` — the MD trajectory file.
- `final.pdb` — the final structure.
- `run_openmm_log.txt` — simulation log.

## 3. Compute MD analysis results
Command:
```bash
python analyze_md.py
```
What happens:
- The script loads `trajectory.dcd` and `final.pdb`.
- It calculates:
  - RMSD over time,
  - RMSF per residue,
  - radius of gyration,
  - hydrogen bonds,
  - SASA.
- It writes plots and summary statistics.

Outputs produced:
- `rmsd.png`
- `rmsf.png`
- `rg.png`
- `hbonds.png`
- `sasa.png`
- `analysis_summary.txt`

## 4. What is calculated in `analysis_summary.txt`?
The summary file contains:
- Total number of frames.
- Average and maximum SASA.
- Average and maximum radius of gyration.
- Average and maximum hydrogen bonds.
- Average RMSD.
- Average RMSF per residue.

## 5. Compute binding energy estimate
Command:
```bash
python compute_mmgbsa.py
```
What happens:
- The script loads the same trajectory and structure.
- It creates three systems:
  - complex = protein + copper,
  - receptor = protein,
  - ligand = copper.
- It computes energies for each frame and obtains:
  - `dG = E_complex - E_receptor - E_ligand`

Output produced:
- `mmgbsa_binding_free_energy.txt`

## 6. Why this is useful
- The MD trajectory files are the raw simulation output.
- The plots explain structural behavior over time.
- The text summary is a quick report for research.
- The MM/GBSA file estimates binding energy between the protein and the copper ion.
