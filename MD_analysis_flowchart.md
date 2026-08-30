# MD Analysis Flowchart — wild_md_project

Below is a concise flowchart and plain-language mapping of every output generated in this project (also applies to `cu_md_project`). The diagram uses Mermaid; renderable in many Markdown viewers.

```mermaid
flowchart TD
  A[Inputs: final.pdb + trajectory.dcd] --> B[Run MD: run_openmm_md.py]
  B --> C[Trajectory files: trajectory.dcd, final.pdb, run_openmm_log.txt]
  A --> D[Trajectory Analysis: analyze_md.py / write_summary.py]
  D --> E1[rmsd.png]
  D --> E2[rmsf.png]
  D --> E3[rg.png]
  D --> E4[hbonds.png]
  D --> E5[sasa.png]
  D --> E6[analysis_summary.txt]
  A --> F[MM/GBSA: compute_mmgbsa.py]
  F --> G[mmgbsa_binding_free_energy.txt]
  C --> H[Logs: analyze_log.txt, analyze_stdout.txt, write_summary_log.txt]

  style A fill:#f9f,stroke:#333,stroke-width:1px
  style D fill:#9f9,stroke:#333,stroke-width:1px
  style F fill:#9ff,stroke:#333,stroke-width:1px
  style G fill:#ff9,stroke:#333,stroke-width:1px
```

**Plain-language mapping (what was performed to create each output)**

- **trajectory.dcd, final.pdb**: Produced by `run_openmm_md.py` (OpenMM simulation). These are the simulation trajectory (DCD) and final coordinates (PDB).

- **run_openmm_log.txt**: Text log from `run_openmm_md.py` capturing simulation progress and environment messages.

- **rmsd.png**: Per-frame RMSD plot. Calculated by `analyze_md.py` / `write_summary.py` using `md.rmsd(traj, ref)`; values converted from nm to Å by multiplying by 10. Plotted vs frame.

- **rmsf.png**: Per-residue RMSF plot. RMSF computed from coordinate variance across frames: per-atom RMSF = sqrt(Var(x,y,z)) then averaged by residue. Values returned in Å.

- **rg.png**: Radius of gyration vs time. Computed with `md.compute_rg(chunk)` in units of nm and plotted per frame.

- **hbonds.png**: Hydrogen bonds count vs time. Hydrogen bonds detected per frame with `md.baker_hubbard(traj, periodic=False)` then binned per frame to get counts.

- **sasa.png**: Solvent accessible surface area vs time. Per-frame SASA computed with `md.shrake_rupley(traj)`; per-frame value is the sum over atoms (nm²).

- **analysis_summary.txt**: Human-readable summary produced by `analyze_md.py` / `write_summary.py`. Contains: number of frames, average & max SASA, average & max Rg, average & max H-bonds, average RMSD, average RMSF (per residue). Values are statistical aggregates (mean, max, std where applicable) from the per-frame arrays described above.

- **mmgbsa_binding_free_energy.txt**: Produced by `compute_mmgbsa.py`. Procedure:
  - Load trajectory (`md.load_dcd`) and topology (`final.pdb`).
  - Select atoms for complex (protein + Cu), receptor (protein), ligand (Cu).
  - Convert selections to OpenMM Topology and build systems using `ForceField` with implicit OBC2 (`implicit/obc2.xml`) and NoCutoff nonbonded.
  - For each frame: create an OpenMM `Context`, set positions, evaluate `getState(getEnergy=True)` to obtain potential energy (kJ/mol) for complex, receptor, ligand.
  - Compute dG(frame) = E_complex - E_receptor - E_ligand. Write per-frame energies and summary statistics (average dG, standard deviation) to the text file. Also reports kcal/mol conversion.

- **analyze_log.txt, analyze_stdout.txt, write_summary_log.txt**: Runtime outputs and logs from analysis scripts; they record errors, warnings, and printed statistics.

**Notes for research-paper use**

- Units: RMSD and RMSF are reported in Å (nm multiplied by 10). Rg in nm. SASA in nm². Energies in kJ/mol and converted to kcal/mol in the MM/GBSA output.
- MD analysis uses streaming/chunked processing (`md.iterload(chunk=...)`) to handle large trajectories without loading all frames into memory.
- MM/GBSA here is a single-trajectory energy decomposition using OpenMM potential energies with an implicit solvent model (OBC2). This is an approximate estimate; detail methodology and limitations in the Methods section of your paper.

---

Saved files:
- [wild_md_project/MD_analysis_flowchart.md](wild_md_project/MD_analysis_flowchart.md)

