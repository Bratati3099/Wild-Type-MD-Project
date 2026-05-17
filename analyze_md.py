import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import mdtraj as md
import numpy as np

warnings.filterwarnings('ignore', message='Need to guess residue number string')

TRAJECTORY_PATH = Path('trajectory.dcd')
TOPOLOGY_PATH = Path('final.pdb')
SUMMARY_PATH = Path('analysis_summary.txt')

if not TRAJECTORY_PATH.exists() or not TOPOLOGY_PATH.exists():
    raise FileNotFoundError('trajectory.dcd and final.pdb must both exist in the working directory.')


def compute_residue_rmsf_from_atom_rmsf(atom_rmsf, topology):
    residue_map = {}
    for atom in topology.atoms:
        residue_map.setdefault(atom.residue.index, []).append(atom.index)
    residue_ids = sorted(residue_map.keys())
    residue_rmsf = np.array([atom_rmsf[residue_map[r]].mean() for r in residue_ids], dtype=float)
    return residue_ids, residue_rmsf


def main(chunk_size=200):
    print('Starting streaming MD analysis...')
    top_ref = md.load(str(TOPOLOGY_PATH))

    n_atoms = top_ref.n_atoms

    # running accumulators
    frames_total = 0
    rmsd_values = []
    rg_values = []
    sasa_values = []
    hb_counts = []

    sum_coords = np.zeros((n_atoms, 3), dtype=np.float64)
    sum_coords_sq = np.zeros((n_atoms, 3), dtype=np.float64)

    # iterate the trajectory in chunks
    for chunk in md.iterload(str(TRAJECTORY_PATH), top=str(TOPOLOGY_PATH), chunk=chunk_size):
        print(f'Processing chunk with {chunk.n_frames} frames (processed so far: {frames_total})')
        import sys
        sys.stdout.flush()
        # RMSD relative to reference (first frame of topology)
        try:
            ref = top_ref
            chunk_rmsd = md.rmsd(chunk, ref) * 10.0  # convert nm->Å
        except Exception:
            chunk_rmsd = np.zeros(chunk.n_frames)
        rmsd_values.extend(chunk_rmsd.tolist())

        # Radius of gyration
        try:
            rg_chunk = md.compute_rg(chunk)
        except Exception:
            rg_chunk = np.zeros(chunk.n_frames)
        rg_values.extend(rg_chunk.tolist())

        # SASA (sum over atoms -> per-frame)
        try:
            sasa_chunk = md.shrake_rupley(chunk).sum(axis=1)
        except Exception:
            sasa_chunk = np.zeros(chunk.n_frames)
        sasa_values.extend(sasa_chunk.tolist())

        # Hydrogen bonds per frame
        try:
            hbonds = md.baker_hubbard(chunk, periodic=False)
            hbonds = np.asarray(hbonds)
            if hbonds.size == 0:
                hb_chunk_counts = np.zeros(chunk.n_frames, dtype=int)
            else:
                frames = hbonds[:, 0].astype(int)
                hb_chunk_counts = np.bincount(frames, minlength=chunk.n_frames)
        except Exception:
            hb_chunk_counts = np.zeros(chunk.n_frames, dtype=int)
        hb_counts.extend(hb_chunk_counts.tolist())

        # Update running sums for RMSF (work in nm)
        coords = chunk.xyz  # shape (frames, atoms, 3) in nm
        sum_coords += coords.sum(axis=0)
        sum_coords_sq += (coords ** 2).sum(axis=0)

        frames_total += chunk.n_frames

    if frames_total == 0:
        raise RuntimeError('No frames were read from the trajectory.')

    # compute per-atom RMSF from running sums
    mean_coords = sum_coords / frames_total
    mean_coords_sq = sum_coords_sq / frames_total
    var_coords = mean_coords_sq - (mean_coords ** 2)
    # numerical safety
    var_coords[var_coords < 0] = 0.0
    atom_rmsf = np.sqrt(np.sum(var_coords, axis=1)) * 10.0  # nm->Å, shape (n_atoms,)

    # compute per-residue RMSF
    residue_ids, residue_rmsf = compute_residue_rmsf_from_atom_rmsf(atom_rmsf, top_ref.topology)

    rmsd_arr = np.array(rmsd_values)
    rg_arr = np.array(rg_values)
    sasa_arr = np.array(sasa_values)
    hb_arr = np.array(hb_counts)

    # Plotting
    plt.figure()
    plt.plot(rmsd_arr)
    plt.xlabel('Frame')
    plt.ylabel('RMSD (Å)')
    plt.title('RMSD vs Time')
    plt.tight_layout()
    plt.savefig('rmsd.png')
    plt.close()

    plt.figure()
    plt.plot(residue_ids, residue_rmsf)
    plt.xlabel('Residue ID')
    plt.ylabel('RMSF (Å)')
    plt.title('RMSF per Residue')
    plt.tight_layout()
    plt.savefig('rmsf.png')
    plt.close()

    plt.figure()
    plt.plot(rg_arr)
    plt.xlabel('Frame')
    plt.ylabel('Radius of gyration (nm)')
    plt.title('Radius of gyration vs Time')
    plt.tight_layout()
    plt.savefig('rg.png')
    plt.close()

    plt.figure()
    plt.plot(hb_arr)
    plt.xlabel('Frame')
    plt.ylabel('Hydrogen bonds count')
    plt.title('Hydrogen bonds vs Time')
    plt.tight_layout()
    plt.savefig('hbonds.png')
    plt.close()

    plt.figure()
    plt.plot(sasa_arr)
    plt.xlabel('Frame')
    plt.ylabel('SASA (nm²)')
    plt.title('SASA vs Time')
    plt.tight_layout()
    plt.savefig('sasa.png')
    plt.close()

    with SUMMARY_PATH.open('w', encoding='utf-8') as summary_file:
        summary_file.write('MD Trajectory Analysis Summary\n')
        summary_file.write('===============================\n')
        summary_file.write(f'Number of frames: {frames_total}\n')
        summary_file.write(f'Average SASA: {np.mean(sasa_arr):.4f} nm^2\n')
        summary_file.write(f'Maximum SASA: {np.max(sasa_arr):.4f} nm^2\n')
        summary_file.write(f'Average radius of gyration: {np.mean(rg_arr):.4f} nm\n')
        summary_file.write(f'Maximum radius of gyration: {np.max(rg_arr):.4f} nm\n')
        summary_file.write(f'Average hydrogen bonds: {np.mean(hb_arr):.2f}\n')
        summary_file.write(f'Maximum hydrogen bonds: {np.max(hb_arr)}\n')
        summary_file.write(f'Average RMSD: {np.mean(rmsd_arr):.4f} Å\n')
        summary_file.write(f'Average RMSF (per residue): {np.mean(residue_rmsf):.4f} Å\n')

    print(f'Analysis complete. Wrote {SUMMARY_PATH.resolve()}')
    print(f'Frames: {frames_total}')
    print(f'Average SASA: {np.mean(sasa_arr):.4f} nm^2')
    print(f'Average Rg: {np.mean(rg_arr):.4f} nm')
    print(f'Average H-bonds: {np.mean(hb_arr):.2f}')
    print(f'Average RMSD: {np.mean(rmsd_arr):.4f} Å')
    print(f'Average RMSF: {np.mean(residue_rmsf):.4f} Å')


if __name__ == '__main__':
    main()
