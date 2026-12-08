"""AutoDock Vina v1.2.5 positive-control docking of Celecoxib into human PTGS2 (PDB: 5KIR).

Uses identical grid geometry and search parameters as the botanical lead docking matrix:
- Receptor: 5KIR chain A (human PTGS2/COX-2)
- Box center: (23.206, 1.318, 34.259) A (co-crystallized rofecoxib centroid)
- Box size: 24 x 24 x 24 A
- Exhaustiveness: 8, Modes: 9, Seed: 42
"""

from pathlib import Path
from vina import Vina


def main() -> None:
    repo_root = Path(__file__).resolve().parent.parent
    rec_path = repo_root / "02_molecular_docking" / "receptors_and_ligands" / "5KIR_receptor.pdbqt"
    lig_path = repo_root / "02_molecular_docking" / "receptors_and_ligands" / "celecoxib.pdbqt"
    out_dir = repo_root / "figures_reproduced"
    out_dir.mkdir(exist_ok=True)
    out_pdbqt = out_dir / "celecoxib_5KIR_reproduced.pdbqt"

    v = Vina(sf_name="vina", seed=42, verbosity=1)
    v.set_receptor(str(rec_path))
    v.set_ligand_from_file(str(lig_path))
    v.compute_vina_maps(center=[23.206, 1.318, 34.259], box_size=[24, 24, 24])
    v.dock(exhaustiveness=8, n_poses=9)
    v.write_poses(str(out_pdbqt), n_poses=9, overwrite=True)

    energies = v.energies(n_poses=9)
    print("\n=== Celecoxib -> PTGS2 (5KIR) AutoDock Vina v1.2.5 Energies ===")
    for idx, row in enumerate(energies, 1):
        print(f"Mode {idx}: Affinity = {row[0]:.3f} kcal/mol (RMSD l.b.={row[1]:.3f}, u.b.={row[2]:.3f})")


if __name__ == "__main__":
    main()
