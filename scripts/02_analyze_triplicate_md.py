"""Recompute 10-50 ns equilibrium triplicate MD statistics across all three PTGS2 (5KIR) systems.

Reads authentic GROMACS .xvg outputs for 9 independent 50 ns trajectories (450 ns total):
- System 1: (-)-Catechin - PTGS2 (3 x 50 ns)
- System 2: Ethyl brevifolincarboxylate (EBC) - PTGS2 (3 x 50 ns)
- System 3: Celecoxib - PTGS2 positive control (3 x 50 ns)
"""

from pathlib import Path
import numpy as np
import pandas as pd


def read_xvg(filepath: Path) -> tuple[np.ndarray, np.ndarray]:
    times, values = [], []
    with filepath.open("r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith(("#", "@")):
                continue
            parts = s.split()
            times.append(float(parts[0]))
            values.append(float(parts[1]))
    return np.asarray(times, dtype=float), np.asarray(values, dtype=float)


def eq_mask(t: np.ndarray) -> np.ndarray:
    return (t >= 10000.0) & (t <= 50000.0) if t[-1] > 1000.0 else (t >= 10.0) & (t <= 50.0)


def analyze_system(label: str, base_dir: Path, lig_files: list[str]) -> dict:
    metric_specs = [
        ("Backbone_RMSD_A", [f"rmsd_protein_rep{r}.xvg" for r in (1, 2, 3)], 10.0),
        ("Ligand_RMSD_A", lig_files, 10.0),
        ("Radius_of_Gyration_A", [f"gyrate_rep{r}.xvg" for r in (1, 2, 3)], 10.0),
        ("Interfacial_HBonds", [f"hbond_rep{r}.xvg" for r in (1, 2, 3)], 1.0),
    ]
    row = {"System": label, "Replicates": 3, "Sim_Time_Per_Rep_ns": 50.0}
    print("=" * 84)
    print(f"  {label} (Triplicate MD: 3 x 50 ns = 150 ns; Equilibrium Window: 10-50 ns)")
    print("=" * 84)

    for key, files, scale in metric_specs:
        rep_means, rep_stds = [], []
        hb_occ_ge1 = []
        for fn in files:
            t, v = read_xvg(base_dir / fn)
            v_eq = v[eq_mask(t)] * scale
            rep_means.append(float(np.mean(v_eq)))
            rep_stds.append(float(np.std(v_eq)))
            if key == "Interfacial_HBonds":
                hb_occ_ge1.append(float(100.0 * np.mean(v_eq >= 1.0)))

        mean_val = float(np.mean(rep_means))
        sd_val = float(np.std(rep_means))
        row[f"{key}_Mean"] = round(mean_val, 3)
        row[f"{key}_SD"] = round(sd_val, 3)
        row[f"{key}_Rep1_Rep2_Rep3"] = " / ".join(f"{m:.2f}" for m in rep_means)
        print(f"  {key:<24s}: {mean_val:.2f} +/- {sd_val:.2f}  (Reps: {row[f'{key}_Rep1_Rep2_Rep3']})")
        if hb_occ_ge1:
            row["HBond_Occupancy_ge1_Pct_Mean"] = round(float(np.mean(hb_occ_ge1)), 2)
            row["HBond_Occupancy_ge1_Pct_SD"] = round(float(np.std(hb_occ_ge1)), 2)
            print(f"  {'HBond_Occupancy_ge1_%':<24s}: {np.mean(hb_occ_ge1):.1f}% +/- {np.std(hb_occ_ge1):.1f}%")

    rmsf_reps = []
    res_ids = None
    for r in (1, 2, 3):
        ids, vals = read_xvg(base_dir / f"rmsf_res_rep{r}.xvg")
        res_ids = ids.astype(int)
        rmsf_reps.append(vals * 10.0)
    rmsf_mat = np.asarray(rmsf_reps)
    global_means = np.mean(rmsf_mat, axis=1)
    pocket_mask = ((res_ids >= 315) & (res_ids <= 355)) | ((res_ids >= 480) & (res_ids <= 505))
    pocket_means = np.mean(rmsf_mat[:, pocket_mask], axis=1)
    row["Global_Ca_RMSF_A_Mean"] = round(float(np.mean(global_means)), 3)
    row["Global_Ca_RMSF_A_SD"] = round(float(np.std(global_means)), 3)
    row["Pocket_Ca_RMSF_A_Mean"] = round(float(np.mean(pocket_means)), 3)
    row["Pocket_Ca_RMSF_A_SD"] = round(float(np.std(pocket_means)), 3)
    print(f"  {'Global_Ca_RMSF_A':<24s}: {np.mean(global_means):.2f} +/- {np.std(global_means):.2f}")
    print(f"  {'Pocket_Ca_RMSF_A':<24s}: {np.mean(pocket_means):.2f} +/- {np.std(pocket_means):.2f}\n")
    return row


def main() -> None:
    repo_root = Path(__file__).resolve().parent.parent
    xvg_root = repo_root / "04_results_data" / "md_triplicate_xvg"

    systems = [
        ("PTGS2 - (-)-Catechin", xvg_root / "catechin_reps", ["rmsd_ligand_rep1.xvg", "rmsd_ligand_rep2_fixed.xvg", "rmsd_ligand_rep3_fixed.xvg"]),
        ("PTGS2 - Ethyl brevifolincarboxylate (EBC)", xvg_root / "ebc_reps", [f"rmsd_ligand_rep{r}.xvg" for r in (1, 2, 3)]),
        ("PTGS2 - Celecoxib (Positive Control)", xvg_root / "celecoxib_reps", [f"rmsd_ligand_rep{r}.xvg" for r in (1, 2, 3)]),
    ]
    rows = [analyze_system(lbl, d, lf) for lbl, d, lf in systems]
    out_csv = repo_root / "04_results_data" / "three_system_triplicate_summary.csv"
    pd.DataFrame(rows).to_csv(out_csv, index=False)
    print(f"Saved summary table: {out_csv}")


if __name__ == "__main__":
    main()
