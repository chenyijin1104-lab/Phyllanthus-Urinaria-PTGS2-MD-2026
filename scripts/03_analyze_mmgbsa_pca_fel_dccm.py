"""Recompute MM-GBSA thermodynamics, top hotspot residues, 2D Gibbs FEL, and C-alpha DCCM."""

from pathlib import Path
import re
import numpy as np
import pandas as pd

KBT_300K = 0.001987204259 * 300.0  # kcal/mol at 300 K


def parse_mmpbsa_dat(dat_path: Path) -> dict[str, tuple[float, float]]:
    text = dat_path.read_text(encoding="utf-8", errors="ignore")
    marker = "Differences (Complex - Receptor - Ligand):"
    section = text.split(marker, 1)[1] if marker in text else text
    out = {}
    for key in ["VDWAALS", "EEL", "EGB", "ESURF", "DELTA G gas", "DELTA G solv", "DELTA TOTAL"]:
        m = re.search(rf"^{re.escape(key)}\s+([-+]?\d+\.\d+)\s+([-+]?\d+\.\d+)", section, re.M)
        if m:
            out[key] = (float(m.group(1)), float(m.group(2)))
    return out


def compute_fel_and_dccm(pca_dir: Path) -> dict[str, float]:
    proj = np.loadtxt(pca_dir / "pca_proj_10_50ns.dat", comments="#")
    pc1, pc2 = proj[:, 1], proj[:, 2]
    hist, xedges, yedges = np.histogram2d(pc1, pc2, bins=35, density=False)
    pmax = hist.max()
    with np.errstate(divide="ignore"):
        dg = -KBT_300K * np.log(hist / pmax)
    dg_max = float(-KBT_300K * np.log(1.0 / pmax))
    dg[np.isinf(dg)] = dg_max + 0.5
    imin, jmin = np.unravel_index(np.argmin(dg), dg.shape)

    dccm = np.loadtxt(pca_dir / "dccm_ca.dat")
    pocket_idx = list(range(314, 355)) + list(range(479, 505))
    sel_loop_idx = list(range(479, 505))
    sub_p = dccm[np.ix_(pocket_idx, pocket_idx)]
    sub_l = dccm[np.ix_(sel_loop_idx, sel_loop_idx)]
    pocket_cij = float(np.mean(sub_p[~np.eye(len(pocket_idx), dtype=bool)]))
    sel_loop_cij = float(np.mean(sub_l[~np.eye(len(sel_loop_idx), dtype=bool)]))
    return {
        "FEL_Global_Min_PC1_A": round(float(0.5 * (xedges[imin] + xedges[imin + 1])), 2),
        "FEL_Global_Min_PC2_A": round(float(0.5 * (yedges[jmin] + yedges[jmin + 1])), 2),
        "FEL_Basin_le_1p0_kcal_Pct": round(float(100.0 * hist[dg <= 1.0].sum() / len(pc1)), 1),
        "FEL_Basin_le_1p5_kcal_Pct": round(float(100.0 * hist[dg <= 1.5].sum() / len(pc1)), 1),
        "Pocket_DCCM_OffDiag_Cij": round(pocket_cij, 3),
        "Selectivity_Loop_480_505_OffDiag_Cij": round(sel_loop_cij, 3),
    }


def main() -> None:
    repo_root = Path(__file__).resolve().parent.parent
    mm_root = repo_root / "04_results_data" / "mmgbsa"
    pca_root = repo_root / "04_results_data" / "pca_fel_dccm"

    specs = [
        ("(-)-Catechin - PTGS2", "system1_catechin_5KIR", "mmgbsa_results.csv", None, "PTGS2_CAT_top_hotspot_residues.csv"),
        ("EBC - PTGS2", "system2_ebc_5KIR", None, "FINAL_RESULTS_MMPBSA.dat", "PTGS2_EBC_top_hotspot_residues.csv"),
        ("Celecoxib - PTGS2", "system3_celecoxib_5KIR", "mmgbsa_results.csv", "FINAL_RESULTS_MMPBSA.dat", "PTGS2_CEL_top_hotspot_residues.csv"),
    ]

    summary_rows = []
    for label, sub, csv_fn, dat_fn, hot_fn in specs:
        sdir = mm_root / sub
        row = {"System": label}
        if csv_fn and (sdir / csv_fn).exists():
            df = pd.read_csv(sdir / csv_fn)
            row["dE_vdW_Mean"] = round(float(df["delta_vdw"].mean()), 2)
            row["dE_vdW_SD"] = round(float(df["delta_vdw"].std(ddof=1)), 2)
            row["dE_elec_Mean"] = round(float(df["delta_elec"].mean()), 2)
            row["dE_elec_SD"] = round(float(df["delta_elec"].std(ddof=1)), 2)
            row["dG_GB_Mean"] = round(float(df["delta_gb"].mean()), 2)
            row["dG_GB_SD"] = round(float(df["delta_gb"].std(ddof=1)), 2)
            row["dG_SA_Mean"] = round(float(df["delta_surf"].mean()), 2)
            row["dG_SA_SD"] = round(float(df["delta_surf"].std(ddof=1)), 2)
            row["dG_bind_Mean"] = round(float(df["delta_total"].mean()), 2)
            row["dG_bind_SD"] = round(float(df["delta_total"].std(ddof=1)), 2)
        elif dat_fn and (sdir / dat_fn).exists():
            parsed = parse_mmpbsa_dat(sdir / dat_fn)
            row["dE_vdW_Mean"], row["dE_vdW_SD"] = parsed["VDWAALS"]
            row["dE_elec_Mean"], row["dE_elec_SD"] = parsed["EEL"]
            row["dG_GB_Mean"], row["dG_GB_SD"] = parsed["EGB"]
            row["dG_SA_Mean"], row["dG_SA_SD"] = parsed["ESURF"]
            row["dG_bind_Mean"], row["dG_bind_SD"] = parsed["DELTA TOTAL"]

        hot = pd.read_csv(sdir / hot_fn).sort_values("Total", ascending=True).head(5)
        top5 = [f"{r['Residue']}/Can{int(r['ResID'])+32}({r['Total']:.2f})" for _, r in hot.iterrows()]
        row["Top5_Hotspots_kcal_mol"] = "; ".join(top5)
        row.update(compute_fel_and_dccm(pca_root / sub))
        summary_rows.append(row)

        print(f"=== {label} ===")
        print(f"  Delta G_eff = {row['dG_bind_Mean']:.2f} +/- {row['dG_bind_SD']:.2f} kcal/mol "
              f"(vdW={row['dE_vdW_Mean']:.2f}, Elec={row['dE_elec_Mean']:.2f}, GB={row['dG_GB_Mean']:.2f}, SA={row['dG_SA_Mean']:.2f})")
        print(f"  FEL Basin (<=1.0 kcal/mol) = {row['FEL_Basin_le_1p0_kcal_Pct']:.1f}% | Off-Diag Pocket DCCM C_ij = {row['Pocket_DCCM_OffDiag_Cij']:+.3f} (Loop 480-505: {row['Selectivity_Loop_480_505_OffDiag_Cij']:+.3f})")
        print(f"  Top 5 Hotspots: {row['Top5_Hotspots_kcal_mol']}\n")

    out_csv = repo_root / "04_results_data" / "three_system_thermodynamics_and_fel_summary.csv"
    pd.DataFrame(summary_rows).to_csv(out_csv, index=False)
    print(f"Saved thermodynamics/FEL summary: {out_csv}")


if __name__ == "__main__":
    main()
