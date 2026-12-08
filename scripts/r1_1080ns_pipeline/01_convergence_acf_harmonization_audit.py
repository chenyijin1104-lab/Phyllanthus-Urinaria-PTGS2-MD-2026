"""R1 Forensic Audit: 9-Trajectory Convergence, MM-GBSA ACF/Neff, DCCM & Table Harmonization."""
import csv
import json
import os
import re
from pathlib import Path
import numpy as np
from scipy.stats import pearsonr, spearmanr

BASE = Path(r"D:\netpharm_MD")
OUT = BASE / "R1_revision" / "data"
OUT.mkdir(parents=True, exist_ok=True)


def load_xvg(path: Path) -> tuple[np.ndarray, np.ndarray]:
    xs, ys = [], []
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith(("#", "@")):
                continue
            p = s.split()
            xs.append(float(p[0]))
            ys.append(float(p[1]))
    return np.array(xs), np.array(ys)


def parse_mmpbsa_frames(sys_dir: Path) -> np.ndarray:
    """Extract 101-frame DELTA TOTAL energy time series from mmgbsa_results.csv or FINAL_RESULTS_MMPBSA.csv."""
    fp_simple = sys_dir / "mmgbsa_results.csv"
    if fp_simple.exists():
        totals = []
        with open(fp_simple, "r", encoding="utf-8", errors="ignore") as f:
            reader = csv.DictReader(f)
            for row in reader:
                if "delta_total" in row and row["delta_total"]:
                    totals.append(float(row["delta_total"]))
        if totals:
            return np.array(totals, dtype=float)
    fp_full = sys_dir / "FINAL_RESULTS_MMPBSA.csv"
    if fp_full.exists():
        lines = fp_full.read_text(encoding="utf-8", errors="ignore").splitlines()
        in_delta = False
        header_idx = -1
        totals = []
        for line in lines:
            if "DELTA Energy Terms" in line or "Differences (Complex - Receptor - Ligand)" in line:
                in_delta = True
                continue
            if in_delta and line.startswith("Frame #"):
                cols = [c.strip() for c in line.split(",")]
                header_idx = cols.index("TOTAL") if "TOTAL" in cols else len(cols) - 1
                continue
            if in_delta and header_idx >= 0:
                if not line.strip() or line.startswith(("Average", "Std.", "POISSON", "GENERALIZED")):
                    if totals:
                        break
                    continue
                parts = [c.strip() for c in line.split(",")]
                if parts[0].isdigit():
                    totals.append(float(parts[header_idx]))
        if totals:
            return np.array(totals, dtype=float)
    raise FileNotFoundError(f"Could not parse per-frame DELTA TOTAL in {sys_dir}")


def compute_acf_stats(series: np.ndarray, dt_ps: float = 400.0) -> dict:
    n = len(series)
    mu = float(np.mean(series))
    sd = float(np.std(series, ddof=1))
    var = float(np.var(series, ddof=0))
    centered = series - mu
    acfs = []
    for lag in range(1, 21):
        c = float(np.dot(centered[:-lag], centered[lag:]) / (n * var)) if var > 0 else 0.0
        acfs.append(round(c, 4))
    # Initial positive sequence / first-zero-crossing integrated autocorrelation
    tau_steps = 0.0
    for c in acfs:
        if c <= 0.0:
            break
        tau_steps += c
    g = 1.0 + 2.0 * tau_steps
    n_eff = n / g
    sem_naive = sd / np.sqrt(n)
    sem_acf = sd / np.sqrt(n_eff)
    # Block averaging (blocks of size 5 -> 20 blocks, and size 10 -> 10 blocks)
    def block_sem(bsize: int) -> float:
        nb = n // bsize
        bmeans = [np.mean(series[i * bsize:(i + 1) * bsize]) for i in range(nb)]
        return float(np.std(bmeans, ddof=1) / np.sqrt(nb))
    return {
        "N_frames": n,
        "stride_ps": dt_ps,
        "mean": round(mu, 2),
        "sd_sample": round(sd, 2),
        "sd_pop": round(float(np.std(series, ddof=0)), 2),
        "acf_lags_1_10": acfs[:10],
        "acf_lag1": acfs[0],
        "tau_int_frames": round(tau_steps, 3),
        "tau_int_ps": round(tau_steps * dt_ps, 1),
        "stat_inefficiency_g": round(g, 3),
        "N_eff": round(n_eff, 1),
        "sem_naive": round(sem_naive, 3),
        "sem_acf_corrected": round(sem_acf, 3),
        "sem_block5": round(block_sem(5), 3),
        "sem_block10": round(block_sem(10), 3),
    }


def main():
    report = {"mdp_tails": {}, "disulfides_top": {}, "convergence": {}, "rmsf_concordance": {}, "hbonds": {}, "mmgbsa_acf": {}, "dccm": {}}

    # 1. Read exact thermostat/barostat lines from GROMACS mdp files
    mdp_dir = Path(r"D:\github_repos\Phyllanthus-Urinaria-PTGS2-MD-2026\03_md_inputs\gromacs_mdp")
    for fn in ["nvt.mdp", "npt.mdp", "md.mdp"]:
        txt = (mdp_dir / fn).read_text(encoding="utf-8", errors="ignore")
        keep = [l.strip() for l in txt.splitlines() if any(k in l for k in ["tcoupl", "tc-grps", "tau_t", "ref_t", "pcoupl", "tau_p", "ref_p", "compressibility", "gen_vel", "nsteps", "dt"])]
        report["mdp_tails"][fn] = keep

    # 2. Parse exact complex.top residue list & SG-SG bonds
    top = BASE / "system1_catechin_5KIR" / "complex.top"
    res_map, in_at, in_bd, sg_at, sg_bd = {}, False, False, {}, []
    for line in top.read_text(encoding="utf-8", errors="ignore").splitlines():
        s = line.strip()
        if s.startswith("["):
            in_at = (s == "[ atoms ]")
            in_bd = (s == "[ bonds ]")
            continue
        if not s or s.startswith(";"):
            continue
        p = s.split()
        if in_at and len(p) >= 5:
            rid = int(p[2])
            if rid not in res_map:
                res_map[rid] = p[3]
            if p[4] == "SG":
                sg_at[int(p[0])] = (rid, p[3])
        elif in_bd and len(p) >= 2:
            a1, a2 = int(p[0]), int(p[1])
            if a1 in sg_at and a2 in sg_at:
                sg_bd.append([sg_at[a1], sg_at[a2]])
    report["disulfides_top"] = {
        "n_res": len(res_map),
        "first_3": [(k, res_map[k]) for k in sorted(res_map)[:3]],
        "last_3": [(k, res_map[k]) for k in sorted(res_map)[-3:]],
        "sg_bonds_amber": sg_bd,
    }

    # 3. Split-window convergence (10-30 ns vs 30-50 ns) across all 9 trajectories
    systems = {
        "Catechin": (BASE / "catechin_reps", BASE / "system1_catechin_5KIR"),
        "EBC": (BASE / "ebc_reps", BASE / "system2_ebc_5KIR"),
        "Celecoxib": (BASE / "celecoxib_reps", BASE / "system3_celecoxib_5KIR"),
    }
    for name, (rdir, sdir) in systems.items():
        conv = {}
        for metric, pat, scale in [
            ("Backbone_RMSD_A", "rmsd_protein_rep{r}.xvg", 10.0),
            ("Ligand_RMSD_A", "rmsd_ligand_rep{r}.xvg", 10.0),
            ("Rg_A", "gyrate_rep{r}.xvg", 10.0),
            ("H_bonds", "hbond_rep{r}.xvg", 1.0),
        ]:
            reps_out = []
            for r in (1, 2, 3):
                fp = rdir / pat.format(r=r)
                if name == "Catechin" and metric == "Ligand_RMSD_A" and r in (2, 3):
                    fixed = rdir / f"rmsd_ligand_rep{r}_fixed.xvg"
                    if fixed.exists():
                        fp = fixed
                t, v = load_xvg(fp)
                if np.max(t) > 1000:  # ps -> ns
                    t = t / 1000.0
                v = v * scale
                m_all = np.ones_like(t, dtype=bool)
                m_eq = (t >= 10.0) & (t <= 50.0)
                m_w1 = (t >= 10.0) & (t < 30.0)
                m_w2 = (t >= 30.0) & (t <= 50.0)
                rec = {
                    "rep": r,
                    "full_0_50_mean": round(float(np.mean(v[m_all])), 3),
                    "eq_10_50_mean": round(float(np.mean(v[m_eq])), 3),
                    "eq_10_50_sd": round(float(np.std(v[m_eq])), 3),
                    "w1_10_30_mean": round(float(np.mean(v[m_w1])), 3),
                    "w2_30_50_mean": round(float(np.mean(v[m_w2])), 3),
                    "delta_w2_minus_w1": round(float(np.mean(v[m_w2]) - np.mean(v[m_w1])), 3),
                }
                if metric == "H_bonds":
                    rec["occ_ge1_full_pct"] = round(float(np.mean(v[m_all] >= 1) * 100), 2)
                    rec["occ_ge1_eq_pct"] = round(float(np.mean(v[m_eq] >= 1) * 100), 2)
                    rec["occ_ge2_eq_pct"] = round(float(np.mean(v[m_eq] >= 2) * 100), 2)
                    rec["occ_ge3_eq_pct"] = round(float(np.mean(v[m_eq] >= 3) * 100), 2)
                reps_out.append(rec)
            conv[metric] = {
                "replicates": reps_out,
                "triplicate_eq_mean": round(float(np.mean([x["eq_10_50_mean"] for x in reps_out])), 3),
                "triplicate_eq_sd_pop": round(float(np.std([x["eq_10_50_mean"] for x in reps_out], ddof=0)), 3),
                "triplicate_eq_sd_sample": round(float(np.std([x["eq_10_50_mean"] for x in reps_out], ddof=1)), 3),
                "triplicate_full_mean": round(float(np.mean([x["full_0_50_mean"] for x in reps_out])), 3),
                "triplicate_full_sd_pop": round(float(np.std([x["full_0_50_mean"] for x in reps_out], ddof=0)), 3),
                "mean_abs_split_drift": round(float(np.mean([abs(x["delta_w2_minus_w1"]) for x in reps_out])), 3),
            }
            if metric == "H_bonds":
                report["hbonds"][name] = {
                    "occ_ge1_eq_mean_pct": round(float(np.mean([x["occ_ge1_eq_pct"] for x in reps_out])), 2),
                    "occ_ge1_eq_sd_pop_pct": round(float(np.std([x["occ_ge1_eq_pct"] for x in reps_out], ddof=0)), 2),
                    "occ_ge2_eq_mean_pct": round(float(np.mean([x["occ_ge2_eq_pct"] for x in reps_out])), 2),
                    "occ_ge3_eq_mean_pct": round(float(np.mean([x["occ_ge3_eq_pct"] for x in reps_out])), 2),
                    "per_rep_occ_ge1": [x["occ_ge1_eq_pct"] for x in reps_out],
                }
        report["convergence"][name] = conv

        # RMSF inter-replicate concordance
        rmsf_reps = [load_xvg(rdir / f"rmsf_res_rep{r}.xvg")[1] * 10.0 for r in (1, 2, 3)]
        pairs = [(0, 1), (0, 2), (1, 2)]
        pr = [round(float(pearsonr(rmsf_reps[i], rmsf_reps[j])[0]), 4) for i, j in pairs]
        sr = [round(float(spearmanr(rmsf_reps[i], rmsf_reps[j])[0]), 4) for i, j in pairs]
        report["rmsf_concordance"][name] = {"pearson_r_pairs": pr, "pearson_mean": round(float(np.mean(pr)), 4), "spearman_rho_pairs": sr, "spearman_mean": round(float(np.mean(sr)), 4)}

        # MM-GBSA per-frame ACF & Neff
        frames = parse_mmpbsa_frames(sdir)
        report["mmgbsa_acf"][name] = compute_acf_stats(frames, dt_ps=400.0)
        np.savetxt(OUT / f"{name.lower()}_mmgbsa_101frames.csv", np.column_stack([np.arange(1, len(frames) + 1), np.linspace(10.0, 50.0, len(frames)), frames]), delimiter=",", header="Frame,Time_ns,DeltaG_eff_kcal_mol", comments="", fmt=["%d", "%.2f", "%.4f"])

        # Unified DCCM metrics (full block vs strictly off-diagonal i != j)
        dccm = np.loadtxt(sdir / "dccm_ca.dat")
        z1 = list(range(314, 355))  # Amber 315-355 (41 res)
        z2 = list(range(479, 505))  # Amber 480-505 (26 res)
        p_idx = z1 + z2             # 67 res
        sub_p = dccm[np.ix_(p_idx, p_idx)]
        sub_z1 = dccm[np.ix_(z1, z1)]
        sub_z2 = dccm[np.ix_(z2, z2)]
        off_p = sub_p[~np.eye(len(p_idx), dtype=bool)]
        off_z1 = sub_z1[~np.eye(len(z1), dtype=bool)]
        off_z2 = sub_z2[~np.eye(len(z2), dtype=bool)]
        cross_z1_z2 = dccm[np.ix_(z1, z2)]
        report["dccm"][name] = {
            "pocket_67_full_incl_diag": round(float(np.mean(sub_p)), 4),
            "pocket_67_offdiag_4422pairs": round(float(np.mean(off_p)), 4),
            "subzone_315_355_offdiag": round(float(np.mean(off_z1)), 4),
            "subzone_480_505_offdiag": round(float(np.mean(off_z2)), 4),
            "subzone_480_505_full": round(float(np.mean(sub_z2)), 4),
            "inter_subzone_315_355_vs_480_505": round(float(np.mean(cross_z1_z2)), 4),
        }

    out_json = OUT / "r1_convergence_acf_harmonization.json"
    out_json.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print("WROTE:", out_json)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
