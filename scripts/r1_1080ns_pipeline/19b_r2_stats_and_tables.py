#!/usr/bin/env python3
"""Deterministic R2 verification & table computation for all 5 Reviewer 2 Round-2 points (zero RNG)."""
import json
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.stats import fisher_exact, ttest_ind, ttest_rel, t as t_dist
from scipy.stats.contingency import odds_ratio

R1 = Path(r"D:\netpharm_MD\R1_revision")
DATA = R1 / "data"
PCA_DIR = DATA / "r2_replicate_pca_dccm"
MASTER = json.loads((DATA / "r1_1080ns_master_consolidated.json").read_text(encoding="utf-8"))
PROV = json.loads((DATA / "r1_31targets_and_kegg_provenance.json").read_text(encoding="utf-8"))

POCKET_IDX = list(range(314, 355)) + list(range(479, 505))  # 67 residues, 4,422 off-diag pairs
LOOP_IDX = list(range(479, 505))                            # 26 residues, 650 off-diag pairs
KBT = 0.001987204259 * 300.0


def off_diag_mean(mat: np.ndarray, idx: list[int]) -> float:
    sub = mat[np.ix_(idx, idx)]
    return float(np.mean(sub[~np.eye(len(idx), dtype=bool)]))


def parse_evecs_var(ev_fp: Path) -> list[float]:
    evals = []
    lines = ev_fp.read_text(encoding="utf-8").splitlines()
    for i, ln in enumerate(lines):
        if ln.strip() == "****" and i + 1 < len(lines):
            parts = lines[i + 1].split()
            if len(parts) >= 2:
                evals.append(float(parts[1]))
    return evals


def compute_point1_and_point4():
    """Point 1 (6-model ranking reconciliation & paired differences) + Point 4 (individual protomer breakdown)."""
    mono = MASTER["monomer_9x100ns"]
    dim = MASTER["holoenzyme_dimer_3x60ns"]

    def rep_arr(sk, fn):
        return np.array([fn(r) for r in mono[sk]["replicates"]], dtype=float)

    mono_specs = [
        ("Monomer 50–100 ns ΔGeff (igb=2)", lambda r: r["igb2_50_100"]["DELTA TOTAL"]["mean"], "Replicate-level SD across N = 3 independent 100 ns trajectories"),
        ("Monomer 50–100 ns ΔGeff (igb=5)", lambda r: r["igb5_50_100"]["DELTA TOTAL"]["mean"], "Replicate-level SD across N = 3 independent 100 ns trajectories"),
        ("Monomer 50–100 ns ΔGbind,IE", lambda r: r["igb2_50_100"]["DELTA TOTAL"]["mean"] + r["ie_and_acf"]["minus_TdS_IE_kcal"], "Replicate-level SD across N = 3 trajectories (ΔGeff,igb=2 − TΔSIE)"),
        ("Monomer 50–100 ns ΔGbind,NMA,pock", lambda r: r["igb2_50_100"]["DELTA TOTAL"]["mean"] + r["pocket_nma_26f"]["DELTA_S_total"]["minus_TdS_mean"], "Replicate-level SD across N = 3 trajectories (ΔGeff,igb=2 − TΔSNMA,pock)"),
    ]
    rows = []
    for name, fn, unc_def in mono_specs:
        c_v, e_v, l_v = rep_arr("cat", fn), rep_arr("ebc", fn), rep_arr("cel", fn)
        diff_ce = float(c_v.mean() - e_v.mean())
        # Two-sample Welch test (replicates across different ligands are independent runs, not matched pairs)
        wt_stat, wt_p = ttest_ind(c_v, e_v, equal_var=False)
        se_diff = float(np.sqrt(c_v.var(ddof=1) / 3.0 + e_v.var(ddof=1) / 3.0))
        # Welch-Satterthwaite df
        s1, s2 = c_v.var(ddof=1) / 3.0, e_v.var(ddof=1) / 3.0
        df_w = float((s1 + s2) ** 2 / ((s1 ** 2) / 2.0 + (s2 ** 2) / 2.0))
        t_crit = float(t_dist.ppf(0.975, df_w))
        ci_lo, ci_hi = diff_ce - t_crit * se_diff, diff_ce + t_crit * se_diff
        fav = "(−)-Catechin" if diff_ce < -0.5 else ("EBC" if diff_ce > 0.5 else "Virtually tied")
        rows.append({
            "model": name,
            "cel": {"mean": round(float(l_v.mean()), 2), "sd": round(float(l_v.std(ddof=1)), 2), "reps": [round(float(x), 2) for x in l_v]},
            "cat": {"mean": round(float(c_v.mean()), 2), "sd": round(float(c_v.std(ddof=1)), 2), "reps": [round(float(x), 2) for x in c_v]},
            "ebc": {"mean": round(float(e_v.mean()), 2), "sd": round(float(e_v.std(ddof=1)), 2), "reps": [round(float(x), 2) for x in e_v]},
            "diff_cat_minus_ebc": round(diff_ce, 2),
            "se_diff": round(se_diff, 2),
            "welch_95ci": [round(ci_lo, 2), round(ci_hi, 2)],
            "welch_p": round(float(wt_p), 4),
            "phytochem_order": f"{fav} (Δ = {diff_ce:+.2f} kcal/mol)",
            "uncertainty_source": unc_def,
        })

    # Homodimer Tier 2 models (N = 1 homodimer trajectory per ligand; 2 coupled protomers A & B)
    for gb_lbl, key_a, key_b, m_key, s_key in [
        ("Homodimer 10–60 ns ΔGeff (igb=2)", "protA_igb2", "protB_igb2", "dual_protomer_mean_igb2", "dual_protomer_sd_igb2"),
        ("Homodimer 10–60 ns ΔGeff (igb=5)", "protA_igb5", "protB_igb5", "dual_protomer_mean_igb5", "dual_protomer_sd_igb5"),
    ]:
        c_m, e_m, l_m = dim["cat"][m_key], dim["ebc"][m_key], dim["cel"][m_key]
        c_a, c_b = dim["cat"][key_a]["DELTA TOTAL"]["mean"], dim["cat"][key_b]["DELTA TOTAL"]["mean"]
        e_a, e_b = dim["ebc"][key_a]["DELTA TOTAL"]["mean"], dim["ebc"][key_b]["DELTA TOTAL"]["mean"]
        l_a, l_b = dim["cel"][key_a]["DELTA TOTAL"]["mean"], dim["cel"][key_b]["DELTA TOTAL"]["mean"]
        diff_ce = float(c_m - e_m)
        diff_a, diff_b = float(c_a - e_a), float(c_b - e_b)
        fav = "(−)-Catechin" if diff_ce < -0.5 else ("EBC" if diff_ce > 0.5 else "Virtually tied")
        rows.append({
            "model": gb_lbl,
            "cel": {"dual_mean": round(float((l_a + l_b) / 2.0), 2), "prot_sd": round(float(np.std([l_a, l_b], ddof=1)), 2),
                    "protA": {"mean": round(l_a, 2), "frame_sd": round(dim["cel"][key_a]["DELTA TOTAL"]["sd"], 2)},
                    "protB": {"mean": round(l_b, 2), "frame_sd": round(dim["cel"][key_b]["DELTA TOTAL"]["sd"], 2)}},
            "cat": {"dual_mean": round(float((c_a + c_b) / 2.0), 2), "prot_sd": round(float(np.std([c_a, c_b], ddof=1)), 2),
                    "protA": {"mean": round(c_a, 2), "frame_sd": round(dim["cat"][key_a]["DELTA TOTAL"]["sd"], 2)},
                    "protB": {"mean": round(c_b, 2), "frame_sd": round(dim["cat"][key_b]["DELTA TOTAL"]["sd"], 2)}},
            "ebc": {"dual_mean": round(float((e_a + e_b) / 2.0), 2), "prot_sd": round(float(np.std([e_a, e_b], ddof=1)), 2),
                    "protA": {"mean": round(e_a, 2), "frame_sd": round(dim["ebc"][key_a]["DELTA TOTAL"]["sd"], 2)},
                    "protB": {"mean": round(e_b, 2), "frame_sd": round(dim["ebc"][key_b]["DELTA TOTAL"]["sd"], 2)}},
            "diff_cat_minus_ebc": round(diff_ce, 2),
            "diff_protA": round(diff_a, 2),
            "diff_protB": round(diff_b, 2),
            "phytochem_order": f"{fav} (Δ = {diff_ce:+.2f}; ProtA {diff_a:+.2f}, ProtB {diff_b:+.2f})",
            "uncertainty_source": "Within-trajectory dispersion (SD of 2 coupled protomers in N = 1 homodimer run); per-protomer ± denotes frame-level SD across 51 snapshots",
        })
    return rows


def compute_point2_fisher():
    """Exact N = 20,441 contingency table & reproducible Fisher/CI audit."""
    tbl = [[25, 6], [5351, 15059]]
    _, p2 = fisher_exact(tbl, alternative="two-sided")
    _, pg = fisher_exact(tbl, alternative="greater")
    rc = odds_ratio(tbl, kind="conditional")
    cc = rc.confidence_interval(0.95)
    rs = odds_ratio(tbl, kind="sample")
    cs = rs.confidence_interval(0.95)
    return {
        "universe_N": 20441,
        "contingency_table": {"a_both": 25, "b_herb_only": 6, "c_disease_only": 5351, "d_neither": 15059},
        "two_sided_fisher_p": float(p2),
        "one_sided_fisher_p": float(pg),
        "conditional_mle_or": round(float(rc.statistic), 4),
        "conditional_exact_95ci": [round(float(cc.low), 4), round(float(cc.high), 4)],
        "sample_cross_product_or": round(float(rs.statistic), 4),
        "woolf_95ci": [round(float(cs.low), 4), round(float(cs.high), 4)],
        "fold_enrichment": round((25 / 31) / (5376 / 20441), 2),
        "r_command": "fisher.test(matrix(c(25, 6, 5351, 15059), nrow = 2, byrow = TRUE), alternative = 'two.sided')",
        "python_command": "scipy.stats.fisher_exact([[25, 6], [5351, 15059]], alternative='two-sided'); scipy.stats.contingency.odds_ratio([[25, 6], [5351, 15059]], kind='conditional').confidence_interval(0.95)",
    }


def compute_point3_replicate_pca_dccm():
    """Replicate-level pocket/loop DCCM and common-PCA-basis basin recurrence for Cat, EBC, and Cel."""
    out = {}
    for wlbl, nf_rep in [("10_100ns", 181), ("50_100ns", 101)]:
        wres = {}
        for sk in ("cat", "ebc", "cel"):
            dccm_reps = {}
            for r in (1, 2, 3):
                mat = np.loadtxt(PCA_DIR / f"dccm_{sk}_rep{r}_{wlbl}.dat")
                dccm_reps[f"Rep{r}"] = {
                    "pocket_67_offdiag": round(off_diag_mean(mat, POCKET_IDX), 4),
                    "loop_480_505_offdiag": round(off_diag_mean(mat, LOOP_IDX), 4),
                }
            mat_p = np.loadtxt(PCA_DIR / f"dccm_{sk}_pooled_{wlbl}.dat")
            p_vals = [dccm_reps[f"Rep{r}"]["pocket_67_offdiag"] for r in (1, 2, 3)]
            l_vals = [dccm_reps[f"Rep{r}"]["loop_480_505_offdiag"] for r in (1, 2, 3)]

            # Common-PCA-basis projection & conformational basin recurrence
            proj = np.loadtxt(PCA_DIR / f"pca_proj_{sk}_common_{wlbl}.dat", comments="#")
            assert proj.shape[0] == 3 * nf_rep, f"Unexpected shape {proj.shape} for {sk} {wlbl}"
            pc1, pc2 = proj[:, 1], proj[:, 2]
            evals = parse_evecs_var(PCA_DIR / f"evecs_{sk}_common_{wlbl}.dat")
            # Shared 2D grid for pooled FEL and per-replicate density overlap
            lo1, hi1 = float(np.floor(pc1.min() - 4)), float(np.ceil(pc1.max() + 4))
            lo2, hi2 = float(np.floor(pc2.min() - 4)), float(np.ceil(pc2.max() + 4))
            H_all, xe, ye = np.histogram2d(pc1, pc2, bins=30, range=[[lo1, hi1], [lo2, hi2]])
            Hs_all = gaussian_filter(H_all, sigma=0.85)
            dG_all = -KBT * np.log(np.maximum(Hs_all, 1e-6) / Hs_all.max())
            ix_all = np.clip(np.digitize(pc1, xe) - 1, 0, 29)
            iy_all = np.clip(np.digitize(pc2, ye) - 1, 0, 29)
            g_min_xy = (float(0.5 * (xe[np.unravel_index(np.argmax(Hs_all), Hs_all.shape)[0]] + xe[np.unravel_index(np.argmax(Hs_all), Hs_all.shape)[0] + 1])),
                        float(0.5 * (ye[np.unravel_index(np.argmax(Hs_all), Hs_all.shape)[1]] + ye[np.unravel_index(np.argmax(Hs_all), Hs_all.shape)[1] + 1])))

            rep_pca = {}
            rep_dens = []
            centroids = []
            for r_i in range(3):
                sl = slice(r_i * nf_rep, (r_i + 1) * nf_rep)
                r1, r2 = pc1[sl], pc2[sl]
                dG_r = dG_all[ix_all[sl], iy_all[sl]]
                occ_10 = float(np.mean(dG_r <= 1.0) * 100.0)
                occ_15 = float(np.mean(dG_r <= 1.5) * 100.0)
                Hr, _, _ = np.histogram2d(r1, r2, bins=[xe, ye])
                Hsr = gaussian_filter(Hr, sigma=0.85)
                pr = Hsr / max(Hsr.sum(), 1e-12)
                rep_dens.append(pr)
                cxy = (float(r1.mean()), float(r2.mean()))
                centroids.append(cxy)
                rep_pca[f"Rep{r_i+1}"] = {
                    "pc1_mean": round(cxy[0], 2), "pc1_sd": round(float(r1.std(ddof=1)), 2),
                    "pc2_mean": round(cxy[1], 2), "pc2_sd": round(float(r2.std(ddof=1)), 2),
                    "in_pooled_basin_1_0kcal_pct": round(occ_10, 1),
                    "in_pooled_basin_1_5kcal_pct": round(occ_15, 1),
                }
            # Pairwise Bhattacharyya density overlap (0 = disjoint, 1 = identical) & centroid distances (Å)
            bhat = {}
            cdist = {}
            for a, b in [(0, 1), (0, 2), (1, 2)]:
                bc = float(np.sum(np.sqrt(rep_dens[a] * rep_dens[b])))
                dist = float(np.hypot(centroids[a][0] - centroids[b][0], centroids[a][1] - centroids[b][1]))
                bhat[f"R{a+1}-R{b+1}"] = round(bc, 3)
                cdist[f"R{a+1}-R{b+1}"] = round(dist, 2)

            wres[sk] = {
                "dccm_replicates": dccm_reps,
                "dccm_rep_mean_sd": {
                    "pocket_mean": round(float(np.mean(p_vals)), 3), "pocket_sd": round(float(np.std(p_vals, ddof=1)), 3),
                    "loop_mean": round(float(np.mean(l_vals)), 3), "loop_sd": round(float(np.std(l_vals, ddof=1)), 3),
                },
                "dccm_pooled": {
                    "pocket_67_offdiag": round(off_diag_mean(mat_p, POCKET_IDX), 4),
                    "loop_480_505_offdiag": round(off_diag_mean(mat_p, LOOP_IDX), 4),
                },
                "common_pca_top2_evals": [round(evals[0], 2), round(evals[1], 2)] if len(evals) >= 2 else [],
                "pooled_global_min_pc1_pc2": [round(g_min_xy[0], 2), round(g_min_xy[1], 2)],
                "pooled_basin_1_0kcal_pct": round(float(np.mean(dG_all[ix_all, iy_all] <= 1.0) * 100.0), 1),
                "replicates_on_common_pca": rep_pca,
                "pairwise_bhattacharyya_overlap": bhat,
                "pairwise_centroid_dist_A": cdist,
            }
        out[wlbl] = wres
    return out


def compute_point5_compound_by_source():
    """Explicit compound-by-source matrix separating curated vs. predicted PTGS2 & target evidence."""
    t31 = PROV["targets_31"]
    tcmsp_by_cpd = {"(-)-catechin": [], "(+)-catechin": [], "ethyl brevifolincarboxylate": [], "phyllanthin": []}
    swiss_phyl = []
    for rec in t31:
        sym = rec["Gene Symbol"]
        src = rec.get("TCMSP Active Molecule Sources") or ""
        for k in ("(-)-catechin", "(+)-catechin", "ethyl brevifolincarboxylate"):
            if k in src:
                tcmsp_by_cpd[k].append(sym)
        if str(rec["Identified in SwissTarget (Phyllanthin Top 15)"]).lower() == "yes":
            swiss_phyl.append((sym, rec["SwissTarget Rank"], rec["SwissTarget Probability"]))

    return {
        "matrix": [
            {
                "compound": "(−)-Catechin", "cid": 73160, "inchikey": "PFTAWBLQPZVEMU-HIFRSBDPSA-N",
                "tcmsp_curated_n": len(tcmsp_by_cpd["(-)-catechin"]),
                "tcmsp_ptgs2": "Yes (curated)" if "PTGS2" in tcmsp_by_cpd["(-)-catechin"] else "No",
                "tcmsp_targets": sorted(tcmsp_by_cpd["(-)-catechin"]),
                "swisstarget_predicted": "Not applied (TCMSP-curated stratum)",
                "pubchem_bioassay_total_active": "87 total / 6 active",
                "pubchem_ptgs_evidence": "0 human PTGS2 records; 1 sheep COX-1 record (AID 333440, IC50 = 30.8 μM, Unspecified)",
            },
            {
                "compound": "(+)-Catechin", "cid": 9064, "inchikey": "PFTAWBLQPZVEMU-DZGCQCFKSA-N",
                "tcmsp_curated_n": len(tcmsp_by_cpd["(+)-catechin"]),
                "tcmsp_ptgs2": "Yes (curated)" if "PTGS2" in tcmsp_by_cpd["(+)-catechin"] else "No",
                "tcmsp_targets": sorted(tcmsp_by_cpd["(+)-catechin"]),
                "swisstarget_predicted": "Not applied (TCMSP-curated stratum)",
                "pubchem_bioassay_total_active": "1,063 total / 52 active",
                "pubchem_ptgs_evidence": "Human PTGS2 AID 1961827: AC50 > 30 μM (Unspecified); Rat Ptgs1 AID 1961825: AC50 = 1.49 μM (Active); Sheep COX-1 AID 333440: IC50 = 20.2 μM",
            },
            {
                "compound": "Ethyl brevifolincarboxylate (EBC)", "cid": 5487248, "inchikey": "JSEPSLOCPQODTM-UHFFFAOYSA-N",
                "tcmsp_curated_n": len(tcmsp_by_cpd["ethyl brevifolincarboxylate"]),
                "tcmsp_ptgs2": "Yes (curated)" if "PTGS2" in tcmsp_by_cpd["ethyl brevifolincarboxylate"] else "No",
                "tcmsp_targets": sorted(tcmsp_by_cpd["ethyl brevifolincarboxylate"]),
                "swisstarget_predicted": "Not applied (TCMSP-curated stratum)",
                "pubchem_bioassay_total_active": "4 total / 1 active",
                "pubchem_ptgs_evidence": "0 PTGS1/PTGS2 records in PubChem BioAssay (cellular PGE2 lowering reported in Fang et al. 2008 [Ref. 18])",
            },
            {
                "compound": "Phyllanthin", "cid": 358901, "inchikey": "KFLQGJQSLUYUBF-WOJBJXKFSA-N",
                "tcmsp_curated_n": 0,
                "tcmsp_ptgs2": "None (0 curated entries in TCMSP v2.3)",
                "tcmsp_targets": [],
                "swisstarget_predicted": f"16 genes (top-15 entries; PTGS2 Rank 15, p = 0.5702)",
                "pubchem_bioassay_total_active": "61 total / 0 active",
                "pubchem_ptgs_evidence": "0 PTGS1/PTGS2 records in PubChem BioAssay",
            },
        ]
    }


def main():
    summary = {
        "point1_and_4_energy_models": compute_point1_and_point4(),
        "point2_fisher_exact": compute_point2_fisher(),
        "point3_replicate_pca_dccm": compute_point3_replicate_pca_dccm(),
        "point5_compound_by_source": compute_point5_compound_by_source(),
    }
    out_fp = DATA / "r2_master_verification_summary.json"
    out_fp.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print("WROTE:", out_fp)

    print("\n=== POINT 1 & 4: 6-MODEL RANKING & PAIRED DIFFERENCES (CAT - EBC) ===")
    for r in summary["point1_and_4_energy_models"]:
        print(f"  {r['model']:36s} | {r['phytochem_order']}")
        if "welch_p" in r:
            print(f"     Cel={r['cel']['mean']}±{r['cel']['sd']} | Cat={r['cat']['mean']}±{r['cat']['sd']} | EBC={r['ebc']['mean']}±{r['ebc']['sd']} | Welch 95% CI={r['welch_95ci']}, P={r['welch_p']}")
        else:
            print(f"     Cel={r['cel']['dual_mean']} (A={r['cel']['protA']['mean']}±{r['cel']['protA']['frame_sd']}, B={r['cel']['protB']['mean']}±{r['cel']['protB']['frame_sd']})")
            print(f"     Cat={r['cat']['dual_mean']} (A={r['cat']['protA']['mean']}±{r['cat']['protA']['frame_sd']}, B={r['cat']['protB']['mean']}±{r['cat']['protB']['frame_sd']})")
            print(f"     EBC={r['ebc']['dual_mean']} (A={r['ebc']['protA']['mean']}±{r['ebc']['protA']['frame_sd']}, B={r['ebc']['protB']['mean']}±{r['ebc']['protB']['frame_sd']})")

    print("\n=== POINT 2: EXACT FISHER (N = 20,441) ===")
    p2 = summary["point2_fisher_exact"]
    print(f"  P={p2['two_sided_fisher_p']:.4e} | Cond MLE OR={p2['conditional_mle_or']} (95% CI {p2['conditional_exact_95ci']}) | Sample OR={p2['sample_cross_product_or']} (Woolf CI {p2['woolf_95ci']})")

    print("\n=== POINT 3: REPLICATE DCCM & COMMON-PCA BASIN RECURRENCE ===")
    for wlbl in ("10_100ns", "50_100ns"):
        print(f"\n  --- Window {wlbl} ---")
        for sk in ("cat", "ebc", "cel"):
            d = summary["point3_replicate_pca_dccm"][wlbl][sk]
            reps_p = [d["dccm_replicates"][f"Rep{i}"]["pocket_67_offdiag"] for i in (1, 2, 3)]
            reps_l = [d["dccm_replicates"][f"Rep{i}"]["loop_480_505_offdiag"] for i in (1, 2, 3)]
            occ10 = [d["replicates_on_common_pca"][f"Rep{i}"]["in_pooled_basin_1_0kcal_pct"] for i in (1, 2, 3)]
            occ15 = [d["replicates_on_common_pca"][f"Rep{i}"]["in_pooled_basin_1_5kcal_pct"] for i in (1, 2, 3)]
            print(f"  {sk.upper()}: Pocket DCCM Reps={reps_p} (Mean={d['dccm_rep_mean_sd']['pocket_mean']:+.3f}±{d['dccm_rep_mean_sd']['pocket_sd']:.3f}, Pooled={d['dccm_pooled']['pocket_67_offdiag']:+.3f})")
            print(f"       Loop   DCCM Reps={reps_l} (Mean={d['dccm_rep_mean_sd']['loop_mean']:+.3f}±{d['dccm_rep_mean_sd']['loop_sd']:.3f}, Pooled={d['dccm_pooled']['loop_480_505_offdiag']:+.3f})")
            print(f"       Common-PCA Basin <=1.0%={occ10}, <=1.5%={occ15} | Bhattacharyya={d['pairwise_bhattacharyya_overlap']} | CentroidDist(Å)={d['pairwise_centroid_dist_A']}")


if __name__ == "__main__":
    main()
