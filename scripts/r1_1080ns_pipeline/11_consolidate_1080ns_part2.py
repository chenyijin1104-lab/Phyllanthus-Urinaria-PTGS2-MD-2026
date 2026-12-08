"""Consolidate Master 1,080 ns Suite (Part 2: Aggregator for 9x100ns Monomers + 3x60ns 5KIR Holoenzyme Dimers)."""
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from importlib import import_module

M1 = import_module("11_consolidate_1080ns_part1")
BASE, R1, DATA, CLOUD, IGB5_DIR = M1.BASE, M1.R1, M1.DATA, M1.CLOUD, M1.IGB5_DIR


def summarize_monomers() -> dict:
    igb2_paths = {
        ("cat", 1): CLOUD / "node_389" / "thermo_results" / "mono_cat_rep1_ext_50to100ns",
        ("cat", 2): CLOUD / "node_588" / "thermo_results" / "mono_cat_rep2_50to100ns",
        ("cat", 3): CLOUD / "node_588" / "thermo_results" / "mono_cat_rep3_50to100ns",
        ("ebc", 1): CLOUD / "node_389" / "thermo_results" / "mono_ebc_rep1_ext_50to100ns",
        ("ebc", 2): CLOUD / "node_556" / "thermo_results" / "mono_ebc_rep2_50to100ns",
        ("ebc", 3): CLOUD / "node_556" / "thermo_results" / "mono_ebc_rep3_50to100ns",
        ("cel", 1): CLOUD / "node_389" / "thermo_results" / "mono_cel_rep1_ext_50to100ns",
        ("cel", 2): CLOUD / "node_588" / "thermo_results" / "mono_cel_rep2_ext_50to100ns",
        ("cel", 3): CLOUD / "node_588" / "thermo_results" / "mono_cel_rep3_ext_50to100ns",
    }
    igb2_full_10_100 = {
        ("cat", 2): CLOUD / "node_588" / "thermo_results" / "mono_cat_rep2_10to100ns",
        ("cat", 3): CLOUD / "node_588" / "thermo_results" / "mono_cat_rep3_10to100ns",
        ("ebc", 2): CLOUD / "node_556" / "thermo_results" / "mono_ebc_rep2_10to100ns",
        ("ebc", 3): CLOUD / "node_556" / "thermo_results" / "mono_ebc_rep3_10to100ns",
    }
    out = {}
    rows = []
    for sk, label in [("cat", "(−)-Catechin"), ("ebc", "EBC"), ("cel", "Celecoxib")]:
        reps = []
        for r in (1, 2, 3):
            sr = M1.get_full_100ns_series(sk, r)
            t = sr["t"]
            m_eq = (t >= 10.0) & (t <= 100.0)
            m_w1 = (t >= 10.0) & (t <= 50.0)
            m_w2 = (t > 50.0) & (t <= 100.0)

            d2_dir = igb2_paths[(sk, r)]
            d5_dir = IGB5_DIR / f"{sk}_rep{r}_50to100"
            igb2 = M1.parse_mmpbsa_dat(d2_dir / "FINAL_IGB2.dat")
            ie_acf = M1.parse_frames_ie_acf(d2_dir / "FRAMES_IGB2.csv", stride_ps=500.0)
            igb5 = M1.parse_mmpbsa_dat(d5_dir / "FINAL_IGB5.dat")
            nma = M1.parse_nmode_dat(d5_dir / "FINAL_POCKET_NMODE.dat")
            dccm = M1.off_diag_dccm(d5_dir / "dccm_ca.dat")
            full_10_100 = M1.parse_mmpbsa_dat(igb2_full_10_100[(sk, r)] / "FINAL_IGB2.dat") if (sk, r) in igb2_full_10_100 else None

            dh2 = igb2["DELTA TOTAL"]["mean"]
            dh5 = igb5.get("DELTA TOTAL", {}).get("mean")
            tds_ie = ie_acf["minus_TdS_IE_kcal"]
            tds_nma = nma.get("DELTA_S_total", {}).get("minus_TdS_mean")
            dg_ie = round(dh2 + tds_ie, 3)
            dg_nma = round(dh2 + tds_nma, 3) if tds_nma is not None else None

            rec = {
                "replicate": r,
                "bb_10_100_mean": round(float(np.mean(sr["bb"][m_eq])), 3),
                "bb_10_50_mean": round(float(np.mean(sr["bb"][m_w1])), 3),
                "bb_50_100_mean": round(float(np.mean(sr["bb"][m_w2])), 3),
                "lg_10_100_mean": round(float(np.mean(sr["lg"][m_eq])), 3),
                "lg_50_100_mean": round(float(np.mean(sr["lg"][m_w2])), 3),
                "rg_10_100_mean": round(float(np.mean(sr["rg"][m_eq])), 3),
                "hb_10_100_mean": round(float(np.mean(sr["hb"][m_eq])), 3),
                "hb_50_100_mean": round(float(np.mean(sr["hb"][m_w2])), 3),
                "hb_occ_ge1_10_100_pct": round(float(np.mean(sr["hb"][m_eq] >= 1) * 100.0), 2),
                "igb2_50_100": igb2,
                "igb2_10_100": full_10_100,
                "igb5_50_100": igb5,
                "ie_and_acf": ie_acf,
                "pocket_nma_26f": nma,
                "dccm_50_100": dccm,
                "dG_bind_IE_kcal": dg_ie,
                "dG_bind_pocketNMA_kcal": dg_nma,
            }
            reps.append(rec)
            rows.append({
                "System": label, "Replicate": f"Rep {r}",
                "BB_RMSD_10_100_A": rec["bb_10_100_mean"], "BB_10_50_A": rec["bb_10_50_mean"], "BB_50_100_A": rec["bb_50_100_mean"],
                "Lig_RMSD_10_100_A": rec["lg_10_100_mean"], "Rg_10_100_A": rec["rg_10_100_mean"],
                "HB_10_100": rec["hb_10_100_mean"], "HB_occ_pct": rec["hb_occ_ge1_10_100_pct"],
                "dH_igb2_50_100": dh2, "dH_igb2_SD": igb2["DELTA TOTAL"]["sd"],
                "dH_igb5_50_100": dh5, "minus_TdS_IE": tds_ie, "dG_IE": dg_ie,
                "minus_TdS_pocketNMA": tds_nma, "dG_pocketNMA": dg_nma,
                "Neff": ie_acf["N_eff"], "SEM_ACF": ie_acf["sem_acf_kcal"],
                "DCCM_pocket": dccm.get("pocket_67_offdiag"),
            })

        def gstat(vals):
            v = [x for x in vals if x is not None]
            return {"mean": round(float(np.mean(v)), 3), "sd": round(float(np.std(v, ddof=1)), 3)} if len(v) >= 2 else {}

        out[sk] = {
            "label": label,
            "replicates": reps,
            "triplicate_grand": {
                "bb_10_100_A": gstat([x["bb_10_100_mean"] for x in reps]),
                "bb_split_abs_delta_A": round(float(np.mean([abs(x["bb_50_100_mean"] - x["bb_10_50_mean"]) for x in reps])), 3),
                "lg_10_100_A": gstat([x["lg_10_100_mean"] for x in reps]),
                "rg_10_100_A": gstat([x["rg_10_100_mean"] for x in reps]),
                "hb_10_100": gstat([x["hb_10_100_mean"] for x in reps]),
                "hb_occ_pct": gstat([x["hb_occ_ge1_10_100_pct"] for x in reps]),
                "igb2_50_100_kcal": gstat([x["igb2_50_100"]["DELTA TOTAL"]["mean"] for x in reps]),
                "igb5_50_100_kcal": gstat([x["igb5_50_100"].get("DELTA TOTAL", {}).get("mean") for x in reps]),
                "minus_TdS_IE_kcal": gstat([x["ie_and_acf"]["minus_TdS_IE_kcal"] for x in reps]),
                "dG_IE_kcal": gstat([x["dG_bind_IE_kcal"] for x in reps]),
                "minus_TdS_pocketNMA_kcal": gstat([x["pocket_nma_26f"].get("DELTA_S_total", {}).get("minus_TdS_mean") for x in reps]),
                "dG_pocketNMA_kcal": gstat([x["dG_bind_pocketNMA_kcal"] for x in reps]),
                "dccm_pocket_50_100": gstat([x["dccm_50_100"].get("pocket_67_offdiag") for x in reps]),
            },
        }
    pd.DataFrame(rows).to_csv(DATA / "r1_monomer_9x100ns_summary.csv", index=False)
    return out


def summarize_dimers() -> dict:
    out, rows = {}, []
    for sk, label in [("cat", "(−)-Catechin"), ("ebc", "EBC"), ("cel", "Celecoxib")]:
        ddir = CLOUD / "node_389" / f"dimer_{sk}"
        bb_all = np.loadtxt(ddir / "cpptraj_dimer_bb.dat", comments="#")[:, 1]
        hm_core = np.loadtxt(ddir / "cpptraj_heme_core.dat", comments="#")[:, 1]
        lg_a = np.loadtxt(ddir / "cpptraj_ligA.dat", comments="#")[:, 1]
        lg_b = np.loadtxt(ddir / "cpptraj_ligB.dat", comments="#")[:, 1]
        _, bb_a = M1.load_xvg(ddir / "rmsd_protA_backbone.xvg")
        _, bb_b = M1.load_xvg(ddir / "rmsd_protB_backbone.xvg")
        _, pk_a = M1.load_xvg(ddir / "rmsd_pocketA_core.xvg")
        _, pk_b = M1.load_xvg(ddir / "rmsd_pocketB_core.xvg")
        t_rg, rg = M1.load_xvg(ddir / "gyrate_dimer.xvg")
        t, hb_a = M1.load_xvg(ddir / "hbond_ligA.xvg")
        _, hb_b = M1.load_xvg(ddir / "hbond_ligB.xvg")
        m_eq = (t >= 10.0) & (t <= 60.0)
        rg_clean = rg[(t_rg >= 10.0) & (t_rg <= 60.0) & (rg * 10.0 < 35.0)] * 10.0

        tA = CLOUD / "node_389" / "thermo_results" / f"dimer_{sk}_protA"
        tB = CLOUD / "node_389" / "thermo_results" / f"dimer_{sk}_protB"
        pa2 = M1.parse_mmpbsa_dat(tA / "FINAL_IGB2.dat")
        pa5 = M1.parse_mmpbsa_dat(tA / "FINAL_IGB5.dat")
        ieA = M1.parse_frames_ie_acf(tA / "FRAMES_IGB2.csv", stride_ps=1000.0)
        pb2 = M1.parse_mmpbsa_dat(tB / "FINAL_IGB2_PROTB.dat")
        pb5 = M1.parse_mmpbsa_dat(tB / "FINAL_IGB5_PROTB.dat")
        ieB = M1.parse_frames_ie_acf(tB / "FRAMES_IGB2_PROTB.csv", stride_ps=1000.0)

        m2 = [pa2["DELTA TOTAL"]["mean"], pb2["DELTA TOTAL"]["mean"]]
        m5 = [pa5["DELTA TOTAL"]["mean"], pb5["DELTA TOTAL"]["mean"]]
        rec = {
            "label": label,
            "dimer_bb_10_60_A": round(float(np.mean(bb_all)), 3),
            "dimer_bb_10_60_sd": round(float(np.std(bb_all, ddof=1)), 3),
            "dimer_bb_split_delta_A": round(float(abs(np.mean(bb_all[25:]) - np.mean(bb_all[:25]))), 3),
            "protA_bb_A": round(float(np.mean(bb_a[1000:] * 10.0)), 3),
            "protB_bb_A": round(float(np.mean(bb_b[1000:] * 10.0)), 3),
            "pocketA_A": round(float(np.mean(pk_a[1000:] * 10.0)), 3),
            "pocketB_A": round(float(np.mean(pk_b[1000:] * 10.0)), 3),
            "heme_AB_rmsd_A": round(float(np.mean(hm_core)), 3),
            "heme_AB_rmsd_sd": round(float(np.std(hm_core, ddof=1)), 3),
            "ligA_rmsd_A": round(float(np.mean(lg_a)), 3),
            "ligB_rmsd_A": round(float(np.mean(lg_b)), 3),
            "rg_dimer_A": round(float(np.mean(rg_clean)), 3),
            "hb_ligA": round(float(np.mean(hb_a[m_eq])), 3),
            "hb_ligB": round(float(np.mean(hb_b[m_eq])), 3),
            "hb_occA_pct": round(float(np.mean(hb_a[m_eq] >= 1) * 100.0), 2),
            "hb_occB_pct": round(float(np.mean(hb_b[m_eq] >= 1) * 100.0), 2),
            "protA_igb2": pa2, "protA_igb5": pa5, "protA_ie": ieA,
            "protB_igb2": pb2, "protB_igb5": pb5, "protB_ie": ieB,
            "dual_protomer_mean_igb2": round(float(np.mean(m2)), 3),
            "dual_protomer_sd_igb2": round(float(np.std(m2, ddof=1)), 3),
            "dual_protomer_mean_igb5": round(float(np.mean(m5)), 3),
            "dual_protomer_sd_igb5": round(float(np.std(m5, ddof=1)), 3),
        }
        out[sk] = rec
        rows.append({
            "Holoenzyme_Complex": f"{label}-5KIR Dimer + 2 Fe(III)-Heme",
            "Dimer_BB_RMSD_A": rec["dimer_bb_10_60_A"], "Heme_RMSD_A": rec["heme_AB_rmsd_A"],
            "LigA_RMSD_A": rec["ligA_rmsd_A"], "LigB_RMSD_A": rec["ligB_rmsd_A"],
            "HB_A": rec["hb_ligA"], "HB_B": rec["hb_ligB"],
            "ProtA_igb2": m2[0], "ProtB_igb2": m2[1], "Dual_Mean_igb2": rec["dual_protomer_mean_igb2"],
            "ProtA_igb5": m5[0], "ProtB_igb5": m5[1], "Dual_Mean_igb5": rec["dual_protomer_mean_igb5"],
        })
    pd.DataFrame(rows).to_csv(DATA / "r1_holoenzyme_dimer_3x60ns_summary.csv", index=False)
    return out


if __name__ == "__main__":
    mono = summarize_monomers()
    dimer = summarize_dimers()
    propka = json.loads((DATA / "holoenzyme_dimer" / "propka3_5KIR_active_site_summary.json").read_text(encoding="utf-8"))
    master = {
        "total_md_sampling_ns": 1080,
        "monomer_9x100ns_ns": 900,
        "holoenzyme_dimer_3x60ns_ns": 180,
        "monomer_9x100ns": mono,
        "holoenzyme_dimer_3x60ns": dimer,
        "propka3_pH74_audit": propka,
    }
    (DATA / "r1_1080ns_master_consolidated.json").write_text(json.dumps(master, indent=2), encoding="utf-8")
    print("WROTE r1_1080ns_master_consolidated.json SUCCESSFULLY!")
