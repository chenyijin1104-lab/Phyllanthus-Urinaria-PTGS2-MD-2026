#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Parse authentic PROPKA 3.5.1 output (5KIR_propka3.pka) for active-site, peroxidase-site,
and selectivity-pocket titratable residues across both Protomer A and Protomer B at pH 7.4.
"""
import os
import csv
import json

PKA_PATH = r"D:\netpharm_MD\R1_revision\data\holoenzyme_dimer\5KIR_propka3.pka"
META_PATH = r"D:\netpharm_MD\R1_revision\data\holoenzyme_dimer\dimer_cat_build_meta.json"
OUT_JSON = r"D:\netpharm_MD\R1_revision\data\holoenzyme_dimer\propka3_5KIR_active_site_summary.json"
OUT_CSV = r"D:\netpharm_MD\R1_revision\data\holoenzyme_dimer\propka3_5KIR_active_site_summary.csv"

KEY_RESIDUES = {
    ("HIS", 90): ("Selectivity pocket H-bond donor/acceptor", "HIE (neutral)"),
    ("ARG", 120): ("Channel constriction gate cationic anchor", "ARG (+1)"),
    ("HIS", 207): ("Distal peroxidase catalytic histidine", "HIE (neutral)"),
    ("TYR", 348): ("Hydrophobic channel H-bond partner to Tyr385", "TYR (neutral)"),
    ("TYR", 355): ("Constriction gate phenolic barrier", "TYR (neutral)"),
    ("TYR", 385): ("Catalytic radical-forming tyrosine at channel apex", "TYR (neutral)"),
    ("HIS", 386): ("Peroxidase-cyclooxygenase bridging histidine", "HIE (neutral)"),
    ("HIS", 388): ("Proximal axial Fe(III)-Heme coordinating ligand", "HID (neutral, NE2->Fe)"),
    ("ARG", 513): ("COX-2 side-pocket cationic determinant", "ARG (+1)"),
    ("GLU", 524): ("Constriction gate salt-bridge partner", "GLU (-1)"),
}


def main():
    in_summary = False
    parsed = {}
    with open(PKA_PATH, "r", encoding="utf-8") as f:
        for ln in f:
            if "SUMMARY OF THIS PREDICTION" in ln:
                in_summary = True
                continue
            if in_summary:
                if ln.strip().startswith("-----") or ln.strip().startswith("Group"):
                    continue
                if "Free energy of" in ln:
                    break
                parts = ln.split()
                if len(parts) >= 4 and parts[1].isdigit():
                    resn = parts[0]
                    resi = int(parts[1])
                    ch = parts[2]
                    pka = float(parts[3].replace("*", ""))
                    model_pka = float(parts[4]) if len(parts) >= 5 else None
                    parsed[(resn, resi, ch)] = {"pka": pka, "model_pka": model_pka}

    rows = []
    for (resn, resi), (role, assigned) in sorted(KEY_RESIDUES.items(), key=lambda x: x[0][1]):
        pA = parsed.get((resn, resi, "A"), {})
        pB = parsed.get((resn, resi, "B"), {})
        rows.append({
            "residue": f"{resn}{resi}",
            "pKa_chainA": pA.get("pka"),
            "pKa_chainB": pB.get("pka"),
            "model_pKa": pA.get("model_pka"),
            "assigned_state_pH7_4": assigned,
            "structural_role": role,
        })

    with open(META_PATH, "r", encoding="utf-8") as mf:
        build_meta = json.load(mf)

    out_obj = {
        "source_pdb": "5KIR (human COX-2 homodimer, Chain A + Chain B)",
        "propka_version": "3.5.1",
        "target_pH": 7.4,
        "holoenzyme_topology_summary": {
            "protomer_A_residues": build_meta["n_res_A"],
            "protomer_B_residues": build_meta["n_res_B"],
            "disulfide_bonds_total": len(build_meta["disulfide_seq_pairs"]),
            "ca_rmsd_chainA_to_chainB_A": build_meta["ca_rmsd_A_to_B"],
            "tip3p_waters": build_meta["n_wat"],
            "physiological_nacl_015M_pairs": build_meta["n_salt_015M"],
            "total_solvated_atoms_cat_ebc": build_meta["total_solvated_atoms"],
        },
        "active_site_pka_audit": rows,
    }
    with open(OUT_JSON, "w", encoding="utf-8") as jf:
        json.dump(out_obj, jf, indent=2)
    with open(OUT_CSV, "w", encoding="utf-8", newline="") as cf:
        w = csv.DictWriter(cf, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"[OK] Saved {len(rows)} active-site PROPKA 3.5.1 records -> {OUT_CSV}")


if __name__ == "__main__":
    main()
