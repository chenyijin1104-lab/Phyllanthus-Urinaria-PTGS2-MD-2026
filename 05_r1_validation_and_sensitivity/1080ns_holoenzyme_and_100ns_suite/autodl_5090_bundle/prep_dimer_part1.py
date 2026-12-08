#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part 1: Prepare clean 5KIR Homodimer (Chain A + Chain B, 10 CYX disulfides, HID388)
and dual ferric Fe(III)-Protoporphyrin IX (Shahrokh IC6 + axial His388 coordination)
plus Kabsch-mapped Chain B ligand MOL2 files for CAT, EBC, and CEL.
"""
import os
import sys
import json
import numpy as np

DISULFIDE_RESNUMS = {36, 37, 41, 47, 57, 59, 69, 159, 569, 575}
DISULFIDE_PAIRS_PDB = [(36, 47), (37, 159), (41, 57), (59, 69), (569, 575)]


def kabsch_transform(P, Q):
    """Find R, cP, cQ mapping P -> Q: (X - cP) @ R + cQ."""
    cP = P.mean(axis=0)
    cQ = Q.mean(axis=0)
    H = (P - cP).T @ (Q - cQ)
    U, S, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    return R, cP, cQ


def parse_5kir_dimer_and_hemes(pdb_path, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    chain_lines = {"A": [], "B": []}
    seq_map = {"A": {}, "B": {}}
    ca_coords = {"A": {}, "B": {}}
    heme_heavy = {"A": {}, "B": {}}
    seq_counter = 0

    for target_ch in ("A", "B"):
        seen_res = []
        seen_set = set()
        with open(pdb_path, "r", encoding="utf-8") as f:
            for line in f:
                if line.startswith("ATOM") and line[21] == target_ch and line[16] in (" ", "A"):
                    aname = line[12:16].strip()
                    elem = line[76:78].strip() if len(line) >= 78 else ""
                    if elem == "H" or aname.startswith(("H", "1H", "2H", "3H")):
                        continue
                    resnum = int(line[22:26])
                    icode = line[26]
                    rkey = (resnum, icode)
                    orig_resn = line[17:20].strip()
                    if rkey not in seen_set:
                        seen_set.add(rkey)
                        seq_counter += 1
                        seen_res.append(rkey)
                        seq_map[target_ch][rkey] = seq_counter
                    if orig_resn == "CYS" and resnum in DISULFIDE_RESNUMS and icode == " ":
                        new_resn = "CYX"
                    elif orig_resn == "HIS" and resnum == 388 and icode == " ":
                        new_resn = "HID"
                    elif orig_resn == "HIS":
                        new_resn = "HIE"
                    else:
                        new_resn = orig_resn
                    fixed_line = line[:16] + " " + f"{new_resn:>3s} " + target_ch + f"{seq_counter:4d} " + line[27:]
                    chain_lines[target_ch].append(fixed_line)
                    if aname == "CA" and icode == " ":
                        ca_coords[target_ch][resnum] = np.array([
                            float(line[30:38]), float(line[38:46]), float(line[46:54])
                        ])
                elif line.startswith("HETATM") and line[21] == target_ch and line[17:20].strip() == "COH" and line[16] in (" ", "A"):
                    aname = line[12:16].strip()
                    elem = line[76:78].strip() if len(line) >= 78 else ""
                    if elem == "H" or aname.startswith("H"):
                        continue
                    if aname == "CO":
                        aname = "FE"
                    heme_heavy[target_ch][aname] = np.array([
                        float(line[30:38]), float(line[38:46]), float(line[46:54])
                    ])

    pdb_A = os.path.join(out_dir, "protein_chainA_clean.pdb")
    pdb_B = os.path.join(out_dir, "protein_chainB_clean.pdb")
    with open(pdb_A, "w", encoding="utf-8") as outA:
        for line in chain_lines["A"]:
            outA.write(line)
        outA.write("TER\nEND\n")
    with open(pdb_B, "w", encoding="utf-8") as outB:
        for line in chain_lines["B"]:
            outB.write(line)
        outB.write("TER\nEND\n")

    common_ca = sorted(set(ca_coords["A"]) & set(ca_coords["B"]))
    PA = np.array([ca_coords["A"][r] for r in common_ca])
    PB = np.array([ca_coords["B"][r] for r in common_ca])
    R_AB, cA, cB = kabsch_transform(PA, PB)
    rmsd_AB = float(np.sqrt(np.mean(np.sum(((PA - cA) @ R_AB + cB - PB) ** 2, axis=1))))

    # Contiguous topology order: [protA (1..551), HMA (552), protB (553..1103), HMB (1104), LGA (1105), LGB (1106)]
    ss_A = [(seq_map["A"][(r1, " ")], seq_map["A"][(r2, " ")]) for r1, r2 in DISULFIDE_PAIRS_PDB]
    # Note: seq_map["B"] currently holds 552..1102; inserting HMA at 552 shifts protB in combined unit by +1 -> 553..1103!
    ss_B = [(seq_map["B"][(r1, " ")] + 1, seq_map["B"][(r2, " ")] + 1) for r1, r2 in DISULFIDE_PAIRS_PDB]

    meta = {
        "pdb_A": pdb_A,
        "pdb_B": pdb_B,
        "n_res_A": len(seq_map["A"]),
        "n_res_B": len(seq_map["B"]),
        "hid388_seq_A": seq_map["A"][(388, " ")],
        "hemA_seq": 552,
        "hid388_seq_B": seq_map["B"][(388, " ")] + 1,
        "hemB_seq": 1104,
        "disulfide_seq_pairs": ss_A + ss_B,
        "ca_rmsd_A_to_B": round(rmsd_AB, 4),
        "R_AB": R_AB.tolist(),
        "cA": cA.tolist(),
        "cB": cB.tolist(),
    }
    return (pdb_A, pdb_B), heme_heavy, meta
