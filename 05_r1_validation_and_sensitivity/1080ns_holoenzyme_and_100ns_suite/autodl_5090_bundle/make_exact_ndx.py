#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Deterministic GROMACS .ndx generator parsing complex.gro directly by residue number & name.
Eliminates all interactive make_ndx group-numbering ambiguities for both Monomer and Homodimer+Heme.
"""
import sys
import os

BACKBONE_NAMES = {"N", "CA", "C", "O"}
WATER_IONS = {"WAT", "SOL", "HOH", "Na+", "Cl-", "NA", "CL", "K+"}
POCKET_SEQ_OFFSETS = set(range(315, 356)) | set(range(480, 506))  # 1-based within each 551-aa protomer


def parse_gro_atoms(gro_path):
    atoms = []
    with open(gro_path, "r", encoding="utf-8") as f:
        lines = f.readlines()
    n_atoms = int(lines[1].strip())
    for idx in range(2, 2 + n_atoms):
        ln = lines[idx]
        resnum = int(ln[0:5].strip())
        resname = ln[5:10].strip()
        aname = ln[10:15].strip()
        aid = idx - 1  # 1-based global atom index
        atoms.append((aid, resnum, resname, aname))
    return atoms


def write_ndx_group(fh, name, id_list):
    if not id_list:
        return
    fh.write(f"[ {name} ]\n")
    for i in range(0, len(id_list), 15):
        fh.write(" ".join(str(x) for x in id_list[i:i + 15]) + "\n")
    fh.write("\n")


def build_ndx(gro_path, ndx_path, mode="monomer"):
    atoms = parse_gro_atoms(gro_path)
    all_ids = [a[0] for a in atoms]

    with open(ndx_path, "w", encoding="utf-8") as fh:
        write_ndx_group(fh, "System", all_ids)
        if mode == "monomer":
            lig_names = {"CAT", "EBC", "CEL", "LGA"}
            prot = [a[0] for a in atoms if a[2] not in WATER_IONS and a[2] not in lig_names]
            bb = [a[0] for a in atoms if a[2] not in WATER_IONS and a[2] not in lig_names and a[3] in BACKBONE_NAMES]
            ca = [a[0] for a in atoms if a[2] not in WATER_IONS and a[2] not in lig_names and a[3] == "CA"]
            pkt = [a[0] for a in atoms if a[1] in POCKET_SEQ_OFFSETS and a[3] in BACKBONE_NAMES]
            lig = [a[0] for a in atoms if a[2] in lig_names]
            lig_heavy = [a[0] for a in atoms if a[2] in lig_names and not a[3].startswith("H")]
            dry = [a[0] for a in atoms if a[2] not in WATER_IONS]
            write_ndx_group(fh, "Protein", prot)
            write_ndx_group(fh, "Backbone", bb)
            write_ndx_group(fh, "C-alpha", ca)
            write_ndx_group(fh, "Pocket_Core", pkt)
            write_ndx_group(fh, "Ligand", lig)
            write_ndx_group(fh, "Ligand_Heavy", lig_heavy)
            write_ndx_group(fh, "Solute_Dry", dry)
        else:
            # Contiguous Homodimer: ProtA = 1..551, HMA = 552, ProtB = 553..1103, HMB = 1104, LGA = 1105, LGB = 1106
            cof_lig = {"HMA", "HMB", "LGA", "LGB", "HEM"}
            is_prot = lambda r: (1 <= r <= 551) or (553 <= r <= 1103)
            prot_all = [a[0] for a in atoms if is_prot(a[1])]
            bb_all = [a[0] for a in atoms if is_prot(a[1]) and a[3] in BACKBONE_NAMES]
            bb_A = [a[0] for a in atoms if 1 <= a[1] <= 551 and a[3] in BACKBONE_NAMES]
            bb_B = [a[0] for a in atoms if 553 <= a[1] <= 1103 and a[3] in BACKBONE_NAMES]
            ca_all = [a[0] for a in atoms if is_prot(a[1]) and a[3] == "CA"]
            pkt_A = [a[0] for a in atoms if a[1] in POCKET_SEQ_OFFSETS and a[3] in BACKBONE_NAMES]
            pkt_B = [a[0] for a in atoms if (a[1] - 552) in POCKET_SEQ_OFFSETS and a[3] in BACKBONE_NAMES]
            hem_AB = [a[0] for a in atoms if a[1] in (552, 1104)]
            lig_A = [a[0] for a in atoms if a[1] == 1105]
            lig_B = [a[0] for a in atoms if a[1] == 1106]
            prot_holo = [a[0] for a in atoms if 1 <= a[1] <= 1104]  # Dimer + 2x Fe-Heme receptor
            dry = [a[0] for a in atoms if a[2] not in WATER_IONS]
            write_ndx_group(fh, "Dimer_Protein", prot_all)
            write_ndx_group(fh, "Holo_Receptor", prot_holo)
            write_ndx_group(fh, "Dimer_Backbone", bb_all)
            write_ndx_group(fh, "ProtA_Backbone", bb_A)
            write_ndx_group(fh, "ProtB_Backbone", bb_B)
            write_ndx_group(fh, "Dimer_CA", ca_all)
            write_ndx_group(fh, "PocketA_Core", pkt_A)
            write_ndx_group(fh, "PocketB_Core", pkt_B)
            write_ndx_group(fh, "Heme_AB", hem_AB)
            write_ndx_group(fh, "Lig_A", lig_A)
            write_ndx_group(fh, "Lig_B", lig_B)
            write_ndx_group(fh, "Holo_Dry", dry)


if __name__ == "__main__":
    build_ndx(sys.argv[1], sys.argv[2], sys.argv[3])
