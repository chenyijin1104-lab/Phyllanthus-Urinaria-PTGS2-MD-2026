#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part 2: Build crystal-positioned Shahrokh ferric Fe(III)-Heme MOL2s (hemA.mol2, hemB.mol2),
Chain-B ligand MOL2s, His388-Fe(III) frcmod, and tleap + ParmEd GROMACS holoenzyme topologies.
"""
import os
import sys
import json
import subprocess
import numpy as np
from prep_dimer_part1 import parse_5kir_dimer_and_hemes, kabsch_transform


FRCMOD_HEME_HIS = """Ferric-high-spin Fe(III)-protoporphyrin IX with axial His388(HID) NE2 coordination
MASS
fe  55.85

BOND
fe-nc 100.000   2.000
fe-nd 100.000   2.000
NB-fe  65.000   2.120
cg-ha 341.500   1.089

ANGLE
nc-fe-nd  132.000  85.521
fe-nc-cc  100.000 125.320
fe-nd-cd  100.000 125.320
nc-fe-nc   38.000 147.303
nd-fe-nd   38.000 147.778
NB-fe-nc   50.000  90.000
NB-fe-nd   50.000  90.000
CR-NB-fe   50.000 125.000
CV-NB-fe   50.000 125.000
cc-cc-cg   65.600 123.920
cd-cd-cg   65.600 123.920
nc-cc-cg   68.500 123.000
nd-cd-cg   68.500 123.000
ha-cc-ha   38.000 117.650
ha-cd-ha   38.000 117.650
cc-cg-ha   46.600 123.740
cd-cg-ha   46.600 123.740
cd-cg-cc   63.800 130.920

DIHEDRAL
X -NB-fe-X   1     0.000       0.000       2.000
X -CR-NB-X   2    10.000     180.000       2.000
X -CV-NB-X   2    10.000     180.000       2.000
X -cc-c3-X   3     0.000     180.000       2.000
X -cd-c3-X   3     0.000     180.000       2.000
X -cg-cc-X   4    16.000     180.000       2.000
X -cg-cd-X   4    16.000     180.000       2.000
cg-cc-nc-fe  1     0.000     180.000       2.000
cg-cd-nd-fe  1     0.000     180.000       2.000
cc-cc-nc-fe  1     0.000     180.000       2.000
cd-cd-nd-fe  1     0.000     180.000       2.000
nd-fe-nc-cc  1     0.000     180.000       2.000
nc-fe-nd-cd  1     0.000     180.000       2.000
cc-nc-fe-nc  1     1.600     180.000       2.000
cd-nd-fe-nd  1     1.600     180.000       2.000
cc-nc-fe-NB  1     0.000     180.000       2.000
cd-nd-fe-NB  1     0.000     180.000       2.000

IMPROPER
cc-cd-cg-ha         1.1          180.0         2.0
X -X -cg-ha         1.1          180.0         2.0
X -X -cc-X          1.1          180.0         2.0
X -X -cd-X          1.1          180.0         2.0
cc-cc-nc-fe         1.1          180.0         2.0
cd-cd-nd-fe         1.1          180.0         2.0
c3-o -c -o         10.5          180.0         2.0

NONBON
fe 1.8000 0.0100 1.0
"""


def fit_heme_mol2_to_crystal(template_mol2, crystal_heavy_dict, out_mol2, resname):
    """Map Shahrokh IC6 HEM.mol2 onto exact 5KIR crystal heavy-atom coordinates."""
    with open(template_mol2, "r", encoding="utf-8") as f:
        lines = f.readlines()

    atoms = []
    bonds = []
    sec = None
    atom_line_indices = []
    for idx, ln in enumerate(lines):
        if ln.startswith("@<TRIPOS>ATOM"):
            sec = "ATOM"; continue
        elif ln.startswith("@<TRIPOS>BOND"):
            sec = "BOND"; continue
        elif ln.startswith("@<TRIPOS>"):
            sec = "OTHER"; continue
        if sec == "ATOM" and ln.strip():
            p = ln.split()
            atoms.append({
                "idx": int(p[0]), "name": p[1],
                "xyz": np.array([float(p[2]), float(p[3]), float(p[4])]),
                "atype": p[5], "charge": p[8], "raw": ln
            })
            atom_line_indices.append(idx)
        elif sec == "BOND" and ln.strip():
            p = ln.split()
            bonds.append((int(p[1]), int(p[2])))

    # Global Kabsch on 43 porphyrin/propionate heavy atoms first, then exact replacement for heavy atoms
    # and local parent-heavy-atom translation+rotation for attached hydrogens!
    heavy_tmpl = []
    heavy_crys = []
    by_idx = {a["idx"]: a for a in atoms}
    adj = {a["idx"]: [] for a in atoms}
    for b1, b2 in bonds:
        adj[b1].append(b2)
        adj[b2].append(b1)

    for a in atoms:
        if not a["name"].startswith("H"):
            assert a["name"] in crystal_heavy_dict, f"Missing crystal heavy atom {a['name']}"
            heavy_tmpl.append(a["xyz"])
            heavy_crys.append(crystal_heavy_dict[a["name"]])

    R_g, cT, cC = kabsch_transform(np.array(heavy_tmpl), np.array(heavy_crys))
    new_xyz = {}
    for a in atoms:
        if not a["name"].startswith("H"):
            new_xyz[a["idx"]] = crystal_heavy_dict[a["name"]].copy()

    # Place each H relative to its bonded heavy parent + heavy neighbors via local Kabsch
    for a in atoms:
        if a["name"].startswith("H"):
            parent_id = adj[a["idx"]][0]
            local_ids = [parent_id] + [nb for nb in adj[parent_id] if not by_idx[nb]["name"].startswith("H")]
            for nb in list(local_ids[1:]):
                for nb2 in adj[nb]:
                    if not by_idx[nb2]["name"].startswith("H") and nb2 not in local_ids:
                        local_ids.append(nb2)
            if len(local_ids) >= 3:
                P_loc = np.array([by_idx[i]["xyz"] for i in local_ids])
                Q_loc = np.array([new_xyz[i] for i in local_ids])
                Rl, cPl, cQl = kabsch_transform(P_loc, Q_loc)
                # Anchor displacement strictly at exact crystal parent heavy atom
                disp = (a["xyz"] - by_idx[parent_id]["xyz"]) @ Rl
                new_xyz[a["idx"]] = new_xyz[parent_id] + disp
            else:
                disp = (a["xyz"] - by_idx[parent_id]["xyz"]) @ R_g
                new_xyz[a["idx"]] = new_xyz[parent_id] + disp

    # Restore exact -1.000000 e integer charge for neutral-His388 coordinated ferric Fe(III)-protoporphyrin IX
    # (removing the -0.5976 e P450 Cys-thiolate CYP->FE charge-transfer offset so q_FE = +0.8468 e, sum = -1.0000 e)
    raw_sum = sum(float(a["charge"]) for a in atoms)
    fe_shift = -1.000000 - raw_sum
    out_lines = list(lines)
    for a, lidx in zip(atoms, atom_line_indices):
        x, y, z = new_xyz[a["idx"]]
        q_val = float(a["charge"]) + (fe_shift if a["name"] == "FE" else 0.0)
        out_lines[lidx] = f"{a['idx']:4d} {a['name']:<10s} {x:10.4f} {y:10.4f} {z:10.4f} {a['atype']:<6s} 1 {resname:<8s} {q_val:8.4f}\n"

    with open(out_mol2, "w", encoding="utf-8") as f:
        f.writelines(out_lines)


def transform_ligand_mol2(in_mol2, out_mol2, R, cA, cB, new_resname):
    with open(in_mol2, "r", encoding="utf-8") as f:
        lines = f.readlines()
    sec = None
    out = []
    for ln in lines:
        if ln.startswith("@<TRIPOS>MOLECULE"):
            sec = "MOL"; out.append(ln); continue
        elif ln.startswith("@<TRIPOS>ATOM"):
            sec = "ATOM"; out.append(ln); continue
        elif ln.startswith("@<TRIPOS>"):
            sec = "OTHER"; out.append(ln); continue
        if sec == "MOL" and ln.strip() and len(out) >= 2 and out[-1].startswith("@<TRIPOS>MOLECULE"):
            out.append(f"{new_resname}\n")
            sec = "MOL_REST"
            continue
        if sec == "ATOM" and ln.strip():
            p = ln.split()
            xyz = np.array([float(p[2]), float(p[3]), float(p[4])])
            xyz_b = (xyz - cA) @ R + cB
            out.append(f"{int(p[0]):7d} {p[1]:<8s} {xyz_b[0]:10.4f} {xyz_b[1]:10.4f} {xyz_b[2]:10.4f} {p[5]:<6s} {p[6]:>3s} {new_resname:<6s} {p[8]:>10s}\n")
        else:
            out.append(ln)
    with open(out_mol2, "w", encoding="utf-8") as f:
        f.writelines(out)
