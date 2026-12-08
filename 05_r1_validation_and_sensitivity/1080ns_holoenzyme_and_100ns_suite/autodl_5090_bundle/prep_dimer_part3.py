#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part 3: Orchestrate tleap + ParmEd build of 5KIR Homodimer + Dual Ferric Fe(III)-Heme
Holoenzyme + 2:2 Ligand in physiological 0.15 M NaCl + TIP3P water, with POSRES injection.
"""
import os
import sys
import json
import subprocess
import numpy as np
import parmed as pmd
from prep_dimer_part1 import parse_5kir_dimer_and_hemes
from prep_dimer_part2 import FRCMOD_HEME_HIS, fit_heme_mol2_to_crystal, transform_ligand_mol2


def inject_posres_into_top(top_path, k_fc=1000.0):
    """Inject #ifdef POSRES heavy-atom position restraints into every solute moleculetype."""
    with open(top_path, "r", encoding="utf-8") as f:
        lines = f.readlines()

    out = []
    in_mol = False
    in_atoms = False
    cur_mol = None
    heavy_atom_ids = []
    water_ions = {"WAT", "SOL", "HOH", "Na+", "Cl-", "NA", "CL", "K+"}

    def flush_posres():
        nonlocal heavy_atom_ids
        if cur_mol and cur_mol not in water_ions and heavy_atom_ids:
            out.append("\n#ifdef POSRES\n[ position_restraints ]\n; atom  type      fx      fy      fz\n")
            for aid in heavy_atom_ids:
                out.append(f"{aid:6d}     1  {k_fc:6.1f}  {k_fc:6.1f}  {k_fc:6.1f}\n")
            out.append("#endif\n\n")
        heavy_atom_ids = []

    for ln in lines:
        stripped = ln.strip()
        if stripped.startswith("["):
            sec_name = stripped.strip("[] ").lower()
            if sec_name in ("moleculetype", "system", "molecules"):
                flush_posres()
                in_mol = (sec_name == "moleculetype")
                in_atoms = False
                cur_mol = None
            elif sec_name == "atoms":
                in_atoms = True
            else:
                in_atoms = False
            out.append(ln)
            continue

        if in_mol and cur_mol is None and stripped and not stripped.startswith(";"):
            cur_mol = stripped.split()[0]
            out.append(ln)
            continue

        if in_atoms and stripped and not stripped.startswith(";"):
            parts = stripped.split()
            if len(parts) >= 8:
                aid = int(parts[0])
                aname = parts[4]
                mass = float(parts[7])
                if aname in {"N", "CA", "C", "O", "FE", "NA", "NB", "NC", "ND"} or (cur_mol not in {"system1", "system2"} and mass > 4.0):
                    heavy_atom_ids.append(aid)
        out.append(ln)

    flush_posres()
    with open(top_path, "w", encoding="utf-8") as f:
        f.writelines(out)


def build_one_holoenzyme_dimer(sys_tag, lig_mol2, lig_frcmod, pdb_5kir, shahrokh_mol2, amber_bin, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    (pdb_A, pdb_B), heme_heavy, meta = parse_5kir_dimer_and_hemes(pdb_5kir, out_dir)

    hemA_mol2 = os.path.join(out_dir, "hemA.mol2")
    hemB_mol2 = os.path.join(out_dir, "hemB.mol2")
    fit_heme_mol2_to_crystal(shahrokh_mol2, heme_heavy["A"], hemA_mol2, "HMA")
    fit_heme_mol2_to_crystal(shahrokh_mol2, heme_heavy["B"], hemB_mol2, "HMB")

    R_AB = np.array(meta["R_AB"])
    cA = np.array(meta["cA"])
    cB = np.array(meta["cB"])
    ligA_mol2 = os.path.join(out_dir, "ligA.mol2")
    ligB_mol2 = os.path.join(out_dir, "ligB.mol2")
    transform_ligand_mol2(lig_mol2, ligA_mol2, np.eye(3), np.zeros(3), np.zeros(3), "LGA")
    transform_ligand_mol2(lig_mol2, ligB_mol2, R_AB, cA, cB, "LGB")

    frcmod_heme = os.path.join(out_dir, "heme_his_ic6.frcmod")
    with open(frcmod_heme, "w", encoding="utf-8") as f:
        f.write(FRCMOD_HEME_HIS)

    seq_hemA = meta["hemA_seq"]  # 552
    seq_hemB = meta["hemB_seq"]  # 1104
    hidA = meta["hid388_seq_A"]
    hidB = meta["hid388_seq_B"]

    ss_cmds = "\n".join([f"bond com.{i}.SG com.{j}.SG" for i, j in meta["disulfide_seq_pairs"]])

    # Step A: Build dry MMPBSA topologies in strictly contiguous order {pA HMA pB HMB LGA LGB}
    leap_dry = os.path.join(out_dir, "build_dry_and_count.in")
    with open(leap_dry, "w", encoding="utf-8") as f:
        f.write(f"""source leaprc.protein.ff14SB
source leaprc.gaff
source leaprc.gaff2
source leaprc.water.tip3p
loadamberparams {lig_frcmod}
loadamberparams {frcmod_heme}

LGA = loadmol2 {ligA_mol2}
LGB = loadmol2 {ligB_mol2}
saveamberparm LGA ligA_dry.prmtop ligA_dry.inpcrd
saveamberparm LGB ligB_dry.prmtop ligB_dry.inpcrd

pA1 = loadpdb {pdb_A}
pB1 = loadpdb {pdb_B}
hA1 = loadmol2 {hemA_mol2}
hB1 = loadmol2 {hemB_mol2}
lB1 = loadmol2 {ligB_mol2}
recA = combine {{pA1 hA1 pB1 hB1 lB1}}
{ss_cmds.replace('com.', 'recA.')}
bond recA.{hidA}.NE2 recA.{seq_hemA}.FE
bond recA.{hidB}.NE2 recA.{seq_hemB}.FE
saveamberparm recA rec_for_ligA.prmtop rec_for_ligA.inpcrd

pA2 = loadpdb {pdb_A}
pB2 = loadpdb {pdb_B}
hA2 = loadmol2 {hemA_mol2}
hB2 = loadmol2 {hemB_mol2}
lA2 = loadmol2 {ligA_mol2}
recB = combine {{pA2 hA2 pB2 hB2 lA2}}
{ss_cmds.replace('com.', 'recB.')}
bond recB.{hidA}.NE2 recB.{seq_hemA}.FE
bond recB.{hidB}.NE2 recB.{seq_hemB}.FE
saveamberparm recB rec_for_ligB.prmtop rec_for_ligB.inpcrd

pA3 = loadpdb {pdb_A}
pB3 = loadpdb {pdb_B}
HMA = loadmol2 {hemA_mol2}
HMB = loadmol2 {hemB_mol2}
lA3 = loadmol2 {ligA_mol2}
lB3 = loadmol2 {ligB_mol2}
com = combine {{pA3 HMA pB3 HMB lA3 lB3}}
{ss_cmds}
bond com.{hidA}.NE2 com.{seq_hemA}.FE
bond com.{hidB}.NE2 com.{seq_hemB}.FE
saveamberparm com complex_dry.prmtop complex_dry.inpcrd
savepdb com complex_dry.pdb

solvatebox com TIP3PBOX 12.0
quit
""")

    tleap_exe = os.path.join(amber_bin, "tleap")
    res1 = subprocess.run([tleap_exe, "-f", leap_dry], cwd=out_dir, capture_output=True, text=True)
    if res1.returncode != 0 or not os.path.exists(os.path.join(out_dir, "complex_dry.prmtop")):
        raise RuntimeError(f"tleap dry failed for {sys_tag}:\n{res1.stdout[-2000:]}\n{res1.stderr[-1000:]}")

    n_wat = 45000
    for ln in res1.stdout.splitlines():
        if "Added" in ln and "residues" in ln:
            n_wat = int(ln.strip().split()[1])
            break
    n_salt = int(round(0.150 * n_wat / 55.5))

    leap_solv = os.path.join(out_dir, "build_solv.in")
    with open(leap_solv, "w", encoding="utf-8") as f:
        f.write(f"""source leaprc.protein.ff14SB
source leaprc.gaff
source leaprc.gaff2
source leaprc.water.tip3p
loadamberparams {lig_frcmod}
loadamberparams {frcmod_heme}

pA = loadpdb {pdb_A}
pB = loadpdb {pdb_B}
HMA = loadmol2 {hemA_mol2}
HMB = loadmol2 {hemB_mol2}
LGA = loadmol2 {ligA_mol2}
LGB = loadmol2 {ligB_mol2}

com = combine {{pA HMA pB HMB LGA LGB}}
{ss_cmds}
bond com.{hidA}.NE2 com.{seq_hemA}.FE
bond com.{hidB}.NE2 com.{seq_hemB}.FE

solvatebox com TIP3PBOX 12.0
addIonsRand com Na+ 0
addIonsRand com Cl- 0
addIonsRand com Na+ {n_salt} Cl- {n_salt}

saveamberparm com complex_solv.prmtop complex_solv.inpcrd
quit
""")
    res2 = subprocess.run([tleap_exe, "-f", leap_solv], cwd=out_dir, capture_output=True, text=True)
    solv_prm = os.path.join(out_dir, "complex_solv.prmtop")
    solv_crd = os.path.join(out_dir, "complex_solv.inpcrd")
    if res2.returncode != 0 or not os.path.exists(solv_prm):
        raise RuntimeError(f"tleap solv failed for {sys_tag}:\n{res2.stdout[-2000:]}\n{res2.stderr[-1000:]}")

    amber_parm = pmd.load_file(solv_prm, solv_crd)
    pmd.tools.HMassRepartition(amber_parm, 3.024).execute()
    gro_path = os.path.join(out_dir, "complex.gro")
    top_path = os.path.join(out_dir, "complex.top")
    amber_parm.save(gro_path, overwrite=True)
    amber_parm.save(top_path, overwrite=True)
    inject_posres_into_top(top_path, k_fc=500.0)
    # Remove bulky complex_solv.prmtop/inpcrd after GROMACS conversion to save disk
    os.remove(solv_prm)
    os.remove(solv_crd)

    meta.update({"n_wat": n_wat, "n_salt_015M": n_salt, "total_solvated_atoms": len(amber_parm.atoms)})
    with open(os.path.join(out_dir, "holoenzyme_build_meta.json"), "w", encoding="utf-8") as mf:
        json.dump(meta, mf, indent=2)
    print(f"[OK] Built {sys_tag}: {len(amber_parm.atoms)} atoms ({n_wat} TIP3P waters, +{n_salt} NaCl pairs = 0.15 M)")
    return meta


if __name__ == "__main__":
    base = sys.argv[1]
    amber_bin = sys.argv[2]
    shahrokh = sys.argv[3]
    pdb_5kir = os.path.join(base, "uploads", "5KIR.pdb")
    for tag, mol2_fn, frc_fn in [
        ("dimer_cat", "cat_gaff2.mol2", "cat.frcmod"),
        ("dimer_ebc", "ebc_gaff2.mol2", "ebc.frcmod"),
        ("dimer_cel", "cel_gaff2.mol2", "cel.frcmod"),
    ]:
        build_one_holoenzyme_dimer(
            tag,
            os.path.join(base, "uploads", mol2_fn),
            os.path.join(base, "uploads", frc_fn),
            pdb_5kir,
            shahrokh,
            amber_bin,
            os.path.join(base, tag),
        )
