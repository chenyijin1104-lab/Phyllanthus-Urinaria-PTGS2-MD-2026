#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part A: Build deterministic .ndx files and generate the 12 LPT-ordered GPU job scripts
(3x 100ns 5KIR Homodimer+2xFe-Heme Holoenzyme + 4x 100ns Fresh Monomers + 5x 50->100ns Extensions).
"""
import os
import stat
import subprocess

BASE = "/root/autodl-tmp/r1_suite"
MDP = f"{BASE}/mdp"
JOBS = f"{BASE}/jobs"
LOGS = f"{BASE}/logs"
os.makedirs(JOBS, exist_ok=True)
os.makedirs(LOGS, exist_ok=True)

PY = "/root/miniconda3/bin/python"
GMX = "/usr/local/bin/gmx"
NDX_SCRIPT = f"{BASE}/scripts/make_exact_ndx.py"


def write_exec(path, content):
    with open(path, "w", encoding="utf-8") as f:
        f.write(content.replace("\r\n", "\n"))
    os.chmod(path, os.stat(path).st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)


# 1. Build exact analysis.ndx for all 3 dimers and 3 monomers
for d in ("dimer_cat", "dimer_ebc", "dimer_cel"):
    subprocess.run([PY, NDX_SCRIPT, f"{BASE}/{d}/complex.gro", f"{BASE}/{d}/analysis.ndx", "dimer"], check=True)
for m in ("mono_cat", "mono_ebc", "mono_cel"):
    subprocess.run([PY, NDX_SCRIPT, f"{BASE}/{m}/em.gro", f"{BASE}/{m}/analysis.ndx", "monomer"], check=True)


# Helper snippet for GROMACS 2024 hbond compatibility (hbond-legacy vs hbond)
HBOND_FUNC = """
run_hbond() {
  local tpr=$1 xtc=$2 ndx=$3 grp1=$4 grp2=$5 out=$6
  if $GMX help commands 2>/dev/null | grep -q "hbond-legacy"; then
    echo -e "${grp1}\\n${grp2}" | $GMX hbond-legacy -s "$tpr" -f "$xtc" -n "$ndx" -num "$out" || true
  else
    $GMX hbond -s "$tpr" -f "$xtc" -n "$ndx" -r "$grp1" -t "$grp2" -num "$out" || true
  fi
}
"""


def make_dimer_job(idx, tag):
    wdir = f"{BASE}/{tag}"
    jname = f"job_{idx:02d}_{tag}_60ns"
    script = f"""#!/bin/bash
set -euo pipefail
export PATH="/usr/local/cuda-12.8/bin:/root/autodl-tmp/gmx2024/bin:/root/miniconda3/bin:$PATH"
export LD_LIBRARY_PATH="/usr/local/cuda-12.8/lib64:/root/autodl-tmp/gmx2024/lib:/root/autodl-tmp/gmx2024/lib64:${{LD_LIBRARY_PATH:-}}"
export CUDA_VISIBLE_DEVICES=$1
GMX="{GMX}"
NTOMP=24
cd "{wdir}"
{HBOND_FUNC}

echo "[$(date)] Starting {jname} on GPU $CUDA_VISIBLE_DEVICES"
if [ ! -f "em.gro" ]; then
  $GMX grompp -f "{MDP}/em.mdp" -c complex.gro -p complex.top -o em.tpr -maxwarn 3
  $GMX mdrun -ntmpi 1 -ntomp $NTOMP -deffnm em
fi

if [ ! -f "nvt.gro" ]; then
  rm -f nvt.* step*.pdb #*
  $GMX grompp -f "{MDP}/nvt_{tag}.mdp" -c em.gro -r em.gro -p complex.top -o nvt.tpr -maxwarn 3
  $GMX mdrun -ntmpi 1 -ntomp $NTOMP -deffnm nvt -nb gpu -pme gpu -bonded cpu -update cpu
fi

if [ ! -f "npt.gro" ]; then
  rm -f npt.* step*.pdb #*
  $GMX grompp -f "{MDP}/npt_dimer.mdp" -c nvt.gro -r nvt.gro -t nvt.cpt -p complex.top -o npt.tpr -maxwarn 3
  $GMX mdrun -ntmpi 1 -ntomp $NTOMP -deffnm npt -nb gpu -pme gpu -bonded cpu -update cpu
fi

if [ ! -f "md_60ns.gro" ]; then
  if [ ! -f "md_60ns.tpr" ]; then
    $GMX grompp -f "{MDP}/md_60ns_dimer.mdp" -c npt.gro -t npt.cpt -p complex.top -o md_60ns.tpr -maxwarn 3
  fi
  if [ -f "md_60ns.cpt" ]; then
    $GMX mdrun -ntmpi 1 -ntomp $NTOMP -deffnm md_60ns -cpi md_60ns.cpt -cpt 5 -nb gpu -pme gpu -bonded cpu -update cpu
  else
    $GMX mdrun -ntmpi 1 -ntomp $NTOMP -deffnm md_60ns -cpt 5 -nb gpu -pme gpu -bonded cpu -update cpu
  fi
fi

echo "[$(date)] Post-processing {jname}..."
echo -e "Dimer_Protein\\nSystem" | $GMX trjconv -s md_60ns.tpr -f md_60ns.xtc -n analysis.ndx -o md_pbc.xtc -pbc mol -center -ur compact
echo -e "Holo_Dry" | $GMX trjconv -s md_60ns.tpr -f md_pbc.xtc -n analysis.ndx -o md_60ns_clean.xtc
echo -e "Dimer_Backbone\\nDimer_Backbone" | $GMX rms -s md_60ns.tpr -f md_pbc.xtc -n analysis.ndx -o rmsd_dimer_backbone.xvg -tu ns
echo -e "ProtA_Backbone\\nProtA_Backbone" | $GMX rms -s md_60ns.tpr -f md_pbc.xtc -n analysis.ndx -o rmsd_protA_backbone.xvg -tu ns
echo -e "ProtB_Backbone\\nProtB_Backbone" | $GMX rms -s md_60ns.tpr -f md_pbc.xtc -n analysis.ndx -o rmsd_protB_backbone.xvg -tu ns
echo -e "PocketA_Core\\nPocketA_Core" | $GMX rms -s md_60ns.tpr -f md_pbc.xtc -n analysis.ndx -o rmsd_pocketA_core.xvg -tu ns
echo -e "PocketB_Core\\nPocketB_Core" | $GMX rms -s md_60ns.tpr -f md_pbc.xtc -n analysis.ndx -o rmsd_pocketB_core.xvg -tu ns
echo -e "ProtA_Backbone\\nLig_A" | $GMX rms -s md_60ns.tpr -f md_pbc.xtc -n analysis.ndx -o rmsd_ligA.xvg -tu ns
echo -e "ProtB_Backbone\\nLig_B" | $GMX rms -s md_60ns.tpr -f md_pbc.xtc -n analysis.ndx -o rmsd_ligB.xvg -tu ns
echo -e "Dimer_Backbone\\nHeme_AB" | $GMX rms -s md_60ns.tpr -f md_pbc.xtc -n analysis.ndx -o rmsd_heme_AB.xvg -tu ns
echo -e "Dimer_CA" | $GMX rmsf -s md_60ns.tpr -f md_pbc.xtc -n analysis.ndx -o rmsf_dimer_ca.xvg -res
echo -e "Dimer_Protein" | $GMX gyrate -s md_60ns.tpr -f md_pbc.xtc -n analysis.ndx -o gyrate_dimer.xvg
run_hbond md_60ns.tpr md_pbc.xtc analysis.ndx Holo_Receptor Lig_A hbond_ligA.xvg
run_hbond md_60ns.tpr md_pbc.xtc analysis.ndx Holo_Receptor Lig_B hbond_ligB.xvg
rm -f md_pbc.xtc md_60ns.xtc nvt.trr npt.trr em.trr
touch "{BASE}/status/{jname}.DONE"
echo "[$(date)] Completed {jname}"
"""
    write_exec(f"{JOBS}/{jname}.sh", script)


# Write md_60ns_dimer.mdp (30,000,000 steps = 60 ns: 10 ns relaxation + 50 ns equilibrated window across BOTH Protomer A & B)
with open(f"{MDP}/md_100ns.mdp", "r") as f:
    mdp60 = f.read().replace("nsteps                  = 50000000", "nsteps                  = 30000000")
with open(f"{MDP}/md_60ns_dimer.mdp", "w") as f:
    f.write(mdp60)

for idx, tag in [(13, "dimer_cat"), (14, "dimer_ebc"), (15, "dimer_cel")]:
    make_dimer_job(idx, tag)

print("[OK] Wrote Dimer Holoenzyme jobs 13..15 (60 ns x 2 protomers = 120 ns active-site sampling per ligand)")
