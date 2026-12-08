#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part B: Create isolated per-job working directories and generate GPU job scripts 04..12
(4x 100ns Fresh Monomers + 5x 50->100ns Monomer Continuations, zero shared-directory collisions).
"""
import os
import stat
import shutil

BASE = "/root/autodl-tmp/r1_suite"
MDP = f"{BASE}/mdp"
JOBS = f"{BASE}/jobs"
UPLOADS = f"{BASE}/uploads"
GMX = "/usr/local/bin/gmx"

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


def write_exec(path, content):
    with open(path, "w", encoding="utf-8") as f:
        f.write(content.replace("\r\n", "\n"))
    os.chmod(path, os.stat(path).st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)


def copy_template_dir(src_dir, dst_dir):
    os.makedirs(dst_dir, exist_ok=True)
    for fn in os.listdir(src_dir):
        sp = os.path.join(src_dir, fn)
        dp = os.path.join(dst_dir, fn)
        if os.path.isfile(sp) and not os.path.exists(dp):
            shutil.copy2(sp, dp)


def make_fresh_mono_100ns(idx, sys_src, job_sub, nvt_mdp_name):
    wdir = f"{BASE}/{job_sub}"
    copy_template_dir(f"{BASE}/{sys_src}", wdir)
    jname = f"job_{idx:02d}_{job_sub}_100ns"
    script = f"""#!/bin/bash
set -euo pipefail
export PATH="/usr/local/cuda-12.8/bin:/root/autodl-tmp/gmx2024/bin:/root/miniconda3/bin:$PATH"
export LD_LIBRARY_PATH="/usr/local/cuda-12.8/lib64:/root/autodl-tmp/gmx2024/lib:/root/autodl-tmp/gmx2024/lib64:${{LD_LIBRARY_PATH:-}}"
export CUDA_VISIBLE_DEVICES=$1
GMX="{GMX}"
NTOMP=20
cd "{wdir}"
{HBOND_FUNC}

echo "[$(date)] Starting {jname} on GPU $CUDA_VISIBLE_DEVICES"
if [ ! -f "nvt.gro" ]; then
  $GMX grompp -f "{nvt_mdp_name}" -c em.gro -r em.gro -p complex.top -o nvt.tpr -maxwarn 3
  $GMX mdrun -ntmpi 1 -ntomp $NTOMP -deffnm nvt -nb gpu -pme gpu -bonded gpu -update cpu
fi

if [ ! -f "npt.gro" ]; then
  $GMX grompp -f "{MDP}/npt_dimer.mdp" -c nvt.gro -r nvt.gro -t nvt.cpt -p complex.top -o npt.tpr -maxwarn 3
  $GMX mdrun -ntmpi 1 -ntomp $NTOMP -deffnm npt -nb gpu -pme gpu -bonded gpu -update cpu
fi

if [ ! -f "md_100ns.gro" ]; then
  if [ ! -f "md_100ns.tpr" ]; then
    $GMX grompp -f "{MDP}/md_100ns.mdp" -c npt.gro -t npt.cpt -p complex.top -o md_100ns.tpr -maxwarn 3
  fi
  if [ -f "md_100ns.cpt" ]; then
    $GMX mdrun -ntmpi 1 -ntomp $NTOMP -deffnm md_100ns -cpi md_100ns.cpt -cpt 5 -nb gpu -pme gpu -bonded gpu -update gpu || \
    $GMX mdrun -ntmpi 1 -ntomp $NTOMP -deffnm md_100ns -cpi md_100ns.cpt -cpt 5 -nb gpu -pme gpu -bonded gpu
  else
    $GMX mdrun -ntmpi 1 -ntomp $NTOMP -deffnm md_100ns -cpt 5 -nb gpu -pme gpu -bonded gpu -update gpu || \
    $GMX mdrun -ntmpi 1 -ntomp $NTOMP -deffnm md_100ns -cpt 5 -nb gpu -pme gpu -bonded gpu
  fi
fi

echo -e "Protein\\nSystem" | $GMX trjconv -s md_100ns.tpr -f md_100ns.xtc -n analysis.ndx -o md_pbc.xtc -pbc mol -center -ur compact
echo -e "Solute_Dry" | $GMX trjconv -s md_100ns.tpr -f md_pbc.xtc -n analysis.ndx -o md_100ns_clean.xtc
echo -e "Backbone\\nBackbone" | $GMX rms -s md_100ns.tpr -f md_pbc.xtc -n analysis.ndx -o rmsd_backbone.xvg -tu ns
echo -e "Pocket_Core\\nPocket_Core" | $GMX rms -s md_100ns.tpr -f md_pbc.xtc -n analysis.ndx -o rmsd_pocket_core.xvg -tu ns
echo -e "Backbone\\nLigand" | $GMX rms -s md_100ns.tpr -f md_pbc.xtc -n analysis.ndx -o rmsd_ligand.xvg -tu ns
echo -e "C-alpha" | $GMX rmsf -s md_100ns.tpr -f md_pbc.xtc -n analysis.ndx -o rmsf_ca.xvg -res
echo -e "Protein" | $GMX gyrate -s md_100ns.tpr -f md_pbc.xtc -n analysis.ndx -o gyrate.xvg
run_hbond md_100ns.tpr md_pbc.xtc analysis.ndx Protein Ligand hbond.xvg
rm -f md_pbc.xtc md_100ns.xtc nvt.trr npt.trr
touch "{BASE}/status/{jname}.DONE"
echo "[$(date)] Completed {jname}"
"""
    write_exec(f"{JOBS}/{jname}.sh", script)


def make_ext50_mono_job(idx, sys_src, job_sub, grompp_coord_args):
    wdir = f"{BASE}/{job_sub}"
    copy_template_dir(f"{BASE}/{sys_src}", wdir)
    jname = f"job_{idx:02d}_{job_sub}_50to100ns"
    script = f"""#!/bin/bash
set -euo pipefail
export PATH="/usr/local/cuda-12.8/bin:/root/autodl-tmp/gmx2024/bin:/root/miniconda3/bin:$PATH"
export LD_LIBRARY_PATH="/usr/local/cuda-12.8/lib64:/root/autodl-tmp/gmx2024/lib:/root/autodl-tmp/gmx2024/lib64:${{LD_LIBRARY_PATH:-}}"
export CUDA_VISIBLE_DEVICES=$1
GMX="{GMX}"
NTOMP=20
cd "{wdir}"
{HBOND_FUNC}

echo "[$(date)] Starting {jname} on GPU $CUDA_VISIBLE_DEVICES"
if [ ! -f "md_ext.gro" ]; then
  if [ ! -f "md_ext.tpr" ]; then
    $GMX grompp -f "{MDP}/md_ext50_to_100ns.mdp" {grompp_coord_args} -p complex.top -o md_ext.tpr -maxwarn 3
  fi
  if [ -f "md_ext.cpt" ]; then
    $GMX mdrun -ntmpi 1 -ntomp $NTOMP -deffnm md_ext -cpi md_ext.cpt -cpt 5 -nb gpu -pme gpu -bonded gpu -update gpu || \
    $GMX mdrun -ntmpi 1 -ntomp $NTOMP -deffnm md_ext -cpi md_ext.cpt -cpt 5 -nb gpu -pme gpu -bonded gpu
  else
    $GMX mdrun -ntmpi 1 -ntomp $NTOMP -deffnm md_ext -cpt 5 -nb gpu -pme gpu -bonded gpu -update gpu || \
    $GMX mdrun -ntmpi 1 -ntomp $NTOMP -deffnm md_ext -cpt 5 -nb gpu -pme gpu -bonded gpu
  fi
fi

echo -e "Protein\\nSystem" | $GMX trjconv -s md_ext.tpr -f md_ext.xtc -n analysis.ndx -o md_pbc.xtc -pbc mol -center -ur compact
echo -e "Solute_Dry" | $GMX trjconv -s md_ext.tpr -f md_pbc.xtc -n analysis.ndx -o md_50to100ns_clean.xtc
echo -e "Backbone\\nBackbone" | $GMX rms -s md_ext.tpr -f md_pbc.xtc -n analysis.ndx -o rmsd_backbone_50to100ns.xvg -tu ns
echo -e "Pocket_Core\\nPocket_Core" | $GMX rms -s md_ext.tpr -f md_pbc.xtc -n analysis.ndx -o rmsd_pocket_core_50to100ns.xvg -tu ns
echo -e "Backbone\\nLigand" | $GMX rms -s md_ext.tpr -f md_pbc.xtc -n analysis.ndx -o rmsd_ligand_50to100ns.xvg -tu ns
echo -e "C-alpha" | $GMX rmsf -s md_ext.tpr -f md_pbc.xtc -n analysis.ndx -o rmsf_ca_50to100ns.xvg -res
echo -e "Protein" | $GMX gyrate -s md_ext.tpr -f md_pbc.xtc -n analysis.ndx -o gyrate_50to100ns.xvg
run_hbond md_ext.tpr md_pbc.xtc analysis.ndx Protein Ligand hbond_50to100ns.xvg
rm -f md_pbc.xtc md_ext.xtc
touch "{BASE}/status/{jname}.DONE"
echo "[$(date)] Completed {jname}"
"""
    write_exec(f"{JOBS}/{jname}.sh", script)


make_fresh_mono_100ns(4, "mono_cat", "mono_cat_rep2", "nvt_rep2.mdp")
make_fresh_mono_100ns(5, "mono_cat", "mono_cat_rep3", "nvt_rep3.mdp")
make_fresh_mono_100ns(6, "mono_ebc", "mono_ebc_rep2", "nvt_rep2.mdp")
make_fresh_mono_100ns(7, "mono_ebc", "mono_ebc_rep3", "nvt_rep3.mdp")

make_ext50_mono_job(8, "mono_cat", "mono_cat_rep1_ext", f"-c em.gro -t {UPLOADS}/cat_rep1_50ns.cpt")
make_ext50_mono_job(9, "mono_ebc", "mono_ebc_rep1_ext", f"-c {UPLOADS}/ebc_rep1_50ns.gro")
make_ext50_mono_job(10, "mono_cel", "mono_cel_rep1_ext", f"-c {UPLOADS}/cel_rep1_50ns.gro")
make_ext50_mono_job(11, "mono_cel", "mono_cel_rep2_ext", f"-c {UPLOADS}/cel_rep2_50ns.gro")
make_ext50_mono_job(12, "mono_cel", "mono_cel_rep3_ext", f"-c {UPLOADS}/cel_rep3_50ns.gro")

print("[OK] Wrote Monomer 100ns & Extension jobs 04..12")
