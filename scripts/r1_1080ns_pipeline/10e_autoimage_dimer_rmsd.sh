#!/usr/bin/env bash
set -e
ENV=/mnt/d/netpharm_MD/miniforge3/envs/md_env/bin
N389=/mnt/d/netpharm_MD/R1_revision/data/autodl_5090_results/node_389

for sk in cat ebc cel; do
  cd "$N389/dimer_${sk}"
  cat > autoimg_rmsd.in <<EOF
parm complex_dry.prmtop
trajin traj_10to60ns_51f.xtc
autoimage anchor :1-551
rms DimerBB :1-551,553-1103@CA,C,N first out cpptraj_dimer_bb.dat
rms HemeCore :552,1104@FE,NA,NB,NC,ND,CHA,CHB,CHC,CHD,C1A,C2A,C3A,C4A,C1B,C2B,C3B,C4B,C1C,C2C,C3C,C4C,C1D,C2D,C3D,C4D out cpptraj_heme_core.dat
rms fitA :1-551@CA,C,N first
rms LigA :1105&!@H= nofit first out cpptraj_ligA.dat
rms HemeA :552&!@H= nofit first out cpptraj_hemeA_heavy.dat
rms fitB :553-1103@CA,C,N first
rms LigB :1106&!@H= nofit first out cpptraj_ligB.dat
rms HemeB :1104&!@H= nofit first out cpptraj_hemeB_heavy.dat
run
quit
EOF
  $ENV/cpptraj -i autoimg_rmsd.in > autoimg.log 2>&1
  echo "=== autoimage exact RMSD: dimer_${sk} ==="
  python3 - <<'PY'
import numpy as np
for fn in ("cpptraj_dimer_bb.dat", "cpptraj_heme_core.dat", "cpptraj_hemeA_heavy.dat", "cpptraj_hemeB_heavy.dat", "cpptraj_ligA.dat", "cpptraj_ligB.dat"):
    v = np.loadtxt(fn, comments="#")[:, 1]
    print(f"  {fn:24s}: {v.mean():.3f} +- {v.std(ddof=1):.3f} A (max={v.max():.3f})")
PY
done
