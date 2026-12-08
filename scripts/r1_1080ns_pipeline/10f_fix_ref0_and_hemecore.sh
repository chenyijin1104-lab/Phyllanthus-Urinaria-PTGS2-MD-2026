#!/usr/bin/env bash
set -e
ENV=/mnt/d/netpharm_MD/miniforge3/envs/md_env/bin
BASE=/mnt/d/netpharm_MD
RES="$BASE/R1_revision/data/autodl_5090_results"

# Build dry t=0 reference PDBs from autodl_*_reps/em.gro
for pair in "cat:system1_catechin_5KIR:autodl_catechin_reps" "ebc:system2_ebc_5KIR:autodl_ebc_reps" "cel:system3_celecoxib_5KIR:autodl_celecoxib_reps"; do
  k=$(echo $pair | cut -d: -f1)
  sd=$(echo $pair | cut -d: -f2)
  ed=$(echo $pair | cut -d: -f3)
  cat > /tmp/mk_ref_${k}.in <<EOF
parm $BASE/$sd/complex_solv.prmtop
trajin $BASE/$ed/em.gro
strip :WAT,HOH,SOL,NA,CL,Na+,Cl-
trajout /tmp/ref0_${k}_dry.pdb pdb
run
quit
EOF
  $ENV/cpptraj -i /tmp/mk_ref_${k}.in >/dev/null
done

ref_rmsd() {
  local k=$1 sd=$2 ext_xtc=$3 out_dir=$4
  cat > /tmp/ref_ext.in <<EOF
parm $BASE/$sd/complex_dry.prmtop
reference /tmp/ref0_${k}_dry.pdb [ref0]
trajin $RES/$ext_xtc
rms BB :1-551@CA,C,N ref [ref0] out $RES/$out_dir/rmsd_bb_ref0_50to100.dat
rms Lig :552&!@H= nofit ref [ref0] out $RES/$out_dir/rmsd_lig_ref0_50to100.dat
run
quit
EOF
  $ENV/cpptraj -i /tmp/ref_ext.in >/dev/null
}

ref_rmsd "cat" "system1_catechin_5KIR" "node_389/thermo_results/mono_cat_rep1_ext_50to100ns/traj_101f.xtc" "node_389/mono_cat_rep1_ext"
ref_rmsd "ebc" "system2_ebc_5KIR" "node_389/thermo_results/mono_ebc_rep1_ext_50to100ns/traj_101f.xtc" "node_389/mono_ebc_rep1_ext"
ref_rmsd "cel" "system3_celecoxib_5KIR" "node_389/thermo_results/mono_cel_rep1_ext_50to100ns/traj_101f.xtc" "node_389/mono_cel_rep1_ext"
ref_rmsd "cel" "system3_celecoxib_5KIR" "node_588/mono_cel_rep2_ext/traj_stride500ps.xtc" "node_588/mono_cel_rep2_ext"
ref_rmsd "cel" "system3_celecoxib_5KIR" "node_588/mono_cel_rep3_ext/traj_stride500ps.xtc" "node_588/mono_cel_rep3_ext"

for sk in cat ebc cel; do
  cd "$RES/node_389/dimer_${sk}"
  cat > heme_pock.in <<EOF
parm complex_dry.prmtop
trajin traj_10to60ns_51f.xtc
autoimage anchor :1-552
rms DimerBB :1-551,553-1103@CA,C,N first out cpptraj_dimer_bb.dat
rms fitA :1-551@CA,C,N first
rms HemeCoreA :552@FE,NA,NB,NC,ND,CHA,CHB,CHC,CHD,C1A,C2A,C3A,C4A,C1B,C2B,C3B,C4B,C1C,C2C,C3C,C4C,C1D,C2D,C3D,C4D nofit first out cpptraj_hemecoreA.dat
rms fitB :553-1103@CA,C,N first
rms HemeCoreB :1104@FE,NA,NB,NC,ND,CHA,CHB,CHC,CHD,C1A,C2A,C3A,C4A,C1B,C2B,C3B,C4B,C1C,C2C,C3C,C4C,C1D,C2D,C3D,C4D nofit first out cpptraj_hemecoreB.dat
run
quit
EOF
  $ENV/cpptraj -i heme_pock.in >/dev/null
  python3 - <<'PY'
import numpy as np
a = np.loadtxt("cpptraj_hemecoreA.dat", comments="#")
b = np.loadtxt("cpptraj_hemecoreB.dat", comments="#")
m = np.column_stack([a[:, 0], 0.5 * (a[:, 1] + b[:, 1])])
np.savetxt("cpptraj_heme_core.dat", m, fmt="%.4f")
print("Mean HemeCore A/B:", round(float(m[:, 1].mean()), 3), "+-", round(float(m[:, 1].std(ddof=1)), 3), "max=", round(float(m[:, 1].max()), 3))
PY
done
echo "EXACT REF0 & HEME_CORE COMPLETE!"
