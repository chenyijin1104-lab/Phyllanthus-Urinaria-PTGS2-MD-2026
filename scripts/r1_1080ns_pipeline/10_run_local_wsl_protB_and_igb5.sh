#!/usr/bin/env bash
set -e
export AMBERHOME=/mnt/d/netpharm_MD/miniforge3/envs/md_env
export PATH="$AMBERHOME/bin:$PATH"
ENV="$AMBERHOME/bin"
N389=/mnt/d/netpharm_MD/R1_revision/data/autodl_5090_results/node_389
WORK=/tmp/r1_protB_exact
rm -rf "$WORK"
mkdir -p "$WORK"

# 1. Exact Protomer B MM-GBSA (igb=2 & igb=5) with explicit receptor_mask=':1-1105', ligand_mask=':1106'
for nm in cat ebc cel; do
  (
    W="$WORK/dimer_${nm}_protB"
    mkdir -p "$W"
    cd "$W"
    cat > gb2_fast.in <<EOF
&general
  startframe=1, endframe=51, interval=1,
  receptor_mask=':1-1105', ligand_mask=':1106',
  verbose=2, keep_files=0,
/
&gb
  igb=2, saltcon=0.150,
/
EOF
    cat > gb5_fast.in <<EOF
&general
  startframe=1, endframe=51, interval=1,
  receptor_mask=':1-1105', ligand_mask=':1106',
  verbose=2, keep_files=0,
/
&gb
  igb=5, saltcon=0.150,
/
EOF
    $ENV/MMPBSA.py -O -i gb2_fast.in -o FINAL_IGB2_PROTB.dat -eo FRAMES_IGB2_PROTB.csv \
      -cp "$N389/dimer_${nm}/complex_dry.prmtop" \
      -rp "$N389/dimer_${nm}/rec_for_ligB.prmtop" \
      -lp "$N389/dimer_${nm}/ligB_dry.prmtop" \
      -y "$N389/dimer_${nm}/traj_10to60ns_51f.xtc" > gb2.log 2>&1
    $ENV/MMPBSA.py -O -i gb5_fast.in -o FINAL_IGB5_PROTB.dat -eo FRAMES_IGB5_PROTB.csv \
      -cp "$N389/dimer_${nm}/complex_dry.prmtop" \
      -rp "$N389/dimer_${nm}/rec_for_ligB.prmtop" \
      -lp "$N389/dimer_${nm}/ligB_dry.prmtop" \
      -y "$N389/dimer_${nm}/traj_10to60ns_51f.xtc" > gb5.log 2>&1
    cp FINAL_IGB2_PROTB.dat FRAMES_IGB2_PROTB.csv FINAL_IGB5_PROTB.dat FRAMES_IGB5_PROTB.csv \
      "$N389/thermo_results/dimer_${nm}_protB/"
    echo "FINISHED PROTB FAST FOR dimer_${nm}"
  ) &
done
wait
echo "ALL 3 DIMER PROTOMER B FAST IGB2+IGB5 COMPLETE!"
