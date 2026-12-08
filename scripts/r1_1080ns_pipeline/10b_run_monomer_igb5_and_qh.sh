#!/usr/bin/env bash
set -e
export AMBERHOME=/mnt/d/netpharm_MD/miniforge3/envs/md_env
export PATH="$AMBERHOME/bin:$PATH"
ENV="$AMBERHOME/bin"
BASE=/mnt/d/netpharm_MD
RES="$BASE/R1_revision/data/autodl_5090_results"
OUT="$BASE/R1_revision/data/monomer_100ns_igb5_and_entropy"
WORK=/tmp/r1_mono_igb5_nma
rm -rf "$WORK" "$OUT"
mkdir -p "$WORK/prm" "$OUT"

# 1. Build clean nobox + mbondi2 topologies via ParmEd for cat, ebc, cel + 12-residue pocket-shell topologies for exact NMA
$ENV/python - <<'PY'
import parmed as pmd

sys_map = {
    "cat": "/mnt/d/netpharm_MD/system1_catechin_5KIR",
    "ebc": "/mnt/d/netpharm_MD/system2_ebc_5KIR",
    "cel": "/mnt/d/netpharm_MD/system3_celecoxib_5KIR",
}
pocket_res = "160,317,320,321,352,481,485,486,490,491,494,495,498"

for k, sdir in sys_map.items():
    for part in ("complex", "receptor", "ligand"):
        p = pmd.load_file(f"{sdir}/{part}_dry.prmtop")
        p.box = None
        pmd.tools.changeRadii(p, "mbondi2").execute()
        p.save(f"/tmp/r1_mono_igb5_nma/prm/{k}_{part}_mb2.prmtop", overwrite=True)

    # Also build 13-residue active-site pocket complex/receptor/ligand prmtops for exact drms=0.005 NMA
    com = pmd.load_file(f"{sdir}/complex_dry.prmtop")
    com.box = None
    n_res = len(com.residues)
    lig_res = n_res  # 552
    keep_com = f":{pocket_res},{lig_res}"
    keep_rec = f":{pocket_res}"
    c_sub = com[keep_com]
    pmd.tools.changeRadii(c_sub, "mbondi2").execute()
    c_sub.save(f"/tmp/r1_mono_igb5_nma/prm/{k}_pock_com.prmtop", overwrite=True)
    r_sub = com[keep_rec]
    pmd.tools.changeRadii(r_sub, "mbondi2").execute()
    r_sub.save(f"/tmp/r1_mono_igb5_nma/prm/{k}_pock_rec.prmtop", overwrite=True)
    l_sub = com[f":{lig_res}"]
    pmd.tools.changeRadii(l_sub, "mbondi2").execute()
    l_sub.save(f"/tmp/r1_mono_igb5_nma/prm/{k}_pock_lig.prmtop", overwrite=True)
print("Saved all mbondi2 & pocket topologies successfully.")
PY

# 2. Run igb=5 (50-100ns = 101 frames) + cpptraj DCCM/PCA/QH across all 9 monomer replicates in parallel
run_one() {
  local tag=$1 sys=$2 xtc=$3 sf=$4 ef=$5
  local W="$WORK/$tag"
  mkdir -p "$W" "$OUT/$tag"
  cd "$W"
  cat > gb5.in <<EOF
&general
  startframe=$sf, endframe=$ef, interval=1,
  verbose=1, keep_files=0,
/
&gb
  igb=5, saltcon=0.150,
/
EOF
  $ENV/MMPBSA.py -O -i gb5.in -o FINAL_IGB5.dat -eo FRAMES_IGB5.csv \
    -cp "$WORK/prm/${sys}_complex_mb2.prmtop" \
    -rp "$WORK/prm/${sys}_receptor_mb2.prmtop" \
    -lp "$WORK/prm/${sys}_ligand_mb2.prmtop" \
    -y "$xtc" > gb5.log 2>&1

  cat > cpp.in <<EOF
parm $WORK/prm/${sys}_complex_mb2.prmtop
trajin $xtc $sf $ef 1
rms first :1-551@CA
average crdset avg_ca :1-551@CA
createcrd crd1
run
crdaction crd1 rms ref avg_ca :1-551@CA
crdaction crd1 matrix covar :1-551@CA name covmat
crdaction crd1 matrix correl :1-551@CA out dccm_ca.dat
runanalysis diagmatrix covmat out evecs_ca.dat vecs 20 name myEvecs
runanalysis diagmatrix covmat thermo out thermo_qh.dat temp 300.0
crdaction crd1 projection P1 modes myEvecs beg 1 end 2 :1-551@CA out pca_proj.dat
quit
EOF
  $ENV/cpptraj -i cpp.in > cpp.log 2>&1
  cp FINAL_IGB5.dat FRAMES_IGB5.csv dccm_ca.dat evecs_ca.dat thermo_qh.dat pca_proj.dat "$OUT/$tag/"
  echo "DONE $tag"
}

run_one "cat_rep1_50to100" "cat" "$RES/node_389/thermo_results/mono_cat_rep1_ext_50to100ns/traj_101f.xtc" 1 101 &
run_one "cat_rep2_50to100" "cat" "$RES/node_588/mono_cat_rep2/traj_stride500ps.xtc" 101 201 &
run_one "cat_rep3_50to100" "cat" "$RES/node_588/mono_cat_rep3/traj_stride500ps.xtc" 101 201 &
run_one "ebc_rep1_50to100" "ebc" "$RES/node_389/thermo_results/mono_ebc_rep1_ext_50to100ns/traj_101f.xtc" 1 101 &
run_one "ebc_rep2_50to100" "ebc" "$RES/node_556/mono_ebc_rep2/traj_0to100ns_201f.xtc" 101 201 &
run_one "ebc_rep3_50to100" "ebc" "$RES/node_556/mono_ebc_rep3/traj_0to100ns_201f.xtc" 101 201 &
run_one "cel_rep1_50to100" "cel" "$RES/node_389/thermo_results/mono_cel_rep1_ext_50to100ns/traj_101f.xtc" 1 101 &
run_one "cel_rep2_50to100" "cel" "$RES/node_588/mono_cel_rep2_ext/traj_stride500ps.xtc" 1 101 &
run_one "cel_rep3_50to100" "cel" "$RES/node_588/mono_cel_rep3_ext/traj_stride500ps.xtc" 1 101 &
wait

# 3. Exact Active-Site Buffered Pocket Normal-Mode Analysis (25 snapshots, drms=0.005) on Rep 1-3 for Cat, EBC, Cel
run_nma() {
  local tag=$1 sys=$2 xtc=$3 sf=$4 ef=$5
  local W="$WORK/nma_$tag"
  mkdir -p "$W"
  cd "$W"
  cat > strip_pock.in <<EOF
parm $WORK/prm/${sys}_complex_mb2.prmtop
trajin $xtc $sf $ef 4
strip !(:160,317,320,321,352,481,485,486,490,491,494,495,498,552)
trajout pock_26f.nc netcdf
run
quit
EOF
  $ENV/cpptraj -i strip_pock.in > strip.log 2>&1
  cat > nma.in <<EOF
&general
  startframe=1, endframe=26, interval=1,
  verbose=1, keep_files=0,
/
&nmode
  nmstartframe=1, nmendframe=26, nminterval=1,
  maxcyc=10000, drms=0.005, nmode_igb=1, nmode_istrng=0.15,
/
EOF
  $ENV/MMPBSA.py -O -i nma.in -o FINAL_POCKET_NMODE.dat -eo FRAMES_POCKET_NMODE.csv \
    -cp "$WORK/prm/${sys}_pock_com.prmtop" \
    -rp "$WORK/prm/${sys}_pock_rec.prmtop" \
    -lp "$WORK/prm/${sys}_pock_lig.prmtop" \
    -y pock_26f.nc > nma.log 2>&1
  cp FINAL_POCKET_NMODE.dat FRAMES_POCKET_NMODE.csv "$OUT/$tag/"
  echo "DONE NMA $tag"
}

run_nma "cat_rep1_50to100" "cat" "$RES/node_389/thermo_results/mono_cat_rep1_ext_50to100ns/traj_101f.xtc" 1 101 &
run_nma "cat_rep2_50to100" "cat" "$RES/node_588/mono_cat_rep2/traj_stride500ps.xtc" 101 201 &
run_nma "cat_rep3_50to100" "cat" "$RES/node_588/mono_cat_rep3/traj_stride500ps.xtc" 101 201 &
run_nma "ebc_rep1_50to100" "ebc" "$RES/node_389/thermo_results/mono_ebc_rep1_ext_50to100ns/traj_101f.xtc" 1 101 &
run_nma "ebc_rep2_50to100" "ebc" "$RES/node_556/mono_ebc_rep2/traj_0to100ns_201f.xtc" 101 201 &
run_nma "ebc_rep3_50to100" "ebc" "$RES/node_556/mono_ebc_rep3/traj_0to100ns_201f.xtc" 101 201 &
run_nma "cel_rep1_50to100" "cel" "$RES/node_389/thermo_results/mono_cel_rep1_ext_50to100ns/traj_101f.xtc" 1 101 &
run_nma "cel_rep2_50to100" "cel" "$RES/node_588/mono_cel_rep2_ext/traj_stride500ps.xtc" 1 101 &
run_nma "cel_rep3_50to100" "cel" "$RES/node_588/mono_cel_rep3_ext/traj_stride500ps.xtc" 1 101 &
wait
echo "ALL 9 MONOMER IGB5 + QH + POCKET NMODE COMPLETE!"
