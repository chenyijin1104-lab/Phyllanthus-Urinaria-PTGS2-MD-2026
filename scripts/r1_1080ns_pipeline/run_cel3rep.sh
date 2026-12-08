#!/usr/bin/env bash
set -e
export AMBERHOME=/mnt/d/netpharm_MD/miniforge3/envs/md_env
export PATH="$AMBERHOME/bin:$PATH"
ENV="$AMBERHOME/bin"
SYS3=/mnt/d/netpharm_MD/system3_celecoxib_5KIR
REPS=/mnt/d/netpharm_MD/celecoxib_reps
WORK=/tmp/cel3rep_r1
OUT=/mnt/d/netpharm_MD/R1_revision/data/celecoxib_3rep_validation
rm -rf "$WORK"
mkdir -p "$WORK/rep2" "$WORK/rep3" "$WORK/pooled"

for r in 2 3; do
  cd "$WORK/rep$r"
  cat > extract_pca.in <<EOF
parm $SYS3/complex_dry_nobox.prmtop
trajin $REPS/md_rep${r}_clean.xtc 1001 5001 40
trajout traj_101.nc netcdf
run
clear trajin
trajin $REPS/md_rep${r}_clean.xtc 1001 5001 1
rms first :1-551@CA
average crdset avg_ca
createcrd crd_eq
run
crdaction crd_eq rms ref avg_ca :1-551@CA
crdaction crd_eq matrix correl :1-551@CA out dccm_ca.dat
crdaction crd_eq matrix covar :1-551@CA name covmat out covmat_ca.dat
runanalysis diagmatrix covmat out evecs_ca.dat vecs 20 name myEvecs
crdaction crd_eq projection P1 modes myEvecs out pca_proj_10_50ns.dat beg 1 end 5 :1-551@CA
quit
EOF
  $ENV/cpptraj -i extract_pca.in > cpptraj.log 2>&1
  cp $SYS3/mmpbsa_gb.in .
  $ENV/MMPBSA.py -O -i mmpbsa_gb.in -o FINAL_RESULTS_MMPBSA.dat -eo FINAL_RESULTS_MMPBSA.csv \
    -cp $SYS3/complex_dry_nobox.prmtop -rp $SYS3/receptor_dry_nobox.prmtop -lp $SYS3/ligand_dry_nobox.prmtop \
    -y traj_101.nc > mmpbsa.log 2>&1
  cp FINAL_RESULTS_MMPBSA.dat FINAL_RESULTS_MMPBSA.csv dccm_ca.dat evecs_ca.dat pca_proj_10_50ns.dat "$OUT/rep$r/"
  echo "DONE REP $r"
done

cd "$WORK/pooled"
cat > pooled_pca.in <<EOF
parm $SYS3/complex_dry_nobox.prmtop
trajin $REPS/md_rep1_clean.xtc 1001 5001 1
trajin $REPS/md_rep2_clean.xtc 1001 5001 1
trajin $REPS/md_rep3_clean.xtc 1001 5001 1
rms first :1-551@CA
average crdset avg_ca
createcrd crd_eq
run
crdaction crd_eq rms ref avg_ca :1-551@CA
crdaction crd_eq matrix correl :1-551@CA out dccm_ca_pooled.dat
crdaction crd_eq matrix covar :1-551@CA name covmat out covmat_ca_pooled.dat
runanalysis diagmatrix covmat out evecs_ca_pooled.dat vecs 20 name myEvecs
crdaction crd_eq projection P1 modes myEvecs out pca_proj_pooled.dat beg 1 end 5 :1-551@CA
quit
EOF
$ENV/cpptraj -i pooled_pca.in > pooled_cpptraj.log 2>&1
cp dccm_ca_pooled.dat evecs_ca_pooled.dat pca_proj_pooled.dat "$OUT/pooled/"
echo "ALL CELECOXIB 3-REP VALIDATION COMPLETE"
