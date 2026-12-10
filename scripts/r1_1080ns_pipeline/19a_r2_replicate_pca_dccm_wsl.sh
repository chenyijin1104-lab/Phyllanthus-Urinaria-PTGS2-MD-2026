#!/usr/bin/env bash
set -euo pipefail
export AMBERHOME=/mnt/d/netpharm_MD/miniforge3/envs/md_env
export PATH="$AMBERHOME/bin:$PATH"

B=/mnt/d/netpharm_MD
R=$B/R1_revision/data/autodl_5090_results
OUT=$B/R1_revision/data/r2_replicate_pca_dccm
mkdir -p "$OUT"
WORK=/tmp/r2_pca_dccm_work
rm -rf "$WORK"
mkdir -p "$WORK"

# 1. Verify frame counts of every input segment first
echo "=== CHECKING INPUT FRAME COUNTS ==="
for pair in \
  "cat_r1_0_50:$B/system1_catechin_5KIR/complex_dry.prmtop:$B/system1_catechin_5KIR/md_complex_clean.xtc" \
  "cat_r1_50_100:$B/system1_catechin_5KIR/complex_dry.prmtop:$R/node_389/thermo_results/mono_cat_rep1_ext_50to100ns/traj_101f.xtc" \
  "cat_r2_0_100:$B/system1_catechin_5KIR/complex_dry.prmtop:$R/node_588/mono_cat_rep2/traj_stride500ps.xtc" \
  "cat_r3_0_100:$B/system1_catechin_5KIR/complex_dry.prmtop:$R/node_588/mono_cat_rep3/traj_stride500ps.xtc" \
  "ebc_r1_0_50:$B/system2_ebc_5KIR/complex_dry.prmtop:$B/system2_ebc_5KIR/md_complex_clean.xtc" \
  "ebc_r1_50_100:$B/system2_ebc_5KIR/complex_dry.prmtop:$R/node_389/thermo_results/mono_ebc_rep1_ext_50to100ns/traj_101f.xtc" \
  "ebc_r2_0_100:$B/system2_ebc_5KIR/complex_dry.prmtop:$R/node_556/mono_ebc_rep2/traj_0to100ns_201f.xtc" \
  "ebc_r3_0_100:$B/system2_ebc_5KIR/complex_dry.prmtop:$R/node_556/mono_ebc_rep3/traj_0to100ns_201f.xtc" \
  "cel_r1_0_50:$B/system3_celecoxib_5KIR/complex_dry.prmtop:$B/celecoxib_reps/md_rep1_clean.xtc" \
  "cel_r1_50_100:$B/system3_celecoxib_5KIR/complex_dry.prmtop:$R/node_389/thermo_results/mono_cel_rep1_ext_50to100ns/traj_101f.xtc" \
  "cel_r2_0_50:$B/system3_celecoxib_5KIR/complex_dry.prmtop:$B/celecoxib_reps/md_rep2_clean.xtc" \
  "cel_r2_50_100:$B/system3_celecoxib_5KIR/complex_dry.prmtop:$R/node_588/mono_cel_rep2_ext/traj_stride500ps.xtc" \
  "cel_r3_0_50:$B/system3_celecoxib_5KIR/complex_dry.prmtop:$B/celecoxib_reps/md_rep3_clean.xtc" \
  "cel_r3_50_100:$B/system3_celecoxib_5KIR/complex_dry.prmtop:$R/node_588/mono_cel_rep3_ext/traj_stride500ps.xtc"
do
  IFS=":" read -r lbl prm trj <<< "$pair"
  nf=$(cpptraj -p "$prm" -y "$trj" -tl 2>/dev/null | awk '/Frames:/{print $2}')
  echo "  $lbl -> frames=$nf"
done

# 2. Extract unified 551-CA dry prmtop and 9 uniform 10-100 ns (181 frames @ 500 ps) trajectories
cpptraj -p "$B/system1_catechin_5KIR/complex_dry.prmtop" <<EOF > "$WORK/extract.log" 2>&1
parmstrip !(:1-551@CA)
parmwrite out $WORK/ca551.prmtop
go
EOF

extract_concat() {
  local prm="$1" t1="$2" t2="$3" outnc="$4"
  cpptraj -p "$prm" <<EOF >> "$WORK/extract.log" 2>&1
trajin $t1 1001 5001 50
trajin $t2 2 101 1
strip !(:1-551@CA)
trajout $outnc netcdf
go
EOF
}

extract_single() {
  local prm="$1" t1="$2" outnc="$3"
  cpptraj -p "$prm" <<EOF >> "$WORK/extract.log" 2>&1
trajin $t1 21 201 1
strip !(:1-551@CA)
trajout $outnc netcdf
go
EOF
}

extract_concat "$B/system1_catechin_5KIR/complex_dry.prmtop" "$B/system1_catechin_5KIR/md_complex_clean.xtc" "$R/node_389/thermo_results/mono_cat_rep1_ext_50to100ns/traj_101f.xtc" "$WORK/cat_rep1.nc"
extract_single "$B/system1_catechin_5KIR/complex_dry.prmtop" "$R/node_588/mono_cat_rep2/traj_stride500ps.xtc" "$WORK/cat_rep2.nc"
extract_single "$B/system1_catechin_5KIR/complex_dry.prmtop" "$R/node_588/mono_cat_rep3/traj_stride500ps.xtc" "$WORK/cat_rep3.nc"

extract_concat "$B/system2_ebc_5KIR/complex_dry.prmtop" "$B/system2_ebc_5KIR/md_complex_clean.xtc" "$R/node_389/thermo_results/mono_ebc_rep1_ext_50to100ns/traj_101f.xtc" "$WORK/ebc_rep1.nc"
extract_single "$B/system2_ebc_5KIR/complex_dry.prmtop" "$R/node_556/mono_ebc_rep2/traj_0to100ns_201f.xtc" "$WORK/ebc_rep2.nc"
extract_single "$B/system2_ebc_5KIR/complex_dry.prmtop" "$R/node_556/mono_ebc_rep3/traj_0to100ns_201f.xtc" "$WORK/ebc_rep3.nc"

extract_concat "$B/system3_celecoxib_5KIR/complex_dry.prmtop" "$B/celecoxib_reps/md_rep1_clean.xtc" "$R/node_389/thermo_results/mono_cel_rep1_ext_50to100ns/traj_101f.xtc" "$WORK/cel_rep1.nc"
extract_concat "$B/system3_celecoxib_5KIR/complex_dry.prmtop" "$B/celecoxib_reps/md_rep2_clean.xtc" "$R/node_588/mono_cel_rep2_ext/traj_stride500ps.xtc" "$WORK/cel_rep2.nc"
extract_concat "$B/system3_celecoxib_5KIR/complex_dry.prmtop" "$B/celecoxib_reps/md_rep3_clean.xtc" "$R/node_588/mono_cel_rep3_ext/traj_stride500ps.xtc" "$WORK/cel_rep3.nc"

echo "=== VERIFYING EXTRACTED 551-CA TRAJECTORIES (EXPECT 181 FRAMES EACH) ==="
for s in cat ebc cel; do
  for r in 1 2 3; do
    nf=$(cpptraj -p "$WORK/ca551.prmtop" -y "$WORK/${s}_rep${r}.nc" -tl 2>/dev/null | awk '/Frames:/{print $2}')
    echo "  ${s}_rep${r}.nc -> frames=$nf"
  done
done

# 3. Per-replicate DCCM & within-ligand common-PCA-basis projection for BOTH 10-100 ns (1..181) and 50-100 ns (81..181)
run_dccm_single() {
  local nc="$1" s0="$2" s1="$3" outdat="$4"
  cpptraj -p "$WORK/ca551.prmtop" <<EOF >> "$WORK/analysis.log" 2>&1
trajin $nc $s0 $s1 1
rms first @CA
average crdset avg_single
createcrd crd_single
run
crdaction crd_single rms ref avg_single @CA
crdaction crd_single matrix correl @CA out $outdat byres
run
EOF
}

for s in cat ebc cel; do
  for wspec in "10_100ns:1:181" "50_100ns:81:181"; do
    IFS=":" read -r wlbl f0 f1 <<< "$wspec"
    for r in 1 2 3; do
      run_dccm_single "$WORK/${s}_rep${r}.nc" "$f0" "$f1" "$OUT/dccm_${s}_rep${r}_${wlbl}.dat"
    done
    # Pooled DCCM + Common PCA Basis across Reps 1-3 for this ligand
    cpptraj -p "$WORK/ca551.prmtop" <<EOF >> "$WORK/analysis.log" 2>&1
trajin $WORK/${s}_rep1.nc $f0 $f1 1
trajin $WORK/${s}_rep2.nc $f0 $f1 1
trajin $WORK/${s}_rep3.nc $f0 $f1 1
rms first @CA
average crdset avg_${s}
createcrd crd_${s}
run
crdaction crd_${s} rms ref avg_${s} @CA
crdaction crd_${s} matrix correl @CA out $OUT/dccm_${s}_pooled_${wlbl}.dat byres
crdaction crd_${s} matrix covar name cov_${s} @CA
runanalysis diagmatrix cov_${s} out $OUT/evecs_${s}_common_${wlbl}.dat vecs 10 name modes_${s}
crdaction crd_${s} projection P_${s} modes modes_${s} beg 1 end 10 @CA out $OUT/pca_proj_${s}_common_${wlbl}.dat
run
EOF
  done
done

# 4. Grand 9-trajectory cross-ligand common PCA basis (10-100 ns: 1629 frames; 50-100 ns: 909 frames)
for wspec in "10_100ns:1:181" "50_100ns:81:181"; do
  IFS=":" read -r wlbl f0 f1 <<< "$wspec"
  cpptraj -p "$WORK/ca551.prmtop" <<EOF >> "$WORK/analysis.log" 2>&1
trajin $WORK/cat_rep1.nc $f0 $f1 1
trajin $WORK/cat_rep2.nc $f0 $f1 1
trajin $WORK/cat_rep3.nc $f0 $f1 1
trajin $WORK/ebc_rep1.nc $f0 $f1 1
trajin $WORK/ebc_rep2.nc $f0 $f1 1
trajin $WORK/ebc_rep3.nc $f0 $f1 1
trajin $WORK/cel_rep1.nc $f0 $f1 1
trajin $WORK/cel_rep2.nc $f0 $f1 1
trajin $WORK/cel_rep3.nc $f0 $f1 1
rms first @CA
average crdset avg_all9
createcrd crd_all9
run
crdaction crd_all9 rms ref avg_all9 @CA
crdaction crd_all9 matrix covar name cov_all9 @CA
runanalysis diagmatrix cov_all9 out $OUT/evecs_grand_all9_${wlbl}.dat vecs 10 name modes_all9
crdaction crd_all9 projection P_all9 modes modes_all9 beg 1 end 10 @CA out $OUT/pca_proj_grand_all9_${wlbl}.dat
run
EOF
done

echo "ALL R2 REPLICATE DCCM & COMMON-BASIS PCA CALCULATIONS COMPLETE!"
ls -lh "$OUT" | head -n 30
