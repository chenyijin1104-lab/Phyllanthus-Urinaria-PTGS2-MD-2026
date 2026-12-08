#!/usr/bin/env bash
set -e
export AMBERHOME=/mnt/d/netpharm_MD/miniforge3/envs/md_env
export PATH="$AMBERHOME/bin:$PATH"
ENV="$AMBERHOME/bin"
WORK=/tmp/r1_mono_igb5_nma
OUT=/mnt/d/netpharm_MD/R1_revision/data/monomer_100ns_igb5_and_entropy

for tag in cat_rep1_50to100 cat_rep2_50to100 cat_rep3_50to100 ebc_rep1_50to100 ebc_rep2_50to100 ebc_rep3_50to100 cel_rep1_50to100 cel_rep2_50to100 cel_rep3_50to100; do
  mkdir -p "$OUT/$tag"
  cp "$WORK/$tag/FINAL_IGB5.dat" "$WORK/$tag/FRAMES_IGB5.csv" "$WORK/$tag/dccm_ca.dat" "$WORK/$tag/evecs_ca.dat" "$OUT/$tag/"
done

for k in cat ebc cel; do
  cat > "$WORK/prm/strip_${k}.in" <<EOF
parm $WORK/prm/${k}_complex_mb2.prmtop
parmstrip !(:160,317,320,321,352,481,485,486,490,491,494,495,498,552)
parmwrite out $WORK/prm/${k}_pock_com_ok.prmtop
quit
EOF
  $ENV/cpptraj -i "$WORK/prm/strip_${k}.in" >/dev/null

  cat > "$WORK/prm/strip_rec_${k}.in" <<EOF
parm $WORK/prm/${k}_complex_mb2.prmtop
parmstrip !(:160,317,320,321,352,481,485,486,490,491,494,495,498)
parmwrite out $WORK/prm/${k}_pock_rec_ok.prmtop
quit
EOF
  $ENV/cpptraj -i "$WORK/prm/strip_rec_${k}.in" >/dev/null

  cat > "$WORK/prm/strip_lig_${k}.in" <<EOF
parm $WORK/prm/${k}_complex_mb2.prmtop
parmstrip !(:552)
parmwrite out $WORK/prm/${k}_pock_lig_ok.prmtop
quit
EOF
  $ENV/cpptraj -i "$WORK/prm/strip_lig_${k}.in" >/dev/null
done

for tag in cat_rep1_50to100 cat_rep2_50to100 cat_rep3_50to100 ebc_rep1_50to100 ebc_rep2_50to100 ebc_rep3_50to100 cel_rep1_50to100 cel_rep2_50to100 cel_rep3_50to100; do
  sys=$(echo $tag | cut -d_ -f1)
  (
    cd "$WORK/nma_$tag"
    $ENV/MMPBSA.py -O -i nma.in -o FINAL_POCKET_NMODE.dat -eo FRAMES_POCKET_NMODE.csv \
      -cp "$WORK/prm/${sys}_pock_com_ok.prmtop" \
      -rp "$WORK/prm/${sys}_pock_rec_ok.prmtop" \
      -lp "$WORK/prm/${sys}_pock_lig_ok.prmtop" \
      -y pock_26f.nc > nma_ok.log 2>&1
    cp FINAL_POCKET_NMODE.dat FRAMES_POCKET_NMODE.csv "$OUT/$tag/"
    echo "NMA_OK $tag"
  ) &
done
wait
echo "ALL 9 IGB5 + 9 POCKET NMODE SAVED!"
