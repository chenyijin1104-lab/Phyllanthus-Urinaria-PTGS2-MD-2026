#!/usr/bin/env bash
set -e
export AMBERHOME=/mnt/d/netpharm_MD/miniforge3/envs/md_env
export PATH="$AMBERHOME/bin:$PATH"
ENV="$AMBERHOME/bin"
WORK=/tmp/r1_mono_igb5_nma
OUT=/mnt/d/netpharm_MD/R1_revision/data/monomer_100ns_igb5_and_entropy
pkill -f mmpbsa_py_nabnmode 2>/dev/null || true

for tag in cat_rep1_50to100 cat_rep2_50to100 cat_rep3_50to100 ebc_rep1_50to100 ebc_rep2_50to100 ebc_rep3_50to100 cel_rep1_50to100 cel_rep2_50to100 cel_rep3_50to100; do
  sys=$(echo $tag | cut -d_ -f1)
  (
    cd "$WORK/nma_$tag"
    cat > nma10.in <<EOF
&general
  startframe=1, endframe=26, interval=3,
  verbose=1, keep_files=0,
/
&nmode
  nmstartframe=1, nmendframe=9, nminterval=1,
  maxcyc=3000, drms=0.05, nmode_igb=1, nmode_istrng=0.15,
/
EOF
    $ENV/MMPBSA.py -O -i nma10.in -o FINAL_POCKET_NMODE.dat -eo FRAMES_POCKET_NMODE.csv \
      -cp "$WORK/prm/${sys}_pock_com_ok.prmtop" \
      -rp "$WORK/prm/${sys}_pock_rec_ok.prmtop" \
      -lp "$WORK/prm/${sys}_pock_lig_ok.prmtop" \
      -y pock_26f.nc > nma_fast.log 2>&1
    cp FINAL_POCKET_NMODE.dat FRAMES_POCKET_NMODE.csv "$OUT/$tag/"
    echo "NMA_FAST_OK $tag"
  ) &
done
wait
echo "ALL 9x9=81 POCKET NMODE EVALUATIONS COMPLETE!"
