#!/bin/bash
set -e
GMX=/usr/local/bin/gmx
BASE=/root/autodl-tmp/r1_suite
chmod +x "$BASE/scripts/master_unattended.sh"

echo "--- Test 1: Dimer Holoenzyme grompp (EM + NVT POSRES check) ---"
cd "$BASE/dimer_cat"
$GMX grompp -f "$BASE/mdp/em.mdp" -c complex.gro -p complex.top -o preflight_em.tpr -maxwarn 3 > /tmp/pf1.log 2>&1
$GMX grompp -f "$BASE/mdp/nvt_dimer_cat.mdp" -c complex.gro -r complex.gro -p complex.top -o preflight_nvt.tpr -maxwarn 3 > /tmp/pf2.log 2>&1
rm -f preflight_*.tpr mdout.mdp
echo "Dimer grompp EM + NVT POSRES: PASS"

echo "--- Test 2: Fresh Monomer 100ns grompp ---"
cd "$BASE/mono_cat_rep2"
$GMX grompp -f nvt_rep2.mdp -c em.gro -r em.gro -p complex.top -o preflight_nvt.tpr -maxwarn 3 > /tmp/pf3.log 2>&1
rm -f preflight_nvt.tpr mdout.mdp
echo "Fresh Monomer grompp: PASS"

echo "--- Test 3: Continuation 50->100ns grompp (CPT & GRO) ---"
cd "$BASE/mono_cat_rep1_ext"
$GMX grompp -f "$BASE/mdp/md_ext50_to_100ns.mdp" -c em.gro -t "$BASE/uploads/cat_rep1_50ns.cpt" -p complex.top -o preflight_ext.tpr -maxwarn 3 > /tmp/pf4.log 2>&1
rm -f preflight_ext.tpr mdout.mdp

cd "$BASE/mono_ebc_rep1_ext"
$GMX grompp -f "$BASE/mdp/md_ext50_to_100ns.mdp" -c "$BASE/uploads/ebc_rep1_50ns.gro" -p complex.top -o preflight_ext.tpr -maxwarn 3 > /tmp/pf5.log 2>&1
rm -f preflight_ext.tpr mdout.mdp

cd "$BASE/mono_cel_rep1_ext"
$GMX grompp -f "$BASE/mdp/md_ext50_to_100ns.mdp" -c "$BASE/uploads/cel_rep1_50ns.gro" -p complex.top -o preflight_ext.tpr -maxwarn 3 > /tmp/pf6.log 2>&1
rm -f preflight_ext.tpr mdout.mdp
echo "All 3 Continuation 50->100ns grompp: PASS"

echo "--- LAUNCHING UNATTENDED TMUX SESSION r1_5090 ---"
tmux kill-session -t r1_5090 2>/dev/null || true
rm -rf "$BASE/locks/"* "$BASE/status/"*
tmux new-session -d -s r1_5090 "bash $BASE/scripts/master_unattended.sh > $BASE/master.log 2>&1"
sleep 4
tmux ls
cat "$BASE/master.log"
