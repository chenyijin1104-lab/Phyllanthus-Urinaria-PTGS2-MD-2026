#!/bin/bash
set -e
export PATH="/usr/local/cuda-12.8/bin:/root/autodl-tmp/gmx2024/bin:/root/miniconda3/bin:$PATH"
export LD_LIBRARY_PATH="/usr/local/cuda-12.8/lib64:/root/autodl-tmp/gmx2024/lib:/root/autodl-tmp/gmx2024/lib64:${LD_LIBRARY_PATH:-}"

BASE=/root/autodl-tmp/r1_suite
export PYTHONPATH="$BASE/scripts"

/root/miniconda3/bin/python "$BASE/scripts/build_queue_jobs_part1.py"
/root/miniconda3/bin/python "$BASE/scripts/build_queue_jobs_part2.py"
chmod +x "$BASE/scripts/master_unattended.sh"

tmux kill-session -t r1_5090 2>/dev/null || true
rm -rf "$BASE/locks/"* "$BASE/status/"* "$BASE/logs/"*
for d in dimer_cat dimer_ebc dimer_cel; do
  rm -f "$BASE/$d"/em.* "$BASE/$d"/nvt.* "$BASE/$d"/npt.* "$BASE/$d"/md_100ns.* "$BASE/$d"/#*;
done
for m in mono_cat_rep2 mono_cat_rep3 mono_ebc_rep2 mono_ebc_rep3 mono_cat_rep1_ext mono_ebc_rep1_ext mono_cel_rep1_ext mono_cel_rep2_ext mono_cel_rep3_ext; do
  rm -f "$BASE/$m"/nvt.* "$BASE/$m"/npt.* "$BASE/$m"/md_100ns.* "$BASE/$m"/md_ext.* "$BASE/$m"/#*;
done

tmux new-session -d -s r1_5090 "bash $BASE/scripts/master_unattended.sh > $BASE/master.log 2>&1"
sleep 18
echo "=== TMUX SESSIONS ==="
tmux ls
echo "=== MASTER LOG ==="
cat "$BASE/master.log"
echo "=== JOB 01 TAIL ==="
tail -n 15 "$BASE/logs/job_01_dimer_cat_100ns.log" 2>/dev/null || true
echo "=== NVIDIA-SMI ==="
nvidia-smi
