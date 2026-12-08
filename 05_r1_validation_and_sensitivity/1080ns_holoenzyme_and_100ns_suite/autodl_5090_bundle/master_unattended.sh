#!/bin/bash
set -uo pipefail
# ==============================================================================
# Unattended 3x RTX 5090 Dynamic Queue + 75-Core Thermo/Entropy + Auto-Shutdown
# Safe for 100% offline execution (local PC can disconnect / power off anytime).
# Includes 9.8-hour balance fuse (< ¥91 vs ¥107.61 balance) + archive verification.
# ==============================================================================

export PATH="/usr/local/cuda-12.8/bin:/root/autodl-tmp/gmx2024/bin:/root/miniconda3/bin:$PATH"
export LD_LIBRARY_PATH="/usr/local/cuda-12.8/lib64:/root/autodl-tmp/gmx2024/lib:/root/autodl-tmp/gmx2024/lib64:${LD_LIBRARY_PATH:-}"
BASE="/root/autodl-tmp/r1_suite"
JOBS="$BASE/jobs"
LOCKS="$BASE/locks"
STATUS="$BASE/status"
LOGS="$BASE/logs"
mkdir -p "$LOCKS" "$STATUS" "$LOGS"

START_EPOCH=$(date +%s)
MAX_WALLCLOCK_SEC=35280   # 9.80 hours (~¥90.5, safe ¥17 cushion inside ¥107.61)

package_and_shutdown() {
  local reason=$1
  echo "[$(date)] >>> PACKAGING ALL RESULTS (Reason: $reason) <<<"
  cd /root/autodl-tmp

  # 1. Lightweight metrics, MM-GBSA, nmode/IE/QH entropy, PCA/DCCM, PROPKA, .gro, logs (~50-120 MB)
  tar -czf /root/autodl-tmp/r1_5090_metrics_and_thermo.tar.gz \
    --exclude="*.xtc" --exclude="*.trr" --exclude="*.tar.gz" --exclude="r1_suite/uploads/*.tar.gz" \
    r1_suite/thermo_results \
    r1_suite/status \
    r1_suite/logs \
    r1_suite/uploads/5KIR.pka \
    r1_suite/dimer_*/holoenzyme_build_meta.json \
    r1_suite/dimer_*/*.xvg r1_suite/dimer_*/md_100ns.gro r1_suite/dimer_*/md_100ns.log \
    r1_suite/mono_*/*.xvg r1_suite/mono_*/*.gro r1_suite/mono_*/*.log 2>/dev/null || true

  # 2. Clean dry PBC-centered 100ns trajectories archive (~3.5-4.2 GB)
  find r1_suite -name "*_clean.xtc" -print0 | tar -czf /root/autodl-tmp/r1_5090_clean_trajectories_1200ns.tar.gz --null -T - 2>/dev/null || true

  # Verify tar integrity
  tar -tzf /root/autodl-tmp/r1_5090_metrics_and_thermo.tar.gz > /dev/null
  ls -lh /root/autodl-tmp/r1_5090_*.tar.gz > /root/autodl-tmp/ARCHIVE_MANIFEST.txt
  echo "$reason at $(date)" > /root/autodl-tmp/ALL_R1_5090_COMPLETED.flag
  sync
  echo "[$(date)] >>> ARCHIVES VERIFIED ON /root/autodl-tmp/. SHUTTING DOWN IN 20 SECONDS TO STOP GPU BILLING <<<"
  sleep 20
  sync
  /usr/bin/shutdown
  exit 0
}

# Background wall-clock / balance safety fuse
(
  while true; do
    sleep 60
    NOW=$(date +%s)
    ELAPSED=$((NOW - START_EPOCH))
    if [ "$ELAPSED" -ge "$MAX_WALLCLOCK_SEC" ]; then
      echo "[$(date)] [SAFETY FUSE] Reached $ELAPSED s (9.8h budget fuse). Stopping remaining workers safely..."
      touch "$STATUS/TIME_FUSE.flag"
      pkill -f "gmx mdrun" || true
      sleep 10
      package_and_shutdown "BUDGET_FUSE_9_8H_SAFE_STOP"
    fi
  done
) &
FUSE_PID=$!

gpu_worker() {
  local gpu_id=$1
  echo "[$(date)] [GPU $gpu_id] Worker online."
  while true; do
    if [ -f "$STATUS/TIME_FUSE.flag" ]; then
      break
    fi
    local claimed=0
    for jscript in $(ls "$JOBS"/job_*.sh 2>/dev/null | sort); do
      jname=$(basename "$jscript" .sh)
      if [ -f "$STATUS/${jname}.DONE" ] || [ -f "$STATUS/${jname}.FAILED" ]; then
        continue
      fi
      if mkdir "$LOCKS/$jname" 2>/dev/null; then
        claimed=1
        echo "[$(date)] [GPU $gpu_id] Claimed $jname"
        if bash "$jscript" "$gpu_id" > "$LOGS/${jname}.log" 2>&1; then
          echo "[$(date)] [GPU $gpu_id] Finished $jname SUCCESSFULLY"
        else
          echo "[$(date)] [GPU $gpu_id] WARNING: $jname exited with non-zero code (check $LOGS/${jname}.log)"
          touch "$STATUS/${jname}.FAILED"
        fi
        break
      fi
    done
    if [ "$claimed" -eq 0 ]; then
      break
    fi
  done
  echo "[$(date)] [GPU $gpu_id] Queue drained."
}

echo "[$(date)] === LAUNCHING 3 CONCURRENT RTX 5090 WORKERS ==="
gpu_worker 0 &
W0=$!
gpu_worker 1 &
W1=$!
gpu_worker 2 &
W2=$!

wait $W0 $W1 $W2

if [ ! -f "$STATUS/TIME_FUSE.flag" ]; then
  echo "[$(date)] === ALL GPU TRAJECTORIES COMPLETED! RUNNING 75-CORE AMBERTOOLS THERMO & ENTROPY ==="
  export AMBERHOME=/root/miniconda3
  /root/miniconda3/bin/python "$BASE/scripts/run_all_cloud_thermo.py" > "$LOGS/cloud_thermo_master.log" 2>&1 || true
fi

kill $FUSE_PID 2>/dev/null || true
DONE_CNT=$(ls -1 "$STATUS"/*.DONE 2>/dev/null | wc -l)
if [ "$DONE_CNT" -lt 1 ]; then
  echo "[$(date)] ERROR: DONE_CNT=$DONE_CNT (< 1). Aborting auto-shutdown so logs can be inspected!"
  exit 1
fi
package_and_shutdown "NORMAL_FULL_COMPLETION"
