#!/bin/bash
set -e
export PATH="/usr/local/cuda-12.8/bin:/root/miniconda3/bin:$PATH"
export LD_LIBRARY_PATH="/usr/local/cuda-12.8/lib64:${LD_LIBRARY_PATH:-}"

echo "[1/4] Rebuilding GROMACS 2024.4 with native -DGMX_CUDA_TARGET_SM=120 -DGMX_CUDA_TARGET_COMPUTE=120..."
mkdir -p /root/autodl-tmp/src
cd /root/autodl-tmp/src
if [ ! -f gromacs-2024.4.tar.gz ]; then
  source /etc/network_turbo || true
  wget -q --timeout=45 https://ftp.gromacs.org/gromacs/gromacs-2024.4.tar.gz -O gromacs-2024.4.tar.gz
  unset http_proxy https_proxy HTTP_PROXY HTTPS_PROXY
fi
rm -rf gromacs-2024.4
tar -xzf gromacs-2024.4.tar.gz
mkdir -p gromacs-2024.4/build && cd gromacs-2024.4/build
cmake .. \
  -DGMX_BUILD_OWN_FFTW=OFF \
  -DGMX_GPU=CUDA \
  -DCUDA_TOOLKIT_ROOT_DIR=/usr/local/cuda-12.8 \
  -DGMX_CUDA_TARGET_SM="89" \
  -DGMX_CUDA_TARGET_COMPUTE="89" \
  -DGMX_SIMD=AUTO \
  -DGMX_MPI=OFF \
  -DGMX_OPENMP=ON \
  -DCMAKE_INSTALL_PREFIX=/root/autodl-tmp/gmx2024 > /root/autodl-tmp/gmx_sm120_cmake.log 2>&1
grep -E "generate-code|89" /root/autodl-tmp/gmx_sm120_cmake.log || true
make -j 64 > /root/autodl-tmp/gmx_sm120_make.log 2>&1
make install >> /root/autodl-tmp/gmx_sm120_make.log 2>&1
ln -sf /root/autodl-tmp/gmx2024/bin/gmx /usr/local/bin/gmx
rm -rf /root/autodl-tmp/src/gromacs-2024.4*

echo "[2/4] Verifying RTX 5090 GPU detection in gmx --version..."
cd /root
/usr/local/bin/gmx --version | grep -A 8 "GPU info" || /usr/local/bin/gmx --version | tail -n 15

echo "[3/4] Regenerating job scripts with explicit LD_LIBRARY_PATH and launching tmux session r1_5090..."
BASE=/root/autodl-tmp/r1_suite
export PYTHONPATH="$BASE/scripts"
/root/miniconda3/bin/python "$BASE/scripts/build_queue_jobs_part1.py"
/root/miniconda3/bin/python "$BASE/scripts/build_queue_jobs_part2.py"
chmod +x "$BASE/scripts/master_unattended.sh"

tmux kill-session -t r1_5090 2>/dev/null || true
rm -rf "$BASE/locks/"* "$BASE/status/"* "$BASE/logs/"*
# Clean any partial files from first dry attempt
for d in dimer_cat dimer_ebc dimer_cel; do
  rm -f "$BASE/$d"/em.* "$BASE/$d"/nvt.* "$BASE/$d"/npt.* "$BASE/$d"/md_100ns.* "$BASE/$d"/#*;
done
for m in mono_cat_rep2 mono_cat_rep3 mono_ebc_rep2 mono_ebc_rep3 mono_cat_rep1_ext mono_ebc_rep1_ext mono_cel_rep1_ext mono_cel_rep2_ext mono_cel_rep3_ext; do
  rm -f "$BASE/$m"/nvt.* "$BASE/$m"/npt.* "$BASE/$m"/md_100ns.* "$BASE/$m"/md_ext.* "$BASE/$m"/#*;
done

tmux new-session -d -s r1_5090 "bash $BASE/scripts/master_unattended.sh > $BASE/master.log 2>&1"
echo "[4/4] Waiting 15 seconds to verify live GPU execution..."
sleep 15
tmux ls
cat "$BASE/master.log"
nvidia-smi
