#!/bin/bash
set -e
export PATH="/usr/local/cuda-12.8/bin:/root/miniconda3/bin:$PATH"
export LD_LIBRARY_PATH="/usr/local/cuda-12.8/lib64:$LD_LIBRARY_PATH"

echo "[1/3] Installing apt build dependencies & tmux..."
apt-get update -qq
DEBIAN_FRONTEND=noninteractive apt-get install -y -qq tmux build-essential cmake libfftw3-dev wget rsync bc > /tmp/apt.log 2>&1

cat << 'EOF' > ~/.condarc
channels:
  - defaults
show_channel_urls: true
default_channels:
  - https://mirrors.tuna.tsinghua.edu.cn/anaconda/pkgs/main
  - https://mirrors.tuna.tsinghua.edu.cn/anaconda/pkgs/r
custom_channels:
  conda-forge: https://mirrors.tuna.tsinghua.edu.cn/anaconda/cloud
  bioconda: https://mirrors.tuna.tsinghua.edu.cn/anaconda/cloud
EOF

mkdir -p /root/autodl-tmp/src /root/autodl-tmp/gmx2024

echo "[2/3] Launching parallel AmberTools + ParmEd + PROPKA install..."
(
  unset http_proxy https_proxy HTTP_PROXY HTTPS_PROXY
  /root/miniconda3/bin/conda install -y -n base -c https://mirrors.tuna.tsinghua.edu.cn/anaconda/cloud/conda-forge/ ambertools parmed > /root/autodl-tmp/install_amber.log 2>&1
  /root/miniconda3/bin/pip install -q -i https://pypi.tuna.tsinghua.edu.cn/simple propka >> /root/autodl-tmp/install_amber.log 2>&1
  echo "AMBER_INSTALL_OK" >> /root/autodl-tmp/install_amber.log
) &
AMBER_PID=$!

echo "[3/3] Building native Blackwell sm_120 + AVX-512 GROMACS 2024.4 against CUDA 12.8..."
cd /root/autodl-tmp/src
source /etc/network_turbo || true
if wget -q --timeout=45 https://ftp.gromacs.org/gromacs/gromacs-2024.4.tar.gz -O gromacs-2024.4.tar.gz && [ -s gromacs-2024.4.tar.gz ]; then
  unset http_proxy https_proxy HTTP_PROXY HTTPS_PROXY
  rm -rf gromacs-2024.4
  tar -xzf gromacs-2024.4.tar.gz
  mkdir -p gromacs-2024.4/build && cd gromacs-2024.4/build
  cmake .. \
    -DGMX_BUILD_OWN_FFTW=OFF \
    -DGMX_GPU=CUDA \
    -DCUDA_TOOLKIT_ROOT_DIR=/usr/local/cuda-12.8 \
    -DCMAKE_CUDA_ARCHITECTURES="89;90;120" \
    -DGMX_SIMD=AUTO \
    -DGMX_MPI=OFF \
    -DGMX_OPENMP=ON \
    -DCMAKE_INSTALL_PREFIX=/root/autodl-tmp/gmx2024 > /root/autodl-tmp/gmx_cmake.log 2>&1
  make -j 64 > /root/autodl-tmp/gmx_make.log 2>&1
  make install >> /root/autodl-tmp/gmx_make.log 2>&1
  ln -sf /root/autodl-tmp/gmx2024/bin/gmx /usr/local/bin/gmx
  rm -rf /root/autodl-tmp/src/gromacs-2024.4*
  echo "BUILT_NATIVE_SM120_GMX2024"
else
  echo "Source tarball download slow; falling back to Tuna conda-forge gromacs nompi_cuda..."
  unset http_proxy https_proxy HTTP_PROXY HTTPS_PROXY
  wait $AMBER_PID || true
  /root/miniconda3/bin/conda install -y -n base -c https://mirrors.tuna.tsinghua.edu.cn/anaconda/cloud/conda-forge/ "gromacs=*=nompi_cuda*" > /root/autodl-tmp/gmx_conda.log 2>&1
  ln -sf /root/miniconda3/bin/gmx /usr/local/bin/gmx
  echo "INSTALLED_CONDA_GMX"
fi

wait $AMBER_PID || true
echo "=== GMX VERSION ==="
/usr/local/bin/gmx --version | head -n 28
echo "=== AMBER TOOLS VERSION ==="
/root/miniconda3/bin/MMPBSA.py --version 2>&1 || true
/root/miniconda3/bin/cpptraj --version 2>&1 || true
echo "ENV_SETUP_ALL_DONE"
