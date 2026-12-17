#!/usr/bin/env bash
# Run from the WarpX checkout after loading CUDA 12.x, MPI, CMake
# and a CUDA-compatible host compiler. Superbuild prerequisites may use network.
set -euo pipefail
test -f Source/Diagnostics/TimeDomainRadiation_K.H
command -v nvcc
nvcc --version
if ! nvcc --list-gpu-code | grep -x 'sm_70' >/dev/null; then
  echo 'This toolkit cannot emit sm_70. Use a compatible CUDA 12.x toolkit.' >&2
  exit 1
fi
build_dir="${BUILD_DIR:-build-v100-thz}"
cmake -S . -B "$build_dir" \
  -DCMAKE_BUILD_TYPE=Release -DWarpX_COMPUTE=CUDA \
  -DCMAKE_CUDA_ARCHITECTURES=70 -DWarpX_DIMS=3 \
  -DWarpX_MPI=ON -DWarpX_PRECISION=DOUBLE -DWarpX_PARTICLE_PRECISION=DOUBLE \
  -DWarpX_OPENPMD=OFF -DWarpX_FFT=OFF -DWarpX_QED=OFF -DWarpX_EB=OFF \
  "$@"
cmake --build "$build_dir" --parallel "${BUILD_JOBS:-6}"
find "$build_dir/bin" -type f -name 'warpx*' -print
