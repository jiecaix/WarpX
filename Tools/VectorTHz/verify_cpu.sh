#!/usr/bin/env bash
# Rebuild only generated results in the package directory.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p results
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}"
PY="${PYTHON:-python3}"
"$PY" -m unittest discover -s tests -v 2>&1 | tee results/unittest.txt
"$PY" -m bench.run > /dev/null
"$PY" -m examples.cyclotron.selftest > results/cyclotron.json
"$PY" -m vthz results/rad_demo.txt --radius 1 --shape 257 3 9 \
    --keep-time --band-thz 0 5 -o results/demo.npz > results/demo.json
"$PY" -m vthz.plot results/demo.npz --thz 1 -o results/screen.png
"$PY" -m bench.figures
cat results/demo.json
