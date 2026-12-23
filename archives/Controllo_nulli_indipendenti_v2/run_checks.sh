#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
g++ -std=c++17 -O3 -fPIC -shared source/joint.cpp -o source/count_ranks.so
python source/joint.py >out/unit.txt
python source/analyze.py >out/summary.txt
python source/splits.py >>out/unit.txt
cat out/unit.txt
