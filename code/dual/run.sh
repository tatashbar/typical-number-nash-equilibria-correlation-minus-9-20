#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
o=$(mktemp -d)
trap 'rm -rf "$o"' EXIT
python3 -B gen.py "$o/basis" >/dev/null
g++ -O3 -std=c++17 -fopenmp -fno-fast-math -ffp-contract=off tower.cpp -o "$o/check"
OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} "$o/check" "$o/basis" 16 12 .025 >"$o/integral"
python3 -B gen.py "$o/basis2" "$o/integral" .025
cmp "$o/basis" "$o/basis2"
echo 'PASS enhanced projected comparison at radius 0.025'
