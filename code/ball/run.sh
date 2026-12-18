#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
o=$(mktemp -d)
trap 'rm -rf "$o"' EXIT
python3 -I -B generate.py "$o/basis"
g++ -O3 -std=c++17 -fopenmp -fno-fast-math -ffp-contract=off moment.cpp -o "$o/test"
OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} "$o/test" "$o/basis" 64
