#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
dir=$(mktemp -d)
trap 'rm -rf -- "$dir"' EXIT
g++ -O3 -std=c++17 -ffp-contract=off -fno-fast-math -fopenmp table.cpp -o "$dir/table"
OMP_NUM_THREADS=${OMP_NUM_THREADS:-3} "$dir/table" >"$dir/all"
awk 'NF==7' "$dir/all" >"$1"
awk 'NF==9' "$dir/all" >"$2"
