#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
d=$(mktemp -d)
trap 'rm -rf -- "$d"' EXIT
g++ -O3 -std=c++17 -fopenmp -ffp-contract=off -fno-fast-math ray.cpp -o "$d/ray"
"$d/ray"
