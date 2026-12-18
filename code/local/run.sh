#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
for src in sanity reduced; do
  g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math "$src.cpp" -o "$out/$src"
  "$out/$src"
done
