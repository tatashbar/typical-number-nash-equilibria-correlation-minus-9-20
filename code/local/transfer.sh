#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math project.cpp -o "$out/project"
python3 -I -B -c 'import sys;sys.path.insert(0,".");import params' | "$out/project"
