#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
o=$(mktemp -d)
trap 'rm -rf "$o"' EXIT
g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math code/finite/certify.cpp -o "$o/certify"
"$o/certify"
