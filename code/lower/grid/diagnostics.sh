#!/usr/bin/env bash
# Optional numerical exploration only. Keep the certified slope choices intact.
set -euo pipefail
cd "$(dirname -- "$0")"
out=$(mktemp -d)
out=$(cd "$out" && pwd)
echo "Diagnostic reports will remain in $out"
cp atlas.py compare.py sparse.py gridcheck.py "$out/"
cd "$out"
python3 -B gridcheck.py >gridcheck.log
for n in 10 16 24; do python3 -B atlas.py "$n" > "atlas$n.log"; done
for n in 10 24; do python3 -B sparse.py "$n" > "sparse$n.log"; done
python3 -B compare.py
