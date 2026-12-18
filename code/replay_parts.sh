#!/usr/bin/env bash
# Run from any working directory. All generated files stay in temporary storage.
# Reference build: x86-64, GCC 14.2.0, CPython 3.12.16, C locale.
# Binary64 with 64-bit long-double significands is needed for byte comparison.
set -euo pipefail
export LC_ALL=C
# Comparisons of text outputs ignore CR line ends, which Python on Windows writes.
function same(){ cmp <(tr -d '\r' < "$1") <(tr -d '\r' < "$2"); }
cd -- "$(dirname -- "$0")"
out=$(mktemp -d)
out=$(cd -- "$out" && pwd -P)
trap 'rm -rf -- "$out"' EXIT
cmp path/r2_anchor.txt moments/anchor.txt
python3 -B path/path.py > "$out/path.log"
same path/path.log "$out/path.log"
echo 'PASS path contraction transcript'
bash gauge/run.sh > "$out/ray.log"
same gauge/ray.log "$out/ray.log"
echo 'PASS ray derivative transcript'
bash moments/run.sh "$out/table.txt" "$out/sixth.txt" 2> "$out/cert.log" || {
    cat "$out/cert.log" >&2
    exit 1
}
same moments/cert.log "$out/cert.log"
same moments/table.txt "$out/table.txt"
same moments/sixth.txt "$out/sixth.txt"
echo 'PASS root and moment transcript, 4060 quartic and 1260 sextic intervals'
