#!/usr/bin/env bash
# Typeset the paper from its single source file without changing the distributed PDF.
set -euo pipefail
cd "$(dirname "$0")"
if (( $# > 1 )); then
    printf 'Usage: bash build.sh [new output directory]\n' >&2
    exit 2
fi
if (( $# == 0 )); then
    out=$(mktemp -d)
else
    mkdir -- "$1"
    out=$(cd "$1" && pwd)
fi
main=typical_number_nash_equilibria_correlation_minus_9_20
cp "paper/$main.tex" "$out/"
cd "$out"
for pass in 1 2 3; do
    if ! "${PDFLATEX:-pdflatex}" -no-shell-escape -halt-on-error -interaction=nonstopmode "$main.tex" >"pass-$pass.log"; then
        tail -40 "pass-$pass.log"
        exit 1
    fi
done
if grep -E 'undefined references|undefined citations|multiply defined|Overfull' "$main.log"; then
    printf 'Check the TeX log in %s\n' "$out" >&2
    exit 1
fi
printf 'PDF built in %s/%s.pdf\n' "$out" "$main"
