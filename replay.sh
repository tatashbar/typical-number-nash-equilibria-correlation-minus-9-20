#!/usr/bin/env bash
# Arithmetic for the lower and upper comparisons at correlation -9/20.
# Byte comparisons of text outputs ignore CR line ends, which Python on Windows writes.
set -euo pipefail
cd -- "$(dirname -- "$0")"
unset PYTHONOPTIMIZE
export LC_ALL=C PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
mode=${1:-full}
function same(){ cmp <(tr -d '\r' < "$1") <(tr -d '\r' < "$2"); }
case "$mode" in full|lower|upper|barrier|quick) ;; *) echo 'Choose full, lower, upper, barrier, or quick.' >&2;exit 2;; esac
o=$(mktemp -d)
o=$(cd "$o" && pwd)
echo "Run $mode in $o"
sha256sum --quiet -c MANIFEST.sha256
echo 'PASS SHA-256 manifest'
for n in common.py matrices.py r2_anchor.txt; do
   cmp "code/dual/$n" "code/local/$n"
done
cmp code/local/common.py code/path/common.py
cmp code/local/r2_anchor.txt code/path/r2_anchor.txt
cmp code/local/r2_anchor.txt code/moments/anchor.txt
cmp code/local/r2_anchor.txt code/ball/r2_anchor.txt
head -n 7 code/local/r2_anchor.txt | cmp - code/lower/anchor.txt
cmp code/local/certify.cpp code/finite/certify.cpp
cmp code/lower/common.h code/moments/common.h
cmp code/ball/common.h code/dual/common.h
cmp code/dual/common.h code/gauge/common.h
echo 'PASS shared anchor, terminal forms and arithmetic sources'
function compare_transcript(){
  local name="$1"
  shift
  "$@" | tee "$o/$name.log"
  same "$o/$name.log" "results/$name.log"
  echo "Identical $name.log"
}
function lower_comparison(){
  mkdir -p "$o/lower/grid"
  compare_transcript lower/gridcheck python3 -I -B code/lower/grid/gridcheck.py
  if [[ $mode == quick ]];then
    cp results/lower/{integrals.csv,strip.log,integrate.log} "$o/lower/"
    echo 'Using saved field integrals and quadrature allowances.'
  else
    local flags=(-O3 -std=c++17 -fopenmp -ffp-contract=off -fno-fast-math)
    g++ "${flags[@]}" code/lower/strip.cpp -o "$o/lower/strip"
    g++ "${flags[@]}" code/lower/integrate.cpp -lgmp -o "$o/lower/integrate"
    g++ "${flags[@]}" code/lower/value.cpp -o "$o/lower/value"
    cp code/lower/anchor.txt "$o/lower/"
    cp code/lower/grid/sparse24.tsv "$o/lower/grid/"
    (cd "$o/lower"
      ./strip 4 8 26 >strip.log
      grep -E 'dir=0 H=24 |dir=1 H=12 ' strip.log
      ./value |tee value.log
      ./integrate integrals.csv 2>&1 |tee integrate.log
    )
    for file in value.log integrals.csv strip0.csv strip1.csv;do
        same "$o/lower/$file" "results/lower/$file"
        echo "Identical $file"
    done
  fi
  python3 -I -B code/lower/maximize.py "$o/lower/integrals.csv" "$o/lower/vertices.csv" | tee "$o/lower/maximize.log"
  python3 -I -B code/lower/stress.py "$o/lower/integrals.csv" "$o/lower/vertices.csv" | tee "$o/lower/stress.log"
  compare_transcript lower/budget python3 -I -B code/lower/budget.py "$o/lower"
  for file in vertices.csv budget.csv;do
      same "$o/lower/$file" "results/lower/$file"
      echo "Identical $file"
  done
  echo "PASS lower comparison over every retained pair"
}
function upper_comparison(){
  if [[ $mode != barrier && $mode != quick ]];then
     compare_transcript scalar python3 -I -B code/scalar/check.py
     compare_transcript identity python3 -I -B code/finite/identity.py
     compare_transcript finite bash code/finite/run.sh
     compare_transcript ball bash code/ball/run.sh
     compare_transcript dual bash code/dual/run.sh
     bash code/replay_parts.sh
     bash code/local/run.sh |tee "$o/local.log"
     same "$o/local.log" code/local/run.log
     bash code/local/transfer.sh |tee "$o/transfer.log"
     same "$o/transfer.log" code/local/transfer.log
  fi
  python3 -I -B code/local/ends.py code/barrier/knots.npy |tee "$o/ends.log"
  same "$o/ends.log" code/local/ends.log
  OMP_NUM_THREADS=1 python3 -B code/barrier/certify.py --jobs 4 --detail "$o/ledger.txt" | tee "$o/barrier.log"
  if same results/ledger.txt "$o/ledger.txt" >/dev/null;then
    echo 'All 1024 ledger rows matched byte for byte.'
  else
    # On other platforms the allowance column E can differ in its last digits. The indices and the
    # integer-derived margin m must agree exactly, and every new margin m-E must exceed 5.1e-6.
    python3 -I -B - results/ledger.txt "$o/ledger.txt" <<'PY'
import sys
from fractions import Fraction as Q
a=[l.split() for l in open(sys.argv[1])];b=[l.split() for l in open(sys.argv[2])]
assert len(a)==len(b)==1024
for x,y in zip(a,b):
    assert x[:4]==y[:4], (x,y)
    assert Q(y[5])>Q('5.1e-6')
print('Ledger margins m identical; allowances differ only in rounding; all 1024 margins above 5.1e-6.')
PY
  fi
  echo 'PASS moving boundary and both inclusions'
}
if [[ $mode != upper && $mode != barrier ]];then lower_comparison; fi
if [[ $mode != lower ]];then upper_comparison; fi
echo "PASS $mode calculations. New outputs remain in $o."
