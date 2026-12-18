#!/usr/bin/env bash
# Optional design and sum-of-squares reproduction, distinct from proof replay.
set -euo pipefail
cd "$(dirname -- "$0")/.."
unset PYTHONOPTIMIZE
export LC_ALL=C PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
out=$(mktemp -d)
out=$(cd "$out" && pwd)
echo "New trial data in $out"
python3 -B code/barrier/design.py "$out/knots.npy"
cmp "$out/knots.npy" code/barrier/knots.npy
python3 -B code/barrier/certify.py --jobs 4 --generate "$out/proof.npz" --detail "$out/ledger.txt"
cmp results/ledger.txt "$out/ledger.txt"
echo "Reproduced the entire ledger."
python3 -I -B - "$out/proof.npz" <<'PY'
import numpy as np
import sys
with np.load("code/barrier/proof.npz",allow_pickle=False) as d,np.load(sys.argv[1],allow_pickle=False) as r:
    assert sorted(d.files)==sorted(r.files)
    for k in d:
        assert d[k].dtype==r[k].dtype and d[k].shape==r[k].shape
        assert d[k].tobytes()==r[k].tobytes()
        print('Reproduced',k,d[k].shape,str(d[k].dtype))
PY
