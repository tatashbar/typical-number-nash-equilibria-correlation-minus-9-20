#!/usr/bin/env python3
"""Verify invertibility and both endpoint inclusions in exact arithmetic."""
from fractions import Fraction as Q
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import common as dy
import matrices
import metric


def require(x):
    if not x:
        raise ArithmeticError("Endpoint check failed")


def block(plus, minus):
    return ([list(row) + [Q(0)]*6 for row in plus]
            + [[Q(0)]*6 + list(row) for row in minus])


def positive(M):
    """Rational Schur complements. Any failed pivot prevents acceptance."""
    require(M == [list(row) for row in zip(*M, strict=True)])
    while M:
        z = M[0][0]
        require(z > 0)
        M = [[s-u*v/z for s, v in zip(line[1:], M[0][1:], strict=True)]
             for line, u in [(row, row[0]) for row in M[1:]]]


def compare(M, A, radius, sign):
    columns = list(zip(*A, strict=True))
    positive([[sign*(dy.sandwich(M, u, v) - int(i == j)*radius**2)
               for j, v in enumerate(columns)] for i, u in enumerate(columns)])


def final_majorant():
    # Same anchor, covariance conversion, multiplier rows and mode convention
    # as in code/dual/gen.py. Replace radii by a diagonal upper charge.
    q, _ = dy.setup(HERE / "r2_anchor.txt")
    forms = []
    for sign, table in ((1, matrices.plus), (-1, matrices.minus)):
        def energy(x):
            test = list(x) + dy.mul(Q(1, 10000), dy.mv(table, x))
            return -q(test, sign, True)[0]
        G = dy.matrix(energy, 6)
        upper = [[h.mid() + int(i == j)*sum(k.rad() for k in row)
                  for j, h in enumerate(row)] for i, row in enumerate(G)]
        positive(upper)
        forms.append(upper)
    return block(*forms)


def main(path):
    knots = np.load(path, allow_pickle=False)
    require(knots.shape == (33, 2, 15, 13))
    require(knots.dtype == np.dtype("float64") and np.isfinite(knots).all())
    # The floating-point file is only used for storage. Fraction(float(...))
    # reads each physical entry as its exact dyadic rational.
    physical = knots[:, :, :6, :].reshape(33, 12, 13)
    centers, shapes = [], []
    for knot in physical:
        rows = [[Q(float(t)) for t in row] for row in knot]
        centers.append([row[0] for row in rows])
        A = [row[1:] for row in rows]
        for i, row in enumerate(A):
            require(row[i] > Q(".0014") and all(t == 0 for t in row[:i]))
        shapes.append(A)
    print("PASS all 33 physical matrices upper triangular, every diagonal > 0.0014")

    M = [[Q(t, 10**6) for t in row] for row in block(metric.Mplus, metric.Mminus)]
    positive(M)
    c = [Q(t, 10**6) for t in metric.center] + [Q(0)]*6
    delta = [u-v for u, v in zip(centers[0], c, strict=True)]
    eps = Q(1, 10**12)
    require(dy.sandwich(M, delta) < eps**2)
    initial = Q(".106002")
    compare(M, shapes[0], initial, 1)
    require(Q(".106") + eps < initial)
    print("PASS initial M shift < 1e-12 and minimum M stretch > 0.106002")

    require(all(t == 0 for t in centers[-1]))
    terminal = Q(".010")
    compare(final_majorant(), shapes[-1], terminal, -1)
    require(terminal**2 < Q(".79")*Q(".020")**2)
    print("PASS zero terminal shift, enhanced radius < 0.010 on unit ball, reference radius < 0.020")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: ends.py /path/to/knots.npy")
    main(sys.argv[1])
