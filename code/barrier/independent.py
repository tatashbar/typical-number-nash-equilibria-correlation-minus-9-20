"""Independent unbounded-integer check of one quartic trial.

No solver, linear algebra or fixed-width integer arithmetic is used.
The arrays supply only their shapes and ordinary Python lists.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import ldexp

I = range(13)
pairs = list(combinations_with_replacement(I, 2))
keys = [tuple(sorted(p)) for p in product(I, repeat=4)]
weights = Counter(keys)
h = 2**48


def confirm(q, trial, err):
    """Return True on a strict proof of margin > err + 1/200000, else raise."""
    a, B, m = trial
    if q.shape != (13,)*4 or B.shape != (91, 91) or m.shape != (91,):
        raise ValueError("Wrong dimensions")
    if not float(err) >= 0:
        raise ValueError("Negative or missing error allowance")

    # Group the polynomial h^2 q + A x0^4 + |Cz|^2 + (x0^2-|u|^2) b'z.
    A = round(ldexp(float(a), 96))
    D = dict.fromkeys(weights, 0)
    for key, value in zip(keys, q.ravel().tolist()):
        D[key] += round(ldexp(value, 96))
    D[0, 0, 0, 0] += A
    for p, value in zip(pairs, m.tolist()):
        b = round(ldexp(value, 96))
        for i in I:
            D[tuple(sorted(p + (i, i)))] += b if i == 0 else -b
    for row in B.tolist():
        terms = [(p, round(ldexp(v, 48))) for p, v in zip(pairs, row) if v]
        for p, c in terms:
            for s, d in terms:
                D[tuple(sorted(p + s))] += c*d

    # The tensor residual costs 4 sqrt(N/24). Quantizing q costs 2*13^2.
    N = sum(v*v*(24 // weights[p]) for p, v in D.items())
    reserve = A - 2*13**2 - h*h*(Fraction(float(err)) + Fraction(1, 200000))
    if reserve <= 0 or 24*reserve**2 <= 16*N:
        raise ArithmeticError("Quartic margin not proved")
    return True
