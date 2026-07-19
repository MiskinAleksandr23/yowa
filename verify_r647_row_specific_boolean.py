#!/usr/bin/env python3
"""Exact finite checks for R-647.

No simulation is used.  Fractions audit the parity total-variation ledger,
and exhaustive odd Boolean cubes audit conditional deletion defects of the
majority recoding C=AB.
"""

from fractions import Fraction
from itertools import product
from math import comb


def parity_tv():
    # A,B are fair signs, C=A*B.  Compare Law(C,A,B) with Law(C)Law(A,B).
    actual = {}
    independent = {}
    for c, a, b in product((-1, 1), repeat=3):
        actual[(c, a, b)] = Fraction(1, 4) if c == a * b else Fraction(0)
        independent[(c, a, b)] = Fraction(1, 8)
    tv = sum(abs(actual[x] - independent[x]) for x in actual) / 2

    def marginal_tv(which):
        # which is 1 for A or 2 for B.
        joint = {}
        for c, a, b in product((-1, 1), repeat=3):
            x = a if which == 1 else b
            joint[(c, x)] = joint.get((c, x), Fraction(0)) + actual[(c, a, b)]
        prodlaw = {(c, x): Fraction(1, 4) for c, x in product((-1, 1), repeat=2)}
        return sum(abs(joint[k] - prodlaw[k]) for k in joint) / 2

    assert tv == Fraction(1, 2)
    assert marginal_tv(1) == 0
    assert marginal_tv(2) == 0
    return tv


def majority(bits):
    total = sum(bits)
    assert total != 0  # odd block length
    return 1 if total > 0 else -1


def deletion_defect_sq(values, states, coordinate):
    """E Var(F | all coordinates except coordinate), exactly."""
    buckets = {}
    for state, value in zip(states, values):
        key = state[:coordinate] + state[coordinate + 1 :]
        buckets.setdefault(key, []).append(value)
    total = Fraction(0)
    for vals in buckets.values():
        assert len(vals) == 2
        mean = Fraction(sum(vals), 2)
        variance = sum((Fraction(v) - mean) ** 2 for v in vals) / 2
        total += Fraction(len(vals), len(states)) * variance
    return total


def majority_key_audit(D):
    assert D >= 3 and D % 2 == 1
    states = list(product((-1, 1), repeat=2 * D))
    C = [majority(x[:D]) for x in states]
    A = [majority(x[D:]) for x in states]
    B = [c * a for c, a in zip(C, A)]
    assert all(c == a * b for a, b, c in zip(A, B, C))

    pivotal = Fraction(comb(D - 1, (D - 1) // 2), 2 ** (D - 1))
    defects = {"A": [], "B": [], "C": []}
    for i in range(2 * D):
        defects["A"].append(deletion_defect_sq(A, states, i))
        defects["B"].append(deletion_defect_sq(B, states, i))
        defects["C"].append(deletion_defect_sq(C, states, i))

    # C uses only the first block, A only the second; B uses both.
    assert defects["C"] == [pivotal] * D + [Fraction(0)] * D
    assert defects["A"] == [Fraction(0)] * D + [pivotal] * D
    assert defects["B"] == [pivotal] * (2 * D)

    # Check the stronger rational squared-defect inequality
    # d(C)^2 <= d(A)^2+d(B)^2, which implies d(C) <= d(A)+d(B).
    for i in range(2 * D):
        assert defects["C"][i] <= defects["A"][i] + defects["B"][i]
    return pivotal


def main():
    tv = parity_tv()
    pivotals = []
    for D in (3, 5, 7):
        pivotals.append((D, majority_key_audit(D)))
    assert pivotals[0][1] > pivotals[1][1] > pivotals[2][1]
    print("R-647 row-specific Boolean ledgers: PASS")
    print(f"parity join TV = {tv}")
    print("majority squared deletion defects = " + ", ".join(
        f"D={D}: {p}" for D, p in pivotals
    ))


if __name__ == "__main__":
    main()
