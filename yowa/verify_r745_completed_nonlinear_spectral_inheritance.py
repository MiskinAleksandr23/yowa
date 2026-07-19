#!/usr/bin/env python3
"""Independent arithmetic/scope checks for R-745.

The script checks the finite target regression ledger, balanced-ternary
normalization/separation, exact majority correlations at small sizes, the
first-chaos cancellation, the exact Z/3 fixed-clipping stress, and mandatory
scope markers.  It edits no files.
"""

from fractions import Fraction
from itertools import product
from math import comb
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "completed_nonlinear_spectral_inheritance_r745.md"


def expectation(values):
    return sum(values, Fraction(0)) / len(values)


def check_target_ledger():
    f = [Fraction(-3), Fraction(-1), Fraction(1), Fraction(3)]
    q = [Fraction(-2), Fraction(-1), Fraction(1), Fraction(2)]
    a = [x / 5 for x in f]
    v = [qv - Fraction(7, 10) * fv for qv, fv in zip(q, f)]
    b0 = [20 * x for x in v]

    dot = lambda x, y: expectation([u * v for u, v in zip(x, y)])
    assert expectation(a) == 0
    assert expectation(b0) == 0
    assert dot(f, a) == 1
    assert dot(f, b0) == 0
    assert dot(q, a) == Fraction(7, 10)
    assert dot(q, b0) == 1


def check_balanced_ternary():
    # sum 8*9^{-k}=1 and the leading difference exceeds the whole tail.
    partial = sum((Fraction(8, 9**k) for k in range(1, 20)), Fraction(0))
    tail = Fraction(1) - partial
    assert tail > 0 and tail < Fraction(1, 9**18)
    for k in range(1, 12):
        leading_without_sqrt8 = 2 * Fraction(1, 3**k)
        tail_difference_without_sqrt8 = 2 * sum(
            (Fraction(1, 3**j) for j in range(k + 1, k + 80)),
            Fraction(0),
        )
        assert leading_without_sqrt8 > tail_difference_without_sqrt8


def majority(bits):
    total = sum(bits)
    assert total != 0
    return 1 if total > 0 else -1


def exact_majority_correlation(ell, h):
    assert ell % 2 == 1 and 0 < h < ell
    total = 0
    for bits in product((-1, 1), repeat=ell + h):
        total += majority(bits[:ell]) * majority(bits[h : h + ell])
    return Fraction(total, 2 ** (ell + h))


def check_majority_and_first_chaos():
    # Exact small correlations and the elementary shared-sum upper bound.
    for ell, h in [(3, 1), (5, 1), (5, 2), (7, 2)]:
        corr = exact_majority_correlation(ell, h)
        m = ell - h
        favorable = sum(
            comb(m, j)
            for j in range(m + 1)
            if abs(2 * j - m) <= h
        )
        p_shared_small = Fraction(favorable, 2**m)
        assert 1 - corr <= 2 * p_shared_small
        assert 0 < corr <= 1

    # Two disjoint centered majority factors are orthogonal to every first
    # chaos coordinate.  Enumerate a small representative.
    block1 = (0, 1, 2)
    block2 = (4, 5, 6)
    for coordinate in range(8):
        moment = Fraction(0)
        for bits in product((-1, 1), repeat=8):
            f_val = majority(tuple(bits[i] for i in block1)) * majority(
                tuple(bits[i] for i in block2)
            )
            moment += Fraction(bits[coordinate] * f_val, 2**8)
        assert moment == 0


def check_z3_fixed_clipping():
    M = (
        (Fraction(-4), Fraction(-4), Fraction(-4)),
        (Fraction(0), Fraction(0), Fraction(1)),
        (Fraction(4), Fraction(4), Fraction(3)),
    )
    C = tuple(tuple(max(Fraction(-1), min(Fraction(1), x)) for x in row) for row in M)
    mean_m = expectation([M[a][b] for a, b in product(range(3), repeat=2)])
    mean_c = expectation([C[a][b] for a, b in product(range(3), repeat=2)])
    assert mean_m == 0
    assert mean_c == Fraction(1, 9)

    Q = tuple(tuple(C[a][b] - mean_c for b in range(3)) for a in range(3))
    row_m = tuple(expectation(list(row)) for row in M)
    col_m = tuple(expectation([M[a][b] for a in range(3)]) for b in range(3))
    row_q = tuple(expectation(list(row)) for row in Q)
    col_q = tuple(expectation([Q[a][b] for a in range(3)]) for b in range(3))
    assert row_m == (Fraction(-4), Fraction(1, 3), Fraction(11, 3))
    assert col_m == (Fraction(0), Fraction(0), Fraction(0))
    assert row_q == (Fraction(-10, 9), Fraction(2, 9), Fraction(8, 9))
    assert col_q == (Fraction(-1, 9), Fraction(-1, 9), Fraction(2, 9))

    var_y = expectation([M[a][b] ** 2 for a, b in product(range(3), repeat=2)])
    var_q = expectation([Q[a][b] ** 2 for a, b in product(range(3), repeat=2)])
    overlap = expectation([Q[a][b] * M[a][b] for a, b in product(range(3), repeat=2)])
    lag_y = expectation(
        [M[c][a] * M[a][b] for a, b, c in product(range(3), repeat=3)]
    )
    lag_q = expectation(
        [Q[c][a] * Q[a][b] for a, b, c in product(range(3), repeat=3)]
    )
    assert var_y == 10
    assert var_q == Fraction(62, 81)
    assert overlap == Fraction(8, 3)
    assert lag_y == 0
    assert lag_q == Fraction(8, 81)

    scale = Fraction(15, 4)
    assert scale * overlap == var_y
    assert scale**2 * var_q == Fraction(775, 72)
    assert scale**2 * lag_q == Fraction(25, 18)


def check_report_scope():
    text = REPORT.read_text(encoding="utf-8")
    required = [
        "sigma_(Y_d)=sigma_y",
        "finite-prelimit Riesz multiplier",
        "Q_(d,K)=Pi_top q_K(a_dY_d)",
        "sigma_(Y_n)=10 m_Haar",
        "<W_n^nH,H>=25/18",
        "cyclic intertwiners, not the canonical",
        "(NR)",
        "positive overlap -> exact uniform nonlinear spectral tail;    FALSE abstractly",
        "not levels of one completed",
        "not counterexamples to multiple mixing",
        "P0 and chronology -> P1",
        "No full proof and no counterexample",
    ]
    for marker in required:
        assert marker in text, marker

    forbidden = [
        "completed B_[d]y has a Riesz multiplier",
        "R-743 proves the completed",
        "multiple mixing is proved",
        "counterexample to multiple mixing is constructed",
    ]
    for marker in forbidden:
        assert marker not in text, marker


def main():
    check_target_ledger()
    check_balanced_ternary()
    check_majority_and_first_chaos()
    check_z3_fixed_clipping()
    check_report_scope()
    print("R-745 completed nonlinear spectral inheritance: PASS")
    print("linear/top/clipping ledgers and residual scope markers: PASS")
    print("balanced generator, Z/3 fixed clipping, and target regression: PASS")
    print("verdict: completed nonlinear residual and local/CI origin remain OPEN")


if __name__ == "__main__":
    main()
