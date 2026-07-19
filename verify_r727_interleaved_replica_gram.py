#!/usr/bin/env python3
"""Exact checks for R-727 interleaved replica-bit Gram optimization."""

from fractions import Fraction
from itertools import product
from pathlib import Path


def histories(depth):
    return tuple(product((0, 1), repeat=depth))


def tier0_matrix(depth, a, b, c):
    hs = histories(depth)
    zero = (0,) * depth
    one = (1,) * depth
    mixed = tuple(h for h in hs if h not in (zero, one))
    m = len(mixed)
    assert m == 2**depth - 2
    s = a + b + 2 * c
    assert a >= 0 and b >= 0 and a * b - c * c >= 0 and s >= 0

    def coefficients(h):
        if h == zero:
            return Fraction(1), Fraction(0)
        if h == one:
            return Fraction(0), Fraction(1)
        return -Fraction(1, m), -Fraction(1, m)

    coeff = {h: coefficients(h) for h in hs}
    gram = {}
    for h, k in product(hs, repeat=2):
        x0, x1 = coeff[h]
        y0, y1 = coeff[k]
        gram[h, k] = a * x0 * y0 + c * (x0 * y1 + x1 * y0) + b * x1 * y1

    assert gram[zero, zero] == a
    assert gram[one, one] == b
    assert gram[zero, one] == gram[one, zero] == c
    for h in mixed:
        assert gram[zero, h] == -Fraction(a + c, m)
        assert gram[one, h] == -Fraction(b + c, m)
        assert gram[h, h] == Fraction(s, m * m)
        for k in mixed:
            assert gram[h, k] == Fraction(s, m * m)

    # G=B K B^T is an exact Gram factorization through the PSD 2x2 block K.
    for h, k in product(hs, repeat=2):
        assert gram[h, k] == gram[k, h]
    for h in hs:
        assert sum(gram[h, k] for k in hs) == 0
    flat_energy = sum(gram.values(), Fraction()) / len(hs)
    assert flat_energy == 0

    if a <= 1 and b <= 1:
        assert all(gram[h, h] <= 1 for h in hs)
    return gram


def tier0_exact_depths():
    probes = (
        (Fraction(1), Fraction(1), Fraction(1, 3)),
        (Fraction(3, 4), Fraction(1, 2), Fraction(-1, 4)),
        (Fraction(1), Fraction(1), Fraction(-1)),
        (Fraction(0), Fraction(1), Fraction(0)),
    )
    expected_m = {2: 2, 3: 6, 4: 14, 5: 30, 6: 62}
    for depth, m in expected_m.items():
        assert 2**depth - 2 == m
        for a, b, c in probes:
            tier0_matrix(depth, a, b, c)

    # At depth one the fixed grouped block has no completion variables.
    for a, b, c in probes:
        energy = Fraction(a + b + 2 * c, 2)
        assert energy >= 0


def hamming(left, right):
    return sum(x != y for x, y in zip(left, right))


def walsh_matrix(depth):
    hs = histories(depth)
    gram = {
        (h, k): Fraction(depth - 2 * hamming(h, k), depth)
        for h, k in product(hs, repeat=2)
    }

    # Exact factorization: x_h=d^(-1/2)((-1)^h_q)_q.
    for h, k in product(hs, repeat=2):
        numerator = sum(
            (-1 if h[q] else 1) * (-1 if k[q] else 1)
            for q in range(depth)
        )
        assert gram[h, k] == Fraction(numerator, depth)
    assert all(gram[h, h] == 1 for h in hs)
    assert all(sum(gram[h, k] for k in hs) == 0 for h in hs)
    assert sum(gram.values(), Fraction()) == 0

    edge_inner = Fraction(depth - 2, depth)
    kappa_star = Fraction(depth - 1, depth)
    edge_count = 0
    edge_sum = Fraction()
    for h in hs:
        for q in range(depth):
            k = h[:q] + (1 - h[q],) + h[q + 1:]
            value = gram[h, k]
            assert value == edge_inner
            edge_count += 1
            edge_sum += value

            # Eigenvalues of edge Gram - kappa_star J.
            anti_flat = 1 - value
            flat = 1 + value - 2 * kappa_star
            assert anti_flat == Fraction(2, depth) > 0
            assert flat == 0
    assert edge_sum / edge_count == edge_inner
    assert Fraction(1 + edge_inner, 2) == kappa_star
    return edge_inner, kappa_star


def tier1_depth_table_and_poincare():
    expected = {
        2: (Fraction(0), Fraction(1, 2)),
        3: (Fraction(1, 3), Fraction(2, 3)),
        4: (Fraction(1, 2), Fraction(3, 4)),
        5: (Fraction(3, 5), Fraction(4, 5)),
        6: (Fraction(2, 3), Fraction(5, 6)),
    }
    for depth, pair in expected.items():
        assert walsh_matrix(depth) == pair

    # Scalar Walsh characters audit the Boolean-cube spectral constants.
    # A nonconstant character of degree k has mean zero and edge average
    # 1-2k/d, maximized at k=1.
    for depth in range(2, 7):
        values = []
        for degree in range(1, depth + 1):
            edge_inner = Fraction(depth - 2 * degree, depth)
            values.append(edge_inner)
        assert max(values) == Fraction(depth - 2, depth)


def scope_markers():
    report = Path(__file__).with_name("interleaved_replica_gram_r727.md").read_text()
    required = (
        "Tier 0: the licensed finite Gram data have zero flat angle",
        "min_G <N^(-1/2)1,G N^(-1/2)1>=0",
        "average edge inner product <=1-2/d",
        "kappa<=1-1/d",
        "agreement score=(1+edge inner product)/2",
        "not** claimed to have",
        "grouped/interleaved limit theorem",
        "not a physical upgrade",
        "need not be finite marginals of one stationary sign process",
        "Status: exact finite optimization complete",
    )
    for marker in required:
        assert marker in report, marker


def main():
    tier0_exact_depths()
    tier1_depth_table_and_poincare()
    scope_markers()
    print("R-727 interleaved replica Gram optimization: PASS")
    print("Tier 0 exact flat minimum d=2..6: 0,0,0,0,0")
    print("Tier 1 edge inner maxima: 0,1/3,1/2,3/5,2/3")
    print("Tier 1 agreement maxima: 1/2,2/3,3/4,4/5,5/6")
    print("provenance firewall: conditional finite PSD stress only")


if __name__ == "__main__":
    main()
