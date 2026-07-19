#!/usr/bin/env python3
"""Exact finite checks for R-546's XOR and moment ledgers."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import factorial


def xor_law(r):
    pts = [x for x in product((-1, 1), repeat=r) if prod(x) == 1]
    return {x: Fraction(1, len(pts)) for x in pts}


def prod(xs):
    z = 1
    for x in xs:
        z *= x
    return z


def marginal(law, coords):
    out = Counter()
    for x, p in law.items():
        out[tuple(x[i] for i in coords)] += p
    return dict(out)


def audit_proper_marginals(r):
    law = xor_law(r)
    for mask in range(1 << r):
        coords = [i for i in range(r) if (mask >> i) & 1]
        if len(coords) == r:
            continue
        got = marginal(law, coords)
        expected = Fraction(1, 2 ** len(coords))
        assert len(got) == 2 ** len(coords)
        assert all(p == expected for p in got.values())


def deleted_square(r):
    """Disintegrate hard XOR at coordinate zero, square, then delete it."""
    s = r - 1
    arms = list(product((-1, 1), repeat=s))
    out = Counter()
    # X_0 is fair.  Given x, each compatible arm has 2^(s-1) points.
    for x0 in (-1, 1):
        compatible = [y for y in arms if prod(y) == x0]
        q = Fraction(1, 2) * Fraction(1, len(compatible) ** 2)
        for y in compatible:
            for z in compatible:
                out[y + z] += q
    return dict(out)


def audit_deleted_square(r):
    assert deleted_square(r) == xor_law(2 * (r - 1))


def even_rademacher_moment(n, k):
    """Exact E[(N^-1/2 sum eps)^k] as coefficient enumeration."""
    assert k % 2 == 0
    total = 0
    for eps in product((-1, 1), repeat=n):
        total += sum(eps) ** k
    # Return the unnormalized rational before N^(k/2).
    return Fraction(total, 2**n * n ** (k // 2))


def audit_fourth_law(n, r):
    common = even_rademacher_moment(n, 4)
    assert common == Fraction(3 * n - 2, n)
    independent = common ** (r - 1)
    assert independent == Fraction(3 * n - 2, n) ** (r - 1)


def audit_gaussian_norm_bound(k):
    """Check (2k-1)!! >= k! exactly."""
    odd_double_factorial = 1
    for j in range(1, k + 1):
        odd_double_factorial *= 2 * j - 1
    assert odd_double_factorial >= factorial(k)


def main():
    for r in range(3, 8):
        audit_proper_marginals(r)
    for r in range(3, 7):
        audit_deleted_square(r)
    for n in range(1, 9):
        for r in range(3, 8):
            audit_fourth_law(n, r)
    for k in range(1, 101):
        audit_gaussian_norm_bound(k)
    print("R-546 exact XOR/moment checks passed")


if __name__ == "__main__":
    main()
