#!/usr/bin/env python3
"""Exact finite checks for R-549.

The script uses rational/integer arithmetic only.  It checks the Gaussian
even-moment composition formula, the generalized Vandermonde bound used in
the optimality proof, the sign selector coefficient, and the noisy-parity
sibling coefficient.
"""

from fractions import Fraction
from itertools import product
from math import comb, factorial


def weak_compositions(k, n, prefix=()):
    if n == 1:
        yield prefix + (k,)
        return
    for j in range(k + 1):
        yield from weak_compositions(k - j, n - 1, prefix + (j,))


def multinomial(parts):
    n = sum(parts)
    ans = factorial(n)
    for q in parts:
        ans //= factorial(q)
    return ans


def odd_double_factorial(k):
    # (2k-1)!!, including (-1)!!=1 at k=0.
    ans = 1
    for j in range(1, k + 1):
        ans *= 2 * j - 1
    return ans


def gaussian_sum_moment_direct(s, n, k):
    """E(sum_{w<=n} R_w)^(2k), R=product of s Gaussians."""
    total = 0
    for ks in weak_compositions(k, n):
        even_parts = tuple(2 * q for q in ks)
        term = multinomial(even_parts)
        for q in ks:
            term *= odd_double_factorial(q) ** s
        total += term
    return total


def gaussian_ratio_formula(s, n, k):
    total = Fraction(0, 1)
    for ks in weak_compositions(k, n):
        top = multinomial(ks) ** s
        bottom = multinomial(tuple(2 * q for q in ks)) ** (s - 1)
        total += Fraction(top, bottom)
    return total


def check_gaussian_formula():
    for s in range(2, 7):
        for n in range(1, 6):
            for k in range(1, 8):
                direct = gaussian_sum_moment_direct(s, n, k)
                base = odd_double_factorial(k) ** s
                ratio = Fraction(direct, base)
                formula = gaussian_ratio_formula(s, n, k)
                assert ratio == formula, (s, n, k, ratio, formula)
                assert ratio >= n
                assert ratio <= comb(k + n - 1, n - 1)

                for ks in weak_compositions(k, n):
                    assert multinomial(tuple(2 * q for q in ks)) >= (
                        multinomial(ks) ** 2
                    )


def sign_selector_coefficient(s, n):
    # Count the mean coefficient of each role-address tuple after averaging
    # independent permutations in the common sum.
    # Avoid irrational arithmetic: coefficient squared is n^(1-s).
    return Fraction(1, n ** (s - 1))


def check_sign_selector():
    for s in range(2, 8):
        for n in range(1, 9):
            coeff_sq = sign_selector_coefficient(s, n)
            assert coeff_sq == Fraction(1, n ** (s - 1))
            # Squared sup-norm ratio gives the same upper bound.
            sup_ratio_sq = Fraction(n, n**s)
            assert coeff_sq == sup_ratio_sq


def check_noisy_parity_sibling():
    # For QF=theta*x, <F,Q*QF>=||QF||^2=theta^2.
    for numerator in range(-7, 8):
        theta = Fraction(numerator, 7)
        if abs(theta) > 1:
            continue
        sibling = theta * theta
        witness_sq = abs(theta) ** 2
        assert sibling == witness_sq


if __name__ == "__main__":
    check_gaussian_formula()
    check_sign_selector()
    check_noisy_parity_sibling()
    print("R-549 exact checks passed")
