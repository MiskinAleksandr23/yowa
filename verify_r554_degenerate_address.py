#!/usr/bin/env python3
"""Exact finite checks for R-554.

Only integer and rational arithmetic is used.  The checks cover the
distinct-address moment formula, the bounded selector, the quadratic
Gaussian coefficient, Hermite graph moments, the one-block contraction,
and the degree-four Wick/Appell leakage.
"""

from fractions import Fraction
from itertools import combinations, product
from math import comb, factorial, log


def gaussian_moment(n):
    if n % 2:
        return 0
    ans = 1
    for j in range(1, n // 2 + 1):
        ans *= 2 * j - 1
    return ans


def incidence_raw_moment(n, k, s, p):
    """E(sum_{|S|=k} prod_{a,w in S} g_aw)^p."""
    subsets = tuple(combinations(range(n), k))
    total = 0
    for chosen in product(subsets, repeat=p):
        degrees = [0] * n
        for subset in chosen:
            for w in subset:
                degrees[w] += 1
        term = 1
        for degree in degrees:
            term *= gaussian_moment(degree) ** s
        total += term
    return total


def check_incidence_formula():
    for n in range(2, 6):
        for k in range(1, min(3, n) + 1):
            m = comb(n, k)
            for s in range(2, 5):
                for p in (2, 4):
                    raw = incidence_raw_moment(n, k, s, p)
                    diagonal = m * gaussian_moment(p) ** (k * s)
                    assert raw >= diagonal
                assert incidence_raw_moment(n, k, s, 2) == m


def check_quadratic_closed_moments():
    for n in range(2, 8):
        m = comb(n, 2)
        for s in range(2, 7):
            raw3 = incidence_raw_moment(n, 2, s, 3)
            assert raw3 == 6 * comb(n, 3)
            raw4 = incidence_raw_moment(n, 2, s, 4)
            closed4 = (
                m * 9**s
                + 18 * 3**s * comb(n, 3)
                + 90 * comb(n, 4)
            )
            assert raw4 == closed4

        one_role_raw4 = incidence_raw_moment(n, 2, 1, 4)
        assert one_role_raw4 == (
            9 * m + 54 * comb(n, 3) + 90 * comb(n, 4)
        )


def check_selector():
    for n in range(2, 10):
        for k in range(1, n + 1):
            m = comb(n, k)
            for s in range(2, 8):
                # Coefficient squared, avoiding square roots.
                selector_sq = Fraction(1, m ** (s - 1))
                sup_ratio_sq = Fraction(m, m**s)
                assert selector_sq == sup_ratio_sq


def quadratic_support_value(ell, s):
    return Fraction(comb(ell, 2), ell**s)


def check_quadratic_gaussian_optimum():
    for n in range(2, 30):
        m = comb(n, 2)
        for s in range(2, 10):
            values = [quadratic_support_value(ell, s) for ell in range(2, n + 1)]
            best = max(values)
            if s == 2:
                assert best == Fraction(m, n * n)
            else:
                assert best == Fraction(1, 2**s)

            # c_*^2 = N^(2s) L^2 / M^(s+1).
            c_sq = Fraction(n ** (2 * s), m ** (s + 1)) * best * best
            if n == 3 and s == 2:
                assert c_sq == Fraction(1, 3)
            if n == 3 and s == 3:
                assert c_sq == Fraction(9, 64)  # c_*=3/8.


def regular_multigraph_weights(p, k):
    """Sum prod_{i<j} 1/n_ij! over loopless k-regular multigraphs."""
    edges = tuple(combinations(range(p), 2))
    degrees = [0] * p
    total = Fraction(0, 1)

    def visit(edge_index, denominator):
        nonlocal total
        if edge_index == len(edges):
            if all(value == k for value in degrees):
                total += Fraction(1, denominator)
            return
        i, j = edges[edge_index]
        maximum = min(k - degrees[i], k - degrees[j])
        for multiplicity in range(maximum + 1):
            degrees[i] += multiplicity
            degrees[j] += multiplicity
            visit(edge_index + 1, denominator * factorial(multiplicity))
            degrees[i] -= multiplicity
            degrees[j] -= multiplicity

    visit(0, 1)
    return total


def hermite_normalized_moment(k, p):
    """E|H_k(g)/sqrt(k!)|^p for even p."""
    assert p % 2 == 0
    return Fraction(factorial(k) ** (p // 2), 1) * regular_multigraph_weights(p, k)


def check_hermite_moments_and_block_contraction():
    for p in (4, 6):
        mu_p = gaussian_moment(p)
        for k in range(1, 6 if p == 4 else 4):
            a_p = hermite_normalized_moment(k, p)
            # (a_k ||W_k||_p)^p <= ||prod_{i<=k}g_i||_p^p,
            # where a_k^2=k!/k^k.
            lhs = Fraction(factorial(k), k**k) ** (p // 2) * a_p
            rhs = Fraction(mu_p**k, 1)
            assert lhs <= rhs
            # Hypercontractivity, also checked exactly after taking pth powers.
            assert a_p <= (p - 1) ** (k * p // 2)


def check_squarefree_wick_coefficient():
    for n in range(2, 12):
        for k in range(1, n + 1):
            m = comb(n, k)
            # Squared L2 coefficient of C in the squarefree sector of
            # B^{diamond k}: (k! N^{-k/2} sqrt(M))^2.
            coefficient_sq = Fraction(factorial(k) ** 2 * m, n**k)
            assert coefficient_sq > 0
            # One-role correlation between e_k/sqrt(M) and H_k(S)/sqrt(k!).
            correlation_sq = Fraction(factorial(k) * m, n**k)
            falling = 1
            for j in range(k):
                falling *= n - j
            assert correlation_sq == Fraction(falling, n**k)


def check_h4_leakage():
    for n in range(2, 10):
        for s in range(2, 8):
            variance_v = Fraction(n - 1, n)
            fourth_v = Fraction(
                (n - 1) * 3**s + 3 * (n - 1) * (n - 2), n * n
            )
            direct = {
                4: Fraction(1, n * n),
                2: 6 * Fraction(1, n) * variance_v - 6 * Fraction(1, n),
                0: fourth_v - 6 * variance_v + 3,
            }
            kappa4 = 3**s - 3
            claimed = {
                4: Fraction(1, n * n),
                2: Fraction(-6, n * n),
                0: Fraction(3 + kappa4 * (n - 1), n * n),
            }
            assert direct == claimed


def print_growing_order_constants():
    for p in (4, 6):
        m_log = log(gaussian_moment(p)) / p
        depth_constant = 2 * p * m_log / (p - 2)
        response_constant = p * m_log / (p - 2) + 0.5
        target_constant = 0.5 * log(p - 1)
        assert response_constant > target_constant
        print(
            "p", p,
            "depth", f"{depth_constant:.12f}",
            "response", f"{response_constant:.12f}",
            "target", f"{target_constant:.12f}",
        )


def main():
    check_incidence_formula()
    check_quadratic_closed_moments()
    check_selector()
    check_quadratic_gaussian_optimum()
    check_hermite_moments_and_block_contraction()
    check_squarefree_wick_coefficient()
    check_h4_leakage()
    print_growing_order_constants()
    print("R-554 exact finite checks: PASS")


if __name__ == "__main__":
    main()
