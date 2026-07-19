#!/usr/bin/env python3
"""Exact finite checks for R-557 simultaneous alignment instruments."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import factorial, log, sqrt


def odd_double_factorial(two_h: int) -> int:
    if two_h == 0:
        return 1
    out = 1
    for j in range(1, two_h, 2):
        out *= j
    return out


def weak_compositions(total: int, length: int):
    if length == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for tail in weak_compositions(total - first, length - 1):
            yield (first,) + tail


def multinomial(total: int, parts: tuple[int, ...]) -> int:
    out = factorial(total)
    for part in parts:
        out //= factorial(part)
    return out


def gaussian_square_moment(n: int, s: int, q: int) -> Fraction:
    total = 0
    for hs in weak_compositions(q, n):
        term = multinomial(q, hs)
        for h in hs:
            term *= odd_double_factorial(2 * h) ** s
        total += term
    return Fraction(total, n**q)


def gaussian_source_moment(n: int, s: int, q: int) -> Fraction:
    total = 0
    for hs in weak_compositions(q, n):
        even_parts = tuple(2 * h for h in hs)
        term = multinomial(2 * q, even_parts)
        for h in hs:
            term *= odd_double_factorial(2 * h) ** s
        total += term
    return Fraction(total, n**q)


def check_gaussian_family() -> None:
    for n in (2, 3, 4):
        raw_energy = n * Fraction(1, n)
        cp_energy = Fraction(1, n) * raw_energy
        assert raw_energy == 1
        assert cp_energy == Fraction(1, n)

        for s in (2, 3, 4):
            for q in range(1, 7):
                square = gaussian_square_moment(n, s, q)
                target = odd_double_factorial(2 * q) ** s
                repeated = Fraction(n * target, n**q)
                assert square >= repeated

    n, s, q = 3, 3, 24
    source = gaussian_source_moment(n, s, q)
    target = odd_double_factorial(2 * q) ** s
    ratio = (float(source / target)) ** (1.0 / (2 * q))
    limit = n ** -0.5
    assert ratio > limit and abs(ratio - limit) < 0.08
    print(
        "Gaussian scalar tail",
        f"finite={ratio:.12f}",
        f"limit={limit:.12f}",
    )

    # Raw column, sharp cb normalization, unit-row return for N=4.
    n = 4
    c = Fraction(1, 2)
    column_normalization = Fraction(1, 2)
    unit_row_entry = Fraction(1, 2)
    returned = n * c * column_normalization * unit_row_entry
    assert returned == c


def matching_partition(n: int, s: int):
    groups = defaultdict(list)
    for edge in product(range(n), repeat=s):
        difference = tuple((edge[j] - edge[0]) % n for j in range(1, s))
        groups[difference].append(edge)
    return groups


def check_matching_family() -> None:
    n, s = 4, 3
    groups = matching_partition(n, s)
    ell = n ** (s - 1)
    assert len(groups) == ell
    all_edges = set()
    for edges in groups.values():
        assert len(edges) == n
        assert not (all_edges & set(edges))
        all_edges.update(edges)
    assert len(all_edges) == n**s

    b_edge = Fraction(1, 2)  # N^{-1/2}
    coherent_weight = Fraction(1, 4)  # L^{-1/2}
    d_edge = Fraction(1, 8)  # N^{-s/2}
    assert coherent_weight * b_edge == d_edge

    beta = coherent_weight
    column_normalization = Fraction(1, 4)
    unit_row_entry = Fraction(1, 4)
    scalar_edge = unit_row_entry * column_normalization * b_edge
    assert scalar_edge == beta * d_edge

    # Edge conditional projection has one coefficient on its matching and
    # zero on all other matching sums.
    selected_edge = (0, 1, 3)
    selected_difference = tuple(
        (selected_edge[j] - selected_edge[0]) % n for j in range(1, s)
    )
    for difference, edges in groups.items():
        coefficient = b_edge if selected_edge in edges else Fraction(0)
        assert (coefficient != 0) == (difference == selected_difference)


def check_rayleigh_energy() -> None:
    # Hilbert-space coefficient test: take a positive contraction diagonal
    # in the D_m basis and x=(1,1,1,1)/2.  This first test is not asserting
    # that every such diagonal contraction is a Markov operator.
    lambdas = (Fraction(0), Fraction(1, 4), Fraction(3, 4), Fraction(1))
    n = len(lambdas)
    a = sum(lambdas, Fraction(0)) / n
    bs = tuple(value / 2 for value in lambdas)
    energy = sum((value * value for value in bs), Fraction(0))
    assert a * a <= energy <= a
    uniform_return = sum(bs, Fraction(0)) / n
    assert uniform_return == a / 2  # a/sqrt(N)

    # Markov noise M_a=aI+(1-a)E is the sharp balanced endpoint.
    balanced_bs = (a / 2,) * n
    balanced_energy = sum((value * value for value in balanced_bs), Fraction(0))
    assert balanced_energy == a * a


def check_asymmetric_endpoint() -> None:
    n, s = 4, 3
    endpoint_product = 2 * 3 * 5
    b_sup = 2 * endpoint_product  # sqrt(N)
    d_sup = 8 * endpoint_product  # N^(s/2)
    beta = Fraction(1, 4)
    assert Fraction(b_sup, d_sup) == beta

    ell = n ** (s - 1)
    square_sup_sq = Fraction(1, ell) * ell * b_sup * b_sup
    assert square_sup_sq == b_sup * b_sup


def sign_from_bit(mask: int, index: int) -> int:
    return 1 if (mask >> index) & 1 else -1


def check_xor_projection() -> None:
    n, s = 4, 3
    sums = defaultdict(Fraction)
    counts = defaultdict(int)
    for mask in range(1 << (n * s)):
        roles = [
            [sign_from_bit(mask, j * n + u) for u in range(n)]
            for j in range(s)
        ]
        zeta = tuple(
            roles[0][u] * roles[1][u] * roles[2][u] for u in range(n)
        )
        b_value = Fraction(sum(zeta), 2)
        d_value = Fraction(1)
        for role in roles:
            d_value *= Fraction(sum(role), 2)
        sums[zeta] += d_value
        counts[zeta] += 1

        # Store the predicted value once; every parity fibre has it.
        predicted = Fraction(1, 4) * b_value
        assert predicted.denominator > 0

    assert len(sums) == 2**n
    for zeta, total in sums.items():
        conditional = total / counts[zeta]
        b_value = Fraction(sum(zeta), 2)
        assert conditional == Fraction(1, 4) * b_value


def main() -> None:
    check_gaussian_family()
    check_matching_family()
    check_rayleigh_energy()
    check_asymmetric_endpoint()
    check_xor_projection()
    print("R-557 simultaneous alignment checks: PASS")


if __name__ == "__main__":
    main()
