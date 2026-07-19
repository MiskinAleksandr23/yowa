#!/usr/bin/env python3
"""Exact checks for R-699's diffuse-spine and majority-pair compiler."""

from fractions import Fraction
from itertools import product
from math import comb, prod


def majority(word):
    total = sum(word)
    assert total != 0
    return 1 if total > 0 else -1


def majority_correlation(L):
    assert L % 2 == 1
    return Fraction(comb(L - 1, (L - 1) // 2), 2 ** (L - 1))


# Exact majority/cross-edge Fourier coefficients for small odd blocks.
for L in (3, 5, 7):
    words = tuple(product((-1, 1), repeat=L))
    a = majority_correlation(L)
    assert Fraction(sum(majority(word) for word in words), len(words)) == 0
    for coordinate in range(L):
        empirical = Fraction(
            sum(majority(word) * word[coordinate] for word in words), len(words)
        )
        assert empirical == a
    b = L * a * a
    assert Fraction(1, 2) < b < 1


# Exhaustive honest-cell construction for L=3.  Each role state consists of
# two independent three-cell blocks U,V, and A=Maj(U)Maj(V).
L = 3
block_words = tuple(product((-1, 1), repeat=L))
omega = tuple((u, v) for u in block_words for v in block_words)


def A_small(point):
    u, v = point
    return majority(u) * majority(v)


assert sum(A_small(point) for point in omega) == 0
a = majority_correlation(L)
for u_index in range(L):
    for v_index in range(L):
        coefficient = Fraction(
            sum(
                A_small(point) * point[0][u_index] * point[1][v_index]
                for point in omega
            ),
            len(omega),
        )
        assert coefficient == a * a


# Exact positivity, hard support, normalization, and every maximal proper
# marginal at r=3.  Summing over the omitted role uses sum A=0; the loop
# checks the finite identity for every state of the other two roles without
# constructing the unnecessarily large full joint table.
r = 3
assert sum(A_small(point) for point in omega) == 0
for signs in product((-1, 1), repeat=r):
    density = 1 + prod(signs)
    assert density in (0, 2)
    if density:
        assert signs[0] == signs[1] * signs[2]

for state_1, state_2 in product(omega, repeat=2):
    marginal_numerator = sum(
        1 + A_small(state_0) * A_small(state_1) * A_small(state_2)
        for state_0 in omega
    )
    assert marginal_numerator == len(omega)

# Symmetry of the density makes the same identity valid for every omitted
# role, and the total mass is the sum of any one maximal marginal.
assert Fraction(
    len(omega) ** (r - 1) * len(omega), len(omega) ** r
) == 1


# The literal K_{L,L} pair coefficient matrix has M^r entries a_L^(2r).
# It is rank one, so its squared HS norm and squared operator norm both are
# (L*a_L^2)^(2r), at most one by Bessel.
for arity in range(3, 9):
    for L in (3, 5, 9, 17, 33):
        a = majority_correlation(L)
        M = L * L
        entry = a ** (2 * arity)
        squared_hs = M**arity * entry * entry
        b = L * a * a
        assert squared_hs == b ** (2 * arity)
        assert 0 < b < 1
        assert squared_hs < 1


def falling(n, k):
    return prod(range(n - k + 1, n + 1))


def largest_odd_at_most_half(N):
    L = N // 2
    if L % 2 == 0:
        L -= 1
    assert L % 2 == 1
    assert 2 * L <= N
    if N >= 8:
        assert L > Fraction(N, 4)
    return L


# Exact K_{L,L} disjoint-edge count and normalized aggregate.  Once
# L>=r(r-1), the rational lower bound in the report is strict.
for arity in range(3, 9):
    checked = 0
    for depth in range(1, 5):
        N = arity**depth
        L = largest_odd_at_most_half(N)
        if L < arity * (arity - 1):
            continue
        a = majority_correlation(L)
        b = L * a * a
        J = falling(L, arity) ** 2
        coefficient = a ** (2 * arity)
        D = Fraction(2**arity * J, N**arity) * coefficient
        product_factor = Fraction(falling(L, arity), L**arity)
        assert D == Fraction(2 * L, N) ** arity * b**arity * product_factor**2
        assert product_factor >= Fraction(1, 2)
        assert b > Fraction(1, 2)
        assert Fraction(2 * L, N) > Fraction(1, 2)
        assert D > Fraction(1, 2 ** (2 * arity + 2))
        checked += 1
    assert checked >= 2


# Every individual physical pair coefficient tends to zero on sampled
# depths, while the aggregate has a depth-independent positive lower bound.
for arity in range(3, 9):
    coefficients = []
    for depth in range(2, 5):
        N = arity**depth
        L = largest_odd_at_most_half(N)
        a = majority_correlation(L)
        coefficients.append(a ** (2 * arity))
    assert all(x > y for x, y in zip(coefficients, coefficients[1:]))


# Fair q-ary tree: projective consistency, unit hard aggregate, and
# vanishing largest leaf mass.
for q in (2, 3, 5):
    previous_max = Fraction(1)
    for depth in range(1, 8):
        weights = [Fraction(1, q**depth)] * (q**depth)
        assert sum(weights) == 1
        assert max(weights) == Fraction(1, q**depth)
        assert max(weights) < previous_max
        previous_max = max(weights)


print("R-699 exact checks passed")
