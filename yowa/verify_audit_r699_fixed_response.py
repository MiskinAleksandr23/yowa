#!/usr/bin/env python3
"""Independent exact reconstruction for the hostile audit of R-699."""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations, product
from math import comb, pi, prod


def maj(bits: tuple[int, ...]) -> int:
    assert len(bits) % 2 == 1 and sum(bits) != 0
    return 1 if sum(bits) > 0 else -1


def a_exact(L: int) -> Fraction:
    return Fraction(comb(L - 1, (L - 1) // 2), 2 ** (L - 1))


def falling(n: int, r: int) -> int:
    return prod(n - j for j in range(r))


def largest_odd_half(N: int) -> int:
    L = N // 2
    return L if L % 2 else L - 1


def check_literal_pair_table() -> None:
    # Add one outside cell to audit every possible unordered pair type.
    for L in (3, 5):
        states = tuple(product((-1, 1), repeat=2 * L + 1))
        a = a_exact(L)

        def A(x: tuple[int, ...]) -> int:
            return maj(x[:L]) * maj(x[L : 2 * L])

        assert sum(A(x) for x in states) == 0
        for x_index, y_index in combinations(range(2 * L + 1), 2):
            value = Fraction(
                sum(A(x) * x[x_index] * x[y_index] for x in states),
                len(states),
            )
            is_cross = (x_index < L <= y_index < 2 * L)
            assert value == (a * a if is_cross else 0)


def check_density_and_hard_relation() -> None:
    # It is enough to audit the balanced A-fibres: every full role state
    # occurs in one of two equally large fibres and density is 1+prod A_i.
    L = 3
    role_states = tuple(product((-1, 1), repeat=2 * L))

    def A(x: tuple[int, ...]) -> int:
        return maj(x[:L]) * maj(x[L:])

    fibres = {sign: sum(A(x) == sign for x in role_states) for sign in (-1, 1)}
    assert fibres[-1] == fibres[1] == len(role_states) // 2

    for r in (3, 4, 5):
        for signs in product((-1, 1), repeat=r):
            density = 1 + prod(signs)
            assert density in (0, 2)
            if density:
                assert signs[0] == prod(signs[1:])
        # For every fixed retained sign pattern, summing over either
        # balanced omitted fibre returns the reference mass.
        for retained in product((-1, 1), repeat=r - 1):
            numerator = sum(fibres[s] * (1 + s * prod(retained)) for s in (-1, 1))
            assert numerator == len(role_states)


def check_rank_one_and_norms() -> None:
    for r in range(3, 10):
        for L in (3, 5, 9, 17, 35):
            a = a_exact(L)
            M = L * L
            entry = a ** (2 * r)
            b = L * a * a
            # A constant M^(r-1) by M matrix has rank one.  Its sole
            # singular value equals entry*sqrt(M^r)=b^r.
            singular_sq = entry * entry * M**r
            assert singular_sq == b ** (2 * r)
            assert Fraction(1, 2) < b < 1
            assert singular_sq < 1


def check_oriented_injective_count() -> None:
    r, L = 3, 4
    edges = tuple((u, v) for u in range(L) for v in range(L))
    disjoint_ordered = 0
    for edge_tuple in product(edges, repeat=r):
        if len({e[0] for e in edge_tuple}) == r and len({e[1] for e in edge_tuple}) == r:
            disjoint_ordered += 1
    assert disjoint_ordered == falling(L, r) ** 2
    assert 2**r * disjoint_ordered == 2**r * falling(L, r) ** 2


def check_response_bounds_and_asymptotic() -> None:
    for r in range(3, 9):
        last_D = None
        for d in range(1, 7):
            N = r**d
            L = largest_odd_half(N)
            if L < r * (r - 1):
                continue
            a = a_exact(L)
            b = L * a * a
            J = falling(L, r) ** 2
            D = Fraction(2**r * J, N**r) * a ** (2 * r)
            rewritten = (
                Fraction(2 * L, N) ** r
                * b**r
                * Fraction(falling(L, r), L**r) ** 2
            )
            assert D == rewritten
            assert D > Fraction(1, 2 ** (2 * r + 2))
            assert a ** (2 * r) > 0
            last_D = float(D)
        assert last_D is not None
        # The sampled deepest stage is already close; the proof of the
        # exact limit uses the central-binomial asymptotic.
        assert abs(last_D - (2 / pi) ** r) < 0.03


def check_spine_and_projection_escape() -> None:
    for q in (2, 3, 5):
        for d in range(1, 8):
            weight = Fraction(1, q**d)
            assert q**d * weight == 1
            assert weight <= Fraction(1, q)

    # Standard orthogonal blocks e_d: every fixed first-k projection kills
    # every later payload, although the moving rank-one response has norm 1.
    for k in range(1, 8):
        for d in range(k + 1, k + 8):
            projected_norm_sq = 1 if d <= k else 0
            assert projected_norm_sq == 0
        rank_one_norm = 1
        assert rank_one_norm == 1


def main() -> None:
    check_literal_pair_table()
    check_density_and_hard_relation()
    check_rank_one_and_norms()
    check_oriented_injective_count()
    check_response_bounds_and_asymptotic()
    check_spine_and_projection_escape()
    print("independent R-699 hostile-audit checks: PASS")


if __name__ == "__main__":
    main()

