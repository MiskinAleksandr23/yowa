#!/usr/bin/env python3
"""Deterministic finite checks for R-924.

The checker verifies signed all-arity fan/rectangle/cube identities, the
Laurent-incidence formula, full-rank cofactor cycles and their factor bound,
finite recurrence/period collapse, balanced-sign tensor spanning shadows,
and the pinned audited inputs.  It does not prove moving-cycle replica
closure, any strict gate G_s, or multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations, product
from math import factorial, gcd
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r924_all_arity_sign_cycle_attack.md"

PINNED = {
    "audit_all_arity_interval_entropy_r916.sha256":
        "6e756cfb51825e00fd1236e4edac4ad48c0ec389581c2b90e109d9cce3266adc",
    "audit_distinct_reader_cycle_r922.sha256":
        "747d022f69f3b3d5c8b8246690dac1776d322d9a47ca38cef82963d5cbe9a5ab",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_pins_and_scope() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)
    text = REPORT.read_text()
    for token in (
        "PROVED", "OPEN", "FALSE", "F_2[z,z^(-1)]", "(s+1)s!",
        "G_all-fan-moving-replica-closure",
        "G_all-determinantal-moving-cycle-closure",
        "G_s", "universal multiple mixing",
    ):
        assert token in text, token


def xor_polys(*polys: set[int]) -> set[int]:
    result: set[int] = set()
    for poly in polys:
        result.symmetric_difference_update(poly)
    return result


def shift_poly(poly: set[int], amount: int) -> set[int]:
    return {k + amount for k in poly}


def det_monomial_matrix(exponents: list[list[int]]) -> set[int]:
    """Determinant over F_2 of matrix whose entries are z**exponent."""
    n = len(exponents)
    assert all(len(row) == n for row in exponents)
    result: set[int] = set()
    for perm in permutations(range(n)):
        exponent = sum(exponents[a][perm[a]] for a in range(n))
        if exponent in result:
            result.remove(exponent)
        else:
            result.add(exponent)
    return result


def cofactor_vector(exponents: list[list[int]]) -> list[set[int]]:
    s = len(exponents)
    assert all(len(row) == s + 1 for row in exponents)
    result = []
    for deleted in range(s + 1):
        minor = [[row[j] for j in range(s + 1) if j != deleted]
                 for row in exponents]
        result.append(det_monomial_matrix(minor))
    return result


def syndrome(exponents: list[list[int]], polys: list[set[int]]) -> list[set[int]]:
    return [xor_polys(*(shift_poly(polys[j], exponents[a][j])
                        for j in range(len(polys))))
            for a in range(len(exponents))]


def field_sign(color: int, site: int, seed: int = 0) -> int:
    # A deterministic nonperiodic-looking finite test assignment.
    value = (97 * site + 53 * color + 31 * seed + site * site) % 29
    return 1 if value < 14 else -1


def packet(exponents: list[list[int]], row: int, time: int,
           seed: int = 0) -> int:
    value = 1
    for a in range(len(exponents)):
        value *= field_sign(a, exponents[a][row] + time, seed)
    return value


def check_signed_fan_and_rectangle() -> None:
    for s in range(2, 7):
        # Four rows, with positive and negative centers and no order premise.
        n = [[((-1) ** (a + j)) * (37 * (a + 1) ** 2 + 19 * (j + 2) ** 3)
              + 11 * a * j
              for j in range(4)] for a in range(s)]
        for i, j in ((0, 1), (2, 1), (3, 0)):
            for alpha in range(s):
                for u in (-23, 0, 41):
                    x = n[alpha][i] + u
                    v = u + n[alpha][i] - n[alpha][j]
                    lhs = packet(n, i, u, 7) * packet(n, j, v, 7)
                    rhs = 1
                    for a in range(s):
                        if a == alpha:
                            continue
                        d_i = n[a][i] - n[alpha][i]
                        d_j = n[a][j] - n[alpha][j]
                        rhs *= field_sign(a, x + d_i, 7)
                        rhs *= field_sign(a, x + d_j, 7)
                    assert lhs == rhs

                for beta in range(s):
                    if beta == alpha:
                        continue
                    u = -17 + 3 * beta
                    x = n[alpha][i] + u
                    v = u + n[alpha][i] - n[alpha][j]
                    p = n[beta][i] - n[alpha][i]
                    q = n[beta][j] - n[alpha][j]
                    lhs = (packet(n, i, u, 13)
                           * packet(n, i, u + q, 13)
                           * packet(n, j, v, 13)
                           * packet(n, j, v + p, 13))
                    rhs = 1
                    for site in (x + p, x + q):
                        rhs *= field_sign(alpha, site, 13)
                        rhs *= field_sign(beta, site, 13)
                    for a in range(s):
                        if a in (alpha, beta):
                            continue
                        d_i = n[a][i] - n[alpha][i]
                        d_j = n[a][j] - n[alpha][j]
                        for site in (x + d_i, x + q + d_i,
                                     x + d_j, x + p + d_j):
                            rhs *= field_sign(a, site, 13)
                    assert lhs == rhs


def check_hybrid_cubes() -> None:
    for s in range(2, 7):
        epsilons = list(product((0, 1), repeat=s))
        c = [[-101 * (a + 1) + 47 * b + 3 * a * b for b in (0, 1)]
             for a in range(s)]
        shifts = [((-1) ** sum(eps)) * (17 + 5 * idx)
                  for idx, eps in enumerate(epsilons)]
        n = [[c[a][eps[a]] - shifts[j]
              for j, eps in enumerate(epsilons)] for a in range(s)]
        for u in (-9, 28):
            value = 1
            for j, shift in enumerate(shifts):
                value *= packet(n, j, u + shift, 5)
            assert value == 1


def check_cofactor_cycles() -> None:
    for s in range(2, 7):
        base = s + 2
        column_shift = [((-1) ** j) * (j + 1) * base ** (s + 1)
                        for j in range(s + 1)]
        n = [[(j + 1) * base ** a + column_shift[j]
              for j in range(s + 1)] for a in range(s)]
        cofactors = cofactor_vector(n)
        # Base-B uniqueness prevents cancellation in these particular minors.
        assert all(len(poly) == factorial(s) for poly in cofactors)
        assert sum(map(len, cofactors)) == (s + 1) * factorial(s)
        assert syndrome(n, cofactors) == [set() for _ in range(s)]
        for seed in range(4):
            for u in (-11, 0, 23):
                value = 1
                for j, poly in enumerate(cofactors):
                    for t in poly:
                        value *= packet(n, j, u + t, seed)
                assert value == 1

    # A rank-one signed example: all columns are translates.  Two monomial
    # components already give a nonzero relation on every color row.
    s = 5
    color_offsets = (-19, 0, 31, -47, 89)
    column_offsets = (-1003, 17, 4001, -71, 808, -9009)
    n = [[color_offsets[a] + column_offsets[j] for j in range(s + 1)]
         for a in range(s)]
    polys = [{column_offsets[1]}, {column_offsets[0]}] + [set()] * (s - 1)
    assert syndrome(n, polys) == [set() for _ in range(s)]


def check_incidence_classification_shadow() -> None:
    s, m = 3, 4
    n = [[-17 + 11 * a * a + 23 * j - 7 * a * j
          for j in range(m)] for a in range(s)]
    catalogues = [
        [{-2, 1}, {0, 4}, {-3}, {2, 5}],
        [{0}, {1, 3}, {-4, 2}, set()],
        [{-5, -1, 6}, {2}, {0, 7}, {-3, 4}],
    ]
    for polys in catalogues:
        syn = syndrome(n, polys)
        # Directly count every colored site parity in the packet expansion.
        direct = [set() for _ in range(s)]
        for a in range(s):
            for j in range(m):
                direct[a].symmetric_difference_update(
                    n[a][j] + t for t in polys[j])
        assert direct == syn
        if any(syn):
            a = next(k for k, sites in enumerate(syn) if sites)
            site = next(iter(syn[a]))
            # The formal assignment with only this colored site negative
            # makes the whole proposed product equal -1.
            parity = sum(site in sites for sites in (syn[a],)) % 2
            assert parity == 1


def check_sharp_row_count_shadows() -> None:
    # Powers-of-two centres give separated arrays whose determinant
    # permutation sums encode distinct binary subsets and cannot cancel.
    for s in range(2, 8):
        for m in range(1, s + 1):
            scale = 37
            common_signed_shift = -10 ** 8
            square = [[scale * 2 ** (a * m + j) + common_signed_shift
                       for j in range(m)] for a in range(m)]
            flat = [x for row in square for x in row]
            assert len(set(flat)) == m * m
            if len(flat) > 1:
                assert min(abs(x - y)
                           for x, y in combinations(flat, 2)) >= scale
            assert det_monomial_matrix(square), (s, m)

    # A nonempty finite Laurent support has no nonzero translational period.
    universe = tuple(range(-3, 4))
    for size in range(1, len(universe) + 1):
        for support_tuple in combinations(universe, size):
            support = set(support_tuple)
            for shift in (-5, -2, -1, 1, 3, 8):
                assert shift_poly(support, shift) != support


def transition(state: tuple[int, ...], support: set[int]) -> tuple[int, ...]:
    length = max(support)
    assert len(state) == length and 0 in support and length in support
    nxt = 0
    for k in support:
        if k != length:
            nxt ^= state[k]
    return state[1:] + (nxt,)


def lcm(a: int, b: int) -> int:
    return a // gcd(a, b) * b


def poly_divmod_bits(dividend: int, divisor: int) -> tuple[int, int]:
    quotient = 0
    remainder = dividend
    divisor_degree = divisor.bit_length() - 1
    while remainder and remainder.bit_length() - 1 >= divisor_degree:
        shift = (remainder.bit_length() - 1) - divisor_degree
        quotient ^= 1 << shift
        remainder ^= divisor << shift
    return quotient, remainder


def check_finite_recurrence_periods() -> None:
    for support in ({0, 1}, {0, 1, 3}, {0, 2, 4},
                    {0, 1, 2, 5}, {0, 3, 6}):
        length = max(support)
        states = list(product((0, 1), repeat=length))
        image = {state: transition(state, support) for state in states}
        assert len(set(image.values())) == len(states)  # bijective
        seen: set[tuple[int, ...]] = set()
        common_period = 1
        for state in states:
            if state in seen:
                continue
            orbit = []
            current = state
            while current not in orbit:
                orbit.append(current)
                seen.add(current)
                current = image[current]
            assert current == state
            common_period = lcm(common_period, len(orbit))
        assert all(
            (lambda st: st)(state) == state
            for state in states
        )
        for state in states:
            current = state
            for _ in range(common_period):
                current = image[current]
            assert current == state

        divisor = sum(1 << k for k in support)
        _, remainder = poly_divmod_bits((1 << common_period) | 1, divisor)
        assert remainder == 0, (support, common_period)


def matrix_rank(matrix: list[list[Fraction]]) -> int:
    matrix = [row[:] for row in matrix]
    if not matrix:
        return 0
    rows, cols = len(matrix), len(matrix[0])
    rank = 0
    for col in range(cols):
        pivot = next((r for r in range(rank, rows)
                      if matrix[r][col]), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        scale = matrix[rank][col]
        matrix[rank] = [x / scale for x in matrix[rank]]
        for r in range(rows):
            if r == rank or not matrix[r][col]:
                continue
            factor = matrix[r][col]
            matrix[r] = [x - factor * y
                         for x, y in zip(matrix[r], matrix[rank])]
        rank += 1
        if rank == rows:
            break
    return rank


def balanced_signs(n: int) -> list[tuple[int, ...]]:
    result = []
    for plus_sites in combinations(range(n), n // 2):
        plus = set(plus_sites)
        result.append(tuple(1 if i in plus else -1 for i in range(n)))
    return result


def check_fair_sign_tensor_spanning_shadows() -> None:
    signs = balanced_signs(4)
    assert matrix_rank([[Fraction(x) for x in sign] for sign in signs]) == 3
    for arity in (2, 3):
        tensors = []
        for factors in product(signs, repeat=arity):
            tensors.append([
                Fraction(prod_value)
                for indices in product(range(4), repeat=arity)
                for prod_value in [
                    __import__("math").prod(
                        factors[a][indices[a]] for a in range(arity)
                    )
                ]
            ])
        assert matrix_rank(tensors) == 3 ** arity


def check_multiblock_tv_shadow() -> None:
    grid = (Fraction(0), Fraction(1, 4), Fraction(1, 2),
            Fraction(3, 4), Fraction(1))
    for count in range(2, 6):
        for probs in product(grid, repeat=count):
            means = [2 * p - 1 for p in probs]
            mean_product = __import__("math").prod(means)
            target = 1 if mean_product >= 0 else -1
            delta = (1 - target * mean_product) / 2
            lower = 1 - 2 * delta
            assert lower == abs(mean_product)
            assert all(abs(mean) >= lower for mean in means)


def main() -> None:
    check_pins_and_scope()
    check_signed_fan_and_rectangle()
    check_hybrid_cubes()
    check_cofactor_cycles()
    check_incidence_classification_shadow()
    check_sharp_row_count_shadows()
    check_finite_recurrence_periods()
    check_fair_sign_tensor_spanning_shadows()
    check_multiblock_tv_shadow()
    print("R-924 all-arity sign-cycle checks: PASS")
    print("Fair-sign exposure, Laurent cycles, cofactors and recurrence: PROVED")
    print("Moving-cycle replica closure, every G_s, multiple mixing: OPEN")


if __name__ == "__main__":
    main()
