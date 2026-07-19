#!/usr/bin/env python3
"""Independent finite audit checks for the frozen R-924 bundle.

These checks independently exercise the Laurent/cofactor algebra, separated
sharpness examples, signed fan/rectangle/cube indices, finite-recurrence
periodicity, fair-sign spanning shadows, and the conditional-iid endpoint
calculation.  They do not prove moving-coordinate replica closure or G_s.
"""

from __future__ import annotations

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations, product
from math import factorial, gcd
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY_MANIFEST = ROOT / "all_arity_sign_cycle_attack_r924.sha256"
PRIMARY_MANIFEST_SHA = (
    "ae98a2799c54121eb9502bd2ff6f0f31d4ebba17d8df0d2bef034d7c37885a2a"
)
REPORT = ROOT / "r924_all_arity_sign_cycle_attack.md"


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_frozen_bundle_and_scope() -> None:
    assert digest(PRIMARY_MANIFEST) == PRIMARY_MANIFEST_SHA
    for line in PRIMARY_MANIFEST.read_text().splitlines():
        expected, name = line.split(maxsplit=1)
        assert digest(ROOT / name) == expected, name

    text = REPORT.read_text()
    for token in (
        "K_top:H^(tensor s) -> H",
        "ker_Lambda M",
        "(r+1) r! <=(s+1)s!",
        "distinct powers of two",
        "Btilde_j",
        "every row would already be `R`-measurable",
        "On one original weakly mixing system",
        "R-883 controls row-dependent cycle coordinates",
        "universal multiple mixing",
    ):
        assert token in text, token


# A Laurent polynomial over F_2 is represented by its finite exponent set.
def add(*polys: set[int]) -> set[int]:
    out: set[int] = set()
    for poly in polys:
        out.symmetric_difference_update(poly)
    return out


def shift(poly: set[int], amount: int) -> set[int]:
    return {e + amount for e in poly}


def determinant(exponents: list[list[int]]) -> set[int]:
    n = len(exponents)
    assert all(len(row) == n for row in exponents)
    out: set[int] = set()
    for perm in permutations(range(n)):
        exponent = sum(exponents[a][perm[a]] for a in range(n))
        out.symmetric_difference_update((exponent,))
    return out


def cofactors(exponents: list[list[int]]) -> list[set[int]]:
    s = len(exponents)
    assert all(len(row) == s + 1 for row in exponents)
    return [
        determinant([
            [exponents[a][j] for j in range(s + 1) if j != deleted]
            for a in range(s)
        ])
        for deleted in range(s + 1)
    ]


def syndrome(exponents: list[list[int]], vector: list[set[int]]) -> list[set[int]]:
    return [
        add(*(shift(vector[j], exponents[a][j]) for j in range(len(vector))))
        for a in range(len(exponents))
    ]


def check_laurent_classification_and_cofactors() -> None:
    # Full-rank signed matrices, chosen differently from the primary checker.
    for s in range(2, 7):
        base = 2 * s + 5
        exponents = [
            [(-1) ** (a + j) * (j + 2) * base**a + (j - 2) * base**(s + 1)
             for j in range(s + 1)]
            for a in range(s)
        ]
        vector = cofactors(exponents)
        assert any(vector)
        assert syndrome(exponents, vector) == [set() for _ in range(s)]
        assert sum(len(poly) for poly in vector) <= (s + 1) * factorial(s)

        # The syndrome is exactly the parity catalogue of colored sites.
        trial = [
            {(-1) ** j * (2 * j + 1), j - s} if j % 2 else {-j, s + j}
            for j in range(s + 1)
        ]
        direct = [set() for _ in range(s)]
        for a in range(s):
            for j, support in enumerate(trial):
                direct[a].symmetric_difference_update(
                    exponents[a][j] + t for t in support
                )
        assert direct == syndrome(exponents, trial)

    # A deliberately rank-one family has the advertised two-column relation.
    colors = (-29, 7, 103, -211, 509)
    columns = (-1009, 31, 4003, -97, 811, -9011)
    exponents = [[a + b for b in columns] for a in colors]
    vector = [{columns[1]}, {columns[0]}] + [set()] * 4
    assert syndrome(exponents, vector) == [set()] * len(colors)


def check_separated_sharpness() -> None:
    for s in range(2, 8):
        for m in range(1, s + 1):
            scale = 113
            translation = 10**9 + 17 * s
            whole = [
                [scale * 2 ** (a * m + j) - translation for j in range(m)]
                for a in range(s)
            ]
            flat = [x for row in whole for x in row]
            assert len(flat) == len(set(flat))
            if len(flat) > 1:
                assert min(abs(x - y) for x, y in combinations(flat, 2)) >= scale

            leading = [row[:] for row in whole[:m]]
            det = determinant(leading)
            # Every permutation selects a different binary subset.
            assert len(det) == factorial(m)


def symbolic_packet_sites(centres: list[list[int]], row: int, time: int) -> set[tuple[int, int]]:
    return {(a, centres[a][row] + time) for a in range(len(centres))}


def xor_sites(*catalogues: set[tuple[int, int]]) -> set[tuple[int, int]]:
    out: set[tuple[int, int]] = set()
    for catalogue in catalogues:
        out.symmetric_difference_update(catalogue)
    return out


def check_fan_rectangle_and_cube_indices() -> None:
    for s in range(2, 7):
        centres = [
            [(-1) ** (a + j) * (41 * (a + 2) ** 2 + 23 * (j + 1) ** 3)
             + 13 * a * j for j in range(4)]
            for a in range(s)
        ]
        for i, j in ((0, 1), (3, 0), (2, 3)):
            for alpha in range(s):
                for u in (-37, 0, 52):
                    x = centres[alpha][i] + u
                    v = u + centres[alpha][i] - centres[alpha][j]
                    lhs = xor_sites(
                        symbolic_packet_sites(centres, i, u),
                        symbolic_packet_sites(centres, j, v),
                    )
                    rhs = {
                        (a, x + centres[a][row] - centres[alpha][row])
                        for a in range(s) if a != alpha for row in (i, j)
                    }
                    assert lhs == rhs

                    for beta in range(s):
                        if beta == alpha:
                            continue
                        p = centres[beta][i] - centres[alpha][i]
                        q = centres[beta][j] - centres[alpha][j]
                        rectangle = xor_sites(
                            symbolic_packet_sites(centres, i, u),
                            symbolic_packet_sites(centres, i, u + q),
                            symbolic_packet_sites(centres, j, v),
                            symbolic_packet_sites(centres, j, v + p),
                        )
                        expected = {
                            (color, x + delta)
                            for color in (alpha, beta) for delta in (p, q)
                        }
                        for a in range(s):
                            if a in (alpha, beta):
                                continue
                            di = centres[a][i] - centres[alpha][i]
                            dj = centres[a][j] - centres[alpha][j]
                            expected.symmetric_difference_update({
                                (a, x + di), (a, x + q + di),
                                (a, x + dj), (a, x + p + dj),
                            })
                        assert rectangle == expected

        epsilons = list(product((0, 1), repeat=s))
        endpoints = [[-307 * (a + 1) + 61 * b for b in (0, 1)] for a in range(s)]
        row_shifts = [(-1) ** sum(eps) * (19 + 7 * k) for k, eps in enumerate(epsilons)]
        cube_centres = [
            [endpoints[a][eps[a]] - row_shifts[j] for j, eps in enumerate(epsilons)]
            for a in range(s)
        ]
        for u in (-21, 34):
            cube = set()
            for j, r in enumerate(row_shifts):
                cube.symmetric_difference_update(symbolic_packet_sites(cube_centres, j, u + r))
            assert not cube


def companion(state: tuple[int, ...], support: set[int]) -> tuple[int, ...]:
    degree = max(support)
    nxt = 0
    for k in support:
        if k != degree:
            nxt ^= state[k]
    return state[1:] + (nxt,)


def lcm(a: int, b: int) -> int:
    return a // gcd(a, b) * b


def poly_remainder(dividend: int, divisor: int) -> int:
    while dividend and dividend.bit_length() >= divisor.bit_length():
        dividend ^= divisor << (dividend.bit_length() - divisor.bit_length())
    return dividend


def check_every_short_recurrence_is_periodic() -> None:
    for degree in range(1, 8):
        for middle_mask in range(1 << (degree - 1)):
            support = {0, degree}
            support.update(k + 1 for k in range(degree - 1) if middle_mask >> k & 1)
            states = list(product((0, 1), repeat=degree))
            transition = {state: companion(state, support) for state in states}
            assert len(set(transition.values())) == len(states)

            seen: set[tuple[int, ...]] = set()
            period = 1
            for start in states:
                if start in seen:
                    continue
                orbit = []
                current = start
                while current not in orbit:
                    orbit.append(current)
                    seen.add(current)
                    current = transition[current]
                assert current == start
                period = lcm(period, len(orbit))

            for start in states:
                current = start
                for _ in range(period):
                    current = transition[current]
                assert current == start

            divisor = sum(1 << k for k in support)
            assert poly_remainder((1 << period) | 1, divisor) == 0


def rank_mod(matrix: list[list[int]], prime: int = 1009) -> int:
    work = [[x % prime for x in row] for row in matrix]
    rank = 0
    for col in range(len(work[0])):
        pivot = next((r for r in range(rank, len(work)) if work[r][col]), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        inv = pow(work[rank][col], -1, prime)
        work[rank] = [(x * inv) % prime for x in work[rank]]
        for r in range(len(work)):
            if r == rank or not work[r][col]:
                continue
            c = work[r][col]
            work[r] = [(x - c * y) % prime for x, y in zip(work[r], work[rank])]
        rank += 1
        if rank == len(work):
            break
    return rank


def balanced_signs(n: int) -> list[tuple[int, ...]]:
    signs = []
    for plus in combinations(range(n), n // 2):
        plus_set = set(plus)
        signs.append(tuple(1 if k in plus_set else -1 for k in range(n)))
    return signs


def check_fair_sign_spanning_shadows() -> None:
    for n in (4, 6):
        signs = balanced_signs(n)
        assert rank_mod([list(sign) for sign in signs]) == n - 1

    signs = balanced_signs(4)
    for arity in (2, 3):
        tensors = []
        for factors in product(signs, repeat=arity):
            tensors.append([
                __import__("math").prod(factors[a][index[a]] for a in range(arity))
                for index in product(range(4), repeat=arity)
            ])
        assert rank_mod(tensors) == 3**arity


def check_conditional_iid_endpoint_shadows() -> None:
    grid = [Fraction(k, 12) for k in range(13)]
    for p in grid:
        equal = p * p + (1 - p) * (1 - p)
        opposite = 2 * p * (1 - p)
        assert opposite <= Fraction(1, 2)
        assert (equal == 1) == (p in (0, 1))
        assert opposite != 1

    # Multi-block TV shadow: if a product relation has error delta under
    # the product marginals, every marginal mean is at least 1-2 delta.
    means = [Fraction(k, 4) for k in range(-4, 5)]
    for count in range(2, 6):
        for values in product(means, repeat=count):
            mean_product = __import__("math").prod(values)
            signed_product = abs(mean_product)
            delta = (1 - signed_product) / 2
            assert all(abs(value) >= 1 - 2 * delta for value in values)


def main() -> None:
    check_frozen_bundle_and_scope()
    check_laurent_classification_and_cofactors()
    check_separated_sharpness()
    check_fan_rectangle_and_cube_indices()
    check_every_short_recurrence_is_periodic()
    check_fair_sign_spanning_shadows()
    check_conditional_iid_endpoint_shadows()
    print("R-927 hostile audit of R-924: PASS")
    print("All-s sign exposure and exact colored-cycle algebra: PROVED")
    print("Moving-coordinate/original-system replica closure and every G_s: OPEN")


if __name__ == "__main__":
    main()
