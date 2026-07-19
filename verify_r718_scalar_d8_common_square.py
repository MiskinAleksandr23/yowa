#!/usr/bin/env python3
"""Exact certificate for R-718's scalar D8 common-square gap."""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path


Matrix = tuple[int, int, int, int]


def mul(a: Matrix, b: Matrix) -> Matrix:
    return (
        a[0] * b[0] + a[1] * b[2],
        a[0] * b[1] + a[1] * b[3],
        a[2] * b[0] + a[3] * b[2],
        a[2] * b[1] + a[3] * b[3],
    )


def determinant(a: Matrix) -> int:
    return a[0] * a[3] - a[1] * a[2]


IDENTITY: Matrix = (1, 0, 0, 1)


def signed_permutations() -> tuple[Matrix, ...]:
    matrices = set()
    for swap, first_sign, second_sign in product((0, 1), (1, -1), (1, -1)):
        if swap:
            matrices.add((0, second_sign, first_sign, 0))
        else:
            matrices.add((first_sign, 0, 0, second_sign))
    return tuple(sorted(matrices))


D8 = signed_permutations()


def z(g: Matrix) -> int:
    return g[0]


def is_swap(g: Matrix) -> bool:
    return g[0] == 0


def group_checks_and_normalization() -> None:
    assert len(D8) == 8
    assert IDENTITY in D8
    assert all(mul(a, b) in D8 for a, b in product(D8, repeat=2))
    for a in D8:
        assert determinant(a) in (-1, 1)
        inverses = [b for b in D8 if mul(a, b) == mul(b, a) == IDENTITY]
        assert len(inverses) == 1

    distribution = Counter(z(g) for g in D8)
    assert distribution == Counter({0: 4, -1: 2, 1: 2})
    assert sum(z(g) for g in D8) == 0
    # Q=sqrt(2)z, so its exact L2 norm squared is this rational number.
    assert Fraction(sum(2 * z(g) ** 2 for g in D8), len(D8)) == 1


def fiber_values(x: int, y: int) -> frozenset[int]:
    return frozenset(
        z(mul(a, b))
        for a, b in product(D8, repeat=2)
        if z(a) == x and z(b) == y
    )


def fiber_table() -> None:
    for x, y in product((-1, 0, 1), repeat=2):
        actual = fiber_values(x, y)
        if x != 0 and y != 0:
            expected = frozenset((x * y,))
        elif (x == 0) != (y == 0):
            expected = frozenset((0,))
        else:
            expected = frozenset((-1, 1))
        assert actual == expected, (x, y, actual, expected)


def interior_targets(a: Matrix, b: Matrix, c: Matrix, d: Matrix):
    return z(mul(a, b)), z(mul(c, d)), z(mul(a, c)), z(mul(b, d))


def disjoint_fiber_interiors():
    failures = []
    types = Counter()
    for a, b, c, d in product(D8, repeat=4):
        r1, r2, t1, t2 = interior_targets(a, b, c, d)
        row_fiber = fiber_values(r1, r2)
        column_fiber = fiber_values(t1, t2)
        disjoint = row_fiber.isdisjoint(column_fiber)
        characterization = (
            all(is_swap(g) for g in (a, b, c, d))
            and determinant(b) != determinant(c)
        )
        assert disjoint == characterization
        if disjoint:
            failures.append((a, b, c, d))
            types[(tuple(sorted(row_fiber)), tuple(sorted(column_fiber)))] += 1

    assert len(failures) == 128
    assert Fraction(len(failures), len(D8) ** 4) == Fraction(1, 32)
    assert types == Counter({((-1,), (1,)): 64, ((1,), (-1,)): 64})
    return tuple(failures)


def minimum_boundary_cost(interior):
    targets = interior_targets(*interior)
    best = 10**9
    boundary_quadruples = 0
    full_minimizers = 0

    for l1, l2, t1, t2 in product(D8, repeat=4):
        inner_cost = sum(
            (value - target) ** 2
            for value, target in zip((z(l1), z(l2), z(t1), z(t2)), targets)
        )
        row_corner = z(mul(l1, l2))
        column_corner = z(mul(t1, t2))
        corner_costs = tuple(
            (w - row_corner) ** 2 + (w - column_corner) ** 2
            for w in (-1, 0, 1)
        )
        local_corner = min(corner_costs)
        local_total = inner_cost + local_corner
        local_corner_choices = sum(cost == local_corner for cost in corner_costs)

        if local_total < best:
            best = local_total
            boundary_quadruples = 1
            full_minimizers = local_corner_choices
        elif local_total == best:
            boundary_quadruples += 1
            full_minimizers += local_corner_choices

    return best, boundary_quadruples, full_minimizers


def pointwise_minimization(failures) -> None:
    cost_distribution = Counter()
    quadruple_distribution = Counter()
    full_distribution = Counter()
    for interior in failures:
        cost, quadruples, full = minimum_boundary_cost(interior)
        cost_distribution[cost] += 1
        quadruple_distribution[quadruples] += 1
        full_distribution[full] += 1

    assert cost_distribution == Counter({2: 128})
    assert quadruple_distribution == Counter({464: 128})
    assert full_distribution == Counter({592: 128})

    bad_mass = Fraction(128, 8**4)
    z_squared_error = 2 * bad_mass
    q_squared_error = 2 * z_squared_error  # Q=sqrt(2)z
    total_correlation_deficit = Fraction(1, 2) * q_squared_error
    average_upper_bound = 1 - total_correlation_deficit / 6

    assert bad_mass == Fraction(1, 32)
    assert z_squared_error == Fraction(1, 16)
    assert q_squared_error == Fraction(1, 8)
    assert total_correlation_deficit == Fraction(1, 16)
    assert average_upper_bound == Fraction(95, 96)


def scalar_analytic_regression() -> None:
    # Abstract the bad atom to four unit targets with opposite forced outer
    # signs.  The relaxed scalar fibre problem already has minimum cost two.
    for targets in product((-1, 1), repeat=4):
        if targets[0] * targets[1] == targets[2] * targets[3]:
            continue
        best = 10**9
        for l1, l2, t1, t2 in product((-1, 0, 1), repeat=4):
            inner = sum(
                (value - target) ** 2 for value, target in zip((l1, l2, t1, t2), targets)
            )
            for row in fiber_values(l1, l2):
                for column in fiber_values(t1, t2):
                    corner = min(
                        (w - row) ** 2 + (w - column) ** 2 for w in (-1, 0, 1)
                    )
                    best = min(best, inner + corner)
        assert best == 2


def scope_markers() -> None:
    primary = Path(__file__).with_name("scalar_d8_common_square_r718.md").read_text()
    required = (
        "sum_lines (1-c_line) >=1/16",
        "min_lines c_line       <=95/96",
        "full `2 by 2` representation block",
        "common D8-valued array",
        "arbitrary scalar channel",
        "Approximate interior laws require a separate TV/error ledger",
        "same bound applies to a `D_8 x C_2` fair-cube lift",
        "does not claim that `95/96` is globally attained",
        "one coherent Q_11 coefficient",
        "separated off-diagonal cluster",
    )
    for marker in required:
        assert marker in primary, marker


def main() -> None:
    group_checks_and_normalization()
    fiber_table()
    failures = disjoint_fiber_interiors()
    pointwise_minimization(failures)
    scalar_analytic_regression()
    scope_markers()
    print("R-718 scalar D8 common-square certificate: PASS")
    print("bad interior mass=128/4096=1/32; pointwise z-cost=2")
    print("total Q^2 error>=1/8; sum deficits>=1/16; min/average<=95/96")


if __name__ == "__main__":
    main()
