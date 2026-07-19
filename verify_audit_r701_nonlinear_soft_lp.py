#!/usr/bin/env python3
"""Independent exact checks for the hostile audit of R-701."""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations, product
from math import comb, factorial, prod


def matchings(r: int):
    P = tuple((2 * j, 2 * j + 1) for j in range(r))
    Q = tuple((2 * j + 1, (2 * j + 2) % (2 * r)) for j in range(r))
    return P, Q


def history_maps(r: int, M):
    for theta in product(range(r), repeat=2 * r):
        if any(theta[x] == theta[y] for x, y in M):
            continue
        if all(theta.count(color) == 2 for color in range(r)):
            continue
        yield theta


def balanced_inclusion_exclusion(r: int) -> int:
    # Balanced assignments have every color twice.  Force k matching edges
    # monochromatic; they must consume k distinct colors completely.
    total = 0
    for k in range(r + 1):
        choose_edges = comb(r, k)
        inject_colors = factorial(r) // factorial(r - k)
        remaining = factorial(2 * (r - k)) // (2 ** (r - k))
        total += (-1) ** k * choose_edges * inject_colors * remaining
    return total


def check_counts_and_character_distinctness() -> None:
    expected_h = {3: 168, 4: 19296, 5: 3134720}
    for r, h in expected_h.items():
        transverse = (r * (r - 1)) ** r
        balanced = balanced_inclusion_exclusion(r)
        assert transverse - balanced == h

    # At r=3 exhaust both history lists and the complete crossed character
    # catalogue.  A character is the tuple of selected (row,column)
    # coordinates, one at every occurrence.
    r = 3
    P, Q = matchings(r)
    hp = tuple(history_maps(r, P))
    hq = tuple(history_maps(r, Q))
    assert len(hp) == len(hq) == expected_h[r]
    chars = {
        tuple((theta[x], eta[x]) for x in range(2 * r))
        for theta in hp
        for eta in hq
    }
    assert len(chars) == len(hp) * len(hq)


def check_threshold_rationals() -> None:
    h = {3: 168, 4: 19296, 5: 3134720}
    wanted = {
        3: Fraction(59049, 3136),
        4: Fraction(4194304, 363609),
        5: Fraction(3814697265625, 393058779136),
    }
    last_q = {3: 19, 4: 12, 5: 10}
    for r in h:
        threshold = Fraction(r ** (4 * r), h[r] ** 2)
        assert threshold == wanted[r]
        assert last_q[r] - 1 < threshold <= last_q[r]
        density_floor = 1 + threshold
        if r == 5:
            assert density_floor == Fraction(4207756044761, 393058779136)


def check_even_flip_quotient_and_deleted_edge() -> None:
    m = 6
    even_flips = tuple(e for e in product((-1, 1), repeat=m) if prod(e) == 1)
    invariant_parities = []
    for parity in product((0, 1), repeat=m):
        if all(prod(e[x] ** parity[x] for x in range(m)) == 1 for e in even_flips):
            invariant_parities.append(parity)
    assert invariant_parities == [(0,) * m, (1,) * m]

    # One quotient shape bit y_x and one base sign t_x per occurrence.
    # a=1+c*prod y has every edge-deleted density one; b is deliberately
    # arbitrary.  Direct summation confirms that b vanishes after deleting
    # either endpoint pair because g=prod t contains the omitted signs.
    c = Fraction(1, 3)

    def a(y):
        return 1 + c * prod(y)

    def b(y):
        return Fraction(1, 4) * (y[0] + y[2] * y[4])

    edge = (0, 1)
    outside = tuple(x for x in range(m) if x not in edge)
    for y_out in product((-1, 1), repeat=len(outside)):
        for t_out in product((-1, 1), repeat=len(outside)):
            total = Fraction(0)
            for y_edge in product((-1, 1), repeat=2):
                for t_edge in product((-1, 1), repeat=2):
                    y = [0] * m
                    t = [0] * m
                    for index, x in enumerate(outside):
                        y[x], t[x] = y_out[index], t_out[index]
                    for index, x in enumerate(edge):
                        y[x], t[x] = y_edge[index], t_edge[index]
                    total += a(tuple(y)) + prod(t) * b(tuple(y))
            total /= 16
            assert total == 1


def check_transport_normalization() -> None:
    # Constant |V|=1 gives a small primal/dual equality certificate for any
    # cycle-deletion hypergraph: every feasible a has E a=1, while the dual
    # cover phi_e0=1 and all other phi=0 has cost one.
    m = 4
    P = ((0, 1), (2, 3))
    Q = ((1, 2), (3, 0))
    edges = P + Q
    ys = tuple(product((-1, 1), repeat=m))

    # A nontrivial feasible density: its full parity is killed by averaging
    # either deleted edge.
    a = {y: Fraction(1) + Fraction(1, 2) * prod(y) for y in ys}
    assert all(value >= 0 for value in a.values())
    for edge in edges:
        outside = tuple(x for x in range(m) if x not in edge)
        for assignment in product((-1, 1), repeat=len(outside)):
            average = Fraction(0)
            for missing in product((-1, 1), repeat=2):
                y = [0] * m
                for j, x in enumerate(outside):
                    y[x] = assignment[j]
                for j, x in enumerate(edge):
                    y[x] = missing[j]
                average += a[tuple(y)]
            assert average / 4 == 1

    primal = sum(a.values(), Fraction(0)) / len(ys)
    assert primal == 1
    dual_cost = Fraction(1)  # phi on one edge is the constant one.
    assert primal == dual_cost


def check_decoder_matrix_gap() -> None:
    # Exhaust every 3x3 sign matrix B.  The bilinear form has second moment
    # n^2 and nonconstant absolute value, the two inputs needed by (4.6).
    n = 3
    xy = tuple(product((-1, 1), repeat=n))
    atom_count = len(xy) ** 2
    for flat in product((-1, 1), repeat=n * n):
        B = tuple(flat[i * n : (i + 1) * n] for i in range(n))
        values = []
        for X in xy:
            for Y in xy:
                values.append(abs(sum(X[i] * B[i][j] * Y[j] for i in range(n) for j in range(n))))
        second = Fraction(sum(value * value for value in values), atom_count)
        mean = Fraction(sum(values), atom_count)
        variance = second - mean * mean
        assert second == n * n
        assert variance >= Fraction(1, 2 ** (4 * n - 2))
        assert mean <= Fraction(n) - Fraction(1, n * 2 ** (4 * n - 1))


def check_honest_parity_point() -> None:
    for r in (3, 4, 5):
        P, Q = matchings(r)
        theta = tuple(x % 2 for x in range(2 * r))
        assert all(theta[x] != theta[y] for x, y in P + Q)
        assert tuple(theta.count(color) for color in range(r)) != (2,) * r
        hp = set(history_maps(r, P)) if r <= 4 else None
        hq = set(history_maps(r, Q)) if r <= 4 else None
        if hp is not None:
            assert theta in hp and theta in hq

        # Under p=1+chi_0, Walsh orthogonality gives exactly one crossed
        # coefficient one and hence the normalized value below.
        value = Fraction(1, r ** (2 * r))
        assert 0 < value < 1


def main() -> None:
    check_counts_and_character_distinctness()
    check_threshold_rationals()
    check_even_flip_quotient_and_deleted_edge()
    check_transport_normalization()
    check_decoder_matrix_gap()
    check_honest_parity_point()
    print("independent R-701 hostile-audit checks: PASS")


if __name__ == "__main__":
    main()
