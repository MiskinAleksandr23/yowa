#!/usr/bin/env python3
"""Exact finite ledgers for R-616.

The program checks the finite identities used in the report.  It does not
try to certify mixing, positive recurrence, or an infinite limiting theorem
from a finite computation.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import comb
from random import Random


Vector = tuple[int, ...]


def vadd(x: Vector, y: Vector) -> Vector:
    return tuple(a + b for a, b in zip(x, y))


def vsub(x: Vector, y: Vector) -> Vector:
    return tuple(a - b for a, b in zip(x, y))


def vmul(n: int, x: Vector) -> Vector:
    return tuple(n * a for a in x)


def probability(event: set[int], size: int) -> Fraction:
    return Fraction(len(event), size)


def preimage(event: set[int], lag: int, size: int) -> set[int]:
    """Preimage under the cyclic permutation R^lag, R(x)=x+1."""
    return {x for x in range(size) if (x + lag) % size in event}


def check_moving_set_comparison() -> None:
    """Check the uniform symmetric-difference inequality (2.8)."""
    rng = Random(616)
    size = 19
    universe = range(size)
    for _ in range(3000):
        a = {x for x in universe if rng.randrange(2)}
        am = {x for x in universe if rng.randrange(2)}
        b = {x for x in universe if rng.randrange(2)}
        bm = {x for x in universe if rng.randrange(2)}
        lag = rng.randrange(-100, 101)
        left_fixed = probability(a & preimage(b, lag, size), size)
        left_moving = probability(am & preimage(bm, lag, size), size)
        rhs = probability(a ^ am, size) + probability(b ^ bm, size)
        assert abs(left_fixed - left_moving) <= rhs

    # Moving positive-mass carriers can be transported perfectly even by a
    # permutation: this is the finite shadow of the sharpness stress (8.1).
    for lag in range(-25, 26):
        a = {x for x in universe if (x * x + 3 * lag) % 7 < 3}
        b = {(x + lag) % size for x in a}
        assert preimage(b, lag, size) == a


def inner(x: list[Fraction], y: list[Fraction]) -> Fraction:
    return sum((a * b for a, b in zip(x, y)), Fraction(0)) / len(x)


def norm_sq(x: list[Fraction]) -> Fraction:
    return inner(x, x)


def permute_read(values: list[Fraction], lag: int) -> list[Fraction]:
    size = len(values)
    return [values[(x + lag) % size] for x in range(size)]


def check_transport_polarization() -> None:
    """Check the norm expansion used in the fixed-limit bridge lemma."""
    size = 23
    b = [Fraction(((7 * x + 5) % 13) - 6, 5) for x in range(size)]
    for lag in (-31, -4, 0, 9, 52):
        ub = permute_read(b, lag)
        error = [Fraction((x % 3) - 1, 100) for x in range(size)]
        a = [u + e for u, e in zip(ub, error)]
        difference = [x - y for x, y in zip(a, ub)]
        polarization = norm_sq(a) + norm_sq(b) - 2 * inner(a, ub)
        assert polarization == norm_sq(difference)
        assert norm_sq(ub) == norm_sq(b)


def cube_points(bits: int) -> list[tuple[int, ...]]:
    return list(product((0, 1), repeat=bits))


def conditional_expectation(
    values: list[Fraction], points: list[tuple[int, ...]], revealed: int
) -> list[Fraction]:
    sums: dict[tuple[int, ...], Fraction] = defaultdict(Fraction)
    counts: dict[tuple[int, ...], int] = defaultdict(int)
    for point, value in zip(points, values):
        key = point[:revealed]
        sums[key] += value
        counts[key] += 1
    return [sums[p[:revealed]] / counts[p[:revealed]] for p in points]


def check_martingale_innovation_budget() -> None:
    bits = 8
    points = cube_points(bits)
    size = len(points)
    f = [
        Fraction(
            3 * sum((j + 1) * bit for j, bit in enumerate(p))
            + 5 * (p[0] ^ p[3] ^ p[6])
            - 17,
            7,
        )
        for p in points
    ]
    g = [
        Fraction(
            2 * sum((bits - j) * bit for j, bit in enumerate(p))
            - 7 * (p[1] ^ p[2] ^ p[7])
            + 9,
            11,
        )
        for p in points
    ]

    ef = [conditional_expectation(f, points, m) for m in range(bits + 1)]
    eg = [conditional_expectation(g, points, m) for m in range(bits + 1)]
    df = [
        [ef[m][x] - ef[m - 1][x] for x in range(size)]
        for m in range(1, bits + 1)
    ]
    dg = [
        [eg[m][x] - eg[m - 1][x] for x in range(size)]
        for m in range(1, bits + 1)
    ]

    # Orthogonality of distinct martingale levels.
    for i in range(bits):
        for j in range(bits):
            if i != j:
                assert inner(df[i], df[j]) == 0
                assert inner(dg[i], dg[j]) == 0

    f_centered = [x - ef[0][0] for x in f]
    g_centered = [x - eg[0][0] for x in g]
    f_energy = sum((norm_sq(x) for x in df), Fraction(0))
    g_energy = sum((norm_sq(x) for x in dg), Fraction(0))
    assert f_energy == norm_sq(f_centered)
    assert g_energy == norm_sq(g_centered)

    # Each C_m is a reversible permutation, hence a contraction.  The
    # squared form avoids introducing a floating-point square root.
    lambdas: list[Fraction] = []
    for m, (x, y) in enumerate(zip(df, dg), start=1):
        cy = permute_read(y, 17 * m + m * m)
        lam = inner(x, cy)
        assert lam * lam <= norm_sq(x) * norm_sq(y)
        lambdas.append(lam)
    total = sum((abs(x) for x in lambdas), Fraction(0))
    assert total * total <= f_energy * g_energy


def check_tower_endpoint_mass() -> None:
    for height in (5, 11, 37, 101, 509):
        for tower_coverage in (Fraction(1, 3), Fraction(4, 5), Fraction(1)):
            base_mass = tower_coverage / height
            assert base_mass <= Fraction(1, height)
            for thickness in (1, 2, 4):
                if thickness <= height:
                    endpoint_mass = thickness * base_mass
                    assert endpoint_mass <= Fraction(thickness, height)
        assert Fraction(2, height) <= Fraction(2, 5)
    assert Fraction(4, 509) < Fraction(1, 100)


def matmul(a: list[list[Fraction]], b: list[list[Fraction]]) -> list[list[Fraction]]:
    rows = len(a)
    mid = len(b)
    cols = len(b[0])
    return [
        [sum((a[i][k] * b[k][j] for k in range(mid)), Fraction(0)) for j in range(cols)]
        for i in range(rows)
    ]


def matrix_power(p: list[list[Fraction]], n: int) -> list[list[Fraction]]:
    size = len(p)
    out = [[Fraction(i == j) for j in range(size)] for i in range(size)]
    base = p
    while n:
        if n & 1:
            out = matmul(out, base)
        base = matmul(base, base)
        n //= 2
    return out


def enumerate_markov_displacements(
    transition: list[list[Fraction]], labels: dict[tuple[int, int], Vector], n: int
) -> dict[Vector, Fraction]:
    states = len(transition)
    zero = tuple(0 for _ in next(iter(labels.values())))
    current: dict[tuple[int, Vector], Fraction] = {
        (i, zero): Fraction(1, states) for i in range(states)
    }
    for _ in range(n):
        nxt: dict[tuple[int, Vector], Fraction] = defaultdict(Fraction)
        for (i, displacement), mass in current.items():
            for j, pij in enumerate(transition[i]):
                if pij:
                    nxt[(j, vadd(displacement, labels[(i, j)]))] += mass * pij
        current = nxt
    law: dict[Vector, Fraction] = defaultdict(Fraction)
    for (_, displacement), mass in current.items():
        law[displacement] += mass
    assert sum(law.values(), Fraction(0)) == 1
    return law


def check_affine_markov_bridge() -> None:
    # Symmetric, irreducible, aperiodic, and doubly stochastic, so pi is
    # uniform.  Zero entries are simply absent edges.
    p = [
        [Fraction(1, 2), Fraction(1, 2), Fraction(0)],
        [Fraction(1, 2), Fraction(0), Fraction(1, 2)],
        [Fraction(0), Fraction(1, 2), Fraction(1, 2)],
    ]
    c = (2, -1)
    h = {0: (0, 0), 1: (3, 4), 2: (-2, 7)}
    labels: dict[tuple[int, int], Vector] = {}
    for i in range(3):
        for j in range(3):
            if p[i][j]:
                labels[(i, j)] = vadd(c, vsub(h[j], h[i]))

    # Every positive path telescopes, independently of its interior.
    for length in range(1, 7):
        for path in product(range(3), repeat=length + 1):
            if all(p[path[t]][path[t + 1]] for t in range(length)):
                displacement = (0, 0)
                for t in range(length):
                    displacement = vadd(displacement, labels[(path[t], path[t + 1])])
                expected = vadd(vmul(length, c), vsub(h[path[-1]], h[path[0]]))
                assert displacement == expected

    # With distinct h-values, the atom at n*c is exactly the stationary
    # return probability.  It remains bounded away from zero.
    for n in range(1, 15):
        law = enumerate_markov_displacements(p, labels, n)
        pn = matrix_power(p, n)
        return_mass = sum((Fraction(1, 3) * pn[i][i] for i in range(3)), Fraction(0))
        assert law[vmul(n, c)] == return_mass
        assert return_mass >= Fraction(1, 4)

    # Centered loop sums detect a non-gradient perturbation.
    bad_labels = dict(labels)
    bad_labels[(0, 1)] = vadd(bad_labels[(0, 1)], (1, 0))
    loop = (0, 1, 0)
    centered = (0, 0)
    for i, j in zip(loop, loop[1:]):
        centered = vadd(centered, vsub(bad_labels[(i, j)], c))
    assert centered != (0, 0)


def check_iid_atom_dilution_and_nonaffine_rows() -> None:
    # The maximum atom of a 2m-step Bernoulli sum decreases to zero.
    previous = Fraction(1)
    for m in range(1, 80):
        n = 2 * m
        atom = Fraction(comb(n, m), 2**n)
        assert atom < previous
        previous = atom
    assert previous < Fraction(1, 10)

    # A genuinely curved row cannot equal L*c+k at three distinct lags.
    rows = [(m, m * m - 3 * m) for m in range(1, 8)]
    c = vsub(rows[1], rows[0])
    k = vsub(rows[0], c)  # L_1=1
    assert rows[0] == vadd(c, k)
    assert rows[1] == vadd(vmul(2, c), k)
    assert rows[2] != vadd(vmul(3, c), k)


def main() -> None:
    check_moving_set_comparison()
    check_transport_polarization()
    check_martingale_innovation_budget()
    check_tower_endpoint_mass()
    check_affine_markov_bridge()
    check_iid_atom_dilution_and_nonaffine_rows()
    print("R-616 exact finite checks: PASS")


if __name__ == "__main__":
    main()
