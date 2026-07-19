#!/usr/bin/env python3
"""Independent exact hostile checks for the frozen R-718 scalar D8 square."""

from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path


SIGNS = (-1, 1)
GROUP = tuple((p, a, b) for p in (0, 1) for a in SIGNS for b in SIGNS)
INDEX = {g: i for i, g in enumerate(GROUP)}


def multiply(x, y):
    """Multiply [[a,0],[0,b]] / [[0,b],[a,0]] signed permutations."""
    p, a, b = x
    q, c, d = y
    return (p ^ q, c * (a if q == 0 else b), d * (b if q == 0 else a))


MUL = tuple(tuple(INDEX[multiply(x, y)] for y in GROUP) for x in GROUP)
Z = tuple(a if p == 0 else 0 for p, a, _ in GROUP)
DET = tuple(((-1) ** p) * a * b for p, a, b in GROUP)


def test_frozen_primary() -> None:
    root = Path(__file__).parent
    expected = {
        "scalar_d8_common_square_r718.md":
            "6f286cfc229e80f26433a6c751a191dd552f9b8e02aba48000c850fbedd55dc9",
        "verify_r718_scalar_d8_common_square.py":
            "c2e7e1d7db6d93c2a9fac3157fedd0bef2247fca85d129d058771e846d5d1474",
    }
    for name, digest in expected.items():
        assert sha256((root / name).read_bytes()).hexdigest() == digest


def test_group_and_fibres() -> None:
    identity = INDEX[(0, 1, 1)]
    assert len(GROUP) == 8
    for x in range(8):
        assert MUL[identity][x] == x == MUL[x][identity]
        assert any(MUL[x][y] == identity == MUL[y][x] for y in range(8))
    for x, y, w in product(range(8), repeat=3):
        assert MUL[MUL[x][y]][w] == MUL[x][MUL[y][w]]

    assert Counter(Z) == Counter({0: 4, -1: 2, 1: 2})
    assert sum(Z) == 0
    assert Fraction(sum(2 * value * value for value in Z), 8) == 1

    fibres = {}
    for x, y in product((-1, 0, 1), repeat=2):
        fibres[x, y] = {
            Z[MUL[g][h]] for g, h in product(range(8), repeat=2)
            if Z[g] == x and Z[h] == y
        }
        expected = ({x * y} if x and y else ({-1, 1} if x == y == 0 else {0}))
        assert fibres[x, y] == expected


def target_values(interior):
    a, b, c, d = interior
    return Z[MUL[a][b]], Z[MUL[c][d]], Z[MUL[a][c]], Z[MUL[b][d]]


def boundary_cost(targets, boundary) -> int:
    l1, l2, t1, t2, corner = boundary
    return (
        (Z[l1] - targets[0]) ** 2
        + (Z[l2] - targets[1]) ** 2
        + (Z[t1] - targets[2]) ** 2
        + (Z[t2] - targets[3]) ** 2
        + (Z[corner] - Z[MUL[l1][l2]]) ** 2
        + (Z[corner] - Z[MUL[t1][t2]]) ** 2
    )


def enumerate_boundary_minima():
    fibres = {
        (x, y): {Z[MUL[g][h]] for g, h in product(range(8), repeat=2)
                 if Z[g] == x and Z[h] == y}
        for x, y in product((-1, 0, 1), repeat=2)
    }
    interiors_by_targets = defaultdict(list)
    bad = []
    orientations = Counter()
    for interior in product(range(8), repeat=4):
        targets = target_values(interior)
        interiors_by_targets[targets].append(interior)
        row_fibre = fibres[targets[0], targets[1]]
        col_fibre = fibres[targets[2], targets[3]]
        if row_fibre.isdisjoint(col_fibre):
            bad.append(interior)
            orientations[(tuple(sorted(row_fibre)), tuple(sorted(col_fibre)))] += 1
            a, b, c, d = interior
            assert all(GROUP[g][0] == 1 for g in interior)
            assert DET[b] == -DET[c]

    characterized = {
        interior for interior in product(range(8), repeat=4)
        if all(GROUP[g][0] == 1 for g in interior)
        and DET[interior[1]] == -DET[interior[2]]
    }
    assert set(bad) == characterized
    assert len(bad) == 128
    assert orientations == Counter({((-1,), (1,)): 64, ((1,), (-1,)): 64})

    all_boundaries = tuple(product(range(8), repeat=5))
    minima = {}
    minimizers = {}
    optimized_quadruples = {}
    scalar_corner_minimizers = {}
    for targets in interiors_by_targets:
        costs = tuple(boundary_cost(targets, boundary) for boundary in all_boundaries)
        best = min(costs)
        choices = tuple(boundary for boundary, cost in zip(all_boundaries, costs) if cost == best)
        minima[targets] = best
        minimizers[targets] = choices
        optimized_quadruples[targets] = len({choice[:4] for choice in choices})
        scalar_corner_minimizers[targets] = len({
            choice[:4] + (Z[choice[4]],) for choice in choices
        })

    bad_patterns = {target_values(interior) for interior in bad}
    assert len(interiors_by_targets) == 41
    assert len(bad_patterns) == 8
    for targets in interiors_by_targets:
        assert minima[targets] == (2 if targets in bad_patterns else 0)
        if targets in bad_patterns:
            assert optimized_quadruples[targets] == 464
            assert scalar_corner_minimizers[targets] == 592
            assert len(minimizers[targets]) == 1984

    total_minimum = sum(
        len(interiors_by_targets[targets]) * minima[targets]
        for targets in interiors_by_targets
    )
    assert total_minimum == 256
    assert Fraction(total_minimum, 8 ** 4) == Fraction(1, 16)
    assert 2 * Fraction(total_minimum, 8 ** 4) == Fraction(1, 8)
    assert Fraction(1, 2) * Fraction(1, 8) == Fraction(1, 16)

    return interiors_by_targets, minimizers


LINES = (
    (0, 1, 4), (2, 3, 5), (6, 7, 8),
    (0, 2, 6), (1, 3, 7), (4, 5, 8),
)
LINE_PAIRS = tuple(
    pair
    for line in LINES
    for pair in ((line[0], line[1]), (line[0], line[2]), (line[1], line[2]))
)


def test_full_constraints_nonempty() -> None:
    """A literal row-first group completion satisfies all 18 pair marginals."""
    pair_counts = {pair: Counter() for pair in LINE_PAIRS}
    total_cost = 0
    for a, b, c, d in product(range(8), repeat=4):
        l1, l2 = MUL[a][b], MUL[c][d]
        t1, t2 = MUL[a][c], MUL[b][d]
        corner = MUL[l1][l2]
        values = (a, b, c, d, l1, l2, t1, t2, corner)
        for i, j in LINE_PAIRS:
            pair_counts[i, j][values[i], values[j]] += 1
        total_cost += boundary_cost(target_values((a, b, c, d)),
                                    (l1, l2, t1, t2, corner))

    uniform_pair = Counter({pair: 64 for pair in product(range(8), repeat=2)})
    assert all(counts == uniform_pair for counts in pair_counts.values())
    assert Fraction(total_cost, 8 ** 4) == Fraction(3, 4)


def test_uniform_minimizer_mixture_is_not_a_sharpness_certificate(
        interiors_by_targets, minimizers) -> None:
    # Exact pair marginal of (T2,corner) under the tempting conditional law
    # which is uniform over all pointwise minimizers for each interior.
    pair_mass = defaultdict(Fraction)
    for targets, interiors in interiors_by_targets.items():
        choices = minimizers[targets]
        counts = Counter((choice[3], choice[4]) for choice in choices)
        scale = Fraction(len(interiors), 8 ** 4 * len(choices))
        for pair, count in counts.items():
            pair_mass[pair] += scale * count
    deviations = {pair: mass - Fraction(1, 64) for pair, mass in pair_mass.items()}
    assert any(value != 0 for value in deviations.values())
    assert max(abs(value) for value in deviations.values()) > Fraction(1, 1000)


def test_scope_markers() -> None:
    report = Path(__file__).with_name("scalar_d8_common_square_r718.md").read_text()
    required = (
        "does not claim that `95/96` is globally attained",
        "`D_8`-valued hidden variables on the whole square",
        "arbitrary scalar channel, an abstract ternary response",
        "every pair marginal is Haar product",
        "128/8^4=1/32",
        "sum_lines(1-c_line)>=1/16",
    )
    for marker in required:
        assert marker in report, marker


def main() -> None:
    test_frozen_primary()
    test_group_and_fibres()
    interiors_by_targets, minimizers = enumerate_boundary_minima()
    test_full_constraints_nonempty()
    test_uniform_minimizer_mixture_is_not_a_sharpness_certificate(
        interiors_by_targets, minimizers
    )
    test_scope_markers()
    print("R-718 independent hostile audit: PASS")
    print("D8 signed-permutation group and scalar fibre table: PASS")
    print("bad interiors: exactly 128/4096; pointwise raw z-cost: exactly 2")
    print("universal ledger: Q-error >=1/8; sum deficits >=1/16: PASS")
    print("all 18 line pair marginals: nonempty coherent feasible law: PASS")
    print("95/96 attainment under full marginals: not claimed and unresolved")


if __name__ == "__main__":
    main()
