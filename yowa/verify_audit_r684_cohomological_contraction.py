#!/usr/bin/env python3
"""Independent exact regressions for the audited R-684 package.

The script deliberately imports the frozen checker only as a library.  It
adds exhaustive low-degree tests, an actual finite cyclic correlation model,
general-arity cup-product tests, and counterexamples to the unqualified
collision-free wording repaired during audit.  It does not test or assume
the missing multiple-mixing descent.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import prod

import verify_r684_cohomological_contraction as base


def add(target: dict, source: dict, scale=1) -> None:
    for key, value in source.items():
        target[key] += scale * value
        if target[key] == 0:
            del target[key]


def check_unaugmented_bar_convention_exhaustively() -> None:
    # This degree-zero regression is the convention mismatch found by the
    # audit: in an unaugmented cellular complex vertices have zero boundary.
    for vertex in range(-3, 4):
        chain = base.singleton((vertex,))
        assert base.boundary(chain) == {}
        assert base.project(chain) == chain
        assert base.homotopy(chain) == {}

    vertices = range(-2, 3)
    for degree in range(5):
        for simplex in product(vertices, repeat=degree + 1):
            if not base.normalized(simplex):
                continue
            chain = base.singleton(simplex)
            assert base.boundary(base.boundary(chain)) == {}

            # p is a chain map, with the cellular complex represented in the
            # same vertex/unit-edge dictionary.
            assert base.boundary(base.project(chain)) == base.project(
                base.boundary(chain)
            )

            lhs = defaultdict(int)
            add(lhs, base.boundary(base.homotopy(chain)))
            add(lhs, base.homotopy(base.boundary(chain)))
            rhs = defaultdict(int)
            add(rhs, chain)
            add(rhs, base.project(chain), -1)
            assert base.clean(lhs) == base.clean(rhs), simplex

            for shift in (-7, 4):
                assert base.homotopy(base.translate(chain, shift)) == base.translate(
                    base.homotopy(chain), shift
                )

    # The cone equation holds in positive degree.  In unaugmented degree zero
    # its exact value is [v]-[a], so it must not be stated there as I.
    for apex, vertex in product(range(-2, 3), repeat=2):
        chain = base.singleton((vertex,))
        lhs = base.boundary(base.cone(apex, chain))
        rhs = defaultdict(int)
        add(rhs, chain)
        add(rhs, base.singleton((apex,)), -1)
        assert lhs == base.clean(rhs)

    for degree in range(1, 4):
        for simplex in product(range(-1, 2), repeat=degree + 1):
            if not base.normalized(simplex):
                continue
            chain = base.singleton(simplex)
            for apex in range(-2, 3):
                lhs = defaultdict(int)
                add(lhs, base.boundary(base.cone(apex, chain)))
                add(lhs, base.cone(apex, base.boundary(chain)))
                assert base.clean(lhs) == chain


def check_signed_h1_and_boundary_norm() -> None:
    for a, b in product(range(-10, 11), repeat=2):
        if a == b:
            continue
        edge = base.singleton((a, b))
        filling = base.homotopy(edge)
        assert filling == base.explicit_h1(a, b)
        target = defaultdict(int)
        add(target, edge)
        add(target, base.unit_path(a, b), -1)
        assert base.boundary(filling) == base.clean(target)

        distance = abs(a - b)
        if distance >= 2:
            assert base.l1(base.clean(target)) == distance + 1
            assert base.l1(filling) == (distance - 1 if b > a else distance)
            assert 3 * base.l1(filling) >= distance + 1

    # Exhaustive small multi-simplex chains test the universal operator
    # estimate used in the proof, including cancellation between boundaries.
    triangles = [
        s for s in product(range(-2, 3), repeat=3) if base.normalized(s)
    ]
    for s, t in combinations(triangles, 2):
        for cs, ct in ((1, 1), (1, -1), (2, -3)):
            chain = base.clean({s: cs, t: ct})
            assert base.l1(base.boundary(chain)) <= 3 * base.l1(chain)


def centered(values):
    values = tuple(Fraction(v) for v in values)
    mean = sum(values, Fraction()) / len(values)
    return tuple(v - mean for v in values)


def correlation(readers, times):
    shifted = [base.cyclic_shift(f, n) for f, n in zip(readers, times)]
    return base.average(base.pointwise_product(*shifted))


def check_actual_finite_cyclic_mean_contraction() -> None:
    # A cyclic rotation is not mixing; it is used only as an exact finite
    # probability model of the invariant-mean algebra and of sK=0.
    catalogue = (
        centered((3, -2, 4, 0, 1, -5, 2)),
        centered((-1, 5, 0, 2, -4, 3, 7)),
        centered((6, 1, -3, 4, 0, -2, 5)),
        centered((2, -6, 3, 1, 8, 0, -1)),
    )
    modulus = len(catalogue[0])

    for arity in (3, 4):
        readers = catalogue[:arity]

        def k(coords):
            return correlation(readers, coords)

        displayed_samples = list(product(range(3), repeat=arity - 1))
        top_samples = list(product(range(3), repeat=arity))
        for args in displayed_samples:
            assert sum((k((x,) + args) for x in range(modulus)), Fraction()) == 0

        for coords in top_samples:
            for shift in range(modulus):
                moved = tuple((g + shift) % modulus for g in coords)
                assert k(moved) == k(coords)
            sdk = sum(
                (base.delta_value(k, (x,) + coords) for x in range(modulus)),
                Fraction(),
            ) / modulus
            assert sdk == k(coords)


def primitive(readers, gaps):
    factors = [readers[0]]
    prefix = 0
    for i, gap in enumerate(gaps, start=1):
        diff = base.orbit_difference(readers[i], gap)
        factors.append(base.cyclic_shift(diff, prefix))
        prefix += gap
    return base.average(base.pointwise_product(*factors))


def cup_cocycle(readers, gaps):
    factors = []
    prefix = 0
    for reader, gap in zip(readers, gaps):
        diff = base.orbit_difference(reader, gap)
        factors.append(base.cyclic_shift(diff, prefix))
        prefix += gap
    return base.average(base.pointwise_product(*factors))


def inhomogeneous_delta_primitive(readers, gaps):
    # Here len(gaps)=r and primitive has degree r-1 with trivial scalar
    # coefficients after applying the invariant integration functional.
    degree = len(gaps) - 1
    value = primitive(readers, gaps[1:])
    for i in range(1, degree + 1):
        combined = gaps[: i - 1] + (gaps[i - 1] + gaps[i],) + gaps[i + 1 :]
        value += (-1) ** i * primitive(readers, combined)
    value += (-1) ** (degree + 1) * primitive(readers, gaps[:-1])
    return value


def expanded_primitive(readers, gaps):
    vertices = [0]
    for gap in gaps:
        vertices.append(vertices[-1] + gap)
    total = Fraction()
    for choices in product((0, 1), repeat=len(gaps)):
        times = (0,) + tuple(
            vertices[i - 1 + choices[i - 1]] for i in range(1, len(readers))
        )
        total += (-1) ** choices.count(0) * correlation(readers, times)
    return total


def check_cup_leibniz_all_arities() -> None:
    raw = (
        (3, -1, 4, 0, 2, -5, 1),
        (-2, 5, 1, -3, 0, 4, 2),
        (1, 0, -4, 6, 3, -2, 5),
        (7, -3, 2, 0, -5, 4, 1),
        (-6, 1, 8, -2, 3, 0, 5),
        (4, -7, 0, 6, -1, 3, 2),
    )
    functions = tuple(centered(v) for v in raw)

    for arity in range(3, 7):
        readers = functions[:arity]
        test_gaps = list(product((-2, 0, 3), repeat=arity))
        if arity == 6:
            test_gaps = test_gaps[::11]
        for gaps in test_gaps:
            assert inhomogeneous_delta_primitive(readers, gaps) == cup_cocycle(
                readers, gaps
            )
            assert primitive(readers, gaps[:-1]) == expanded_primitive(
                readers, gaps[:-1]
            )

    # Freeze the r=3 four signs independently of the primary checker.
    f0, f1, f2 = functions[:3]
    for a, b in product(range(-3, 4), repeat=2):
        exact = (
            correlation((f0, f1, f2), (0, a, a + b))
            - correlation((f0, f1, f2), (0, a, a))
            - correlation((f0, f1, f2), (0, 0, a + b))
            + correlation((f0, f1, f2), (0, 0, a))
        )
        assert primitive((f0, f1, f2), (a, b)) == exact


def check_collision_and_even_matching_ledger() -> None:
    for arity in range(3, 15):
        survivor = None
        for choices in product((0, 1), repeat=arity - 1):
            positions = (0,) + tuple(
                i - 1 + choices[i - 1] for i in range(1, arity)
            )
            collision_free = len(set(positions)) == arity
            assert collision_free == all(choices)
            multiplicities = [positions.count(v) for v in set(positions)]
            if all(size >= 2 for size in multiplicities):
                assert arity % 2 == 0
                expected = tuple(0 if i % 2 else 1 for i in range(1, arity))
                assert choices == expected
                survivor = choices
                assert (-1) ** choices.count(0) == (-1) ** (arity // 2)
        assert (survivor is not None) == (arity % 2 == 0)

    # Pairwise distinct path vertices are genuinely needed.  With gaps
    # (1,-1), even the all-upper r=3 term occupies vertices (0,1,0).
    vertices = (0, 1, 0)
    all_upper_positions = vertices
    assert len(set(all_upper_positions)) < 3


def main() -> None:
    check_unaugmented_bar_convention_exhaustively()
    check_signed_h1_and_boundary_norm()
    check_actual_finite_cyclic_mean_contraction()
    check_cup_leibniz_all_arities()
    check_collision_and_even_matching_ledger()
    print(
        "R-684 independent audit passed: unaugmented bar convention, signed "
        "H1, l1 bound, cyclic mean, typed arity, and cup signs"
    )


if __name__ == "__main__":
    main()
