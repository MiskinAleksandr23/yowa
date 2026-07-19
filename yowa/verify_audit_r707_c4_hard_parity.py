#!/usr/bin/env python3
"""Independent hostile finite checks for R-707.

This file deliberately does not import the primary checker.  It checks the
frustrated-C4 truth tables and full Walsh expansion, exhausts small rational
proper-product hard-parity laws, tests data processing of proper slab
independence, and verifies the literal four-face/telescope ledger with
arbitrarily overlapping remote supports.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product


SIGNS = (-1, 1)
EDGES = ((0, 1), (1, 2), (2, 3), (3, 0))


def q_value(eps: tuple[int, ...], x: tuple[int, ...]) -> int:
    numerator = sum(
        eps[j] * x[a] * x[b] for j, (a, b) in enumerate(EDGES)
    )
    assert numerator in (-2, 2)
    return numerator // 2


def toggle(support: set[tuple[int, int]], cell: tuple[int, int]) -> None:
    if cell in support:
        support.remove(cell)
    else:
        support.add(cell)


def commutator_term(
    eps: tuple[int, ...], edge_index: int, choices: tuple[int, ...]
) -> tuple[Fraction, frozenset[tuple[int, int]]]:
    """One raw term in two target rows times two target columns."""
    target = EDGES[edge_index]
    support: set[tuple[int, int]] = set()
    coefficient = Fraction(1)
    for row, choice in zip(target, choices[:2]):
        for vertex in EDGES[choice]:
            toggle(support, (row, vertex))
        coefficient *= Fraction(eps[choice], 2)
    for column, choice in zip(target, choices[2:]):
        for vertex in EDGES[choice]:
            toggle(support, (vertex, column))
        coefficient *= Fraction(eps[choice], 2)
    return coefficient, frozenset(support)


def audit_c4() -> None:
    patterns = [
        eps
        for eps in product(SIGNS, repeat=4)
        if eps[0] * eps[1] * eps[2] * eps[3] == -1
    ]
    assert len(patterns) == 8
    for eps in patterns:
        values = [q_value(eps, x) for x in product(SIGNS, repeat=4)]
        assert set(values) == {-1, 1}
        assert sum(values) == 0
        for edge_index in range(4):
            combined: defaultdict[frozenset[tuple[int, int]], Fraction]
            combined = defaultdict(Fraction)
            raw_constants = []
            for choices in product(range(4), repeat=4):
                coefficient, support = commutator_term(
                    eps, edge_index, choices
                )
                combined[support] += coefficient
                if not support:
                    raw_constants.append((choices, coefficient))
                if support:
                    rows = {u for u, _ in support}
                    columns = {v for _, v in support}
                    assert len(rows) <= 4
                    assert len(columns) <= 4
            assert raw_constants == [
                ((edge_index,) * 4, Fraction(1, 16))
            ]
            assert combined[frozenset()] == Fraction(1, 16)


def compositions(total: int, parts: int):
    if parts == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for tail in compositions(total - first, parts - 1):
            yield (first,) + tail


def parity_states(r: int) -> list[tuple[int, ...]]:
    return [z for z in product(SIGNS, repeat=r) if product_value(z) == 1]


def product_value(values) -> int:
    answer = 1
    for value in values:
        answer *= value
    return answer


def proper_product_law(
    states: list[tuple[int, ...]], counts: tuple[int, ...]
) -> bool:
    """Check every (r-1)-coordinate marginal against singleton products."""
    r = len(states[0])
    total = sum(counts)
    p_plus = []
    for i in range(r):
        p_plus.append(
            Fraction(
                sum(n for z, n in zip(states, counts) if z[i] == 1), total
            )
        )
    for omitted in range(r):
        retained = tuple(i for i in range(r) if i != omitted)
        for assignment in product(SIGNS, repeat=r - 1):
            actual = Fraction(
                sum(
                    n
                    for z, n in zip(states, counts)
                    if all(z[i] == a for i, a in zip(retained, assignment))
                ),
                total,
            )
            expected = Fraction(1)
            for i, a in zip(retained, assignment):
                expected *= p_plus[i] if a == 1 else 1 - p_plus[i]
            if actual != expected:
                return False
    return True


def audit_exact_dichotomy() -> None:
    # Exhaust all rational hard-parity laws with denominator eight for
    # r=3,4.  This is a finite stress, while the proof in the audit derives
    # the general result from m_i=prod_(j!=i)m_j.
    for r, expected_count in ((3, 5), (4, 9)):
        states = parity_states(r)
        accepted = []
        for counts in compositions(8, len(states)):
            if not proper_product_law(states, counts):
                continue
            means = tuple(
                Fraction(sum(n * z[i] for z, n in zip(states, counts)), 8)
                for i in range(r)
            )
            assert all(m == 0 for m in means) or all(abs(m) == 1 for m in means)
            accepted.append((counts, means))
        assert len(accepted) == expected_count

    # Independent exact-rational stress of the mean equations.  The general
    # all-r argument is algebraic in the audit; this finite grid is only a
    # regression against missed zero/sign branches.
    grid = tuple(Fraction(k, 4) for k in range(-4, 5))
    for r in range(3, 6):
        for means in product(grid, repeat=r):
            if all(
                means[i]
                == product_value(means[j] for j in range(r) if j != i)
                for i in range(r)
            ):
                assert all(m == 0 for m in means) or all(abs(m) == 1 for m in means)


def local_map(bits: tuple[int, ...], seed: int) -> int:
    """A deterministic, deliberately nonlinear sign-valued slab reader."""
    mask = sum((bit == 1) << j for j, bit in enumerate(bits))
    return 1 if ((mask * mask + 3 * seed * mask + seed) % 7) < 4 else -1


def audit_proper_family_data_processing() -> None:
    # Five two-bit slabs.  Their first bits have one full five-role parity
    # constraint; every proper slab family is uniform product.  Second bits
    # are all free.  Arbitrary local readers must preserve proper-family
    # independence, even though the five readers together need not be
    # independent.
    r = 5
    slab_states = []
    for flat in product(SIGNS, repeat=2 * r):
        slabs = tuple((flat[2 * i], flat[2 * i + 1]) for i in range(r))
        if product_value(slab[0] for slab in slabs) == 1:
            slab_states.append(slabs)
    assert len(slab_states) == 2 ** (2 * r - 1)
    kvals = [
        tuple(local_map(slabs[i], i + 1) for i in range(r))
        for slabs in slab_states
    ]
    total = len(kvals)
    means = [Fraction(sum(row[i] for row in kvals), total) for i in range(r)]
    for size in range(1, r):
        for subset in combinations(range(r), size):
            for assignment in product(SIGNS, repeat=size):
                actual = Fraction(
                    sum(
                        all(row[i] == a for i, a in zip(subset, assignment))
                        for row in kvals
                    ),
                    total,
                )
                expected = Fraction(1)
                for i, a in zip(subset, assignment):
                    expected *= (1 + a * means[i]) / 2
                assert actual == expected


def truth_reader(bits: tuple[int, ...], seed: int) -> int:
    # Includes constants, projections, and nonlinear maps as seed varies.
    mask = sum((bit == 1) << j for j, bit in enumerate(bits))
    return 1 if ((5 * mask + seed * mask * mask + 11 * seed) % 13) < 7 else -1


def audit_four_face_ledger() -> None:
    # Target support {0,1,2,3}, edge A={0,1}; remote supports overlap the
    # target, A, and each other in every possible qualitative way.
    universe = tuple(range(5))
    A = (0, 1)
    supports = (
        (0, 1, 2, 3),
        (0,),
        (0, 1, 4),
        (1, 2),
        (0, 1, 2, 3, 4),
    )
    eps = (1, 1, 1, -1)

    def reader(i: int, bits: tuple[int, ...]) -> int:
        if i == 0:
            return q_value(eps, bits)
        return truth_reader(bits, i)

    # A deterministic family of matrices is enough: the asserted identity
    # is pointwise and does not invoke any independence of the four faces.
    for seed in range(257):
        matrices = []
        for i in range(5):
            matrix = {}
            for u in universe:
                for v in universe:
                    bit = 1 if ((u + 2 * v + 3 * i + seed * (u + 1) * (v + 2)) % 7) < 4 else -1
                    matrix[u, v] = bit
            matrices.append(matrix)

        row_faces = []
        column_faces = []
        R = []
        C = []
        K = []
        for a in A:
            row_faces.append(
                product_value(
                    reader(i, tuple(matrices[i][a, v] for v in supports[i]))
                    for i in range(5)
                )
            )
            column_faces.append(
                product_value(
                    reader(i, tuple(matrices[i][u, a] for u in supports[i]))
                    for i in range(5)
                )
            )
        for i in range(5):
            ri = product_value(
                reader(i, tuple(matrices[i][a, v] for v in supports[i]))
                for a in A
            )
            ci = product_value(
                reader(i, tuple(matrices[i][u, a] for u in supports[i]))
                for a in A
            )
            R.append(ri)
            C.append(ci)
            K.append(ri * ci)
        assert product_value(K) == product_value(row_faces) * product_value(column_faces)
        assert product_value(K) == product_value(R) * product_value(C)

    # Normalizing four face relations by their common sigma leaves four
    # unit signs.  The telescope is pointwise, hence needs no independence.
    for phases in product(SIGNS, repeat=4):
        lhs = abs(product_value(phases) - 1)
        rhs = sum(abs(phase - 1) for phase in phases)
        assert lhs <= rhs
    for sigma in SIGNS:
        assert sigma ** 4 == 1


def audit_quantitative_constants() -> None:
    c = Fraction(1, 16)
    claimed_delta = c / 4
    assert claimed_delta == Fraction(1, 64)
    assert (5 * c / 4) ** 2 < 3 * c / 4
    for r in range(5, 20):
        assert r - 1 >= 4
        # Since 0<5c/4<1 and (r-1)/2>=2, larger r only shrinks
        # the product bound.  The exact endpoint comparison is above.
        assert 0 < 5 * c / 4 < 1
    assert claimed_delta / 4 == Fraction(1, 256)


def main() -> None:
    audit_c4()
    audit_exact_dichotomy()
    audit_proper_family_data_processing()
    audit_four_face_ledger()
    audit_quantitative_constants()
    print("Independent hostile R-707 checker: PASS")
    print("C4: 8 frustrated patterns, 4 edges, unique constant 1/16")
    print("proper hard parity: denominator-8 r=3,4 exhaustions PASS")
    print("proper-slab data processing and arbitrary-overlap face ledger PASS")
    print("four correlated face errors: pointwise telescope PASS")
    print("delta floor=1/64; original defect floor=1/256")


if __name__ == "__main__":
    main()
