#!/usr/bin/env python3
"""Exact checks for R-713 cyclic group-square obstruction."""

from __future__ import annotations

from fractions import Fraction
from itertools import product


Matrix = tuple[int, int, int, int]


def mul(a: Matrix, b: Matrix) -> Matrix:
    return (
        a[0] * b[0] + a[1] * b[2],
        a[0] * b[1] + a[1] * b[3],
        a[2] * b[0] + a[3] * b[2],
        a[2] * b[1] + a[3] * b[3],
    )


def d8() -> tuple[Matrix, ...]:
    out = set()
    for diagonal in (False, True):
        for p, q in product((-1, 1), repeat=2):
            if diagonal:
                out.add((p, 0, 0, q))
            else:
                out.add((0, -q, p, 0))
    return tuple(sorted(out))


def group_checks(group: tuple[Matrix, ...]) -> None:
    identity = (1, 0, 0, 1)
    assert len(group) == 8
    assert identity in group
    assert all(mul(a, b) in group for a in group for b in group)
    for a in group:
        inverses = [b for b in group if mul(a, b) == identity and mul(b, a) == identity]
        assert len(inverses) == 1
    assert any(mul(a, b) != mul(b, a) for a in group for b in group)


def conjugacy_classes(group: tuple[Matrix, ...]) -> list[frozenset[Matrix]]:
    identity = (1, 0, 0, 1)
    inverse = {}
    for a in group:
        inverse[a] = next(b for b in group if mul(a, b) == identity and mul(b, a) == identity)
    classes = set()
    for a in group:
        classes.add(frozenset(mul(mul(g, a), inverse[g]) for g in group))
    return sorted(classes, key=lambda c: (len(c), sorted(c)))


def commuting_and_square_ledger(group: tuple[Matrix, ...]) -> None:
    commuting = sum(mul(a, b) == mul(b, a) for a in group for b in group)
    assert commuting == 40
    assert Fraction(commuting, len(group) ** 2) == Fraction(5, 8)

    identity = (1, 0, 0, 1)
    equal = 0
    unequal = 0
    for x11, x12, x21, x22 in product(group, repeat=4):
        row_major = mul(mul(mul(x11, x12), x21), x22)
        column_major = mul(mul(mul(x11, x21), x12), x22)
        if row_major == column_major:
            equal += 1
        else:
            unequal += 1
    assert equal + unequal == 8 ** 4
    assert equal == 8 ** 4 * 5 // 8
    assert unequal == 8 ** 4 * 3 // 8

    # A deterministic witness to the corner contradiction.
    u, v = next((a, b) for a in group for b in group if mul(a, b) != mul(b, a))
    row_major = mul(mul(mul(identity, u), v), identity)
    column_major = mul(mul(mul(identity, v), u), identity)
    assert row_major != column_major


def bit_encoding(group: tuple[Matrix, ...]) -> None:
    # The four fair bits in the D8 stress map two-to-one onto the signed
    # permutation representation Q/sqrt(2).
    counts = {g: 0 for g in group}
    for x1, x2, x3, x4 in product((-1, 1), repeat=4):
        # Q entries divided by sqrt(2); the numerators are always 0 or +/-2.
        matrix = (
            (x1 * x2 + x2 * x3) // 2,
            (-x1 * x4 + x3 * x4) // 2,
            (x1 * x2 - x2 * x3) // 2,
            (x1 * x4 + x3 * x4) // 2,
        )
        assert matrix in counts
        counts[matrix] += 1
    assert set(counts.values()) == {2}


def robust_ledger() -> None:
    delta = Fraction(1, 40)
    eps = [Fraction(1, 100)] * 6
    rhs = delta + sum(eps)
    assert rhs == Fraction(17, 200)
    assert Fraction(3, 8) > rhs


def main() -> None:
    group = d8()
    group_checks(group)
    classes = conjugacy_classes(group)
    assert len(classes) == 5
    assert sorted(map(len, classes)) == [1, 1, 2, 2, 2]
    commuting_and_square_ledger(group)
    bit_encoding(group)
    robust_ledger()
    print("R-713 cyclic group-square checks: PASS")
    print("D8: 8 elements, 5 conjugacy classes, commuting probability 5/8")
    print("r=3 row/column disagreement probability: 3/8")


if __name__ == "__main__":
    main()
