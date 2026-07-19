#!/usr/bin/env python3
"""Exact checks for R-722 minimal scalar tomography of the D8 block."""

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


def transpose(a: Matrix) -> Matrix:
    return a[0], a[2], a[1], a[3]


def trace(a: Matrix) -> int:
    return a[0] + a[3]


def det(a: Matrix) -> int:
    return a[0] * a[3] - a[1] * a[2]


def negate(a: Matrix) -> Matrix:
    return tuple(-x for x in a)  # type: ignore[return-value]


def signed_permutations() -> tuple[Matrix, ...]:
    out = set()
    for swap, first, second in product((0, 1), (1, -1), (1, -1)):
        out.add((0, second, first, 0) if swap else (first, 0, 0, second))
    return tuple(sorted(out))


D8 = signed_permutations()
IDENTITY: Matrix = (1, 0, 0, 1)
REFLECTION: Matrix = (1, 0, 0, -1)


def frobenius_sq_difference(a: Matrix, b: Matrix) -> int:
    return sum((x - y) ** 2 for x, y in zip(a, b))


def normalized_full_score(a: Matrix, b: Matrix) -> Fraction:
    return Fraction(trace(mul(transpose(a), b)), 2)


def tomography_pairs() -> None:
    assert len(D8) == 8
    assert all(mul(a, b) in D8 for a, b in product(D8, repeat=2))
    equality_cases = 0
    type_ledger = Counter()

    for m, n in product(D8, repeat=2):
        row_dot = m[0] * n[0] + m[1] * n[1]
        determinant_product = det(m) * det(n)
        full_score = normalized_full_score(m, n)
        full_defect = 1 - full_score
        scalar_sum = (
            (1 - 2 * m[0] * n[0])
            + (1 - 2 * m[1] * n[1])
            + (1 - determinant_product)
        )

        assert full_score == Fraction((1 + determinant_product) * row_dot, 2)
        assert scalar_sum == 3 - 2 * row_dot - determinant_product
        remainder = scalar_sum - 2 * full_defect
        assert remainder == (1 - determinant_product) * (1 - row_dot)
        assert remainder >= 0
        if remainder == 0:
            equality_cases += 1
        assert (remainder == 0) == (determinant_product == 1 or row_dot == 1)

        row_difference = (m[0] - n[0]) ** 2 + (m[1] - n[1]) ** 2
        determinant_difference = (det(m) - det(n)) ** 2
        full_difference = frobenius_sq_difference(m, n)
        assert full_difference == 4 * full_defect
        assert full_difference <= 2 * row_difference + determinant_difference
        assert (
            2 * row_difference + determinant_difference - full_difference
            == 2 * (1 - determinant_product) * (1 - row_dot)
        )
        type_ledger[(row_dot, determinant_product, full_defect, scalar_sum)] += 1

    assert equality_cases == 40
    assert type_ledger == Counter({
        (1, 1, Fraction(0), 0): 8,
        (1, -1, Fraction(1), 2): 8,
        (0, 1, Fraction(1), 2): 16,
        (0, -1, Fraction(1), 4): 16,
        (-1, 1, Fraction(2), 4): 8,
        (-1, -1, Fraction(1), 6): 8,
    })

    # Sharp row coefficient: determinant error vanishes.
    minus_identity = negate(IDENTITY)
    assert det(IDENTITY) == det(minus_identity)
    assert frobenius_sq_difference(IDENTITY, minus_identity) == 8
    assert (
        2
        * ((IDENTITY[0] - minus_identity[0]) ** 2
           + (IDENTITY[1] - minus_identity[1]) ** 2)
        == 8
    )

    # Sharp determinant coefficient: first-row error vanishes.
    assert IDENTITY[:2] == REFLECTION[:2]
    assert frobenius_sq_difference(IDENTITY, REFLECTION) == 4
    assert (det(IDENTITY) - det(REFLECTION)) ** 2 == 4


def haar_normalization() -> None:
    # Four normalized real matrix coefficients are orthonormal.
    for entry in range(4):
        assert sum(g[entry] for g in D8) == 0
        for other in range(4):
            gram = Fraction(
                sum(2 * g[entry] * g[other] for g in D8),
                len(D8),
            )
            assert gram == (1 if entry == other else 0)

    determinants = tuple(det(g) for g in D8)
    assert sum(determinants) == 0
    assert set(determinants) == {-1, 1}
    assert Fraction(sum(x * x for x in determinants), len(D8)) == 1


def exact_square_and_constants() -> None:
    unequal = 0
    for a, b, c, d in product(D8, repeat=4):
        row_major = mul(mul(mul(a, b), c), d)
        column_major = mul(mul(mul(a, c), b), d)
        if row_major != column_major:
            unequal += 1
    assert Fraction(unequal, len(D8) ** 4) == Fraction(3, 8)

    # Every unequal D8 pair has full score <=0 and defect >=1.
    unequal_defects = Counter()
    for m, n in product(D8, repeat=2):
        if m != n:
            defect = 1 - normalized_full_score(m, n)
            assert defect >= 1
            unequal_defects[defect] += 1
    assert unequal_defects == Counter({Fraction(1): 48, Fraction(2): 8})

    failure_mass_sum = Fraction(3, 8)
    full_defect_sum = failure_mass_sum
    scalar_defect_sum = 2 * full_defect_sum
    assert scalar_defect_sum == Fraction(3, 4)
    assert scalar_defect_sum / 18 == Fraction(1, 24)
    assert 1 - scalar_defect_sum / 18 == Fraction(23, 24)

    # Generic R-717-only fallback.
    delta_f = Fraction(3)
    d, r = 2, 3
    r717_full_sum = delta_f / (4 * d * r)
    assert r717_full_sum == Fraction(1, 8)
    r717_scalar_sum = 2 * r717_full_sum
    assert r717_scalar_sum == Fraction(1, 4)
    assert r717_scalar_sum / 18 == Fraction(1, 72)
    assert 1 - r717_scalar_sum / 18 == Fraction(71, 72)

    # Exact TV and generic Frobenius ledgers on an exact rational probe.
    delta = Fraction(1, 16)
    discrete_total = 2 * (Fraction(3, 8) - delta)
    assert discrete_total == Fraction(5, 8)
    assert 1 - discrete_total / 18 == Fraction(139, 144)

    frobenius_l = 3 - 8 * delta
    fallback_total = frobenius_l / 12
    assert fallback_total == Fraction(5, 24)
    assert fallback_total < discrete_total
    assert fallback_total / 18 == frobenius_l / 216


def coupling_correlations(mapping) -> tuple[Fraction, Fraction, Fraction, Fraction]:
    q11 = Fraction(sum(2 * m[0] * mapping(m)[0] for m in D8), len(D8))
    q12 = Fraction(sum(2 * m[1] * mapping(m)[1] for m in D8), len(D8))
    determinant = Fraction(sum(det(m) * det(mapping(m)) for m in D8), len(D8))
    full = sum((normalized_full_score(m, mapping(m)) for m in D8), Fraction()) / len(D8)
    assert set(mapping(m) for m in D8) == set(D8)
    return q11, q12, determinant, full


def minimality_firewalls() -> None:
    # Remove determinant: left reflection fixes both first-row entries.
    remove_det = lambda m: mul(REFLECTION, m)
    assert coupling_correlations(remove_det) == (
        Fraction(1), Fraction(1), Fraction(-1), Fraction(0)
    )

    # Remove Q12: fix diagonals and negate off-diagonals.
    def remove_q12(m: Matrix) -> Matrix:
        return m if m[1] == 0 else negate(m)

    assert coupling_correlations(remove_q12) == (
        Fraction(1), Fraction(-1), Fraction(1), Fraction(0)
    )

    # Remove Q11: fix off-diagonals and negate diagonals.
    def remove_q11(m: Matrix) -> Matrix:
        return m if m[0] == 0 else negate(m)

    assert coupling_correlations(remove_q11) == (
        Fraction(-1), Fraction(1), Fraction(1), Fraction(0)
    )


def fair_cube_typing() -> None:
    encoded = set()
    for x1, x2, x3, x4 in product((-1, 1), repeat=4):
        matrix = (
            (x1 * x2 + x2 * x3) // 2,
            (-x1 * x4 + x3 * x4) // 2,
            (x1 * x2 - x2 * x3) // 2,
            (x1 * x4 + x3 * x4) // 2,
        )
        assert matrix in D8
        encoded.add(matrix)
        assert det(matrix) == x2 * x4
        assert 2 * matrix[0] == x1 * x2 + x2 * x3
        assert 2 * matrix[1] == -x1 * x4 + x3 * x4
    assert encoded == set(D8)


def scope_markers() -> None:
    primary = Path(__file__).with_name("minimal_scalar_tomography_r722.md").read_text()
    required = (
        "sum_(six lines)(d_11+d_12+d_det)>=3/4",
        "some scalar correlation <=23/24",
        "total 18-scalar deficit >=1/4",
        "some scalar correlation <=71/72",
        "inclusion-minimal among these natural real",
        "arbitrary injective real coding",
        "det M=x_2x_4",
        "occurrence sector",
        "coherent hidden `D_8` variables",
        "one synchronized, correctly typed tomography dictionary",
        "one-transformation off-diagonal provenance",
    )
    for marker in required:
        assert marker in primary, marker


def main() -> None:
    tomography_pairs()
    haar_normalization()
    exact_square_and_constants()
    minimality_firewalls()
    fair_cube_typing()
    scope_markers()
    print("R-722 minimal scalar D8 tomography checks: PASS")
    print("exact square: total 18-scalar deficit >=3/4; one correlation <=23/24")
    print("R-717 fallback: total >=1/4; one correlation <=71/72")
    print("{Q11,Q12,det} inclusion-minimal in the typed real dictionary")


if __name__ == "__main__":
    main()
