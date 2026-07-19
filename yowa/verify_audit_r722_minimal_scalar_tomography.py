#!/usr/bin/env python3
"""Independent hostile checks for frozen R-722 scalar D8 tomography."""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path


SIGNS = (-1, 1)
GROUP = tuple((p, a, b) for p in (0, 1) for a in SIGNS for b in SIGNS)


def multiply(x, y):
    p, a, b = x
    q, c, d = y
    return p ^ q, c * (a if q == 0 else b), d * (b if q == 0 else a)


def matrix(g):
    p, a, b = g
    return ((a, 0), (0, b)) if p == 0 else ((0, b), (a, 0))


def determinant(g) -> int:
    p, a, b = g
    return ((-1) ** p) * a * b


def negate(g):
    p, a, b = g
    return p, -a, -b


def row(g):
    return matrix(g)[0]


def frobenius_sq(g, h) -> int:
    mg, mh = matrix(g), matrix(h)
    return sum((mg[i][j] - mh[i][j]) ** 2 for i in range(2) for j in range(2))


def full_score(g, h) -> Fraction:
    mg, mh = matrix(g), matrix(h)
    return Fraction(sum(mg[i][j] * mh[i][j] for i in range(2) for j in range(2)), 2)


def test_frozen_primary() -> None:
    root = Path(__file__).parent
    expected = {
        "minimal_scalar_tomography_r722.md":
            "98c08c978c8a545921a9df60310b3ec6e8d11c287f59860bb0809d478bb6a7c0",
        "verify_r722_minimal_scalar_tomography.py":
            "1891fa97ce6799eca065db92a5a37ae5536f91bf7b1c8cc806d68b734bb1d4f2",
    }
    for name, digest in expected.items():
        assert sha256((root / name).read_bytes()).hexdigest() == digest


def test_pointwise_tomography_and_constants() -> None:
    ledger = Counter()
    equality = 0
    codes = {}
    for g in GROUP:
        m = matrix(g)
        code = (m[0][0], m[0][1], determinant(g))
        assert code not in codes
        codes[code] = g
    assert len(codes) == 8

    for g, h in product(GROUP, repeat=2):
        u, v = row(g), row(h)
        a = u[0] * v[0] + u[1] * v[1]
        d = determinant(g) * determinant(h)
        score = full_score(g, h)
        full_defect = 1 - score
        scalar_defect = (
            1 - 2 * u[0] * v[0]
            + 1 - 2 * u[1] * v[1]
            + 1 - d
        )
        assert score == Fraction((1 + d) * a, 2)
        assert scalar_defect == 3 - 2 * a - d
        slack = scalar_defect - 2 * full_defect
        assert slack == (1 - d) * (1 - a) >= 0
        assert (slack == 0) == (d == 1 or a == 1)
        equality += slack == 0

        row_error = (u[0] - v[0]) ** 2 + (u[1] - v[1]) ** 2
        det_error = (determinant(g) - determinant(h)) ** 2
        assert frobenius_sq(g, h) == 4 * full_defect
        assert frobenius_sq(g, h) <= 2 * row_error + det_error
        assert 2 * row_error + det_error - frobenius_sq(g, h) == 2 * slack
        ledger[a, d, full_defect, scalar_defect] += 1

    assert equality == 40
    assert ledger == Counter({
        (1, 1, Fraction(0), 0): 8,
        (1, -1, Fraction(1), 2): 8,
        (0, 1, Fraction(1), 2): 16,
        (0, -1, Fraction(1), 4): 16,
        (-1, 1, Fraction(2), 4): 8,
        (-1, -1, Fraction(1), 6): 8,
    })

    identity = (0, 1, 1)
    minus_identity = negate(identity)
    reflection = (0, 1, -1)
    # Any separated inequality full<=alpha*row_error+beta*det_error
    # valid on all pairs must have alpha>=2 and beta>=1.
    assert determinant(identity) == determinant(minus_identity)
    assert frobenius_sq(identity, minus_identity) == 8
    assert sum((x - y) ** 2 for x, y in zip(row(identity), row(minus_identity))) == 4
    assert row(identity) == row(reflection)
    assert frobenius_sq(identity, reflection) == 4
    assert (determinant(identity) - determinant(reflection)) ** 2 == 4


def test_haar_normalization() -> None:
    observables = []
    for g in GROUP:
        first = row(g)
        observables.append((first[0], first[1], determinant(g)))
    for i in range(3):
        assert sum(values[i] for values in observables) == 0
        for j in range(3):
            factor = 2 if i < 2 and j < 2 else (1 if i == j == 2 else None)
            if factor is not None:
                gram = Fraction(sum(factor * values[i] * values[j]
                                    for values in observables), 8)
            else:
                # One normalized matrix entry contributes sqrt(2); its
                # mixed determinant moment vanishes, so test the rational
                # unscaled moment.
                gram = Fraction(sum(values[i] * values[j] for values in observables), 8)
            assert gram == (1 if i == j else 0)

    # Product of two independent Haar group elements is Haar.
    counts = Counter(multiply(g, h) for g, h in product(GROUP, repeat=2))
    assert counts == Counter({g: 8 for g in GROUP})


def test_common_square_strengthening() -> None:
    noncommuting_pairs = {
        (b, c) for b, c in product(GROUP, repeat=2)
        if multiply(b, c) != multiply(c, b)
    }
    assert len(noncommuting_pairs) == 24
    assert Fraction(len(noncommuting_pairs), 64) == Fraction(3, 8)

    unequal = 0
    for a, b, c, d in product(GROUP, repeat=4):
        row_major = multiply(multiply(multiply(a, b), c), d)
        col_major = multiply(multiply(multiply(a, c), b), d)
        assert (row_major != col_major) == ((b, c) in noncommuting_pairs)
        unequal += row_major != col_major
    assert Fraction(unequal, 8 ** 4) == Fraction(3, 8)

    unequal_scores = Counter()
    for g, h in product(GROUP, repeat=2):
        if g != h:
            defect = 1 - full_score(g, h)
            assert defect >= 1
            unequal_scores[defect] += 1
    assert unequal_scores == Counter({Fraction(1): 48, Fraction(2): 8})

    event_mass = Fraction(3, 8)
    total_scalar = 2 * event_mass
    assert total_scalar == Fraction(3, 4)
    assert total_scalar / 18 == Fraction(1, 24)
    assert 1 - total_scalar / 18 == Fraction(23, 24)

    delta_f = Fraction(3)
    generic_full = delta_f / (4 * 2 * 3)
    generic_scalar = 2 * generic_full
    assert generic_full == Fraction(1, 8)
    assert generic_scalar == Fraction(1, 4)
    assert generic_scalar / 18 == Fraction(1, 72)
    assert 1 - generic_scalar / 18 == Fraction(71, 72)

    for delta in (Fraction(0), Fraction(1, 32), Fraction(1, 8), Fraction(3, 8)):
        discrete = 2 * max(Fraction(0), Fraction(3, 8) - delta)
        frobenius_l = max(Fraction(0), Fraction(3) - 8 * delta)
        fallback = frobenius_l / 12
        assert discrete == max(Fraction(0), Fraction(3, 4) - 2 * delta)
        assert discrete >= fallback
        if delta <= Fraction(3, 8):
            assert 1 - discrete / 18 == Fraction(23, 24) + delta / 9


def coupling_scores(mapping):
    image = tuple(mapping(g) for g in GROUP)
    assert set(image) == set(GROUP)
    q11 = Fraction(sum(2 * row(g)[0] * row(mapping(g))[0] for g in GROUP), 8)
    q12 = Fraction(sum(2 * row(g)[1] * row(mapping(g))[1] for g in GROUP), 8)
    det_score = Fraction(sum(determinant(g) * determinant(mapping(g)) for g in GROUP), 8)
    block = sum((full_score(g, mapping(g)) for g in GROUP), Fraction()) / 8
    return q11, q12, det_score, block


def test_typed_inclusion_minimality() -> None:
    reflection = (0, 1, -1)
    remove_det = lambda g: multiply(reflection, g)

    def remove_q12(g):
        return g if g[0] == 0 else negate(g)

    def remove_q11(g):
        return g if g[0] == 1 else negate(g)

    assert coupling_scores(remove_det) == (1, 1, -1, 0)
    assert coupling_scores(remove_q12) == (1, -1, 1, 0)
    assert coupling_scores(remove_q11) == (-1, 1, 1, 0)


def test_fair_cube_typing() -> None:
    encoded = Counter()
    matrices = {matrix(g): g for g in GROUP}
    for x1, x2, x3, x4 in product(SIGNS, repeat=4):
        m = (
            ((x1 * x2 + x2 * x3) // 2, (-x1 * x4 + x3 * x4) // 2),
            ((x1 * x2 - x2 * x3) // 2, (x1 * x4 + x3 * x4) // 2),
        )
        assert m in matrices
        g = matrices[m]
        encoded[g] += 1
        assert determinant(g) == x2 * x4
        assert 2 * row(g)[0] == x1 * x2 + x2 * x3
        assert 2 * row(g)[1] == -x1 * x4 + x3 * x4
    assert encoded == Counter({g: 2 for g in GROUP})


def test_scope_markers() -> None:
    report = Path(__file__).with_name("minimal_scalar_tomography_r722.md").read_text()
    required = (
        "Both coefficients in (0.2) are optimal",
        "sum_(six lines)(d_11+d_12+d_det)>=3/4",
        "some scalar correlation <=23/24",
        "total 18-scalar deficit >=1/4",
        "some scalar correlation <=71/72",
        "inclusion-minimal among these natural real",
        "arbitrary injective real coding",
        "chi=det M=x_2x_4",
        "one synchronized, correctly typed tomography dictionary",
        "It does not create that",
        "lift or one-transformation off-diagonal provenance",
    )
    for marker in required:
        assert marker in report, marker


def main() -> None:
    test_frozen_primary()
    test_pointwise_tomography_and_constants()
    test_haar_normalization()
    test_common_square_strengthening()
    test_typed_inclusion_minimality()
    test_fair_cube_typing()
    test_scope_markers()
    print("R-722 independent hostile audit: PASS")
    print("pointwise tomography identity and optimal coefficients (2,1): PASS")
    print("D8 event strengthening: 18-scalar deficit >=3/4: PASS")
    print("TV and generic R-717 constants: PASS")
    print("typed dictionary inclusion-minimality and determinant firewall: PASS")


if __name__ == "__main__":
    main()
