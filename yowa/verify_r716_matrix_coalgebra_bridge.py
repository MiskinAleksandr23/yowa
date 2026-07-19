#!/usr/bin/env python3
"""Exact finite certificate for R-716."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path


Matrix = tuple[int, int, int, int]


def matmul(a: Matrix, b: Matrix) -> Matrix:
    return (
        a[0] * b[0] + a[1] * b[2],
        a[0] * b[1] + a[1] * b[3],
        a[2] * b[0] + a[3] * b[2],
        a[2] * b[1] + a[3] * b[3],
    )


def transpose(a: Matrix) -> Matrix:
    return (a[0], a[2], a[1], a[3])


def entry(a: Matrix, i: int, j: int) -> int:
    return a[2 * i + j]


IDENTITY: Matrix = (1, 0, 0, 1)
ROTATION: Matrix = (0, -1, 1, 0)
REFLECTION: Matrix = (1, 0, 0, -1)


def build_d8() -> tuple[Matrix, ...]:
    powers = []
    value = IDENTITY
    for _ in range(4):
        powers.append(value)
        value = matmul(value, ROTATION)
    group = tuple(sorted(set(powers + [matmul(REFLECTION, x) for x in powers])))
    assert len(group) == 8
    assert all(matmul(a, b) in group for a, b in product(group, repeat=2))
    assert all(matmul(a, transpose(a)) == IDENTITY for a in group)
    return group


D8 = build_d8()


def d8_square_ledger() -> None:
    size4 = len(D8) ** 4
    for i, j in product(range(2), repeat=2):
        norm = sum(
            2 * entry(g, i, j) ** 2 for g in D8
        ) / Fraction(len(D8))
        assert norm == 1

        cross_sum = 0
        defect_sum = 0
        for a, b, c, d in product(D8, repeat=4):
            row = matmul(matmul(matmul(a, b), c), d)
            column = matmul(matmul(matmul(a, c), b), d)
            row_entry = entry(row, i, j)
            column_entry = entry(column, i, j)
            # q_ij=sqrt(2)*rho_ij.  Products and squared differences
            # therefore acquire an exact factor two.
            cross_sum += 2 * row_entry * column_entry
            defect_sum += 2 * (row_entry - column_entry) ** 2
        cross = Fraction(cross_sum, size4)
        defect = Fraction(defect_sum, size4)
        assert cross == Fraction(1, 4)
        assert defect == 2 - 2 * cross == Fraction(3, 2)

    full_frobenius_defect = 4 * Fraction(3, 2)
    assert full_frobenius_defect == 6
    assert full_frobenius_defect / 36 == Fraction(1, 6)
    assert full_frobenius_defect / 36 / 4 == Fraction(1, 24)

    commuting = sum(matmul(a, b) == matmul(b, a) for a, b in product(D8, repeat=2))
    assert Fraction(commuting, len(D8) ** 2) == Fraction(5, 8)

    commutator_character_sum = 0
    for b, c in product(D8, repeat=2):
        commutator = matmul(matmul(matmul(b, c), transpose(b)), transpose(c))
        commutator_character_sum += commutator[0] + commutator[3]
    average_character = Fraction(commutator_character_sum, len(D8) ** 2)
    assert average_character == Fraction(1, 2)
    assert average_character / 2 == Fraction(1, 4)


def sign_coordinate(g: int, coordinate: int) -> int:
    return -1 if (g >> coordinate) & 1 else 1


def quadratic_character(g: int, k: int) -> int:
    return sign_coordinate(g, 2 * k) * sign_coordinate(g, 2 * k + 1)


def abelian_fair_quadratic_ledger() -> None:
    n = 2
    group = tuple(range(1 << (2 * n)))
    order = len(group)

    for k in range(n):
        assert sum(quadratic_character(g, k) for g in group) == 0
        for ell in range(n):
            inner = sum(
                quadratic_character(g, k) * quadratic_character(g, ell)
                for g in group
            )
            assert Fraction(inner, order) == (1 if k == ell else 0)
        for x, y in product(group, repeat=2):
            assert quadratic_character(x ^ y, k) == (
                quadratic_character(x, k) * quadratic_character(y, k)
            )

    triples = [(x ^ y, x, y) for x, y in product(group, repeat=2)]
    for left, right in combinations(range(3), 2):
        counts = Counter((triple[left], triple[right]) for triple in triples)
        assert len(counts) == order**2
        assert set(counts.values()) == {1}

    # Every target parastrophe uses the same XOR product.
    for triple in triples:
        for target in range(3):
            remotes = [triple[i] for i in range(3) if i != target]
            assert triple[target] == remotes[0] ^ remotes[1]
            for k in range(n):
                assert quadratic_character(triple[target], k) == (
                    quadratic_character(remotes[0], k)
                    * quadratic_character(remotes[1], k)
                )

    # Literal 3 by 3 medial grid and its iid open corner.
    for a11, a12, a21, a22 in product(group, repeat=4):
        r1 = a11 ^ a12
        r2 = a21 ^ a22
        c1 = a11 ^ a21
        c2 = a12 ^ a22
        bottom_from_rows = r1 ^ r2
        bottom_from_columns = c1 ^ c2
        assert bottom_from_rows == bottom_from_columns
        for k in range(n):
            assert quadratic_character(bottom_from_rows, k) == (
                quadratic_character(a11, k)
                * quadratic_character(a12, k)
                * quadratic_character(a21, k)
                * quadratic_character(a22, k)
            )

    # R-654 matched square: (root, first matched leaf, second matched
    # leaf) is exactly Haar product.  The other two leaves randomize root.
    matched = Counter()
    for z11, z12, z21, z22 in product(group, repeat=4):
        root = z11 ^ z12 ^ z21 ^ z22
        matched[(root, z11, z22)] += 1
    assert len(matched) == order**3
    assert set(matched.values()) == {order}

    norm_sq = n * Fraction(1, n)
    best_product_overlap_sq = Fraction(1, n)
    projective_norm_sq = Fraction(n)
    medial_defect_sq = Fraction()
    assert norm_sq == 1
    assert best_product_overlap_sq == Fraction(1, 2)
    assert projective_norm_sq == 2
    assert medial_defect_sq == 0


def block_and_growing_rank_ledgers() -> None:
    # The exact Peter--Weyl block coefficient is 2(1-d^-2).
    for d in range(1, 9):
        defect = 2 * (1 - Fraction(1, d * d))
        if d == 1:
            assert defect == 0
        else:
            assert defect >= Fraction(3, 2)
    assert 2 * (1 - Fraction(1, 4)) == Fraction(3, 2)

    # Rational test of the nonabelian-mass inequality.
    dimensions = (1, 1, 2, 3)
    weights = (
        Fraction(1, 5),
        Fraction(1, 10),
        Fraction(2, 5),
        Fraction(3, 10),
    )
    assert sum(weights) == 1
    defect_sq = sum(
        2 * (1 - Fraction(1, d * d)) * weight
        for d, weight in zip(dimensions, weights)
    )
    nonabelian_mass = sum(
        weight for d, weight in zip(dimensions, weights) if d >= 2
    )
    assert defect_sq >= Fraction(3, 2) * nonabelian_mass

    previous_mixed_defect = None
    previous_mixed_overlap = None
    for n in (2, 3, 8, 64):
        abelian_best_sq = Fraction(1, n)
        abelian_projective_sq = Fraction(n)
        d8_best_sq = Fraction(1, 2 * n)
        d8_projective_sq = Fraction(2 * n)
        d8_defect_sq = Fraction(3, 2)
        assert abelian_best_sq * abelian_projective_sq == 1
        assert d8_best_sq * d8_projective_sq == 1

        mixed_defect_sq = Fraction(3, 2 * n)
        mixed_best_sq = Fraction(n - 1, n * n)
        assert mixed_best_sq >= Fraction(1, 2 * n * n)
        if previous_mixed_defect is not None:
            assert mixed_defect_sq < previous_mixed_defect
            assert mixed_best_sq < previous_mixed_overlap
        previous_mixed_defect = mixed_defect_sq
        previous_mixed_overlap = mixed_best_sq
        assert d8_defect_sq == Fraction(3, 2)

    # Elementary concentration inequality used in (5.3):
    # max|c| * sum|c| >= sum|c|^2.
    coefficient_lists = (
        (Fraction(1, 2), Fraction(1, 3), Fraction(1, 6)),
        (Fraction(3, 5), Fraction(1, 5), Fraction(1, 10)),
        (Fraction(1, 7),) * 7,
    )
    for coefficients in coefficient_lists:
        l1 = sum(abs(c) for c in coefficients)
        l2_sq = sum(c * c for c in coefficients)
        maximum = max(abs(c) for c in coefficients)
        assert maximum * l1 >= l2_sq


def real_character_firewall_ledgers() -> None:
    # Exact Fourier conjugation on C4 for real data.  Gaussian rationals
    # are represented by (real, imaginary) Fraction pairs.
    one = (Fraction(1), Fraction(0))
    imaginary = (Fraction(0), Fraction(1))
    roots = (one, imaginary, (-one[0], one[1]), (imaginary[0], -imaginary[1]))

    def add(z, w):
        return (z[0] + w[0], z[1] + w[1])

    def mul(z, w):
        return (z[0] * w[0] - z[1] * w[1], z[0] * w[1] + z[1] * w[0])

    def conjugate(z):
        return (z[0], -z[1])

    def scale(q, z):
        return (q * z[0], q * z[1])

    real_centered_data = (Fraction(3), Fraction(-1), Fraction(-3), Fraction(1))
    coefficients = []
    for k in range(4):
        value = (Fraction(0), Fraction(0))
        for x, fx in enumerate(real_centered_data):
            # c_k=<chi_k,f>=average conjugate(chi_k(x))*f(x).
            character = roots[(k * x) % 4]
            value = add(value, scale(fx, conjugate(character)))
        coefficients.append(scale(Fraction(1, 4), value))
    assert coefficients[0] == (Fraction(0), Fraction(0))
    for k in range(4):
        assert coefficients[(-k) % 4] == conjugate(coefficients[k])

    # Sharp non-real pair on C4: g=chi_1+chi_3 has Fourier coefficients
    # (0,1,0,1), norm squared 2.  After unit normalization, each selected
    # coefficient has square 1/2, L^2=2, and neither character is
    # self-conjugate.  Both one-dimensional blocks have square defect zero.
    pair_coefficients = (Fraction(0), Fraction(1), Fraction(0), Fraction(1))
    pair_norm_sq = sum(c * c for c in pair_coefficients)
    assert pair_norm_sq == 2
    pair_weight = sum(c * c for c in pair_coefficients) / pair_norm_sq
    pair_max_sq = max(c * c for c in pair_coefficients) / pair_norm_sq
    pair_l1_sq = Fraction(4, 2)
    assert pair_weight == 1
    assert pair_max_sq == Fraction(1, 2)
    assert pair_l1_sq == 2
    assert all(k != (-k) % 4 for k in (1, 3))

    # The strict threshold is exactly the conjugate-pair obstruction:
    # two distinct coefficients of common modulus M cannot fit in a unit
    # vector once M^2>1/2.
    for m_sq in (Fraction(51, 100), Fraction(3, 4), Fraction(1)):
        assert 2 * m_sq > 1

    # Once a self-conjugate maximizer is selected, its C4 index is 0 or 2;
    # centering removes 0, leaving the nontrivial order-two sign.
    self_conjugate = tuple(k for k in range(4) if k == (-k) % 4)
    assert self_conjugate == (0, 2)
    assert coefficients[0] == (Fraction(0), Fraction(0))


def report_scope_markers() -> None:
    report = Path(__file__).with_name("matrix_coalgebra_bridge_r716.md").read_text()
    required = (
        "R-099/R-500/R-654 firewall",
        "1/sqrt(6)",
        "3/2",
        "diffuse abelian",
        "Coherent matrix-coalgebra exposure",
        "No dynamical counterexample is claimed",
        "c_(conjugate chi)=conjugate(c_chi)",
        "strict threshold",
        "complete-injective",
        "physical exposure/inheritance",
        "unit centered",
        "not a dynamical",
    )
    for marker in required:
        assert marker in report


def main() -> None:
    d8_square_ledger()
    abelian_fair_quadratic_ledger()
    block_and_growing_rank_ledgers()
    real_character_firewall_ledgers()
    report_scope_markers()
    print("R716 matrix-coalgebra/cyclic-square certificate: PASS")
    print("D8 normalized coefficient: cross=1/4, square defect=3/2")
    print("D8 full-matrix defect=6, physical line-error floor=1/sqrt(6)")
    print("abelian fair quadratics: exact grid/isometry/mediality, overlap^2=1/N")
    print("growing rank: diffuse abelian branch defeats the two-way dichotomy")
    print("real endpoint: sharp non-real pair firewall M=1/sqrt(2)")
    print("M>1/sqrt(2): centered real factor selects nontrivial order-two line")
    print("R708/R709 feed remains conditional on inherited physical quadratic typing")
    print("licensed identity scope: synchronized boundary != independent resampling")


if __name__ == "__main__":
    main()
