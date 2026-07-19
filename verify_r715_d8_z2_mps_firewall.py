#!/usr/bin/env python3
"""Exact finite checks for R-715's D8 x C2 MPS and face firewalls."""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from pathlib import Path


Sign4 = tuple[int, int, int, int]
Mat2 = tuple[int, int, int, int]
GroupElt = tuple[Mat2, int]


def mm(a: Mat2, b: Mat2) -> Mat2:
    a00, a01, a10, a11 = a
    b00, b01, b10, b11 = b
    return (
        a00 * b00 + a01 * b10,
        a00 * b01 + a01 * b11,
        a10 * b00 + a11 * b10,
        a10 * b01 + a11 * b11,
    )


def mt(a: Mat2) -> Mat2:
    a00, a01, a10, a11 = a
    return a00, a10, a01, a11


IDENTITY_MATRIX: Mat2 = (1, 0, 0, 1)
IDENTITY: GroupElt = (IDENTITY_MATRIX, 1)


def gmul(a: GroupElt, b: GroupElt) -> GroupElt:
    return mm(a[0], b[0]), a[1] * b[1]


def ginv(a: GroupElt) -> GroupElt:
    # Every signed permutation matrix is orthogonal.
    return mt(a[0]), a[1]


def gprod(values: tuple[GroupElt, ...] | list[GroupElt]) -> GroupElt:
    out = IDENTITY
    for value in values:
        out = gmul(out, value)
    return out


def matrix_from_cube(x: Sign4) -> Mat2:
    x1, x2, x3, x4 = x
    # These are exactly Q_ab/sqrt(2), directly from the four formulas.
    return (
        (x1 * x2 + x2 * x3) // 2,
        (-x1 * x4 + x3 * x4) // 2,
        (x1 * x2 - x2 * x3) // 2,
        (x1 * x4 + x3 * x4) // 2,
    )


def encode(x: Sign4) -> GroupElt:
    return matrix_from_cube(x), x[0]


def decode(g: GroupElt) -> Sign4:
    matrix, epsilon = g
    m00, m01, m10, m11 = matrix
    if m01 == 0 and m10 == 0:
        sigma = 1
        tau0, tau1 = m00, m11
    else:
        sigma = -1
        tau0, tau1 = m10, m01
    return epsilon, tau0 * epsilon, sigma * epsilon, tau1 * sigma * epsilon


CUBES: tuple[Sign4, ...] = tuple(product((-1, 1), repeat=4))
GROUP: tuple[GroupElt, ...] = tuple(encode(x) for x in CUBES)
GROUP_INDEX = {g: i for i, g in enumerate(GROUP)}


def group_and_encoding() -> None:
    assert len(set(GROUP)) == 16
    assert all(decode(encode(x)) == x for x in CUBES)

    signed_permutations = {g[0] for g in GROUP}
    assert len(signed_permutations) == 8
    for matrix in signed_permutations:
        assert mm(matrix, mt(matrix)) == IDENTITY_MATRIX

    for a, b in product(GROUP, repeat=2):
        assert gmul(a, b) in GROUP_INDEX
        assert gmul(a, ginv(a)) == IDENTITY
        assert gmul(ginv(a), a) == IDENTITY
        assert decode(encode(decode(gmul(a, b)))) == decode(gmul(a, b))

    # Check the diagonal/off-diagonal formulas without using their derivation.
    for x in CUBES:
        x1, x2, x3, x4 = x
        matrix = matrix_from_cube(x)
        if x1 == x3:
            assert matrix == (x1 * x2, 0, 0, x1 * x4)
        else:
            assert matrix == (0, -x1 * x4, x1 * x2, 0)


def qfield_add(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
    # a0+a1*sqrt(2)
    return a[0] + b[0], a[1] + b[1]


def qfield_mul(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
    return a[0] * b[0] + 2 * a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def peter_weyl() -> None:
    # Function values are represented in Z[sqrt(2)].
    basis: list[list[tuple[int, int]]] = []

    # Eight one-dimensional characters.
    for alpha, beta, gamma in product((0, 1), repeat=3):
        values = []
        for x in CUBES:
            chi = (x[0] * x[2]) ** alpha
            chi *= (x[1] * x[3]) ** beta
            chi *= x[0] ** gamma
            values.append((chi, 0))
        basis.append(values)

    # Q_ab=sqrt(2)M_ab and epsilon Q_ab.
    for twist in (0, 1):
        for entry in range(4):
            values = []
            for x in CUBES:
                coefficient = matrix_from_cube(x)[entry]
                if twist:
                    coefficient *= x[0]
                values.append((0, coefficient))
            basis.append(values)

    assert len(basis) == 16
    for i, fi in enumerate(basis):
        for j, fj in enumerate(basis):
            total = (0, 0)
            for a, b in zip(fi, fj):
                total = qfield_add(total, qfield_mul(a, b))
            assert total == ((16 if i == j else 0), 0)

    # Full regular-character delta identity, including both 2D blocks.
    for g in GROUP:
        x = decode(g)
        char_sum = 0
        for alpha, beta, gamma in product((0, 1), repeat=3):
            char_sum += (
                (x[0] * x[2]) ** alpha
                * (x[1] * x[3]) ** beta
                * x[0] ** gamma
            )
        trace = g[0][0] + g[0][3]
        regular_character = char_sum + 2 * trace + 2 * x[0] * trace
        assert regular_character == (16 if g == IDENTITY else 0)


def graph_rows(r: int) -> tuple[tuple[GroupElt, ...], ...]:
    n = r - 1
    rows = []
    for inputs in product(GROUP, repeat=n):
        rows.append((gprod(inputs),) + inputs)
    return tuple(rows)


def graph_privacy_and_parastrophes() -> None:
    for r in (3, 4):
        rows = graph_rows(r)
        expected = 16 ** (r - 1)
        assert len(rows) == expected
        for missing in range(r):
            counts = Counter(
                tuple(GROUP_INDEX[row[i]] for i in range(r) if i != missing)
                for row in rows
            )
            assert len(counts) == expected
            assert set(counts.values()) == {1}

        for row in rows:
            assert row[0] == gprod(list(row[1:]))
            for k in range(1, r):
                left = gprod(list(row[1:k]))
                right = gprod(list(row[k + 1 :]))
                recovered = gmul(gmul(ginv(left), row[0]), ginv(right))
                assert recovered == row[k]


def imul(a: tuple[int, int, int, int], b: tuple[int, int, int, int]):
    return mm(a, b)


def frobenius_sq(a: tuple[int, int, int, int]) -> int:
    return sum(x * x for x in a)


def mps_ledger() -> None:
    boundary_a, boundary_b = 0, 1
    test_matrices = (
        (1, 0, 0, 0),
        (0, 1, 0, 0),
        (1, -1, 0, 1),
        (2, 1, -1, 1),
    )

    for n in range(1, 7):
        internal_paths = tuple(product((0, 1), repeat=max(0, n - 1)))
        words = []
        for path in internal_paths:
            indices = (boundary_a,) + path + (boundary_b,)
            word = tuple((indices[j], indices[j + 1]) for j in range(n))
            words.append(word)
        assert len(set(words)) == 2 ** (n - 1)

        coefficient_sq = Fraction(1, 2 ** (n - 1))
        assert len(words) * coefficient_sq == 1  # exact Hilbert norm squared
        projective_cost_sq = len(words) ** 2 * coefficient_sq
        assert projective_cost_sq == 2 ** (n - 1)
        injective_norm_sq = coefficient_sq
        assert projective_cost_sq * injective_norm_sq == 1

        # A compatible sequence of matrix units selects exactly one path,
        # attaining the coefficient/injective lower bound.
        chosen_word = words[-1]
        units = []
        for row, col in chosen_word:
            entries = [0, 0, 0, 0]
            entries[2 * row + col] = 1
            units.append(tuple(entries))
        matrix_product = IDENTITY_MATRIX
        for unit in units:
            matrix_product = imul(matrix_product, unit)
        assert matrix_product[2 * boundary_a + boundary_b] == 1
        assert all(frobenius_sq(unit) == 1 for unit in units)

    # Exact contraction and Frobenius upper bound on a deterministic family.
    for n in (2, 3, 4):
        families = (
            test_matrices[:n],
            tuple(test_matrices[(j + 1) % len(test_matrices)] for j in range(n)),
        )
        for matrices in families:
            matrix_product = IDENTITY_MATRIX
            for matrix in matrices:
                matrix_product = imul(matrix_product, matrix)
            entry = matrix_product[2 * boundary_a + boundary_b]
            cost_sq = 1
            for matrix in matrices:
                cost_sq *= frobenius_sq(matrix)
            assert entry * entry <= cost_sq


def rematched_key(row: tuple[GroupElt, ...], pi: tuple[int, ...], deleted: int):
    cubes = tuple(decode(g) for g in row)
    retained = []
    for i in range(len(row)):
        if i == deleted:
            continue
        # The rematched edge is R_i -- L_pi(i).
        retained.extend((cubes[i][1], cubes[i][3]))
        retained.extend((cubes[pi[i]][0], cubes[pi[i]][2]))
    assert len(retained) == 4 * (len(row) - 1)
    return tuple(retained)


def rematching_privacy() -> None:
    for r in (3, 4):
        rows = graph_rows(r)
        expected = 16 ** (r - 1)
        for pi in permutations(range(r)):
            for deleted in range(r):
                keys = {rematched_key(row, pi, deleted) for row in rows}
                assert len(keys) == expected

    # A larger cyclic regression at the first project-relevant odd size.
    r = 5
    rows = graph_rows(r)
    pi = tuple((i + 1) % r for i in range(r))
    expected = 16 ** (r - 1)
    for deleted in range(r):
        keys = {rematched_key(row, pi, deleted) for row in rows}
        assert len(keys) == expected

    # A frozen L/R orientation does not cover an unrelated same-side
    # matching simultaneously.  Delete (L_1,L_2) from
    # (L_0,R_0),(L_1,L_2),(R_1,R_2).  All R halves remain, exposing the
    # determinant character product.
    rows3 = graph_rows(3)
    bad_keys = set()
    for row in rows3:
        cubes = tuple(decode(g) for g in row)
        key = cubes[0] + (
            cubes[1][1],
            cubes[1][3],
            cubes[2][1],
            cubes[2][3],
        )
        bad_keys.add(key)
        determinant_word = 1
        for cube in cubes:
            determinant_word *= cube[1] * cube[3]
        assert determinant_word == 1
    assert len(bad_keys) == 96
    assert len(bad_keys) < 2**8


def typed_face_firewall() -> None:
    # Two independent address cells are enough to check the type mismatch.
    base = graph_rows(3)
    two_cell_lift = tuple(product(base, repeat=2))
    assert len(two_cell_lift) == 256**2

    # An internal address face is the preceding graph joining.
    internal_counts = Counter(
        tuple(GROUP_INDEX[g] for g in pair[0]) for pair in two_cell_lift
    )
    assert len(internal_counts) == 256
    assert set(internal_counts.values()) == {256}

    # An external role face is a fair product vector across address cells.
    for role in range(3):
        external_counts = Counter(
            (GROUP_INDEX[pair[0][role]], GROUP_INDEX[pair[1][role]])
            for pair in two_cell_lift
        )
        assert len(external_counts) == 16**2
        assert set(external_counts.values()) == {256}

    # The two objects cannot be silently identified: at one cell the graph
    # support has 16^2 atoms, whereas fair product on three roles has 16^3.
    assert len(base) == 16**2
    assert len(base) != 16**3


def square_obstruction() -> None:
    rotation: GroupElt = ((0, -1, 1, 0), 1)
    reflection: GroupElt = ((1, 0, 0, -1), 1)
    assert rotation in GROUP_INDEX and reflection in GROUP_INDEX
    assert gmul(rotation, reflection) != gmul(reflection, rotation)

    # r=3 open corner: h_12=a, h_21=b, all other entries identity.
    h11, h12 = IDENTITY, rotation
    h21, h22 = reflection, IDENTITY
    last_col_1 = ginv(gmul(h11, h12))
    last_col_2 = ginv(gmul(h21, h22))
    corner_from_column = ginv(gmul(last_col_1, last_col_2))

    last_row_1 = ginv(gmul(h11, h21))
    last_row_2 = ginv(gmul(h12, h22))
    corner_from_row = ginv(gmul(last_row_1, last_row_2))

    assert corner_from_column == gmul(reflection, rotation)
    assert corner_from_row == gmul(rotation, reflection)
    assert corner_from_column != corner_from_row

    # Exact commuting/noncommuting fraction; C2 does not change it.
    commuting = sum(gmul(a, b) == gmul(b, a) for a, b in product(GROUP, repeat=2))
    assert Fraction(commuting, len(GROUP) ** 2) == Fraction(5, 8)
    assert Fraction(len(GROUP) ** 2 - commuting, len(GROUP) ** 2) == Fraction(3, 8)


def primary_scope_markers() -> None:
    primary = Path(__file__).with_name("d8_z2_mps_firewall_r715.md").read_text()
    required = (
        "maximal overlap with n unit product factors",
        "one-dimensional representations",
        "the second two-dimensional block",
        "oldest/external face: fair product",
        "internal address face: preceding graph law",
        "does not exist for `D_8 x C_2`",
        "No off-diagonal origin from powers of one mixing transformation",
        "They are not a counterexample to multiple mixing",
    )
    for marker in required:
        assert marker in primary, marker


def main() -> None:
    group_and_encoding()
    peter_weyl()
    graph_privacy_and_parastrophes()
    mps_ledger()
    rematching_privacy()
    typed_face_firewall()
    square_obstruction()
    primary_scope_markers()
    print("R-715 D8 x C2 MPS/firewall checks: PASS")


if __name__ == "__main__":
    main()
