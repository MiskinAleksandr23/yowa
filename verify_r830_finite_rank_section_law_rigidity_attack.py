#!/usr/bin/env python3
"""Finite exact checks for R-830.

The checker verifies the rank-two section-law examples, the projection-law
collision with trivial linear symmetry, minimal-presentation change-of-basis
algebra, a finite Grassmann-escape shadow, and the centered rank-two graph
restriction firewall.

It does not prove moving-graph identifiability, moving-base release, exclusion
of a fully lacunary attained decoder of Schmidt rank at least two, compact
algebraic descent, threefold mixing, or a graph-origin counterexample.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from itertools import permutations
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r830_finite_rank_section_law_rigidity_attack.md"

PINNED = {
    "r823_attained_graph_decoder_reroot_attack.md":
        "2b2814b8a51af4e4cb333c364a811eef19bbefd48378f0df05b079d492ebc237",
    "verify_r823_attained_graph_decoder_reroot_attack.py":
        "2caa8d2af4e3150f215f281f0a29d8c8f1bf5ad94c050a74f184cfd793ea53bd",
    "attained_graph_decoder_reroot_r823.sha256":
        "03931f93423b223fca7018a0299f20aecd4d70c2d5c5660bb9231fb92c3f7a68",
    "audit_r823_attained_graph_decoder_reroot_hostile.md":
        "1d1e2c922f711fd8d4b692b62e40925237e03c467b62a02fc475728baa9404f4",
    "verify_audit_r823_attained_graph_decoder_reroot_hostile.py":
        "c6fde03ee6203c59698edcdc65f5334c2eaeb18f729665281e3b50fab6a2f479",
    "audit_attained_graph_decoder_reroot_r823.sha256":
        "2c42bb2266d9d53b322cc3090fd16a4ecf03f5821aca8ad1dc240245e6b21da2",
    "zero_entropy_secret_factor_r487.md":
        "179da7830be86af69d80f9e560a3088bca15a3be6f8860fb10de421ff76735ee",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def matrix_rank(matrix) -> int:
    work = [[Fraction(value) for value in row] for row in matrix]
    row_count = len(work)
    column_count = len(work[0]) if work else 0
    rank = 0
    for column in range(column_count):
        pivot = next((row for row in range(rank, row_count)
                      if work[row][column]), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        pivot_value = work[rank][column]
        work[rank] = [value / pivot_value for value in work[rank]]
        for row in range(row_count):
            if row == rank or not work[row][column]:
                continue
            factor = work[row][column]
            work[row] = [left - factor * right
                         for left, right in zip(work[row], work[rank])]
        rank += 1
    return rank


def transpose(matrix):
    return [list(column) for column in zip(*matrix)]


def matmul(left, right):
    right_t = transpose(right)
    return [[sum(Fraction(a) * Fraction(b) for a, b in zip(row, column))
             for column in right_t]
            for row in left]


def hstack(left, right):
    return [list(a) + list(b) for a, b in zip(left, right)]


def dot(left, right):
    return sum(Fraction(a) * Fraction(b) for a, b in zip(left, right))


def quadratic(vector, matrix):
    image = [sum(Fraction(matrix[row][column]) * Fraction(vector[column])
                 for column in range(len(vector)))
             for row in range(len(vector))]
    return dot(vector, image)


def det2(left, right):
    return left[0] * right[1] - left[1] * right[0]


def map_from_two_pairs(p0, p1, q0, q1):
    determinant = det2(p0, p1)
    assert determinant
    inverse = (
        (Fraction(p1[1], determinant), Fraction(-p1[0], determinant)),
        (Fraction(-p0[1], determinant), Fraction(p0[0], determinant)),
    )
    target = ((Fraction(q0[0]), Fraction(q1[0])),
              (Fraction(q0[1]), Fraction(q1[1])))
    return tuple(tuple(value for value in row)
                 for row in matmul(target, inverse))


def apply2(matrix, point):
    return tuple(sum(matrix[row][column] * point[column]
                     for column in range(2))
                 for row in range(2))


def check_projection_collision_without_symmetry() -> None:
    points = ((-11, -7), (-7, 1), (1, 17), (17, -11))
    assert tuple(sum(point[column] for point in points)
                 for column in range(2)) == (0, 0)

    first_law = Counter(point[0] for point in points)
    second_law = Counter(point[1] for point in points)
    assert first_law == second_law == Counter((-11, -7, 1, 17))

    covariance = [[Fraction(sum(point[i] * point[j] for point in points), 4)
                   for j in range(2)] for i in range(2)]
    assert covariance == [[Fraction(115), Fraction(-25)],
                          [Fraction(-25), Fraction(115)]]
    assert covariance[0][0] * covariance[1][1] \
           - covariance[0][1] * covariance[1][0] == 12600

    incident = []
    for index, point in enumerate(points):
        values = sorted(abs(det2(point, other))
                        for other_index, other in enumerate(points)
                        if other_index != index)
        incident.append(tuple(values))
    assert incident == [
        (60, 180, 240),
        (60, 60, 120),
        (120, 180, 300),
        (60, 240, 300),
    ]
    assert len(set(incident)) == 4

    symmetries = []
    for permutation in permutations(range(4)):
        matrix = map_from_two_pairs(
            points[0], points[1],
            points[permutation[0]], points[permutation[1]],
        )
        if all(apply2(matrix, points[index]) == points[permutation[index]]
               for index in range(4)):
            symmetries.append((permutation, matrix))
    identity = ((Fraction(1), Fraction(0)),
                (Fraction(0), Fraction(1)))
    assert symmetries == [((0, 1, 2, 3), identity)]


def check_balanced_rank_two_ellipsoid() -> None:
    b_matrix = [
        [1, 1, -1, -1],
        [-1, 1, 1, -1],
        [-1, -1, 1, 1],
        [1, -1, -1, 1],
    ]
    g_values = [[1, 0], [0, 1], [-1, 0], [0, -1]]
    h_values = [[1, -1], [1, 1], [-1, 1], [-1, -1]]

    reconstructed = [[dot(g_value, h_value) for h_value in h_values]
                     for g_value in g_values]
    assert reconstructed == b_matrix
    assert matrix_rank(b_matrix) == 2
    assert all(sum(row) == 0 for row in b_matrix)
    assert all(sum(b_matrix[row][column] for row in range(4)) == 0
               for column in range(4))
    target_law = Counter({-1: 2, 1: 2})
    assert all(Counter(row) == target_law for row in b_matrix)
    assert all(Counter(b_matrix[row][column] for row in range(4)) == target_law
               for column in range(4))

    c_g = [[Fraction(sum(value[i] * value[j] for value in g_values), 4)
            for j in range(2)] for i in range(2)]
    c_h = [[Fraction(sum(value[i] * value[j] for value in h_values), 4)
            for j in range(2)] for i in range(2)]
    assert c_g == [[Fraction(1, 2), 0], [0, Fraction(1, 2)]]
    assert c_h == [[Fraction(1), 0], [0, Fraction(1)]]
    assert all(quadratic(g, c_h) == 1 for g in g_values)
    assert all(quadratic(h, c_g) == 1 for h in h_values)


def check_minimal_autotopy_algebra() -> None:
    # Rows are coefficient values.  The real version of
    # G_2=A G_1, H_2=A^{-T}H_1 becomes
    # G2_rows=G1_rows A^T and H2_rows=H1_rows A^{-1}.
    g1 = [[1, 0], [0, 1], [-1, -1]]
    h1 = [[2, 1], [-1, 2], [-1, -3]]
    change = [[2, 1], [1, 1]]
    inverse = [[1, -1], [-1, 2]]
    assert matmul(change, inverse) == [[1, 0], [0, 1]]

    g2 = matmul(g1, transpose(change))
    h2 = matmul(h1, inverse)
    kernel1 = matmul(g1, transpose(h1))
    kernel2 = matmul(g2, transpose(h2))
    assert kernel1 == kernel2
    assert matrix_rank(g1) == matrix_rank(g2) == 2
    assert matrix_rank(h1) == matrix_rank(h2) == 2
    assert matrix_rank(hstack(g1, g2)) == 2
    assert matrix_rank(hstack(h1, h2)) == 2


def check_grassmann_escape_shadow() -> None:
    # In the bilateral-shift model, E=span(delta_0,delta_2).  Its translates
    # by multiples of ten have pairwise orthogonal ranges, so projection
    # Hilbert-Schmidt distance squared is the maximal 2R=4.
    def packet(shift):
        return frozenset((shift, shift + 2))

    packets = [packet(10 * index) for index in range(20)]
    assert all(not (left & right)
               for index, left in enumerate(packets)
               for right in packets[index + 1:])
    rank = 2
    for index, left in enumerate(packets):
        for right in packets[index + 1:]:
            trace_overlap = len(left & right)
            distance_squared = 2 * rank - 2 * trace_overlap
            assert trace_overlap == 0
            assert distance_squared == 4


def check_rank_two_graph_restriction_firewall() -> None:
    m_kernel = [
        [1, 1, 1, -3],
        [1, 0, 0, -1],
        [1, 0, 0, -1],
        [-3, -1, -1, 5],
    ]
    n_kernel = [
        [1, 2, 0, -3],
        [2, 0, 0, -2],
        [0, 0, 0, 0],
        [-3, -2, 0, 5],
    ]
    assert m_kernel == transpose(m_kernel)
    assert n_kernel == transpose(n_kernel)
    assert all(sum(row) == 0 for row in m_kernel)
    assert all(sum(row) == 0 for row in n_kernel)
    assert all(sum(m_kernel[row][column] for row in range(4)) == 0
               for column in range(4))
    assert all(sum(n_kernel[row][column] for row in range(4)) == 0
               for column in range(4))
    assert matrix_rank(m_kernel) == matrix_rank(n_kernel) == 2

    diagonal_m = tuple(m_kernel[index][index] for index in range(4))
    diagonal_n = tuple(n_kernel[index][index] for index in range(4))
    assert diagonal_m == diagonal_n == (1, 0, 0, 5)

    # Distinct column spaces, and by symmetry distinct row spaces.
    assert matrix_rank(hstack(m_kernel, n_kernel)) == 3
    assert matrix_rank(hstack(transpose(m_kernel), transpose(n_kernel))) == 3

    difference_square_sum = sum(
        (m_kernel[row][column] - n_kernel[row][column]) ** 2
        for row in range(4) for column in range(4)
    )
    assert difference_square_sum == 8
    assert Fraction(difference_square_sum, 16) == Fraction(1, 2)
    graph_difference_square = sum(
        (m_kernel[index][index] - n_kernel[index][index]) ** 2
        for index in range(4)
    )
    assert graph_difference_square == 0


def check_report_scope() -> None:
    text = REPORT.read_text()
    required = (
        "**TWO STRICT POSITIVE SUBCASES / EXACT RANK-TWO FIREWALL / RESIDUAL OPEN.**",
        "G_finite-rank-moving-graph-identifiability",
        "Proposition 1.1 (complete section-law invariance)",
        "Proposition 2.1 (projection collision with trivial symmetry)",
        "conjugate(G_2)=B conjugate(G_1)",
        "Theorem 3.2 (product-base autotopies are impossible)",
        "Proposition 3.3 (finite Koopman packets escape in the Grassmannian)",
        "rank([M N])=3",
        "not claimed to be two Koopman translates",
        "not a graph-origin counterexample",
        "### Not proved here",
        "lacunary zero-entropy graph row",
        "does not exclude a fully lacunary attained decoder",
    )
    for needle in required:
        assert needle in text, needle


def main() -> None:
    check_pins()
    check_projection_collision_without_symmetry()
    check_balanced_rank_two_ellipsoid()
    check_minimal_autotopy_algebra()
    check_grassmann_escape_shadow()
    check_rank_two_graph_restriction_firewall()
    check_report_scope()
    print("R-830 finite-rank section-law rigidity checks: PASS")


if __name__ == "__main__":
    main()
