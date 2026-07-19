#!/usr/bin/env python3
"""Independent exact checks for the R-833 hostile audit of R-830.

The checker verifies the repaired primary pins, a complete iid process-law
disintegration shadow, bounded minimal rank-two ellipsoids, the projection
collision and trivial symmetry, complex GL_R conjugation in minimal
presentations, Grassmann escape, the exact graph-restriction firewall, and
the residual scope.

It does not prove moving-graph identifiability, exclude the fully lacunary
rank-at-least-two decoder, prove multiple mixing, or construct a graph-origin
counterexample.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
PRIMARY_REPORT = ROOT / "r830_finite_rank_section_law_rigidity_attack.md"
AUDIT_REPORT = ROOT / "audit_r830_finite_rank_section_law_hostile.md"

PINNED = {
    "r830_finite_rank_section_law_rigidity_attack.md":
        "0a39fa97e04f34ebf8fba3ccaa4b008ded82231fe346255d18763af63367ef75",
    "verify_r830_finite_rank_section_law_rigidity_attack.py":
        "2fa9f784fcffeafce3ff2cec88d2d266f7cd199b54164182beba0161e869e8a5",
    "finite_rank_section_law_rigidity_r830.sha256":
        "5f65a9609603c5bc07fccc80377004cdedf05c80831772b47999825db884f33c",
    "r823_attained_graph_decoder_reroot_attack.md":
        "2b2814b8a51af4e4cb333c364a811eef19bbefd48378f0df05b079d492ebc237",
    "audit_r823_attained_graph_decoder_reroot_hostile.md":
        "1d1e2c922f711fd8d4b692b62e40925237e03c467b62a02fc475728baa9404f4",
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
    work = [[F(value) for value in row] for row in matrix]
    rows = len(work)
    columns = len(work[0]) if work else 0
    rank = 0
    for column in range(columns):
        pivot = next((row for row in range(rank, rows) if work[row][column]), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        pivot_value = work[rank][column]
        work[rank] = [value / pivot_value for value in work[rank]]
        for row in range(rows):
            if row == rank or not work[row][column]:
                continue
            factor = work[row][column]
            work[row] = [left - factor * right
                         for left, right in zip(work[row], work[rank])]
        rank += 1
    return rank


def transpose(matrix):
    return [list(column) for column in zip(*matrix)]


def hstack(left, right):
    return [list(a) + list(b) for a, b in zip(left, right)]


def dot(left, right):
    return sum((a * b for a, b in zip(left, right)), 0)


BALANCED = (
    (1, 1, -1, -1),
    (-1, 1, 1, -1),
    (-1, -1, 1, 1),
    (1, -1, -1, 1),
)


def check_complete_iid_process_disintegration_shadow() -> None:
    # At one time every row and column has the same balanced output law.
    target_one = Counter((-1, -1, 1, 1))
    assert all(Counter(row) == target_one for row in BALANCED)
    assert all(Counter(BALANCED[y][z] for y in range(4)) == target_one
               for z in range(4))

    # For a two-time iid lift, the full two-coordinate decoder process is
    # independent of the complete two-coordinate Y input, and dually Z.
    joint_d_y = Counter()
    joint_d_z = Counter()
    d_law = Counter()
    y_law = Counter()
    z_law = Counter()
    for y_name in product(range(4), repeat=2):
        for z_name in product(range(4), repeat=2):
            d_name = tuple(BALANCED[y_name[t]][z_name[t]] for t in range(2))
            joint_d_y[(d_name, y_name)] += 1
            joint_d_z[(d_name, z_name)] += 1
            d_law[d_name] += 1
            y_law[y_name] += 1
            z_law[z_name] += 1
    total = 4 ** 4
    for (d_name, y_name), count in joint_d_y.items():
        assert count * total == d_law[d_name] * y_law[y_name]
    for (d_name, z_name), count in joint_d_z.items():
        assert count * total == d_law[d_name] * z_law[z_name]


def quadratic(vector, matrix):
    image = [sum((F(matrix[i][j]) * F(vector[j]) for j in range(len(vector))), F(0))
             for i in range(len(vector))]
    return sum((F(vector[i]) * image[i] for i in range(len(vector))), F(0))


def check_bounded_minimal_rank_two_ellipsoids() -> None:
    g_values = ((1, 0), (0, 1), (-1, 0), (0, -1))
    h_values = ((1, -1), (1, 1), (-1, 1), (-1, -1))
    reconstructed = tuple(
        tuple(dot(g, h) for h in h_values)
        for g in g_values
    )
    assert reconstructed == BALANCED
    assert matrix_rank(reconstructed) == 2
    assert matrix_rank(g_values) == matrix_rank(h_values) == 2
    assert all(sum(values[index] for values in g_values) == 0 for index in range(2))
    assert all(sum(values[index] for values in h_values) == 0 for index in range(2))

    c_g = [[F(sum(g[i] * g[j] for g in g_values), 4) for j in range(2)]
           for i in range(2)]
    c_h = [[F(sum(h[i] * h[j] for h in h_values), 4) for j in range(2)]
           for i in range(2)]
    assert c_g == [[F(1, 2), F(0)], [F(0), F(1, 2)]]
    assert c_h == [[F(1), F(0)], [F(0), F(1)]]
    assert c_g[0][0] * c_g[1][1] - c_g[0][1] * c_g[1][0] > 0
    assert c_h[0][0] * c_h[1][1] - c_h[0][1] * c_h[1][0] > 0
    assert all(quadratic(g, c_h) == 1 for g in g_values)
    assert all(quadratic(h, c_g) == 1 for h in h_values)


def det2(left, right):
    return left[0] * right[1] - left[1] * right[0]


def map_from_basis(p0, p1, q0, q1):
    determinant = det2(p0, p1)
    inverse = (
        (F(p1[1], determinant), F(-p1[0], determinant)),
        (F(-p0[1], determinant), F(p0[0], determinant)),
    )
    return (
        (q0[0] * inverse[0][0] + q1[0] * inverse[1][0],
         q0[0] * inverse[0][1] + q1[0] * inverse[1][1]),
        (q0[1] * inverse[0][0] + q1[1] * inverse[1][0],
         q0[1] * inverse[0][1] + q1[1] * inverse[1][1]),
    )


def apply2(matrix, point):
    return tuple(sum((matrix[i][j] * point[j] for j in range(2)), F(0))
                 for i in range(2))


def check_projection_collision_and_trivial_symmetry() -> None:
    points = ((-11, -7), (-7, 1), (1, 17), (17, -11))
    assert tuple(sum(point[index] for point in points) for index in range(2)) == (0, 0)
    assert Counter(point[0] for point in points) == Counter(point[1] for point in points)

    incident = tuple(
        tuple(sorted(abs(det2(point, other))
                     for j, other in enumerate(points) if j != i))
        for i, point in enumerate(points)
    )
    assert incident == (
        (60, 180, 240),
        (60, 60, 120),
        (120, 180, 300),
        (60, 240, 300),
    )
    assert len(set(incident)) == 4

    symmetries = []
    for permutation in permutations(range(4)):
        matrix = map_from_basis(
            points[0], points[1],
            points[permutation[0]], points[permutation[1]],
        )
        if all(apply2(matrix, points[i]) == points[permutation[i]] for i in range(4)):
            symmetries.append(permutation)
    assert symmetries == [(0, 1, 2, 3)]


def matvec(matrix, vector):
    return tuple(sum((matrix[i][j] * vector[j] for j in range(len(vector))), 0)
                 for i in range(len(matrix)))


def kernel(g_values, h_values):
    return tuple(
        tuple(sum((g.conjugate() * h for g, h in zip(g_value, h_value)), 0)
              for h_value in h_values)
        for g_value in g_values
    )


def check_complex_minimal_autotopy_conjugation() -> None:
    g1 = ((1 + 0j, 0j), (0j, 1 + 0j), (1 + 1j, 2 + 0j))
    h1 = ((1 + 0j, 1 + 0j), (1j, 2 + 0j), (2 + 0j, -1j))
    a = ((1 + 0j, 1j), (0j, 2 + 0j))
    # (A^*)^{-1} for A=[[1,i],[0,2]].
    a_inverse_star = ((1 + 0j, 0j), (0.5j, 0.5 + 0j))
    b = tuple(tuple(value.conjugate() for value in row) for row in a)

    g2 = tuple(matvec(a, value) for value in g1)
    h2 = tuple(matvec(a_inverse_star, value) for value in h1)
    assert kernel(g1, h1) == kernel(g2, h2)

    # The repaired left-slice statement is bar(G2)=bar(A)bar(G1).
    for before, after in zip(g1, g2):
        conjugated_before = tuple(value.conjugate() for value in before)
        conjugated_after = tuple(value.conjugate() for value in after)
        assert matvec(b, conjugated_before) == conjugated_after

    # The first two G1 values are a basis, so the two corresponding G2
    # values recover the columns of A and make the change unique.
    assert g2[0] == (a[0][0], a[1][0])
    assert g2[1] == (a[0][1], a[1][1])


def check_grassmann_escape_shadow() -> None:
    rank = 3
    packets = [frozenset((20 * n, 20 * n + 2, 20 * n + 7)) for n in range(12)]
    for index, left in enumerate(packets):
        for right in packets[index + 1:]:
            overlap_trace = len(left & right)
            distance_squared = 2 * rank - 2 * overlap_trace
            assert overlap_trace == 0
            assert distance_squared == 2 * rank


def check_rank_two_graph_restriction_firewall() -> None:
    m = (
        (1, 1, 1, -3),
        (1, 0, 0, -1),
        (1, 0, 0, -1),
        (-3, -1, -1, 5),
    )
    n = (
        (1, 2, 0, -3),
        (2, 0, 0, -2),
        (0, 0, 0, 0),
        (-3, -2, 0, 5),
    )
    assert all(sum(row) == 0 for row in m)
    assert all(sum(row) == 0 for row in n)
    assert m == tuple(tuple(row) for row in transpose(m))
    assert n == tuple(tuple(row) for row in transpose(n))
    assert matrix_rank(m) == matrix_rank(n) == 2
    assert tuple(m[i][i] for i in range(4)) == tuple(n[i][i] for i in range(4))
    assert matrix_rank(hstack(m, n)) == 3
    assert matrix_rank(hstack(transpose(m), transpose(n))) == 3
    square_sum = sum((m[i][j] - n[i][j]) ** 2 for i in range(4) for j in range(4))
    assert square_sum == 8
    assert F(square_sum, 16) == F(1, 2)
    assert sum((m[i][i] - n[i][i]) ** 2 for i in range(4)) == 0


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_scope() -> None:
    primary = normalized(PRIMARY_REPORT)
    audit = normalized(AUDIT_REPORT)
    primary_required = (
        "span of the components of `conjugate(g_i)`",
        "conjugate(g_2)=b conjugate(g_1)",
        "h_2=a^(-*)h_1",
        "complete section-law invariance",
        "finite koopman packets escape in the grassmannian",
        "are not claimed to be two koopman translates",
        "they test only noninjectivity of singular graph restriction",
        "does not exclude a fully lacunary attained decoder",
        "graph-origin counterexample",
    )
    for phrase in primary_required:
        assert phrase in primary, phrase

    audit_required = (
        "accepted after one conjugation-typing repair",
        "conjugation/right action a^(-*); verified",
        "rank-two firewall is an actual koopman/graph counterexample; false",
        "fully lacunary attained decoder of rank at least two; open",
        "threefold/multiple mixing theorem; open",
        "graph-origin counterexample; none",
    )
    for phrase in audit_required:
        assert phrase in audit, phrase


def main() -> None:
    check_pins()
    check_complete_iid_process_disintegration_shadow()
    check_bounded_minimal_rank_two_ellipsoids()
    check_projection_collision_and_trivial_symmetry()
    check_complex_minimal_autotopy_conjugation()
    check_grassmann_escape_shadow()
    check_rank_two_graph_restriction_firewall()
    check_scope()
    print("R-833 hostile audit of R-830: PASS")
    print("verified: process sections, complex GL_R autotopy, Grassmann/firewall")
    print("scope: moving-graph identifiability and theorem remain open")


if __name__ == "__main__":
    main()
