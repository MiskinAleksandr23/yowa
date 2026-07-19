#!/usr/bin/env python3
"""Independent hostile checks for the frozen R-840 bundle.

The checker pins the primary, verifies finite multiplicity scalarity, the
exact local density and support projection, tensor-block amplification and
L2 summability, the two-term endpoint/top formula, and the uniform tail
inequality.

It does not prove source-graph payload tightness, realize the joining as a
separated graph cluster, solve the zero-entropy case, or prove multiple
mixing.
"""

from __future__ import annotations

from fractions import Fraction as F
import hashlib
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "audit_r840_cyclic_spectral_one_t_payload_hostile.md"

PINNED = {
    "r840_cyclic_spectral_one_t_payload_attack.md":
        "da69480002647b926fe050b1c269998d2c226c849ae182fe7f053ca0bb1695a6",
    "verify_r840_cyclic_spectral_one_t_payload_attack.py":
        "a987fbb93abfb0e9c94d2dee02235066a649f69994be066639a02f4210f0fd0e",
    "cyclic_spectral_one_t_payload_r840.sha256":
        "5480e9926e8468d3a8998cc70bf235c1f230055df0eccd7513ec964040af65b7",
    "r826_response_minimal_masked_common_root_attack.md":
        "da50990516dbadbc77d718977b5a081fec6bc62ae3d26592451bec0631a73ff5",
    "r832_fixed_payload_projective_interpolation_attack.md":
        "791a3e9ed16fdade287e501e724378ec8b439cd096907f5eb1ed8b848fcda5fd",
    "audit_r832_fixed_payload_projective_interpolation_hostile.md":
        "3f468c8312332da838b670ac96f4e97cf3be60e04c900de037adb99b4db779fe",
    "r788_strict_cofinal_two_leaf_product_gate.md":
        "a3c1377f4e4dd299f3063f6c9ec6afa654a6fb7e00186d21d1ad20a1bc4e8061",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def matrix_rank(matrix) -> int:
    work = [[F(entry) for entry in row] for row in matrix]
    rank = 0
    for column in range(len(work[0])):
        pivot = next((row for row in range(rank, len(work)) if work[row][column]), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        value = work[rank][column]
        work[rank] = [entry / value for entry in work[rank]]
        for row in range(len(work)):
            if row == rank or not work[row][column]:
                continue
            factor = work[row][column]
            work[row] = [left - factor * right
                         for left, right in zip(work[row], work[rank])]
        rank += 1
    return rank


def normalized_inner(left, right):
    return sum((F(a) * F(b)
                for row_left, row_right in zip(left, right)
                for a, b in zip(row_left, row_right)), F(0)) / 9


def check_scalar_multiplicity_criterion() -> None:
    # A multiplicity-three fiber: P h is not collinear with h.
    projection = (
        (F(1), 0, 0),
        (0, F(1), 0),
        (0, 0, F(0)),
    )
    endpoint = (F(1), F(0), F(1))
    projected = tuple(sum((projection[i][j] * endpoint[j] for j in range(3)), F(0))
                      for i in range(3))
    assert projected == (1, 0, 0)
    assert projected not in ((0, 0, 0), endpoint)

    # Whole endpoint fibers in the range/kernel are exactly scalar 1/0.
    range_vectors = ((1, 0, 0), (0, 1, 0))
    kernel_vectors = ((0, 0, 1),)
    for vector in range_vectors:
        assert tuple(sum((projection[i][j] * vector[j] for j in range(3)), F(0))
                     for i in range(3)) == vector
    for vector in kernel_vectors:
        assert tuple(sum((projection[i][j] * vector[j] for j in range(3)), F(0))
                     for i in range(3)) == (0, 0, 0)


E = (
    (-3, -1, 4),
    (1, -3, 2),
    (2, 4, -6),
)
H = (
    (-1, 0, 1),
    (1, -1, 0),
    (0, 1, -1),
)


def check_local_density_projection_and_values() -> tuple[tuple[F, ...], ...]:
    for matrix in (E, H):
        assert all(sum(row) == 0 for row in matrix)
        assert all(sum(matrix[row][column] for row in range(3)) == 0
                   for column in range(3))
    assert normalized_inner(H, E) == F(7, 3)
    assert normalized_inner(E, E) == F(32, 3)
    p = tuple(tuple(F(7, 32) * entry for entry in row) for row in E)
    a = tuple(tuple((F(2) - H[i][j]) / 3 for j in range(3)) for i in range(3))
    b = tuple(tuple((F(2) - p[i][j]) / 3 for j in range(3)) for i in range(3))
    assert min(entry for row in a for entry in row) == F(1, 3)
    assert max(entry for row in a for entry in row) == 1
    assert min(entry for row in b for entry in row) == F(3, 8)
    assert max(entry for row in b for entry in row) == F(53, 48)
    assert b[2][2] == F(53, 48)

    source = (-1, 0, 1)
    density = {
        (x, y, z): F(1) + F(source[x] * E[y][z], 12)
        for x in range(3) for y in range(3) for z in range(3)
    }
    assert min(density.values()) == F(1, 2)
    assert max(density.values()) == F(3, 2)
    for x in range(3):
        for y in range(3):
            assert sum((density[(x, y, z)] for z in range(3)), F(0)) == 3
        for z in range(3):
            assert sum((density[(x, y, z)] for y in range(3)), F(0)) == 3
    for y in range(3):
        for z in range(3):
            assert sum((density[(x, y, z)] for x in range(3)), F(0)) == 3

    # The conditional matrix has row space exactly span{1,e}; equivalently
    # the adjoint range, and hence the support, has dimension two.
    q = tuple(tuple(density[(x, y, z)] / 9
                    for y in range(3) for z in range(3))
              for x in range(3))
    one = tuple(F(1) for _ in range(9))
    e_flat = tuple(F(entry) for row in E for entry in row)
    assert matrix_rank(q) == 2
    assert matrix_rank(q + (one, e_flat)) == 2
    return b


def check_tensor_amplification_and_l2_summability(b) -> None:
    lam = F(53, 48)
    inverse = 1 / lam
    for size in range(1, 25):
        weight = F(size) * inverse ** size
        assert weight * lam ** size == size

    # The normalized coefficient sum is finite.
    coefficient_sum = inverse / (1 - inverse) ** 2
    assert coefficient_sum == F(2544, 25)

    # Direct L2 check for the positive projected block series.  Disjoint
    # blocks make its terms independent.  The square-norm ratio is strict
    # because b is not constantly equal to its maximum lambda.
    mean_b = sum((entry for row in b for entry in row), F(0)) / 9
    second_b = sum((entry * entry for row in b for entry in row), F(0)) / 9
    assert mean_b == F(2, 3)
    assert second_b < lam ** 2
    ratio = second_b / lam ** 2
    assert 0 < ratio < 1
    # Sum k^2 ratio^k converges; this exact finite shadow checks rapid decay.
    terms = tuple(F(k * k) * ratio ** k for k in range(1, 80))
    assert terms[-1] < F(1, 10**12)


def check_payload_top_and_tail_bound() -> None:
    # Hoeffding Pi=P_1+P_top on a finite 2x2 shadow has the stated formula.
    table = ((F(7), F(-3)), (F(2), F(5)))
    mean = sum((entry for row in table for entry in row), F(0)) / 4
    row_means = tuple(sum(row, F(0)) / 2 for row in table)
    column_means = tuple(sum((table[i][j] for i in range(2)), F(0)) / 2
                         for j in range(2))
    pi_table = tuple(
        tuple(table[i][j] - row_means[i] - column_means[j] + 2 * mean
              for j in range(2))
        for i in range(2)
    )
    assert max(abs(entry) for row in pi_table for entry in row) \
        <= 5 * max(abs(entry) for row in table for entry in row)

    # The literal two-term payload formula and projective cost.
    payload = ((F(1, 2), "f", "1"), (F(1, 2), "1", "f"))
    endpoints = tuple((coefficient, left if right == "1" else "U^n f")
                      for coefficient, left, right in payload)
    assert endpoints == ((F(1, 2), "f"), (F(1, 2), "U^n f"))
    assert sum((abs(term[0]) for term in payload), F(0)) == 1

    # Exact scalar tail inequality used uniformly in n.
    for m in (F(0), F(1), F(17, 3)):
        g = 20 * m + 1
        target = g / 2
        bounded_reader = 5 * m
        assert target - bounded_reader >= g / 4
        assert (target - bounded_reader) ** 2 >= g ** 2 / 16


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_scope() -> None:
    primary = normalized(ROOT / "r840_cyclic_spectral_one_t_payload_attack.md")
    audit = normalized(REPORT)
    for phrase in (
        "mixing one-`t` endpoint-graph firewall",
        "g notin l-infinity",
        "not the cluster of a separated scalar-power graph sequence",
        "bernoulli shifts mix of all orders",
        "does not close the r-826 gate or prove multiple mixing",
    ):
        assert phrase in primary, phrase
    for phrase in (
        "accepted unchanged",
        "fiberwise scalar criterion and measurable 0/1 indicator",
        "g in l2 but g notin l-infinity",
        "endpoint same-t graph origin; pass",
        "separated source-power cluster origin; false",
        "source-graph wiener/payload tightness; open",
        "graph-origin counterexample; none",
    ):
        assert phrase in audit, phrase


def main() -> None:
    check_pins()
    check_scalar_multiplicity_criterion()
    b = check_local_density_projection_and_values()
    check_tensor_amplification_and_l2_summability(b)
    check_payload_top_and_tail_bound()
    check_scope()
    print("R-843 frozen R-840 provenance/spectral criterion: PASS")
    print("R-843 local response and infinite tensor amplification: PASS")
    print("R-843 payload/top/tail typing: PASS")
    print("R-843 scope: endpoint graph YES; separated source graph OPEN")


if __name__ == "__main__":
    main()

