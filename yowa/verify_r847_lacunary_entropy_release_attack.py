#!/usr/bin/env python3
"""Deterministic checks for R-847.

The checker verifies the exact three-row Schur bridge, its non-isometric
moving-range version, the constant-modulus compressed cocycle algebra, the
nonconstant moving-multiplier identity on finite cyclic models, and the
binary logarithmic-entropy orthogonal-array firewall.

It does not prove the graph-origin wanderer/trace release, multiple mixing,
or a same-one-T counterexample.
"""

from __future__ import annotations

from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import hashlib
import math


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r847_lacunary_entropy_release_attack.md"

PINNED = {
    "r838_graph_origin_protected_feature_elimination_attack.md":
        "56187bcf6bff32f18916664d4580ba0530ac97af78cf4afec79007d47999fb59",
    "audit_r838_graph_origin_protected_feature_elimination_hostile.md":
        "b0f8013426b6154b04b1f16ebb92e33897a6c344f3d4794704ccc8ac247d47ff",
    "graph_origin_protected_feature_elimination_audited_r838.sha256":
        "31e0b0781f7b314a70e68ea4999f0882819a731be59590ad1465befe937bedbc",
    "r844_weighted_schmidt_cycle_release_attack.md":
        "24dd922264732b47f3137c0cb1eccaba2997f5b6ffcdb5263e6fb3943ffa8b73",
    "verify_r844_weighted_schmidt_cycle_release_attack.py":
        "48128da1dafbb313ded6e804ee566ebbef0c8b4fb7646bb52d0ad537c4abeb0d",
    "weighted_schmidt_cycle_release_r844.sha256":
        "4cce6097b7ee8ebb7bdce316811cfe5dafbc073f2f6305c6f255680599344627",
}


Matrix = tuple[tuple[F, ...], ...]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def identity(size: int) -> Matrix:
    return tuple(tuple(F(int(i == j)) for j in range(size))
                 for i in range(size))


def transpose(matrix: Matrix) -> Matrix:
    return tuple(tuple(matrix[j][i] for j in range(len(matrix)))
                 for i in range(len(matrix[0])))


def matmul(left: Matrix, right: Matrix) -> Matrix:
    columns = transpose(right)
    return tuple(
        tuple(sum((a * b for a, b in zip(row, column)), F(0))
              for column in columns)
        for row in left
    )


def add(left: Matrix, right: Matrix) -> Matrix:
    return tuple(tuple(a + b for a, b in zip(row_a, row_b))
                 for row_a, row_b in zip(left, right))


def sub(left: Matrix, right: Matrix) -> Matrix:
    return tuple(tuple(a - b for a, b in zip(row_a, row_b))
                 for row_a, row_b in zip(left, right))


def scale(value: F, matrix: Matrix) -> Matrix:
    return tuple(tuple(value * entry for entry in row) for row in matrix)


def diagonal(values: tuple[F, ...]) -> Matrix:
    return tuple(tuple(values[i] if i == j else F(0)
                       for j in range(len(values)))
                 for i in range(len(values)))


def inverse_diagonal(matrix: Matrix) -> Matrix:
    assert all(matrix[i][j] == 0
               for i in range(len(matrix)) for j in range(len(matrix))
               if i != j)
    return diagonal(tuple(1 / matrix[i][i] for i in range(len(matrix))))


def trace(matrix: Matrix) -> F:
    return sum((matrix[i][i] for i in range(len(matrix))), F(0))


def check_three_row_schur_bridge() -> None:
    theta_values = (F(1, 2), F(1, 3), F(1, 6))
    theta = diagonal(theta_values)
    theta_squared = matmul(theta, theta)
    bridge = sub(theta, theta_squared)
    purity = sum((value * value for value in theta_values), F(0))

    assert sum(theta_values, F(0)) == 1
    assert bridge == diagonal(tuple(value * (1 - value)
                                    for value in theta_values))
    assert all(bridge[i][i] > 0 for i in range(len(bridge)))
    assert trace(bridge) == 1 - purity

    # Exact ideal three-row Gram ledger: diagonal I, every crossed block
    # Theta.  The component routed through the middle row is Theta^2.
    same = identity(3)
    through_middle = matmul(matmul(theta, inverse_diagonal(same)), theta)
    assert sub(theta, through_middle) == bridge

    # Non-isometric packet embeddings K_j=J_j S_j.  Their exact range
    # projection uses G_j^{-1}; the bridge tends to the ideal one as the
    # diagonal scalings tend to I.  This finite rational shadow checks the
    # general formula without assuming constant modulus.
    s_i = diagonal((F(5, 4), F(7, 6), F(9, 8)))
    s_j = diagonal((F(4, 5), F(6, 7), F(8, 9)))
    s_k = diagonal((F(11, 10), F(13, 12), F(15, 14)))
    c_ij = matmul(matmul(s_i, theta), s_j)
    c_jk = matmul(matmul(s_j, theta), s_k)
    c_ik = matmul(matmul(s_i, theta), s_k)
    g_j = matmul(s_j, s_j)
    actual = sub(c_ik, matmul(matmul(c_ij, inverse_diagonal(g_j)), c_jk))
    expected = matmul(matmul(s_i, bridge), s_k)
    assert actual == expected


def block_matrix(blocks: tuple[tuple[Matrix, ...], ...]) -> Matrix:
    block_size = len(blocks[0][0])
    return tuple(
        tuple(blocks[block_row][block_column]
                     [entry_row][entry_column]
              for block_column in range(len(blocks[block_row]))
              for entry_column in range(block_size))
        for block_row in range(len(blocks))
        for entry_row in range(block_size)
    )


def quadratic(matrix: Matrix, vector: tuple[F, ...]) -> F:
    return sum((vector[i] * matrix[i][j] * vector[j]
                for i in range(len(vector)) for j in range(len(vector))), F(0))


def check_common_wanderer_gram_positivity() -> None:
    theta = diagonal((F(1, 2), F(1, 3), F(1, 6)))
    same = identity(3)
    blocks = tuple(tuple(same if i == j else theta for j in range(4))
                   for i in range(4))
    gram = block_matrix(blocks)

    # Exact block formula: sum <u_j,(I-Theta)u_j>
    # + <sum u_j,Theta sum u_j>.
    test_vectors = []
    for seed in range(257):
        test_vectors.append(tuple(F(((seed + 3) * (index + 5) ** 2
                                     + 7 * index + seed * seed) % 11 - 5)
                                  for index in range(12)))
    test_vectors.extend(
        tuple(F(int(index == coordinate)) for index in range(12))
        for coordinate in range(12)
    )
    for vector_f in test_vectors:
        direct = quadratic(gram, vector_f)
        rows = tuple(vector_f[3 * row:3 * row + 3] for row in range(4))
        defect = sum(
            ((1 - theta[r][r]) * rows[row][r] * rows[row][r]
             for row in range(4) for r in range(3)),
            F(0),
        )
        common = sum(
            (theta[r][r] * sum(rows[row][r] for row in range(4)) ** 2
             for r in range(3)),
            F(0),
        )
        assert direct == defect + common >= 0


def gf2_rank(vectors: tuple[int, ...]) -> int:
    basis: dict[int, int] = {}
    for value in vectors:
        x = value
        while x:
            pivot = x.bit_length() - 1
            if pivot in basis:
                x ^= basis[pivot]
            else:
                basis[pivot] = x
                break
    return len(basis)


def bit(value: int) -> int:
    return value.bit_count() & 1


def check_binary_orthogonal_array_firewall() -> None:
    for row_count in range(2, 32):
        forms = tuple(range(1, row_count + 1))
        seed_rank = gf2_rank(forms)
        expected_rank = math.ceil(math.log2(row_count + 1))
        assert seed_rank == expected_rank

        states = tuple(product((0, 1), repeat=seed_rank + 1))
        variables: list[tuple[int, ...]] = []
        row_pairs: list[tuple[tuple[int, int], ...]] = []
        full_patterns: set[tuple[int, ...]] = set()

        for state in states:
            secret = state[0]
            seed = sum(state[index + 1] << index for index in range(seed_rank))
            pattern: list[int] = []
            for form in forms:
                y = bit(form & seed)
                z = secret ^ y
                assert y ^ z == secret
                pattern.extend((y, z))
            full_patterns.add(tuple(pattern))

        # The catalogue is generated injectively by S and the m seed bits.
        assert len(full_patterns) == 2 ** (seed_rank + 1)

        for coordinate in range(2 * row_count):
            variables.append(tuple(pattern[coordinate] for pattern in full_patterns))

        # Every individual coordinate pair is exactly independent fair.
        for left, right in combinations(range(2 * row_count), 2):
            counts = {(a, b): 0 for a in (0, 1) for b in (0, 1)}
            for pattern in full_patterns:
                counts[(pattern[left], pattern[right])] += 1
            assert set(counts.values()) == {len(full_patterns) // 4}

        for row in range(row_count):
            row_pairs.append(tuple((pattern[2 * row], pattern[2 * row + 1])
                                   for pattern in full_patterns))

        # Each row has entropy 2 bits; two distinct rows jointly have
        # entropy 3 bits, hence exact mutual information one secret bit.
        for left, right in combinations(range(row_count), 2):
            left_support = set(row_pairs[left])
            right_support = set(row_pairs[right])
            joint_support = set(zip(row_pairs[left], row_pairs[right]))
            assert len(left_support) == len(right_support) == 4
            assert len(joint_support) == 8


def shift_matrix(size: int, amount: int) -> Matrix:
    return tuple(
        tuple(F(int(column == (row + amount) % size)) for column in range(size))
        for row in range(size)
    )


def shift_vector(vector: tuple[F, ...], amount: int) -> tuple[F, ...]:
    size = len(vector)
    return tuple(vector[(row + amount) % size] for row in range(size))


def multiplication(vector: tuple[F, ...]) -> Matrix:
    return diagonal(vector)


def packet(size: int, f: tuple[F, ...], a: int, b: int) -> Matrix:
    d = b - a
    return matmul(multiplication(shift_vector(f, -b)),
                  shift_matrix(size, -d))


def check_moving_modulus_carrier() -> None:
    size = 11
    f = tuple(F(((7 * x * x + 3 * x + 1) % 13) - 6, 5)
              for x in range(size))
    rows = ((2, 7), (5, 13), (9, 21))
    z_i, z_j, z_k = tuple(packet(size, f, a, b) for a, b in rows)
    z_i_star, z_j_star = transpose(z_i), transpose(z_j)

    left = matmul(matmul(matmul(z_i_star, z_j), z_j_star), z_k)
    a_j, b_j = rows[1]
    modulus = multiplication(shift_vector(tuple(value * value for value in f), -b_j))
    right = matmul(matmul(z_i_star, modulus), z_k)
    assert left == right

    # Constant modulus collapses the carrier and restores the exact
    # relative cocycle up to the scalar s.
    constant_f = tuple(F(3) if x % 2 == 0 else F(-3) for x in range(size))
    z_i, z_j, z_k = tuple(packet(size, constant_f, a, b) for a, b in rows)
    left = matmul(matmul(matmul(transpose(z_i), z_j), transpose(z_j)), z_k)
    right = scale(F(9), matmul(transpose(z_i), z_k))
    assert left == right


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_report_scope() -> None:
    text = normalized(REPORT)
    required = (
        "exact common-secret information certificate",
        "maximal sparse-sequence entropy firewall",
        "i(alpha_j;alpha_(k(j))) ->h(alpha)>0",
        "1+ceil(log_2(n+1))",
        "theta-theta^2",
        "tr(theta-theta^2)=1-tr(theta^2)=1-p",
        "all fifteen escaping pairwise differences",
        "fixed-`p^perp` version of the return",
        "moving multiplier carrier",
        "g_graph-origin-lacunary-wanderer-release",
        "multiple mixing theorem; open",
        "same-one-t graph-origin counterexample; none",
    )
    for phrase in required:
        assert phrase in text, phrase


def main() -> None:
    check_pins()
    check_three_row_schur_bridge()
    check_common_wanderer_gram_positivity()
    check_binary_orthogonal_array_firewall()
    check_moving_modulus_carrier()
    check_report_scope()
    print("R-847 three-row Schur/wanderer bridge: PASS")
    print("R-847 logarithmic-entropy binary OA firewall: PASS")
    print("R-847 graph-origin Schmidt-cycle release: OPEN")


if __name__ == "__main__":
    main()
