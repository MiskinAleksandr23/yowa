#!/usr/bin/env python3
"""Exact checks for R-838.

The checker verifies the literal reroot adjoint/composition ledger, the
balanced rank-two reverse-channel core, exterior trace/determinant constants,
and an exact arbitrarily-many-row Gram dilation with strict crossed core.

It does not prove graph-origin Schmidt-cycle release, exclude the fully
lacunary attained decoder, prove multiple mixing, or construct a graph-origin
counterexample.
"""

from __future__ import annotations

from fractions import Fraction as F
import hashlib
from itertools import combinations, product
from math import comb
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r838_graph_origin_protected_feature_elimination_attack.md"

PINNED = {
    "r823_attained_graph_decoder_reroot_attack.md":
        "2b2814b8a51af4e4cb333c364a811eef19bbefd48378f0df05b079d492ebc237",
    "r830_finite_rank_section_law_rigidity_attack.md":
        "0a39fa97e04f34ebf8fba3ccaa4b008ded82231fe346255d18763af63367ef75",
    "r835_finite_rank_moving_graph_identifiability_attack.md":
        "729b24819f5192e608b0e846956b88109d3894b7319e61447af9163126060c7d",
    "verify_r835_finite_rank_moving_graph_identifiability_attack.py":
        "d33bcd81072772a653fd5827af5bc3b2da395b3cab1f00aeab08d746cc663da6",
    "finite_rank_moving_graph_identifiability_r835.sha256":
        "d08c7df7582b560ef0caf2231c70a3ccbf4e42b6d01de16b7370bb7754d81e88",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


Matrix = tuple[tuple[F, ...], ...]
Vector = tuple[F, ...]


def identity(size: int) -> Matrix:
    return tuple(tuple(F(int(i == j)) for j in range(size)) for i in range(size))


def transpose(matrix: Matrix) -> Matrix:
    return tuple(tuple(matrix[j][i] for j in range(len(matrix)))
                 for i in range(len(matrix[0])))


def matmul(left: Matrix, right: Matrix) -> Matrix:
    right_t = transpose(right)
    return tuple(
        tuple(sum((a * b for a, b in zip(row, column)), F(0))
              for column in right_t)
        for row in left
    )


def matvec(matrix: Matrix, vector: Vector) -> Vector:
    return tuple(sum((a * b for a, b in zip(row, vector)), F(0))
                 for row in matrix)


def add(left: Matrix, right: Matrix) -> Matrix:
    return tuple(tuple(a + b for a, b in zip(row_a, row_b))
                 for row_a, row_b in zip(left, right))


def sub(left: Matrix, right: Matrix) -> Matrix:
    return tuple(tuple(a - b for a, b in zip(row_a, row_b))
                 for row_a, row_b in zip(left, right))


def scale(value: F, matrix: Matrix) -> Matrix:
    return tuple(tuple(value * entry for entry in row) for row in matrix)


def diagonal(values: Vector) -> Matrix:
    return tuple(tuple(values[i] if i == j else F(0)
                       for j in range(len(values)))
                 for i in range(len(values)))


def shift_vector(vector: Vector, amount: int) -> Vector:
    size = len(vector)
    return tuple(vector[(x + amount) % size] for x in range(size))


def shift_matrix(size: int, amount: int) -> Matrix:
    return tuple(
        tuple(F(int(y == (x + amount) % size)) for y in range(size))
        for x in range(size)
    )


def multiplication(vector: Vector) -> Matrix:
    return diagonal(vector)


def check_literal_reroot_adjoint_and_compositions() -> None:
    size = 13
    a, b = 3, 8
    d = b - a
    f = tuple(F((7 * x * x + 3 * x + 5) % 17 - 8, 5) for x in range(size))

    # Z=M_(U^-b f) U^-d and Y=M_(U^-a f) U^d (real test ledger).
    z = matmul(multiplication(shift_vector(f, -b)), shift_matrix(size, -d))
    y = matmul(multiplication(shift_vector(f, -a)), shift_matrix(size, d))
    assert transpose(z) == y

    f_squared = tuple(value * value for value in f)
    assert matmul(y, z) == multiplication(shift_vector(f_squared, -a))
    assert matmul(z, y) == multiplication(shift_vector(f_squared, -b))

    # The six pairwise differences of the four packet times can all escape;
    # this finite shadow only checks their exact algebraic enumeration.
    times = (-b, a - b, -31, -19)
    differences = tuple(abs(left - right) for left, right in combinations(times, 2))
    assert len(differences) == 6 and all(value > 0 for value in differences)


G_VALUES: tuple[tuple[int, int], ...] = (
    (1, 0), (0, 1), (-1, 0), (0, -1),
)
H_VALUES: tuple[tuple[int, int], ...] = (
    (1, -1), (1, 1), (-1, 1), (-1, -1),
)
B_MATRIX: tuple[tuple[int, ...], ...] = (
    (1, 1, -1, -1),
    (-1, 1, 1, -1),
    (-1, -1, 1, 1),
    (1, -1, -1, 1),
)


def covariance(values: tuple[tuple[int, ...], ...]) -> Matrix:
    dimension = len(values[0])
    return tuple(
        tuple(sum((F(value[r] * value[s]) for value in values), F(0)) / len(values)
              for s in range(dimension))
        for r in range(dimension)
    )


def check_balanced_reverse_cycle() -> None:
    c_g = covariance(G_VALUES)
    c_h = covariance(H_VALUES)
    assert c_g == scale(F(1, 2), identity(2))
    assert c_h == identity(2)

    # R_z G_r(z)=E_y[B(y,z)G_r(y)]=(1/2)H_r(z).
    for coordinate in range(2):
        reverse_z = tuple(
            sum((F(B_MATRIX[y][z] * G_VALUES[y][coordinate]) for y in range(4)), F(0)) / 4
            for z in range(4)
        )
        assert reverse_z == tuple(F(H_VALUES[z][coordinate], 2) for z in range(4))

    # R_y H_r(y)=E_z[B(y,z)H_r(z)]=G_r(y).
    for coordinate in range(2):
        reverse_y = tuple(
            sum((F(B_MATRIX[y][z] * H_VALUES[z][coordinate]) for z in range(4)), F(0)) / 4
            for y in range(4)
        )
        assert reverse_y == tuple(F(G_VALUES[y][coordinate]) for y in range(4))

    theta = scale(F(1, 2), identity(2))
    assert matmul(theta, theta) == scale(F(1, 2), theta)
    assert sum((theta[i][i] for i in range(2)), F(0)) == 1
    assert theta[0][0] == theta[1][1] == F(1, 2)
    assert theta[0][0] * theta[1][1] == F(1, 4)

    # Scalar decoder variance s=E B^2=1.
    s = sum((F(entry * entry) for row in B_MATRIX for entry in row), F(0)) / 16
    assert s == 1


def elementary_symmetric(values: Vector, order: int) -> F:
    return sum(
        (product_values(tuple(values[index] for index in indices))
         for indices in combinations(range(len(values)), order)),
        F(0),
    )


def product_values(values: Vector) -> F:
    result = F(1)
    for value in values:
        result *= value
    return result


def check_exterior_bounds() -> None:
    theta = (F(1, 2), F(1, 3), F(1, 6))
    rank = len(theta)
    assert sum(theta, F(0)) == 1
    for order in range(1, rank + 1):
        crossed_trace = elementary_symmetric(theta, order)
        same_trace = F(comb(rank, order))
        bound = F(comb(rank, order), rank ** order)
        assert 0 < crossed_trace <= bound < same_trace
    assert product_values(theta) == F(1, 36)
    assert product_values(theta) <= F(1, rank ** rank)


def block_matrix(blocks: tuple[tuple[Matrix, ...], ...]) -> Matrix:
    block_size = len(blocks[0][0])
    count = len(blocks)
    return tuple(
        tuple(blocks[i // block_size][j // block_size][i % block_size][j % block_size]
              for j in range(count * block_size))
        for i in range(count * block_size)
    )


def dot(left: Vector, right: Vector) -> F:
    return sum((a * b for a, b in zip(left, right)), F(0))


def quadratic(matrix: Matrix, vector: Vector) -> F:
    return dot(vector, matvec(matrix, vector))


def check_exact_many_row_gram_firewall() -> None:
    # Rational square roots: theta=(3/5)^2,(4/5)^2 and
    # I-theta=(4/5)^2,(3/5)^2.
    theta_values = (F(9, 25), F(16, 25))
    theta = diagonal(theta_values)
    defect = sub(identity(2), theta)
    assert add(theta, defect) == identity(2)
    assert sum(theta_values, F(0)) == 1

    count = 5
    blocks = tuple(
        tuple(identity(2) if j == k else theta for k in range(count))
        for j in range(count)
    )
    gram = block_matrix(blocks)

    # Exact decomposition q=sum <u_j,(I-Theta)u_j>
    #                   +<sum u_j,Theta sum u_j>.
    test_vectors = (
        tuple(F((7 * index + 3) % 11 - 5) for index in range(2 * count)),
        tuple(F((-1) ** index * (index + 1), 3) for index in range(2 * count)),
    )
    for vector in test_vectors:
        pieces = tuple(tuple(vector[2 * j + r] for r in range(2)) for j in range(count))
        total = tuple(sum((piece[r] for piece in pieces), F(0)) for r in range(2))
        decomposed = sum((quadratic(defect, piece) for piece in pieces), F(0))
        decomposed += quadratic(theta, total)
        assert quadratic(gram, vector) == decomposed >= 0

    for j in range(count):
        for k in range(count):
            expected = identity(2) if j == k else theta
            actual = tuple(
                tuple(gram[2 * j + r][2 * k + s] for s in range(2))
                for r in range(2)
            )
            assert actual == expected

    same_det = F(1)
    cross_det = product_values(theta_values)
    assert cross_det == F(144, 625) < F(1, 4) < same_det


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_scope() -> None:
    text = normalized(REPORT)
    required = (
        "new exact three-reroot cycle",
        "y_j=z_j^*",
        "all six pairwise differences",
        "tr theta=1",
        "det theta=product_r theta_r<=r^(-r)",
        "full exterior line has same-row gram limit `1`",
        "it is a **strict** one-dimensional channel",
        "exact complete-gram firewall",
        "the row label is still an independent multiplicity label, not a scalar power",
        "all-separated schmidt trace has product-base limit zero; open",
        "graph-origin counterexample; none",
    )
    for phrase in required:
        assert phrase in text, phrase
    forbidden = (
        "all-separated schmidt trace has product-base limit zero; proved",
        "fully lacunary attained finite-rank decoder; impossible",
        "multiple mixing theorem; proved",
        "graph-origin counterexample; proved",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_literal_reroot_adjoint_and_compositions()
    check_balanced_reverse_cycle()
    check_exterior_bounds()
    check_exact_many_row_gram_firewall()
    check_scope()
    print("R-838 literal three-reroot adjoint cycle: PASS")
    print("R-838 Schmidt core/exterior constants: PASS")
    print("R-838 exact many-row Gram firewall: PASS")
    print("R-838 graph-origin Schmidt-cycle release: OPEN")


if __name__ == "__main__":
    main()

