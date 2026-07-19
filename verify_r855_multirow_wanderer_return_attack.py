#!/usr/bin/env python3
"""Deterministic checks for R-855.

The checker verifies the finite binary projection-path algebra, the
Hilbert--Schmidt coherence ledger, the N-row Gram/Schur formula, a
noncommuting Parseval projection tree, and the exact accumulated moving
carrier identity on finite cyclic models.

It does not prove graph-origin path decoherence, threefold mixing, or the
universal multiple-mixing implication.
"""

from __future__ import annotations

from fractions import Fraction as F
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r855_multirow_wanderer_return_attack.md"

PINNED = {
    "r847_lacunary_entropy_release_attack.md":
        "8e30468df6f36416b71d73f49770eea251899123132f691555ee3f7114c03abd",
    "audit_r847_lacunary_entropy_wanderer_release_hostile.md":
        "bcd35bc3f7e3efc56d2fe4f6b36dea3c5709faa981f7a4126f5b402045b3bd64",
    "verify_audit_r847_lacunary_entropy_wanderer_release_hostile.py":
        "be5c06a893c62fb225b30949a4c3eb0037f623eb8d18f94fad961e84e3ef001a",
    "lacunary_entropy_wanderer_release_audited_r847.sha256":
        "b21e8d665558a684898c439d0c2f53b026fdfb6c87eb8318f8fd490134eb72e1",
}


Matrix = tuple[tuple[F, ...], ...]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def zero(rows: int, columns: int) -> Matrix:
    return tuple(tuple(F(0) for _ in range(columns)) for _ in range(rows))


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


def matrix_power(matrix: Matrix, exponent: int) -> Matrix:
    answer = identity(len(matrix))
    for _ in range(exponent):
        answer = matmul(answer, matrix)
    return answer


def trace(matrix: Matrix) -> F:
    return sum((matrix[i][i] for i in range(len(matrix))), F(0))


def hs_square(matrix: Matrix) -> F:
    return sum((entry * entry for row in matrix for entry in row), F(0))


def outer(left: tuple[F, ...], right: tuple[F, ...]) -> Matrix:
    return tuple(tuple(a * b for b in right) for a in left)


def determinant(matrix: Matrix) -> F:
    work = [list(row) for row in matrix]
    answer = F(1)
    size = len(work)
    for column in range(size):
        pivot = next((row for row in range(column, size)
                      if work[row][column]), None)
        assert pivot is not None
        if pivot != column:
            work[pivot], work[column] = work[column], work[pivot]
            answer = -answer
        pivot_value = work[column][column]
        answer *= pivot_value
        for row in range(column + 1, size):
            multiplier = work[row][column] / pivot_value
            for entry in range(column, size):
                work[row][entry] -= multiplier * work[column][entry]
    return answer


def check_binary_path_ledger() -> None:
    theta_values = (F(1, 2), F(1, 3), F(1, 6))
    theta = diagonal(theta_values)
    complement = sub(identity(3), theta)
    purity = sum((value * value for value in theta_values), F(0))

    for edge_count in range(2, 10):
        words = tuple(product((0, 1), repeat=edge_count - 1))
        path_limits: list[Matrix] = []
        grouped = {q: zero(3, 3) for q in range(edge_count)}

        for word in words:
            p_count = sum(word)
            q_count = len(word) - p_count
            path = matmul(matrix_power(theta, p_count + 1),
                          matrix_power(complement, q_count))
            path_limits.append(path)
            grouped[q_count] = add(grouped[q_count], path)

        coherent_sum = zero(3, 3)
        for path in path_limits:
            coherent_sum = add(coherent_sum, path)
        assert coherent_sum == theta

        direct_square_sum = sum((hs_square(path) for path in path_limits), F(0))
        formula_square_sum = sum(
            (value * value
             * (value * value + (1 - value) * (1 - value))
             ** (edge_count - 1)
             for value in theta_values),
            F(0),
        )
        assert direct_square_sum == formula_square_sum
        assert hs_square(coherent_sum) == purity
        assert purity - direct_square_sum > 0

        # Grouping by q gives theta times the Bin(n,1-theta) mass.
        n = edge_count - 1
        for q_count in range(edge_count):
            expected = diagonal(tuple(
                F(binomial(n, q_count))
                * value ** (n - q_count + 1)
                * (1 - value) ** q_count
                for value in theta_values
            ))
            assert grouped[q_count] == expected

    # Four rows: PP, PQ, QP, QQ.
    four_row = add(
        matrix_power(theta, 3),
        add(scale(F(2), matmul(matrix_power(theta, 2), complement)),
            matmul(theta, matrix_power(complement, 2))),
    )
    assert four_row == theta


def binomial(n: int, k: int) -> int:
    if k < 0 or k > n:
        return 0
    k = min(k, n - k)
    answer = 1
    for index in range(1, k + 1):
        answer = answer * (n - k + index) // index
    return answer


def check_noncommuting_parseval_tree() -> None:
    # Three rational rank-one projections in dimension two.  They do not
    # commute, so this tests the ordered projection-word identity rather
    # than a diagonal shadow.
    vectors = (
        (F(1), F(0)),
        (F(3, 5), F(4, 5)),
        (F(5, 13), F(12, 13)),
        (F(7, 25), F(24, 25)),
    )
    projections = tuple(outer(vector, vector) for vector in vectors)
    complements = tuple(sub(identity(2), projection)
                        for projection in projections)

    word_sum = zero(2, 2)
    square_sum = zero(2, 2)
    for word in product((0, 1), repeat=len(projections)):
        operator = identity(2)
        for position, choice in enumerate(word):
            operator = matmul(
                operator,
                projections[position] if choice else complements[position],
            )
        word_sum = add(word_sum, operator)
        square_sum = add(square_sum, matmul(transpose(operator), operator))

    assert word_sum == identity(2)
    assert square_sum == identity(2)


def check_n_range_schur_formula() -> None:
    theta_values = (F(1, 2), F(1, 3), F(1, 6))
    for row_count in range(1, 9):
        ones = tuple(F(1) for _ in range(row_count))
        ones_matrix = outer(ones, ones)
        for value in theta_values:
            gram = add(scale(1 - value, identity(row_count)),
                       scale(value, ones_matrix))
            inverse = scale(
                1 / (1 - value),
                sub(identity(row_count),
                    scale(value / (1 + (row_count - 1) * value),
                          ones_matrix)),
            )
            assert matmul(gram, inverse) == identity(row_count)

            cross = (tuple(value for _ in range(row_count)),)
            captured_matrix = matmul(matmul(cross, inverse), transpose(cross))
            captured = captured_matrix[0][0]
            expected = row_count * value * value / (
                1 + (row_count - 1) * value
            )
            assert captured == expected
            residual = 1 - captured
            expected_residual = ((1 - value) * (1 + row_count * value)
                                 / (1 + (row_count - 1) * value))
            assert residual == expected_residual > 0

            expected_determinant = ((1 - value) ** (row_count - 1)
                                    * (1 + (row_count - 1) * value))
            assert determinant(gram) == expected_determinant


def shift_matrix(size: int, amount: int) -> Matrix:
    return tuple(
        tuple(F(int(column == (row + amount) % size))
              for column in range(size))
        for row in range(size)
    )


def shift_vector(vector: tuple[F, ...], amount: int) -> tuple[F, ...]:
    size = len(vector)
    return tuple(vector[(row + amount) % size] for row in range(size))


def multiplication(vector: tuple[F, ...]) -> Matrix:
    return diagonal(vector)


def packet(size: int, f: tuple[F, ...], a: int, b: int) -> Matrix:
    return matmul(multiplication(shift_vector(f, -b)),
                  shift_matrix(size, a - b))


def check_accumulated_moving_carrier() -> None:
    size = 13
    f = tuple(F(((5 * x * x + 7 * x + 2) % 17) - 8, 7)
              for x in range(size))
    rows = ((2, 9), (5, 17), (11, 24), (19, 35), (31, 52), (47, 73))
    packets = tuple(packet(size, f, a, b) for a, b in rows)

    relatives = tuple(matmul(transpose(packets[index]), packets[index + 1])
                      for index in range(len(packets) - 1))
    left = identity(size)
    for relative in relatives:
        left = matmul(left, relative)

    middle_carrier = identity(size)
    for middle in packets[1:-1]:
        middle_carrier = matmul(
            middle_carrier,
            matmul(middle, transpose(middle)),
        )
    right = matmul(
        matmul(transpose(packets[0]), middle_carrier),
        packets[-1],
    )
    assert left == right

    # Constant modulus: every unnormalized carrier is c^2 I.
    constant_f = tuple(F(3) if x % 2 == 0 else F(-3)
                       for x in range(size))
    packets = tuple(packet(size, constant_f, a, b) for a, b in rows)
    left = identity(size)
    for index in range(len(packets) - 1):
        left = matmul(left,
                      matmul(transpose(packets[index]), packets[index + 1]))
    endpoint = matmul(transpose(packets[0]), packets[-1])
    assert left == scale(F(9) ** (len(packets) - 2), endpoint)


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_report_scope() -> None:
    text = normalized(REPORT)
    required = (
        "exact legal `n`-row selector",
        "theta=theta^3+2theta^2(i-theta)+theta(i-theta)^2",
        "sum_r theta_r^2[theta_r^2+(1-theta_r)^2]^(m-1)",
        "aggregate off-diagonal path coherence tends to `p_s`",
        "linearly many wanderer choices",
        "n theta_r^2/[1+(n-1)theta_r]",
        "schur residual tends to `1-theta_r`, not zero",
        "exact relative-unitary cocycle",
        "accumulates moving carriers",
        "g_graph-origin-multirow-return-decoherence",
        "same-one-`t` counterexample",
        "threefold or all-orders mixing theorem; open",
    )
    for phrase in required:
        assert phrase in text, phrase


def main() -> None:
    check_pins()
    check_binary_path_ledger()
    check_noncommuting_parseval_tree()
    check_n_range_schur_formula()
    check_accumulated_moving_carrier()
    check_report_scope()
    print("R-855 N-row projection/binomial return tree: PASS")
    print("R-855 N-range Schur and accumulated-carrier ledgers: PASS")
    print("R-855 graph-origin aggregate return decoherence: OPEN")


if __name__ == "__main__":
    main()
