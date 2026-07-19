#!/usr/bin/env python3
"""Exact finite checks for R-835.

The checker verifies the feature covariance/conditional covariance normal
form, the protected whitened decoder direction, the scalar versus vector
relative-square gaps, the all-time polarization subspace, the exact
rank-two complete-process firewall, and a product-packet orthogonality
shadow.

It does not prove graph-origin elimination of the protected direction,
exclude the fully lacunary attained decoder, prove multiple mixing, or
construct a graph-origin counterexample.
"""

from __future__ import annotations

from fractions import Fraction as F
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r835_finite_rank_moving_graph_identifiability_attack.md"

PINNED = {
    "r789_same_sequence_full_top_equivalence_audit.md":
        "134fa0fa833a57403daa7977fb8aac336450bd94ea3d63d174bd9c9372dcc005",
    "r819_minimal_threefold_graph_origin_attack.md":
        "f1a90c66697f5b5e575f9c2b7aa93eb893fec12ed499695411613a07d29ed33b",
    "r823_attained_graph_decoder_reroot_attack.md":
        "2b2814b8a51af4e4cb333c364a811eef19bbefd48378f0df05b079d492ebc237",
    "r825_strict_channel_amplification_attack.md":
        "eae0bece4cbd5066ea3fa1c6a0d4aecd5703ad9b666fb022f5671aa6f8e4f349",
    "r830_finite_rank_section_law_rigidity_attack.md":
        "0a39fa97e04f34ebf8fba3ccaa4b008ded82231fe346255d18763af63367ef75",
    "zero_entropy_secret_factor_r487.md":
        "179da7830be86af69d80f9e560a3088bca15a3be6f8860fb10de421ff76735ee",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


Vec = tuple[F, ...]
Matrix = tuple[tuple[F, ...], ...]


def zero_vector(size: int) -> Vec:
    return tuple(F(0) for _ in range(size))


def identity(size: int) -> Matrix:
    return tuple(tuple(F(int(i == j)) for j in range(size)) for i in range(size))


def transpose(matrix: Matrix) -> Matrix:
    return tuple(tuple(matrix[j][i] for j in range(len(matrix)))
                 for i in range(len(matrix[0])))


def matmul(left: Matrix, right: Matrix) -> Matrix:
    right_t = transpose(right)
    return tuple(
        tuple(sum((a * b for a, b in zip(row, column)), F(0)) for column in right_t)
        for row in left
    )


def matvec(matrix: Matrix, vector: Vec) -> Vec:
    return tuple(sum((a * b for a, b in zip(row, vector)), F(0)) for row in matrix)


def add_matrix(left: Matrix, right: Matrix) -> Matrix:
    return tuple(tuple(a + b for a, b in zip(row_a, row_b))
                 for row_a, row_b in zip(left, right))


def sub_matrix(left: Matrix, right: Matrix) -> Matrix:
    return tuple(tuple(a - b for a, b in zip(row_a, row_b))
                 for row_a, row_b in zip(left, right))


def scale_matrix(value: F, matrix: Matrix) -> Matrix:
    return tuple(tuple(value * entry for entry in row) for row in matrix)


def outer(left: Vec, right: Vec) -> Matrix:
    return tuple(tuple(a * b for b in right) for a in left)


def dot(left: Vec, right: Vec) -> F:
    return sum((a * b for a, b in zip(left, right)), F(0))


def quadratic(vector: Vec, matrix: Matrix) -> F:
    return dot(vector, matvec(matrix, vector))


def trace(matrix: Matrix) -> F:
    return sum((matrix[i][i] for i in range(len(matrix))), F(0))


def matrix_rank(matrix: Matrix) -> int:
    work = [list(row) for row in matrix]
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


G_VALUES: tuple[tuple[int, int], ...] = (
    (1, 0), (0, 1), (-1, 0), (0, -1),
)
H_VALUES: tuple[tuple[int, int], ...] = (
    (1, -1), (1, 1), (-1, 1), (-1, -1),
)


def kron_vector(left, right) -> Vec:
    return tuple(F(a * b) for a in left for b in right)


def decoder(feature: Vec) -> F:
    return feature[0] + feature[3]


def balanced_value(y_index: int, z_index: int) -> int:
    return int(decoder(kron_vector(G_VALUES[y_index], H_VALUES[z_index])))


def check_feature_covariance_and_protected_direction() -> None:
    features = tuple(
        (balanced_value(y, z), kron_vector(G_VALUES[y], H_VALUES[z]))
        for y in range(4) for z in range(4)
    )
    sigma = scale_matrix(
        F(1, 16),
        tuple(tuple(sum((outer(feature, feature)[i][j]
                        for _, feature in features), F(0))
                    for j in range(4)) for i in range(4)),
    )
    assert sigma == scale_matrix(F(1, 2), identity(4))

    conditional_means = {}
    for sign in (-1, 1):
        selected = tuple(feature for value, feature in features if value == sign)
        assert len(selected) == 8
        conditional_means[sign] = tuple(
            sum((feature[index] for feature in selected), F(0)) / len(selected)
            for index in range(4)
        )
    assert conditional_means[1] == (F(1, 2), 0, 0, F(1, 2))
    assert conditional_means[-1] == (F(-1, 2), 0, 0, F(-1, 2))

    gamma = scale_matrix(
        F(1, 2),
        add_matrix(
            outer(conditional_means[1], conditional_means[1]),
            outer(conditional_means[-1], conditional_means[-1]),
        ),
    )
    expected_gamma = (
        (F(1, 4), 0, 0, F(1, 4)),
        (0, 0, 0, 0),
        (0, 0, 0, 0),
        (F(1, 4), 0, 0, F(1, 4)),
    )
    assert gamma == expected_gamma

    noise = sub_matrix(sigma, gamma)
    c = (F(1), F(0), F(0), F(1))
    assert matvec(noise, c) == zero_vector(4)
    assert quadratic(c, sigma) == quadratic(c, gamma) == 1

    # Whitening by Sigma^{-1/2}=sqrt(2) cancels in the rational matrix as
    # A=2 Gamma.  It is the rank-one orthogonal projection onto c.
    a_matrix = scale_matrix(F(2), gamma)
    assert matmul(a_matrix, a_matrix) == a_matrix
    assert transpose(a_matrix) == a_matrix
    assert matrix_rank(a_matrix) == trace(a_matrix) == 1
    assert matvec(a_matrix, c) == c
    assert sub_matrix(identity(4), a_matrix) == scale_matrix(F(2), noise)


def conditional_feature_rows(sign: int) -> tuple[Vec, ...]:
    return tuple(
        kron_vector(G_VALUES[y], H_VALUES[z])
        for y in range(4) for z in range(4)
        if balanced_value(y, z) == sign
    )


def check_relative_scalar_zero_vector_gap_and_product_gap() -> None:
    sigma = scale_matrix(F(1, 2), identity(4))
    gamma = (
        (F(1, 4), 0, 0, F(1, 4)),
        (0, 0, 0, 0),
        (0, 0, 0, 0),
        (F(1, 4), 0, 0, F(1, 4)),
    )
    a_matrix = scale_matrix(F(2), gamma)

    scalar_difference = F(0)
    whitened_vector_difference = F(0)
    pair_count = 0
    for sign in (-1, 1):
        rows = conditional_feature_rows(sign)
        for first in rows:
            for second in rows:
                pair_count += 1
                scalar_difference += (decoder(first) - decoder(second)) ** 2
                difference = tuple(first[i] - second[i] for i in range(4))
                # Whitening multiplies squared Euclidean norm by two.
                whitened_vector_difference += 2 * dot(difference, difference)
    scalar_difference /= pair_count
    whitened_vector_difference /= pair_count
    assert scalar_difference == 0
    assert whitened_vector_difference == 6
    assert whitened_vector_difference == 2 * trace(sub_matrix(identity(4), a_matrix))

    # Independent product rows have independent balanced decoder signs.
    features = tuple(feature for sign in (-1, 1) for feature in conditional_feature_rows(sign))
    product_gap = sum(
        ((decoder(first) - decoder(second)) ** 2 for first in features for second in features),
        F(0),
    ) / (len(features) ** 2)
    assert product_gap == 2
    assert product_gap == 2 * quadratic((1, 0, 0, 1), sigma)


def block_diagonal(block: Matrix, count: int) -> Matrix:
    size = len(block)
    total = size * count
    return tuple(
        tuple(block[i % size][j % size] if i // size == j // size else F(0)
              for j in range(total))
        for i in range(total)
    )


def check_all_time_polarization_subspace() -> None:
    sigma = scale_matrix(F(1, 2), identity(4))
    gamma = (
        (F(1, 4), 0, 0, F(1, 4)),
        (0, 0, 0, 0),
        (0, 0, 0, 0),
        (F(1, 4), 0, 0, F(1, 4)),
    )
    count = 5
    sigma_i = block_diagonal(sigma, count)
    gamma_i = block_diagonal(gamma, count)
    noise_i = sub_matrix(sigma_i, gamma_i)
    c = (F(1), F(0), F(0), F(1))

    protected = []
    for time in range(count):
        vector = [F(0)] * (4 * count)
        vector[4 * time:4 * time + 4] = c
        vector = tuple(vector)
        protected.append(vector)
        assert matvec(noise_i, vector) == zero_vector(4 * count)
    assert matrix_rank(tuple(protected)) == count
    assert matrix_rank(noise_i) == 3 * count

    for coefficients in product(range(-2, 3), repeat=count):
        vector = tuple(
            sum((F(coefficients[t]) * protected[t][index] for t in range(count)), F(0))
            for index in range(4 * count)
        )
        assert quadratic(vector, noise_i) == 0


def check_positive_gram_block_with_only_one_protected_direction() -> None:
    a_matrix = (
        (F(1, 2), 0, 0, F(1, 2)),
        (0, 0, 0, 0),
        (0, 0, 0, 0),
        (F(1, 2), 0, 0, F(1, 2)),
    )
    # For any x,y, the 2x2 block Gram [[I,A],[A,I]] has quadratic form
    # 1/2||x+y||_(I+A)^2 + 1/2||x-y||_(I-A)^2 >=0.  Exhaust a rational grid.
    i_plus = add_matrix(identity(4), a_matrix)
    i_minus = sub_matrix(identity(4), a_matrix)
    for x in product(range(-1, 2), repeat=4):
        for y in product(range(-1, 2), repeat=4):
            plus = tuple(F(a + b) for a, b in zip(x, y))
            minus = tuple(F(a - b) for a, b in zip(x, y))
            value = (quadratic(plus, i_plus) + quadratic(minus, i_minus)) / 2
            assert value >= 0
    assert matrix_rank(a_matrix) == 1


def check_product_packet_orthogonality_shadow() -> None:
    # Finite-support shift packets model the two coefficient cross Grams.
    left_packet = ({0: F(1), 2: F(-1)}, {5: F(2), 7: F(1)})
    right_packet = ({1: F(1), 4: F(1)}, {8: F(-1), 9: F(3)})

    def shifted(vector, amount):
        return {index + amount: value for index, value in vector.items()}

    def inner(first, second):
        return sum((value * second.get(index, 0) for index, value in first.items()), F(0))

    for p, q in ((30, 40), (-50, 70), (100, -120)):
        gram_g = tuple(tuple(inner(shifted(g, p), other) for other in left_packet)
                       for g in left_packet)
        gram_h = tuple(tuple(inner(shifted(h, q), other) for other in right_packet)
                       for h in right_packet)
        assert all(value == 0 for row in gram_g for value in row)
        assert all(value == 0 for row in gram_h for value in row)


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_scope() -> None:
    text = normalized(REPORT)
    required = (
        "no uniform scalar lower bound / exact rank-two process firewall / origin gate open",
        "c_g^t tensor c_h>0",
        "(sigma-gamma)c=0",
        "az=z",
        "no moving test is replaced by a fixed one",
        "complete-process polarization does not fill the missing directions",
        "g_graph-origin-protected-feature-elimination",
        "a_i=i_i tensor a",
        "e||z_1-z_2||^2=2tr(i-a)=6",
        "positive entropy and is not a separated scalar-power graph cluster",
        "complete time polarization -> identity on all coefficient directions; false",
        "universal multiple mixing theorem; open",
        "graph-origin counterexample; none",
    )
    for phrase in required:
        assert phrase in text, phrase


def main() -> None:
    check_pins()
    check_feature_covariance_and_protected_direction()
    check_relative_scalar_zero_vector_gap_and_product_gap()
    check_all_time_polarization_subspace()
    check_positive_gram_block_with_only_one_protected_direction()
    check_product_packet_orthogonality_shadow()
    check_scope()
    print("R-835 finite-rank moving-graph checks: PASS")
    print("protected decoder eigenvalue one; rank-two process firewall exact")
    print("scope: one-T origin elimination and theorem remain open")


if __name__ == "__main__":
    main()
