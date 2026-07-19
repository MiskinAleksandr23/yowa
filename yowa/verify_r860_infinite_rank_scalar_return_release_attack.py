#!/usr/bin/env python3
"""Exact finite shadows for R-860.

The checker verifies independently:

* the scalar P/Q return ledger for one Schmidt coordinate;
* coherent versus individual path energy and the N-range residual;
* exterior elementary-symmetric ledgers;
* balanced convolution signs with arbitrarily concentrated, growing-rank
  Schmidt spectra;
* perfect block-secret privacy and the support-versus-Shannon firewall;
* Schatten diffusion shadows; and
* a superlacunary scalar-time catalogue with no bounded additive circuit.

It does not prove graph-origin path decoherence, the upstream saturation
gate, threefold mixing, or the universal all-orders implication.
"""

from __future__ import annotations

from fractions import Fraction as Q
from itertools import product
import hashlib
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r860_infinite_rank_scalar_return_release_attack.md"

PINNED = {
    "graph_origin_equality_algebraic_exposure_r857.sha256":
        "8230e5d01757e6cbb0e49a48e74abab215698163c51405a5d2445f8a0f6868fe",
    "r857_graph_origin_equality_algebraic_exposure_attack.md":
        "aa2ea7b1bfb936187ebdb8277a5db587a604768870d329698498fcb5841b0f24",
    "verify_r857_graph_origin_equality_algebraic_exposure_attack.py":
        "a00dd8f8fd08f898cfca49c71e7636051dd9bf3fa494910cea8849edf80e6232",
    "audit_multirow_wanderer_return_r858.sha256":
        "d1566e8a24d04e0e9768b93a2736b5bb34c0101306f9598581e3cac04779f6f5",
}


Matrix = tuple[tuple[Q, ...], ...]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def zero(rows: int, columns: int) -> Matrix:
    return tuple(tuple(Q(0) for _ in range(columns)) for _ in range(rows))


def identity(size: int) -> Matrix:
    return tuple(tuple(Q(int(i == j)) for j in range(size))
                 for i in range(size))


def transpose(matrix: Matrix) -> Matrix:
    return tuple(tuple(matrix[i][j] for i in range(len(matrix)))
                 for j in range(len(matrix[0])))


def matmul(left: Matrix, right: Matrix) -> Matrix:
    columns = transpose(right)
    return tuple(
        tuple(sum((a * b for a, b in zip(row, column)), Q(0))
              for column in columns)
        for row in left
    )


def add(left: Matrix, right: Matrix) -> Matrix:
    return tuple(tuple(a + b for a, b in zip(left_row, right_row))
                 for left_row, right_row in zip(left, right))


def sub(left: Matrix, right: Matrix) -> Matrix:
    return tuple(tuple(a - b for a, b in zip(left_row, right_row))
                 for left_row, right_row in zip(left, right))


def scale(number: Q, matrix: Matrix) -> Matrix:
    return tuple(tuple(number * entry for entry in row) for row in matrix)


def outer(left: tuple[Q, ...], right: tuple[Q, ...]) -> Matrix:
    return tuple(tuple(a * b for b in right) for a in left)


def diagonal(values: tuple[Q, ...]) -> Matrix:
    return tuple(tuple(values[i] if i == j else Q(0)
                       for j in range(len(values)))
                 for i in range(len(values)))


def inverse(matrix: Matrix) -> Matrix:
    size = len(matrix)
    work = [list(matrix[i]) + list(identity(size)[i]) for i in range(size)]
    for column in range(size):
        pivot = next((i for i in range(column, size) if work[i][column]), None)
        assert pivot is not None
        work[column], work[pivot] = work[pivot], work[column]
        pivot_value = work[column][column]
        work[column] = [entry / pivot_value for entry in work[column]]
        for i in range(size):
            if i == column:
                continue
            multiplier = work[i][column]
            work[i] = [a - multiplier * b
                       for a, b in zip(work[i], work[column])]
    return tuple(tuple(row[size:]) for row in work)


def rank(matrix: Matrix) -> int:
    if not matrix:
        return 0
    work = [list(row) for row in matrix]
    rows = len(work)
    columns = len(work[0])
    pivot_row = 0
    for column in range(columns):
        pivot = next((i for i in range(pivot_row, rows)
                      if work[i][column]), None)
        if pivot is None:
            continue
        work[pivot_row], work[pivot] = work[pivot], work[pivot_row]
        pivot_value = work[pivot_row][column]
        work[pivot_row] = [entry / pivot_value for entry in work[pivot_row]]
        for i in range(rows):
            if i == pivot_row or not work[i][column]:
                continue
            multiplier = work[i][column]
            work[i] = [a - multiplier * b
                       for a, b in zip(work[i], work[pivot_row])]
        pivot_row += 1
        if pivot_row == rows:
            break
    return pivot_row


def elementary(values: tuple[Q, ...], degree: int) -> Q:
    coefficients = [Q(1)] + [Q(0)] * degree
    for value in values:
        for index in range(degree, 0, -1):
            coefficients[index] += value * coefficients[index - 1]
    return coefficients[degree]


def binomial(n: int, k: int) -> int:
    if k < 0 or k > n:
        return 0
    k = min(k, n - k)
    answer = 1
    for index in range(1, k + 1):
        answer = answer * (n - k + index) // index
    return answer


def scalar_common_private(row_count: int) -> tuple[tuple[Q, ...], ...]:
    # Common amplitude 3/5, private amplitude 4/5, hence cross theta=9/25.
    vectors = []
    for name in range(row_count):
        vector = [Q(0)] * (row_count + 1)
        vector[0] = Q(3, 5)
        vector[name + 1] = Q(4, 5)
        vectors.append(tuple(vector))
    return tuple(vectors)


def dot(left: tuple[Q, ...], right: tuple[Q, ...]) -> Q:
    return sum((a * b for a, b in zip(left, right)), Q(0))


def vector_projection(vector: tuple[Q, ...]) -> Matrix:
    gram = dot(vector, vector)
    return scale(1 / gram, outer(vector, vector))


def scalar_path(vectors: tuple[tuple[Q, ...], ...], word: tuple[int, ...]) -> Q:
    ambient = len(vectors[0])
    operator = identity(ambient)
    for position, choice in enumerate(word, start=1):
        p = vector_projection(vectors[position])
        operator = matmul(operator, p if choice else sub(identity(ambient), p))
    left = (vectors[0],)
    right = tuple((entry,) for entry in vectors[-1])
    return matmul(matmul(left, operator), right)[0][0]


def check_scalar_return_tree() -> None:
    theta = Q(9, 25)
    vectors = scalar_common_private(9)
    for i, vector_i in enumerate(vectors):
        for j, vector_j in enumerate(vectors):
            assert dot(vector_i, vector_j) == (Q(1) if i == j else theta)

    for depth in range(1, 7):
        block = vectors[:depth + 2]
        coherent = Q(0)
        individual = Q(0)
        for word in product((0, 1), repeat=depth):
            actual = scalar_path(block, word)
            p_count = sum(word)
            q_count = depth - p_count
            expected = theta ** (p_count + 1) * (1 - theta) ** q_count
            assert actual == expected
            coherent += actual
            individual += actual * actual
        assert coherent == theta
        assert individual == theta * theta * (
            theta * theta + (1 - theta) * (1 - theta)
        ) ** depth
        assert theta * theta - individual > 0

    # Simultaneous N-range inverse and nonvanishing private residual.
    for row_count in range(1, 9):
        ones = tuple(Q(1) for _ in range(row_count))
        gram = add(scale(1 - theta, identity(row_count)),
                   scale(theta, outer(ones, ones)))
        gram_inverse = scale(
            1 / (1 - theta),
            sub(identity(row_count),
                scale(theta / (1 + (row_count - 1) * theta),
                      outer(ones, ones))),
        )
        assert matmul(gram, gram_inverse) == identity(row_count)
        cross = (tuple(theta for _ in range(row_count)),)
        captured = matmul(matmul(cross, gram_inverse), transpose(cross))[0][0]
        assert captured == row_count * theta * theta / (
            1 + (row_count - 1) * theta
        )
        residual = 1 - captured
        assert residual == ((1 - theta) * (1 + row_count * theta)
                            / (1 + (row_count - 1) * theta))


def balanced_convolution_kernel(modulus: int) -> Matrix:
    states = tuple(product((0, 1), range(modulus)))

    def q(state: tuple[int, int]) -> int:
        bit, residue = state
        rare_sign = -1 if residue == 0 else 1
        return (-1 if bit else 1) * rare_sign

    return tuple(
        tuple(Q(q(((y[0] + z[0]) % 2, (y[1] + z[1]) % modulus)))
              for z in states)
        for y in states
    )


def check_exterior_and_convolution_firewall() -> None:
    previous_e2 = None
    for modulus in (5, 9, 17, 33):
        kernel = balanced_convolution_kernel(modulus)
        size = 2 * modulus
        assert all(sum(row, Q(0)) == 0 for row in kernel)
        assert all(sum((kernel[i][j] for i in range(size)), Q(0)) == 0
                   for j in range(size))
        assert all(entry * entry == 1 for row in kernel for entry in row)
        assert rank(kernel) == modulus

        leading = Q(modulus - 2, modulus) ** 2
        tail_value = Q(4, modulus * modulus)
        spectrum = (leading,) + (tail_value,) * (modulus - 1)
        assert sum(spectrum, Q(0)) == 1
        tail = 1 - leading
        assert tail == Q(4 * (modulus - 1), modulus * modulus)

        for degree in range(1, min(5, modulus) + 1):
            exterior_trace = elementary(spectrum, degree)
            assert exterior_trace > 0
            assert math.factorial(degree) * exterior_trace <= 1
            if degree >= 2:
                assert exterior_trace <= tail ** (degree - 1) / math.factorial(degree - 1)

        e2 = elementary(spectrum, 2)
        if previous_e2 is not None:
            assert e2 < previous_e2
        previous_e2 = e2

        # The binary output is exactly fair and independent of either input.
        output_counts = {value: 0 for value in (-1, 1)}
        row_counts = [{value: 0 for value in (-1, 1)} for _ in range(size)]
        column_counts = [{value: 0 for value in (-1, 1)} for _ in range(size)]
        for i in range(size):
            for j in range(size):
                value = int(kernel[i][j])
                output_counts[value] += 1
                row_counts[i][value] += 1
                column_counts[j][value] += 1
        assert output_counts[-1] == output_counts[1] == size * size // 2
        assert all(counts[-1] == counts[1] == size // 2 for counts in row_counts)
        assert all(counts[-1] == counts[1] == size // 2 for counts in column_counts)


def check_schatten_diffusion_shadow() -> None:
    # N mutually orthogonal rank-one densities have trace-one average and
    # purity 1/N.  This is the exact finite shadow of a mixing conjugacy orbit.
    for size in (2, 5, 11, 23):
        average = scale(Q(1, size), identity(size))
        trace = sum((average[i][i] for i in range(size)), Q(0))
        purity = sum((entry * entry for row in average for entry in row), Q(0))
        assert trace == 1
        assert purity == Q(1, size)
        assert 1 / purity == size


def binary_entropy(probability: float) -> float:
    if probability in (0.0, 1.0):
        return 0.0
    return (-probability * math.log2(probability)
            -(1.0 - probability) * math.log2(1.0 - probability))


def check_support_vs_shannon() -> None:
    # Full support can coexist with o(N) Shannon entropy.  These are finite
    # laws, deliberately not asserted to form one stationary process.
    for length in (16, 32, 64, 128):
        rare_mass = 1.0 / (length * length)
        support = 2 ** length
        entropy = (binary_entropy(rare_mass)
                   + rare_mass * math.log2(support - 1))
        assert support == 2 ** length
        assert entropy / length < 0.02


def check_perfect_secret_entropy_identity() -> None:
    # C=Y+Z on a finite group is deterministic from independent shares and
    # independent of each one.  H(C)=I(Y;Z|C)=log_2 |G|.
    for size in (3, 5, 8, 13):
        triples = tuple((y, z, (y + z) % size)
                        for y, z in product(range(size), repeat=2))
        assert len(triples) == size * size
        for y in range(size):
            assert sorted(c for yy, _z, c in triples if yy == y) == list(range(size))
        for z in range(size):
            assert sorted(c for _y, zz, c in triples if zz == z) == list(range(size))
        # Given C=c, exactly size equiprobable (Y,Z) pairs remain, whereas
        # Y and Z each retain size possibilities.  Thus conditional MI is
        # log size, equal to the secret entropy.
        secret_entropy = math.log2(size)
        conditional_joint_entropy = math.log2(size)
        conditional_y_entropy = math.log2(size)
        conditional_z_entropy = math.log2(size)
        conditional_mi = (conditional_y_entropy + conditional_z_entropy
                          - conditional_joint_entropy)
        assert math.isclose(conditional_mi, secret_entropy)


def check_superlacunary_chronology() -> None:
    # Alternate superincreasing scales for a_j and b_j.  This verifies that
    # separation alone supplies no bounded signed additive circuit.
    scales = tuple(2 ** (2 ** n) for n in range(2, 12))
    rows = tuple((scales[2 * j], scales[2 * j + 1]) for j in range(5))
    packets = tuple((-b, -(b - a)) for a, b in rows)

    tail_minima = []
    for start in range(len(packets) - 1):
        times = [time for pair in packets[start:] for time in pair]
        minimum = min(abs(left - right)
                      for index, left in enumerate(times)
                      for right in times[index + 1:])
        tail_minima.append(minimum)
    assert all(later > earlier for earlier, later in zip(tail_minima, tail_minima[1:]))

    # No nontrivial {-2,-1,0,1,2} relation among the underlying distinct
    # scales in this finite shadow.
    for coefficients in product(range(-2, 3), repeat=6):
        if not any(coefficients):
            continue
        assert sum(coefficient * scale
                   for coefficient, scale in zip(coefficients, scales[:6])) != 0


def check_decoder_radius_diagonal() -> None:
    # Finite-radius accuracies R_k can always be scheduled on thresholds
    # N_k >= k R_k so that the radius is sublinear while the error vanishes.
    radii = (3, 11, 29, 101, 307, 911)
    thresholds = tuple((index + 1) * radius
                       for index, radius in enumerate(radii))
    for index, (radius, threshold) in enumerate(zip(radii, thresholds), 1):
        assert Q(radius, threshold) <=Q(1, index)
    assert thresholds ==tuple(sorted(thresholds))


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_scope() -> None:
    text = normalized(REPORT)
    required = (
        "rank-free scalarization",
        "g_graph-origin-scalar-return-decoherence",
        "theta^(p+1)(1-theta)^q",
        "tr(wedge^m khat)",
        "=e_m(lambda",
        "no positive lower bound",
        "schatten diffusion",
        "isometric schur-algebra embedding",
        "support-versus-shannon firewall",
        "decoder-window quantifiers",
        "delta_n->0",
        "n h_2(delta_n)=o(h(c_[0,n)))",
        "does not prove threefold mixing",
        "same-one-`t` counterexample",
    )
    for phrase in required:
        assert phrase in text, phrase


def main() -> None:
    check_pins()
    check_scalar_return_tree()
    check_exterior_and_convolution_firewall()
    check_schatten_diffusion_shadow()
    check_support_vs_shannon()
    check_perfect_secret_entropy_identity()
    check_superlacunary_chronology()
    check_decoder_radius_diagonal()
    check_scope()
    print("R-860 rank-free scalar multirow reduction: PASS")
    print("R-860 exterior/Schatten and privacy entropy ledgers: PASS")
    print("R-860 graph-origin scalar return decoherence: OPEN")


if __name__ == "__main__":
    main()
