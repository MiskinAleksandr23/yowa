#!/usr/bin/env python3
"""Independent exact checks for the hostile R-864 audit of R-860.

This checker independently verifies a scalar return tree with different
rational parameters, the convolution covariance spectrum rather than merely
asserting it, decaying-correlation Schatten diffusion, biased perfect-secret
conditional information, support/entropy separation, and both sides of the
decoder-radius quantifier correction.

It does not prove same-one-T scalar decoherence, an entropy-relative decoder
localization theorem, threefold mixing, or the all-orders implication.
"""

from __future__ import annotations

from fractions import Fraction as F
from itertools import product
import hashlib
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r860_infinite_rank_scalar_return_release_hostile.md"

PINNED = {
    "infinite_rank_scalar_return_release_r860.sha256":
        "4da2555ab19f766b27e352243f5b5de2a1456aac52aaf2619d2b5097248bb074",
    "r860_infinite_rank_scalar_return_release_attack.md":
        "a96a5822ad645fee2cbbb7affd9aae3ea8eadea6a7c1e8f478c8dff896a477e6",
    "verify_r860_infinite_rank_scalar_return_release_attack.py":
        "fb2724268d14e2b9f977e405d6c69678964a4b46c25acf3aff705aece8479470",
    "graph_origin_equality_algebraic_exposure_r857.sha256":
        "8230e5d01757e6cbb0e49a48e74abab215698163c51405a5d2445f8a0f6868fe",
    "audit_multirow_wanderer_return_r858.sha256":
        "d1566e8a24d04e0e9768b93a2736b5bb34c0101306f9598581e3cac04779f6f5",
}


Matrix = tuple[tuple[F, ...], ...]
Vector = tuple[F, ...]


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
    return tuple(tuple(matrix[row][column] for row in range(len(matrix)))
                 for column in range(len(matrix[0])))


def matmul(left: Matrix, right: Matrix) -> Matrix:
    right_t = transpose(right)
    return tuple(
        tuple(sum((a * b for a, b in zip(row, column)), F(0))
              for column in right_t)
        for row in left
    )


def add(left: Matrix, right: Matrix) -> Matrix:
    return tuple(tuple(a + b for a, b in zip(left_row, right_row))
                 for left_row, right_row in zip(left, right))


def sub(left: Matrix, right: Matrix) -> Matrix:
    return tuple(tuple(a - b for a, b in zip(left_row, right_row))
                 for left_row, right_row in zip(left, right))


def scale(number: F, matrix: Matrix) -> Matrix:
    return tuple(tuple(number * entry for entry in row) for row in matrix)


def outer(left: Vector, right: Vector) -> Matrix:
    return tuple(tuple(a * b for b in right) for a in left)


def dot(left: Vector, right: Vector) -> F:
    return sum((a * b for a, b in zip(left, right)), F(0))


def rank(matrix: Matrix) -> int:
    work = [list(row) for row in matrix]
    if not work:
        return 0
    rows = len(work)
    columns = len(work[0])
    pivot_row = 0
    for column in range(columns):
        pivot = next((row for row in range(pivot_row, rows)
                      if work[row][column]), None)
        if pivot is None:
            continue
        work[pivot_row], work[pivot] = work[pivot], work[pivot_row]
        value = work[pivot_row][column]
        work[pivot_row] = [entry / value for entry in work[pivot_row]]
        for row in range(rows):
            if row == pivot_row or not work[row][column]:
                continue
            value = work[row][column]
            work[row] = [a - value * b
                         for a, b in zip(work[row], work[pivot_row])]
        pivot_row += 1
        if pivot_row == rows:
            break
    return pivot_row


def inverse(matrix: Matrix) -> Matrix:
    size = len(matrix)
    work = [list(matrix[row]) + list(identity(size)[row])
            for row in range(size)]
    for column in range(size):
        pivot = next(row for row in range(column, size)
                     if work[row][column])
        work[column], work[pivot] = work[pivot], work[column]
        value = work[column][column]
        work[column] = [entry / value for entry in work[column]]
        for row in range(size):
            if row == column:
                continue
            value = work[row][column]
            work[row] = [a - value * b
                         for a, b in zip(work[row], work[column])]
    return tuple(tuple(row[size:]) for row in work)


def common_private_vectors(count: int) -> tuple[Vector, ...]:
    # theta=(5/13)^2=25/169 and private mass=(12/13)^2.
    vectors = []
    for name in range(count):
        vector = [F(0)] * (count + 1)
        vector[0] = F(5, 13)
        vector[name + 1] = F(12, 13)
        vectors.append(tuple(vector))
    return tuple(vectors)


def projection(vector: Vector) -> Matrix:
    return scale(1 / dot(vector, vector), outer(vector, vector))


def path_value(vectors: tuple[Vector, ...], word: tuple[int, ...]) -> F:
    operator = identity(len(vectors[0]))
    for position, bit in enumerate(word, start=1):
        p = projection(vectors[position])
        operator = matmul(operator, p if bit else sub(identity(len(p)), p))
    left = (vectors[0],)
    right = tuple((entry,) for entry in vectors[-1])
    return matmul(matmul(left, operator), right)[0][0]


def check_scalar_tree_and_span() -> None:
    theta = F(25, 169)
    vectors = common_private_vectors(10)
    for left in range(len(vectors)):
        for right in range(len(vectors)):
            assert dot(vectors[left], vectors[right]) == (
                F(1) if left == right else theta
            )

    for depth in range(1, 7):
        block = vectors[:depth + 2]
        coherent = F(0)
        energy = F(0)
        for word in product((0, 1), repeat=depth):
            actual = path_value(block, word)
            p_count = sum(word)
            expected = (theta ** (p_count + 1)
                        * (1 - theta) ** (depth - p_count))
            assert actual == expected
            coherent += actual
            energy += actual * actual
        assert coherent == theta
        assert energy == theta * theta * (
            theta * theta + (1 - theta) * (1 - theta)
        ) ** depth

    for count in range(1, 9):
        ones = tuple(F(1) for _ in range(count))
        gram = add(scale(1 - theta, identity(count)),
                   scale(theta, outer(ones, ones)))
        gram_inverse = inverse(gram)
        assert matmul(gram, gram_inverse) == identity(count)
        cross = (tuple(theta for _ in range(count)),)
        caught = matmul(matmul(cross, gram_inverse), transpose(cross))[0][0]
        expected = count * theta * theta / (1 + (count - 1) * theta)
        assert caught == expected
        assert 1 - caught == ((1 - theta) * (1 + count * theta)
                              / (1 + (count - 1) * theta))


def convolution_kernel(modulus: int) -> Matrix:
    states = tuple(product((0, 1), range(modulus)))

    def q(bit: int, residue: int) -> int:
        return (-1 if bit else 1) * (-1 if residue == 0 else 1)

    return tuple(
        tuple(F(q((left[0] + right[0]) % 2,
                  (left[1] + right[1]) % modulus))
              for right in states)
        for left in states
    )


def elementary(values: tuple[F, ...], degree: int) -> F:
    coefficients = [F(1)] + [F(0)] * degree
    for value in values:
        for index in range(degree, 0, -1):
            coefficients[index] += value * coefficients[index - 1]
    return coefficients[degree]


def check_convolution_covariance_spectrum() -> None:
    previous_e2 = None
    for modulus in (5, 7, 11):
        kernel = convolution_kernel(modulus)
        size = 2 * modulus
        assert all(sum(row, F(0)) == 0 for row in kernel)
        assert all(sum((kernel[row][column] for row in range(size)), F(0)) == 0
                   for column in range(size))
        operator = scale(F(1, size), transpose(kernel))
        covariance = matmul(transpose(operator), operator)

        leading = F((modulus - 2) ** 2, modulus ** 2)
        tail = F(4, modulus ** 2)
        zero_matrix = scale(F(0), identity(size))
        polynomial = matmul(
            matmul(covariance,
                   sub(covariance, scale(leading, identity(size)))),
            sub(covariance, scale(tail, identity(size))),
        )
        assert polynomial == zero_matrix
        assert rank(covariance) == modulus
        assert size - rank(sub(covariance, scale(leading, identity(size)))) == 1
        assert size - rank(sub(covariance, scale(tail, identity(size)))) == modulus - 1
        assert sum(covariance[index][index] for index in range(size)) == 1

        spectrum = (leading,) + (tail,) * (modulus - 1)
        epsilon = sum(spectrum[1:], F(0))
        for degree in range(1, min(5, modulus) + 1):
            value = elementary(spectrum, degree)
            assert value > 0
            assert math.factorial(degree) * value <= 1
            if degree >= 2:
                assert value <= epsilon ** (degree - 1) / math.factorial(degree - 1)
        e2 = elementary(spectrum, 2)
        if previous_e2 is not None:
            assert e2 < previous_e2
        previous_e2 = e2


def ar_vectors(count: int) -> tuple[Vector, ...]:
    # Unit vectors with <v_i,v_j>=(3/5)^|i-j|.
    rho = F(3, 5)
    noise = F(4, 5)
    vectors = []
    current = [F(0)] * count
    current[0] = F(1)
    vectors.append(tuple(current))
    for index in range(1, count):
        current = [rho * entry for entry in current]
        current[index] += noise
        vectors.append(tuple(current))
    return tuple(vectors)


def check_schatten_diffusion_with_decaying_correlations() -> None:
    rho = F(3, 5)
    bound_constant = 1 + F(2) * rho * rho / (1 - rho * rho)
    old_purity = F(2)
    for count in (4, 8, 16, 32):
        vectors = ar_vectors(count)
        assert all(dot(vector, vector) == 1 for vector in vectors)
        for left in range(count):
            for right in range(count):
                assert dot(vectors[left], vectors[right]) == rho ** abs(left - right)
        purity = sum(
            (dot(vectors[left], vectors[right]) ** 2
             for left in range(count) for right in range(count)),
            F(0),
        ) / (count * count)
        assert purity <= bound_constant / count
        assert purity < old_purity
        old_purity = purity
        assert 1 / purity > count / bound_constant


def binary_entropy(probability: float) -> float:
    if probability in (0.0, 1.0):
        return 0.0
    return (-probability * math.log2(probability)
            -(1 - probability) * math.log2(1 - probability))


def check_biased_secret_conditional_information() -> None:
    # Y,Z are independent uniform Z/M and C marks k sums.  C is independent
    # of either share, deterministic from the pair, and need not be fair.
    for modulus, marked in ((5, 2), (7, 3), (11, 2)):
        probabilities = (marked / modulus, 1 - marked / modulus)
        secret_entropy = sum(-p * math.log2(p) for p in probabilities)
        conditional_mi = 0.0
        for is_marked, count in ((True, marked), (False, modulus - marked)):
            probability_c = count / modulus
            # Given c, each allowed pair has joint mass 1/(M*count), while
            # each conditional share marginal is uniform 1/M.
            likelihood_ratio = modulus / count
            conditional_mi += probability_c * math.log2(likelihood_ratio)
            for y in range(modulus):
                allowed = sum(
                    int((((y + z) % modulus) < marked) == is_marked)
                    for z in range(modulus)
                )
                assert allowed == count
        assert math.isclose(conditional_mi, secret_entropy)


def check_support_entropy_separation() -> None:
    for length in (20, 40, 80, 160):
        rare_mass = 1 / (length ** 2)
        entropy = (binary_entropy(rare_mass)
                   + rare_mass * math.log2(2 ** length - 1))
        assert entropy / length < 0.01
        assert 2 ** length > math.exp(entropy)


def check_decoder_radius_quantifier_correction() -> None:
    # Even grotesquely growing approximation radii can be paired with a
    # sufficiently slow accuracy schedule and sublinear block radii.
    radii = [2 ** (2 ** index) for index in range(1, 9)]
    thresholds = []
    previous = 0
    for index, radius in enumerate(radii, start=1):
        threshold = max(previous + 1, index * radius)
        thresholds.append(threshold)
        previous = threshold
        assert F(radius, threshold) <= F(1, index)
    assert all(later > earlier for earlier, later in zip(thresholds, thresholds[1:]))
    assert binary_entropy(1 / len(radii)) < 1

    # A formal hostile rate pair shows why entropy-relative accuracy is
    # stronger: R(delta)=2^(2^(1/delta)), H_N=log_2 log_2 N.  If R(delta)<=N_t
    # for N_t=2^(2^t), then delta>=1/t, whose Fano cost dwarfs H_N=t.
    for t in range(4, 9):
        n = 2 ** (2 ** t)
        minimum_delta = 1 / t
        fano_cost = n * binary_entropy(minimum_delta)
        hypothetical_secret_entropy = float(t)
        assert fano_cost > 1000 * hypothetical_secret_entropy


def check_superincreasing_no_bounded_relation() -> None:
    bound = 7
    scales = [2 ** (2 ** index) for index in range(3, 12)]
    for index in range(2, len(scales)):
        assert scales[index] > bound * sum(scales[:index])
    # The largest nonzero coefficient in [-B,B] dominates every earlier
    # contribution on each sufficiently late finite support.
    for last in range(2, 7):
        largest = scales[last]
        assert largest - bound * sum(scales[:last]) > 0


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_audit_scope() -> None:
    text = normalized(AUDIT)
    required = (
        "core accepted",
        "g_graph-origin-scalar-return-decoherence",
        "one decoder-window quantifier",
        "slow accuracy always gives a sublinear radius",
        "n h_2(delta_n)=o(h(c_[0,n)))",
        "fixed-`m` statement",
        "schatten",
        "i(y;z|c_f)=h(c_f)",
        "same-one-t aggregate scalar return decoherence",
        "threefold or universal all-orders theorem",
    )
    for phrase in required:
        assert phrase in text, phrase


def main() -> None:
    check_pins()
    check_scalar_tree_and_span()
    check_convolution_covariance_spectrum()
    check_schatten_diffusion_with_decaying_correlations()
    check_biased_secret_conditional_information()
    check_support_entropy_separation()
    check_decoder_radius_quantifier_correction()
    check_superincreasing_no_bounded_relation()
    check_audit_scope()
    print("R-864 scalarization and P/Q/N-span audit: PASS")
    print("R-864 exterior spectrum and Schatten diffusion audit: PASS")
    print("R-864 Schur/CMI/support audit: PASS")
    print("R-864 decoder-window quantifier correction: PASS")
    print("R-860 graph-origin scalar return decoherence remains OPEN")


if __name__ == "__main__":
    main()
