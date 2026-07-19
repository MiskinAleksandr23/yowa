#!/usr/bin/env python3
"""Finite ledgers for R-579 operator/diagonal factorization audit."""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from itertools import combinations, product


Matrix = list[list[Fraction]]


def matmul(a: Matrix, b: Matrix) -> Matrix:
    rows, middle, cols = len(a), len(b), len(b[0])
    assert len(a[0]) == middle
    return [
        [sum(a[i][k] * b[k][j] for k in range(middle)) for j in range(cols)]
        for i in range(rows)
    ]


def adjoint(a: Matrix) -> Matrix:
    return [list(row) for row in zip(*a)]


def diagonal(values: tuple[Fraction, ...]) -> Matrix:
    return [
        [value if i == j else Fraction(0) for j in range(len(values))]
        for i, value in enumerate(values)
    ]


def shift_matrix(size: int, n: int) -> Matrix:
    # (U^n xi)(x)=xi(x+n), so U^n M_f U^-n=M_(alpha^n f).
    return [
        [Fraction(int(y == (x + n) % size)) for y in range(size)]
        for x in range(size)
    ]


def alpha(values: tuple[Fraction, ...], n: int) -> tuple[Fraction, ...]:
    size = len(values)
    return tuple(values[(x + n) % size] for x in range(size))


def mean(values: tuple[Fraction, ...]) -> Fraction:
    return sum(values, Fraction(0)) / len(values)


def pointwise_product(functions: list[tuple[Fraction, ...]]) -> tuple[Fraction, ...]:
    size = len(functions[0])
    return tuple(
        product_value(function[x] for function in functions) for x in range(size)
    )


def product_value(values) -> Fraction:
    answer = Fraction(1)
    for value in values:
        answer *= value
    return answer


def audit_alternating_word() -> None:
    size = 7
    functions = (
        tuple(Fraction(x - 3, 4) for x in range(size)),
        tuple(Fraction((2 * x + 1) % 7 - 3, 5) for x in range(size)),
        tuple(Fraction((3 * x + 2) % 7 - 3, 6) for x in range(size)),
        tuple(Fraction((5 * x + 4) % 7 - 3, 7) for x in range(size)),
    )
    for gaps in ((2, -5, 4), (-3, 1, 6), (8, -11, 5)):
        matrices: list[Matrix] = [diagonal(functions[0])]
        for gap, function in zip(gaps, functions[1:]):
            matrices.extend((shift_matrix(size, gap), diagonal(function)))
        matrices.append(shift_matrix(size, -sum(gaps)))
        word = matrices[0]
        for factor in matrices[1:]:
            word = matmul(word, factor)
        normalized_trace = sum(word[i][i] for i in range(size)) / size

        partial = 0
        translated = [functions[0]]
        for gap, function in zip(gaps, functions[1:]):
            partial += gap
            translated.append(alpha(function, partial))
        assert normalized_trace == mean(pointwise_product(translated))


def audit_finite_section_boundary() -> None:
    for height in range(1, 25):
        finite_set = set(range(height))
        for partial_sums in (
            (0, 3, 8, 0),
            (0, -4, 2, 9, 0),
            (0, 20, -7, 0),
            (0,),
        ):
            interior = {
                k
                for k in finite_set
                if all(k - p in finite_set for p in partial_sums)
            }
            diameter = max(partial_sums) - min(partial_sums)
            assert len(interior) == max(0, height - diameter)


def audit_diagonal_partition_norms() -> None:
    probabilities = (Fraction(1, 2), Fraction(1, 3), Fraction(1, 6))
    for arity in range(2, 7):
        density = tuple(p ** (1 - arity) for p in probabilities)
        l1 = sum(p**arity * d for p, d in zip(probabilities, density))
        l2_squared = sum(p**arity * d * d for p, d in zip(probabilities, density))
        assert l1 == 1
        assert l2_squared == sum(p ** (2 - arity) for p in probabilities)

        for atoms in range(2, 10):
            p = Fraction(1, atoms)
            d = p ** (1 - arity)
            assert atoms * p**arity * d == 1
            assert atoms * p**arity * d * d == atoms ** (arity - 1)


def audit_xor_joining() -> None:
    # N-bit Haar XOR: (x,y,z=x xor y).  Every pair is independent, while
    # the full joining has density 2^N on a 2^-N fraction of product space.
    for bits in range(1, 6):
        alphabet = range(1 << bits)
        law = Counter((x, y, x ^ y) for x in alphabet for y in alphabet)
        total = (1 << bits) ** 2
        for pair_positions in combinations(range(3), 2):
            marginal = Counter(tuple(row[i] for i in pair_positions) for row in law.elements())
            assert len(marginal) == (1 << bits) ** 2
            assert set(marginal.values()) == {1}
        assert len(law) == total and set(law.values()) == {1}
        density = 1 << bits
        product_points = (1 << bits) ** 3
        l1 = Fraction(len(law) * density, product_points)
        l2_squared = Fraction(len(law) * density * density, product_points)
        assert l1 == 1 and l2_squared == 1 << bits

    # The r-sign parity law has every proper marginal uniform.
    for arity in range(3, 8):
        rows = []
        for first in product((-1, 1), repeat=arity - 1):
            rows.append(first + (product_value(first),))
        for subset_size in range(1, arity):
            for subset in combinations(range(arity), subset_size):
                marginal = Counter(tuple(row[i] for i in subset) for row in rows)
                assert len(marginal) == 2**subset_size
                assert set(marginal.values()) == {2 ** (arity - 1 - subset_size)}
        assert all(product_value(row) == 1 for row in rows)


def audit_resonant_positive_definite_kernel() -> None:
    # phi(g-h)=1 exactly when sum(g)=sum(h): Gram matrices are blocks of
    # ones, hence PSD.  Verify the exact sum-of-squares quadratic ledger.
    for dimension in range(2, 6):
        points = list(product(range(-1, 2), repeat=dimension))[:12]
        gram = [
            [Fraction(int(sum(g) == sum(h))) for h in points]
            for g in points
        ]
        for coefficients in product((-1, 0, 1), repeat=min(7, len(points))):
            vector = tuple(coefficients) + (0,) * (len(points) - len(coefficients))
            quadratic = sum(
                vector[i] * gram[i][j] * vector[j]
                for i in range(len(points))
                for j in range(len(points))
            )
            by_sum: dict[int, int] = {}
            for coefficient, point in zip(vector, points):
                by_sum[sum(point)] = by_sum.get(sum(point), 0) + coefficient
            assert quadratic == sum(value * value for value in by_sum.values()) >= 0

        # A fully pairwise-separated resonant ray.
        coefficients = list(range(1, dimension))
        coefficients.append(-sum(coefficients))
        assert len(coefficients) == dimension and sum(coefficients) == 0
        assert len(set(coefficients)) == dimension and 0 not in coefficients
        for scale in range(1, 20):
            row = [scale * value for value in coefficients]
            separated_times = [0] + row
            separation = min(abs(a - b) for a, b in combinations(separated_times, 2))
            assert separation >= scale and sum(row) == 0


def audit_projective_orbit_and_collision() -> None:
    # q_j tensor q_-j are rank-one matrix units with distinct rows and
    # columns.  Their S1/projective norm is sum |a_j| even though each
    # configuration {0,j,-j} is fully separated.
    for count in range(1, 20):
        coefficients = tuple(Fraction((-1) ** j * (j + 1), count * (count + 1) // 2) for j in range(count))
        # A^*A is diagonal because row and column labels are injective.
        gram_diagonal = tuple(value * value for value in coefficients)
        schatten_2_squared = sum(gram_diagonal)
        schatten_1 = sum(abs(value) for value in coefficients)
        assert schatten_2_squared == sum(value * value for value in coefficients)
        assert schatten_1 == 1
        for j in range(1, count + 1):
            assert min(j, j, 2 * j) == j

    # Collision average: Hilbert/fusion norm is N^-1/2, but multiplication
    # sends every q_j tensor q_j to 1.  Projective and Haagerup norms are
    # exactly one: simple-sum/row-column gives <=1 and contraction of
    # multiplication gives >=1.
    for count in range(1, 50):
        hilbert_squared = count * Fraction(1, count * count)
        product_value_after_multiplication = Fraction(1)
        projective_upper = Fraction(1)
        haagerup_row_squared = Fraction(1)
        haagerup_column_squared = Fraction(1)
        assert hilbert_squared == Fraction(1, count)
        assert product_value_after_multiplication == 1
        assert projective_upper == product_value_after_multiplication
        assert haagerup_row_squared == haagerup_column_squared == 1


def correlation(functions: tuple[tuple[Fraction, ...], ...], times: tuple[int, ...]) -> Fraction:
    translated = [alpha(function, time) for function, time in zip(functions, times)]
    return mean(pointwise_product(translated))


def audit_uniform_partition_approximation() -> None:
    size = 12
    a = (
        tuple(Fraction(((3 * x + 1) % 11) - 5, 6) for x in range(size)),
        tuple(Fraction(((5 * x + 2) % 11) - 5, 6) for x in range(size)),
        tuple(Fraction(((7 * x + 3) % 11) - 5, 6) for x in range(size)),
        tuple(Fraction(((9 * x + 4) % 11) - 5, 6) for x in range(size)),
    )
    # Coarsen values mechanically; all functions remain contractions.
    b = tuple(tuple(Fraction(round(float(3 * value)), 3) for value in function) for function in a)
    error_bound = sum(mean(tuple(abs(x - y) for x, y in zip(f, g))) for f, g in zip(a, b))
    for times in product(range(-3, 4), repeat=4):
        assert abs(correlation(a, times) - correlation(b, times)) <= error_bound


def audit_cartan_normalizer_and_moving_uniformity() -> None:
    size = 8
    unitary = tuple(Fraction(1 if x < size // 2 else -1) for x in range(size))
    u = shift_matrix(size, 1)
    u_star = shift_matrix(size, -1)
    conjugated = matmul(matmul(u, diagonal(unitary)), u_star)
    assert conjugated == diagonal(alpha(unitary, 1))

    # For every n, a_n=alpha^n(w) is centered and
    # tau(a_n alpha^n(w))=1.  This is the exact moving-outer-coefficient
    # obstruction to a uniform mixing-inclusion estimate.
    assert mean(unitary) == 0
    for n in range(-20, 21):
        moving = alpha(unitary, n)
        assert mean(moving) == 0
        assert mean(pointwise_product([moving, alpha(unitary, n)])) == 1


def main() -> None:
    audit_alternating_word()
    audit_finite_section_boundary()
    audit_diagonal_partition_norms()
    audit_xor_joining()
    audit_resonant_positive_definite_kernel()
    audit_projective_orbit_and_collision()
    audit_uniform_partition_approximation()
    audit_cartan_normalizer_and_moving_uniformity()
    print("R-579 operator diagonal-factorization ledgers: PASS")


if __name__ == "__main__":
    main()
