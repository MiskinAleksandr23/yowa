#!/usr/bin/env python3
"""Exact finite checks for R-642's Roelcke/chart-concentration audit.

The script uses only rational arithmetic.  It verifies:

* Haar conjugation of an equal-block conditional expectation has the
  depolarizing barycenter Pi + alpha(I-Pi);
* product-coordinate expectations commute and multiply to Pi before
  averaging, while the product of their marginal barycenters does not;
* the balanced-sign perfect-matching defect has the stated exact mean and
  variance;
* uniform permutation graphs have product-kernel first moment and the exact
  centered coefficient second moment;
* a nontrivial depolarizing Markov operator is not a projection or graph;
* a positive weighted sum from one Walsh chart has scalar fixed space and
  its quadratic defect is the weighted sum of coordinate defects;
* time-row deletions escape finite cylinders, whereas lane-row deletions are
  invariant and can keep unit defect forever.

These are finite algebraic checks.  They do not model qualitative mixing or
the external cofinite-tail quantifier.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations, permutations
from math import factorial
from typing import Iterable, Iterator


Matrix = list[list[Fraction]]
Partition = tuple[tuple[int, ...], ...]


def zero_matrix(size: int) -> Matrix:
    return [[Fraction(0) for _ in range(size)] for _ in range(size)]


def identity_matrix(size: int) -> Matrix:
    return [
        [Fraction(int(row == column)) for column in range(size)]
        for row in range(size)
    ]


def constant_projection(size: int) -> Matrix:
    return [[Fraction(1, size) for _ in range(size)] for _ in range(size)]


def matrix_add(left: Matrix, right: Matrix) -> Matrix:
    return [
        [left[row][column] + right[row][column] for column in range(len(left))]
        for row in range(len(left))
    ]


def matrix_scale(scalar: Fraction, matrix: Matrix) -> Matrix:
    return [[scalar * entry for entry in row] for row in matrix]


def matrix_product(left: Matrix, right: Matrix) -> Matrix:
    size = len(left)
    assert size == len(right)
    return [
        [
            sum(left[row][middle] * right[middle][column] for middle in range(size))
            for column in range(size)
        ]
        for row in range(size)
    ]


def depolarizing_matrix(size: int, alpha: Fraction) -> Matrix:
    pi = constant_projection(size)
    identity = identity_matrix(size)
    return matrix_add(
        pi,
        matrix_scale(
            alpha,
            [
                [identity[row][column] - pi[row][column] for column in range(size)]
                for row in range(size)
            ],
        ),
    )


def equipartitions(points: tuple[int, ...], block_size: int) -> Iterator[Partition]:
    """Yield every unordered equal-block partition exactly once."""

    if not points:
        yield ()
        return
    first = points[0]
    for companions in combinations(points[1:], block_size - 1):
        block = (first, *companions)
        chosen = set(block)
        remainder = tuple(point for point in points if point not in chosen)
        for tail in equipartitions(remainder, block_size):
            yield (block, *tail)


def block_projection(size: int, partition: Partition) -> Matrix:
    block_size = len(partition[0])
    block_of: dict[int, int] = {}
    for label, block in enumerate(partition):
        for point in block:
            block_of[point] = label
    return [
        [
            Fraction(1, block_size) if block_of[row] == block_of[column] else Fraction(0)
            for column in range(size)
        ]
        for row in range(size)
    ]


def average_equal_block_projection(size: int, block_size: int) -> tuple[Matrix, int]:
    total = zero_matrix(size)
    count = 0
    for partition in equipartitions(tuple(range(size)), block_size):
        total = matrix_add(total, block_projection(size, partition))
        count += 1
    return matrix_scale(Fraction(1, count), total), count


def normalized_inner(values: Iterable[Fraction], other: Iterable[Fraction]) -> Fraction:
    left = tuple(values)
    right = tuple(other)
    assert len(left) == len(right)
    return sum(a * b for a, b in zip(left, right)) / len(left)


def apply_matrix(matrix: Matrix, vector: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    return tuple(
        sum(matrix[row][column] * vector[column] for column in range(len(vector)))
        for row in range(len(vector))
    )


def squared_norm(vector: tuple[Fraction, ...]) -> Fraction:
    return normalized_inner(vector, vector)


def subtract_vectors(
    left: tuple[Fraction, ...], right: tuple[Fraction, ...]
) -> tuple[Fraction, ...]:
    return tuple(a - b for a, b in zip(left, right))


def check_haar_block_projection() -> None:
    for size, block_size in ((6, 2), (6, 3), (8, 2), (8, 4)):
        average, count = average_equal_block_projection(size, block_size)
        number_of_blocks = size // block_size
        alpha = Fraction(number_of_blocks - 1, size - 1)
        assert average == depolarizing_matrix(size, alpha)

        expected_count = factorial(size) // (
            factorial(block_size) ** number_of_blocks * factorial(number_of_blocks)
        )
        assert count == expected_count

        # Exact energy formula on a nonconstant rational vector.
        vector = tuple(Fraction(index - (size - 1), 2) for index in range(size))
        mean = sum(vector) / size
        centered = tuple(value - mean for value in vector)
        retained_average = normalized_inner(apply_matrix(average, vector), vector)
        assert retained_average == mean * mean + alpha * squared_norm(centered)
        assert squared_norm(vector) - retained_average == (
            1 - alpha
        ) * squared_norm(centered)


def swap_partition_labels(partition: Partition, first: int, second: int) -> Partition:
    def swap(point: int) -> int:
        if point == first:
            return second
        if point == second:
            return first
        return point

    return tuple(tuple(swap(point) for point in block) for block in partition)


def check_transposition_lipschitz_bound() -> None:
    size = 8
    vector = tuple(Fraction((3 * index + 1) % 7 - 3, 3) for index in range(size))
    assert all(abs(value) <= 1 for value in vector)
    for block_size in (2, 4):
        for partition in equipartitions(tuple(range(size)), block_size):
            old_energy = normalized_inner(
                apply_matrix(block_projection(size, partition), vector), vector
            )
            for first in range(size):
                for second in range(first + 1, size):
                    swapped = swap_partition_labels(partition, first, second)
                    new_energy = normalized_inner(
                        apply_matrix(block_projection(size, swapped), vector), vector
                    )
                    assert abs(new_energy - old_energy) <= Fraction(16, size)


def coordinate_average_kernel(dimension: int, coordinate: int) -> Matrix:
    size = 1 << dimension
    toggle = 1 << coordinate
    return [
        [
            Fraction(
                int(column == row) + int(column == (row ^ toggle)),
                2,
            )
            for column in range(size)
        ]
        for row in range(size)
    ]


def check_product_cube_barycenters() -> None:
    dimension = 3
    size = 1 << dimension
    deletions = [coordinate_average_kernel(dimension, i) for i in range(dimension)]
    product = identity_matrix(size)
    for deletion in deletions:
        product = matrix_product(product, deletion)
    assert product == constant_projection(size)

    for first in range(dimension):
        for second in range(dimension):
            assert matrix_product(deletions[first], deletions[second]) == matrix_product(
                deletions[second], deletions[first]
            )

    # Averaging a product of s coordinate deletions is the equal-block
    # formula with block size 2^s.
    for subset_size in range(1, dimension + 1):
        average, _ = average_equal_block_projection(size, 1 << subset_size)
        alpha = Fraction(size // (1 << subset_size) - 1, size - 1)
        assert average == depolarizing_matrix(size, alpha)

    alpha_one = Fraction(size // 2 - 1, size - 1)
    marginal_average = depolarizing_matrix(size, alpha_one)
    product_of_averages = identity_matrix(size)
    for _ in range(dimension):
        product_of_averages = matrix_product(product_of_averages, marginal_average)
    assert product_of_averages == depolarizing_matrix(size, alpha_one**dimension)
    assert product_of_averages != constant_projection(size)


def matching_defect(partition: Partition, signs: tuple[Fraction, ...]) -> Fraction:
    projection = block_projection(len(signs), partition)
    retained = apply_matrix(projection, signs)
    return squared_norm(subtract_vectors(signs, retained))


def check_perfect_matching_law() -> None:
    for n in range(2, 6):
        size = 2 * n
        signs = (Fraction(1),) * n + (Fraction(-1),) * n
        defects = [
            matching_defect(partition, signs)
            for partition in equipartitions(tuple(range(size)), 2)
        ]
        count = len(defects)
        mean = sum(defects) / count
        variance = sum((value - mean) ** 2 for value in defects) / count
        assert mean == Fraction(n, 2 * n - 1)
        assert variance == Fraction(
            2 * (n - 1) ** 2,
            (2 * n - 1) ** 2 * (2 * n - 3),
        )


def check_permutation_graph_moments() -> None:
    size = 6
    f = tuple(map(Fraction, (-3, -2, -1, 1, 2, 3)))
    h = tuple(map(Fraction, (1, -1, 2, -2, 3, -3)))
    assert sum(f) == 0
    assert sum(h) == 0

    coefficients: list[Fraction] = []
    hamming: list[Fraction] = []
    image_counts = [[0 for _ in range(size)] for _ in range(size)]
    for permutation in permutations(range(size)):
        permuted_f = tuple(f[permutation[row]] for row in range(size))
        coefficients.append(normalized_inner(permuted_f, h))
        hamming.append(
            Fraction(sum(permutation[row] != row for row in range(size)), size)
        )
        for row, column in enumerate(permutation):
            image_counts[row][column] += 1

    count = factorial(size)
    assert len(coefficients) == count
    assert sum(coefficients) / count == 0
    assert sum(value * value for value in coefficients) / count == (
        squared_norm(f) * squared_norm(h) / (size - 1)
    )
    assert sum(hamming) / count == Fraction(size - 1, size)
    assert all(
        image_counts[row][column] == factorial(size - 1)
        for row in range(size)
        for column in range(size)
    )


def check_depolarizing_boundary() -> None:
    size = 5
    alpha = Fraction(1, 3)
    operator = depolarizing_matrix(size, alpha)
    one = Fraction(1)
    assert all(entry > 0 for row in operator for entry in row)
    assert all(sum(row) == one for row in operator)
    assert all(
        sum(operator[row][column] for row in range(size)) == one
        for column in range(size)
    )
    assert all(
        operator[row][column] == operator[column][row]
        for row in range(size)
        for column in range(size)
    )
    assert matrix_product(operator, operator) != operator
    assert all(sum(entry == one for entry in row) == 0 for row in operator)


def check_weighted_same_chart_compression() -> None:
    weights = (Fraction(1, 2), Fraction(1, 3), Fraction(1, 6))
    dimension = len(weights)
    assert sum(weights) == 1

    eigenvalues: dict[int, Fraction] = {}
    for mask in range(1 << dimension):
        eigenvalues[mask] = sum(
            weight for coordinate, weight in enumerate(weights) if not mask & (1 << coordinate)
        )
    assert eigenvalues[0] == 1
    assert all(eigenvalues[mask] < 1 for mask in range(1, 1 << dimension))

    coefficients = {
        mask: Fraction((mask * mask + 3 * mask + 1) % 11 - 5, 7)
        for mask in range(1 << dimension)
    }
    left = sum(
        (1 - eigenvalues[mask]) * coefficient * coefficient
        for mask, coefficient in coefficients.items()
    )
    right = sum(
        weight
        * sum(
            coefficient * coefficient
            for mask, coefficient in coefficients.items()
            if mask & (1 << coordinate)
        )
        for coordinate, weight in enumerate(weights)
    )
    assert left == right

    # Each individual defect is bounded by the weighted defect divided by
    # its positive weight, the finite Walsh version of (7.6).
    for coordinate, weight in enumerate(weights):
        individual = sum(
            coefficient * coefficient
            for mask, coefficient in coefficients.items()
            if mask & (1 << coordinate)
        )
        assert individual <= left / weight


Support = frozenset[tuple[int, int]]


def shift_time(support: Support, steps: int) -> Support:
    return frozenset((time + steps, lane) for time, lane in support)


def time_deletion_survives(support: Support, deleted_time: int) -> bool:
    return all(time != deleted_time for time, _lane in support)


def lane_deletion_survives(support: Support, deleted_lane: int) -> bool:
    return all(lane != deleted_lane for _time, lane in support)


def check_time_vs_lane_charts() -> None:
    cylinder: Support = frozenset({(-2, 0), (0, 1), (3, 2)})
    deleted_time = 0

    # U^{-n} E_t U^n survives chi_S exactly when E_t survives chi_(S+n),
    # equivalently when E_(t-n) survives chi_S.  Once n is outside the
    # finite time support, a fixed time-row deletion is invisible.
    for steps in range(-10, 11):
        conjugated_survives = time_deletion_survives(
            shift_time(cylinder, steps), deleted_time
        )
        translated_row_survives = time_deletion_survives(
            cylinder, deleted_time - steps
        )
        assert conjugated_survives == translated_row_survives
    assert all(
        time_deletion_survives(shift_time(cylinder, steps), deleted_time)
        for steps in range(4, 20)
    )

    # Time translation preserves every lane.  A centered Walsh sign in the
    # deleted lane is killed for all times, so its deletion defect is one.
    deleted_lane = 4
    lane_sign: Support = frozenset({(0, deleted_lane)})
    for steps in range(-20, 21):
        shifted = shift_time(lane_sign, steps)
        assert lane_deletion_survives(shifted, deleted_lane) is False
        assert lane_deletion_survives(shifted, deleted_lane + 1) is True


def main() -> None:
    checks = (
        ("Haar equal-block barycenter", check_haar_block_projection),
        ("transposition concentration input", check_transposition_lipschitz_bound),
        ("product-cube joint structure", check_product_cube_barycenters),
        ("perfect-matching defect law", check_perfect_matching_law),
        ("permutation graph moments", check_permutation_graph_moments),
        ("depolarizing Markov boundary", check_depolarizing_boundary),
        ("same-chart weighted compression", check_weighted_same_chart_compression),
        ("time-row versus lane-row chart", check_time_vs_lane_charts),
    )
    for label, check in checks:
        check()
        print(f"  PASS: {label}")
    print("R-642 Roelcke/chart-concentration ledgers: PASS")


if __name__ == "__main__":
    main()
