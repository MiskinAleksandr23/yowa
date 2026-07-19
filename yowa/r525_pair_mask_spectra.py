#!/usr/bin/env python3
"""Exact orbit Gram counts for the R-525 degree-14 pair-target masks.

The dynamic program uses integer multinomial coefficients.  Floating-point
eigenvalues are printed only as a guide; the reported contraction certificate
uses exact isotypic traces and integer ceiling-square-root bounds.
"""

from itertools import product
from math import factorial, isqrt

import numpy as np


R = 6
NORMALIZATION = R**7
COLORS = range(R)
ROWS = list(product(COLORS, repeat=2))


def canonical_pattern(values):
    names = {}
    answer = []
    for value in values:
        if value not in names:
            names[value] = len(names)
        answer.append(names[value])
    return tuple(answer)


def compositions(total):
    answer = []

    def visit(index, left, prefix):
        if index == R - 1:
            counts = tuple(prefix + [left])
            coefficient = factorial(total)
            for count in counts:
                coefficient //= factorial(count)
            answer.append((counts, coefficient))
            return
        for count in range(left + 1):
            visit(index + 1, left - count, prefix + [count])

    visit(0, total, [])
    return answer


# R-525 itself needs sizes through four.  Keeping size five available lets
# the R-534 degree-15 audit reuse the same exact Gram engine.
COMPOSITIONS = {size: compositions(size) for size in range(6)}


def is_active(counts):
    positive = [count for count in counts if count]
    return (
        len(positive) == R
        and (min(positive) >= 2 or max(positive) >= R)
    ) or (len(positive) == 2 and min(positive) >= R)


def gram_entry(
    profile,
    target_positions,
    left_row,
    right_row,
    active_predicate=is_active,
):
    """Count common remote columns for two target rows exactly."""
    blocks = []
    first = 0
    for size in profile:
        target_indices = [
            index
            for index, position in enumerate(target_positions)
            if first <= position < first + size
        ]
        blocks.append((size, target_indices))
        first += size

    distribution = {(0,) * R: 1}
    for size, target_indices in blocks:
        remote_size = size - len(target_indices)
        block_polynomial = []
        for counts, coefficient in COMPOSITIONS[remote_size]:
            good = True
            for row in (left_row, right_row):
                support = {row[index] for index in target_indices}
                support.update(color for color, count in enumerate(counts) if count)
                if len(support) < 2:
                    good = False
                    break
            if good:
                block_polynomial.append((counts, coefficient))

        successor = {}
        for old_counts, old_coefficient in distribution.items():
            for add_counts, add_coefficient in block_polynomial:
                new_counts = tuple(
                    old_counts[color] + add_counts[color] for color in COLORS
                )
                successor[new_counts] = (
                    successor.get(new_counts, 0)
                    + old_coefficient * add_coefficient
                )
        distribution = successor

    left_target_counts = [0] * R
    right_target_counts = [0] * R
    for color in left_row:
        left_target_counts[color] += 1
    for color in right_row:
        right_target_counts[color] += 1

    return sum(
        coefficient
        for remote_counts, coefficient in distribution.items()
        if active_predicate(
            tuple(
                remote_counts[color] + left_target_counts[color]
                for color in COLORS
            )
        )
        and active_predicate(
            tuple(
                remote_counts[color] + right_target_counts[color]
                for color in COLORS
            )
        )
    )


def gram_matrix(profile, target_positions, active_predicate=is_active):
    orbit_entries = {}
    gram = np.zeros((R**2, R**2), dtype=np.int64)
    for left_index, left_row in enumerate(ROWS):
        for right_index, right_row in enumerate(ROWS):
            pattern = canonical_pattern(left_row + right_row)
            if pattern not in orbit_entries:
                orbit_entries[pattern] = gram_entry(
                    profile,
                    target_positions,
                    pattern[:2],
                    pattern[2:],
                    active_predicate,
                )
            gram[left_index, right_index] = orbit_entries[pattern]
    return gram, orbit_entries


def inner_product(left, right):
    return int(np.dot(left.reshape(-1), right.reshape(-1)))


def exact_isotypic_data(gram):
    diagonal = np.eye(R, dtype=np.int64)
    off_diagonal = np.ones((R, R), dtype=np.int64) - diagonal
    gd = (gram @ diagonal.reshape(-1)).reshape(R, R)
    go = (gram @ off_diagonal.reshape(-1)).reshape(R, R)
    trivial_action = np.array(
        [[gd[0, 0], go[0, 0]], [gd[0, 1], go[0, 1]]], dtype=np.int64
    )
    trivial_trace = int(np.trace(trivial_action))

    standard_color = np.array([1, -1, 0, 0, 0, 0], dtype=np.int64)
    standard_basis = []
    standard_basis.append(np.diag(standard_color))
    standard_basis.append(
        np.array(
            [
                [standard_color[i] if i != j else 0 for j in COLORS]
                for i in COLORS
            ],
            dtype=np.int64,
        )
    )
    standard_basis.append(
        np.array(
            [
                [standard_color[j] if i != j else 0 for j in COLORS]
                for i in COLORS
            ],
            dtype=np.int64,
        )
    )
    standard_action = np.zeros((3, 3), dtype=np.int64)
    for column, basis_vector in enumerate(standard_basis):
        image = (gram @ basis_vector.reshape(-1)).reshape(R, R)
        standard_action[:, column] = [image[0, 0], image[0, 2], image[2, 0]]
        reconstruction = sum(
            int(standard_action[row, column]) * standard_basis[row]
            for row in range(3)
        )
        assert np.array_equal(image, reconstruction)
    standard_trace = int(np.trace(standard_action))

    symmetric = np.zeros((R, R), dtype=np.int64)
    for i, j, sign in ((0, 1, 1), (2, 3, 1), (0, 2, -1), (1, 3, -1)):
        symmetric[i, j] = symmetric[j, i] = sign
    antisymmetric = np.zeros((R, R), dtype=np.int64)
    u = np.array([1, 0, -1, 0, 0, 0], dtype=np.int64)
    v = np.array([0, 1, -1, 0, 0, 0], dtype=np.int64)
    antisymmetric = np.outer(u, v) - np.outer(v, u)

    def scalar_on(vector):
        image = (gram @ vector.reshape(-1)).reshape(R, R)
        numerator = inner_product(vector, image)
        denominator = inner_product(vector, vector)
        assert numerator % denominator == 0
        scalar = numerator // denominator
        assert np.array_equal(image, scalar * vector)
        return scalar

    lambda_42 = scalar_on(symmetric)
    lambda_411 = scalar_on(antisymmetric)
    assert int(np.trace(gram)) == (
        trivial_trace + 5 * standard_trace + 9 * lambda_42 + 10 * lambda_411
    )
    return (
        trivial_action,
        standard_action,
        trivial_trace,
        standard_trace,
        lambda_42,
        lambda_411,
    )


def ceiling_square_root(number):
    floor = isqrt(number)
    return floor if floor * floor == number else floor + 1


CASES = (
    ("A:44-same", (4, 2, 2, 2, 2, 2), (0, 1)),
    ("A:22-same", (4, 2, 2, 2, 2, 2), (4, 5)),
    ("A:42", (4, 2, 2, 2, 2, 2), (0, 4)),
    ("A:22-different", (4, 2, 2, 2, 2, 2), (4, 6)),
    ("B:33-same", (3, 3, 2, 2, 2, 2), (0, 1)),
    ("B:22-same", (3, 3, 2, 2, 2, 2), (6, 7)),
    ("B:33-different", (3, 3, 2, 2, 2, 2), (0, 3)),
    ("B:32", (3, 3, 2, 2, 2, 2), (0, 6)),
    ("B:22-different", (3, 3, 2, 2, 2, 2), (6, 8)),
)


def main():
    for name, profile, target_positions in CASES:
        gram, orbit_entries = gram_matrix(profile, target_positions)
        (
            trivial_action,
            standard_action,
            trivial_trace,
            standard_trace,
            lambda_42,
            lambda_411,
        ) = exact_isotypic_data(gram)
        eigenvalues = np.linalg.eigvalsh(gram.astype(float))
        eigenvalues[np.abs(eigenvalues) < 1e-4] = 0
        singular_values = np.sqrt(np.maximum(eigenvalues, 0)) / NORMALIZATION
        certificate_numerator = (
            ceiling_square_root(2 * trivial_trace)
            + 5 * ceiling_square_root(3 * standard_trace)
            + 9 * ceiling_square_root(lambda_42)
            + 10 * ceiling_square_root(lambda_411)
        )
        print(name)
        print("  support:", int(np.trace(gram)))
        print("  orbit entries:", sorted(orbit_entries.items()))
        print("  trivial action:", trivial_action.tolist())
        print("  standard action:", standard_action.tolist())
        print(
            "  exact traces/scalars:",
            trivial_trace,
            standard_trace,
            lambda_42,
            lambda_411,
        )
        print(
            "  guide S1/S2/Sinf:",
            float(np.sum(singular_values)),
            float(np.linalg.norm(singular_values)),
            float(np.max(singular_values)),
        )
        print(
            "  exact S1 upper certificate:",
            f"{certificate_numerator}/{NORMALIZATION}",
        )


if __name__ == "__main__":
    main()
