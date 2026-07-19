#!/usr/bin/env python3
"""Finite exact ledgers for R-641's stationary type obstruction.

On the N-bit Walsh cube, coordinate deletion is the orthogonal Markov
projection

    E_i chi_S = chi_S  if i not in S, and 0 otherwise.

The checks below verify exactly that:

* the deletion kernels are positive bistochastic, symmetric, and idempotent;
* the E_i are commuting conditional expectations on Walsh characters;
* the first m deletion ranges have a centered tail core of dimension
  2^(N-m)-1, while all N deletion ranges intersect only in the constants;
* a fresh tail sign realizes every finite head of the common-core type;
* a coordinate permutation supported on the tail is a multiplicative
  common shift, commutes with every head deletion, and keeps the fresh
  sign's entire orbit in the head core;
* along increasing finite completions the witness escapes every fixed
  deletion index, although each completed finite cube has scalar full core.

Only the finite algebraic/Markov/covariance clauses are being checked.  A
finite permutation is not mixing; R-641 keeps mixing in the named source
diagram rather than pretending it is a finite property.
"""

from __future__ import annotations

from fractions import Fraction


ZERO = None


def deletion_on_character(mask: int, coordinate: int) -> int | None:
    """Return the Walsh label after E_coordinate, or None for zero."""

    return ZERO if mask & (1 << coordinate) else mask


def multiply_characters(left: int, right: int) -> int:
    """Walsh multiplication chi_left * chi_right = chi_(left xor right)."""

    return left ^ right


def multiply_optional(left: int | None, right: int | None) -> int | None:
    if left is ZERO or right is ZERO:
        return ZERO
    return multiply_characters(left, right)


def average_kernel(dimension: int, coordinate: int) -> list[list[Fraction]]:
    """Point-basis matrix of conditional expectation over one fair bit."""

    size = 1 << dimension
    toggle = 1 << coordinate
    return [
        [
            Fraction(int(target == source) + int(target == (source ^ toggle)), 2)
            for target in range(size)
        ]
        for source in range(size)
    ]


def matrix_product(
    left: list[list[Fraction]], right: list[list[Fraction]]
) -> list[list[Fraction]]:
    size = len(left)
    assert size == len(right)
    return [
        [sum(left[i][k] * right[k][j] for k in range(size)) for j in range(size)]
        for i in range(size)
    ]


def check_markov_projection_kernels(dimension: int = 5) -> None:
    size = 1 << dimension
    one = Fraction(1)
    zero = Fraction(0)
    kernels = [average_kernel(dimension, coordinate) for coordinate in range(dimension)]

    for coordinate, kernel in enumerate(kernels):
        # Positivity, preservation of constants and trace, and self-adjointness.
        assert all(entry >= 0 for row in kernel for entry in row)
        assert all(sum(row) == one for row in kernel)
        assert all(
            sum(kernel[row][column] for row in range(size)) == one
            for column in range(size)
        )
        assert all(kernel[i][j] == kernel[j][i] for i in range(size) for j in range(size))
        assert matrix_product(kernel, kernel) == kernel
        assert all(
            kernel[source][target] == zero
            for source in range(size)
            for target in range(size)
            if target not in (source, source ^ (1 << coordinate))
        )

    # Distinct coordinate averages commute.
    for first in range(dimension):
        for second in range(dimension):
            assert matrix_product(kernels[first], kernels[second]) == matrix_product(
                kernels[second], kernels[first]
            )


def check_walsh_conditional_expectations(dimension: int = 7) -> None:
    size = 1 << dimension
    for coordinate in range(dimension):
        for mask in range(size):
            once = deletion_on_character(mask, coordinate)
            twice = ZERO if once is ZERO else deletion_on_character(once, coordinate)
            assert twice == once  # idempotence

            for other in range(dimension):
                left = deletion_on_character(mask, coordinate)
                left = ZERO if left is ZERO else deletion_on_character(left, other)
                right = deletion_on_character(mask, other)
                right = ZERO if right is ZERO else deletion_on_character(right, coordinate)
                assert left == right  # commuting projections

            # Conditional-expectation module identity on character pairs:
            # E_i(chi_S E_i chi_R) = E_i chi_S E_i chi_R.
            for other_mask in range(size):
                expected_other = deletion_on_character(other_mask, coordinate)
                inside = multiply_optional(mask, expected_other)
                left = ZERO if inside is ZERO else deletion_on_character(inside, coordinate)
                right = multiply_optional(
                    deletion_on_character(mask, coordinate), expected_other
                )
                assert left == right


def fixed_character_labels(dimension: int, deleted_head: int) -> list[int]:
    """Walsh labels fixed by E_0,...,E_(deleted_head-1)."""

    head_mask = (1 << deleted_head) - 1
    return [mask for mask in range(1 << dimension) if not mask & head_mask]


def check_core_dimensions(max_dimension: int = 9) -> None:
    for dimension in range(1, max_dimension + 1):
        for head in range(dimension + 1):
            fixed = fixed_character_labels(dimension, head)
            assert len(fixed) == 1 << (dimension - head)
            assert len([mask for mask in fixed if mask]) == (1 << (dimension - head)) - 1

        # Once every coordinate is deleted, only chi_empty = 1 remains.
        assert fixed_character_labels(dimension, dimension) == [0]


def tail_cycle(dimension: int, head: int) -> tuple[int, ...]:
    """Fix the head coordinates and cyclically permute the nonempty tail."""

    assert 0 <= head < dimension
    permutation = list(range(dimension))
    tail = list(range(head, dimension))
    for index, coordinate in enumerate(tail):
        permutation[coordinate] = tail[(index + 1) % len(tail)]
    return tuple(permutation)


def permute_mask(mask: int, permutation: tuple[int, ...]) -> int:
    result = 0
    for source, target in enumerate(permutation):
        if mask & (1 << source):
            result |= 1 << target
    return result


def check_tail_covariance(dimension: int = 8, head: int = 4) -> None:
    assert 0 < head < dimension
    permutation = tail_cycle(dimension, head)
    size = 1 << dimension

    # The common shift is a bijective Boolean-coordinate permutation and
    # therefore acts multiplicatively on Walsh characters.
    images = {permute_mask(mask, permutation) for mask in range(size)}
    assert images == set(range(size))
    assert permute_mask(0, permutation) == 0
    for left in range(size):
        for right in range(size):
            assert permute_mask(left ^ right, permutation) == (
                permute_mask(left, permutation) ^ permute_mask(right, permutation)
            )

    # Because the head is fixed, U E_i = E_i U for every tested deletion.
    for coordinate in range(head):
        for mask in range(size):
            deleted = deletion_on_character(mask, coordinate)
            left = ZERO if deleted is ZERO else permute_mask(deleted, permutation)
            shifted = permute_mask(mask, permutation)
            right = deletion_on_character(shifted, coordinate)
            assert left == right

    # A fresh centered sign and its whole finite orbit stay in the common
    # fixed range of all head deletions.
    fresh = 1 << head
    orbit: list[int] = []
    current = fresh
    for _ in range(dimension - head):
        orbit.append(current)
        assert current != 0
        assert current in fixed_character_labels(dimension, head)
        for coordinate in range(head):
            assert deletion_on_character(current, coordinate) == current
        current = permute_mask(current, permutation)
    assert current == fresh
    assert len(set(orbit)) == dimension - head


def check_escape_schedule(max_tested_head: int = 10) -> None:
    for tested_head in range(max_tested_head + 1):
        dimension = tested_head + 3
        fresh_coordinate = tested_head
        witness = 1 << fresh_coordinate

        # The centered sign satisfies every currently tested E_i x = x.
        for coordinate in range(tested_head):
            assert deletion_on_character(witness, coordinate) == witness

        # The next deletion sees it, and the completed family has scalar core.
        assert deletion_on_character(witness, fresh_coordinate) is ZERO
        assert fixed_character_labels(dimension, dimension) == [0]

        # A tail-supported common shift preserves the finite head core.
        permutation = tail_cycle(dimension, tested_head)
        shifted = permute_mask(witness, permutation)
        assert shifted in fixed_character_labels(dimension, tested_head)


def main() -> None:
    check_markov_projection_kernels()
    check_walsh_conditional_expectations()
    check_core_dimensions()
    check_tail_covariance()
    check_escape_schedule()
    print("R-641 stationary type and nonstandard-core ledgers: PASS")


if __name__ == "__main__":
    main()
