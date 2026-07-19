#!/usr/bin/env python3
"""Finite exact ledgers for R-644's randomized-chart audit.

The checks cover:

* the dyadic typewriter: timewise means shrink while every point is hit at
  every level;
* the explicit interval-exchange approximation S_N to the doubling graph;
* formulas (5.2)--(5.5) in a finite product, with the pullback orientation
  V_G E V_G^{-1};
* the selector lower bound (5.6);
* the two-sided image-partition condition for full-chart cut and paste;
* the moving-lane coordinate escape (6.8);
* pointwise-versus-cofinite failure for strongly convergent projections.

All probability calculations use Fraction.  The script checks finite
algebraic identities, not qualitative mixing, saturation, or an infinite
ordinary-tail assertion.
"""

from __future__ import annotations

from fractions import Fraction
from typing import Callable


Vector = tuple[Fraction, ...]


def mean(values: Vector) -> Fraction:
    return sum(values, Fraction(0)) / len(values)


def squared_norm(values: Vector) -> Fraction:
    return mean(tuple(value * value for value in values))


def subtract(left: Vector, right: Vector) -> Vector:
    return tuple(a - b for a, b in zip(left, right))


def check_typewriter() -> None:
    """Every dyadic point is hit once per level although each mean shrinks."""

    depth = 7
    denominator = 1 << depth
    hit_counts = [0] * denominator
    last_mass = Fraction(1)
    for level in range(depth + 1):
        number_of_intervals = 1 << level
        mass = Fraction(1, number_of_intervals)
        assert mass <= last_mass
        last_mass = mass
        level_hits = [0] * denominator
        for interval in range(number_of_intervals):
            left = interval * (denominator // number_of_intervals)
            right = (interval + 1) * (denominator // number_of_intervals)
            assert Fraction(right - left, denominator) == mass
            for point in range(left, right):
                level_hits[point] += 1
                hit_counts[point] += 1
        assert level_hits == [1] * denominator
    assert hit_counts == [depth + 1] * denominator
    assert last_mass == Fraction(1, 1 << depth)


def check_doubling_approximation() -> None:
    """The 2N source cells map bijectively to alternating target half-cells."""

    for size in (2, 3, 5, 8):
        target_cell = []
        for source in range(2 * size):
            branch, residue = divmod(source, size)
            target_cell.append(2 * residue + branch)
        assert sorted(target_cell) == list(range(2 * size))

        # Test exact error at the left endpoint and two interior points of
        # each half-open source interval.  The analytic affine formula in the
        # report certifies the full uniform 1/(2N) bound from (4.4).
        for source in range(2 * size):
            branch, residue = divmod(source, size)
            source_left = Fraction(source, 2 * size)
            target_left = Fraction(2 * residue + branch, 2 * size)
            for offset in (
                Fraction(0),
                Fraction(1, 4 * size),
                Fraction(3, 8 * size),
            ):
                y = source_left + offset
                doubled = 2 * y
                if doubled >= 1:
                    doubled -= 1
                image = target_left + offset
                assert abs(image - doubled) <= Fraction(1, 2 * size)


def average_coordinate(
    values: Vector, z_size: int, y_bits: int, coordinate: int
) -> Vector:
    """Reference deletion expectation on Z x {0,1}^y_bits."""

    y_size = 1 << y_bits
    output: list[Fraction] = []
    if coordinate == 0:
        for z in range(z_size):
            for y in range(y_size):
                output.append(
                    sum(values[z2 * y_size + y] for z2 in range(z_size)) / z_size
                )
        return tuple(output)

    bit = coordinate - 1
    toggle = 1 << bit
    for z in range(z_size):
        for y in range(y_size):
            output.append(
                (values[z * y_size + y] + values[z * y_size + (y ^ toggle)]) / 2
            )
    return tuple(output)


def compose_values(values: Vector, permutation: tuple[int, ...]) -> Vector:
    """C_G f=f o G for a permutation G of the finite probability space."""

    return tuple(values[permutation[index]] for index in range(len(values)))


def inverse_permutation(permutation: tuple[int, ...]) -> tuple[int, ...]:
    inverse = [0] * len(permutation)
    for source, target in enumerate(permutation):
        inverse[target] = source
    return tuple(inverse)


def conjugated_expectation(
    values: Vector,
    permutation: tuple[int, ...],
    z_size: int,
    y_bits: int,
    coordinate: int,
) -> Vector:
    inverse = inverse_permutation(permutation)
    output_function = compose_values(values, inverse)
    deleted = average_coordinate(output_function, z_size, y_bits, coordinate)
    return compose_values(deleted, permutation)


def check_vertical_splicing() -> None:
    """Verify (5.2)--(5.6) with a nontrivial measurable finite field."""

    z_size = 3
    y_bits = 2
    y_size = 1 << y_bits
    # Three nontrivial fiber permutations, written source -> output.
    fibers = (
        (0, 1, 2, 3),
        (1, 0, 3, 2),
        (2, 3, 1, 0),
    )
    for fiber in fibers:
        assert sorted(fiber) == list(range(y_size))
    fiber_inverses = tuple(inverse_permutation(fiber) for fiber in fibers)

    total_permutation = tuple(
        z * y_size + fibers[z][y] for z in range(z_size) for y in range(y_size)
    )
    assert sorted(total_permutation) == list(range(z_size * y_size))

    values = tuple(
        Fraction((7 * z + 5 * y + 3 * z * y) % 17 - 8, 5)
        for z in range(z_size)
        for y in range(y_size)
    )

    # Fiber deletion identities (5.2)--(5.3).
    for coordinate in (1, 2):
        actual = conjugated_expectation(
            values, total_permutation, z_size, y_bits, coordinate
        )
        expected: list[Fraction] = []
        for z in range(z_size):
            fiber_values = tuple(values[z * y_size + y] for y in range(y_size))
            output_function = compose_values(fiber_values, fiber_inverses[z])
            deleted = average_coordinate(output_function, 1, y_bits, coordinate)
            expected.extend(compose_values(deleted, fibers[z]))
        assert actual == tuple(expected)

        left_energy = squared_norm(subtract(values, actual))
        right_energy = sum(
            squared_norm(
                subtract(
                    tuple(values[z * y_size + y] for y in range(y_size)),
                    tuple(expected[z * y_size + y] for y in range(y_size)),
                )
            )
            for z in range(z_size)
        ) / z_size
        assert left_energy == right_energy

    # Selector formula (5.4).
    actual_selector = conjugated_expectation(
        values, total_permutation, z_size, y_bits, 0
    )
    formula_selector: list[Fraction] = []
    for z in range(z_size):
        for y in range(y_size):
            output_y = fibers[z][y]
            formula_selector.append(
                sum(
                    values[z2 * y_size + fiber_inverses[z2][output_y]]
                    for z2 in range(z_size)
                )
                / z_size
            )
    assert actual_selector == tuple(formula_selector)

    # Output-coordinate variance formula (5.5).
    selector_energy = squared_norm(subtract(values, actual_selector))
    variance_total = Fraction(0)
    for output_y in range(y_size):
        column = tuple(
            values[z * y_size + fiber_inverses[z][output_y]]
            for z in range(z_size)
        )
        column_mean = mean(column)
        variance_total += mean(tuple((entry - column_mean) ** 2 for entry in column))
    variance_total /= y_size
    assert selector_energy == variance_total

    # Branch-independent lower bound (5.6).
    global_mean = mean(values)
    fiber_means = tuple(
        mean(tuple(values[z * y_size + y] for y in range(y_size)))
        for z in range(z_size)
    )
    lower_bound = mean(tuple((entry - global_mean) ** 2 for entry in fiber_means))
    assert selector_energy >= lower_bound


def piecewise_map(
    source_partition: tuple[int, ...],
    branches: tuple[tuple[int, ...], ...],
) -> tuple[int, ...]:
    return tuple(branches[source_partition[x]][x] for x in range(len(source_partition)))


def check_full_chart_tiling() -> None:
    """A piecewise permutation is invertible exactly in the tiling case."""

    identity = (0, 1, 2, 3, 4, 5)
    shift = (3, 4, 5, 0, 1, 2)
    partition = (0, 0, 0, 1, 1, 1)

    good = piecewise_map(partition, (shift, shift))
    assert sorted(good) == list(range(6))
    good_images = ({good[x] for x in range(3)}, {good[x] for x in range(3, 6)})
    assert good_images[0].isdisjoint(good_images[1])
    assert good_images[0] | good_images[1] == set(range(6))

    bad = piecewise_map(partition, (identity, shift))
    assert len(set(bad)) < len(bad)
    bad_images = ({bad[x] for x in range(3)}, {bad[x] for x in range(3, 6)})
    assert not bad_images[0].isdisjoint(bad_images[1])


def cube_expectation(values: Vector, dimension: int, coordinate: int) -> Vector:
    toggle = 1 << coordinate
    return tuple(
        (values[x] + values[x ^ toggle]) / 2 for x in range(1 << dimension)
    )


def cube_permutation(dimension: int, first: int, second: int) -> tuple[int, ...]:
    permutation = []
    for point in range(1 << dimension):
        first_bit = (point >> first) & 1
        second_bit = (point >> second) & 1
        target = point
        if first_bit != second_bit:
            target ^= (1 << first) | (1 << second)
        permutation.append(target)
    return tuple(permutation)


def check_moving_lane_escape() -> None:
    """Swapping the bad lane beyond s gives the exact ledger (6.8)."""

    dimension = 7
    lane_zero = tuple(
        Fraction(1 if ((point >> 0) & 1) else -1)
        for point in range(1 << dimension)
    )
    assert mean(lane_zero) == 0
    assert squared_norm(lane_zero) == 1

    for stage in range(1, dimension - 1):
        bad_coordinate = stage + 1
        swap = cube_permutation(dimension, 0, bad_coordinate)
        for coordinate in range(stage + 1):
            expectation = conjugated_cube_expectation(
                lane_zero, swap, dimension, coordinate
            )
            assert squared_norm(subtract(lane_zero, expectation)) == 0
        expectation = conjugated_cube_expectation(
            lane_zero, swap, dimension, bad_coordinate
        )
        assert squared_norm(subtract(lane_zero, expectation)) == 1


def conjugated_cube_expectation(
    values: Vector,
    permutation: tuple[int, ...],
    dimension: int,
    coordinate: int,
) -> Vector:
    inverse = inverse_permutation(permutation)
    output_function = compose_values(values, inverse)
    deleted = cube_expectation(output_function, dimension, coordinate)
    return compose_values(deleted, permutation)


def check_pointwise_not_cofinite() -> None:
    """Finite vectors model the projection calculation in (6.4)."""

    horizon = 20
    for stage in (1, 4, 9):
        losses = [Fraction(int(time > stage)) for time in range(horizon)]
        assert all(loss == 0 for loss in losses[: stage + 1])
        for cutoff in (0, stage, stage + 1, horizon - 2):
            assert max(losses[cutoff:]) == 1
    for fixed_time in range(10):
        assert all(Fraction(int(fixed_time > stage)) == 0 for stage in range(fixed_time, 15))


def run_check(name: str, check: Callable[[], None]) -> None:
    check()
    print(f"PASS {name}")


def main() -> None:
    checks = (
        ("typewriter", check_typewriter),
        ("doubling approximation", check_doubling_approximation),
        ("vertical splicing", check_vertical_splicing),
        ("full-chart tiling", check_full_chart_tiling),
        ("moving lane", check_moving_lane_escape),
        ("pointwise/cofinite", check_pointwise_not_cofinite),
    )
    for name, check in checks:
        run_check(name, check)
    print("All R-644 finite ledgers passed.")


if __name__ == "__main__":
    main()
