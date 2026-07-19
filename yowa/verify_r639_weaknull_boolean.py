#!/usr/bin/env python3
"""Finite ledgers for R-639's weak-null Boolean-basis obstruction.

The checks are exact and finite:

* masks chi(e_n) and pads chi(e_0+e_n) form one orthonormal family;
* under every permutation chart of the 3-bit cube, the fixed secret's
  deletion energy forces one member of every mask/pad pair to retain at
  least one quarter of that energy;
* under every invertible linear chart of the 4-bit cube, every coordinate
  used by the secret occurs in exactly one member of each character pair;
* a uniform random linear chart gives a fixed nonzero character coordinate
  incidence 2^(d-1)/(2^d-1), not a vanishing influence;
* the quadratic bent chaos (-1)^(x dot y) has a flat Walsh spectrum and
  deletion energy 1/2 in every active raw coordinate.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from itertools import permutations


def parity(value: int) -> int:
    return value.bit_count() & 1


def character(vector: int, point: int) -> int:
    return -1 if parity(vector & point) else 1


def inner_product(first: list[int], second: list[int]) -> Fraction:
    assert len(first) == len(second)
    return Fraction(sum(a * b for a, b in zip(first, second)), len(first))


def check_mask_pad_orthonormality(dimension: int = 7) -> None:
    secret = 1
    vectors: list[int] = []
    for index in range(1, dimension):
        mask = 1 << index
        vectors.extend((mask, secret ^ mask))

    rows = [
        [character(vector, point) for point in range(1 << dimension)]
        for vector in vectors
    ]
    for left, first in enumerate(rows):
        for right, second in enumerate(rows):
            expected = Fraction(int(left == right), 1)
            assert inner_product(first, second) == expected

    for index in range(1, dimension):
        mask = 1 << index
        pad = secret ^ mask
        for point in range(1 << dimension):
            assert character(mask, point) * character(pad, point) == character(
                secret, point
            )


def deletion_energy_under_chart(
    values: list[int], chart: tuple[int, ...], coordinate: int
) -> Fraction:
    """Squared L2 distance from the complement of one chart bit.

    The chart is a permutation x -> chart[x].  A deletion fiber has two
    points whose chart labels differ in exactly `coordinate`.  For a sign,
    conditional variance is one on a disagreeing fiber and zero otherwise.
    """

    size = len(chart)
    assert size and size & (size - 1) == 0
    inverse = [0] * size
    for source, target in enumerate(chart):
        inverse[target] = source

    disagreements = 0
    toggle = 1 << coordinate
    for source, target in enumerate(chart):
        mate = inverse[target ^ toggle]
        disagreements += int(values[source] != values[mate])
    return Fraction(disagreements, size)


def check_all_nonlinear_three_bit_charts() -> None:
    dimension = 3
    size = 1 << dimension
    secret_vector = 1
    secret = [character(secret_vector, point) for point in range(size)]
    masks = {
        index: [character(1 << index, point) for point in range(size)]
        for index in range(1, dimension)
    }
    pads = {
        index: [character(secret_vector ^ (1 << index), point) for point in range(size)]
        for index in range(1, dimension)
    }

    chart_count = 0
    for chart in permutations(range(size)):
        chart_count += 1
        secret_energies = [
            deletion_energy_under_chart(secret, chart, coordinate)
            for coordinate in range(dimension)
        ]
        # The intersection of the three deletion algebras is scalar.
        assert any(energy > 0 for energy in secret_energies)

        for coordinate, secret_energy in enumerate(secret_energies):
            for index in range(1, dimension):
                mask_energy = deletion_energy_under_chart(
                    masks[index], chart, coordinate
                )
                pad_energy = deletion_energy_under_chart(
                    pads[index], chart, coordinate
                )
                # D_A(secret) <= D_A(mask)+D_A(pad), squared crudely.
                assert 4 * max(mask_energy, pad_energy) >= secret_energy

    assert chart_count == 40_320


def ordered_bases(dimension: int):
    """Yield every ordered basis of F_2^dimension as bit vectors."""

    nonzero = range(1, 1 << dimension)

    def extend(prefix: tuple[int, ...], span: frozenset[int]):
        if len(prefix) == dimension:
            yield prefix
            return
        for vector in nonzero:
            if vector in span:
                continue
            enlarged = frozenset(span | {item ^ vector for item in span})
            yield from extend(prefix + (vector,), enlarged)

    yield from extend((), frozenset({0}))


def coordinate_table(basis: tuple[int, ...]) -> dict[int, int]:
    dimension = len(basis)
    table: dict[int, int] = {}
    for coefficients in range(1 << dimension):
        vector = 0
        for index, basis_vector in enumerate(basis):
            if coefficients & (1 << index):
                vector ^= basis_vector
        assert vector not in table
        table[vector] = coefficients
    return table


def check_all_linear_four_bit_charts() -> None:
    dimension = 4
    secret = 1
    representation_counts: Counter[int] = Counter()
    count = 0

    for basis in ordered_bases(dimension):
        count += 1
        coordinates = coordinate_table(basis)
        secret_coordinates = coordinates[secret]
        representation_counts[secret_coordinates] += 1
        assert secret_coordinates

        for coordinate in range(dimension):
            if not (secret_coordinates & (1 << coordinate)):
                continue
            for index in range(1, dimension):
                mask_coordinates = coordinates[1 << index]
                pad_coordinates = coordinates[secret ^ (1 << index)]
                # Coordinate representations add over F_2.
                assert mask_coordinates ^ pad_coordinates == secret_coordinates
                mask_uses = bool(mask_coordinates & (1 << coordinate))
                pad_uses = bool(pad_coordinates & (1 << coordinate))
                assert mask_uses != pad_uses

    assert count == 20_160  # |GL(4,2)|
    assert set(representation_counts) == set(range(1, 1 << dimension))
    assert len(set(representation_counts.values())) == 1

    total = sum(representation_counts.values())
    for coordinate in range(dimension):
        uses = sum(
            multiplicity
            for vector, multiplicity in representation_counts.items()
            if vector & (1 << coordinate)
        )
        assert Fraction(uses, total) == Fraction(
            1 << (dimension - 1), (1 << dimension) - 1
        )


def bent_value(m: int, point: int) -> int:
    x = point & ((1 << m) - 1)
    y = point >> m
    return -1 if parity(x & y) else 1


def check_bent_chaos(max_m: int = 4) -> None:
    for m in range(1, max_m + 1):
        dimension = 2 * m
        size = 1 << dimension
        values = [bent_value(m, point) for point in range(size)]
        identity_chart = tuple(range(size))

        # Every Walsh coefficient has normalized magnitude 2^(-m).
        for vector in range(size):
            raw_transform = sum(
                values[point] * character(vector, point) for point in range(size)
            )
            assert abs(raw_transform) == 1 << m

        # Every active coordinate has conditional-variance energy exactly 1/2.
        for coordinate in range(dimension):
            assert (
                deletion_energy_under_chart(values, identity_chart, coordinate)
                == Fraction(1, 2)
            )


def main() -> None:
    check_mask_pad_orthonormality()
    check_all_nonlinear_three_bit_charts()
    check_all_linear_four_bit_charts()
    check_bent_chaos()
    print("R-639 weak-null Boolean obstruction ledgers: PASS")


if __name__ == "__main__":
    main()
