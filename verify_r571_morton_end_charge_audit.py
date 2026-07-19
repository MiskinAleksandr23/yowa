#!/usr/bin/env python3
"""Independent finite ledgers for the R-571 audit of R-567."""

from __future__ import annotations

from collections import defaultdict, deque
from fractions import Fraction
from itertools import product


def carry_step(k: int) -> int:
    return (2 * 4**k + 1) // 3


def trailing_ones_capped(value: int, bits: int) -> int:
    answer = 0
    while answer < bits and ((value >> answer) & 1):
        answer += 1
    return answer


def morton(x: int, y: int, bits: int) -> int:
    return sum(
        (((x >> bit) & 1) + 2 * ((y >> bit) & 1)) * 4**bit
        for bit in range(bits)
    )


def split_morton(value: int, bits: int) -> tuple[int, int]:
    x = 0
    y = 0
    for bit in range(bits):
        digit = (value // 4**bit) % 4
        x |= (digit & 1) << bit
        y |= ((digit >> 1) & 1) << bit
    return x, y


def finite_type(alpha: int, site: int, bits: int) -> tuple[int, int]:
    modulus = 4**bits
    x, y = split_morton((alpha + site) % modulus, bits)
    return trailing_ones_capped(x, bits), trailing_ones_capped(y, bits)


def finite_row(alpha: int, site: int, bits: int) -> frozenset[int]:
    modulus = 4**bits
    k, ell = finite_type(alpha, site, bits)
    return frozenset(
        {
            site % modulus,
            (site + carry_step(k)) % modulus,
            (site + 2 * carry_step(ell)) % modulus,
        }
    )


def check_morton_orbits_carries_and_covariance() -> None:
    for bits in range(1, 7):
        side = 2**bits
        modulus = 4**bits
        images = {morton(x, y, bits) for x in range(side) for y in range(side)}
        assert images == set(range(modulus))

        for x in range(side):
            for y in range(side):
                current = morton(x, y, bits)
                k = trailing_ones_capped(x, bits)
                ell = trailing_ones_capped(y, bits)
                moved_x = morton((x + 1) % side, y, bits)
                moved_y = morton(x, (y + 1) % side, bits)
                assert (moved_x - current) % modulus == carry_step(k) % modulus
                assert (moved_y - current) % modulus == 2 * carry_step(ell) % modulus

        sample_step = max(1, modulus // 29)
        for alpha in range(0, modulus, sample_step):
            for site in range(-2 * side, 2 * side + 1):
                assert finite_type(alpha + 1, site, bits) == finite_type(
                    alpha, site + 1, bits
                )
                rerooted = finite_row(alpha + 1, site, bits)
                shifted = frozenset(
                    (vertex - 1) % modulus
                    for vertex in finite_row(alpha, site + 1, bits)
                )
                assert rerooted == shifted


def triangular_neighbors(vertex: tuple[int, int]):
    i, j = vertex
    steps = ((1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1))
    for di, dj in steps:
        yield i + di, j + dj


def check_degree_connectivity_and_one_end_shadow() -> None:
    for side in range(3, 13):
        hyperedge_degree = defaultdict(int)
        graph_neighbors = defaultdict(set)
        for i in range(side):
            for j in range(side):
                triangle = (
                    (i, j),
                    ((i + 1) % side, j),
                    (i, (j + 1) % side),
                )
                assert len(set(triangle)) == 3
                for vertex in triangle:
                    hyperedge_degree[vertex] += 1
                for first in triangle:
                    for second in triangle:
                        if first != second:
                            graph_neighbors[first].add(second)
        assert set(hyperedge_degree.values()) == {3}
        assert set(map(len, graph_neighbors.values())) == {6}

    # Every finite square complement has one connected outer annulus.
    for outer in range(3, 10):
        for inner in range(0, outer - 1):
            vertices = {
                (i, j)
                for i in range(-outer, outer + 1)
                for j in range(-outer, outer + 1)
                if not (-inner <= i <= inner and -inner <= j <= inner)
            }
            start = next(iter(vertices))
            seen = {start}
            queue = deque([start])
            while queue:
                vertex = queue.popleft()
                for neighbor in triangular_neighbors(vertex):
                    if neighbor in vertices and neighbor not in seen:
                        seen.add(neighbor)
                        queue.append(neighbor)
            assert seen == vertices


def polynomial_multiply(first: int, second: int) -> int:
    answer = 0
    while second:
        if second & 1:
            answer ^= first
        first <<= 1
        second >>= 1
    return answer


def gf2_rank(rows) -> tuple[int, dict[int, int]]:
    pivots: dict[int, int] = {}
    for row in rows:
        value = row
        while value:
            pivot = value.bit_length() - 1
            if pivot in pivots:
                value ^= pivots[pivot]
            else:
                pivots[pivot] = value
                break
    return len(pivots), pivots


def in_span(vector: int, pivots: dict[int, int]) -> bool:
    value = vector
    while value:
        pivot = value.bit_length() - 1
        if pivot not in pivots:
            return False
        value ^= pivots[pivot]
    return True


def rectangle_triangle_rows(width: int, height: int):
    def bit(i: int, j: int) -> int:
        return 1 << (i * height + j)

    for i in range(width - 1):
        for j in range(height - 1):
            yield bit(i, j) ^ bit(i + 1, j) ^ bit(i, j + 1)


def quotient_images(width: int, height: int):
    powers = [1]
    for _ in range(1, height):
        powers.append(polynomial_multiply(powers[-1], 0b11))
    for i in range(width):
        for j in range(height):
            yield powers[j] << i


def check_row_space_no_binomial_and_aligned_rank() -> None:
    for width in range(2, 9):
        for height in range(2, 9):
            internal_rank, pivots = gf2_rank(
                rectangle_triangle_rows(width, height)
            )
            assert internal_rank == (width - 1) * (height - 1)
            expected_charge_rank = width + height - 1
            assert width * height - internal_rank == expected_charge_rank
            quotient_rank, _ = gf2_rank(quotient_images(width, height))
            assert quotient_rank == expected_charge_rank

            # No two physical vertices have equal finite-row charge.
            for first in range(width * height):
                for second in range(first):
                    assert not in_span((1 << first) ^ (1 << second), pivots)

    for exponent in range(1, 8):
        side = 2**exponent
        rank, _ = gf2_rank(quotient_images(side, side))
        assert rank == 2 * side - 1
        assert rank == 2 ** (exponent + 1) - 1


def add_pair_sets(*sets):
    answer = set()
    for values in sets:
        answer.symmetric_difference_update(values)
    return answer


def translate_pairs(values, di: int, dj: int):
    return {(i + di, j + dj) for i, j in values}


def check_wired_currents_and_physical_escape() -> None:
    power = {(0, 0)}
    current = set()
    for degree_value in range(65):
        current.symmetric_difference_update(power)
        boundary = add_pair_sets(
            current,
            translate_pairs(current, 1, 0),
            translate_pairs(current, 0, 1),
        )
        next_power = add_pair_sets(
            translate_pairs(power, 1, 0), translate_pairs(power, 0, 1)
        )
        assert boundary == ({(0, 0)} ^ next_power)
        assert all(i + j == degree_value + 1 for i, j in next_power)

        if next_power:
            maximum_coordinate = max(max(i, j) for i, j in next_power)
            bits = max(1, maximum_coordinate.bit_length())
            physical_sites = {morton(i, j, bits) for i, j in next_power}
            distance = degree_value + 1
            assert min(physical_sites) * 16 >= distance * distance
        power = next_power


def check_catalog_unit_and_full_saturation() -> None:
    p00 = 0b111
    p10 = 0b1101
    assert polynomial_multiply(0b101, p00) ^ polynomial_multiply(0b10, p10) == 1

    # On every finite cyclic ground set, opening all translates of these
    # two unit-ideal generators spans every vertex boundary.
    for size in range(5, 18):
        mask = (1 << size) - 1

        def cyclic_shift(polynomial: int, shift: int) -> int:
            answer = 0
            for exponent in range(polynomial.bit_length()):
                if (polynomial >> exponent) & 1:
                    answer ^= 1 << ((exponent + shift) % size)
            return answer & mask

        rows = [
            cyclic_shift(polynomial, shift)
            for polynomial in (p00, p10)
            for shift in range(size)
        ]
        rank, _ = gf2_rank(rows)
        assert rank == size


def crossing_count(length: int, offsets: tuple[int, ...]) -> int:
    diameter = max(offsets) - min(offsets)
    intervals = sorted((-offset, length - 1 - offset) for offset in offsets)
    union_size = 0
    left, right = intervals[0]
    for next_left, next_right in intervals[1:]:
        if next_left <= right + 1:
            right = max(right, next_right)
        else:
            union_size += right - left + 1
            left, right = next_left, next_right
    union_size += right - left + 1

    intersection_left = max(left for left, _ in intervals)
    intersection_right = min(right for _, right in intervals)
    all_inside_size = max(0, intersection_right - intersection_left + 1)
    count = union_size - all_inside_size
    assert count <= 6 * min(diameter, length)
    return count


def type_shell_mass(shell: int) -> Fraction:
    cumulative = 1 - Fraction(1, 2 ** (shell + 1))
    previous = 0 if shell == 0 else 1 - Fraction(1, 2**shell)
    return cumulative**2 - previous**2


def check_crossing_square_root_bound() -> None:
    for shell in range(20):
        enumerated = sum(
            Fraction(1, 2 ** (k + ell + 2))
            for k in range(shell + 1)
            for ell in range(shell + 1)
            if max(k, ell) == shell
        )
        assert enumerated == type_shell_mass(shell)
        assert enumerated <= Fraction(1, 2**shell)

    for length in range(1, 80):
        for k in range(5):
            for ell in range(5):
                offsets = (0, carry_step(k), 2 * carry_step(ell))
                crossing_count(length, offsets)

    # Exact finite partial expectations stay uniformly on the sqrt scale.
    for exponent in range(2, 12):
        length = 4**exponent
        expectation = Fraction(0)
        for k in range(20):
            for ell in range(20):
                theta = Fraction(1, 2 ** (k + ell + 2))
                expectation += theta * crossing_count(
                    length, (0, carry_step(k), 2 * carry_step(ell))
                )
        assert expectation < 12 * 2**exponent


def certificate_edges() -> tuple[set[tuple[int, int]], int]:
    p00 = 0b111
    p10 = 0b1101
    q00 = 0b101
    q10 = 0b10
    multiplier = 0b11
    coefficients = (
        polynomial_multiply(multiplier, q00),
        polynomial_multiply(multiplier, q10),
    )
    edges = {
        (edge_type, shift)
        for edge_type, coefficient in enumerate(coefficients)
        for shift in range(coefficient.bit_length())
        if (coefficient >> shift) & 1
    }
    boundary = 0
    for edge_type, shift in edges:
        boundary ^= (p00 if edge_type == 0 else p10) << shift
    return edges, boundary


def check_insertion_with_full_conditioning() -> None:
    edges, boundary = certificate_edges()
    assert len(edges) == 6
    assert boundary == 0b11

    # A full-support dependent law: even-parity configurations have weight
    # two and odd-parity configurations weight one.  Conditional on every
    # other edge, an edge-open probability is either 1/3 or 2/3.
    edge_count = len(edges)
    weights = {}
    for state in product((0, 1), repeat=edge_count):
        weights[state] = 2 if sum(state) % 2 == 0 else 1
    normalizer = sum(weights.values())
    law = {state: Fraction(weight, normalizer) for state, weight in weights.items()}

    insertion_constant = Fraction(1, 3)
    for coordinate in range(edge_count):
        for other_values in product((0, 1), repeat=edge_count - 1):
            closed = list(other_values)
            closed.insert(coordinate, 0)
            opened = list(other_values)
            opened.insert(coordinate, 1)
            conditional = law[tuple(opened)] / (
                law[tuple(opened)] + law[tuple(closed)]
            )
            assert conditional in (Fraction(1, 3), Fraction(2, 3))
            assert conditional >= insertion_constant

    all_open_probability = law[(1,) * edge_count]
    assert all_open_probability >= insertion_constant**edge_count
    assert all(insertion_constant ** (edge_count * q) > 0 for q in range(1, 20))
    assert insertion_constant ** (edge_count * 20) < insertion_constant**edge_count


def main() -> None:
    check_morton_orbits_carries_and_covariance()
    check_degree_connectivity_and_one_end_shadow()
    check_row_space_no_binomial_and_aligned_rank()
    check_wired_currents_and_physical_escape()
    check_catalog_unit_and_full_saturation()
    check_crossing_square_root_bound()
    check_insertion_with_full_conditioning()
    print("R-571 independent Morton/end-charge audit: PASS")


if __name__ == "__main__":
    main()
