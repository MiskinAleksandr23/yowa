#!/usr/bin/env python3
"""Exact finite ledgers for R-570's Boolean/reversible decoder audit."""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations
from math import comb, exp, sqrt


def majority_values(k: int) -> list[int]:
    """Exponent truth table: one iff the number of negative signs is a majority."""
    assert k % 2 == 1
    threshold = (k + 1) // 2
    return [int(x.bit_count() >= threshold) for x in range(1 << k)]


def mobius_anf(values: list[int], k: int) -> list[int]:
    out = values[:]
    for i in range(k):
        bit = 1 << i
        for mask in range(1 << k):
            if mask & bit:
                out[mask] ^= out[mask ^ bit]
    return out


def truth_vector(values: list[int]) -> int:
    return sum(v << x for x, v in enumerate(values))


def gauge_vector(values: list[int], k: int, a: int) -> int:
    return truth_vector([values[x ^ a] for x in range(1 << k)])


def affine_vector(k: int, linear: int, constant: int = 0) -> int:
    return truth_vector([constant ^ ((x & linear).bit_count() & 1)
                         for x in range(1 << k)])


def insert_basis(basis: dict[int, int], value: int) -> None:
    while value:
        pivot = value.bit_length() - 1
        if pivot in basis:
            value ^= basis[pivot]
        else:
            basis[pivot] = value
            return


def in_span(basis: dict[int, int], value: int) -> bool:
    while value:
        pivot = value.bit_length() - 1
        if pivot not in basis:
            return False
        value ^= basis[pivot]
    return True


def affine_parameters(vector: int, k: int) -> tuple[int, int] | None:
    constant = vector & 1
    linear = 0
    for i in range(k):
        value = (vector >> (1 << i)) & 1
        if value ^ constant:
            linear |= 1 << i
    if vector == affine_vector(k, linear, constant):
        return constant, linear
    return None


def walsh_numerator(values: list[int], k: int, subset: int) -> int:
    # Sign majority is (-1)^f and the subset sign character is (-1)^<S,x>.
    return sum((-1) ** (values[x] ^ ((x & subset).bit_count() & 1))
               for x in range(1 << k))


def check_walsh_and_anf() -> None:
    for k in (1, 3, 5, 7, 9):
        values = majority_values(k)
        all_ones = (1 << k) - 1
        assert all(values[x ^ all_ones] == (values[x] ^ 1)
                   for x in range(1 << k))

        anf = mobius_anf(values, k)
        threshold = (k + 1) // 2
        for subset, coefficient in enumerate(anf):
            d = subset.bit_count()
            expected = 0 if d < threshold else comb(d - 1, threshold - 1) % 2
            assert coefficient == expected, (k, subset, coefficient, expected)

        nonzero_walsh = 0
        for subset in range(1 << k):
            numerator = walsh_numerator(values, k, subset)
            if subset.bit_count() % 2:
                assert numerator != 0, (k, subset)
                m = (k - 1) // 2
                j = (subset.bit_count() - 1) // 2
                expected_hat = (
                    Fraction((-1) ** j * comb(m, j), comb(2 * m, 2 * j))
                    * Fraction(comb(2 * m, m), 1 << (2 * m))
                )
                assert Fraction(numerator, 1 << k) == expected_hat
                nonzero_walsh += 1
            else:
                assert numerator == 0, (k, subset, numerator)
        assert nonzero_walsh == 1 << (k - 1)


def check_gauge_spans() -> None:
    for k in (3, 5, 7, 9):
        values = majority_values(k)
        basis: dict[int, int] = {}
        for a in range(1 << k):
            insert_basis(basis, gauge_vector(values, k, a))
        for i in range(k):
            coordinate = affine_vector(k, 1 << i)
            assert not in_span(basis, coordinate)
            assert not in_span(basis, coordinate ^ affine_vector(k, 0, 1))


def check_three_bit_exhaustion() -> None:
    k = 3
    values = majority_values(k)
    anf_support = {i for i, c in enumerate(mobius_anf(values, k)) if c}
    assert anf_support == {0b011, 0b101, 0b110}

    translates = [gauge_vector(values, k, a) for a in range(1 << k)]
    outputs = {0}
    for generator in translates:
        outputs |= {v ^ generator for v in tuple(outputs)}
    assert len(outputs) == 16  # rank four

    affine_outputs = []
    for value in outputs:
        parameters = affine_parameters(value, k)
        if parameters is not None:
            affine_outputs.append(parameters)
            _, linear = parameters
            assert linear.bit_count() % 2 == 0
    assert len(affine_outputs) == 8

    f = truth_vector(values)
    derivatives = []
    for i in range(k):
        derivative = f ^ gauge_vector(values, k, 1 << i)
        expected = affine_vector(k, ((1 << k) - 1) ^ (1 << i))
        assert derivative == expected
        derivatives.append(derivative)
    for i, j in combinations(range(k), 2):
        second = derivatives[i] ^ gauge_vector(
            [((derivatives[i] >> x) & 1) for x in range(1 << k)], k, 1 << j
        )
        assert second == affine_vector(k, 0, 1)


# Boolean polynomials are sets of monomials; a monomial is a frozenset of
# literal integer orbit positions.  Symmetric difference is F2 addition.
Monomial = frozenset[int]
Polynomial = set[Monomial]


def poly_xor(a: Polynomial, b: Polynomial) -> Polynomial:
    return a.symmetric_difference(b)


def poly_mul(a: Polynomial, b: Polynomial) -> Polynomial:
    out: Polynomial = set()
    for left in a:
        for right in b:
            monomial = left | right
            if monomial in out:
                out.remove(monomial)
            else:
                out.add(monomial)
    return out


def substitute_anf(anf: list[int], rows: list[list[int]], gauge: int) -> Polynomial:
    row_polys: list[Polynomial] = []
    for j, row in enumerate(rows):
        polynomial: Polynomial = {frozenset({position}) for position in row}
        if gauge & (1 << j):
            polynomial.add(frozenset())
        row_polys.append(polynomial)

    out: Polynomial = set()
    for mask, coefficient in enumerate(anf):
        if not coefficient:
            continue
        term: Polynomial = {frozenset()}
        for j, row_polynomial in enumerate(row_polys):
            if mask & (1 << j):
                term = poly_mul(term, row_polynomial)
        out = poly_xor(out, term)
    return out


def shift_poly(polynomial: Polynomial, h: int) -> Polynomial:
    return {frozenset(position + h for position in monomial)
            for monomial in polynomial}


def encode_polys(polynomials: list[Polynomial]) -> tuple[list[int], dict[Monomial, int]]:
    universe = sorted(set().union(*polynomials), key=lambda m: (len(m), tuple(sorted(m))))
    labels = {monomial: i for i, monomial in enumerate(universe)}
    vectors = [sum(1 << labels[monomial] for monomial in polynomial)
               for polynomial in polynomials]
    return vectors, labels


def check_literal_one_axis() -> None:
    anf = mobius_anf(majority_values(3), 3)
    row_catalogues = {
        1: [[0], [4], [9]],
        2: [[0, 1], [4, 6], [9, 12]],
        3: [[0, 1, 2], [4, 6, 7], [9, 12, 15]],
    }
    for s, rows in row_catalogues.items():
        occurrences: list[Polynomial] = []
        for h in range(-2, 3):
            top_at_shift: Polynomial | None = None
            for gauge in range(8):
                polynomial = shift_poly(substitute_anf(anf, rows, gauge), h)
                occurrences.append(polynomial)
                top = {monomial for monomial in polynomial if len(monomial) == 2}
                if top_at_shift is None:
                    top_at_shift = top
                else:
                    assert top == top_at_shift

        positions = sorted(set().union(*(set(row) for row in rows)))
        target_positions = range(min(positions) - 2, max(positions) + 3)
        targets = [{frozenset({position})} for position in target_positions]
        targets += [{frozenset(), frozenset({position})} for position in target_positions]
        vectors, labels = encode_polys(occurrences + targets)
        occurrence_vectors = vectors[:len(occurrences)]
        target_vectors = vectors[len(occurrences):]
        basis: dict[int, int] = {}
        for vector in occurrence_vectors:
            insert_basis(basis, vector)
        assert all(not in_span(basis, target) for target in target_vectors), (s, labels)


def check_reversible_and_narrow_class() -> None:
    # (x,y)->(x,y+f(x)) is bijective and is its own inverse.
    for k in (2, 3):
        values = majority_values(3) if k == 3 else [0, 0, 0, 1]  # AND for k=2
        images = set()
        for x in range(1 << k):
            for y in (0, 1):
                image = (x, y ^ values[x])
                images.add(image)
                assert image[1] ^ values[image[0]] == y
        assert len(images) == 1 << (k + 1)

    and_values = [0, 0, 0, 1]
    and_vector = truth_vector(and_values)
    derivative_2 = and_vector ^ gauge_vector(and_values, 2, 0b10)
    assert derivative_2 == affine_vector(2, 0b01)

    # Exhaust every 3-input diagonal-preserving sign aggregator.  Encode
    # signs as bits and require Phi(0,0,0)=0, Phi(1,1,1)=1.
    for table in range(1 << 8):
        if (table & 1) or not ((table >> 7) & 1):
            continue
        for h in (0, 1):
            for inputs in range(8):
                output = (table >> inputs) & 1
                if output != h:
                    assert any(((inputs >> j) & 1) != h for j in range(3))


def gauge_error(k: int, q: int, p: Fraction) -> Fraction:
    """Exact BSC majority error after q fixed gauge flips, conditional on H=+1."""
    assert k % 2 == 1
    error = Fraction(0)
    for noise_mask in range(1 << k):
        errors = noise_mask.bit_count()
        probability = p ** errors * (1 - p) ** (k - errors)
        gauged_errors = (noise_mask ^ ((1 << q) - 1)).bit_count()
        if gauged_errors >= (k + 1) // 2:
            error += probability
    return error


def check_channel_ledgers() -> None:
    p = Fraction(1, 4)
    rho = Fraction(1, 2)
    for k in (3, 5, 7, 9):
        for q in range((k + 1) // 2):
            error = gauge_error(k, q, p)
            bound = exp(-float(rho * rho) * (k - 2 * q) ** 2 / (2 * k))
            assert float(error) <= bound + 1e-15

    # Exact squared L2 distances in Proposition 7.1 for one observation.
    odd_distance_squared = 2 * (1 - rho)
    even_distance_squared = Fraction(2)
    assert odd_distance_squared == 1
    assert even_distance_squared == 2
    assert sqrt(float(odd_distance_squared)) == 1.0


def main() -> None:
    check_walsh_and_anf()
    check_gauge_spans()
    check_three_bit_exhaustion()
    check_literal_one_axis()
    check_reversible_and_narrow_class()
    check_channel_ledgers()
    print("R-570 Boolean/reversible decoder ledgers: PASS")


if __name__ == "__main__":
    main()
