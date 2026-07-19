#!/usr/bin/env python3
"""Exact certificate for R-728's residual-iteration no-go."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import isqrt
from pathlib import Path


SIGNS = (-1, 1)


def dot(left, right):
    return sum((x * y for x, y in zip(left, right)), Fraction())


def sqrt_fraction(value):
    assert value >= 0
    numerator = isqrt(value.numerator)
    denominator = isqrt(value.denominator)
    assert numerator * numerator == value.numerator
    assert denominator * denominator == value.denominator
    return Fraction(numerator, denominator)


def fixed_remote_response_cycle():
    rho = Fraction(-3, 5)
    sigma = Fraction(4, 5)
    g = (Fraction(1), Fraction(0))
    e = (Fraction(0), Fraction(1))
    h = tuple(rho * g[i] + sigma * e[i] for i in range(2))
    assert dot(g, e) == 0
    assert dot(h, h) == rho**2 + sigma**2 == 1

    coefficient_0 = dot(g, h)
    residual_0 = tuple(h[i] - coefficient_0 * g[i] for i in range(2))
    assert coefficient_0 == rho
    assert residual_0 == tuple(sigma * value for value in e)

    coefficient_1 = dot(e, h)
    residual_1 = tuple(h[i] - coefficient_1 * e[i] for i in range(2))
    assert coefficient_1 == sigma
    assert residual_1 == tuple(rho * value for value in g)

    # Full Gram--Schmidt against {g,e} leaves nothing.  The R510 square
    # retains the whole norm, not only the residual energy.
    projection = tuple(coefficient_0 * g[i] + coefficient_1 * e[i] for i in range(2))
    assert projection == h
    assert dot(h, h) == coefficient_0**2 + coefficient_1**2


def bessel_column_firewall():
    # An identity contraction maps arbitrarily many orthonormal remote
    # words to orthonormal anchor responses.  Bessel holds per column but
    # supplies no trace bound over changing columns.
    dimension = 25
    matrix = tuple(
        tuple(Fraction(int(i == j)) for j in range(dimension))
        for i in range(dimension)
    )
    for column in range(dimension):
        column_energy = sum(matrix[row][column] ** 2 for row in range(dimension))
        assert column_energy == 1
    total_output_energy = sum(
        sum(matrix[row][column] ** 2 for row in range(dimension))
        for column in range(dimension)
    )
    assert total_output_energy == dimension


def positive_sign_kernel_stress():
    states = tuple(product(SIGNS, repeat=4))
    state_weight = Fraction(1, len(states))
    rho = Fraction(1, 5)
    sigmas = (Fraction(1, 10), Fraction(1, 12), Fraction(1, 15))
    assert abs(rho) + sum(abs(value) for value in sigmas) < 1

    def g(state):
        return state[0]

    def e(index, state):
        return state[index + 1]

    law = {}
    for triple in product(states, repeat=3):
        density = Fraction(1) + rho * product_value(g(state) for state in triple)
        for index in range(3):
            density += (
                sigmas[index]
                * e(index, triple[index])
                * product_value(g(triple[j]) for j in range(3) if j != index)
            )
        assert density > 0
        law[triple] = state_weight**3 * density
    assert sum(law.values()) == 1

    # Every pair marginal is exactly the product measure.
    for deleted in range(3):
        marginal = defaultdict(Fraction)
        kept = tuple(index for index in range(3) if index != deleted)
        for triple, probability in law.items():
            marginal[tuple(triple[index] for index in kept)] += probability
        assert len(marginal) == len(states) ** 2
        assert set(marginal.values()) == {state_weight**2}

    top = sum(
        probability * product_value(g(state) for state in triple)
        for triple, probability in law.items()
    )
    assert top == rho

    responses = []
    for anchor in range(3):
        response = {}
        remote = tuple(index for index in range(3) if index != anchor)
        for anchor_state in states:
            numerator = sum(
                probability
                * product_value(g(triple[index]) for index in remote)
                for triple, probability in law.items()
                if triple[anchor] == anchor_state
            )
            response[anchor_state] = numerator / state_weight
            assert response[anchor_state] == (
                rho * g(anchor_state) + sigmas[anchor] * e(anchor, anchor_state)
            )
        responses.append(response)

        mixed = sum(
            state_weight * e(anchor, state) * response[state]
            for state in states
        )
        assert mixed == sigmas[anchor]

    matrix = tuple(
        tuple(
            sum(
                state_weight * responses[i][state] * responses[j][state]
                for state in states
            )
            for j in range(3)
        )
        for i in range(3)
    )
    for i, j in product(range(3), repeat=2):
        expected = rho**2 + (sigmas[i] ** 2 if i == j else 0)
        assert matrix[i][j] == expected

    # The role-dependent all-residual top and all remote-residual responses
    # vanish, despite nonzero sign residuals at each mixed (e_i;g,g) test.
    all_residual_top = sum(
        probability * product_value(e(i, triple[i]) for i in range(3))
        for triple, probability in law.items()
    )
    assert all_residual_top == 0
    for anchor in range(3):
        remote = tuple(index for index in range(3) if index != anchor)
        for anchor_state in states:
            conditional = sum(
                probability
                * product_value(e(index, triple[index]) for index in remote)
                for triple, probability in law.items()
                if triple[anchor] == anchor_state
            ) / state_weight
            assert conditional == 0


def product_value(values):
    out = 1
    for value in values:
        out *= value
    return out


def residual_transform(coefficients):
    assert dot(coefficients, coefficients) == 1
    rho = sum(value**3 for value in coefficients)
    response = tuple(value**2 for value in coefficients)
    sigma_squared = dot(response, response) - rho**2
    sigma = sqrt_fraction(sigma_squared)
    residual = tuple(response[i] - rho * coefficients[i] for i in range(len(coefficients)))
    transformed = tuple(value / sigma for value in residual)
    assert dot(transformed, transformed) == 1
    assert dot(transformed, coefficients) == 0
    return transformed, rho, sigma


def exact_two_character_cycle():
    first = (Fraction(3, 5), Fraction(4, 5))
    second, rho_0, sigma_0 = residual_transform(first)
    assert second == (Fraction(-4, 5), Fraction(3, 5))
    assert rho_0 == Fraction(91, 125)
    assert sigma_0 == Fraction(12, 125)

    third, rho_1, sigma_1 = residual_transform(second)
    assert third == first
    assert rho_1 == Fraction(-37, 125)
    assert sigma_1 == Fraction(84, 125)


def bent_sign(state, pairs):
    exponent = state & 1  # z is bit zero
    for index in range(pairs):
        u = (state >> (1 + 2 * index)) & 1
        v = (state >> (2 + 2 * index)) & 1
        exponent ^= u & v
    return -1 if exponent else 1


def character(mask, state):
    return -1 if (mask & state).bit_count() % 2 else 1


def bent_diffuse_character_stress():
    for pairs in range(1, 5):
        dimension = 1 + 2 * pairs
        group_size = 1 << dimension
        character_count = 4**pairs
        square_root = 2**pairs
        coefficients = {}
        for mask in range(group_size):
            coefficient = Fraction(
                sum(
                    bent_sign(state, pairs) * character(mask, state)
                    for state in range(group_size)
                ),
                group_size,
            )
            if coefficient:
                coefficients[mask] = coefficient

        assert 0 not in coefficients
        assert len(coefficients) == character_count
        assert all(mask & 1 for mask in coefficients)
        assert {abs(value) for value in coefficients.values()} == {Fraction(1, square_root)}
        assert sum(coefficients.values()) == 1  # Fourier inversion at zero
        assert sum(value**2 for value in coefficients.values()) == 1

        positives = sum(value > 0 for value in coefficients.values())
        negatives = sum(value < 0 for value in coefficients.values())
        assert positives == (character_count + square_root) // 2
        assert negatives == (character_count - square_root) // 2

        response_coefficients = {mask: value**2 for mask, value in coefficients.items()}
        rho = sum(value**3 for value in coefficients.values())
        response_norm_squared = sum(value**2 for value in response_coefficients.values())
        assert rho == Fraction(1, character_count)
        assert response_norm_squared == Fraction(1, character_count)

        residual = {
            mask: response_coefficients[mask] - rho * coefficients[mask]
            for mask in coefficients
        }
        residual_norm_squared = sum(value**2 for value in residual.values())
        assert residual_norm_squared == Fraction(character_count - 1, character_count**2)

        residual_l1 = sum(abs(value) for value in residual.values())
        # After normalization, projective ell1 mass squared is N-1.
        assert residual_l1**2 / residual_norm_squared == character_count - 1

        max_residual = max(abs(value) for value in residual.values())
        normalized_max_squared = max_residual**2 / residual_norm_squared
        expected_max_squared = (
            Fraction(1, 1) + Fraction(1, square_root)
        ) ** 2 / (character_count - 1)
        assert normalized_max_squared == expected_max_squared

        # Every coefficientwise response/residual operation preserves the
        # two initial permutation classes.  Any normalized two-class vector
        # obeys these purely cardinality-based diffuse bounds.
        smaller_class = negatives
        assert smaller_class >= 1
        max_possible_squared = Fraction(1, smaller_class)
        min_projective_squared = smaller_class
        assert normalized_max_squared <= max_possible_squared
        assert character_count - 1 >= min_projective_squared

        # Directly verify the group-graph autocorrelation for small cases.
        if pairs <= 3:
            autocorrelation = {}
            for x in range(group_size):
                autocorrelation[x] = Fraction(
                    sum(
                        bent_sign(y, pairs) * bent_sign(x ^ y, pairs)
                        for y in range(group_size)
                    ),
                    group_size,
                )
                fourier_reconstruction = sum(
                    value * character(mask, x)
                    for mask, value in response_coefficients.items()
                )
                assert autocorrelation[x] == fourier_reconstruction
            direct_top = Fraction(
                sum(
                    bent_sign(x, pairs) * autocorrelation[x]
                    for x in range(group_size)
                ),
                group_size,
            )
            assert direct_top == rho


def report_scope_markers():
    report = Path(__file__).with_name("residual_response_iteration_r728.md").read_text()
    required = (
        "fixed anchor witness",
        "rho^2+sigma_i^2",
        "two-cycle",
        "Bessel inequality",
        "Full-support sign-residual stress",
        "E_lambda[e_0(x_0)e_1(x_1)e_2(x_2)]=0",
        "T(c)_chi",
        "c^(0)=(3/5,4/5)",
        "centered bent sign",
        "sqrt(N-1)",
        "R-716 noncommutative square defect is zero",
        "R-720",
        "static proper-product group joining",
        "B0 remains open",
    )
    for marker in required:
        assert marker in report, marker

    forbidden = (
        "residual iteration proves response purity",
        "R-720 supplies the projective bound",
        "constructs a counterexample to multiple mixing",
        "B0 is false",
    )
    for marker in forbidden:
        assert marker not in report, marker


def main():
    fixed_remote_response_cycle()
    bessel_column_firewall()
    positive_sign_kernel_stress()
    exact_two_character_cycle()
    bent_diffuse_character_stress()
    report_scope_markers()
    print("R-728 residual-response iteration certificate: PASS")
    print("fixed-word residual cycle and R510 rho^2+sigma^2 ledger: exact")
    print("full-support sign-kernel all-role stress: exact")
    print("abelian two-cycle and bent diffuse projective stress: exact")


if __name__ == "__main__":
    main()
