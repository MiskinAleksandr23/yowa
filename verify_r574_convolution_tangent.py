#!/usr/bin/env python3
"""Finite ledgers for R-574's convolution-tangent/peripheral audit."""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from math import comb


def poly_mul(first: int, second: int) -> int:
    answer = 0
    while second:
        if second & 1:
            answer ^= first
        first <<= 1
        second >>= 1
    return answer


def poly_divmod(dividend: int, divisor: int) -> tuple[int, int]:
    assert divisor
    quotient = 0
    remainder = dividend
    divisor_degree = divisor.bit_length() - 1
    while remainder and remainder.bit_length() - 1 >= divisor_degree:
        shift = remainder.bit_length() - 1 - divisor_degree
        quotient ^= 1 << shift
        remainder ^= divisor << shift
    return quotient, remainder


def primitive_phi(polynomial: int, rho: Fraction, generator: int = 0b111) -> Fraction:
    quotient, remainder = poly_divmod(polynomial, generator)
    if remainder:
        return Fraction(0)
    return rho ** quotient.bit_count()


def determinant_3(matrix: list[list[Fraction]]) -> Fraction:
    a, b, c = matrix[0]
    d, e, f = matrix[1]
    g, h, i = matrix[2]
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (
        d * h - e * g
    )


def check_primitive_peripheral_and_positivity_wall() -> None:
    rho = Fraction(3, 5)
    generator = 0b111  # 1+u+u^2

    for lag in range(1, 15):
        first = generator
        second = generator << lag
        pair_sum = first ^ second
        assert primitive_phi(first, rho) == rho
        assert primitive_phi(second, rho) == rho
        assert primitive_phi(pair_sum, rho) == rho**2

        for power in range(1, 9):
            cross = rho**power
            patched_state_minor = [
                [Fraction(1), Fraction(1), Fraction(1)],
                [Fraction(1), Fraction(1), cross],
                [Fraction(1), cross, Fraction(1)],
            ]
            determinant = determinant_3(patched_state_minor)
            assert determinant == -(1 - cross) ** 2
            assert determinant < 0

    # The peripheral character space is not multiplicatively closed.
    a = generator
    b = generator << 1
    assert primitive_phi(a, rho) == primitive_phi(b, rho) == rho
    assert primitive_phi(a ^ b, rho) == rho**2 < rho


def check_laurent_binomial_load() -> None:
    rho = Fraction(2, 3)
    generator = 0b111
    for multiple in range(1, 25):
        geometric = sum(1 << (3 * index) for index in range(multiple))
        quotient = poly_mul(0b11, geometric)
        binomial = 1 ^ (1 << (3 * multiple))
        assert quotient.bit_count() == 2 * multiple
        assert poly_mul(generator, quotient) == binomial
        assert primitive_phi(binomial, rho) == rho ** (2 * multiple)
        commutator_on_generator = abs(
            primitive_phi(generator, rho) - primitive_phi(binomial, rho)
        )
        assert commutator_on_generator == rho - rho ** (2 * multiple)

        for power in range(1, 5):
            top_normalized = primitive_phi(generator, rho) ** power / rho**power
            endpoint_normalized = primitive_phi(binomial, rho) ** power / rho**power
            assert top_normalized == 1
            assert endpoint_normalized == rho ** (power * (2 * multiple - 1))

    assert rho - rho ** (2 * 24) > Fraction(99, 100) * rho

    # A stagewise Frobenius generator has a remote two-row certificate,
    # but the process changes with the stage and its mixing range changes too.
    for exponent in range(1, 11):
        spacing = 2**exponent
        stage_generator = 1 ^ (1 << spacing) ^ (1 << (2 * spacing))
        stage_quotient = 1 ^ (1 << spacing)
        assert poly_mul(stage_generator, stage_quotient) == (
            1 ^ (1 << (3 * spacing))
        )
        assert stage_quotient.bit_count() == 2


def finite_tangent_density(bits: tuple[int, ...], bias: Fraction) -> Fraction:
    likelihood = Fraction(1)
    for bit in bits:
        likelihood *= 1 + bias * bit
    return (likelihood - 1) / bias


def derivative_l1_norm(size: int) -> Fraction:
    return sum(
        Fraction(comb(size, plus) * abs(2 * plus - size), 2**size)
        for plus in range(size + 1)
    )


def check_signed_tangent_and_variation_blowup() -> None:
    # Every finite marginal of (mu_b-Haar)/b has mass zero and negative
    # density somewhere, despite nonnegative Fourier coefficients.
    for size in range(1, 9):
        bias = Fraction(1, 2**12)
        states = list(product((-1, 1), repeat=size))
        densities = [finite_tangent_density(state, bias) for state in states]
        assert sum(densities) == 0
        assert min(densities) < 0 < max(densities)

        l1_norm = sum(abs(value) for value in densities) / 2**size
        limiting_norm = derivative_l1_norm(size)
        assert abs(l1_norm - limiting_norm) < Fraction(1, 20)

    # The cylinder derivative norms grow on the square-root scale, so no
    # finite signed infinite-volume tangent has these marginals.
    previous = Fraction(0)
    for size in (2, 4, 8, 16, 32, 64):
        norm = derivative_l1_norm(size)
        assert norm >= previous
        assert 2 * norm * norm >= size
        previous = norm

    # Convolution multiplies iid syndrome biases exactly.
    rho = Fraction(3, 5)
    for convolution_power in range(1, 9):
        new_bias = rho**convolution_power
        for support_size in range(1, 7):
            assert rho ** (convolution_power * support_size) == (
                new_bias**support_size
            )


def check_nonattained_level_and_ultrapower_shadow() -> None:
    rho_star = Fraction(3, 4)
    levels = [rho_star * (1 - Fraction(1, index + 2)) for index in range(1, 2000)]
    assert all(0 < value < rho_star for value in levels)
    assert all(first < second for first, second in zip(levels, levels[1:]))

    # A fixed finite-support vector is killed by normalized high powers.
    fixed = levels[:6]
    fixed_norm_square = sum((value / rho_star) ** (2 * 600) for value in fixed)
    assert fixed_norm_square < Fraction(1, 10**6)

    # Moving unit vectors retain the normalized eigenvalue while their
    # residual for the sharp level tends to zero.
    for power in range(10, 80):
        index = power**3
        level = rho_star * (1 - Fraction(1, index + 2))
        normalized_power = (level / rho_star) ** power
        residual = rho_star - level
        assert normalized_power > Fraction(9, 10)
        assert residual < Fraction(1, power**2)


def check_perron_frobenius_escape_and_r404_scale() -> None:
    rho = Fraction(3, 5)
    for convolution_power in range(1, 9):
        cross = rho ** (2 * convolution_power)
        for size in (3, 7, 19):
            perron_eigenvalue = 1 + (size - 1) * cross
            transverse_eigenvalue = 1 - cross

            # Direct row action on the all-one vector and one zero-sum vector.
            matrix = [
                [Fraction(1) if row == column else cross for column in range(size)]
                for row in range(size)
            ]
            ones_action = [sum(row) for row in matrix]
            assert ones_action == [perron_eigenvalue] * size
            vector = [Fraction(1), Fraction(-1)] + [Fraction(0)] * (size - 2)
            action = [
                sum(matrix[row][column] * vector[column] for column in range(size))
                for row in range(size)
            ]
            assert action == [transverse_eigenvalue * value for value in vector]

        # R-404's exact independent/Riesz 2s-sum scale disappears after
        # normalization at the one-row level rho^k.
        for half_arity in range(1, 5):
            normalized = rho ** (
                (2 * half_arity - 1) * convolution_power
            )
            assert 0 < normalized < 1

    # Uniform PF vectors on growing windows are not tight in l2 or l1:
    # every fixed coordinate block receives vanishing mass.
    fixed_block = 7
    for size in (20, 100, 1000):
        l1_mass = Fraction(fixed_block, size)
        l2_mass_square = Fraction(fixed_block, size)
        assert l1_mass <= Fraction(7, 20)
        assert l2_mass_square <= Fraction(7, 20)


def main() -> None:
    check_primitive_peripheral_and_positivity_wall()
    check_laurent_binomial_load()
    check_signed_tangent_and_variation_blowup()
    check_nonattained_level_and_ultrapower_shadow()
    check_perron_frobenius_escape_and_r404_scale()
    print("R-574 convolution-tangent/peripheral ledgers: PASS")


if __name__ == "__main__":
    main()
