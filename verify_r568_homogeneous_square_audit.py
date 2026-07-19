#!/usr/bin/env python3
"""Exact ledgers for the independent audit of R-566."""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from itertools import permutations, product


def sign_product(values) -> int:
    answer = 1
    for value in values:
        answer *= value
    return answer


def check_product_graph_origin() -> None:
    """The graph joining for T x T is the regrouped product graph joining."""

    modulus = 5
    times = (-4, 0, 7)
    base = defaultdict(Fraction)
    for x in range(modulus):
        row = tuple((x + time) % modulus for time in times)
        base[row] += Fraction(1, modulus)

    product_graph = defaultdict(Fraction)
    for x in range(modulus):
        for y in range(modulus):
            row = tuple(
                ((x + time) % modulus, (y + time) % modulus) for time in times
            )
            product_graph[row] += Fraction(1, modulus**2)

    regrouped = defaultdict(Fraction)
    for first, p_first in base.items():
        for second, p_second in base.items():
            row = tuple(zip(first, second))
            regrouped[row] += p_first * p_second
    assert product_graph == regrouped


def latin_joining() -> dict[tuple[int, int, int], Fraction]:
    law: dict[tuple[int, int, int], Fraction] = {}
    for x in range(3):
        for y in range(3):
            law[(x, y, (x + y) % 3)] = Fraction(1, 9)
    return law


def check_analytic_symmetrization_and_polarization() -> None:
    law = latin_joining()
    for keep in ((0,), (1,), (2,), (0, 1), (0, 2), (1, 2)):
        marginal = defaultdict(Fraction)
        for row, probability in law.items():
            marginal[tuple(row[i] for i in keep)] += probability
        assert set(marginal.values()) == {Fraction(1, 3 ** len(keep))}

    functions = ((-2, -1, 3), (-2, -1, 3), (-2, 0, 2))
    assert all(sum(function) == 0 for function in functions)

    typed_correlations = []
    for permutation in permutations(range(3)):
        value = sum(
            probability
            * sign_product(
                functions[i][row[permutation[i]]] for i in range(3)
            )
            for row, probability in law.items()
        )
        typed_correlations.append(value)
    assert typed_correlations[0] == -2

    eta = []
    for first, p_first in law.items():
        for second, p_second in law.items():
            eta.append(
                (
                    tuple((first[i], second[i]) for i in range(3)),
                    p_first * p_second,
                )
            )

    def role_function(index: int, point: tuple[int, int]) -> int:
        return functions[index][point[0]] * functions[index][point[1]]

    typed_bar_value = sum(value * value for value in typed_correlations) / 6
    assert typed_bar_value == Fraction(428, 27) > 0

    def homogeneous(point: tuple[int, int]) -> int:
        return sum(role_function(index, point) for index in range(3))

    homogeneous_mean = sum(
        Fraction(1, 9) * homogeneous((x, y))
        for x in range(3)
        for y in range(3)
    )
    assert homogeneous_mean == 0

    diagonal_eta = sum(
        probability * sign_product(homogeneous(point) for point in row)
        for row, probability in eta
    )
    diagonal_bar = sum(
        sum(
            probability
            * sign_product(homogeneous(row[permutation[i]]) for i in range(3))
            for row, probability in eta
        )
        for permutation in permutations(range(3))
    ) / 6
    assert diagonal_eta == diagonal_bar == 432


def check_signed_bernoulli_rounding() -> None:
    values = (
        Fraction(-1),
        Fraction(-1, 2),
        Fraction(0),
        Fraction(1, 2),
        Fraction(1),
    )
    assert sum(values) == 0
    times = (-3, 0, 4)

    rounded = Fraction(0)
    target = Fraction(0)
    for state in range(5):
        local_means = tuple(values[(state + time) % 5] for time in times)
        target += Fraction(1, 5) * sign_product(local_means)
        conditional = Fraction(0)
        for signs in product((-1, 1), repeat=len(times)):
            probability = Fraction(1)
            for sign, mean in zip(signs, local_means):
                probability *= (1 + sign * mean) / 2
            conditional += probability * sign_product(signs)
        assert conditional == sign_product(local_means)
        rounded += Fraction(1, 5) * conditional
    assert rounded == target


def pure_top_law(r: int, rho: Fraction):
    return {
        signs: Fraction(1, 2**r) * (1 + rho * sign_product(signs))
        for signs in product((-1, 1), repeat=r)
    }


def walsh_moment(law, mask: int) -> Fraction:
    return sum(
        probability
        * sign_product(signs[i] for i in range(len(signs)) if (mask >> i) & 1)
        for signs, probability in law.items()
    )


def coordinatewise_convolution(first, second):
    answer = defaultdict(Fraction)
    for x, p_x in first.items():
        for y, p_y in second.items():
            answer[tuple(a * b for a, b in zip(x, y))] += p_x * p_y
    return dict(answer)


def check_fourier_square() -> None:
    law = pure_top_law(4, Fraction(-2, 5))
    squared = coordinatewise_convolution(law, law)
    for mask in range(1 << 4):
        assert walsh_moment(squared, mask) == walsh_moment(law, mask) ** 2
        assert walsh_moment(squared, mask) >= 0


def degree(polynomial: int) -> int:
    return polynomial.bit_length() - 1


def polynomial_multiply(first: int, second: int) -> int:
    answer = 0
    shift = 0
    while second:
        if second & 1:
            answer ^= first << shift
        second >>= 1
        shift += 1
    return answer


def polynomial_divmod(dividend: int, divisor: int) -> tuple[int, int]:
    quotient = 0
    remainder = dividend
    divisor_degree = degree(divisor)
    while remainder and degree(remainder) >= divisor_degree:
        shift = degree(remainder) - divisor_degree
        quotient ^= 1 << shift
        remainder ^= divisor << shift
    return quotient, remainder


def recurrence_block_law(
    polynomial: int, rho: Fraction, length: int
) -> dict[tuple[int, ...], Fraction]:
    memory = degree(polynomial)
    assert memory > 0 and polynomial & 1 and polynomial >> memory == 1
    answer = defaultdict(Fraction)
    for initial in product((0, 1), repeat=memory):
        for syndromes in product((0, 1), repeat=length - memory):
            bits = list(initial)
            probability = Fraction(1, 2**memory)
            for syndrome in syndromes:
                probability *= (1 + rho * ((-1) ** syndrome)) / 2
                feedback = syndrome
                for index in range(memory):
                    if (polynomial >> index) & 1:
                        feedback ^= bits[-memory + index]
                bits.append(feedback)
            answer[tuple((-1) ** bit for bit in bits)] += probability
    return dict(answer)


def check_primitive_recurrence_and_formula() -> None:
    polynomial = 0b111  # 1+u+u^2
    rho = Fraction(1, 4)
    memory = degree(polynomial)

    transition = [defaultdict(Fraction) for _ in range(1 << memory)]
    for state in range(1 << memory):
        for syndrome in (0, 1):
            probability = (1 + rho * ((-1) ** syndrome)) / 2
            feedback = syndrome
            for index in range(memory):
                if (polynomial >> index) & 1:
                    feedback ^= (state >> index) & 1
            next_state = (state >> 1) | (feedback << (memory - 1))
            transition[state][next_state] += probability

    # Uniform stationarity and strict positivity of the memory-step kernel.
    for target in range(1 << memory):
        assert sum(row[target] for row in transition) == 1
    two_step = [[Fraction(0) for _ in range(4)] for _ in range(4)]
    for start in range(4):
        for middle, p_first in transition[start].items():
            for end, p_second in transition[middle].items():
                two_step[start][end] += p_first * p_second
    assert all(value > 0 for row in two_step for value in row)

    law = recurrence_block_law(polynomial, rho, 8)
    for mask in range(1 << 8):
        quotient, remainder = polynomial_divmod(mask, polynomial)
        expected = rho ** quotient.bit_count() if remainder == 0 else Fraction(0)
        assert walsh_moment(law, mask) == expected
        assert expected >= 0

    # It is literally a coordinatewise square of the same recurrence with
    # syndrome bias sqrt(rho)=1/2.
    root_law = recurrence_block_law(polynomial, Fraction(1, 2), 6)
    assert coordinatewise_convolution(root_law, root_law) == recurrence_block_law(
        polynomial, rho, 6
    )

    # P(1+u)(1+u^3+...+u^(3(k-1)))=1+u^(3k), and the
    # endpoint coefficient is rho^(2k).
    for k in range(1, 7):
        series = sum(1 << (3 * index) for index in range(k))
        quotient = polynomial_multiply(0b11, series)
        endpoint = polynomial_multiply(polynomial, quotient)
        assert endpoint == 1 | (1 << (3 * k))
        assert quotient.bit_count() == 2 * k


def check_nonnegative_fourier_is_not_fkg() -> None:
    rho = Fraction(1, 4)
    law = recurrence_block_law(0b111, rho, 3)
    event_a = lambda signs: signs[2] == 1
    event_b = lambda signs: signs[0] == 1 or signs[1] == 1
    p_a = sum(probability for signs, probability in law.items() if event_a(signs))
    p_b = sum(probability for signs, probability in law.items() if event_b(signs))
    p_both = sum(
        probability
        for signs, probability in law.items()
        if event_a(signs) and event_b(signs)
    )
    assert p_a == Fraction(1, 2)
    assert p_b == Fraction(3, 4)
    assert p_both == Fraction(3, 8) - rho / 8
    assert p_both < p_a * p_b

    # No support-inclusion monotonicity in either direction.
    assert walsh_moment(law, 0b011) == 0
    assert walsh_moment(law, 0b111) == rho
    six_site = recurrence_block_law(0b111, rho, 6)
    assert walsh_moment(six_site, 0b111111) == rho**2 < rho


def check_no_gks_character_inequality() -> None:
    # A balanced three-block factor of iid with nonzero pair and triple
    # moments.  Its coordinatewise square is stationary, 2-dependent, has
    # nonnegative Fourier coefficients, and violates character GKS.
    plus_inputs = {
        (-1, -1, -1),
        (-1, -1, 1),
        (-1, 1, 1),
        (1, 1, 1),
    }

    def local(block):
        return 1 if tuple(block) in plus_inputs else -1

    base_moments = {}
    for mask in (0b001, 0b011, 0b111):
        total = 0
        for inputs in product((-1, 1), repeat=5):
            outputs = tuple(local(inputs[index : index + 3]) for index in range(3))
            total += sign_product(
                outputs[index] for index in range(3) if (mask >> index) & 1
            )
        base_moments[mask] = Fraction(total, 32)
    assert base_moments == {
        0b001: Fraction(0),
        0b011: Fraction(1, 4),
        0b111: Fraction(1, 4),
    }

    phi = {mask: value**2 for mask, value in base_moments.items()}
    first = 0b011
    second = 0b111
    symmetric_difference = first ^ second
    assert symmetric_difference == 0b100
    assert phi[first] * phi[second] > 0
    assert base_moments[0b001] ** 2 == 0


def main() -> None:
    check_product_graph_origin()
    check_analytic_symmetrization_and_polarization()
    check_signed_bernoulli_rounding()
    check_fourier_square()
    check_primitive_recurrence_and_formula()
    check_nonnegative_fourier_is_not_fkg()
    check_no_gks_character_inequality()
    print("R-568 independent homogeneous-square audit: PASS")


if __name__ == "__main__":
    main()
