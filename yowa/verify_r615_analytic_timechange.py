#!/usr/bin/env python3
"""Finite ledgers for R-615 analytic time-change/Vitali audit.

The script checks the exact algebraic and probability formulas used in the
note.  It does not attempt to test qualitative mixing, Vitali's theorem, or
the spectral gap-core proof; those are analytic theorems.  Exact rational
arithmetic is used whenever a finite identity is available, with floating
point used only for strict complex-modulus stresses and limiting examples.
"""

from __future__ import annotations

import cmath
import math
from fractions import Fraction
from itertools import combinations, product
from random import Random


def prod(values):
    out = 1
    for value in values:
        out *= value
    return out


def check_signed_gap_reduction() -> None:
    rng = Random(615)
    for arity in range(2, 8):
        for _ in range(100):
            row = tuple(rng.sample(range(-500, 501), arity))
            order = tuple(sorted(range(arity), key=row.__getitem__))
            base = row[order[0]]
            translated = tuple(row[index] - base for index in order)
            gaps = tuple(
                translated[j] - translated[j - 1]
                for j in range(1, arity)
            )
            separation = min(abs(a - b) for a, b in combinations(row, 2))
            assert translated[0] == 0
            assert all(gap >= separation > 0 for gap in gaps)
            assert tuple(sum(gaps[:j]) for j in range(arity)) == translated
            assert tuple(base + time for time in translated) == tuple(
                row[index] for index in order
            )

    # A deliberately signed/interlaced example.
    row = (41, -17, 8, -101, 73)
    order = tuple(sorted(range(len(row)), key=row.__getitem__))
    assert order == (3, 1, 2, 0, 4)
    assert tuple(row[i] - row[order[0]] for i in order) == (0, 84, 109, 142, 174)
    print("signed-row sorting, translation, and positive-gap ledger: PASS")


def bernoulli_weights(q: int, z: Fraction) -> list[Fraction]:
    return [
        Fraction(math.comb(q, ell)) * z**ell * (1 - z) ** (q - ell)
        for ell in range(q + 1)
    ]


def check_bernoulli_endpoint() -> None:
    gaps = (3, 5, 2)
    total = sum(gaps)
    z = Fraction(2, 7)
    weights = [bernoulli_weights(q, z) for q in gaps]
    assert all(sum(row) == 1 for row in weights)

    baseline = Fraction(3, 11)
    defect = Fraction(2, 13)
    averaged = Fraction(0)
    for ells in product(*(range(q + 1) for q in gaps)):
        mass = prod(weights[j][ell] for j, ell in enumerate(ells))
        coefficient = baseline + (defect if all(ell == 0 for ell in ells) else 0)
        averaged += mass * coefficient
    assert averaged == baseline + defect * (1 - z) ** total

    # Separate gap parameters give the tensor endpoint column.
    zs = (Fraction(1, 5), Fraction(1, 4), Fraction(1, 3))
    tensor_mass = prod((1 - zs[j]) ** gaps[j] for j in range(len(gaps)))
    direct_mass = prod(bernoulli_weights(gaps[j], zs[j])[0] for j in range(len(gaps)))
    assert tensor_mass == direct_mass

    # Real smoothing, retained endpoint, and a complex/negative blow-up.
    q_values = (10, 30, 90)
    real_values = [(1 - 0.2) ** q for q in q_values]
    negative_values = [(1 + 0.05) ** q for q in q_values]
    assert real_values[0] > real_values[1] > real_values[2]
    assert negative_values[0] < negative_values[1] < negative_values[2]
    assert all((1 - 0.0) ** q == 1 for q in q_values)

    # Every fixed Taylor jet at a genuine smoothing point is silent even
    # though the deterministic endpoint value stays one.
    z0 = 0.23
    for derivative_order in range(5):
        jet = []
        for q in (30, 90, 270):
            falling = prod(q - j for j in range(derivative_order))
            jet.append(abs(falling * (1 - z0) ** (q - derivative_order)))
        assert jet[0] > jet[1] > jet[2]
        assert jet[2] < 1e-15
    print("Bernoulli tensor polynomial and sharp endpoint column: PASS")


def truncated_convolution(left, right, degree):
    out = [Fraction(0) for _ in range(degree + 1)]
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            if i + j <= degree:
                out[i + j] += a * b
    return out


def polynomial_power(coefficients, power, degree):
    out = [Fraction(1)] + [Fraction(0)] * degree
    for _ in range(power):
        out = truncated_convolution(out, coefficients, degree)
    return out


def check_poisson_and_geometric_convolutions() -> None:
    degree = 10

    # exp(z)^q=exp(qz): the shifted-Poisson extra-count coefficients.
    poisson_one = [Fraction(1, math.factorial(ell)) for ell in range(degree + 1)]
    for q in range(1, 8):
        convolution = polynomial_power(poisson_one, q, degree)
        expected = [Fraction(q**ell, math.factorial(ell)) for ell in range(degree + 1)]
        assert convolution == expected

    # (1-z)^(-q): the shifted-geometric negative-binomial coefficients.
    geometric_one = [Fraction(1) for _ in range(degree + 1)]
    for q in range(1, 8):
        convolution = polynomial_power(geometric_one, q, degree)
        expected = [
            Fraction(math.comb(q + ell - 1, ell))
            for ell in range(degree + 1)
        ]
        assert convolution == expected

    # Characteristic multipliers strictly contract away from u=1.
    for theta in (0.17, 0.83, 1.91, 3.0, 5.2):
        u = cmath.exp(1j * theta)
        poisson_phi = u * cmath.exp(0.4 * (u - 1))
        geometric_phi = 0.7 * u / (1 - 0.3 * u)
        assert abs(poisson_phi) < 1
        assert abs(geometric_phi) < 1

    qs = (10, 40, 120)
    poisson_real = [math.exp(-0.15 * q) for q in qs]
    poisson_negative = [math.exp(0.04 * q) for q in qs]
    geometric_real = [(1 - 0.15) ** q for q in qs]
    geometric_negative = [(1 + 0.04) ** q for q in qs]
    assert poisson_real[0] > poisson_real[1] > poisson_real[2]
    assert poisson_negative[0] < poisson_negative[1] < poisson_negative[2]
    assert geometric_real[0] > geometric_real[1] > geometric_real[2]
    assert geometric_negative[0] < geometric_negative[1] < geometric_negative[2]
    print("shifted-Poisson and negative-binomial gap ledgers: PASS")


def check_fixed_vs_moving_coefficients() -> None:
    # A bounded Poisson particle series has true fixed coefficients:
    # H(z)=sum a_N z^N/N!, so H^(N)(0)=a_N.
    coefficients = [Fraction((-1) ** n, n + 2) for n in range(12)]
    taylor = [coefficients[n] / math.factorial(n) for n in range(len(coefficients))]
    for n, coefficient in enumerate(taylor):
        assert coefficient * math.factorial(n) == coefficients[n]

    # A geometric resolvent is normal on compact subdiscs, but its selected
    # coefficient can escape to infinity in degree.
    radius = 0.72
    values = [radius**q for q in (8, 24, 72, 216)]
    assert all(values[j] > values[j + 1] for j in range(len(values) - 1))
    assert values[-1] < 1e-25
    moving_coefficients = [Fraction(1) for _ in values]
    assert moving_coefficients == [1] * len(values)

    # The same issue survives factorial normalization: z^Q/Q! tends locally
    # to zero while its Qth derivative at zero is one.
    for q in range(1, 15):
        monomial_coefficient = Fraction(1, math.factorial(q))
        assert monomial_coefficient * math.factorial(q) == 1
    print("true fixed Poisson coefficients versus moving resolvent degree: PASS")


def check_rescaling_and_three_lines_stress() -> None:
    w = 1.7
    qs = (20, 80, 320, 1280)
    bernoulli = [(1 - w / q) ** q for q in qs]
    target = math.exp(-w)
    errors = [abs(value - target) for value in bernoulli]
    assert all(errors[j] > errors[j + 1] for j in range(len(errors) - 1))
    assert errors[-1] < 3e-4
    assert all(abs(math.exp(-(w / q) * q) - target) < 1e-14 for q in qs)

    # H-infinity convergence inside the right half-plane does not control
    # the boundary point w=0.
    points = (0.03 + 0.2j, 0.2 - 1.1j, 1.0 + 0j)
    for point in points:
        magnitudes = [abs(cmath.exp(-q * point)) for q in qs]
        assert all(value <= 1 + 1e-14 for value in magnitudes)
        assert magnitudes[-1] < magnitudes[0]
    assert all(cmath.exp(-q * 0) == 1 for q in qs)
    print("1/Q rescaling and bounded half-plane boundary stress: PASS")


def row_times_matrix(row, matrix):
    return [sum(row[i] * matrix[i][j] for i in range(len(row))) for j in range(len(matrix[0]))]


def twisted_eigenvalues(a: float, z: float, u: complex) -> tuple[complex, complex]:
    # M=diag(u,1)P_z.
    m00 = u * (1 - z)
    m01 = u * z
    m10 = a
    m11 = 1 - a
    trace = m00 + m11
    determinant = m00 * m11 - m01 * m10
    root = cmath.sqrt(trace * trace - 4 * determinant)
    return ((trace + root) / 2, (trace - root) / 2)


def markov_fourier_correlation(q: int, a: float, z: float, u: complex) -> complex:
    """pi_z [diag(u,1)P_z]^q 1."""
    stationary = (a / (a + z), z / (a + z))
    matrix = ((u * (1 - z), u * z), (a, 1 - a))
    vector = (1 + 0j, 1 + 0j)
    for _ in range(q):
        vector = (
            matrix[0][0] * vector[0] + matrix[0][1] * vector[1],
            matrix[1][0] * vector[0] + matrix[1][1] * vector[1],
        )
    return stationary[0] * vector[0] + stationary[1] * vector[1]


def check_markov_clock() -> None:
    for a in (Fraction(1, 3), Fraction(2, 5), Fraction(3, 4)):
        for z in (Fraction(1, 9), Fraction(2, 7), Fraction(4, 9)):
            matrix = [[1 - z, z], [a, 1 - a]]
            stationary = [a / (a + z), z / (a + z)]
            assert row_times_matrix(stationary, matrix) == stationary
            assert all(sum(row) == 1 for row in matrix)

            for q in range(1, 8):
                # Enumerate the probability that q current states are all 0.
                probability = Fraction(0)
                for states in product((0, 1), repeat=q):
                    mass = stationary[states[0]]
                    for j in range(q - 1):
                        mass *= matrix[states[j]][states[j + 1]]
                    if all(state == 0 for state in states):
                        probability += mass
                expected = stationary[0] * (1 - z) ** (q - 1)
                assert probability == expected

    a_float = 0.4
    for z_float in (0.03, 0.17, 0.51, 0.88):
        for theta in (0.2, 0.9, 1.7, 2.8, 4.9):
            u = cmath.exp(1j * theta)
            radius = max(abs(value) for value in twisted_eigenvalues(a_float, z_float, u))
            assert radius < 1 - 1e-9, (z_float, theta, radius)
        at_one = twisted_eigenvalues(a_float, z_float, 1 + 0j)
        assert min(abs(value - 1) for value in at_one) < 1e-12

    # Exact path stress: real smoothing decays, a negative complex direction
    # grows, and the deterministic z=0 value is one.
    def path_weight(a, z, q):
        return a / (a + z) * (1 - z) ** (q - 1)

    qs = (10, 40, 120)
    real = [path_weight(0.4, 0.08, q) for q in qs]
    negative = [path_weight(0.4, -0.03, q) for q in qs]
    assert real[0] > real[1] > real[2]
    assert negative[0] < negative[1] < negative[2]
    assert all(path_weight(0.4, 0, q) == 1 for q in qs)

    # Literal Fourier stress and its reciprocal-length boundary layer.
    u = -1 + 0j
    assert all(abs(markov_fourier_correlation(q, 0.4, 0, u) - u**q) < 1e-13 for q in qs)
    fixed_noise = [abs(markov_fourier_correlation(q, 0.4, 0.03, u)) for q in (20, 80, 320)]
    continued = [abs(markov_fourier_correlation(q, 0.4, -0.01, u)) for q in (20, 80, 160)]
    assert fixed_noise[0] > fixed_noise[1] > fixed_noise[2]
    assert fixed_noise[-1] < 1e-5
    assert continued[0] < continued[1] < continued[2]

    c = 1.3
    predicted = math.exp(-2 * c / (2 - 0.4))
    boundary = [
        markov_fourier_correlation(q, 0.4, c / q, u) / u**q
        for q in (50, 200, 800, 3200)
    ]
    errors = [abs(value - predicted) for value in boundary]
    assert all(errors[j] > errors[j + 1] for j in range(len(errors) - 1))
    assert errors[-1] < 3e-4
    print("finite-state Markov stationary, twisted, path, and Fourier ledgers: PASS")


def parity_moment(law, subset):
    return sum(
        mass * prod(state[index] for index in subset)
        for state, mass in law.items()
    )


def check_pure_top_laws() -> None:
    for arity in range(3, 8):
        delta = Fraction(2, 5) if arity % 2 else Fraction(-3, 7)
        law = {
            state: Fraction(1, 2**arity) * (1 + delta * prod(state))
            for state in product((-1, 1), repeat=arity)
        }
        assert sum(law.values()) == 1
        assert all(mass >= 0 for mass in law.values())
        for size in range(1, arity):
            for subset in combinations(range(arity), size):
                assert parity_moment(law, subset) == 0
        assert parity_moment(law, tuple(range(arity))) == delta
    print("pure-top Boolean positivity and proper-face independence: PASS")


def check_rotation_character_factorization() -> None:
    alpha = math.sqrt(2) - 1
    gaps = (17, 29, 43, 61)
    s = len(gaps)
    us = [cmath.exp(2j * math.pi * alpha * (s - j)) for j in range(s)]
    assert all(abs(u - 1) > 1e-6 for u in us)

    # The exponent identity sum_i K_i=sum_j(s-j)k_j.
    increments = (3, -2, 7, 1)
    cumulative = [sum(increments[: i + 1]) for i in range(s)]
    lhs_exponent = sum(cumulative)
    rhs_exponent = sum((s - j) * increments[j] for j in range(s))
    assert lhs_exponent == rhs_exponent

    bernoulli = prod(((1 - 0.23) * u + 0.23) ** q for u, q in zip(us, gaps))
    poisson = prod((u * cmath.exp(0.31 * (u - 1))) ** q for u, q in zip(us, gaps))
    geometric = prod(((1 - 0.28) * u / (1 - 0.28 * u)) ** q for u, q in zip(us, gaps))
    deterministic = prod(u**q for u, q in zip(us, gaps))
    assert abs(bernoulli) < 1e-3
    assert abs(poisson) < 1e-3
    assert abs(geometric) < 1e-3
    assert abs(abs(deterministic) - 1) < 1e-12

    # Direct binomial expansion of one factor agrees with its multiplier.
    q = 9
    z = 0.23
    u = us[0]
    direct = sum(
        math.comb(q, ell) * z**ell * (1 - z) ** (q - ell) * u ** (q - ell)
        for ell in range(q + 1)
    )
    assert abs(direct - ((1 - z) * u + z) ** q) < 1e-12
    print("rotation character and iid-clock multiplier factorization: PASS")


def main() -> None:
    check_signed_gap_reduction()
    check_bernoulli_endpoint()
    check_poisson_and_geometric_convolutions()
    check_fixed_vs_moving_coefficients()
    check_rescaling_and_three_lines_stress()
    check_markov_clock()
    check_pure_top_laws()
    check_rotation_character_factorization()
    print("R-615 analytic time-change checker: PASS")


if __name__ == "__main__":
    main()
