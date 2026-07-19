#!/usr/bin/env python3
"""Exact/finite checks for R-611.

The infinite dynamical assertions in the report are not simulated here.
This checker verifies the finite noisy-parity, graph-likelihood,
finite-Fourier/Markov-kernel, impulse-convolution, and Wiener-grade ledgers.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations, product
from math import factorial, isclose, pi, sqrt
from cmath import exp


def sign_states(count: int):
    return product((-1, 1), repeat=count)


def sign_product(values) -> int:
    out = 1
    for value in values:
        out *= value
    return out


def one_time_noisy_parity(r: int, theta: Fraction):
    law = {}
    denominator = 2**r
    for state in sign_states(r):
        law[state] = (1 + theta * sign_product(state)) / denominator
    assert all(mass >= 0 for mass in law.values())
    assert sum(law.values()) == 1
    return law


def marginal(law, coordinates: tuple[int, ...]):
    out = {}
    for state, mass in law.items():
        key = tuple(state[i] for i in coordinates)
        out[key] = out.get(key, Fraction()) + mass
    return out


def check_noisy_parity() -> None:
    r = 4
    s = r - 1
    theta = Fraction(3, 5)
    law = one_time_noisy_parity(r, theta)

    # Every proper role marginal is exactly uniform.
    for size in range(r):
        for coordinates in combinations(range(r), size):
            got = marginal(law, coordinates)
            expected = Fraction(1, 2**size)
            assert len(got) == 2**size
            assert all(mass == expected for mass in got.values())

    # Two independent time sites: check the complete conditional Walsh map.
    length = 2
    numerator = {}
    denominator = {}
    for flat_state in sign_states(r * length):
        roles = tuple(
            tuple(flat_state[role * length + t] for t in range(length))
            for role in range(r)
        )
        mass = Fraction(1)
        for t in range(length):
            time_state = tuple(roles[role][t] for role in range(r))
            mass *= law[time_state]
        remote = tuple(roles[role][t] for role in range(1, r) for t in range(length))
        denominator[remote] = denominator.get(remote, Fraction()) + mass
        for mask in range(1 << length):
            times = tuple(t for t in range(length) if mask >> t & 1)
            anchor_character = sign_product(roles[0][t] for t in times)
            key = (remote, mask)
            numerator[key] = numerator.get(key, Fraction()) + mass * anchor_character

    expected_remote_mass = Fraction(1, 2 ** (s * length))
    assert all(mass == expected_remote_mass for mass in denominator.values())
    for remote, remote_mass in denominator.items():
        remote_roles = tuple(
            tuple(remote[(role - 1) * length + t] for t in range(length))
            for role in range(1, r)
        )
        for mask in range(1 << length):
            times = tuple(t for t in range(length) if mask >> t & 1)
            conditional = numerator[(remote, mask)] / remote_mass
            remote_top = sign_product(
                remote_roles[role - 1][t]
                for role in range(1, r)
                for t in times
            )
            expected = theta ** len(times) * remote_top
            assert conditional == expected

    # One-site Kadison and Gram ledgers.
    assert 1 - theta**2 == Fraction(16, 25)
    assert theta**2 == Fraction(9, 25)

    # Finite-window L2 likelihood under the independent product law.
    for length in range(1, 7):
        second_moment = Fraction()
        for top_signs in sign_states(length):
            likelihood = Fraction(1)
            for z in top_signs:
                likelihood *= 1 + theta * z
            second_moment += Fraction(1, 2**length) * likelihood**2
        assert second_moment == (1 + theta**2) ** length


def check_graph_likelihood() -> None:
    # One graph point above each of N anchor atoms in an r-fold product.
    for r in range(2, 7):
        for n in (2, 3, 5, 11):
            product_atom_mass = Fraction(1, n**r)
            density = n ** (r - 1)
            l1 = n * product_atom_mass * density
            l2_squared = n * product_atom_mass * density**2
            hellinger = n * float(product_atom_mass) * sqrt(density)
            assert l1 == 1
            assert l2_squared == n ** (r - 1)
            assert isclose(hellinger**2, n ** (1 - r), rel_tol=1e-12, abs_tol=1e-12)


def cyclic_kernel(n: int, mask: frozenset[int]):
    root = exp(2j * pi / n)
    return [sum(root ** (j * t) for j in mask) / n for t in range(n)]


def is_markov_kernel(kernel, tolerance: float = 1e-9) -> bool:
    return all(abs(value.imag) <= tolerance and value.real >= -tolerance for value in kernel)


def generated_subgroup(n: int, generator: int) -> frozenset[int]:
    return frozenset((k * generator) % n for k in range(n))


def annihilator(n: int, subgroup: frozenset[int]) -> frozenset[int]:
    return frozenset(
        j for j in range(n) if all((j * h) % n == 0 for h in subgroup)
    )


def all_annihilator_masks(n: int):
    return frozenset(annihilator(n, generated_subgroup(n, g)) for g in range(n))


def classified_markov_masks(n: int):
    found = set()
    # Include 0 so that the spectral projection preserves constants.
    for tail_mask in range(1 << (n - 1)):
        mask = {0}
        for j in range(1, n):
            if tail_mask >> (j - 1) & 1:
                mask.add(j)
        frozen = frozenset(mask)
        if is_markov_kernel(cyclic_kernel(n, frozen)):
            found.add(frozen)
    return frozenset(found)


def check_cyclic_markov_projections() -> None:
    for n in (5, 7):
        found = classified_markov_masks(n)
        expected = frozenset((frozenset((0,)), frozenset(range(n))))
        assert found == expected

    # Composite groups have exactly the annihilator masks.
    n = 6
    assert classified_markov_masks(n) == all_annihilator_masks(n)

    # Moving low-pass masks: Hilbert projections, but not positive/Markov.
    cb_norms = []
    for n in (11, 23, 47):
        radius = max(1, n // 6)
        mask = frozenset({0} | set(range(1, radius + 1)) | set(range(n - radius, n)))
        kernel = cyclic_kernel(n, mask)
        assert abs(sum(kernel) - 1) < 1e-9
        assert min(value.real for value in kernel) < -1e-4
        cb_norm = sum(abs(value) for value in kernel)
        assert cb_norm > 1.05
        cb_norms.append(cb_norm)

        # Scalar phases attain the l1 convolution norm at the origin, so
        # matrix amplification cannot reduce it.
        test = [
            0j if abs(value) < 1e-15 else value.conjugate() / abs(value)
            for value in kernel
        ]
        attained = abs(sum(kernel[t] * test[t] for t in range(n)))
        assert isclose(attained, cb_norm, rel_tol=1e-11, abs_tol=1e-11)

    assert cb_norms[-1] > cb_norms[0]


def samples_from_fourier(coefficients: list[complex]):
    n = len(coefficients)
    root = exp(2j * pi / n)
    return [
        sum(coefficients[k] * root ** (k * t) for k in range(n))
        for t in range(n)
    ]


def fourier_from_samples(samples: list[complex]):
    n = len(samples)
    root = exp(2j * pi / n)
    return [
        sum(samples[t] * root ** (-k * t) for t in range(n)) / n
        for k in range(n)
    ]


def circular_convolution(left: list[complex], right: list[complex]):
    n = len(left)
    return [sum(left[(out - q) % n] * right[q] for q in range(n)) for out in range(n)]


def check_impulse_convolution() -> None:
    n = 13
    f_hat = [0j] * n
    f_hat[0] = 1 / 3
    f_hat[2] = 2 / 5 - 1j / 7
    f_hat[9] = -1 / 4

    impulses = []
    first = [0j] * n
    first[0] = 1 / 2
    first[1] = 1j / 3
    first[11] = -1 / 5
    impulses.append(first)
    second = [0j] * n
    second[3] = 2 / 7
    second[8] = 1 / 6 - 1j / 4
    impulses.append(second)

    f_samples = samples_from_fourier(f_hat)
    for impulse in impulses:
        a_samples = samples_from_fourier(impulse)
        output_samples = [a_samples[t] * f_samples[t] for t in range(n)]
        output_hat = fourier_from_samples(output_samples)
        expected = circular_convolution(impulse, f_hat)
        assert max(abs(x - y) for x, y in zip(output_hat, expected)) < 1e-10

        # Finite Plancherel instance of the L2 impulse ledger.
        sample_energy = sum(abs(value) ** 2 for value in a_samples) / n
        impulse_energy = sum(abs(value) ** 2 for value in impulse)
        assert isclose(sample_energy, impulse_energy, rel_tol=1e-11, abs_tol=1e-11)


def polynomial_add(left, right):
    size = max(len(left), len(right))
    out = [0] * size
    for i in range(size):
        out[i] = (left[i] if i < len(left) else 0) + (right[i] if i < len(right) else 0)
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def polynomial_scale(poly, scalar):
    return [scalar * value for value in poly]


def polynomial_shift(poly):
    return [0] + poly


def gaussian_monomial_moment(degree: int) -> int:
    if degree & 1:
        return 0
    out = 1
    for value in range(1, degree, 2):
        out *= value
    return out


def gaussian_polynomial_moment(poly) -> int:
    return sum(coefficient * gaussian_monomial_moment(degree) for degree, coefficient in enumerate(poly))


def hermite_polynomials(maximum: int):
    hermites = [[1], [0, 1]]
    for n in range(1, maximum):
        next_poly = polynomial_add(
            polynomial_shift(hermites[n]),
            polynomial_scale(hermites[n - 1], -n),
        )
        hermites.append(next_poly)
    return hermites[: maximum + 1]


def polynomial_multiply(left, right):
    out = [0] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            out[i + j] += a * b
    return out


def check_wiener_grade() -> None:
    hermites = hermite_polynomials(9)
    x_poly = [0, 1]
    for s in range(2, 10):
        # <first chaos, chaos s>=E[X H_s(X)]=0.
        assert gaussian_polynomial_moment(polynomial_multiply(x_poly, hermites[s])) == 0

    for m in range(7):
        for n in range(7):
            inner = gaussian_polynomial_moment(polynomial_multiply(hermites[m], hermites[n]))
            assert inner == (factorial(n) if m == n else 0)


def main() -> None:
    check_noisy_parity()
    check_graph_likelihood()
    check_cyclic_markov_projections()
    check_impulse_convolution()
    check_wiener_grade()
    print("R-611 spectral impulse/cb/UI ledgers: PASS")


if __name__ == "__main__":
    main()
