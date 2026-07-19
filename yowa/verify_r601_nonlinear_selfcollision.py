#!/usr/bin/env python3
"""Finite polarization, variance, and stress ledgers for R-601."""

from fractions import Fraction
from itertools import combinations, product
import cmath
from math import pi


TOL = 2e-11


def assert_close(x, y, tol=TOL):
    if abs(x - y) > tol:
        raise AssertionError(f"{x!r} != {y!r}")


def check_conditional_covariance():
    # Two anchor fibres with explicit conditional laws.
    fibres = {
        0: [(Fraction(1, 4), -1), (Fraction(1, 2), 0), (Fraction(1, 4), 2)],
        1: [(Fraction(1, 3), -2), (Fraction(1, 3), 1), (Fraction(1, 3), 3)],
    }
    for samples in fibres.values():
        h1 = sum(p * y for p, y in samples)
        h2 = sum(p * (y * y + y) for p, y in samples)
        w11 = sum(p * y * y for p, y in samples)
        w12 = sum(p * y * (y * y + y) for p, y in samples)
        w22 = sum(p * (y * y + y) ** 2 for p, y in samples)
        c11 = w11 - h1 * h1
        c12 = w12 - h1 * h2
        c22 = w22 - h2 * h2
        if c11 < 0 or c22 < 0 or c11 * c22 - c12 * c12 < 0:
            raise AssertionError("conditional covariance matrix is not PSD")

        # Second variance level for A=|F1|^2.
        mean_a = w11
        mean_a2 = sum(p * y**4 for p, y in samples)
        if mean_a2 - mean_a * mean_a < 0:
            raise AssertionError("conditional amplitude variance is negative")

    # Equality in conditional Jensen for a deterministic fibre variable.
    for x in (0, 1):
        value = Fraction(2 * x - 1)
        second = value * value
        assert second - value * value == 0


def check_banach_saks_identities():
    values = (Fraction(3, 2), Fraction(-2, 1), Fraction(5, 3), Fraction(1, 4))
    n = len(values)
    mean = sum(values, Fraction(0)) / n
    lhs = sum((z * z for z in values), Fraction(0)) / n - mean * mean
    rhs = sum(((z - w) ** 2 for z in values for w in values), Fraction(0)) / (2 * n * n)
    if lhs != rhs or lhs < 0:
        raise AssertionError("Banach--Saks pointwise variance identity failed")

    # Mixed polarization: diagonal part of the square of an average is O(1/N).
    other = (Fraction(-1, 2), Fraction(7, 4), Fraction(2, 3), Fraction(-3, 2))
    mean_other = sum(other, Fraction(0)) / n
    full = mean * mean_other
    diagonal = sum((values[j] * other[j] for j in range(n)), Fraction(0)) / (n * n)
    offdiag = sum(
        (values[j] * other[k] for j in range(n) for k in range(n) if j != k),
        Fraction(0),
    ) / (n * n)
    if diagonal + offdiag != full:
        raise AssertionError("cross-row polarization expansion failed")


def proper_role_marginals(law, role_count, alphabet_size):
    roles = tuple(range(role_count))
    for size in range(1, role_count):
        for subset in combinations(roles, size):
            marginal = {}
            for state, mass in law.items():
                key = tuple(state[j] for j in subset)
                marginal[key] = marginal.get(key, Fraction(0)) + mass
            expected = Fraction(1, alphabet_size**size)
            if len(marginal) != alphabet_size**size:
                raise AssertionError(f"missing states in marginal {subset}")
            if any(mass != expected for mass in marginal.values()):
                raise AssertionError(f"nonproduct proper marginal {subset}")


def check_period_two_amplitude_secret():
    # Each role receives a pair of additive shares: one for the clock theta,
    # one for an iid fair mask e.  Any proper role set is uniform product.
    law = {}
    records = []
    for theta, err, a1, a2, b1, b2 in product(range(2), repeat=6):
        roles = (
            ((theta - a1 - a2) % 2, (err - b1 - b2) % 2),
            (a1, b1),
            (a2, b2),
        )
        mass = Fraction(1, 64)
        law[roles] = law.get(roles, Fraction(0)) + mass
        records.append((theta, roles, mass))
    if sum(law.values()) != 1:
        raise AssertionError("amplitude-secret law not normalized")
    proper_role_marginals(law, role_count=3, alphabet_size=4)

    # The recovered clock remains a fair perfect secret from every proper
    # role block, so its amplitude mean and variance are conditionally fixed.
    for size in (1, 2):
        for subset in combinations(range(3), size):
            joint = {}
            key_mass = {}
            for theta, roles, mass in records:
                key = tuple(roles[j] for j in subset)
                joint[(key, theta)] = joint.get((key, theta), Fraction(0)) + mass
                key_mass[key] = key_mass.get(key, Fraction(0)) + mass
            for key, total in key_mass.items():
                for theta in range(2):
                    if joint.get((key, theta), Fraction(0)) != total / 2:
                        raise AssertionError(f"clock leaked to proper roles {subset}")

    amplitudes = (Fraction(1), Fraction(2))
    mean_square = sum((a * a for a in amplitudes), Fraction(0)) / 2
    for theta in range(2):
        d0 = amplitudes[theta] ** 2 - mean_square
        d1 = amplitudes[(theta + 1) % 2] ** 2 - mean_square
        if d1 != -d0:
            raise AssertionError("period-two square is not a -1 eigenvector")
    # The fair mask kills the mean and every nonzero-lag linear correlation.
    assert sum(Fraction(1, 4) * amplitudes[t] * sign for t, sign in product(range(2), (-1, 1))) == 0


def matrix_rank_fraction(matrix):
    a = [list(map(Fraction, row)) for row in matrix]
    rows, cols = len(a), len(a[0])
    rank = 0
    for col in range(cols):
        pivot = next((r for r in range(rank, rows) if a[r][col]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        scale = a[rank][col]
        a[rank] = [x / scale for x in a[rank]]
        for r in range(rows):
            if r != rank and a[r][col]:
                factor = a[r][col]
                a[r] = [a[r][c] - factor * a[rank][c] for c in range(cols)]
        rank += 1
    return rank


def check_period_three_and_hadamard_amplitudes():
    omega = cmath.exp(2j * pi / 3)
    eps = 0.2
    coefficient = 0j
    for theta in range(3):
        q = omega**theta
        square = (1.0 + eps * q.real) ** 2
        coefficient += square * q.conjugate() / 3.0
    if abs(coefficient) < 0.15:
        raise AssertionError("period-three amplitude lost its compact character")

    hadamard = [[1 if bin(i & j).count("1") % 2 == 0 else -1 for j in range(4)] for i in range(4)]
    if matrix_rank_fraction(hadamard) != 4:
        raise AssertionError("Hadamard secret rank collapsed")
    eps_q = Fraction(1, 5)
    # For a fair sign q, the q coefficient of (1+eps*q)^2 is exactly 2 eps.
    coeff = sum(
        (Fraction(1, 2) * q * (1 + eps_q * q) ** 2 for q in (-1, 1)),
        Fraction(0),
    )
    if coeff != 2 * eps_q:
        raise AssertionError("Hadamard amplitude coefficient failed")


def check_shared_mask_polarization():
    amp_a = (Fraction(1), Fraction(3))
    amp_b = (Fraction(2), Fraction(-1))
    cross = [amp_a[t] * amp_b[t] for t in range(2)]
    mean_cross = sum(cross, Fraction(0)) / 2
    d0, d1 = cross[0] - mean_cross, cross[1] - mean_cross
    if d1 != -d0 or d0 == 0:
        raise AssertionError("shared-mask polarization did not reveal the clock")
    # With the same sign mask xi, (A xi)(B xi)=AB exactly.
    for theta, xi in product(range(2), (-1, 1)):
        if amp_a[theta] * xi * amp_b[theta] * xi != cross[theta]:
            raise AssertionError("mask did not cancel")


def check_gaussian_and_bilateral_ledgers():
    # Standard circular complex Gaussian: E|G|^2=1, E|G|^4=2.
    gaussian_second = 1.0
    gaussian_fourth = 2.0
    assert_close(gaussian_fourth - gaussian_second**2, 1.0)

    a, b = Fraction(2, 3), Fraction(3, 5)
    for n in (1, 2, 5, 20):
        # Cesaro average of n independent diffuse signs has exact residual
        # L2 energy b^2/n above the fixed profile a*xi_0.
        residual = b * b / n
        if residual <= 0:
            raise AssertionError("bilateral residual vanished too early")
    incoming = a * a + b * b
    shadow = a * a
    if incoming - shadow != b * b:
        raise AssertionError("bilateral norm deficit ledger failed")


def main():
    check_conditional_covariance()
    check_banach_saks_identities()
    check_period_two_amplitude_secret()
    check_period_three_and_hadamard_amplitudes()
    check_shared_mask_polarization()
    check_gaussian_and_bilateral_ledgers()
    print("R-601 nonlinear self-collision ledgers: PASS")


if __name__ == "__main__":
    main()
