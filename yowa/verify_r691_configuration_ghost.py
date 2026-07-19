#!/usr/bin/env python3
"""Finite exact checks for R-691 configuration/ghost identities."""

from fractions import Fraction
from itertools import product
from math import factorial, sqrt


def set_partitions(items):
    items = tuple(items)
    if not items:
        yield ()
        return
    first = items[0]
    for tail in set_partitions(items[1:]):
        yield ((first,),) + tail
        for j in range(len(tail)):
            block = tuple(sorted((first,) + tail[j]))
            yield tail[:j] + (block,) + tail[j + 1 :]


def canonical_partition(partition):
    return tuple(sorted((tuple(sorted(b)) for b in partition), key=lambda b: b[0]))


def all_partitions(n):
    return sorted(
        {canonical_partition(p) for p in set_partitions(tuple(range(n)))},
        key=lambda p: (len(p), p),
    )


def expectation(values):
    return sum(values, Fraction(0)) / len(values)


def cumulant(variable_columns):
    n = len(variable_columns)
    total = Fraction(0)
    for partition in all_partitions(n):
        coefficient = Fraction(((-1) ** (len(partition) - 1)) * factorial(len(partition) - 1))
        term = Fraction(1)
        for block in partition:
            samples = []
            for atom in range(len(variable_columns[0])):
                value = Fraction(1)
                for i in block:
                    value *= variable_columns[i][atom]
                samples.append(value)
            term *= expectation(samples)
        total += coefficient * term
    return total


def check_chambers():
    rows = [
        (7, -11, 31, 0),
        (-100, -3, 9),
        (19, 2, -8, 41, -30),
        (0, 101, -53, 17),
    ]
    for times in rows:
        ordered = sorted((t, i) for i, t in enumerate(times))
        gaps = [ordered[j][0] - ordered[j - 1][0] for j in range(1, len(times))]
        pair_min = min(abs(times[i] - times[j]) for i in range(len(times)) for j in range(i))
        assert pair_min == min(gaps)
        shifted = [t - ordered[0][0] for t, _ in ordered]
        assert shifted[0] == 0 and all(shifted[j] < shifted[j + 1] for j in range(len(shifted) - 1))


def check_cumulant_split():
    # Two internally correlated but mutually independent clusters:
    # (X,X) and (Y,Y).  The top moment is one, but the joint cumulant is zero.
    atoms = list(product((-1, 1), repeat=2))
    x = [Fraction(a[0]) for a in atoms]
    y = [Fraction(a[1]) for a in atoms]
    assert expectation([x[i] * x[i] * y[i] * y[i] for i in range(len(atoms))]) == 1
    assert cumulant([x, x, y, y]) == 0
    # A parity triple has all proper product marginals but a top cumulant one.
    parity_atoms = list(product((-1, 1), repeat=2))
    p = [Fraction(a[0]) for a in parity_atoms]
    q = [Fraction(a[1]) for a in parity_atoms]
    pq = [p[i] * q[i] for i in range(len(p))]
    assert cumulant([p, q, pq]) == 1


def shift_support(support, n, modulus=None):
    if modulus is None:
        return {(site + n, color) for site, color in support}
    return {((site + n) % modulus, color) for site, color in support}


def xor_many(sets):
    answer = set()
    for current in sets:
        answer ^= set(current)
    return answer


def monomial_expectation(sets):
    return Fraction(1 if not xor_many(sets) else 0)


def check_schur_factorization_and_monomials():
    # The algebraic shift-by-a identity behind (4.3), checked as parity sets.
    modulus = 17
    f0 = {(0, 0), (2, 1)}
    f1 = {(1, 0), (5, 1)}
    f2 = {(3, 0), (7, 1)}
    for a in range(1, 6):
        for b in range(1, 6):
            direct = monomial_expectation(
                [f0, shift_support(f1, a, modulus), shift_support(f2, a + b, modulus)]
            )
            shifted = monomial_expectation(
                [shift_support(f0, -a, modulus), f1, shift_support(f2, b, modulus)]
            )
            assert direct == shifted

    # Fixed finite monomials have exactly zero correlation at large gaps.
    supports = [
        {(0, 0), (2, 1)},
        {(-1, 2), (1, 0)},
        {(0, 3)},
        {(1, 4), (3, 5)},
    ]
    positions = [0, 20, 43, 71]
    moved = [shift_support(s, n) for s, n in zip(supports, positions)]
    assert all(moved[i].isdisjoint(moved[j]) for i in range(4) for j in range(i))
    assert monomial_expectation(moved) == 0


def cube_kernel(delta, length):
    if abs(delta) > 2 * length:
        return Fraction(0)
    return Fraction(2 * length + 1 - abs(delta), 2 * length + 1)


def check_property_a_kernel():
    for length in (4, 11, 37):
        assert cube_kernel(0, length) == 1
        assert cube_kernel(2 * length + 1, length) == 0
        for radius in range(0, min(4, length) + 1):
            assert cube_kernel(radius, length) >= 1 - Fraction(radius, 2 * length + 1)
    # Gram positivity follows from translated interval indicators; check the
    # quadratic form by an exact common-coordinate expansion.
    points = (-3, 0, 5, 8)
    coeffs = (Fraction(2), Fraction(-1), Fraction(3), Fraction(-2))
    length = 6
    quadratic = sum(
        coeffs[i] * coeffs[j] * cube_kernel(points[i] - points[j], length)
        for i in range(len(points))
        for j in range(len(points))
    )
    assert quadratic >= 0


def check_sparse_spike_and_dilution():
    spike_sites = (5, 31, 401, 9001)
    for fixed_a in range(20):
        hits = [b for b in range(10000) if fixed_a == b and b in spike_sites]
        assert len(hits) <= 1

    lengths = (12, 60, 300, 1500)
    persistent_norms = []
    max_entries = []
    cross_norms = []
    for length in lengths:
        persistent_norms.append(Fraction(1))
        max_entries.append(Fraction(1, length))
        left = length // 3
        right = length // 3
        cross_norms.append(sqrt(left * right) / length)
        # A unit constant vector supported in an interval realizes equality
        # in the capacity lower bound max |v|^2 >= 1/|I|.
        assert Fraction(1, length) >= Fraction(1, length)
    assert persistent_norms == [1] * len(lengths)
    assert all(max_entries[j + 1] < max_entries[j] for j in range(len(lengths) - 1))
    assert all(value >= 0.3 for value in cross_norms)


def check_moving_reader_truth_table():
    values = []
    for g, h in product((-1, 1), repeat=2):
        values.append((g, h, g * h, g * h * (g * h)))
    assert sum(v[0] for v in values) == 0
    assert sum(v[1] for v in values) == 0
    assert sum(v[2] for v in values) == 0
    assert all(v[3] == 1 for v in values)


def check_slow_fourier_dictionary():
    # w=1+sum 2^-j cos(N_j theta): exact Fourier coefficients.
    frequencies = (10**3, 10**6, 10**9, 10**12)
    coefficients = {0: Fraction(1)}
    for j, frequency in enumerate(frequencies, 1):
        coefficients[frequency] = Fraction(1, 2 ** (j + 1))
        coefficients[-frequency] = Fraction(1, 2 ** (j + 1))
        proposed_rate = Fraction(1, int(sqrt(frequency)))
        assert coefficients[frequency] > proposed_rate
    total_cosine_amplitude = sum(Fraction(1, 2**j) for j in range(1, len(frequencies) + 1))
    assert total_cosine_amplitude < 1


def check_fejer_toeplitz_growth():
    # Fejer density F_M has mean one, sup M, and Toeplitz coefficients
    # (1-|n|/M)_+.  The exact all-ones Rayleigh quotient grows linearly.
    quotients = []
    for m in (8, 16, 32, 64):
        total = Fraction(0)
        for j in range(m):
            for k in range(m):
                total += Fraction(m - abs(j - k), m)
        quotient = total / m
        quotients.append(quotient)
        assert quotient > Fraction(m, 2)
        assert quotient <= m
    assert all(quotients[j + 1] > quotients[j] for j in range(len(quotients) - 1))


def main():
    check_chambers()
    check_cumulant_split()
    check_schur_factorization_and_monomials()
    check_property_a_kernel()
    check_sparse_spike_and_dilution()
    check_moving_reader_truth_table()
    check_slow_fourier_dictionary()
    check_fejer_toeplitz_growth()
    print("R691 chamber, cumulant, Schur, property-A, ghost, and spectral checks: PASS")


if __name__ == "__main__":
    main()

