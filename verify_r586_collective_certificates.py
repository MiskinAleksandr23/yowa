#!/usr/bin/env python3
"""Exact Laurent and selector-mass ledgers for R-586."""

from collections import Counter
from fractions import Fraction
from itertools import product


def degree(p):
    return p.bit_length() - 1


def mul(p, q):
    out = 0
    while q:
        if q & 1:
            out ^= p
        q >>= 1
        p <<= 1
    return out


def divmod2(p, q):
    quotient = 0
    while p and degree(p) >= degree(q):
        shift = degree(p) - degree(q)
        quotient ^= 1 << shift
        p ^= q << shift
    return quotient, p


def exact_div(p, q):
    quotient, remainder = divmod2(p, q)
    assert remainder == 0
    return quotient


def gcd2(p, q):
    while q:
        _, remainder = divmod2(p, q)
        p, q = q, remainder
    return p


def lcm2(p, q):
    return exact_div(mul(p, q), gcd2(p, q))


def support(p):
    return [j for j in range(p.bit_length()) if p & (1 << j)]


def check_common_binomial_multiple():
    polynomials = [0b111, 0b1011, 0b11001]
    common = 1
    for polynomial in polynomials:
        common = lcm2(common, polynomial)
    found = None
    for exponent in range(degree(common), 5000):
        endpoint = 1 | (1 << exponent)
        quotient, remainder = divmod2(endpoint, common)
        if remainder == 0:
            found = exponent, endpoint, quotient
            break
    assert found is not None
    _, endpoint, common_quotient = found
    assert mul(common, common_quotient) == endpoint
    for polynomial in polynomials:
        quotient = exact_div(endpoint, polynomial)
        assert mul(polynomial, quotient) == endpoint


def check_trinomial_quotient_growth():
    p = 0b111  # 1+u+u^2
    for m in range(1, 17):
        endpoint = 1 | (1 << (3 * m))
        q = exact_div(endpoint, p)
        assert q.bit_count() == 2 * m
        expected = 0
        for j in range(m):
            expected ^= 1 << (3 * j)
            expected ^= 1 << (3 * j + 1)
        assert q == expected


def primitive_phi(polynomial, rho, argument):
    quotient, remainder = divmod2(argument, polynomial)
    if remainder:
        return Fraction(0)
    return rho ** quotient.bit_count()


def check_fixed_source_collective_stress():
    polynomial = 0b111
    rho = Fraction(1, 3)
    k = 3
    for m in (1, 2):
        endpoint = 1 | (1 << (3 * m))
        q = exact_div(endpoint, polynomial)
        occurrence_shifts = support(q)
        c = len(occurrence_shifts)
        spacing = 6 * m + 1
        label_shifts = [j * spacing for j in range(k)]

        grid = {(label, h): label_shifts[label] + h
                for label in range(k) for h in occurrence_shifts}
        assert len(set(grid.values())) == k * c

        total = Fraction(0)
        certified = Fraction(0)
        constant_maps = 0
        for labels in product(range(k), repeat=c):
            quotient_support = 0
            for h, label in zip(occurrence_shifts, labels):
                quotient_support ^= 1 << grid[(label, h)]
            assert quotient_support.bit_count() == c
            argument = mul(polynomial, quotient_support)
            coefficient = Fraction(1, 1) / ((rho * k) ** c)
            value = primitive_phi(polynomial, rho, argument)
            assert value == rho ** c
            total += coefficient * value

            if len(set(labels)) == 1:
                constant_maps += 1
                label = labels[0]
                assert argument == endpoint << label_shifts[label]
                certified += coefficient * value

        assert total == 1
        assert constant_maps == k
        assert certified == Fraction(1, k ** (c - 1))
        assert primitive_phi(polynomial, rho, endpoint) == rho ** c


def check_label_pattern_mass():
    for k, c in ((4, 3), (5, 4), (6, 5)):
        counts = Counter(len(set(labels))
                         for labels in product(range(k), repeat=c))
        assert sum(counts.values()) == k ** c
        assert counts[1] == k
        assert Fraction(counts[1], k ** c) == Fraction(1, k ** (c - 1))
        for b in range(1, c):
            low_label_maps = sum(count for used, count in counts.items()
                                 if used <= b)
            crude_bound = sum((k ** used) * (used ** c)
                              for used in range(1, b + 1))
            assert low_label_maps <= crude_bound


def check_independent_product_error():
    rho = Fraction(2, 5)
    for k, c in ((2, 3), (3, 2), (4, 3)):
        variance = (1 - rho * rho) / (rho * rho * k)
        formula = (1 + variance) ** c - 1

        # Enumerate c independent normalized empirical means.
        direct = Fraction(0)
        for signs in product((-1, 1), repeat=k * c):
            probability = Fraction(1)
            blocks = []
            for position, value in enumerate(signs):
                probability *= (1 + rho * value) / 2
                if position % k == 0:
                    blocks.append([])
                blocks[-1].append(value)
            word = Fraction(1)
            for block in blocks:
                word *= sum(block, Fraction(0)) / (rho * k)
            direct += probability * (word - 1) ** 2
        assert direct == formula


def check_safe_telescope_and_selector_tradeoff():
    rho = Fraction(1, 3)
    for c in range(2, 8):
        geometric = sum(rho ** (-j) for j in range(c))
        assert geometric <= c * rho ** (-(c - 1))
        masses = [rho ** (-c) * Fraction(1, k ** (c - 1))
                  for k in (2, 4, 8, 16)]
        assert all(left > right for left, right in zip(masses, masses[1:]))


def main():
    check_common_binomial_multiple()
    check_trinomial_quotient_growth()
    check_fixed_source_collective_stress()
    check_label_pattern_mass()
    check_independent_product_error()
    check_safe_telescope_and_selector_tradeoff()
    print("R-586 collective certificate ledgers: PASS")


if __name__ == "__main__":
    main()
