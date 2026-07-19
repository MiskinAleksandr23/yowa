#!/usr/bin/env python3
"""Exact and numerical ledgers for R-694.

The exact part uses only integers and ``fractions.Fraction``.  It verifies

* primitive binary finite fields and trace m-sequences;
* exact means and every periodic two-point autocorrelation;
* the separated trace relation giving a pointwise triple product one;
* binary-matroid circuits giving the same obstruction at every tested r;
* the exact centered r-correlation formula;
* the flat normalized power spectrum inferred from exact correlations;
* the Legendre contrast and a primitive reset compiler; and
* the exact expectation formula for a wrapped empirical autocorrelation.

Floating point is used only for a redundant DFT audit, the complex CAZAC
stress, and a seeded Bernoulli illustration.  No conclusion depends on the
last illustration.
"""

from __future__ import annotations

import cmath
import random
from fractions import Fraction
from itertools import combinations, product
from math import log, pi, sqrt


# These polynomials are primitive over F_2, with alpha represented by 0b10.
PRIMITIVE_POLYNOMIAL = {
    3: 0b1011,       # x^3+x+1
    4: 0b10011,      # x^4+x+1
    5: 0b100101,     # x^5+x^2+1
    6: 0b1000011,    # x^6+x+1
    8: 0b100011101,  # x^8+x^4+x^3+x^2+1
}


def gf_mul(a: int, b: int, m: int, polynomial: int) -> int:
    """Multiply polynomial-basis representatives in GF(2^m)."""
    out = 0
    top = 1 << m
    mask = top - 1
    while b:
        if b & 1:
            out ^= a
        b >>= 1
        a <<= 1
        if a & top:
            a ^= polynomial
    return out & mask


def gf_square(a: int, m: int, polynomial: int) -> int:
    return gf_mul(a, a, m, polynomial)


def field_tables(m: int) -> tuple[list[int], dict[int, int]]:
    """Return powers of alpha and the nonzero discrete-log table."""
    polynomial = PRIMITIVE_POLYNOMIAL[m]
    n = (1 << m) - 1
    powers: list[int] = []
    seen: set[int] = set()
    value = 1
    for _ in range(n):
        assert value not in seen
        seen.add(value)
        powers.append(value)
        value = gf_mul(value, 2, m, polynomial)
    assert value == 1
    assert seen == set(range(1, 1 << m))
    return powers, {value: exponent for exponent, value in enumerate(powers)}


def absolute_trace(a: int, m: int) -> int:
    polynomial = PRIMITIVE_POLYNOMIAL[m]
    out = 0
    value = a
    for _ in range(m):
        out ^= value
        value = gf_square(value, m, polynomial)
    assert out in (0, 1)
    return out


def m_sequence(m: int) -> tuple[list[int], list[int], dict[int, int]]:
    powers, logarithm = field_tables(m)
    word = [1 if absolute_trace(value, m) == 0 else -1 for value in powers]
    return word, powers, logarithm


def cyclic_distance(a: int, b: int, n: int) -> int:
    d = (a - b) % n
    return min(d, n - d)


def minimum_cyclic_gap(shifts: list[int], n: int) -> int:
    return min(cyclic_distance(a, b, n) for a, b in combinations(shifts, 2))


def periodic_raw_correlation(word: list[int], shifts: list[int]) -> Fraction:
    n = len(word)
    return Fraction(
        sum(
            product_int(word[(j + shift) % n] for shift in shifts)
            for j in range(n)
        ),
        n,
    )


def periodic_centered_correlation(word: list[int], shifts: list[int]) -> Fraction:
    n = len(word)
    centered = [Fraction(n * x + 1, n) for x in word]  # mean(word)=-1/n
    return sum(
        (product_fraction(centered[(j + shift) % n] for shift in shifts) for j in range(n)),
        Fraction(0),
    ) / n


def product_int(values) -> int:
    out = 1
    for value in values:
        out *= value
    return out


def product_fraction(values) -> Fraction:
    out = Fraction(1)
    for value in values:
        out *= value
    return out


def expected_centered_circuit_moment(r: int, n: int) -> Fraction:
    """Moment when the full field sum is zero and every proper sum is nonzero."""
    c = Fraction(1, n)
    return 1 + c**r - c * ((1 + c) ** r - 1 - c**r)


def check_m_sequence_pairs_and_dft() -> None:
    for m in PRIMITIVE_POLYNOMIAL:
        word, _, _ = m_sequence(m)
        n = len(word)
        assert sum(word) == -1
        assert periodic_raw_correlation(word, [0, 0]) == 1
        for h in range(1, n):
            assert periodic_raw_correlation(word, [0, h]) == Fraction(-1, n)
            assert periodic_centered_correlation(word, [0, h]) == -Fraction(1, n) - Fraction(1, n * n)

        unit_scale = Fraction(n, n + 1)
        assert periodic_centered_correlation(word, [0, 0]) * unit_scale**2 == Fraction(n - 1, n + 1)
        assert periodic_centered_correlation(word, [0, 1]) * unit_scale**2 == Fraction(-1, n + 1)

        centered = [x + 1 / n for x in word]
        hats = [
            sum(centered[j] * cmath.exp(-2j * pi * k * j / n) for j in range(n)) / n
            for k in range(n)
        ]
        assert abs(hats[0]) < 1e-11
        target = Fraction(n + 1, n * n)
        for k in range(1, n):
            assert abs(abs(hats[k]) ** 2 - float(target)) < 2e-11

        variance = Fraction(n * n - 1, n * n)
        spectral_mass = target / variance
        assert spectral_mass == Fraction(1, n - 1)
        assert (n - 1) * spectral_mass == 1


def best_trace_triple(m: int) -> tuple[list[int], int]:
    """Maximize the minimum circular separation in 1+alpha^a+alpha^b=0."""
    _, powers, logarithm = m_sequence(m)
    n = len(powers)
    best: tuple[int, list[int]] = (-1, [])
    for a in range(1, n):
        b = logarithm[1 ^ powers[a]]
        shifts = [0, a, b]
        gap = minimum_cyclic_gap(shifts, n)
        if gap > best[0]:
            best = gap, shifts
    return best[1], best[0]


def check_separated_triple() -> None:
    for m in (4, 5, 6, 8):
        word, powers, _ = m_sequence(m)
        n = len(word)
        shifts, gap = best_trace_triple(m)
        assert gap >= 1
        assert powers[shifts[0]] ^ powers[shifts[1]] ^ powers[shifts[2]] == 0
        assert all(
            product_int(word[(j + shift) % n] for shift in shifts) == 1
            for j in range(n)
        )
        assert periodic_raw_correlation(word, shifts) == 1
        expected = 1 - Fraction(3, n * n) - Fraction(2, n**3)
        assert periodic_centered_correlation(word, shifts) == expected
        assert expected * Fraction(n, n + 1) ** 3 == Fraction(n - 2, n + 1)

    shifts, gap = best_trace_triple(8)
    assert gap >= 30, (shifts, gap)


def binary_rank(values: list[int]) -> int:
    basis: dict[int, int] = {}
    for value in values:
        x = value
        while x:
            pivot = x.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = x
                break
            x ^= basis[pivot]
    return len(basis)


def find_separated_circuit(m: int, r: int, k: int, seed: int) -> list[int]:
    """Find a size-r binary circuit in GF(2^m)^* with log gaps above k."""
    assert 3 <= r <= m + 1
    _, powers, logarithm = m_sequence(m)
    n = len(powers)
    rng = random.Random(seed)
    candidates = list(range(1, n))
    for _ in range(250_000):
        middle = rng.sample(candidates, r - 2)
        independent_values = [1] + [powers[t] for t in middle]
        if binary_rank(independent_values) != r - 1:
            continue
        last_value = 0
        for value in independent_values:
            last_value ^= value
        last = logarithm[last_value]
        shifts = [0] + middle + [last]
        if len(set(shifts)) == r and minimum_cyclic_gap(shifts, n) > k:
            return shifts
    raise AssertionError((m, r, k, "circuit search exhausted"))


def check_all_r_circuits() -> None:
    m = 8
    word, powers, _ = m_sequence(m)
    n = len(word)
    for r in range(3, 8):
        shifts = find_separated_circuit(m, r, k=4, seed=694_000 + r)
        values = [powers[t] for t in shifts]
        assert product_int([1]) == 1  # keep the exact section visibly integer-only
        assert xor_all(values) == 0
        for mask in range(1, (1 << r) - 1):
            subset = [values[i] for i in range(r) if (mask >> i) & 1]
            assert xor_all(subset) != 0
            subset_shifts = [shifts[i] for i in range(r) if (mask >> i) & 1]
            assert periodic_raw_correlation(word, subset_shifts) == Fraction(-1, n)
        assert periodic_raw_correlation(word, shifts) == 1
        assert periodic_centered_correlation(word, shifts) == expected_centered_circuit_moment(r, n)


def xor_all(values) -> int:
    out = 0
    for value in values:
        out ^= value
    return out


def legendre_symbol(x: int, p: int) -> int:
    x %= p
    if x == 0:
        return 0
    value = pow(x, (p - 1) // 2, p)
    return 1 if value == 1 else -1


def check_legendre_contrast() -> None:
    p = 101
    word = [legendre_symbol(x, p) for x in range(p)]
    assert sum(word) == 0
    for h in range(1, p):
        assert periodic_raw_correlation(word, [0, h]) == Fraction(-1, p)

    maximum = 0
    for a in range(1, p):
        for b in range(a + 1, p):
            numerator = abs(sum(word[x] * word[(x + a) % p] * word[(x + b) % p] for x in range(p)))
            maximum = max(maximum, numerator)
            assert numerator * numerator <= 4 * p  # degree-three Weil bound
    assert maximum > 0


def check_cazac_parallelogram() -> None:
    p = 257
    z = [cmath.exp(2j * pi * n * n / p) for n in range(p)]
    mean = sum(z) / p
    assert abs(abs(mean) - 1 / sqrt(p)) < 2e-11
    for h in range(1, p):
        corr = sum(z[n] * z[(n + h) % p].conjugate() for n in range(p)) / p
        assert abs(corr) < 2e-11

    a, b = 47, 91
    raw_terms = [
        z[n]
        * z[(n + a) % p].conjugate()
        * z[(n + b) % p].conjugate()
        * z[(n + a + b) % p]
        for n in range(p)
    ]
    assert max(abs(value - raw_terms[0]) for value in raw_terms) < 3e-11
    assert abs(abs(sum(raw_terms) / p) - 1) < 3e-11

    w = [value - mean for value in z]
    centered = sum(
        w[n]
        * w[(n + a) % p].conjugate()
        * w[(n + b) % p].conjugate()
        * w[(n + a + b) % p]
        for n in range(p)
    ) / p
    assert abs(centered) > 0.95


def markov_word_probability(n: int, eta: Fraction) -> Fraction:
    """Probability of n-1 consecutive deterministic edges after a fixed start."""
    return (1 - eta + eta / n) ** (n - 1)


def check_primitive_reset_compiler() -> None:
    n = 31
    eta = Fraction(1, n * n)
    # P(i,j)=(1-eta)1_{j=i+1}+eta/n is strictly positive and bistochastic.
    for i in range(n):
        row = [eta / n + (1 - eta if j == (i + 1) % n else 0) for j in range(n)]
        assert all(value > 0 for value in row)
        assert sum(row) == 1
    for j in range(n):
        column = [eta / n + (1 - eta if j == (i + 1) % n else 0) for i in range(n)]
        assert sum(column) == 1
    assert markov_word_probability(n, eta) > 0


def markov_path_probability(signs: tuple[int, ...], lam: Fraction) -> Fraction:
    probability = Fraction(1, 2)
    for x, y in zip(signs, signs[1:]):
        probability *= (1 + lam * x * y) / 2
    return probability


def cyclic_autocorrelation(signs: tuple[int, ...], h: int) -> Fraction:
    n = len(signs)
    return Fraction(sum(signs[j] * signs[(j + h) % n] for j in range(n)), n)


def check_wrap_expectation_formula() -> None:
    lam = Fraction(1, 3)
    length = 8
    total_probability = Fraction(0)
    for signs in product((-1, 1), repeat=length):
        total_probability += markov_path_probability(signs, lam)
    assert total_probability == 1

    for h in range(1, length):
        direct = sum(
            markov_path_probability(signs, lam) * cyclic_autocorrelation(signs, h)
            for signs in product((-1, 1), repeat=length)
        )
        expected = Fraction(length - h, length) * lam**h + Fraction(h, length) * lam ** (length - h)
        assert direct == expected

    # Zero coordinate means do not imply a simultaneous small-coordinate point.
    vectors = [(-1, 1), (1, -1)]
    assert all(sum(vector[j] for vector in vectors) == 0 for j in range(2))
    assert all(max(abs(value) for value in vector) == 1 for vector in vectors)


def bernoulli_demo() -> tuple[float, float, float]:
    """Seeded illustration only; the theorem in the note uses McDiarmid."""
    rng = random.Random(694)
    n = 509
    word = [rng.choice((-1, 1)) for _ in range(n)]
    pair_max = max(
        abs(sum(word[j] * word[(j + h) % n] for j in range(n)) / n)
        for h in range(1, n)
    )
    a, b = 113, 271
    triple = abs(sum(word[j] * word[(j + a) % n] * word[(j + b) % n] for j in range(n)) / n)
    scale = sqrt(log(n) / n)
    assert pair_max < 6 * scale
    assert triple < 6 * scale
    return pair_max, triple, scale


def main() -> None:
    check_m_sequence_pairs_and_dft()
    check_separated_triple()
    check_all_r_circuits()
    check_legendre_contrast()
    check_cazac_parallelogram()
    check_primitive_reset_compiler()
    check_wrap_expectation_formula()
    pair_max, triple, scale = bernoulli_demo()
    shifts, gap = best_trace_triple(8)
    print("R-694 cyclic ledgers: PASS")
    print(f"GF(2^8) best triple shifts={shifts}, minimum cyclic gap={gap}")
    print(f"seeded Bernoulli: max pair={pair_max:.6f}, selected triple={triple:.6f}, sqrt(log N/N)={scale:.6f}")


if __name__ == "__main__":
    main()
