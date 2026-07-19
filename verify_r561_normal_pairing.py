#!/usr/bin/env python3
"""Finite XOR and Bernoulli-Walsh checks for R-561."""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from itertools import combinations, product


def xor_sample(s: int, rows: int):
    """Yield (h, moving-array) for the abstract order-(s+1) XOR model."""

    bit_count = 1 + (s - 1) * rows
    for bits in product((-1, 1), repeat=bit_count):
        h = bits[0]
        raw = [
            [bits[1 + role * rows + row] for row in range(rows)]
            for role in range(s - 1)
        ]
        last = [h for _ in range(rows)]
        for row in range(rows):
            for role in range(s - 1):
                last[row] *= raw[role][row]
        yield h, raw + [last]


def check_proper_marginals() -> None:
    for s in range(2, 6):
        samples = list(xor_sample(s, 2))
        variables = s + 1
        for kept_size in range(1, variables):
            for kept in combinations(range(variables), kept_size):
                counts: Counter = Counter()
                for h, moving in samples:
                    row_values = [h] + [moving[role][0] for role in range(s)]
                    counts[tuple(row_values[index] for index in kept)] += 1
                expected = len(samples) // (2**kept_size)
                assert len(counts) == 2**kept_size
                assert set(counts.values()) == {expected}


def check_cross_diagonal() -> None:
    rows = 3
    for s in range(2, 6):
        samples = list(xor_sample(s, rows))
        denominator = len(samples)
        for indices in product(range(rows), repeat=s):
            total = 0
            for h, moving in samples:
                value = h
                for role, row in enumerate(indices):
                    value *= moving[role][row]
                total += value
            expectation = Fraction(total, denominator)
            expected = Fraction(1 if len(set(indices)) == 1 else 0)
            assert expectation == expected


def check_banach_saks_scale() -> None:
    # Independent signs have exact L2 Cesaro square 1/N.
    for count in range(1, 11):
        total_square = 0
        sample_count = 0
        for signs in product((-1, 1), repeat=count):
            average = Fraction(sum(signs), count)
            total_square += average * average
            sample_count += 1
        assert Fraction(total_square, sample_count) == Fraction(1, count)


def walsh_correlation(
    h_support: frozenset[int],
    f_support: frozenset[int],
    g_support: frozenset[int],
    a: int,
    b: int,
) -> int:
    shifted_f = frozenset(index + a for index in f_support)
    shifted_g = frozenset(index + b for index in g_support)
    symmetric_difference = h_support ^ shifted_f ^ shifted_g
    return 1 if not symmetric_difference else 0


def check_bernoulli_translate_provenance() -> None:
    window = (-1, 0, 1)
    supports = [
        frozenset(index for index, keep in zip(window, mask) if keep)
        for mask in product((False, True), repeat=len(window))
    ]
    nonempty = [support for support in supports if support]

    # These rows put the three finite Walsh supports in disjoint regions.
    rows = [(7, 15), (9, -8), (-12, 11)]
    for h_support in supports:
        for f_support in nonempty:
            for g_support in nonempty:
                for a, b in rows:
                    assert walsh_correlation(h_support, f_support, g_support, a, b) == 0


def main() -> None:
    check_proper_marginals()
    check_cross_diagonal()
    check_banach_saks_scale()
    check_bernoulli_translate_provenance()
    print("R-561 normal-pairing ledgers: PASS")


if __name__ == "__main__":
    main()
