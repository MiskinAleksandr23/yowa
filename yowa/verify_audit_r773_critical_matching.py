#!/usr/bin/env python3
"""Independent finite checks for the hostile audit of R-773."""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import comb, floor
from pathlib import Path
import random


ROOT = Path(__file__).resolve().parent


# Updated by the audit after every accepted primary repair.
PRIMARY_HASHES = {
    "r773_critical_matching_collective_mark_attack.md":
        "aa9c5ef2567c6ad16a73b010e1ff0994bda45284c27242758de57cb93b0c32b9",
    "verify_r773_critical_matching_collective_mark_attack.py":
        "9d2398e1ad239c26a45fcec7306eb2a3546420c80b219a1d9a86c69f0207e552",
}


def digest(name: str) -> str:
    return sha256((ROOT / name).read_bytes()).hexdigest()


def check_frozen_primary() -> None:
    for name, expected in PRIMARY_HASHES.items():
        assert digest(name) == expected, (name, digest(name), expected)


def word_times(r: int, d: int, base: int) -> dict[tuple[int, ...], int]:
    assert base > 2 * r
    return {
        word: sum(word[j] * base**j for j in range(d))
        for word in product(range(r), repeat=d)
    }


def matching(r: int, d: int) -> list[tuple[tuple[int, ...], tuple[int, ...]]]:
    result = []
    for lower in product(range(r), repeat=d - 1):
        for digit in range(0, 2 * floor(r / 2), 2):
            result.append((lower + (digit,), lower + (digit + 1,)))
    return result


def check_orientation_count_and_normalization() -> None:
    for r in range(2, 8):
        base = 2 * r + 3
        for d in range(1, 5):
            times = word_times(r, d, base)
            words = list(times)
            n = r**d
            edges = matching(r, d)
            j = floor(r / 2) * r ** (d - 1)
            assert len(edges) == j

            endpoints = [word for edge in edges for word in edge]
            assert len(endpoints) == len(set(endpoints))
            assert {
                times[right] - times[left] for left, right in edges
            } == {base ** (d - 1)}
            assert {
                times[left] - times[right] for left, right in edges
            } == {-base ** (d - 1)}

            multiplicity = Counter(
                times[v] - times[u] for u in words for v in words
            )
            assert max(multiplicity.values()) <= n
            assert multiplicity[0] == n
            assert multiplicity[base ** (d - 1)] == (r - 1) * r ** (d - 1)
            assert j <= multiplicity[base ** (d - 1)]

            m = comb(n, 2)
            assert Fraction(j * j, n**3) <= Fraction(1, n)
            # The squared protected trace stays uniformly positive.
            assert Fraction(j * j, m) >= Fraction(2 * floor(r / 2) ** 2, r**2)


def shift(vector: tuple[Fraction, ...], exponent: int) -> tuple[Fraction, ...]:
    length = len(vector)
    return tuple(vector[(index + exponent) % length] for index in range(length))


def inner(left: tuple[Fraction, ...], right: tuple[Fraction, ...]) -> Fraction:
    assert len(left) == len(right)
    return sum((x * y for x, y in zip(left, right)), Fraction(0)) / len(left)


def average(vectors: list[tuple[Fraction, ...]]) -> tuple[Fraction, ...]:
    assert vectors
    count = len(vectors)
    return tuple(sum((v[i] for v in vectors), Fraction(0)) / count
                 for i in range(len(vectors[0])))


def square(vector: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    return tuple(value * value for value in vector)


def check_exact_coorbit_adjunction() -> None:
    # This is the finite cyclic analogue of (3.8)--(3.12).  The equality is
    # algebraic and does not use a mixing estimate.
    mark = tuple(Fraction(x) for x in (2, -3, 1, 4, -2, 0, 3, -5, 1, -1, 2))
    feature = tuple(Fraction(x) for x in (1, 2, -1, 0, 3, -2, 1, 1, -3, 2, 0))
    assert sum(mark) == 2  # Centering is not needed for adjunction itself.
    starts = [0, 2, 5, 7]

    direct = sum(
        (inner(mark, square(shift(feature, start))) for start in starts),
        Fraction(0),
    )
    adjoint_mark = average([shift(mark, -start) for start in starts])
    reduced = len(starts) * inner(adjoint_mark, square(feature))
    assert direct == reduced

    # Subtracting the constant square is licensed exactly when the mark is
    # centered.
    centered = tuple(value - Fraction(sum(mark), len(mark)) for value in mark)
    constant = tuple(Fraction(1) for _ in mark)
    assert inner(centered, constant) == 0
    mean_square = inner(square(feature), constant)
    centered_square = tuple(value - mean_square for value in square(feature))
    assert inner(centered, square(feature)) == inner(centered, centered_square)


def autocorrelation(vector: tuple[Fraction, ...], exponent: int) -> Fraction:
    return inner(shift(vector, exponent), vector)


def check_arbitrary_subset_bound() -> None:
    # Exhaust every subset of density at least 1/3 for a small radix row.
    r, d, base = 3, 2, 11
    times_map = word_times(r, d, base)
    times = list(times_map.values())
    n = len(times)
    period = 2 * max(times) + 101
    mark = tuple(Fraction(((17 * i + 5) % 13) - 6) for i in range(period))
    mean = sum(mark, Fraction(0)) / period
    mark = tuple(value - mean for value in mark)
    mark_norm_sq = inner(mark, mark)

    full_mult = Counter(v - u for u in times for v in times)
    assert max(full_mult.values()) <= n
    h = 3
    omega = max(abs(autocorrelation(mark, gap))
                for gap in full_mult if abs(gap) > h)

    for size in range(n // 3, n + 1):
        for subset in combinations(times, size):
            averaged = average([shift(mark, -time) for time in subset])
            lhs = inner(averaged, averaged)
            rhs = Fraction((2 * h + 1) * n, size * size) * mark_norm_sq + omega
            assert lhs <= rhs


def check_heavy_fiber_sum() -> None:
    rng = random.Random(1773)
    for n in range(8, 80):
        j_total = n // 2
        for denominator in (3, 5, 8):
            delta = Fraction(1, denominator)
            for _ in range(100):
                # Randomly partition a matching into exact-gap fibers.
                remaining = j_total
                counts = []
                while remaining:
                    value = rng.randrange(1, remaining + 1)
                    counts.append(value)
                    remaining -= value
                heavy = [value for value in counts if value >= delta * n]
                assert len(heavy) <= Fraction(j_total, 1) / (delta * n)
                assert len(heavy) <= Fraction(1, 2) / delta


def check_thin_cauchy_estimate() -> None:
    rng = random.Random(2773)
    for n in range(10, 100):
        m = comb(n, 2)
        for denominator in (3, 5, 9):
            delta = Fraction(1, denominator)
            for _ in range(100):
                j_total = rng.randrange(1, n // 2 + 1)
                remaining = j_total
                counts = []
                while remaining:
                    upper = min(remaining, max(1, (delta * n).__ceil__() - 1))
                    value = rng.randrange(1, upper + 1)
                    counts.append(value)
                    remaining -= value
                assert all(value < delta * n for value in counts)
                assert sum(value * value for value in counts) <= delta * n * j_total

                responses = [Fraction(rng.randrange(-9, 10), 7) for _ in counts]
                weighted = sum((j * a for j, a in zip(counts, responses)), Fraction(0))
                count_sq = sum((j * j for j in counts), 0)
                response_sq = sum((a * a for a in responses), Fraction(0))
                assert weighted * weighted <= count_sq * response_sq
                assert Fraction(weighted * weighted, m) <= (
                    delta * n * j_total * response_sq / m
                )
                assert Fraction(n * j_total, m) <= Fraction(n, n - 1)


def main() -> None:
    check_frozen_primary()
    check_orientation_count_and_normalization()
    check_exact_coorbit_adjunction()
    check_arbitrary_subset_bound()
    check_heavy_fiber_sum()
    check_thin_cauchy_estimate()
    print("Independent R773 hostile-audit checks: PASS")


if __name__ == "__main__":
    main()
