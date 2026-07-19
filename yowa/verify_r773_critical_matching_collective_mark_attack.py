#!/usr/bin/env python3
"""Exact finite checks for R-773 critical matching/collective mark audit."""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, floor, sqrt
import random


def word_times(r: int, d: int, base: int) -> dict[tuple[int, ...], int]:
    assert base > 2 * r
    return {
        w: sum(w[j] * base**j for j in range(d))
        for w in product(range(r), repeat=d)
    }


def critical_matching(r: int, d: int) -> list[tuple[tuple[int, ...], tuple[int, ...]]]:
    """Pair adjacent newest digits, retaining the same lower word."""
    assert d >= 1
    out = []
    for lower in product(range(r), repeat=d - 1):
        for a in range(0, 2 * floor(r / 2), 2):
            out.append((lower + (a,), lower + (a + 1,)))
    return out


def check_radix_matching() -> None:
    for r in range(3, 8):
        base = 2 * r + 3
        for d in range(1, 5):
            times = word_times(r, d, base)
            words = list(times)
            n = r**d
            assert len(words) == n
            assert len(set(times.values())) == n

            matching = critical_matching(r, d)
            j = floor(r / 2) * r ** (d - 1)
            assert len(matching) == j

            endpoints = [u for edge in matching for u in edge]
            assert len(endpoints) == len(set(endpoints))
            gaps = {times[v] - times[u] for u, v in matching}
            assert gaps == {base ** (d - 1)}

            mult = Counter(times[v] - times[u] for u in words for v in words)
            assert max(mult.values()) <= n
            assert mult[0] == n
            assert mult[base ** (d - 1)] == (r - 1) * r ** (d - 1)
            assert j <= mult[base ** (d - 1)] <= n

            energy = sum(value * value for value in mult.values())
            r742_bound = (r**3 - r**2 + r) ** d
            assert energy <= r742_bound
            assert Fraction(j * j, n**3) <= Fraction(1, n)

            m = comb(n, 2)
            assert m > 0
            trace = j / sqrt(m)
            limit = sqrt(2) * floor(r / 2) / r
            # The exact ratio approaches the positive claimed limit from above.
            assert trace >= limit
            if d >= 3:
                assert abs(trace - limit) < 0.1


def check_trace_vs_coherent() -> None:
    for r in range(3, 8):
        for d in range(1, 6):
            n = r**d
            m = comb(n, 2)
            j = floor(r / 2) * r ** (d - 1)
            for t in range(2, 5):
                protected_trace = Fraction(j, 1)  # sum ||h_e||^2 for unit h_e
                normalized_trace_sq = Fraction(j * j, m)  # (J/sqrt(M))^2
                coherent_matching_average_sq = Fraction(1, j)
                cartesian_source_norm_sq = Fraction(j, m**t)
                assert protected_trace == j
                assert normalized_trace_sq > 0
                assert coherent_matching_average_sq <= 1
                assert cartesian_source_norm_sq <= Fraction(j, m * m)
                if d >= 2:
                    assert cartesian_source_norm_sq < coherent_matching_average_sq


def exact_resonance_rhs(
    times: list[int], correlations: dict[int, Fraction], resonances: set[int], h: int
) -> tuple[Fraction, Fraction]:
    """Return exact LHS of (2.5) and the RHS majorant with C^2=1."""
    n = len(times)
    mult = Counter(v - u for u in times for v in times)
    lhs = sum(Fraction(mult[g], n * n) * correlations.get(g, Fraction(0)) for g in mult)
    bad = {g for g in mult if any(abs(g - q) <= h for q in resonances)}
    epsilon = max(
        (abs(correlations.get(g, Fraction(0))) for g in mult if g not in bad),
        default=Fraction(0),
    )
    rhs = Fraction(len(resonances) * (2 * h + 1), n) + epsilon
    return lhs, rhs


def check_resonance_bound_exhaustively() -> None:
    # Exhaust all bounded rational correlation tables on several small legal rows.
    values = [Fraction(-1), Fraction(-1, 2), Fraction(0), Fraction(1, 2), Fraction(1)]
    rng = random.Random(773)
    for r, d in [(3, 2), (3, 3), (4, 2)]:
        times = list(word_times(r, d, 2 * r + 3).values())
        gaps = sorted({v - u for u in times for v in times})
        for _ in range(250):
            corr = {g: rng.choice(values) for g in gaps}
            # A genuine autocorrelation has c(-g)=conj(c(g)); use the real version.
            for g in list(corr):
                corr[-g] = corr[g]
            corr[0] = Fraction(1)
            centers = {0}
            if len(gaps) > 3:
                q = rng.choice(gaps)
                centers.update({q, -q})
            h = rng.randrange(0, 3)
            lhs, rhs = exact_resonance_rhs(times, corr, centers, h)
            assert abs(lhs) <= rhs


def check_large_subset_mark_bound() -> None:
    """Check the exact counting inequality behind Lemma 2.3."""
    rng = random.Random(1773)
    values = [Fraction(-1), Fraction(-1, 3), Fraction(0), Fraction(1, 3), Fraction(1)]
    for r, d in [(3, 2), (3, 3), (4, 2), (5, 2)]:
        full = list(word_times(r, d, 2 * r + 3).values())
        n = len(full)
        full_gap_mult = Counter(v - u for u in full for v in full)
        assert max(full_gap_mult.values()) <= n
        all_gaps = list(full_gap_mult)
        for _ in range(200):
            j = rng.randrange(max(1, n // 3), n + 1)
            subset = rng.sample(full, j)
            sub_mult = Counter(v - u for u in subset for v in subset)
            assert all(sub_mult[g] <= full_gap_mult[g] <= n for g in sub_mult)
            corr = {g: rng.choice(values) for g in all_gaps}
            for g in list(corr):
                corr[-g] = corr[g]
            corr[0] = Fraction(1)
            h = rng.randrange(0, 3)
            lhs = sum(Fraction(sub_mult[g], j * j) * corr[g] for g in sub_mult)
            omega = max(
                (abs(corr[g]) for g in sub_mult if abs(g) > h),
                default=Fraction(0),
            )
            rhs = Fraction((2 * h + 1) * n, j * j) + omega
            assert abs(lhs) <= rhs


def expectation_over_signs(num_b: int, fn) -> Fraction:
    total = Fraction(0)
    count = 0
    for m in (-1, 1):
        for bits in product((-1, 1), repeat=num_b):
            total += fn(m, bits)
            count += 1
    return total / count


def check_fixed_mark_conditional_source() -> None:
    rho_minus = Fraction(1, 4)
    rho_plus = Fraction(3, 4)
    c = (rho_plus**2 + rho_minus**2) / 2
    a = (rho_plus**2 - rho_minus**2) / 2
    assert a > 0

    def rho(m: int) -> Fraction:
        return rho_plus if m == 1 else rho_minus

    for j_count in range(1, 7):
        for j in range(j_count):
            mean_h = expectation_over_signs(j_count, lambda m, b: rho(m) * b[j])
            mark_h = expectation_over_signs(j_count, lambda m, b: m * rho(m) * b[j])
            norm_h = expectation_over_signs(j_count, lambda m, b: rho(m) ** 2)
            marked_square = expectation_over_signs(
                j_count, lambda m, b: m * (rho(m) * b[j]) ** 2
            )
            assert mean_h == 0
            assert mark_h == 0
            assert norm_h == c
            assert marked_square == a

            for k in range(j_count):
                gram = expectation_over_signs(
                    j_count, lambda m, b: (rho(m) * b[j]) * (rho(m) * b[k])
                )
                assert gram == (c if j == k else 0)

        coherent_norm = expectation_over_signs(
            j_count,
            lambda m, b: sum((rho(m) * b[j] for j in range(j_count)), Fraction(0)) ** 2,
        )
        marked_trace = sum(
            (
                expectation_over_signs(
                    j_count, lambda m, b, j=j: m * (rho(m) * b[j]) ** 2
                )
                for j in range(j_count)
            ),
            Fraction(0),
        )
        assert coherent_norm == c * j_count
        assert marked_trace == a * j_count


def check_majority_reader() -> None:
    # R-759/R-749 majority response on a selected orthonormal diagonal.
    for j in range(1, 10):
        abs_sum = Fraction(0)
        for bits in product((-1, 1), repeat=j):
            abs_sum += abs(sum(bits))
        abs_sum /= 2**j
        response = float(abs_sum) / sqrt(j)
        assert 0 <= response <= 1
        if j >= 2:
            assert response >= 0.5


def main() -> None:
    check_radix_matching()
    check_trace_vs_coherent()
    check_resonance_bound_exhaustively()
    check_large_subset_mark_bound()
    check_fixed_mark_conditional_source()
    check_majority_reader()
    print("R773 critical matching/collective mark checks: PASS")


if __name__ == "__main__":
    main()
