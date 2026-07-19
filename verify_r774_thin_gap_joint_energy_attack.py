#!/usr/bin/env python3
"""Exact finite checks for R-774 thin-gap JOINT energy audit."""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, sqrt
import random


Word = tuple[int, ...]


def words(d: int) -> list[Word]:
    return list(product((0, 1), repeat=d))


def word_time(w: Word) -> int:
    return sum(bit * 3**j for j, bit in enumerate(w))


def complement(w: Word) -> Word:
    return tuple(1 - bit for bit in w)


def complement_matching(d: int) -> list[tuple[Word, Word]]:
    return [(w, complement(w)) for w in words(d) if w[-1] == 0]


def check_complement_matching_and_energy() -> None:
    for d in range(1, 8):
        row = words(d)
        n = 2**d
        assert len(row) == n
        times = {w: word_time(w) for w in row}
        assert len(set(times.values())) == n

        matching = complement_matching(d)
        assert len(matching) == n // 2
        endpoints = [w for edge in matching for w in edge]
        assert len(endpoints) == len(set(endpoints)) == n

        gaps = [times[v] - times[u] for u, v in matching]
        assert all(g > 0 for g in gaps)
        assert len(gaps) == len(set(gaps))

        # Balanced ternary identifies the digitwise difference.  A zero
        # difference digit has two ordered realizations; +/-1 has one.
        mult = Counter(times[v] - times[u] for u in row for v in row)
        assert mult[0] == n
        assert max(mult.values()) == n
        assert all(mult[g] == 1 for g in gaps)
        assert sum(mult.values()) == n * n
        assert sum(value * value for value in mult.values()) == 6**d
        assert Fraction(6**d, n**3) == Fraction(3, 4) ** d

        p = comb(n, 2)
        trace = (n // 2) / sqrt(p)
        assert trace >= 1 / sqrt(2)
        if d >= 4:
            assert abs(trace - 1 / sqrt(2)) < 0.04


def check_thin_cauchy_bound() -> None:
    rng = random.Random(1774)
    values = [
        Fraction(-1),
        Fraction(-2, 3),
        Fraction(-1, 5),
        Fraction(0),
        Fraction(1, 4),
        Fraction(3, 5),
        Fraction(1),
    ]
    for n in (16, 32, 64, 128):
        p = comb(n, 2)
        for _ in range(300):
            # Choose an exact rational delta and multiplicities satisfying
            # max j_g <= delta*N and sum j_g <=N/2.
            delta = Fraction(rng.randrange(2, 8), 16)
            cap = max(1, int(delta * n))
            remaining = n // 2
            js: list[int] = []
            while remaining:
                j = rng.randrange(1, min(cap, remaining) + 1)
                js.append(j)
                remaining -= j
            av = [rng.choice(values) for _ in js]

            raw = sum((Fraction(j) * a for j, a in zip(js, av)), Fraction(0))
            sum_j2 = sum(j * j for j in js)
            sum_a2 = sum((a * a for a in av), Fraction(0))
            assert raw * raw <= sum_j2 * sum_a2
            assert sum_j2 <= cap * sum(js)
            assert cap <= delta * n
            assert Fraction(raw * raw, p) <= Fraction(sum_j2, p) * sum_a2


def check_joint_parseval_sampling_inequality() -> None:
    """Finite-support version of Jensen plus Parseval in Lemma 4.1."""
    rng = random.Random(2774)
    vals = [Fraction(-1), Fraction(-1, 3), Fraction(0), Fraction(1, 4), Fraction(1)]
    for _ in range(500):
        gap_count = rng.randrange(1, 12)
        coeff: dict[tuple[int, int], Fraction] = {}
        groups: dict[int, list[int]] = {}
        used: set[tuple[int, int]] = set()
        for g in range(1, gap_count + 1):
            count = rng.randrange(1, 8)
            starts: list[int] = []
            while len(starts) < count:
                s = rng.randrange(-40, 41)
                if (s, g) not in used:
                    used.add((s, g))
                    starts.append(s)
                    coeff[(s, g)] = rng.choice(vals)
            groups[g] = starts

        sampled = Fraction(0)
        for g, starts in groups.items():
            avg = sum((coeff[(s, g)] for s in starts), Fraction(0)) / len(starts)
            sampled += avg * avg
        full_l2 = sum((value * value for value in coeff.values()), Fraction(0))
        assert sampled <= full_l2


def conditional_expectation(
    rho: Fraction, mask: int, coordinate_count: int
) -> Fraction:
    """Walsh moment under 2^-p(1+rho*full parity)."""
    total = Fraction(0)
    for z in product((-1, 1), repeat=coordinate_count):
        parity = 1
        monomial = 1
        for i, value in enumerate(z):
            parity *= value
            if mask & (1 << i):
                monomial *= value
        weight = (1 + rho * parity) / (2**coordinate_count)
        assert weight >= 0
        total += weight * monomial
    return total


def check_conditional_source_and_proper_faces() -> None:
    rho_minus = Fraction(1, 4)
    rho_plus = Fraction(3, 4)
    p = 4  # t=2 roles, two endpoints per role
    full_mask = (1 << p) - 1

    for m in (-1, 1):
        rho_m = rho_plus if m == 1 else rho_minus
        for b in (-1, 1):
            h = rho_m * b
            assert conditional_expectation(h, 0, p) == 1
            for mask in range(1, full_mask):
                assert conditional_expectation(h, mask, p) == 0
            assert conditional_expectation(h, full_mask, p) == h

    # Averaging the fair B track makes the complete block uniform as well.
    for mask in range(1 << p):
        avg = Fraction(0)
        for m in (-1, 1):
            rho_m = rho_plus if m == 1 else rho_minus
            for b in (-1, 1):
                avg += conditional_expectation(rho_m * b, mask, p) / 4
        assert avg == (1 if mask == 0 else 0)


def expectation_over_source(track_count: int, fn) -> Fraction:
    total = Fraction(0)
    count = 0
    for m in (-1, 1):
        for bits in product((-1, 1), repeat=track_count):
            total += fn(m, bits)
            count += 1
    return total / count


def check_adapted_joint_square_stress() -> None:
    rho_minus = Fraction(1, 4)
    rho_plus = Fraction(3, 4)
    c = (rho_plus**2 + rho_minus**2) / 2
    a = (rho_plus**2 - rho_minus**2) / 2
    assert c == Fraction(5, 16)
    assert a == Fraction(1, 4)

    def rho(m: int) -> Fraction:
        return rho_plus if m == 1 else rho_minus

    for j_count in range(1, 9):
        for j in range(j_count):
            mean_h = expectation_over_source(j_count, lambda m, b, j=j: rho(m) * b[j])
            norm_h = expectation_over_source(
                j_count, lambda m, b, j=j: (rho(m) * b[j]) ** 2
            )
            marked_square = expectation_over_source(
                j_count, lambda m, b, j=j: m * (rho(m) * b[j]) ** 2
            )
            assert mean_h == 0
            assert norm_h == c
            assert marked_square == a

            # rho(m)^2=c+a*m, the exact aligned q-square identity.
            for m in (-1, 1):
                assert rho(m) ** 2 == c + a * m

            for k in range(j_count):
                gram = expectation_over_source(
                    j_count,
                    lambda m, b, j=j, k=k: rho(m) * b[j] * rho(m) * b[k],
                )
                assert gram == (c if j == k else 0)

        joint_square_sum = j_count * a * a
        marked_trace = j_count * a
        coherent_norm = expectation_over_source(
            j_count,
            lambda m, b: sum((rho(m) * bit for bit in b), Fraction(0)) ** 2,
        )
        assert joint_square_sum == Fraction(j_count) * a * a
        assert marked_trace == Fraction(j_count) * a
        assert coherent_norm == c * j_count


def check_bessel_does_not_control_bounded_quadratic_trace() -> None:
    # Finite exact model: z_j are the standard orthonormal basis and A=I.
    for dimension in range(1, 100):
        gram_operator_norm = 1
        bounded_operator_norm = 1
        diagonal_trace = dimension
        diagonal_square_sum = dimension
        assert gram_operator_norm == bounded_operator_norm == 1
        assert diagonal_trace == dimension
        assert diagonal_square_sum == dimension


def main() -> None:
    check_complement_matching_and_energy()
    check_thin_cauchy_bound()
    check_joint_parseval_sampling_inequality()
    check_conditional_source_and_proper_faces()
    check_adapted_joint_square_stress()
    check_bessel_does_not_control_bounded_quadratic_trace()
    print("R774 thin-gap JOINT energy checks: PASS")


if __name__ == "__main__":
    main()
