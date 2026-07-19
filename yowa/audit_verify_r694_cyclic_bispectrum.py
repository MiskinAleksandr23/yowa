#!/usr/bin/env python3
"""Independent exact/numerical audit ledger for frozen R-694.

This file deliberately does not import the primary checker.  It checks the
normalization-sensitive Fourier identities on a generic complex vector, builds
the trace word independently, exhausts the r=4 circuit count at q=32, and tests
the wrapped expectation identity on a non-reversible complex Markov chain (so
that confusing R(h-L) with R(L-h) would be detected).
"""

from __future__ import annotations

import cmath
from fractions import Fraction
from itertools import combinations, product
from math import comb, pi


PRIMITIVE = {
    4: 0b10011,   # x^4+x+1
    5: 0b100101,  # x^5+x^2+1
}


def gf_mul(a: int, b: int, m: int) -> int:
    out = 0
    modulus = PRIMITIVE[m]
    while b:
        if b & 1:
            out ^= a
        b >>= 1
        a <<= 1
        if a & (1 << m):
            a ^= modulus
    return out & ((1 << m) - 1)


def field_power_table(m: int) -> tuple[list[int], dict[int, int]]:
    n = (1 << m) - 1
    table = []
    x = 1
    for _ in range(n):
        table.append(x)
        x = gf_mul(x, 2, m)
    assert x == 1 and len(set(table)) == n
    return table, {x: j for j, x in enumerate(table)}


def trace_bit(x: int, m: int) -> int:
    total = 0
    y = x
    for _ in range(m):
        total ^= y
        y = gf_mul(y, y, m)
    assert total in (0, 1)
    return total


def trace_word(m: int) -> tuple[list[int], list[int], dict[int, int]]:
    powers, logs = field_power_table(m)
    return [1 if trace_bit(x, m) == 0 else -1 for x in powers], powers, logs


def mul(values):
    answer = 1
    for value in values:
        answer *= value
    return answer


def mean_product(word, shifts):
    n = len(word)
    return sum(
        (mul(word[(x + t) % n] for t in shifts) for x in range(n)),
        Fraction(0),
    ) / n


def circle_gap(shifts: list[int], n: int) -> int:
    return min(
        min((a - b) % n, (b - a) % n)
        for a, b in combinations(shifts, 2)
    )


def xor(values) -> int:
    answer = 0
    for value in values:
        answer ^= value
    return answer


def check_wiener_khinchin_signs() -> None:
    # A nonsymmetric complex vector makes the sign in R(h) visible.
    z = [
        1 + 2j,
        -2 + 0.5j,
        0.25 - 1.5j,
        3 - 0.75j,
        -0.5 + 0.125j,
        0.8 + 1.1j,
        -1.3 - 0.4j,
    ]
    n = len(z)
    hats = [
        sum(z[x] * cmath.exp(-2j * pi * k * x / n) for x in range(n)) / n
        for k in range(n)
    ]
    corr = [
        sum(z[x] * z[(x + h) % n].conjugate() for x in range(n)) / n
        for h in range(n)
    ]
    for h in range(n):
        reconstructed = sum(
            abs(hats[k]) ** 2 * cmath.exp(-2j * pi * k * h / n)
            for k in range(n)
        )
        assert abs(reconstructed - corr[h]) < 2e-12
    for k in range(n):
        reconstructed = sum(
            corr[h] * cmath.exp(2j * pi * k * h / n) for h in range(n)
        ) / n
        assert abs(reconstructed - abs(hats[k]) ** 2) < 2e-12


def check_trace_triple_exactly() -> None:
    word, _, _ = trace_word(4)
    n = len(word)
    assert n == 15 and sum(word) == -1
    assert mean_product(word, [0, 0]) == 1
    for h in range(1, n):
        assert mean_product(word, [0, h]) == Fraction(-1, n)

    shifts = [0, n // 3, 2 * n // 3]
    assert circle_gap(shifts, n) == n // 3
    assert all(mul(word[(x + t) % n] for t in shifts) == 1 for x in range(n))

    scaled = [Fraction(n * x + 1, n + 1) for x in word]
    assert sum(scaled) == 0
    assert mean_product(scaled, [0, 0]) == Fraction(n - 1, n + 1)
    for h in range(1, n):
        assert mean_product(scaled, [0, h]) == Fraction(-1, n + 1)
    assert mean_product(scaled, shifts) == Fraction(n - 2, n + 1)

    # The same cyclic relation gives an ordinary signed row after translation.
    signed = [t - shifts[-1] for t in shifts]
    assert min(abs(a - b) for a, b in combinations(signed, 2)) == n // 3
    assert mean_product(scaled, signed) == mean_product(scaled, shifts)

    hats = [
        sum(float(scaled[x]) * cmath.exp(-2j * pi * k * x / n) for x in range(n)) / n
        for k in range(n)
    ]
    assert abs(hats[0]) < 2e-12
    for k in range(1, n):
        assert abs(abs(hats[k]) ** 2 - 1 / (n + 1)) < 2e-12


def check_r4_count_and_moment() -> None:
    # Exhaust the exact q=32 instance of the counting proof.  Here r=4, K=1,
    # and the union bound 6*(2K+1)*q is already strictly below T_q.
    word, powers, logs = trace_word(5)
    q, n, r, k = 32, 31, 4, 1
    total = 0
    bad = 0
    witness = None
    for v2 in range(1, q):
        if v2 == 1:
            continue
        span12 = {0, 1, v2, 1 ^ v2}
        for v3 in range(1, q):
            if v3 in span12:
                continue
            total += 1
            v4 = 1 ^ v2 ^ v3
            values = [1, v2, v3, v4]
            shifts = [logs[v] for v in values]
            is_bad = circle_gap(shifts, n) <= k
            bad += int(is_bad)
            if not is_bad and witness is None:
                witness = (values, shifts)

    expected_total = (q - 2) * (q - 4)
    union_bound = comb(r, 2) * (2 * k + 1) * q ** (r - 3)
    assert total == expected_total == 840
    assert bad <= union_bound < total
    assert witness is not None

    values, shifts = witness
    assert xor(values) == 0
    for mask in range(1, (1 << r) - 1):
        subset = [values[j] for j in range(r) if mask & (1 << j)]
        assert xor(subset) != 0
        subset_shifts = [shifts[j] for j in range(r) if mask & (1 << j)]
        assert mean_product(word, subset_shifts) == Fraction(-1, n)
    assert mean_product(word, shifts) == 1

    c = Fraction(1, n)
    centered = [Fraction(x) + c for x in word]
    direct = mean_product(centered, shifts)
    formula = 1 + c**r - c * ((1 + c) ** r - 1 - c**r)
    assert direct == formula


def transition_probability(i: int, j: int, a: float) -> float:
    return a * (j == (i + 1) % 3) + (1 - a) / 3


def check_wrapped_expectation_nonreversible() -> None:
    # The cyclic drift makes R(h) genuinely complex and not equal to R(-h).
    # Direct path enumeration therefore audits the h-L sign in formula (7.4).
    length = 6
    a = 2 / 3
    omega = cmath.exp(2j * pi / 3)
    f = [omega**j for j in range(3)]

    for h in range(1, length):
        direct = 0j
        mass = 0.0
        for path in product(range(3), repeat=length):
            probability = 1 / 3
            for i, j in zip(path, path[1:]):
                probability *= transition_probability(i, j, a)
            statistic = sum(
                f[path[x]] * f[path[(x + h) % length]].conjugate()
                for x in range(length)
            ) / length
            direct += probability * statistic
            mass += probability
        assert abs(mass - 1) < 3e-12

        def rlag(t: int) -> complex:
            return a ** abs(t) * omega ** (-t)

        expected = (1 - h / length) * rlag(h) + (h / length) * rlag(h - length)
        wrong_sign = (1 - h / length) * rlag(h) + (h / length) * rlag(length - h)
        assert abs(direct - expected) < 3e-12
        if h not in (length // 2,):
            assert abs(direct - wrong_sign) > 1e-3


def main() -> None:
    check_wiener_khinchin_signs()
    check_trace_triple_exactly()
    check_r4_count_and_moment()
    check_wrapped_expectation_nonreversible()
    print("Independent R-694 hostile audit ledger: PASS")


if __name__ == "__main__":
    main()
