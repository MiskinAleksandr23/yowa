#!/usr/bin/env python3
"""Exact checks for audit_r753_endpoint_energy_transfer.md."""

from collections import Counter
from fractions import Fraction
from itertools import product


def multiplicities(times):
    return Counter(w - u for u in times for w in times)


def check_one_array(time_rows, kernels):
    """Verify the squared array inequality using exact rational arithmetic."""
    assert len(time_rows) == len(kernels) > 0
    rows = len(time_rows)
    n = len(time_rows[0])
    total_k = Fraction(0)
    total_energy_off = 0
    total_profile_sq = Fraction(0)

    for times, kernel in zip(time_rows, kernels):
        assert len(times) == n and len(set(times)) == n
        assert len(kernel) == n and all(len(row) == n for row in kernel)
        mult = multiplicities(times)
        assert mult[0] == n
        energy_off = sum(value * value for gap, value in mult.items() if gap)
        total_energy_off += energy_off

        fibre_sum = Counter()
        raw_sum = Fraction(0)
        for u, w in product(range(n), repeat=2):
            if u == w:
                continue
            value = Fraction(kernel[u][w])
            gap = times[w] - times[u]
            fibre_sum[gap] += value
            raw_sum += value
        total_k += raw_sum / n

        for gap, value in fibre_sum.items():
            mean = value / mult[gap]
            total_profile_sq += mean * mean

    lhs = (total_k / rows) ** 2
    first = Fraction(total_energy_off, rows * n**3)
    second = Fraction(n, rows) * total_profile_sq
    assert lhs <= first * second
    return lhs, first, second


def check_majority_compensation(times, c2):
    """Check the constant rank-one/majority profile and reverse compensation."""
    n = len(times)
    mult = multiplicities(times)
    energy_off = sum(value * value for gap, value in mult.items() if gap)
    occupied = sum(1 for gap in mult if gap)
    pairs = n * (n - 1)
    assert energy_off >= pairs
    assert energy_off * occupied >= pairs * pairs

    beta_sq = Fraction(c2, n)
    endpoint = Fraction(1, n) * pairs * beta_sq
    first = Fraction(energy_off, n**3)
    second = n * occupied * beta_sq * beta_sq
    assert endpoint * endpoint <= first * second
    return endpoint, first * second


def check_r742_normalization():
    for r in range(2, 9):
        theta = Fraction(r**3 - r**2 + r, r**3)
        assert 0 < theta < 1
        for d in range(1, 7):
            n = r**d
            energy_cap = (r**3 - r**2 + r) ** d
            assert Fraction(energy_cap, n**3) == theta**d
            # At endpoint normalization the squared cap acquires the missing N.
            assert Fraction(energy_cap, n**2) == n * theta**d
            assert n * theta**d == Fraction((r**2 - r + 1) ** d, r**d)
            assert Fraction(n * (n - 1), n**2) == Fraction(n - 1, n)


def main():
    # Three distinct finite rows and non-gap-constant rational kernels.
    time_rows = [
        [0, 1, 4, 10, 22],
        [0, 2, 9, 21, 48],
        [0, 3, 13, 31, 70],
    ]
    kernels = []
    for row_index, times in enumerate(time_rows, start=1):
        n = len(times)
        kernels.append(
            [
                [
                    Fraction((row_index + 2 * u - 3 * w), (n + u + w + 1))
                    for w in range(n)
                ]
                for u in range(n)
            ]
        )

    lhs, first, second = check_one_array(time_rows, kernels)
    assert lhs <= first * second

    # Sidon powers of two make every oriented nonzero gap distinct.
    sidon = [0, 1, 3, 7, 15, 31]
    mult = multiplicities(sidon)
    assert all(value == 1 for gap, value in mult.items() if gap)
    endpoint, product_bound = check_majority_compensation(sidon, c2=7)
    assert endpoint * endpoint == product_bound

    # A row with repeated gaps still obeys the sharp reverse compensation.
    endpoint2, product_bound2 = check_majority_compensation(
        [0, 1, 4, 10, 22, 46], c2=5
    )
    assert endpoint2 * endpoint2 <= product_bound2

    check_r742_normalization()
    print("R-753 endpoint energy-transfer audit: PASS")


if __name__ == "__main__":
    main()
