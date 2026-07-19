#!/usr/bin/env python3
"""Independent exact-arithmetic audit of the raw counts used in R-539.

This deliberately avoids R-539's inclusion--exclusion formula for the
all-small class.  It computes exponential generating-function coefficients
by truncated rational polynomial multiplication.
"""

from fractions import Fraction
from math import comb, factorial


def mul(a, b, n):
    c = [Fraction(0) for _ in range(n + 1)]
    for i, x in enumerate(a):
        if not x:
            continue
        for j, y in enumerate(b[: n + 1 - i]):
            if y:
                c[i + j] += x * y
    return c


def power(a, k, n):
    out = [Fraction(0) for _ in range(n + 1)]
    out[0] = 1
    for _ in range(k):
        out = mul(out, a, n)
    return out


def interval_series(lo, hi, n):
    a = [Fraction(0) for _ in range(n + 1)]
    for k in range(lo, min(hi, n) + 1):
        a[k] = Fraction(1, factorial(k))
    return a


def independent_counts(r, e):
    n = 2 * r + e
    positive = interval_series(1, n, n)
    at_least_two = interval_series(2, n, n)
    heavy = interval_series(r, n, n)

    a = factorial(n) * power(at_least_two, r, n)[n]
    h = r * factorial(n) * mul(heavy, power(positive, r - 1, n), n)[n]
    p = comb(r, 2) * factorial(n) * power(heavy, 2, n)[n]
    assert a.denominator == h.denominator == p.denominator == 1
    return int(a), int(h), int(p), r


def main():
    failures = []
    for r in range(4, 30):
        for e in range(r - 3):
            n = 2 * r + e
            total = sum(independent_counts(r, e))
            if total >= r ** (n - 2):
                failures.append((r, e))
    expected = [(4, 0), (5, 0), (5, 1), (6, 1), (6, 2)] + [
        (r, r - 4) for r in range(7, 14)
    ]
    assert failures == expected

    endpoint = []
    for r in range(4, 30):
        total = sum(independent_counts(r, r - 3))
        if total < r ** (3 * r - 5):
            endpoint.append(r)
    assert endpoint == list(range(16, 30))

    assert sum(independent_counts(13, 9)) == 5_933_533_173_631_176_823_167_258_244_645_493_773
    assert sum(independent_counts(14, 10)) == 162_615_245_012_532_003_973_670_208_419_576_193_049_574
    assert sum(independent_counts(16, 13)) == 5_865_792_427_011_498_458_676_208_859_812_247_035_722_810_848_567_056
    print("R-544 independent EGF count audit passed")


if __name__ == "__main__":
    main()
