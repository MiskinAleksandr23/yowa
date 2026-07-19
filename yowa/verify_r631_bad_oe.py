#!/usr/bin/env python3
"""Finite checks for the bad Dye-coordinate representation in R-631.

The fair binary shift convention is (Sx)_j=x_{j+1}.  The full-group
involution A swaps B={x_0=0,x_1=1} with S B and is written
A x=S^{a(x)}x.  For g=A tau_0 A, the only non-shift part is one bit flip,
while the residual shift d has the distribution checked below.
"""

from collections import Counter
from fractions import Fraction
from itertools import product


SITES = tuple(range(-2, 3))


def exponent(bits):
    """The exponent a in A x=S^{a(x)}x."""
    if bits[0] == 0 and bits[1] == 1:
        return 1
    if bits[-1] == 0 and bits[0] == 1:
        return -1
    return 0


def displacement(bits):
    """Return d=a(x)+a(tau_0 A x) for g=A tau_0 A."""
    a = exponent(bits)

    def z(j):
        value = bits[j + a]
        return 1 - value if j == 0 else value

    local_z = {-1: z(-1), 0: z(0), 1: z(1)}
    b = exponent(local_z)
    return a + b


def exact_distribution():
    counts = Counter()
    for word in product((0, 1), repeat=len(SITES)):
        bits = dict(zip(SITES, word))
        counts[displacement(bits)] += 1
    total = 2 ** len(SITES)
    return {d: Fraction(counts[d], total) for d in sorted(counts)}


def exact_remote_local_mismatch():
    """For n>4, d(S^{-n}x) and (x_j)_{|j|<=2} are independent."""
    bad = 0
    total = 0
    for remote_word in product((0, 1), repeat=len(SITES)):
        remote = dict(zip(SITES, remote_word))
        d = displacement(remote)
        for local_word in product((0, 1), repeat=len(SITES)):
            local = dict(zip(SITES, local_word))
            bad += local[0] != local[d]
            total += 1
    return Fraction(bad, total)


def main():
    distribution = exact_distribution()
    expected = {
        -2: Fraction(1, 8),
        -1: Fraction(1, 4),
        0: Fraction(1, 4),
        1: Fraction(1, 4),
        2: Fraction(1, 8),
    }
    assert distribution == expected
    mismatch = exact_remote_local_mismatch()
    assert mismatch == Fraction(3, 8)
    print("d distribution:", distribution)
    print("remote/local coordinate mismatch:", mismatch)
    print("unitary squared L2 displacement of the coordinate sign:", 4 * mismatch)
    print("heat-bath squared L2 displacement:", mismatch)


if __name__ == "__main__":
    main()
