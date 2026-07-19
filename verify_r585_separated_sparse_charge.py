#!/usr/bin/env python3
"""Finite exact ledgers for R-585.

The script checks only polynomial/congruence and finite bridge-count
claims.  Infinite mixing, Borel--Cantelli and end statements are proved in
the report, not inferred from simulation.
"""

from math import exp


def deg(p: int) -> int:
    return p.bit_length() - 1


def pmul(a: int, b: int) -> int:
    out = 0
    while b:
        if b & 1:
            out ^= a
        a <<= 1
        b >>= 1
    return out


def pdivmod(a: int, b: int):
    assert b
    q = 0
    db = deg(b)
    while a and deg(a) >= db:
        s = deg(a) - db
        q ^= 1 << s
        a ^= b << s
    return q, a


def pgcd(a: int, b: int) -> int:
    while b:
        _, r = pdivmod(a, b)
        a, b = b, r
    return a


def pmod(a: int, g: int) -> int:
    return pdivmod(a, g)[1]


def poly(exponents):
    p = 0
    for e in exponents:
        assert e >= 0
        p ^= 1 << e
    return p


def weight(p: int) -> int:
    return p.bit_count()


h = poly([0, 1, 2])
one_plus_u3 = poly([0, 3])
assert pmul(h, poly([0, 1])) == one_plus_u3


# Sparse pairs, exact gcd, tail gcd and gap ledgers.
rows = []
for k in range(1, 8):
    A = 3 * (4**k) + 1
    even = poly([0, A, 2 * A])
    odd = poly([0, A, 2 * A + 3])
    assert weight(even) == weight(odd) == 3
    assert pmod(even, h) == pmod(odd, h) == 0
    assert pgcd(even, odd) == h
    assert min(A, A) >= A
    assert min(A, A + 3) >= A
    assert pmul(even, poly([0, A])) == poly([0, 3 * A])
    rows.extend([even, odd])

for start in range(len(rows)):
    g = rows[start]
    for p in rows[start + 1 :]:
        g = pgcd(g, p)
    # A final incomplete finite sample need not contain the next complete
    # pair.  Every sampled tail which does contain one must have gcd h.
    if start <= len(rows) - 2 and start < 2 * 7 - 2:
        pair_after = ((start + 1) // 2) * 2
        if pair_after + 1 < len(rows):
            assert g == h


# Wired telescoping identity h(1+u) sum_{q<K}u^{3q}=1+u^{3K}.
for K in range(1, 30):
    geometric = poly([3 * q for q in range(K)])
    lhs = pmul(pmul(h, poly([0, 1])), geometric)
    assert lhs == poly([0, 3 * K])


# Congruence lifting, including a repeated-root sample g=h^4.  Since
# h^4 | 1+u^12, exponent lifts modulo 12 have identical residues.
g_rep = pmul(pmul(h, h), pmul(h, h))
assert pmod(poly([0, 12]), g_rep) == 0
base = [0, 1, 2]
for ks in [(0, 3, 7), (9, 1, 13), (20, 8, 2)]:
    lifted = [a + 12 * k for a, k in zip(base, ks)]
    assert pmod(poly(base), g_rep) == pmod(poly(lifted), g_rep)


# A general congruence ledger for several small g and a found binomial
# period M.  Exhaust finite exponent lifts modulo M.
for g in [h, pmul(h, h), poly([0, 1, 3]), poly([0, 2, 5])]:
    M = None
    for m in range(1, 400):
        if pmod(poly([0, m]), g) == 0:
            M = m
            break
    assert M is not None
    for a in range(3 * M):
        assert pmod(1 << a, g) == pmod(1 << (a + M), g)


# Bridge count and summability schedule.  For support {0,A,B}, bases with
# t+A<-R<t+B give at least (B-A)-2R-2 admissible all-outside bridges; the
# opposite split gives the analogous A bound.
for R in [0, 1, 5, 20, 100]:
    failure_sum = 0.0
    for k in range(5, 18):
        A = 3 * (4**k) + 1
        B = 2 * A + 3
        N = min(A, B - A) - 2 * R - 2
        assert N > 0
        p = 2 ** (-k - 3)
        assert p * N >= (3 / 8) * (2**k) - 1
        failure_sum += exp(-p * N)
    assert failure_sum < 0.2


print("R-585 separated sparse-charge ledgers: PASS")
