#!/usr/bin/env python3
"""Exact independent checks for the R-587 audit of R-585."""

from fractions import Fraction
from math import comb, gcd


def poly(exponents):
    out = 0
    for e in exponents:
        assert e >= 0
        out ^= 1 << e
    return out


def pmul(a, b):
    out = 0
    while b:
        if b & 1:
            out ^= a
        a <<= 1
        b >>= 1
    return out


def pdivmod(a, b):
    q = 0
    while a and a.bit_length() >= b.bit_length():
        d = a.bit_length() - b.bit_length()
        q ^= 1 << d
        a ^= b << d
    return q, a


def pgcd(a, b):
    while b:
        a, b = b, pdivmod(a, b)[1]
    return a


def weight(a):
    return a.bit_count()


h = poly([0, 1, 2])


def check_tail_gcd():
    rows = []
    for k in range(1, 7):
        A = 3 * 4**k + 1
        E = poly([0, A, 2 * A])
        O = poly([0, A, 2 * A + 3])
        assert A % 3 == 1
        assert weight(E) == weight(O) == 3
        assert pdivmod(E, h)[1] == pdivmod(O, h)[1] == 0
        assert E ^ O == (poly([0, 3]) << (2 * A))
        assert pgcd(E, O) == h
        rows.extend((E, O))

    # Every finite proxy tail containing a later full pair already has gcd h.
    for start in range(len(rows) - 2):
        g = rows[start]
        for row in rows[start + 1:]:
            g = pgcd(g, row)
        assert g == h


# F_4 = F_2[alpha]/(alpha^2+alpha+1), represented by two bits.
def f4mul(a, b):
    a0, a1 = a & 1, (a >> 1) & 1
    b0, b1 = b & 1, (b >> 1) & 1
    c0 = a0 & b0
    c1 = (a0 & b1) ^ (a1 & b0)
    c2 = a1 & b1
    return (c0 ^ c2) | ((c1 ^ c2) << 1)


def f4pow(a, n):
    assert a or n >= 0
    if n < 0:
        a = f4pow(a, 2)  # inverse in F_4^*, whose order is three
        n = -n
    out = 1
    while n:
        if n & 1:
            out = f4mul(out, a)
        a = f4mul(a, a)
        n >>= 1
    return out


def smul(a, b, e=4):
    out = [0] * e
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            if i + j < e:
                out[i + j] ^= f4mul(x, y)
    return out


def sinv(a, e=4):
    assert a[0]
    b = [0] * e
    b[0] = f4pow(a[0], -1)
    for n in range(1, e):
        s = 0
        for i in range(1, n + 1):
            s ^= f4mul(a[i], b[n - i])
        b[n] = f4mul(b[0], s)
    assert smul(a, b, e) == [1] + [0] * (e - 1)
    return b


def spow(a, n, e=4):
    if n < 0:
        return spow(sinv(a, e), -n, e)
    out = [1] + [0] * (e - 1)
    while n:
        if n & 1:
            out = smul(out, a, e)
        a = smul(a, a, e)
        n >>= 1
    return out


def generalized_binom(n, j):
    if j == 0:
        return 1
    num = 1
    for i in range(j):
        num *= n - i
    den = 1
    for i in range(1, j + 1):
        den *= i
    return num // den


def check_hasse_period():
    # h^4 divides 1+u^12.
    h4 = pmul(pmul(h, h), pmul(h, h))
    assert pdivmod(poly([0, 12]), h4)[1] == 0

    for alpha in (2, 3):  # the two primitive cubic roots in F_4
        u = [alpha, 1, 0, 0]  # alpha + epsilon
        assert spow(u, 12) == [1, 0, 0, 0]
        for n in range(-25, 26):
            series = spow(u, n)
            expected = [
                f4pow(alpha, n - j) if generalized_binom(n, j) & 1 else 0
                for j in range(4)
            ]
            assert series == expected
            for k in range(-3, 4):
                assert spow(u, n + 12 * k) == series


def exact_bridge_count(A, B, R):
    count = 0
    for t in range(-B - R - 3, R + 3):
        pts = (t, t + A, t + B)
        if (all(abs(x) > R for x in pts)
                and min(pts) < -R and max(pts) > R):
            count += 1
    return count


def check_bridges():
    for R in (0, 1, 7, 50):
        for k in range(3, 8):
            A = 3 * 4**k + 1
            for B in (2 * A, 2 * A + 3):
                exact = max(0, A - 2 * R - 1) + max(0, B - A - 2 * R - 1)
                assert exact_bridge_count(A, B, R) == exact
                assert exact >= min(A, B - A) - 2 * R - 2


def check_wired_and_sparse_backbone():
    for C in (1, 3, 11):
        a = 6 * C + 1
        b = a + 6
        assert gcd(a, b) == 1
        Ha = poly([0, a, 2 * a])
        Hb = poly([0, b, 2 * b])
        assert Ha == poly([0, a, 2 * a])
        assert pdivmod(Ha, h)[1] == pdivmod(Hb, h)[1] == 0
        assert weight(Ha) == weight(Hb) == 3
        assert pmul(Ha, poly([0, a])) == poly([0, 3 * a])
        for K in range(1, 9):
            geom = poly([3 * a * q for q in range(K)])
            assert pmul(pmul(Ha, poly([0, a])), geom) == poly([0, 3 * a * K])

    # Explicit Bezout word 3*13-2*19=1 and its bounded partial sums.
    steps = [13, 13, 13, -19, -19]
    x = 0
    partial = [0]
    for s in steps:
        x += s
        partial.append(x)
    assert x == 1 and max(partial) - min(partial) == 39


def check_paired_trinomials():
    for k in range(1, 7):
        A = 3 * 4**k + 1
        P = poly([0, A, 2 * A + 3])
        Q = poly([0, A + 3, 3 * A + 2])
        L = 4 * A + 2
        assert weight(P) == weight(Q) == 3
        assert pdivmod(P, h)[1] == pdivmod(Q, h)[1] == 0
        assert P ^ (Q << A) == poly([0, L])
        assert L % 6 == 0
        assert min(A, A + 3, 2 * A - 1) >= A

    # R-585 schedule: exact isolation and subcritical induced-bond ledgers.
    sum_p_one_type = sum((Fraction(1, 2 ** (k + 3)) for k in range(1, 80)),
                         Fraction(0))
    assert sum_p_one_type < Fraction(1, 8)
    assert Fraction(1, 8) - sum_p_one_type < Fraction(1, 2**80)
    incident_sum = 6 * Fraction(1, 8)  # two raw trinomial types per level
    assert incident_sum == Fraction(3, 4)
    # Union bound already gives isolation probability at least 1/4.
    assert 1 - incident_sum == Fraction(1, 4)

    sum_r = sum((Fraction(1, 2 ** (2 * k + 6)) for k in range(1, 80)),
                Fraction(0))
    assert Fraction(1, 192) - sum_r < Fraction(1, 2**160)
    assert sum_r < Fraction(1, 192)
    assert 2 * Fraction(1, 192) == Fraction(1, 96)


def check_incidence_cut_model():
    # Finite exact model of the corrected incidence-node cut: local h rows,
    # delete an interval and every incident row node, retain one all-outside
    # bridge.  Its two outer rays become one incidence component.
    N, R = 40, 5
    physical = list(range(-N, N + 1))
    rows = {}
    for t in range(-N, N - 1):
        supp = (t, t + 1, t + 2)
        rows[("h", t)] = supp
    rows[("bridge", 0)] = (-R - 5, -R - 4, R + 5)

    deleted_v = {v for v in physical if abs(v) <= R}
    deleted_e = {e for e, supp in rows.items() if set(supp) & deleted_v}
    adjacency = {v: set() for v in physical if v not in deleted_v}
    for e, supp in rows.items():
        if e in deleted_e or not all(v in adjacency for v in supp):
            continue
        adjacency[e] = set(supp)
        for v in supp:
            adjacency[v].add(e)

    start = -N
    seen = {start}
    stack = [start]
    while stack:
        v = stack.pop()
        for z in adjacency[v]:
            if z not in seen:
                seen.add(z)
                stack.append(z)
    assert N in seen
    assert all(v in seen for v in physical if v not in deleted_v)


def main():
    check_tail_gcd()
    check_hasse_period()
    check_bridges()
    check_wired_and_sparse_backbone()
    check_paired_trinomials()
    check_incidence_cut_model()
    print("R-587 separated-charge audit checks: PASS")


if __name__ == "__main__":
    main()
