#!/usr/bin/env python3
"""Exact checks for R-584 sparse decimation renormalization.

All combinatorial and polygon computations are rational/integer.  The
analytic Haar and renewal arguments are proved in the report.
"""

from fractions import Fraction
from itertools import product


def pmul(a: int, b: int) -> int:
    out = 0
    while b:
        if b & 1:
            out ^= a
        a <<= 1
        b >>= 1
    return out


def psub(a: int, scale: int) -> int:
    assert scale >= 1
    out = 0
    k = 0
    while a:
        if a & 1:
            out |= 1 << (scale * k)
        a >>= 1
        k += 1
    return out


def psupport(a: int):
    return tuple(k for k in range(a.bit_length()) if (a >> k) & 1)


def pdivmod(a: int, b: int):
    q = 0
    while a and a.bit_length() >= b.bit_length():
        d = a.bit_length() - b.bit_length()
        q ^= 1 << d
        a ^= b << d
    return q, a


def check_polynomials():
    h = 0b111
    assert psub(h, 2) == pmul(h, h)
    q5, rem = pdivmod(psub(h, 5), h)
    assert rem == 0
    assert psupport(q5) == (0, 1, 3, 4, 5, 7, 8)
    assert pmul(h, 0b11) == (1 | (1 << 3))

    # The false scalar closure audit in (5.17).
    one_plus_u = 0b11
    pulled = pmul(psub(h, 2), psub(one_plus_u, 2))
    quotient, rem = pdivmod(pulled, h)
    assert rem == 0
    assert quotient == pmul(h, psub(one_plus_u, 2))
    assert len(psupport(quotient)) == 4


def char_from_support(x, support):
    ans = 1
    for k in support:
        ans *= x[k]
    return ans


def check_signed_pullback():
    # A deterministic bi-infinite sample stored on a sufficiently large box.
    x = {k: (1 if ((k * k + 3 * k + 7) % 11) < 5 else -1)
         for k in range(-100, 101)}
    p = {-2, 0, 3, 5}
    for L in (-7, -3, 2, 6):
        lhs = char_from_support({k: x[L * k] for k in p}, p)
        rhs = char_from_support(x, {L * k for k in p})
        assert lhs == rhs
    # h(u^{-L}) is a monomial translate of h(u^L).
    for L in (1, 2, 5, 13):
        assert {-2 * L, -L, 0} == {k - 2 * L for k in (0, L, 2 * L)}


def rotations(w):
    n = len(w)
    return [tuple(w[(i + k) % n] for i in range(n)) for k in range(n)]


def canon(w):
    return min(rotations(tuple(w)))


def decimate_word(w, a):
    n = len(w)
    return tuple(w[(a * i) % n] for i in range(n))


def check_ordinary_vs_cesaro_cycle():
    w0 = canon((0, 0, 0, 0, 0, 1, 1))
    w1 = canon(decimate_word(w0, 2))
    w2 = canon(decimate_word(w1, 2))
    w3 = canon(decimate_word(w2, 2))
    assert len({w0, w1, w2}) == 3
    assert w3 == w0
    assert w1 == (0, 0, 0, 1, 0, 0, 1)
    assert w2 == (0, 0, 0, 0, 1, 0, 1)

    # Abstract signed-measure telescoping on the three cycle.
    e = [(Fraction(1), Fraction(0), Fraction(0)),
         (Fraction(0), Fraction(1), Fraction(0)),
         (Fraction(0), Fraction(0), Fraction(1))]

    def F(v):
        return (v[2], v[0], v[1])

    for M in range(1, 20):
        seq = [e[n % 3] for n in range(M + 1)]
        avg = tuple(sum(seq[n][j] for n in range(M)) / M for j in range(3))
        lhs = tuple(F(avg)[j] - avg[j] for j in range(3))
        rhs = tuple((seq[M][j] - seq[0][j]) / M for j in range(3))
        assert lhs == rhs


def check_periodic_xor():
    states = list(product((-1, 1), repeat=2))

    def X(state, n):
        a, b = state
        return (a, b, a * b)[n % 3]

    # Stationary law: the shift permutes the four initial states.
    shifted = {(X(s, 1), X(s, 2)) for s in states}
    assert shifted == set(states)

    for s in states:
        for n in range(-8, 9):
            assert X(s, n) * X(s, n + 1) * X(s, n + 2) == 1
            assert X(s, n + 3) == X(s, n)

    def mean(fn):
        return Fraction(sum(fn(s) for s in states), len(states))

    assert mean(lambda s: X(s, 0)) == 0
    assert mean(lambda s: X(s, 0) * X(s, 1)) == 0
    assert mean(lambda s: X(s, 0) * X(s, 2)) == 0
    assert mean(lambda s: X(s, 0) * X(s, 3)) == 1
    assert mean(lambda s: X(s, 0) * X(s, 1) * X(s, 2)) == 1

    # D_2 and D_5 preserve every finite-dimensional distribution.
    tests = [(-4, -1, 0, 2, 7), (0, 1, 2), (-3, 3, 6)]
    for a in (2, 5):
        for idx in tests:
            before = sorted(tuple(X(s, n) for n in idx) for s in states)
            after = sorted(tuple(X(s, a * n) for n in idx) for s in states)
            assert before == after


def clip_polygon(poly, A, B, C):
    """Clip a rational polygon by A*x+B*y <= C."""
    out = []
    for P, Q in zip(poly, poly[1:] + poly[:1]):
        pval = A * P[0] + B * P[1] - C
        qval = A * Q[0] + B * Q[1] - C
        pin, qin = pval <= 0, qval <= 0
        if pin:
            out.append(P)
        if pin != qin:
            den = pval - qval
            theta = pval / den
            out.append((P[0] + theta * (Q[0] - P[0]),
                        P[1] + theta * (Q[1] - P[1])))
    return out


def polygon_area(poly):
    if not poly:
        return Fraction(0)
    s = Fraction(0)
    for P, Q in zip(poly, poly[1:] + poly[:1]):
        s += P[0] * Q[1] - P[1] * Q[0]
    return abs(s) / 2


def carry_area(c1, c2):
    poly = [(Fraction(0), Fraction(0)),
            (Fraction(1), Fraction(0)),
            (Fraction(1), Fraction(1)),
            (Fraction(0), Fraction(1))]
    # c1 <= s+r <= c1+1; c2 <= s+2r <= c2+1.
    for A, B, C in ((1, 1, Fraction(c1 + 1)),
                    (-1, -1, Fraction(-c1)),
                    (1, 2, Fraction(c2 + 1)),
                    (-1, -2, Fraction(-c2))):
        poly = clip_polygon(poly, Fraction(A), Fraction(B), C)
    return polygon_area(poly)


def check_affine_carry_model():
    plus = {2, 5, 6, 7}
    eps = [1 if j in plus else -1 for j in range(8)]
    assert sum(eps) == 0

    data = {}
    total = Fraction(0)
    for c1 in (0, 1):
        for c2 in (0, 1, 2):
            area = carry_area(c1, c2)
            disc = Fraction(sum(
                eps[J] * eps[(J + K + c1) % 8]
                * eps[(J + 2 * K + c2) % 8]
                for J in range(8) for K in range(8)), 64)
            if area:
                data[(c1, c2)] = (area, disc)
                total += area * disc

    assert data == {
        (0, 0): (Fraction(1, 4), Fraction(1, 4)),
        (0, 1): (Fraction(1, 4), Fraction(0)),
        (1, 1): (Fraction(1, 4), Fraction(0)),
        (1, 2): (Fraction(1, 4), Fraction(1, 4)),
    }
    assert total == Fraction(1, 8)

    # Finite-group audit of the Haar pair-map statement: when det=m-n is
    # nonzero mod prime q, every output pair has exactly one preimage.
    q = 17
    for n, m in ((0, 1), (-3, 5), (2, 9)):
        assert (m - n) % q
        counts = {(y, z): 0 for y in range(q) for z in range(q)}
        for x in range(q):
            for t in range(q):
                counts[((x + n * t) % q, (x + m * t) % q)] += 1
        assert set(counts.values()) == {1}


def check_local_hard_gap_identity():
    # In F_2 supports, h + u*h = 1+u^3, corresponding to Y_nY_(n+1).
    h_support = {0, 1, 2}
    shifted = {1, 2, 3}
    assert h_support.symmetric_difference(shifted) == {0, 3}

    # Positivity table for E Y=E Z=rho and E YZ=0.
    # Probabilities are (1 +/- 2rho)/4 and 1/4, so rho is in [-1/2,1/2].
    for rho in (Fraction(-1, 2), Fraction(-1, 3), Fraction(0),
                Fraction(2, 5), Fraction(1, 2)):
        probs = ((1 + 2 * rho) / 4, Fraction(1, 4),
                 Fraction(1, 4), (1 - 2 * rho) / 4)
        assert all(p >= 0 for p in probs)
        assert sum(probs) == 1


def main():
    check_polynomials()
    check_signed_pullback()
    check_ordinary_vs_cesaro_cycle()
    check_periodic_xor()
    check_affine_carry_model()
    check_local_hard_gap_identity()
    print("R-584 sparse-decimation checks: PASS")


if __name__ == "__main__":
    main()

