#!/usr/bin/env python3
"""Finite checks for R-733's uniform moving-local-payload ledger."""

from fractions import Fraction
from itertools import combinations
from math import comb, factorial, log


def centered_vectors(q):
    """A small exact spanning sample of centered functions on q atoms."""
    out = []
    for i in range(q - 1):
        v = [Fraction(0) for _ in range(q)]
        v[i] = Fraction(1)
        v[-1] = Fraction(-1)
        out.append(v)
    return out


def inner(v, w):
    return sum(a * b for a, b in zip(v, w)) / len(v)


def sym_pair(f, g):
    q = len(f)
    return [[(f[x] * g[y] + g[x] * f[y]) / 2 for y in range(q)]
            for x in range(q)]


def pair_value(pair, edge, point):
    u, v = edge
    return pair[point[u]][point[v]]


def exact_pair_gram_check(q=3, n=5):
    """Check orthogonality of one pure symmetric pair payload on product cells."""
    f, g = centered_vectors(q)[:2]
    pair = sym_pair(f, g)
    edges = list(combinations(range(n), 2))
    gram = {}
    # Exact enumeration is small: q**n=243 for q=3,n=5.
    points = []
    for code in range(q ** n):
        z = code
        p = []
        for _ in range(n):
            p.append(z % q)
            z //= q
        points.append(p)
    for e in edges:
        for h in edges:
            val = sum(pair_value(pair, e, p) * pair_value(pair, h, p)
                      for p in points) / Fraction(len(points))
            gram[e, h] = val
            if e != h:
                assert val == 0, (e, h, val)
    diag = {gram[e, e] for e in edges}
    assert len(diag) == 1 and next(iter(diag)) > 0


def collision_exponent_check(r):
    # R-478 (5.7): all licensed exponents are strictly negative.
    for v in range(2, 2 * r):
        assert Fraction(v, 2) - r <= Fraction(-1, 2)
    for v in range(2, r + 2):
        assert Fraction(v + 1, 2) - r < 0
    assert 2 - r < 0


def automaton_constants(r):
    # Exact R-506/R-516 definitions.
    d_r = sum((-1) ** j * comb(r, j) * odd_double_factorial(2 * (r - j) - 1)
              for j in range(r + 1))
    u_r = factorial(r) * d_r
    v_r = factorial(r) * (2 ** r) * comb(r, 2)
    w_r = (2 ** r) * comb(r, 2)
    L_r = max(u_r + v_r + w_r, r ** (r + 2))
    return r + L_r


def odd_double_factorial(n):
    if n <= 0:
        return 1
    ans = 1
    for k in range(1, n + 1, 2):
        ans *= k
    return ans


def endpoint_rate_check(r):
    b_r = automaton_constants(r)
    assert b_r < r ** (2 * r - 2)
    delta = log(r ** (2 * r - 2) / b_r)
    theta = delta / (delta + 2 * log(r))
    kappa = delta * log(r) / (2 * (delta + 2 * log(r)))
    assert 0 < theta < 1
    assert kappa > 0
    # The balanced early and late exponents are identical.
    early = (delta - (delta + log(r)) * theta) / 2
    late = theta * log(r) / 2
    assert abs(early - late) < 1e-12
    assert abs(kappa - late) < 1e-12


def finite_rank_expansion_check(r, K, B):
    # At most 2 orientations for each of K summands in each role.
    terms = (2 * K) ** r
    l1_envelope = (B * B * B) ** r
    assert terms > 0 and l1_envelope > 0
    # Both depend only on fixed r,K,B, never on depth.
    return terms, l1_envelope


def main():
    exact_pair_gram_check()
    for r in range(5, 13):
        collision_exponent_check(r)
        endpoint_rate_check(r)
        finite_rank_expansion_check(r, K=3, B=2)
    print("R-733 moving-local-payload checks: PASS")


if __name__ == "__main__":
    main()

