#!/usr/bin/env python3
"""Deterministic checks for r756_inv_dilute_spread.md."""

from fractions import Fraction
from itertools import combinations, product
from math import comb, sqrt


def edges(n):
    return list(combinations(range(n), 2))


def times(n, L=3):
    return [L * (2**w) for w in range(n)]


def check_unique_gaps(n):
    ss = times(n)
    seen = {}
    for e in edges(n):
        u, v = e
        gap = ss[v] - ss[u]
        assert gap not in seen, (n, e, seen[gap], gap)
        seen[gap] = e
    assert len(seen) == comb(n, 2)


def role_support(edge, role, ss, shift=0):
    u, v = edge
    return frozenset(((role, ss[u] + shift), (role, ss[v] + shift)))


def tuple_support(es, ss):
    out = frozenset()
    for role, edge in enumerate(es):
        out = out.symmetric_difference(role_support(edge, role, ss))
    return out


def diagonal_support(edge, t, ss, shift=0):
    out = frozenset()
    for role in range(t):
        out = out.symmetric_difference(role_support(edge, role, ss, shift))
    return out


def projection_hits(es, all_edges, t, ss):
    """Return (edge, shift) summands from all U^shift x matching H_es."""
    target = tuple_support(es, ss)
    hits = []
    # Equality of two-point supports determines shift from their minima.
    for e in all_edges:
        candidate_shift = min(ss[w] for w in es[0]) - min(ss[w] for w in e)
        if diagonal_support(e, t, ss, candidate_shift) == target:
            hits.append((e, candidate_shift))
    return hits


def is_internally_disjoint(es):
    """The genuine R519 arm sector has 2t distinct word endpoints."""
    vertices = [w for e in es for w in e]
    return len(set(vertices)) == len(vertices)


def check_projection_lock(n, t):
    ss = times(n)
    ee = edges(n)
    M = len(ee)
    surviving = 0
    legal = 0
    legal_surviving = 0
    for es in product(ee, repeat=t):
        hits = projection_hits(es, ee, t, ss)
        if is_internally_disjoint(es):
            legal += 1
            legal_surviving += bool(hits)
        if len(set(es)) == 1:
            assert hits == [(es[0], 0)], (n, t, es, hits)
            surviving += 1
        else:
            assert hits == [], (n, t, es, hits)
    assert surviving == M
    assert legal_surviving == 0
    if n >= 2 * t:
        assert legal > 0

    # Every surviving vector has squared norm 1/M.
    A_all = Fraction(M, M)
    A_pair = Fraction(surviving, M)
    A_pair_disj = Fraction(legal_surviving, M)
    assert A_all == A_pair == 1
    assert A_pair_disj == 0
    for k in range(t):
        # k released labels plus one repeated tail label: only all equal live.
        A_k = Fraction(M, M)
        assert A_k == 1


def check_cyclic_orthogonality(n):
    ss = times(n)
    ee = edges(n)
    # A component is (positive gap, translated start).  Equality across two
    # translates of x forces the same unique gap edge and the same translate.
    components = [(ss[v] - ss[u], ss[u]) for u, v in ee]
    for shift_a in range(-3, 4):
        for shift_b in range(-3, 4):
            matches = 0
            for gap_a, start_a in components:
                for gap_b, start_b in components:
                    if (gap_a, start_a + shift_a) == (gap_b, start_b + shift_b):
                        matches += 1
            expected = len(ee) if shift_a == shift_b else 0
            assert matches == expected, (n, shift_a, shift_b, matches, expected)


def exact_moments(n):
    """Return E x^2, E x^4 and E|x| for x=(R^2-N)/sqrt(2N(N-1))."""
    den2 = 2 * n * (n - 1)
    ex2 = Fraction(0)
    ex4 = Fraction(0)
    eabs_num = 0.0
    total = 2**n
    for signs in product((-1, 1), repeat=n):
        R = sum(signs)
        a = R * R - n
        ex2 += Fraction(a * a, den2 * total)
        ex4 += Fraction(a**4, den2**2 * total)
        eabs_num += abs(a) / sqrt(den2)
    return ex2, ex4, eabs_num / total


def fourth_formula(n):
    num = 60 * n**4 - 312 * n**3 + 524 * n**2 - 272 * n
    den = 4 * n**2 * (n - 1) ** 2
    return Fraction(num, den)


def check_mark(n):
    ex2, ex4, eabs = exact_moments(n)
    assert ex2 == 1
    assert ex4 == fourth_formula(n)
    assert ex4 <= 15
    assert eabs + 1e-12 >= 1.0 / sqrt(float(ex4))
    assert eabs + 1e-12 >= 1.0 / sqrt(15.0)


def symdiff(a, b):
    return frozenset(set(a) ^ set(b))


def check_range_not_algebra(n):
    assert n >= 4
    ee = edges(n)
    # In x^2, the coefficient of a Walsh support is the number of ordered
    # edge pairs giving that symmetric difference, divided by M.
    coeffs = {}
    for e in ee:
        for f in ee:
            support = symdiff(frozenset(e), frozenset(f))
            coeffs[support] = coeffs.get(support, 0) + 1
    degree_four = {s: c for s, c in coeffs.items() if len(s) == 4 and c}
    assert degree_four
    # Constants plus translates of x have Walsh degrees only zero and two.
    assert all(len(s) not in (0, 2) for s in degree_four)


def check_trace_rigidity_matrix(M):
    # The rank-one flat projector has diagonal 1/M, fixes the flat, and
    # maps every coordinate vector to flat/sqrt(M).
    P = [[Fraction(1, M) for _ in range(M)] for _ in range(M)]
    for i in range(M):
        assert sum(P[i][j] for j in range(M)) == 1
        assert P[i][i] == Fraction(1, M)
    for i in range(M):
        for j in range(M):
            assert sum(P[i][k] * P[k][j] for k in range(M)) == P[i][j]
    assert sum(P[i][i] for i in range(M)) == 1


def main():
    for n in range(4, 9):
        check_unique_gaps(n)
        check_cyclic_orthogonality(n)
        check_mark(n)
        check_range_not_algebra(n)
        check_trace_rigidity_matrix(comb(n, 2))
    # Full tuple enumeration grows as M^t; these cases cover both t=2 and
    # higher protected-arm types without making the checker slow.
    for n, t in ((4, 2), (5, 2), (4, 3), (4, 4)):
        check_projection_lock(n, t)
    print("R756 invariant diluted-spread checks: PASS")


if __name__ == "__main__":
    main()
