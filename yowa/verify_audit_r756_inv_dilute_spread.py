#!/usr/bin/env python3
"""Independent exact checks for the corrected R-756 snapshot.

This certifies only the finite Walsh/spectral identities and the stated
firewalls.  It does not certify the open graph-origin multiplicity lemma.
"""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import comb
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r756_inv_dilute_spread.md"
PRIMARY_CHECKER = ROOT / "verify_r756_inv_dilute_spread.py"

FROZEN = {
    PRIMARY:
        "bf108e04dbad860cf0494c66e209419d4aa6dd1aae6687ba8d75daccbde82660",
    PRIMARY_CHECKER:
        "40d8ab05d65828dae5a523a80695d70346b6f1cec479580a12f72743279a9f5e",
}


def check_frozen_scope():
    for path, expected in FROZEN.items():
        assert sha256(path.read_bytes()).hexdigest() == expected, path.name

    text = PRIMARY.read_text(encoding="utf-8")
    required = (
        "unrestricted, collision-permitting tuple",
        "A_pair^disj=0",
        "not itself a positive protected R-519 coefficient",
        "projected surviving role tuples are collision-only",
        "not a Markov/conditional-expectation operator",
        "changes with the address catalogue",
        "one fixed inherited bounded mark",
        "This statement remains open",
        "No proof or counterexample for multiple mixing is claimed",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        r"R-756[^.\n]{0,160}(?:counterexample to multiple mixing|settles multiple mixing)",
        r"A_pair=1[^.\n]{0,180}(?:genuine|legal|internally-disjoint) R-519",
        r"(?:psi|mark)[^.\n]{0,160}(?:fixed inherited|all-depth inherited)",
        r"G_inv-dilute-spread[^.\n]{0,100}(?:PROVED|CLOSED YES)",
    )
    for pattern in forbidden:
        assert re.search(pattern, text, re.IGNORECASE) is None, pattern


def address_times(n, scale):
    return tuple(scale * 2**w for w in range(n))


def edges(n):
    return tuple(combinations(range(n), 2))


def check_signed_gap_channels():
    for n in range(4, 13):
        for scale in (1, 3, 17):
            ss = address_times(n, scale)
            positive = {}
            for u, v in edges(n):
                gap = ss[v] - ss[u]
                assert gap > 0
                assert gap not in positive
                positive[gap] = (u, v)
                # The valuation/odd-part reconstruction used in the proof.
                reduced = gap // scale
                valuation = 0
                while reduced % 2 == 0:
                    valuation += 1
                    reduced //= 2
                assert valuation == u
                assert reduced == 2 ** (v - u) - 1
            signed = list(positive) + [-gap for gap in positive]
            assert len(signed) == len(set(signed)) == 2 * comb(n, 2)

            # A gap channel is (positive gap, translated start).  Equality
            # across bilateral translates forces the same translate.
            channels = tuple((ss[v] - ss[u], ss[u]) for u, v in edges(n))
            for a in range(-5, 6):
                for b in range(-5, 6):
                    matches = sum(
                        (ga, na + a) == (gb, nb + b)
                        for ga, na in channels
                        for gb, nb in channels
                    )
                    assert matches == (len(channels) if a == b else 0)


def tuple_support(edge_tuple, ss):
    return frozenset(
        (role, ss[word])
        for role, edge in enumerate(edge_tuple)
        for word in edge
    )


def orbit_support(edge, roles, ss, shift):
    return frozenset(
        (role, ss[word] + shift)
        for role in range(roles)
        for word in edge
    )


def orbit_matches(edge_tuple, catalogue, ss):
    target = tuple_support(edge_tuple, ss)
    # If a match exists, its shift is forced by the minimum on colour zero.
    target_start = min(time for role, time in target if role == 0)
    hits = []
    for edge in catalogue:
        source_start = min(ss[word] for word in edge)
        shift = target_start - source_start
        if orbit_support(edge, len(edge_tuple), ss, shift) == target:
            hits.append((edge, shift))
    return hits


def internally_disjoint(edge_tuple):
    endpoints = tuple(word for edge in edge_tuple for word in edge)
    return len(set(endpoints)) == len(endpoints)


def check_projection_and_legal_sector():
    cases = ((4, 2), (5, 2), (4, 3), (4, 4))
    for n, roles in cases:
        ss = address_times(n, 5)
        catalogue = edges(n)
        unrestricted_survivors = 0
        legal_survivors = 0
        legal_count = 0
        for edge_tuple in product(catalogue, repeat=roles):
            hits = orbit_matches(edge_tuple, catalogue, ss)
            all_equal = len(set(edge_tuple)) == 1
            assert hits == ([(edge_tuple[0], 0)] if all_equal else [])
            unrestricted_survivors += bool(hits)
            if internally_disjoint(edge_tuple):
                legal_count += 1
                legal_survivors += bool(hits)

        m = len(catalogue)
        assert unrestricted_survivors == m
        assert Fraction(unrestricted_survivors, m) == 1
        assert legal_survivors == 0
        if n >= 2 * roles:
            assert legal_count > 0

        # Every partial diagonal release has M surviving labels, each with
        # projected squared norm 1/M.
        for released in range(roles):
            survivors = 0
            for prefix in product(catalogue, repeat=released):
                for tail in catalogue:
                    edge_tuple = prefix + (tail,) * (roles - released)
                    survivors += bool(orbit_matches(edge_tuple, catalogue, ss))
            assert Fraction(survivors, m) == 1


def check_trace_rigidity_and_normalization():
    # Flat rank-one projector: exact equality case of Proposition 1.1.
    for m in range(2, 31):
        matrix = tuple(tuple(Fraction(1, m) for _ in range(m))
                       for _ in range(m))
        for i in range(m):
            assert matrix[i][i] == Fraction(1, m)
            assert sum(matrix[i]) == 1
            for j in range(m):
                assert sum(matrix[i][k] * matrix[k][j]
                           for k in range(m)) == matrix[i][j]
        assert sum(matrix[i][i] for i in range(m)) == 1

    # Use square M so every sqrt(M) normalization is exact rational data.
    for sqrt_m in range(2, 10):
        m = sqrt_m * sqrt_m
        for roles in range(2, 8):
            masses = [Fraction(1) for _ in range(roles)]
            q = [masses[k] / sqrt_m**k for k in range(roles)]
            ratio = Fraction(1)
            for k in range(roles - 1):
                lam = masses[k + 1] / masses[k]
                assert lam == 1
                assert q[k + 1] / q[k] == lam / sqrt_m
                ratio *= lam / sqrt_m
            assert q[-1] / q[0] == ratio
            assert ratio == Fraction(1, sqrt_m ** (roles - 1))


def exact_top_moments(n):
    den = 2 * n * (n - 1)
    total = 2**n
    values = tuple(sum(signs) ** 2 - n
                   for signs in product((-1, 1), repeat=n))
    second_raw = Fraction(sum(value**2 for value in values), total)
    fourth_raw = Fraction(sum(value**4 for value in values), total)
    abs_raw = Fraction(sum(abs(value) for value in values), total)
    sign_values = tuple(1 if value > 0 else -1 if value < 0 else 0
                        for value in values)
    sign_mean = Fraction(sum(sign_values), total)
    response_raw = Fraction(
        sum((sgn - sign_mean) * value
            for sgn, value in zip(sign_values, values)),
        total,
    )
    return den, second_raw, fourth_raw, abs_raw, response_raw


def check_fourth_moment_and_mark():
    for n in range(4, 13):
        den, second, fourth_raw, mean_abs, response = exact_top_moments(n)
        formula = 60*n**4 - 312*n**3 + 524*n**2 - 272*n
        assert second == den
        assert fourth_raw == formula
        fourth = Fraction(fourth_raw, den**2)
        assert fourth <= 15
        assert 15 * den**2 - fourth_raw == 16*n*(n-1)*(12*n-17)

        # Exact squared L1-L2-L4 interpolation and its weaker 15 bound.
        assert mean_abs**2 * fourth_raw >= den**3
        assert 15 * mean_abs**2 >= den
        assert response == mean_abs


def symdiff(left, right):
    return frozenset(set(left) ^ set(right))


def monomial(signs, support):
    value = 1
    for word in support:
        value *= signs[word]
    return value


def check_degree_convention_and_nonmarkov_defect():
    for n in range(4, 10):
        catalogue = tuple(frozenset(edge) for edge in edges(n))
        m = len(catalogue)
        coefficients = Counter(
            symdiff(left, right)
            for left in catalogue
            for right in catalogue
        )
        assert coefficients[frozenset()] == m
        assert set(map(len, coefficients)) == {0, 2, 4}
        for support in combinations(range(n), 2):
            assert coefficients[frozenset(support)] == 2 * (n - 2)
        for support in combinations(range(n), 4):
            assert coefficients[frozenset(support)] == 6

        # Qx^2 keeps exactly the constant and degree-two component; the
        # degree-four remainder is nonzero, centered, and changes sign.
        defect_values = []
        for signs in product((-1, 1), repeat=n):
            degree_four = Fraction(6, m) * sum(
                monomial(signs, support)
                for support in combinations(range(n), 4)
            )
            defect_values.append(-degree_four)  # Q(x^2)-x^2
        assert sum(defect_values) == 0
        assert min(defect_values) < 0 < max(defect_values)


def main():
    check_frozen_scope()
    check_signed_gap_channels()
    check_projection_and_legal_sector()
    check_trace_rigidity_and_normalization()
    check_fourth_moment_and_mark()
    check_degree_convention_and_nonmarkov_defect()
    print("Independent R756 audit checks: PASS")


if __name__ == "__main__":
    main()
