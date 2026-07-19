#!/usr/bin/env python3
"""Exact checks for R-725's grouped conditional-square tower."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from pathlib import Path


SIGNS = (-1, 1)


def syndrome_law_3(rho):
    rho = Fraction(rho)
    t = abs(rho)
    s = 1 if rho >= 0 else -1
    states = [u for u in product(SIGNS, repeat=3) if u[0] * u[1] * u[2] == s]
    base = (s, s, s)
    law = {}
    for u in states:
        law[u] = (1 - t) / 4 + (t if u == base else 0)
    assert sum(law.values()) == 1
    assert all(p >= 0 for p in law.values())
    assert all(sum(p * u[i] for u, p in law.items()) == rho for i in range(3))
    return law


def grid_law_3(rho):
    """Push the independent syndrome/open-corner law to nine cells."""
    nu = syndrome_law_3(rho)
    out = defaultdict(Fraction)
    for r, pr in nu.items():
        for c, pc in nu.items():
            for A, B, C, D in product(SIGNS, repeat=4):
                cells = (
                    A,
                    B,
                    r[0] * A * B,
                    C,
                    D,
                    r[1] * C * D,
                    c[0] * A * C,
                    c[1] * B * D,
                    r[2] * c[0] * c[1] * A * B * C * D,
                )
                out[cells] += pr * pc / 16
    assert sum(out.values()) == 1
    return dict(out)


def marginal(law, indices):
    out = defaultdict(Fraction)
    for x, p in law.items():
        out[tuple(x[i] for i in indices)] += p
    return dict(out)


def pure_top_prob(word, rho):
    q = 1
    for x in word:
        q *= x
    return Fraction(1, 2 ** len(word)) * (1 + Fraction(rho) * q)


def check_one_rho(rho):
    rho = Fraction(rho)
    law = grid_law_3(rho)

    # R-723 grid marginals used by the tower.
    lines = [
        (0, 1, 2), (3, 4, 5), (6, 7, 8),
        (0, 3, 6), (1, 4, 7), (2, 5, 8),
    ]
    for line in lines:
        got = marginal(law, line)
        for w in product(SIGNS, repeat=3):
            assert got.get(w, 0) == pure_top_prob(w, rho)

    # Selected interior anchor (0,0): row arm, then column arm.
    star_idx = (0, 1, 2, 3, 6)
    star = marginal(law, star_idx)
    for w in product(SIGNS, repeat=5):
        x, y1, y2, z1, z2 = w
        ky = Fraction(1, 4) * (1 + rho * x * y1 * y2)
        kz = Fraction(1, 4) * (1 + rho * x * z1 * z2)
        want = Fraction(1, 2) * ky * kz
        assert star.get(w, 0) == want

    # Deleting the anchor gives precisely the next pure-top line law.
    cross = marginal(law, (1, 2, 3, 6))
    for w in product(SIGNS, repeat=4):
        want = pure_top_prob(w, rho * rho)
        assert cross.get(w, 0) == want

    # The overlap support is exactly the support of L_(4,rho^2), endpoints included.
    support_cross = {w for w, p in cross.items() if p > 0}
    support_next = {w for w in product(SIGNS, repeat=4) if pure_top_prob(w, rho * rho) > 0}
    assert support_cross == support_next

    # Global parity qualification: this positive grid is generally half-supported.
    s = 1 if rho >= 0 else -1
    for cells, p in law.items():
        if p:
            q = 1
            for x in cells:
                q *= x
            assert q == s


def check_recursions():
    n = 3
    rho = Fraction(-2, 3)
    for k in range(7):
        assert n >= 3
        assert rho == Fraction(-2, 3) ** (2 ** k)
        n = 2 * (n - 1)
        rho *= rho
    assert n == 130


def bitstrings(d):
    return set(product((0, 1), repeat=d))


def check_histories():
    for d in range(1, 9):
        interleaved = bitstrings(d)
        grouped = {tuple(0 for _ in range(d)), tuple(1 for _ in range(d))}
        assert grouped <= interleaved
        assert len(grouped) == 2
        assert len(interleaved) == 2 ** d
        assert Fraction(len(grouped), len(interleaved)) == Fraction(2, 2 ** d)
    assert bitstrings(2) - {(0, 0), (1, 1)} == {(0, 1), (1, 0)}


def check_report_scope():
    text = Path(__file__).with_name("grouped_conditional_tower_r725.md").read_text()
    required = (
        "conditionally independent",
        "Ionescu--Tulcea",
        "2^(1-d)",
        "not a stationary orbit process",
        "neither a counterexample to multiple mixing",
        "moving-test/limit-exchange theorem",
    )
    for marker in required:
        assert marker in text


def main():
    probes = (
        Fraction(-1), Fraction(-2, 3), Fraction(-1, 4), Fraction(0),
        Fraction(1, 5), Fraction(3, 4), Fraction(1),
    )
    for rho in probes:
        check_one_rho(rho)
    check_recursions()
    check_histories()
    check_report_scope()
    print("R-725 grouped conditional-square tower checks: PASS")
    print("selected full star = literal kappa_x tensor kappa_x: PASS")
    print("cross/next-line overlap, signed endpoints, and tower recurrences: PASS")
    print("grouped/interleaved history fraction 2^(1-d): PASS")


if __name__ == "__main__":
    main()
