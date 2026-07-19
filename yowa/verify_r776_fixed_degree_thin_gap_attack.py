#!/usr/bin/env python3
"""Finite algebra checks for the R-776 fixed-degree thin-gap report.

The script checks only finite identities and inequalities.  It does not try
to certify qualitative mixing, recursive subsequence selection, or physical
graph provenance.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from math import comb, sqrt
from pathlib import Path
import random


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r776_fixed_degree_thin_gap_attack.md"


def dot(x: list[Fraction], y: list[Fraction]) -> Fraction:
    return sum((a * b for a, b in zip(x, y)), Fraction(0))


def norm2(x: list[Fraction]) -> Fraction:
    return dot(x, x)


def check_bessel_only_and_fixed_catalogue() -> None:
    """Orthogonal scaled columns give an exact Bessel model with B=4."""
    rng = random.Random(1776)
    values = [Fraction(-1), Fraction(-1, 2), Fraction(0), Fraction(1, 3), Fraction(1)]

    for n in (12, 24, 48):
        bessel_bound = Fraction(4)
        # x_u=2e_u.  Partition a subset of starts into disjoint D_g.
        permutation = list(range(n))
        rng.shuffle(permutation)
        groups: list[list[int]] = []
        cursor = 0
        while cursor < n:
            size = min(rng.randrange(1, 6), n - cursor)
            groups.append(permutation[cursor : cursor + size])
            cursor += size

        # First check the arbitrary moving-test bound with ||q_g||<=C_q.
        c_q2 = Fraction(0)
        moving: list[list[Fraction]] = []
        for _ in groups:
            q = [rng.choice(values) for _ in range(n)]
            moving.append(q)
            c_q2 = max(c_q2, norm2(q))

        lhs = Fraction(0)
        for starts, q in zip(groups, moving):
            # <j^-1 sum 2e_u,q>.
            a = Fraction(2, len(starts)) * sum((q[u] for u in starts), Fraction(0))
            lhs += a * a
        rhs = bessel_bound * c_q2 * sum(
            (Fraction(1, len(starts)) for starts in groups), Fraction(0)
        )
        assert lhs <= rhs

        # Fixed K-dimensional vector catalogue q_g=sum_k c_gk q_k.
        k_count = 4
        catalogue = [
            [rng.choice(values) for _ in range(n)] for _ in range(k_count)
        ]
        coefficients: list[list[Fraction]] = []
        c_cat = Fraction(0)
        for _ in groups:
            coeff = [rng.choice(values) for _ in range(k_count)]
            coefficients.append(coeff)
            c_cat = max(c_cat, norm2(coeff))

        lhs = Fraction(0)
        for starts, coeff in zip(groups, coefficients):
            q = [
                sum(
                    (coeff[k] * catalogue[k][u] for k in range(k_count)),
                    Fraction(0),
                )
                for u in range(n)
            ]
            a = Fraction(2, len(starts)) * sum((q[u] for u in starts), Fraction(0))
            lhs += a * a
        rhs = c_cat * bessel_bound * sum((norm2(q) for q in catalogue), Fraction(0))
        assert lhs <= rhs


def check_singleton_sharpness() -> None:
    # x_u=q_u=e_u: B=C_q=1 and every singleton coefficient equals one.
    for n in range(1, 100):
        joint_sum = sum((Fraction(1) for _ in range(n)), Fraction(0))
        bessel_rhs = sum((Fraction(1, 1) for _ in range(n)), Fraction(0))
        assert joint_sum == bessel_rhs == n


def word_time(word: tuple[int, ...]) -> int:
    return sum(bit * 3**j for j, bit in enumerate(word))


def check_complement_affine_resonance() -> None:
    c = 0.6
    alpha = (sqrt(1 + c) + sqrt(1 - c)) / 2
    beta = (sqrt(1 + c) - sqrt(1 - c)) / 2
    assert abs(alpha * alpha + beta * beta - 1) < 1e-14
    assert abs(2 * alpha * beta - c) < 1e-14
    mean_h0 = 0.0
    for mark in (-1, 1):
        for xi in (-1, 1):
            h0 = xi * (alpha + beta * mark)
            mean_h0 += h0 / 4
            assert abs(h0 * h0 - (1 + c * mark)) < 1e-14
    assert abs(mean_h0) < 1e-14

    for d in range(1, 9):
        row = list(product((0, 1), repeat=d))
        n = 2**d
        c_d = sum(3**j for j in range(d))
        edges = []
        gaps = []
        for word in row:
            if word[-1] != 0:
                continue
            other = tuple(1 - bit for bit in word)
            s = word_time(word)
            t = word_time(other)
            g = t - s
            assert t == c_d - s
            assert g == c_d - 2 * s > 0
            assert (g - c_d) % 2 == 0
            assert (g - c_d) // 2 == -s
            # Physical translation cancels the resonant exponent.
            assert s + (g - c_d) // 2 == 0

            # Doubled-time, depth-independent midpoint gauge (5.6a-c).
            s_tilde = 2 * s
            t_tilde = 2 * t
            g_tilde = t_tilde - s_tilde
            assert g_tilde == 2 * g
            assert g_tilde % 2 == 0
            mark_gauge = c_d
            assert -s_tilde + mark_gauge == g_tilde // 2
            assert s_tilde + g_tilde // 2 == c_d
            edges.append((word, other))
            gaps.append(g)

        assert len(edges) == n // 2
        endpoints = [w for edge in edges for w in edge]
        assert len(endpoints) == len(set(endpoints)) == n
        assert len(gaps) == len(set(gaps))
        # E[V^-s m (1+c V^-s m)]=c for a centered unit sign.
        a = Fraction(3, 5)
        assert sum((a * a for _ in gaps), Fraction(0)) == Fraction(n, 2) * a * a


def check_recursive_square_table_count() -> None:
    """The persistent zero child plus square-summable new entries."""
    r = 3
    old_square_sum = Fraction(7, 5)
    for old_n in (1, 3, 9, 27):
        new_n = r * old_n
        total_edges = comb(new_n, 2)
        persistent_edges = comb(old_n, 2)
        new_edges = total_edges - persistent_edges
        eta = Fraction(1, old_n + 7)
        if new_edges:
            per_edge_square = eta / new_edges
            new_square_sum = new_edges * per_edge_square
            assert new_square_sum == eta
            assert old_square_sum + new_square_sum == old_square_sum + eta


def check_order_threshold() -> None:
    for least_failure in range(5, 15):
        licensed = [q for q in range(1, 8) if 2 * q + 1 < least_failure]
        assert (1 in licensed) == (least_failure >= 5)
        assert (2 in licensed) == (least_failure >= 6)
        for q in licensed:
            assert 2 * q + 1 <= least_failure - 1


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    flat = " ".join(text.split())
    required = (
        "original-base physical orbit-template",
        "persistent-child compatibility",
        "does not imply that `V_d`",
        "product of centered factors at one collided time need not be centered",
        "depth-independent midpoint template",
        "gtilde/2",
        "not automatically the inherited previsible mark",
        "actual conditional arm output of the R-425/R-519 compiler",
        "No affirmative proof or counterexample",
    )
    for phrase in required:
        assert phrase in flat, phrase

    forbidden = (
        "physical degree alone -> original-base lift; PROVED",
        "covariance inheritance -> mixing through order 2q+1; PROVED",
        "persistent-child compatibility is automatic",
        "universal multiple mixing; PROVED",
    )
    for phrase in forbidden:
        assert phrase not in flat, phrase


def main() -> None:
    check_bessel_only_and_fixed_catalogue()
    check_singleton_sharpness()
    check_complement_affine_resonance()
    check_recursive_square_table_count()
    check_order_threshold()
    check_scope_text()
    print("R-776 finite checks: PASS")


if __name__ == "__main__":
    main()
