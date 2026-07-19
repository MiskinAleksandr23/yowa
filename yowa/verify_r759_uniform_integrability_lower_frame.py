#!/usr/bin/env python3
"""Finite checks for R-759 protected-flat UI and lower-frame firewalls."""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from math import sqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r759_uniform_integrability_lower_frame.md"


def check_scope_guards() -> None:
    text = PRIMARY.read_text(encoding="utf-8")
    required = (
        "Route C has a positive analytic half and a negative origin half.",
        "Theorem 2.1 (uniform protected-flat `L4` bound)",
        "||xi_(i,d)||_2=1.",
        "A Gram square root alone has no uniform integrability",
        "If one instead enlarges the source to `sigma(m_M)`",
        "the arms cease to be conditionally iid",
        "R749 grouped scalar\n -> physical protected L2 lower frame;                      OPEN",
        "not a multiple-mixing counterexample",
    )
    for phrase in required:
        assert phrase in text, phrase


def check_pair_flat_identity() -> None:
    # Exact finite identity before the common factor 1/sqrt(M).
    samples = [
        ([1, -2, 3, 0], [2, 1, -1, 4]),
        ([Fraction(1, 2), Fraction(-3, 2), 1], [2, -1, Fraction(5, 2)]),
    ]
    for f, g in samples:
        n = len(f)
        lhs = sum(
            (f[u] * g[v] + g[u] * f[v]) / 2
            for u in range(n)
            for v in range(u + 1, n)
        )
        rhs = (sum(f) * sum(g) - sum(f[u] * g[u] for u in range(n))) / 2
        assert lhs == rhs

        # Numerical check of (2.3), including the centering term.
        m_edges = Fraction(n * (n - 1), 2)
        mean_fg = sum(f[u] * g[u] for u in range(n)) / n
        af = float(sum(f)) / sqrt(n)
        ag = float(sum(g)) / sqrt(n)
        h = [f[u] * g[u] - mean_fg for u in range(n)]
        ah = float(sum(h)) / sqrt(n)
        alpha = n / (2 * sqrt(float(m_edges)))
        beta = sqrt(n) / (2 * sqrt(float(m_edges)))
        normalized_lhs = float(lhs) / sqrt(float(m_edges))
        normalized_rhs = alpha * (af * ag - float(mean_fg)) - beta * ah
        assert abs(normalized_lhs - normalized_rhs) < 1e-12


def rademacher_pair_moments(n: int) -> tuple[Fraction, Fraction]:
    m = Fraction(n * (n - 1), 2)
    second = Fraction(0)
    fourth = Fraction(0)
    for signs in product((-1, 1), repeat=n):
        s = sum(signs)
        numerator = s * s - n
        # b=(S^2-N)/(2 sqrt(M)).
        second += Fraction(numerator**2, 4 * m)
        fourth += Fraction(numerator**4, 16 * m * m)
    scale = Fraction(1, 2**n)
    return second * scale, fourth * scale


def check_uniform_pair_fourth_moment() -> None:
    for n in range(2, 11):
        second, fourth = rademacher_pair_moments(n)
        assert second == 1
        assert fourth <= 15
        assert fourth >= 1
        # For a product of t independent role flats, fourth moments multiply.
        for t in (1, 2, 3):
            assert fourth**t <= Fraction(15**t)


def check_truncation_reader() -> None:
    distributions = [
        ([Fraction(-3), Fraction(-1), Fraction(2)], [Fraction(1, 6), Fraction(1, 2), Fraction(1, 3)]),
        ([Fraction(-5), Fraction(0), Fraction(5)], [Fraction(1, 10), Fraction(4, 5), Fraction(1, 10)]),
    ]
    for values, probs in distributions:
        assert sum(probs) == 1
        eta = sum(p * z * z for p, z in zip(probs, values))
        fourth = sum(p * z**4 for p, z in zip(probs, values))
        for level in (Fraction(1), Fraction(2), Fraction(4), Fraction(8)):
            retained = sum(p * z * z for p, z in zip(probs, values) if abs(z) <= level)
            assert retained >= eta - fourth / (level * level)


def check_abstract_square_root_spike() -> None:
    for n in (2, 3, 5, 11, 29):
        # Two events of mass 1/(2n), values +/-sqrt(n).
        l2_sq = 2 * Fraction(1, 2 * n) * n
        l4_fourth = 2 * Fraction(1, 2 * n) * n * n
        assert l2_sq == 1
        assert l4_fourth == n
        assert n ** 0.25 > 1


def collider_statistics(m_size: int) -> None:
    assert m_size % 2 == 1
    configs = list(product((-1, 1), repeat=2 * m_size))
    mark_count = {1: 0, -1: 0}
    response_sum = Fraction(0)
    abs_sum = Fraction(0)
    cond_mark_by_a: dict[tuple[int, ...], int] = {}
    cond_mark_by_b: dict[tuple[int, ...], int] = {}
    arm_given_mark = {
        (side, mark, edge): 0
        for side in ("a", "b")
        for mark in (-1, 1)
        for edge in range(m_size)
    }
    mark_den = {-1: 0, 1: 0}

    for cfg in configs:
        a = cfg[:m_size]
        b = cfg[m_size:]
        f = [a[e] * b[e] for e in range(m_size)]
        total = sum(f)
        assert total != 0
        mark = 1 if total > 0 else -1
        mark_count[mark] += 1
        mark_den[mark] += 1
        response_sum += Fraction(mark * total, 1)
        abs_sum += Fraction(abs(total), 1)
        cond_mark_by_a[a] = cond_mark_by_a.get(a, 0) + mark
        cond_mark_by_b[b] = cond_mark_by_b.get(b, 0) + mark
        for edge in range(m_size):
            arm_given_mark[("a", mark, edge)] += a[edge]
            arm_given_mark[("b", mark, edge)] += b[edge]

    total_configs = len(configs)
    assert mark_count[1] == mark_count[-1] == total_configs // 2
    assert all(value == 0 for value in cond_mark_by_a.values())
    assert all(value == 0 for value in cond_mark_by_b.values())
    assert all(value == 0 for value in arm_given_mark.values())
    assert response_sum == abs_sum
    response = float(response_sum / total_configs) / sqrt(m_size)
    assert response >= 1 / sqrt(2) - 1e-12

    # Trivial unmarked iid source kills every centered arm character.
    assert sum(a for a in (-1, 1)) == 0
    assert sum(b for b in (-1, 1)) == 0


def check_majority_collider() -> None:
    for m_size in (1, 3, 5, 7):
        collider_statistics(m_size)


def main() -> None:
    check_scope_guards()
    check_pair_flat_identity()
    check_uniform_pair_fourth_moment()
    check_truncation_reader()
    check_abstract_square_root_spike()
    check_majority_collider()
    print("R-759 protected-flat UI/lower-frame checks: PASS")


if __name__ == "__main__":
    main()
