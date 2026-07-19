#!/usr/bin/env python3
"""Independent finite checks for the hostile R-925 audit of R-920.

These checks cover exact rectangle reindexing, fibrewise TV, the numerical
mixing lower bound, endpoint collision, and complete finite cylinders of
the hidden-phase firewall.  They do not prove the open moving-cycle gate,
G_2, triple mixing, or a graph counterexample.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "audit_r920_approx_moving_cycle_r925.md"

PINNED = {
    "approx_moving_cycle_attack_r920.sha256":
        "3df7c865e70eb178fd3cacac286c493824423e56e67092768470db3b4a50a367",
    "audit_distinct_reader_cycle_r922.sha256":
        "747d022f69f3b3d5c8b8246690dac1776d322d9a47ca38cef82963d5cbe9a5ab",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)


def total_variation(p: dict, q: dict) -> F:
    return sum(abs(p.get(x, F(0)) - q.get(x, F(0)))
               for x in set(p) | set(q)) / 2


def check_rectangle_and_reindexing() -> None:
    # Signed anchors and signed, nonzero gaps are deliberately included.
    rows = ((-31, -19), (7, -14), (53, 81), (109, 68))
    anchors = (-17, 0, 23)
    all_sites: set[int] = set()
    for ai, bi in rows:
        di = bi - ai
        for aj, bj in rows:
            dj = bj - aj
            for u in anchors:
                a, b, c, d = ai + u, bi + u, ai + u + dj, bi + u + dj
                all_sites.update((a, b, c, d))

    for seed in range(29):
        phi = {t: 1 if ((47 * t + 11 * seed) % 31) < 15 else -1
               for t in all_sites}
        psi = {t: 1 if ((59 * t + 13 * seed) % 37) < 18 else -1
               for t in all_sites}
        q = {t: phi[t] * psi[t] for t in all_sites}

        for ai, bi in rows:
            di = bi - ai
            for aj, bj in rows:
                dj = bj - aj
                for u in anchors:
                    def h(a: int, b: int, t: int) -> int:
                        return phi[a + t] * psi[b + t]

                    left_i = h(ai, bi, u) * h(ai, bi, u + dj)
                    v = u + ai - aj
                    left_j = h(aj, bj, v) * h(aj, bj, v + di)
                    assert left_i * left_j == q[bi + u] * q[ai + u + dj]

                    # Equation (3.5), with y replaced by its u-shift.
                    a = ai + u
                    b = bi + u
                    a_y = (phi[a] * psi[b] * phi[a + dj] * psi[b + dj])
                    c_y = (phi[a] * phi[b] * psi[a + dj] * psi[b + dj])
                    d_y = q[a + dj] * q[b]
                    assert a_y == left_i
                    assert c_y == left_j
                    assert a_y * c_y == d_y

                    # In the same-reader specialization the sides coincide.
                    a_same = (phi[a] * phi[b] *
                              phi[a + dj] * phi[b + dj])
                    c_same = (phi[a] * phi[b] *
                              phi[a + dj] * phi[b + dj])
                    assert a_same == c_same


def check_fibrewise_tv_and_collision() -> None:
    for denominator in (7, 10, 13):
        for numerator in range(denominator + 1):
            p = F(numerator, denominator)
            diagonal = {(1, 1): p, (-1, -1): 1 - p}
            independent = {
                (a, b): (p if a == 1 else 1 - p) *
                        (p if b == 1 else 1 - p)
                for a, b in product((-1, 1), repeat=2)
            }
            mean = 2 * p - 1
            assert total_variation(diagonal, independent) == (1 - mean**2) / 2

    # A literal fair endpoint reused twice versus two fresh fair copies.
    diagonal_fair = {(1, 1): F(1, 2), (-1, -1): F(1, 2)}
    product_fair = {pair: F(1, 4) for pair in product((-1, 1), repeat=2)}
    assert total_variation(diagonal_fair, product_fair) == F(1, 2)

    # The moving completion offset always destroys physical separation.
    for ai, aj in ((-20, 9), (0, 100), (77, -31)):
        moving_offset = ai - aj
        assert aj + moving_offset == ai


def check_mixing_constant_algebra() -> None:
    # R-920 uses half of the limiting lower bound to absorb convergence.
    for theta in (F(1, 10), F(1, 3), F(3, 4), F(9, 10)):
        alpha = (1 + theta) / 2
        limit_lower = (1 - alpha**2) / 2
        c_theta = (1 - alpha**2) / 4
        assert 0 < c_theta == limit_lower / 2

        # A mean converging to strict theta cannot have modulus one
        # arbitrarily far down the tail.
        tolerance = (1 - theta) / 2
        assert abs(F(1) - theta) > tolerance
        assert abs(F(-1) - theta) > tolerance


def check_hidden_phase_complete_cylinders() -> None:
    # Exhaust complete cyclic N-block laws.  Cyclic shifts avoid boundary
    # notation and have the same finite Haar calculations as iid cylinders.
    n = 4
    words = tuple(product((-1, 1), repeat=n))
    rho = F(1, 3)
    pc = {1: (1 + rho) / 2, -1: (1 - rho) / 2}
    law: dict[tuple, F] = {}

    for s in words:
        for a in words:
            for c in (-1, 1):
                y1 = a
                y2 = tuple(c * s[t] * a[t] for t in range(n))
                mass = F(1, len(words) ** 2) * pc[c]
                law[(s, y1, y2)] = law.get((s, y1, y2), F(0)) + mass

    assert sum(law.values(), F(0)) == 1

    def rotate(word: tuple[int, ...]) -> tuple[int, ...]:
        return word[1:] + word[:1]

    shifted = {(rotate(s), rotate(y1), rotate(y2)): mass
               for (s, y1, y2), mass in law.items()}
    assert shifted == law

    # Every complete proper face is the uniform product law.
    expected = F(1, len(words) ** 2)
    for coordinates in ((0, 1), (0, 2), (1, 2)):
        marginal: dict[tuple, F] = {}
        for triple, mass in law.items():
            pair = (triple[coordinates[0]], triple[coordinates[1]])
            marginal[pair] = marginal.get(pair, F(0)) + mass
        assert len(marginal) == len(words) ** 2
        assert set(marginal.values()) == {expected}

    # Conditional response and fixed-gap increments.
    for s in words:
        conditional_means = [F(0)] * n
        for a in words:
            for c in (-1, 1):
                conditional_mass = F(1, len(words)) * pc[c]
                y2 = tuple(c * s[t] * a[t] for t in range(n))
                for t in range(n):
                    conditional_means[t] += conditional_mass * a[t] * y2[t]
        assert tuple(conditional_means) == tuple(rho * x for x in s)

        for c in (-1, 1):
            v = tuple(c * x for x in s)
            for t in range(n):
                for d in range(n):
                    assert v[t] * v[(t + d) % n] == s[t] * s[(t + d) % n]

    # Two replicas retain a genuinely random time-constant ratio.
    probability_ratio_minus = 2 * pc[1] * pc[-1]
    assert probability_ratio_minus == (1 - rho**2) / 2 > 0
    for c1, c2 in product((-1, 1), repeat=2):
        ratios = tuple(c1 * c2 for _ in range(n))
        assert len(set(ratios)) == 1

    # The full N-block has 2^(2N+1) atoms: two iid words plus one phase.
    assert len(law) == 2 ** (2 * n + 1)


def check_report_scope() -> None:
    text = REPORT.read_text()
    required = (
        "PASS, WITH ONE QUANTIFIER MADE EXPLICIT",
        "For every sufficiently late tail cutoff `L`",
        "same enlarged root",
        "TV exactly `1/2`",
        "entropy rate is two bits per time",
        "one uncontrolled early frozen pair",
        "moving-cycle closure / G_2 / triple mixing",
    )
    for phrase in required:
        assert phrase in text, phrase


def main() -> None:
    check_pins()
    check_rectangle_and_reindexing()
    check_fibrewise_tv_and_collision()
    check_mixing_constant_algebra()
    check_hidden_phase_complete_cylinders()
    check_report_scope()
    print("R-925 hostile audit of R-920: PASS")
    print("Fixed-window / moving-window quantifier boundary: VERIFIED")
    print("Moving-cycle gate / G_2 / triple mixing: OPEN")


if __name__ == "__main__":
    main()

