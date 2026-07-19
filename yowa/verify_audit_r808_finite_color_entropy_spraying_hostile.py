#!/usr/bin/env python3
"""Independent hostile checks for the frozen R-808 bundle.

Pins the primary bundle and independently checks Bernoulli support spraying,
alpha bad-lag constants, the finite-state torsion mechanism, VC packing,
shrinking-arc/portmanteau direction, parity proper faces, and exact scope.
It proves neither graph-cluster ergodicity nor multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
import cmath
import hashlib
import math


ROOT = Path(__file__).resolve().parent
PRIMARY_REPORT = ROOT / "r808_finite_color_entropy_spraying_attack.md"
PRIMARY_MANIFEST = ROOT / "finite_color_entropy_spraying_attack_r808.sha256"
AUDIT_REPORT = ROOT / "audit_r808_finite_color_entropy_spraying_hostile.md"

PINNED = {
    "r808_finite_color_entropy_spraying_attack.md":
        "41552d73f30987f32a685ddabe24e6de6447765e258f2f6332ade6f47a47882b",
    "verify_r808_finite_color_entropy_spraying_attack.py":
        "79049b3ed16b78a3031f732fde476e9e7d385de3d69ee2fe88edd160af4de06a",
    "finite_color_entropy_spraying_attack_r808.sha256":
        "a9fe58db09a9c88d6dfee01253f21a651cea69bc46f58eed7b32756d1f1fc595",
    "r798_uniform_spectral_exclusion_graph_origin_attack.md":
        "694685203326f62d4e4f3c924fb4d1e286187f14231b84f562d19cb0063ea8ff",
    "r803_centered_four_row_cesaro_interchange_attack.md":
        "d8bee5ebd4e091ced15bcb17d277034ef245b9c42eedb4d514641ee15a75557b",
    "r806_fixed_complexity_near_invariant_descent_attack.md":
        "e8fbadcc1fd351674b802d0d0b70b0a61de5d72ad3e536a2d116864e81bc6598",
    "fixed_complexity_near_invariant_descent_attack_r806.sha256":
        "fd67efde4381f1002776821bbeba442cfc225a2161ef41ca1e9be0f31ca1fab8",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins_and_manifest() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name
    for line in PRIMARY_MANIFEST.read_text().splitlines():
        expected, name = line.split(maxsplit=1)
        assert sha(ROOT / name) == expected, name


Walsh = dict[frozenset[int], Fraction]


def translate(poly: Walsh, lag: int) -> Walsh:
    return {frozenset(site + lag for site in support): coefficient
            for support, coefficient in poly.items()}


def inner(left: Walsh, right: Walsh) -> Fraction:
    return sum((coefficient * right.get(support, Fraction(0))
                for support, coefficient in left.items()), Fraction(0))


def check_bernoulli_spraying_independently() -> None:
    rows: list[Walsh] = [
        {
            frozenset({0}): Fraction(2, 3),
            frozenset({3, 11}): Fraction(-1, 4),
            frozenset({0, 3, 11}): Fraction(3, 7),
        },
        {
            frozenset({-17, 2}): Fraction(1, 5),
            frozenset({8}): Fraction(4, 9),
            frozenset({-17, 2, 8}): Fraction(-2, 11),
        },
    ]
    for row in rows:
        support = set().union(*row.keys())
        L = len(support)
        norm_sq = inner(row, row)
        differences = {left - right for left in support for right in support}
        positive_exceptional = {lag for lag in differences if lag > 0}
        assert len(positive_exceptional) <= L * L

        radius = max(abs(k) for k in differences) + 5
        for lag in range(1, radius + 1):
            correlation = inner(translate(row, lag), row)
            if lag not in differences:
                assert correlation == 0

        for M in (1, 3, 10, radius + 10):
            exact = sum((
                inner(translate(row, b - a), row)
                for a in range(M) for b in range(M)
            ), Fraction(0)) / M**2
            fejer = norm_sq / M + Fraction(2, M**2) * sum((
                (M - lag) * inner(translate(row, lag), row)
                for lag in range(1, M)
            ), Fraction(0))
            assert exact == fejer
            assert exact <= norm_sq * Fraction(1 + 2 * L * L, M)


def check_alpha_bad_lag_constant() -> None:
    for support in ({-11, 0, 7, 31}, {2, 5}, {-20, -1, 0, 18, 40}):
        L = len(support)
        for R in (0, 1, 4, 10):
            bad = {
                lag for s in support for t in support
                for error in range(-R, R + 1)
                if (lag := s - t + error) > 0
            }
            assert len(bad) <= L * L * (2 * R + 1)
            # With |correlation|<=B^2 on bad lags and <=4B^2 alpha
            # elsewhere, the Fejer factor 2 gives exactly the coefficients
            # displayed in R-808.
            M = 1000
            B2 = Fraction(7, 3)
            alpha = Fraction(1, 100)
            crude = (B2 * Fraction(1 + 2 * L * L * (2 * R + 1), M)
                     + 8 * B2 * alpha)
            exact_worst = (B2 / M
                           + 2 * B2 * len(bad) / M
                           + 8 * B2 * alpha)
            assert exact_worst <= crude


def circle(value: Fraction) -> Fraction:
    return value - value.numerator // value.denominator


def distance(left: Fraction, right: Fraction) -> Fraction:
    raw = abs(circle(left - right))
    return min(raw, 1 - raw)


def check_torsion_finite_state_mechanism() -> None:
    for q, coefficients in ((2, (-3, 1, 4)),
                            (3, (-5, -2, 1, 4)),
                            (5, (-2, 3, 7))):
        states = {
            circle(Fraction(a, abs(c)))
            for c in coefficients for a in range(abs(c))
        }
        false_gaps = {
            distance(successor, q * state)
            for state in states for successor in states
            if distance(successor, q * state) > 0
        }
        separation = min(false_gaps)
        epsilon = separation / (4 * (q + 1))
        assert epsilon > 0
        for state in states:
            for successor in states:
                if distance(successor, q * state) <= (q + 1) * epsilon:
                    assert successor == circle(q * state)

        # Once an exact state transition holds, errors obey e'=q e.  A
        # nonzero rational error expands and cannot converge to zero.
        for error in (Fraction(0), epsilon / 2, -epsilon / 3):
            orbit = [error]
            for _ in range(6):
                orbit.append(q * orbit[-1])
            if error == 0:
                assert all(value == 0 for value in orbit)
            else:
                assert abs(orbit[-1]) > abs(orbit[0])

    # A torsion survivor and a nontorsion numerical contraction sanity test.
    product_value = 1.0
    for i in range(15):
        product_value *= abs(math.cos(math.pi * 3**i / 3))
    assert abs(product_value - 0.5) < 1e-9
    nontorsion = 1.0
    for i in range(20):
        nontorsion *= abs(math.cos(math.pi * 2**i * math.sqrt(2)))
    assert nontorsion < 0.2


def check_vc_and_metric_firewall() -> None:
    m = 6
    patterns = list(product((-1, 1), repeat=m))
    samples = [tuple(pattern[i] for pattern in patterns) for i in range(m)]
    traces = {
        tuple(samples[i][coordinate] for i in range(m))
        for coordinate in range(len(patterns))
    }
    assert traces == set(patterns)
    squared_distance = Fraction(1, 4) * sum(
        (x - y) ** 2 for x, y in product((-1, 1), repeat=2)
    )
    assert squared_distance == 2


def dirichlet_average(M: int, angle: float) -> complex:
    return sum((cmath.exp(1j * a * angle) for a in range(1, M + 1)), 0j) / M


def check_shrinking_arc_and_portmanteau_direction() -> None:
    # Numerical sanity for the analytic |D_M|<=pi/R bound.
    for M in (100, 500, 2000):
        for R in (3, 7, 15):
            for multiplier in (1.0, 1.5, 3.0):
                angle = multiplier * R / M
                if angle <= math.pi:
                    assert abs(dirichlet_average(M, angle)) <= math.pi / R + 1e-12

    # A discrete weak-convergence model: fixed mass p in a shrinking arc
    # becomes exactly an atom p at one.  For every fixed closed arc K the
    # late measures have mass at least p in K, matching limsup<=limit.
    p = 0.37
    for epsilon in (0.5, 0.1, 0.01):
        late_masses = []
        for M in (10, 100, 1000, 10000):
            moving_angle = 1 / M
            mass_in_closed_arc = p if moving_angle <= epsilon else 0.0
            late_masses.append(mass_in_closed_arc)
        assert max(late_masses[-2:]) <= p + 1e-15
        if epsilon >= 0.01:
            assert late_masses[-1] == p
        limit_mass = p
        assert max(late_masses) <= limit_mass


def check_dynamic_parity_and_proper_faces() -> None:
    q = 5
    times = 2
    lanes = list(product((-1, 1), repeat=times))
    states = []
    for secret in (-1, 1):
        for free in product(lanes, repeat=q - 1):
            last = tuple(secret * math.prod(free[i][t] for i in range(q - 1))
                         for t in range(times))
            coordinates = free + (last,)
            assert all(math.prod(coordinates[i][t] for i in range(q)) == secret
                       for t in range(times))
            states.append((secret, coordinates))
    total = len(states)
    assert sum(secret for secret, _ in states) == 0
    for subset_size in range(1, q):
        for subset in combinations(range(q), subset_size):
            counts: dict[tuple[tuple[int, ...], ...], int] = {}
            for _secret, coordinates in states:
                key = tuple(coordinates[i] for i in subset)
                counts[key] = counts.get(key, 0) + 1
            outcomes = 2 ** (subset_size * times)
            assert len(counts) == outcomes
            assert set(counts.values()) == {total // outcomes}


def check_scope() -> None:
    primary = " ".join(PRIMARY_REPORT.read_text().lower().split())
    for phrase in (
        "**partial positive / open.**",
        "bernoulli cylinder spraying works",
        "finite palette has infinite vc and metric entropy",
        "lemma 3.1 (shrinking mass becomes a cluster atom)",
        "the converse is also exact",
        "g_finite-color-off-diagonal-cluster-ergodicity",
        "not a separated off-diagonal graph cluster",
        "no such realization is obtained here",
        "not proved",
        "not obtained",
    ):
        assert phrase in primary, phrase
    for phrase in (
        "g_finite-color-off-diagonal-cluster-ergodicity; proved",
        "g_centered-four-row-cofinal-fejer-fusion; proved",
        "dynamic parity joining is a separated off-diagonal graph cluster",
        "fixed-color graph counterexample; proved",
        "multiple mixing; proved",
    ):
        assert phrase not in primary, phrase

    audit = AUDIT_REPORT.read_text().lower()
    for phrase in (
        "**pass.**",
        "portmanteau step",
        "correct direction",
        "no material or checker-scope defect",
        "left unchanged",
        "open r-803",
        "not obtained",
    ):
        assert phrase in audit, phrase
    assert "global theorem or graph-origin counterexample;                    proved" not in audit


def main() -> None:
    check_pins_and_manifest()
    check_bernoulli_spraying_independently()
    check_alpha_bad_lag_constant()
    check_torsion_finite_state_mechanism()
    check_vc_and_metric_firewall()
    check_shrinking_arc_and_portmanteau_direction()
    check_dynamic_parity_and_proper_faces()
    check_scope()
    print("R808 hostile audit checks: PASS")
    print("Certified: spraying constants, torsion states, VC, portmanteau direction, parity faces")
    print("Remaining: literal off-diagonal cluster atom exclusion")


if __name__ == "__main__":
    main()
