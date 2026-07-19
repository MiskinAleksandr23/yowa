#!/usr/bin/env python3
"""Exact finite checks for R-808.

The checker certifies the Bernoulli finite-support difference-set argument,
the bad-lag count used in its quantitative alpha-mixing extension, the
failure of finite-palette VC/metric compactness, the dynamic parity
full-top firewall, the corrected 4->8->4 incidence ledger, and report
scope.  It does not prove the abstract spectral compactness lemma, exclude
invariant atoms in literal off-diagonal cluster joinings, or prove multiple
mixing.
"""

from __future__ import annotations

from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import hashlib
import math


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r808_finite_color_entropy_spraying_attack.md"

PINNED = {
    "r798_uniform_spectral_exclusion_graph_origin_attack.md":
        "694685203326f62d4e4f3c924fb4d1e286187f14231b84f562d19cb0063ea8ff",
    "r803_centered_four_row_cesaro_interchange_attack.md":
        "d8bee5ebd4e091ced15bcb17d277034ef245b9c42eedb4d514641ee15a75557b",
    "r806_fixed_complexity_near_invariant_descent_attack.md":
        "e8fbadcc1fd351674b802d0d0b70b0a61de5d72ad3e536a2d116864e81bc6598",
    "fixed_complexity_near_invariant_descent_attack_r806.sha256":
        "fd67efde4381f1002776821bbeba442cfc225a2161ef41ca1e9be0f31ca1fab8",
}


Walsh = dict[frozenset[int], F]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def clean(poly: Walsh) -> Walsh:
    return {support: coefficient for support, coefficient in poly.items()
            if coefficient}


def multiply(left: Walsh, right: Walsh) -> Walsh:
    answer: Walsh = {}
    for support_left, coefficient_left in left.items():
        for support_right, coefficient_right in right.items():
            support = support_left ^ support_right
            answer[support] = answer.get(support, F(0)) \
                + coefficient_left * coefficient_right
    return clean(answer)


def translate(poly: Walsh, amount: int) -> Walsh:
    return {
        frozenset(site + amount for site in support): coefficient
        for support, coefficient in poly.items()
    }


def inner(left: Walsh, right: Walsh) -> F:
    return sum((coefficient * right.get(support, F(0))
                for support, coefficient in left.items()), F(0))


def centered(poly: Walsh) -> Walsh:
    answer = dict(poly)
    answer.pop(frozenset(), None)
    return answer


def coordinate_support(poly: Walsh) -> frozenset[int]:
    return frozenset().union(*poly.keys()) if poly else frozenset()


def check_bernoulli_cylinder_spraying() -> None:
    # Walsh polynomials are exact bounded cylinder colors on the fair
    # Bernoulli sign shift.  Symmetric difference is character
    # multiplication and coefficient dot product is L2 inner product.
    colors: tuple[Walsh, ...] = (
        {frozenset(): F(1, 3), frozenset({0}): F(1, 2),
         frozenset({0, 2}): F(-1, 5)},
        {frozenset(): F(-1, 4), frozenset({-1}): F(2, 3),
         frozenset({1}): F(1, 7)},
        {frozenset(): F(1, 2), frozenset({0, 1}): F(3, 8)},
    )
    frozen_supports = tuple(coordinate_support(color) for color in colors)
    support_budget = sum(map(len, frozen_supports))

    for positions in ((0, 11, 27), (5, 6, 7), (-12, 19, 41)):
        row: Walsh = {frozenset(): F(1)}
        physical_support: set[int] = set()
        for color, support, position in zip(colors, frozen_supports, positions):
            row = multiply(row, translate(color, position))
            physical_support.update(site + position for site in support)
        row = centered(row)
        norm_sq = inner(row, row)
        assert norm_sq >= 0
        assert coordinate_support(row) <= physical_support
        differences = {left - right for left in physical_support
                       for right in physical_support}

        # Outside the physical difference set, the two centered cylinders
        # use disjoint Bernoulli coordinates and their correlation is zero.
        test_radius = max((abs(value) for value in differences), default=0) + 8
        correlations: dict[int, F] = {}
        for lag in range(-test_radius, test_radius + 1):
            correlation = inner(translate(row, lag), row)
            correlations[lag] = correlation
            if lag not in differences:
                assert correlation == 0

        exceptional_positive = {lag for lag in differences if lag > 0}
        assert len(exceptional_positive) <= len(physical_support) ** 2
        assert len(physical_support) <= support_budget

        # Verify the exact Fejer identity by both the double sum and the
        # lag formula, then the uniform O(1/M) bound of (1.5).
        for length in (1, 4, 13, test_radius + 5):
            double_sum = sum(
                (inner(translate(row, b - a), row)
                 for a in range(length) for b in range(length)), F(0)
            ) / length**2
            lag_sum = norm_sq / length + F(2, length**2) * sum(
                ((length - lag) * inner(translate(row, lag), row)
                 for lag in range(1, length)), F(0)
            )
            assert double_sum == lag_sum
            bound = norm_sq * F(1 + 2 * support_budget**2, length)
            assert double_sum <= bound


def check_alpha_bad_lag_count() -> None:
    for support in ({-9, -2, 4, 17}, {0}, {-15, -14, 8, 30, 31}):
        for radius in (0, 1, 3, 9):
            bad = {
                lag
                for left in support
                for right in support
                for error in range(-radius, radius + 1)
                if (lag := left - right + error) > 0
            }
            assert len(bad) <= len(support) ** 2 * (2 * radius + 1)


def circle(value: F) -> F:
    return value - (value.numerator // value.denominator)


def circle_distance(left: F, right: F) -> F:
    difference = abs(circle(left - right))
    return min(difference, 1 - difference)


def check_structured_riesz_torsion_firewall() -> None:
    base = 3
    coefficients = (-5, -2, 1, 4)
    finite_states = {
        F(numerator, abs(coefficient))
        for coefficient in coefficients
        for numerator in range(abs(coefficient))
    }

    # Finiteness gives a positive separation between a false transition
    # d' and q*d.  Below that scale, approximate expanding-orbit shadows
    # must follow an exact edge of the finite rational graph.
    false_transition_gaps = {
        circle_distance(successor, base * state)
        for state in finite_states
        for successor in finite_states
        if circle_distance(successor, base * state) > 0
    }
    separation = min(false_transition_gaps)
    assert separation > 0
    epsilon = separation / (4 * (base + 1))
    for state in finite_states:
        for successor in finite_states:
            if (base + 1) * epsilon < separation:
                if circle_distance(successor, base * state) \
                        <= (base + 1) * epsilon:
                    assert circle(successor) == circle(base * state)

    # The modulus is insensitive to negative c.  A torsion point can
    # indeed survive: for q=3, c_i=1 and theta=1/3, only the first factor
    # is 1/2 and all later factors are 1.
    theta = 1 / 3
    positive_product = 1.0
    for index in range(12):
        positive_product *= abs(math.cos(math.pi * (base**index) * theta))
    assert abs(positive_product - 0.5) < 1e-9
    for coefficient in (1, 2, 5):
        angle = math.pi * coefficient * math.sqrt(2)
        assert abs(abs(math.cos(angle))
                   - abs(math.cos(-angle))) < 1e-15


def check_infinite_vc_certificate() -> None:
    # A finite witness for the general construction: at one coordinate per
    # trace pattern, five sample sequences realize all 2^5 dichotomies.
    sample_count = 5
    patterns = tuple(product((-1, 1), repeat=sample_count))
    samples = tuple(
        tuple(pattern[sample] for pattern in patterns)
        for sample in range(sample_count)
    )
    traces = {
        tuple(samples[sample][coordinate] for sample in range(sample_count))
        for coordinate in range(len(patterns))
    }
    assert traces == set(patterns)

    # Distinct fair Bernoulli coordinate signs disagree with probability
    # 1/2, hence their squared L2 distance is exactly 2.
    squared_distance = F(1, 4) * sum(
        (left - right) ** 2 for left, right in product((-1, 1), repeat=2)
    )
    assert squared_distance == 2


def all_sign_sequences(length: int):
    return tuple(product((-1, 1), repeat=length))


def check_dynamic_parity_joining() -> None:
    coordinate_count = 4
    time_count = 3
    sequences = all_sign_sequences(time_count)
    states = []
    for secret in (-1, 1):
        for free in product(sequences, repeat=coordinate_count - 1):
            last = tuple(
                secret * free[0][time] * free[1][time] * free[2][time]
                for time in range(time_count)
            )
            coordinates = free + (last,)
            top = tuple(
                coordinates[0][time] * coordinates[1][time]
                * coordinates[2][time] * coordinates[3][time]
                for time in range(time_count)
            )
            assert top == (secret,) * time_count
            states.append((secret, coordinates))

    total = len(states)
    assert sum(secret for secret, _coordinates in states) == 0
    for subset_size in range(1, coordinate_count):
        for subset in combinations(range(coordinate_count), subset_size):
            counts = {}
            for _secret, coordinates in states:
                key = tuple(coordinates[index] for index in subset)
                counts[key] = counts.get(key, 0) + 1
            outcomes = 2 ** (subset_size * time_count)
            assert len(counts) == outcomes
            assert set(counts.values()) == {total // outcomes}


def check_correct_four_eight_four_ledger() -> None:
    groups = range(4)
    roles = range(3)
    copies = (0, 1)
    half = {(group, role) for group in groups for role in roles}
    doubled = {(group, role, copy) for group, role in half for copy in copies}
    grouped = {(group, role) for group, role, _copy in doubled}
    assert len(half) == 4 * len(tuple(roles))
    assert len(doubled) == 8 * len(tuple(roles))
    assert len(grouped) == 4 * len(tuple(roles))
    assert {role for _group, role in grouped} == set(roles)
    assert all(sum(role == candidate for _group, role in grouped) == 4
               for candidate in roles)


def check_report_scope() -> None:
    text = " ".join(REPORT.read_text().lower().split())
    required = (
        "**partial positive / open.**",
        "bernoulli cylinder spraying works",
        "b^2(1+2l^2)/m",
        "uniform alpha-mixing coefficient",
        "structured riesz contraction: only torsion can survive",
        "if `r_n(z)` has a nonzero limit, then `z` is a root of unity",
        "graph-cluster compactification can create precisely a torsion atom",
        "finite palette has infinite vc and metric entropy",
        "lemma 3.1 (shrinking mass becomes a cluster atom)",
        "sigma_lambda({1})",
        "the converse is also exact",
        "g_finite-color-off-diagonal-cluster-ergodicity",
        "every original remote role remains",
        "dynamic finite-color full-top secret",
        "not a separated off-diagonal graph cluster",
        "no such realization is obtained here",
        "8 -> 4",
        "not proved",
        "not obtained",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "g_finite-color-off-diagonal-cluster-ergodicity; proved",
        "g_centered-four-row-cofinal-fejer-fusion; proved",
        "dynamic parity joining is a separated off-diagonal graph cluster",
        "fixed-color graph counterexample; proved",
        "multiple mixing; proved",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_bernoulli_cylinder_spraying()
    check_alpha_bad_lag_count()
    check_structured_riesz_torsion_firewall()
    check_infinite_vc_certificate()
    check_dynamic_parity_joining()
    check_correct_four_eight_four_ledger()
    check_report_scope()
    print("R808 finite-color entropy/spraying checks: PARTIAL POSITIVE / OPEN")
    print("Certified: Bernoulli spraying, alpha bad lags, VC failure, parity firewall")
    print("Remaining: invariant full-top atom exclusion in literal graph clusters")


if __name__ == "__main__":
    main()
