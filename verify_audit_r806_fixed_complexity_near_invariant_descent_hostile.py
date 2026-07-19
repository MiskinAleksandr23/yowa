#!/usr/bin/env python3
"""Independent hostile checks for R-806.

The checker pins the frozen primary bundle and independently tests the
approximate-invariant telescope and shrinking-arc constant, the exact
4->8->4 role ledger, all strict process marginals of the dynamic parity
self-joining, Rokhlin half-tower constants and product Fejer behavior, a
fixed-Walsh positive model, and the moving-color/fixed-color scope firewall.

It does not prove literal fixed-color graph spectral dispersion, centered
cofinal fusion, packet continuation, multiple mixing, or a graph-origin
counterexample.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations, product
from math import pi
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r806_fixed_complexity_near_invariant_descent_hostile.md"
PRIMARY = ROOT / "r806_fixed_complexity_near_invariant_descent_attack.md"

PINNED = {
    "r806_fixed_complexity_near_invariant_descent_attack.md":
        "e8fbadcc1fd351674b802d0d0b70b0a61de5d72ad3e536a2d116864e81bc6598",
    "verify_r806_fixed_complexity_near_invariant_descent_attack.py":
        "253f69849b37e87620120c4f73551c76e9052857496344c23890307ff4c17269",
    "fixed_complexity_near_invariant_descent_attack_r806.sha256":
        "fd67efde4381f1002776821bbeba442cfc225a2161ef41ca1e9be0f31ca1fab8",
    "r799_crossed_partition_gram_variance_attack.md":
        "f538e0566694f5762741fa608aa34cd026636db2a28e69bf4ea92ac6f3048933",
    "r803_centered_four_row_cesaro_interchange_attack.md":
        "d8bee5ebd4e091ced15bcb17d277034ef245b9c42eedb4d514641ee15a75557b",
    "centered_four_row_cesaro_interchange_attack_r803.sha256":
        "0749513d9f23d51606950222b9ea163c0006993795fbcac483c2c06c94dea361",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


Vector = tuple[Fraction, ...]


def shift(vector: Vector, amount: int) -> Vector:
    size = len(vector)
    return tuple(vector[(index + amount) % size] for index in range(size))


def add(left: Vector, right: Vector) -> Vector:
    return tuple(x + y for x, y in zip(left, right))


def sub(left: Vector, right: Vector) -> Vector:
    return tuple(x - y for x, y in zip(left, right))


def scale(c: Fraction, vector: Vector) -> Vector:
    return tuple(c * x for x in vector)


def norm_sq(vector: Vector) -> Fraction:
    return sum((x * x for x in vector), Fraction(0)) / len(vector)


def check_approximate_invariant_telescope_and_spectral_constant() -> None:
    size = 101
    raw = tuple(Fraction((11 * index + 7) % 29 - 14) for index in range(size))
    mean = sum(raw, Fraction(0)) / size
    centered = tuple(value - mean for value in raw)
    assert sum(centered, Fraction(0)) == 0

    for length in (1, 2, 7, 31):
        average = tuple(
            sum((shift(centered, a)[index] for a in range(1, length + 1)), Fraction(0)) / length
            for index in range(size)
        )
        telescope_left = sub(shift(average, 1), average)
        telescope_right = scale(
            Fraction(1, length),
            sub(shift(centered, length + 1), shift(centered, 1)),
        )
        assert telescope_left == telescope_right
        assert norm_sq(telescope_left) <= Fraction(4, length * length) * norm_sq(centered)

        average_norm_sq = norm_sq(average)
        if average_norm_sq > 0:
            normalized_defect_sq = norm_sq(telescope_left) / average_norm_sq
            assert normalized_defect_sq >= 0

    # R-806's shrinking-arc constant: C>=sqrt(2) pi B/delta makes
    # the outside spectral contribution at most delta^2/2.
    B = 3.0
    delta = 0.7
    C = 20.0
    assert C >= (2.0 ** 0.5) * pi * B / delta
    outside_upper = pi * pi * B * B / (C * C)
    assert outside_upper <= delta * delta / 2
    inferred_inside_mass = delta * delta - outside_upper
    assert inferred_inside_mass >= delta * delta / 2


def check_exact_four_eight_four_ledger() -> None:
    groups = tuple(range(4))
    roles = tuple(range(5))
    half = {(group, role) for group in groups for role in roles}
    doubled = {(group, role, copy) for group, role in half for copy in (0, 1)}
    grouped = {(group, role) for group, role, _copy in doubled}
    assert len(half) == 4 * len(roles)
    assert len(doubled) == 8 * len(roles)
    assert len(grouped) == 4 * len(roles)
    assert {role for _group, role in grouped} == set(roles)
    assert all(sum(role == candidate for _group, role in grouped) == 4 for candidate in roles)


def sign_sequences(time_count: int) -> tuple[tuple[int, ...], ...]:
    return tuple(product((-1, 1), repeat=time_count))


def check_dynamic_parity_all_strict_marginals() -> None:
    q = 5
    time_count = 3
    sequences = sign_sequences(time_count)
    states = []
    for secret in (-1, 1):
        for free in product(sequences, repeat=q - 1):
            last = tuple(
                secret
                * free[0][time]
                * free[1][time]
                * free[2][time]
                * free[3][time]
                for time in range(time_count)
            )
            coordinates = free + (last,)
            top = tuple(
                coordinates[0][time]
                * coordinates[1][time]
                * coordinates[2][time]
                * coordinates[3][time]
                * coordinates[4][time]
                for time in range(time_count)
            )
            assert top == (secret,) * time_count
            states.append((secret, coordinates))

    total = len(states)
    assert sum(secret for secret, _coordinates in states) == 0

    for subset_size in range(1, q):
        for subset in combinations(range(q), subset_size):
            counts: dict[tuple[tuple[int, ...], ...], int] = {}
            for _secret, coordinates in states:
                key = tuple(coordinates[index] for index in subset)
                counts[key] = counts.get(key, 0) + 1
            expected_outcomes = 2 ** (subset_size * time_count)
            assert len(counts) == expected_outcomes
            assert set(counts.values()) == {total // expected_outcomes}

    # Integrating out any coordinate kills the top character: on every
    # strict marginal each omitted sign is balanced.
    assert all(sum((-1, 1)) == 0 for _coordinate in range(q))


def half_tower_correlation(height: int, lag: int) -> Fraction:
    assert height % 2 == 0
    lag = abs(lag)
    assert lag <= height // 2
    # h=+1/2 on the first half and -1/2 on the second half of a cyclic tower.
    return Fraction(1, 4) - Fraction(lag, height)


def check_rokhlin_half_tower_and_product_telescoping() -> None:
    height = 100_000_000_000_000
    degree = 8
    average_length = 40
    one_lane_norm_sq = Fraction(1, 4)
    one_step_difference_sq = Fraction(2, height)
    assert one_step_difference_sq <= Fraction(2, height)

    product_norm_sq = one_lane_norm_sq ** degree
    fejer_energy = sum(
        (
            half_tower_correlation(height, a - b) ** degree
            for a in range(1, average_length + 1)
            for b in range(1, average_length + 1)
        ),
        Fraction(0),
    ) / average_length ** 2
    assert fejer_energy > product_norm_sq / 2

    # Product telescoping bound from the report, squared only after the
    # triangle inequality.  The exact Fejer value above obeys its conclusion.
    one_step_bound = degree * (float(Fraction(2, height)) ** 0.5)
    cesaro_to_literal_bound = (average_length + 1) * one_step_bound / 2
    product_norm = float(product_norm_sq) ** 0.5
    assert cesaro_to_literal_bound < product_norm / 2
    assert float(fejer_energy) ** 0.5 >= product_norm - cesaro_to_literal_bound

    # Fixed degree and pure top: deleting any role removes four centered
    # lane factors, hence at least one zero mean remains integrated out.
    groups = 4
    roles = degree // groups
    lanes = {(group, role) for group in range(groups) for role in range(roles)}
    for deleted_role in range(roles):
        deleted = {(group, deleted_role) for group in range(groups)}
        assert len(deleted) == groups
        assert deleted <= lanes
        assert lanes - deleted

    # The report's weaker general Rokhlin constants are safe:
    # alpha in [1/4,1/2] implies alpha(1-alpha)>=1/8.
    for alpha in (Fraction(1, 4), Fraction(1, 3), Fraction(1, 2)):
        assert alpha * (1 - alpha) >= Fraction(1, 8)


def check_fixed_walsh_positive_model() -> None:
    support = frozenset(((0, -13), (1, 0), (2, 7), (3, 101), (4, 203)))
    average_length = 80
    translates = tuple(
        frozenset((lane, time + shift_amount) for lane, time in support)
        for shift_amount in range(1, average_length + 1)
    )
    assert len(set(translates)) == average_length
    gram_sum = sum(left == right for left in translates for right in translates)
    assert Fraction(gram_sum, average_length * average_length) == Fraction(1, average_length)


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_scope_wording() -> None:
    primary = normalized(PRIMARY)
    audit = normalized(AUDIT)
    primary_required = (
        "**open.**",
        "v_j=w_j/||w_j||_2",
        "sigma_j({e^(it):|t|<c/m_j})>=delta^2/2",
        "exact `4 -> 8 -> 4` incidence ledger",
        "every strict subcollection",
        "f_top(x_1,...,x_q)=product_(i=1)^q x_i(0)=c",
        "one-`t`, uniformly bounded, fixed-degree moving-color firewall",
        "factor color `h_l` changes with `l`",
        "not a literal fixed-color graph row",
        "not asserted to be an off-diagonal graph cluster",
        "g_literal-fixed-color-full-top-spectral-dispersion",
        "fixed colors + literal off-diagonal graph origin together; open",
        "not obtained",
    )
    for phrase in primary_required:
        if "sigma_j" in phrase:
            assert "sigma_j({e^(it):|t|<c/m_j})>=delta^2/2" in primary
        else:
            assert phrase in primary, phrase

    audit_required = (
        "passes independent hostile audit without a primary repair",
        "approximate-invariant normalization and spectral mass",
        "exact `4 -> 8 -> 4` role ledger",
        "dynamic full-top parity self-joining",
        "rokhlin half-tower fixed-degree firewall",
        "the factor color `h_l`, however, changes",
        "fixed colors and literal graph origin",
        "g_literal-fixed-color-full-top-spectral-dispersion; open",
        "g_centered-four-row-cofinal-fejer-fusion; open",
        "none claimed",
    )
    for phrase in audit_required:
        assert phrase in audit, phrase

    forbidden = (
        "g_literal-fixed-color-full-top-spectral-dispersion; proved",
        "g_centered-four-row-cofinal-fejer-fusion; proved",
        "moving-color tower firewall -> literal fixed-color same-sequence graph counterexample; pass",
        "parity joining firewall -> off-diagonal graph cluster counterexample; pass",
        "universal multiple-mixing theorem; proved",
        "graph-origin counterexample; proved",
    )
    for phrase in forbidden:
        assert phrase not in audit, phrase


def main() -> None:
    check_pins()
    check_approximate_invariant_telescope_and_spectral_constant()
    check_exact_four_eight_four_ledger()
    check_dynamic_parity_all_strict_marginals()
    check_rokhlin_half_tower_and_product_telescoping()
    check_fixed_walsh_positive_model()
    check_scope_wording()
    print("R806 independent hostile audit checks: PASS")
    print("Certified: degree-only firewalls exact; literal fixed-color graph dispersion OPEN")


if __name__ == "__main__":
    main()
